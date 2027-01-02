"""v3 NSM1 ``N2`` (dissolved nitrogen gas) Process.

- N2 saturation via Henry's law:
  ``N2sat = 2.8e4 * KHN2_tc * 0.79 * (pressure_atm - p_wv)``
  (mg-N/L), with ``KHN2_tc`` from a temperature-corrected Henry's-law
  coefficient (Van't Hoff form, NIST reference 0.00065 mol/(kg*bar) at
  298.15 K, dH/R = 1300 K) and ``p_wv`` from the empirical
  ``exp(11.8571 - 3840.7/T - 216961/T^2)`` water-vapor formula.
- Atmospheric exchange (1/d): ``1.034 * ka_tc * (N2sat - N2)``, where
  ``ka_tc`` is the temperature-corrected combined hydraulic + wind
  reaeration coefficient from ``utils.reaeration``.
- Denitrification source: read from the Nitrogen process when present
  (``getattr(nitrogen_process, "denitrification_flux_rate", 0)``). N2
  is the product of NO3 -> N2 denitrification. Nitrogen stores this flux
  (mg-N/L/d, positive magnitude) after each ``run``.
- New state: ``N2_new = N2 + (atm_exchange + denit_source) * dt_days``, where
  ``atm_exchange`` is the mean exchange over the step.
  The factor 1.034 is the exchange coefficient of N2 divided by that of
  oxygen; see ``utils.reaeration.N2_TO_O2_EXCHANGE``. The exchange and
  the denitrification source are solved together, exactly over the step, with
  the source constant; see ``utils.reaeration.mean_exchange_rate``. N2 shares the reaeration
  settings with DOX and Carbon; see ``parameters/shared.py``.
- Total dissolved gas, in percent of saturation (Fortran ``modN2.f90``
  ``ComputeN2DerivedVariables``):
  ``TDG = 79 * N2 / N2sat + 21 * DOX / O2sat``. Without
  ``oxygen_dissolved`` in the registry, or with ``use_DOX`` False, it is the
  saturation of N2 alone, ``100 * N2 / N2sat``. The Fortran returns that case
  as a fraction.

DEFAULTS sources: ``N2_DEFAULTS`` in ``parameters.n2`` is empty. N2 takes
its parameters from three other groups:

- ``parameters.global_parameters``: ``pressure_mb`` (atmospheric pressure,
  used when ``atmospheric_pressure`` is not in the registry) and ``use_DOX``
- ``parameters.dox``: reaeration menu (``kah_20_user``, ``kaw_20_user``,
  ``kah_theta``, ``kaw_theta``, ``hydraulic_reaeration_option``,
  ``wind_reaeration_option``, ``min_reaeration_ka``,
  ``min_reaeration_depth``, ``wind_input_height``,
  ``reaeration_override``) and ``salinity`` (for the oxygen saturation)
- ``parameters.global_vars``: hydraulic forcings (``velocity``, ``flow``,
  ``topwidth``, ``slope``, ``shear_velocity``, ``wind_speed``)

The merged DEFAULTS are applied to the instance as ``self.<name>``
attributes.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.parameters.shared import (
    share_parameters,
    use_temperature_wind_height,
)
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.processes.dox import dox_sat_apha
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)
from clearwater_modules_v3.utils.reaeration import (
    N2_TO_O2_EXCHANGE,
    ka_tc,
    kah_20,
    kaw_20,
    mean_exchange_rate,
    validate_reaeration_options,
    warn_missing_reaeration_inputs,
    warn_no_reaeration,
    warn_unused_pressure,
)

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# Conversion: 1 mb -> atm (1 atm == 1013.25 mb), used inside N2sat.
MB_TO_ATM: float = 1.0 / 1013.25


# ---------------------------------------------------------------------------
# Henry's law / saturation primitives (stateless; v1 NSM1 lines 3452-3540)
# ---------------------------------------------------------------------------


def _kelvin(t_c: ArrayLike) -> ArrayLike:
    """deg C -> K."""
    return t_c + 273.15


def khn2_tc(t_water_k: ArrayLike) -> ArrayLike:
    """Henry's-law constant for N2 (mol/L/atm), Van't Hoff temperature correction.

    Reference: NIST. ``KH(298.15K) = 0.00065 mol/(kg*bar)`` and the
    enthalpy-of-dissolution constant ``dH/R = 1300 K``.

    v1 source: ``clearwater_modules/nsm1/processes.py:KHN2_tc`` (3452-3467).
    """
    return 0.00065 * np.exp(1300.0 * (1.0 / t_water_k - 1.0 / 298.15))


def pwv(t_water_k: ArrayLike) -> ArrayLike:
    """Partial pressure of water vapor (atm), empirical fit.

    v1 source: ``clearwater_modules/nsm1/processes.py:pwv`` (2878-2886).
    """
    return np.exp(11.8571 - 3840.70 / t_water_k - 216961.0 / t_water_k**2)


def n2sat_henry(
    khn2_tc_value: ArrayLike,
    pressure_mb: ArrayLike,
    pwv_atm: ArrayLike,
) -> ArrayLike:
    """N2 saturation concentration (mg-N/L) from Henry's law.

    ``N2sat = 2.8e4 * KHN2_tc * 0.79 * (P_atm - p_wv)``

    v1 source: ``clearwater_modules/nsm1/processes.py:N2sat`` (3470-3487).
    """
    pressure_atm = pressure_mb * MB_TO_ATM
    raw = 2.8e4 * khn2_tc_value * 0.79 * (pressure_atm - pwv_atm)
    if isinstance(raw, xr.DataArray):
        return xr.where(raw < 0.0, 1e-6, raw)
    return np.where(raw < 0.0, 1e-6, raw)


# ---------------------------------------------------------------------------
# N2 Process
# ---------------------------------------------------------------------------


class N2(Process):
    """v3 N2 (dissolved nitrogen gas) Process.

    State variable: ``n2`` (mg-N/L).
    Derived variable: ``total_dissolved_gas`` (TDG, percent of saturation).

    Sources / sinks (mg-N/L/d):
    * Atmospheric exchange: ``1.034 * ka_tc * (N2sat - N2)``
    * Denitrification: read from
      ``nitrogen_process.denitrification_flux_rate`` when the Nitrogen
      process is in the model; 0 otherwise.

    Stores these quantities of the current step:
    * ``self.n2_sat``                -- saturation concentration (mg-N/L)
    * ``self.n2_atm_exchange_rate``  -- atm exchange flux (mg-N/L/d)
    * ``self.tdg``                   -- total dissolved gas (percent of saturation)
    """

    variables = [
        "n2",
        "water_temperature",
        "depth",
    ]

    # Inputs that ``run`` uses when they are in the registry. Without them it
    # uses the parameter of the same name (``pressure_mb`` for
    # ``atmospheric_pressure``) or no wind shelter.
    optional_variables = (
        "atmospheric_pressure",
        "oxygen_dissolved",
        "salinity",
        "velocity",
        "flow",
        "topwidth",
        "slope",
        "shear_velocity",
        "wind_speed",
        "wind_shelter_coefficient",
    )

    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    # ``total_dissolved_gas`` is a derived diagnostic (REGISTRY_DIAGNOSTICS),
    # not an output state, so it is not listed here.
    output_variables = ["n2"]

    # Processes whose rates N2 reads in ``run``. Those in the model must
    # be listed before N2.
    upstream_processes = ("Nitrogen",)

    # Class-level v3 defaults. Lazy-loaded on first instantiation;
    # populated from a curated subset of global_parameters / dox /
    # global_vars (see module docstring).
    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "n2_atm_exchange_rate",
        "n2_sat",
        "total_dissolved_gas",
        "n2_denit_source_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        # Lazy-load DEFAULTS by composing from the relevant v3 parameter
        # groups: global_parameters (pressure_mb), dox (reaeration menu) and
        # global_vars (hydraulic forcings). ``parameters.n2`` is empty.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.n2 import (
                DEFAULTS as N2_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_parameters import (
                DEFAULTS as GLOBAL_PARAM_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.dox import (
                DEFAULTS as DOX_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_vars import (
                DEFAULTS as GLOBAL_VAR_DEFAULTS,
            )

            composed: dict[str, float | int | bool] = {}
            # Atmospheric pressure (mb) lives in global_parameters.
            composed["pressure_mb"] = GLOBAL_PARAM_DEFAULTS["pressure_mb"]
            composed["use_DOX"] = GLOBAL_PARAM_DEFAULTS.get("use_DOX", True)
            # Reaeration menu lives in dox.
            for k in (
                "kah_20_user",
                "kaw_20_user",
                "kah_theta",
                "kaw_theta",
                "hydraulic_reaeration_option",
                "wind_reaeration_option",
                "min_reaeration_ka",
                "min_reaeration_depth",
                "reaeration_override",
                "wind_input_height",
                "salinity",
            ):
                composed[k] = DOX_DEFAULTS[k]
            # Hydraulic defaults. Give values for each cell in the registry.
            for k in (
                "velocity",
                "flow",
                "topwidth",
                "slope",
                "shear_velocity",
                "wind_speed",
            ):
                composed[k] = GLOBAL_VAR_DEFAULTS[k]

            # Anything in N2_DEFAULTS itself wins over the composed fallbacks.
            composed.update(N2_DEFAULTS)
            type(self).DEFAULTS = composed

        # Merge user overrides over the composed defaults.
        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        unknown_keys = set(user_params) - set(self.DEFAULTS)
        for key in sorted(unknown_keys):
            logger.warning(
                "N2: unknown parameter %r in 'parameters' dict; ignoring "
                "(not in N2_DEFAULTS / global_parameters / dox / global_vars).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k, v in merged.items():
            setattr(self, k, v)
        validate_reaeration_options(
            "N2",
            self.hydraulic_reaeration_option,
            self.wind_reaeration_option,
        )

        # Step-scoped rate / derived caches for downstream consumers.
        self.n2_sat: ArrayLike = 0.0
        self.n2_atm_exchange_rate: ArrayLike = 0.0
        self.tdg: ArrayLike = 0.0

        # Diagnostics handle (replaced by the model's run-level handle in
        # ``init_process`` if available).
        self.diagnostics = Diagnostics()

        # Coupling flags. Defaulted here so ``run`` works without an
        # explicit ``init_process`` call.
        self.use_nitrogen: bool = False
        self.nitrogen_process = None

    @ProcessFactory.register("n2")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "N2":
        return N2(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Wire up Nitrogen coupling and capture the run-level Diagnostics."""
        # Capture run-level Diagnostics if the v3 Model exposes one.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

        # Optional coupling to Nitrogen for the denitrification source.
        if hasattr(model, "has_process") and model.has_process("Nitrogen"):
            self.use_nitrogen = True
            self.nitrogen_process = model.get_process("Nitrogen")
        else:
            self.use_nitrogen = False
            self.nitrogen_process = None

        if hasattr(model, "has_process"):
            share_parameters(model)
            use_temperature_wind_height(self, model)

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance N2 by one time step.

        Reads the states and forcings, computes the rates, and solves the
        exchange with the air together with denitrification, which is constant
        over the step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.

        ``self.tdg`` and ``self.total_dissolved_gas`` hold the same value.
        """
        # --- State and forcing reads ---
        n2_state = registry.get_at_time("n2", time)
        t_water_c = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        # Atmospheric pressure: prefer registry-provided per-cell value
        # (e.g. weather forcing) over the scalar parameter.
        if "atmospheric_pressure" in registry:
            pressure_mb = registry.get_at_time("atmospheric_pressure", time)
            warn_unused_pressure(self, pressure_mb)
        else:
            pressure_mb = self.pressure_mb

        # Hydraulic and wind forcings come from the registry when present,
        # and from the constructor values otherwise.
        wind_speed = (
            registry.get_at_time("wind_speed", time)
            if "wind_speed" in registry else self.wind_speed
        )
        # Wind shelter (wind_shelter_coefficient): the same optional per-cell
        # forcing the TSM wind function consumes, threaded into kaw_20 so a
        # sheltered cell gets reduced wind for gas transfer as well as heat
        # exchange. Absent -> 1.0 (no shelter), preserving prior output.
        wind_shelter = (
            registry.get_at_time("wind_shelter_coefficient", time)
            if "wind_shelter_coefficient" in registry else 1.0
        )
        velocity = (
            registry.get_at_time("velocity", time)
            if "velocity" in registry else self.velocity
        )
        flow = (
            registry.get_at_time("flow", time)
            if "flow" in registry else self.flow
        )
        topwidth = (
            registry.get_at_time("topwidth", time)
            if "topwidth" in registry else self.topwidth
        )
        slope = (
            registry.get_at_time("slope", time)
            if "slope" in registry else self.slope
        )
        shear_velocity = (
            registry.get_at_time("shear_velocity", time)
            if "shear_velocity" in registry else self.shear_velocity
        )

        warn_missing_reaeration_inputs(self, registry)

        # --- Fused rate composition ---
        rate, components = self._change_with_components(
            n2_state=n2_state,
            t_water_c=t_water_c,
            depth=depth,
            pressure_mb=pressure_mb,
            wind_speed=wind_speed,
            velocity=velocity,
            flow=flow,
            topwidth=topwidth,
            slope=slope,
            shear_velocity=shear_velocity,
            wind_shelter=wind_shelter,
        )

        # --- New state ---
        dt_days = self.time_step.total_seconds() / 86400.0
        n2_new = n2_state + rate * dt_days

        # --- Set negative values to zero and log them ---
        n2_new = clip_negative_state(n2_new, "n2", self.diagnostics)

        # --- Persist primary output ---
        registry.set_at_time("n2", time, n2_new)

        # --- Total dissolved gas, from the N2 value at the end of the step ---
        # ``self.tdg`` and ``self.total_dissolved_gas`` are two names for the
        # same value. DOX calls ``update_total_dissolved_gas`` again after it
        # has written the oxygen of this step.
        tdg = self._total_dissolved_gas(
            time, registry, n2_new, components["n2_sat"], t_water_c, pressure_mb
        )
        self.tdg = tdg
        components["total_dissolved_gas"] = tdg

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Sets self.n2_atm_exchange_rate, self.n2_sat,
        # self.total_dissolved_gas, self.n2_denit_source_rate. The
        # tdg alias above is idempotent on self.total_dissolved_gas.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Total dissolved gas
    # ------------------------------------------------------------------

    def _total_dissolved_gas(
        self,
        time: datetime,
        registry: VariableRegistry,
        n2: ArrayLike,
        n2_sat: ArrayLike,
        t_water_c: ArrayLike,
        pressure_mb: ArrayLike,
    ) -> ArrayLike:
        """Total dissolved gas in percent of saturation.

        ``79 * N2 / N2sat + 21 * DOX / O2sat`` (Fortran ``modN2.f90``), or
        ``100 * N2 / N2sat`` without oxygen. A cell without a saturation value
        gets 0.
        """
        with np.errstate(divide="ignore", invalid="ignore"):
            n2_fraction = n2 / n2_sat
            if not (self.use_DOX and "oxygen_dissolved" in registry):
                return sanitize_rate(100.0 * n2_fraction)
            dox = registry.get_at_time("oxygen_dissolved", time)
            salinity = (
                registry.get_at_time("salinity", time)
                if "salinity" in registry else self.salinity
            )
            o2_fraction = dox / dox_sat_apha(t_water_c, pressure_mb, salinity)
            return sanitize_rate(79.0 * n2_fraction + 21.0 * o2_fraction)

    def update_total_dissolved_gas(
        self, time: datetime, registry: VariableRegistry
    ) -> None:
        """Recompute ``total_dissolved_gas`` from the states in ``registry``.

        DOX calls this after it has written ``oxygen_dissolved``, so that N2
        and oxygen in the result belong to the same time.
        """
        t_water_c = registry.get_at_time("water_temperature", time)
        pressure_mb = (
            registry.get_at_time("atmospheric_pressure", time)
            if "atmospheric_pressure" in registry else self.pressure_mb
        )
        t_water_k = _kelvin(t_water_c)
        n2_sat = n2sat_henry(khn2_tc(t_water_k), pressure_mb, pwv(t_water_k))
        self.total_dissolved_gas = self._total_dissolved_gas(
            time,
            registry,
            registry.get_at_time("n2", time),
            n2_sat,
            t_water_c,
            pressure_mb,
        )
        self.tdg = self.total_dissolved_gas
        if "total_dissolved_gas" in registry:
            registry.set_at_time(
                "total_dissolved_gas", time, self.total_dissolved_gas
            )

    # ------------------------------------------------------------------
    # Rate-composition helper
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        n2_state: ArrayLike,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        pressure_mb: ArrayLike,
        wind_speed: ArrayLike | None = None,
        velocity: ArrayLike | None = None,
        flow: ArrayLike | None = None,
        topwidth: ArrayLike | None = None,
        slope: ArrayLike | None = None,
        shear_velocity: ArrayLike | None = None,
        wind_shelter: ArrayLike | float = 1.0,
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for N2 (without TDG; TDG is
        computed post-integrator-step in ``run`` because it depends on
        ``n2_new``).

        ``rate`` is the net per-day N2 rate of change (mg-N/L/d).
        ``components`` carries ``n2_atm_exchange_rate``, ``n2_sat``,
        ``n2_denit_source_rate`` (and ``total_dissolved_gas`` is added
        by ``run`` after the integrator step).

        """
        # --- Henry's-law saturation ---
        t_water_k = _kelvin(t_water_c)
        khn2 = khn2_tc(t_water_k)
        pwv_atm = pwv(t_water_k)
        n2_sat = n2sat_henry(khn2, pressure_mb, pwv_atm)

        # An argument that is None uses the constructor value.
        if wind_speed is None:
            wind_speed = self.wind_speed
        if velocity is None:
            velocity = self.velocity
        if flow is None:
            flow = self.flow
        if topwidth is None:
            topwidth = self.topwidth
        if slope is None:
            slope = self.slope
        if shear_velocity is None:
            shear_velocity = self.shear_velocity

        # --- Effective reaeration coefficient ka_tc (1/d) ---
        is_user_hydraulic_zero = (
            np.all(np.equal(self.hydraulic_reaeration_option, 1))
            and np.all(np.equal(self.kah_20_user, 0.0))
        )
        is_user_wind_zero = (
            np.all(np.equal(self.wind_reaeration_option, 1))
            and np.all(np.equal(self.kaw_20_user, 0.0))
        )
        if is_user_hydraulic_zero and is_user_wind_zero:
            ka_tc_value = 0.0
        else:
            kah_20_value = kah_20(
                kah_20_user=self.kah_20_user,
                hydraulic_reaeration_option=self.hydraulic_reaeration_option,
                velocity=velocity,
                depth=depth,
                flow=flow,
                topwidth=topwidth,
                slope=slope,
                shear_velocity=shear_velocity,
                min_depth=getattr(self, "min_reaeration_depth", 0.0),
            )
            kaw_20_value = kaw_20(
                kaw_20_user=self.kaw_20_user,
                wind_speed=wind_speed,
                wind_reaeration_option=self.wind_reaeration_option,
                wind_input_height=getattr(self, "wind_input_height", 2.0),
                wind_shelter=wind_shelter,
            )
            ka_tc_value = ka_tc(
                kah_20=kah_20_value,
                kaw_20=kaw_20_value,
                kah_theta=self.kah_theta,
                kaw_theta=self.kaw_theta,
                T_water_C=t_water_c,
                depth=depth,
                min_depth=getattr(self, "min_reaeration_depth", 0.0),
            )

        if self.min_reaeration_ka > 0.0:
            ka_tc_value = np.maximum(ka_tc_value, self.min_reaeration_ka)
        warn_no_reaeration(self, ka_tc_value, depth)

        # --- Denitrification source (mg-N/L/d) ---
        if self.use_nitrogen and self.nitrogen_process is not None:
            denit_source = getattr(
                self.nitrogen_process, "denitrification_flux_rate", 0
            )
            if denit_source is None:
                denit_source = 0
        else:
            denit_source = 0

        # --- Mean exchange with the air over the step (mg-N/L/d) ---
        atm_exchange = sanitize_rate(
            mean_exchange_rate(
                N2_TO_O2_EXCHANGE * ka_tc_value,
                n2_sat,
                n2_state,
                denit_source,
                self.time_step.total_seconds() / 86400.0,
            )
        )

        # --- Net rate (mg-N/L/d) ---
        rate = atm_exchange + denit_source

        # NaN/inf guard.
        rate = sanitize_rate(rate)

        components = {
            "n2_atm_exchange_rate": atm_exchange,
            "n2_sat": n2_sat,
            "n2_denit_source_rate": denit_source,
        }

        return rate, components
