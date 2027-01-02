"""v3 NSM1 Phosphorus Process.

One process holds both phosphorus state variables:

* ``tip``                 — Total Inorganic Phosphorus (mg-P/L)
* ``organic_phosphorus``  — Organic Phosphorus (mg-P/L)

Kinetics (as in v1 ``processes.py:1833-2168``):

    dTIP/dt = + kop_tc * OrgP                              (hydrolysis from OrgP)
              + f_tip_mortality * mortality                (direct release; dead algae)
              - vs / depth * (1 - fdp) * TIP               (settling of particulate fraction)
              + DIPfromBed                                 (sediment release; rpo4_tc / depth)
              - rpa * algal_growth_rate                    (algal P uptake; floating)
              + rpa * algal_respiration_rate               (algal P release; floating)
              - rpb * Fb * algal_growth_rate / depth       (algal P uptake; benthic)
              + rpb * Fb * algal_respiration_rate / depth  (algal P release; benthic)

    dOrgP/dt = + algal_orgp_from_mortality_rate            (floating algae mortality)
               + balgae_orgp_from_mortality_rate           (benthic algae mortality)
               - f_tip_mortality * mortality               (direct release to TIP)
               - kop_tc * OrgP                             (hydrolysis to TIP)
               - vsop / depth * OrgP                       (settling)

Where:

* ``mortality`` — sum of the two algae mortality rates (mg-P/L/d).
  With the default ``f_tip_mortality = 0`` all of it goes to OrgP.
* ``kop_tc = arrhenius_correction(kop_20, kop_theta, T)`` — OrgP -> TIP
  hydrolysis rate (1/d).
* ``rpo4_tc = arrhenius_correction(rpo4_20, rpo4_theta, T)`` —
  temperature-corrected sediment P release rate (g-P/m^2/d). With the
  default ``rpo4_20=0`` this term is zero.
* ``fdp = fdp(use_TIP, Solid, kdpo4)`` from
  ``clearwater_modules_v3.utils.partitioning``. With the default
  ``kdpo4=0``, ``fdp = 1.0``: all TIP is dissolved, ``(1 - fdp) * TIP = 0``,
  and TIP does not settle. Setting ``kdpo4 > 0`` activates the
  particulate fraction.
* ``rpa`` (mg-P/ug-Chla) — floating algae P:Chla stoichiometric ratio.
  Per v1 ``processes.py:308-348``,
  ``rpa = AWp / AWa``. Read from ``self.floating_algae_process``.
* ``rpb`` (mg-P/mg-D) — benthic algae P:dry-weight ratio,
  ``rpb = BWp / BWd``. Read from ``self.benthic_algae_process``.

Rates read from the algae processes in each step:

* ``floating_algae_process.algal_growth_rate``       — ug-Chla/L/d
* ``floating_algae_process.algal_respiration_rate``  — ug-Chla/L/d
* ``floating_algae_process.algal_orgp_from_mortality_rate``  — mg-P/L/d
* ``benthic_algae_process.balgae_growth_rate``       — g/m^2/d (the
  attribute is the per-area benthic biomass rate; the depth
  and Fb area-integration is applied here, as in v1
  ``DIP_AbGrowth`` / ``DIP_AbRespiration``).
* ``benthic_algae_process.balgae_respiration_rate``  — g/m^2/d
* ``benthic_algae_process.balgae_orgp_from_mortality_rate``  — mg-P/L/d
  (the attribute already includes the ``Fw * Fb / depth`` factor, so it is
  used here without further area integration).

Forward Euler integrator:

    state_new = state_old + rate * dt_days

with ``dt_days = time_step.total_seconds() / 86400``. Both states are
set to zero where negative by ``clip_negative_state``, which logs each
event, and stored with ``registry.set_at_time``.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.parameters.shared import share_parameters
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.fractions import check_fraction
from clearwater_modules_v3.utils.numerics import Diagnostics, clip_negative_state
from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition
from clearwater_modules_v3.utils.wet_cells import zero_in_dry_cells

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# Inline fallback defaults for non-phosphorus parameters consumed by the
# fdp partitioning calculation. The user can override via ``parameters``;
# otherwise these match the v3 ``global_parameters`` / ``global_vars``
# DEFAULTS. Kept inline to avoid coupling Phosphorus to those modules at
# construction time.
_PARTITIONING_DEFAULTS: dict[str, float | bool] = {
    "use_TIP": True,    # bool; total inorganic phosphorus module switch
    "Solid": 1.0,       # mg/L; suspended solids concentration
    "use_OrgP": True,   # bool; organic phosphorus module switch
    # Benthic algae geometry (used in DIP_AbGrowth / DIP_AbRespiration
    # depth+Fb area integration). v3 ``balgae`` DEFAULTS values.
    "Fb": 0.9,          # unitless; fraction of bottom area available
}


class Phosphorus(Process):
    """v3 NSM1 Phosphorus Process (TIP + OrgP).

    Single Process managing both Phosphorus state variables. Forward
    Euler integrator advances each state by ``rate * dt_days`` per
    substep. Algal rates are read from the FloatingAlgae and BenthicAlgae
    processes when they are present in the Model.

    State variable registry keys:

    * ``tip`` — Total Inorganic Phosphorus (mg-P/L)
    * ``organic_phosphorus`` — Organic Phosphorus (mg-P/L)

    The v2 algae processes name the inorganic phosphorus pool
    ``phosphorus_total_inorganic``; the v3 name is ``tip``.

    With ``use_OrgP=False`` the organic phosphorus state is not changed, and
    the phosphorus of dead algae goes directly to TIP. With ``use_TIP=False``
    inorganic phosphorus is not modeled: ``tip`` is not changed, and algae and
    organic phosphorus exchange P with a supply that is not limited, as in
    Fortran ``modPhosphorus.f90``.
    """

    # Phosphorus reads rates from FloatingAlgae (algal_growth_rate,
    # algal_respiration_rate) and BenthicAlgae (balgae_growth_rate,
    # balgae_respiration_rate), which must run before it.
    upstream_processes = ("FloatingAlgae", "BenthicAlgae")

    variables = [
        "tip",
        "organic_phosphorus",
        "water_temperature",
        "depth",
    ]
    optional_variables = ("Solid",)

    # Class-level v3 defaults, loaded on first instantiation.
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["tip", "organic_phosphorus"]

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # ``orgp_hydrolysis_rate`` and ``orgp_to_tip_hydrolysis_rate`` are two
    # names for the same value.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "orgp_hydrolysis_rate",
        "orgp_settling_rate",
        "tip_settling_rate",
        "dip_from_bed",
        "orgp_algal_mortality_rate",
        "tip_algal_growth_rate",
        "tip_balgae_growth_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        """Initialize the Phosphorus Process.

        Args:
            parameters: Optional dict of parameter overrides. Merged
                with the class-level ``DEFAULTS`` (v3
                ``PHOSPHORUS_DEFAULTS``). Unknown keys log a warning
                and are ignored. Recognized phosphorus keys include
                ``kop_20``, ``kop_theta``, ``rpo4_20``, ``rpo4_theta``,
                ``kdpo4``, ``vsop``, ``vs``, ``f_tip_mortality``. Recognized partitioning /
                module-switch keys include ``use_TIP``, ``use_OrgP``,
                ``Solid``, ``Fb``.
            time_step: Substep cadence for this Process. Forward Euler
                converts to days as ``time_step.total_seconds() / 86400``.
        """
        Process.__init__(self, time_step)

        # --- v3-style parameter merge (DEFAULTS + user overrides) ---
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.phosphorus import (
                DEFAULTS as PHOSPHORUS_DEFAULTS,
            )
            type(self).DEFAULTS = PHOSPHORUS_DEFAULTS

        user_params = parameters or {}
        self.user_parameters = dict(user_params)

        # ``run`` applies ``dip_from_bed`` whenever ``use_TIP`` is on; the
        # term is zero with the default ``rpo4_20 = 0``. ``use_SedFlux=True``
        # asks for a sediment diagenesis model, which is outside the scope of
        # NSM1, so raise an error. See Section 2.1 of
        # parameter_defaults_corrections.md.
        if user_params.get("use_SedFlux", False):
            raise NotImplementedError(
                "Phosphorus: use_SedFlux=True asks for a sediment diagenesis "
                "model, which is outside the scope of this process. Set "
                "rpo4_20 for a constant sediment release rate, without "
                "use_SedFlux. See parameter_defaults_corrections.md "
                "Section 2.1."
            )

        # Allowed key universe = phosphorus DEFAULTS U partitioning fallbacks.
        allowed_keys = set(self.DEFAULTS) | set(_PARTITIONING_DEFAULTS) | {"use_SedFlux"}
        unknown_keys = set(user_params) - allowed_keys
        for key in sorted(unknown_keys):
            logger.warning(
                "Phosphorus: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in PHOSPHORUS_DEFAULTS or partitioning "
                "fallbacks).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k in unknown_keys | {"use_SedFlux"}:
            merged.pop(k, None)
        for k, v in merged.items():
            setattr(self, k, v)

        check_fraction("Phosphorus", "f_tip_mortality", self.f_tip_mortality)

        # Inline partitioning / module-switch defaults from non-phosphorus
        # parameter groups. Allow user override via ``parameters``.
        for k, v in _PARTITIONING_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, user_params.get(k, v))

        # Diagnostics handle: a v3 Model will replace this with its
        # run-level Diagnostics in ``init_process``. The local default
        # keeps ``run`` callable in unit tests that don't wire a Model.
        self.diagnostics: Diagnostics = Diagnostics()

        # Algae coupling flags (set in ``init_process`` when a Model is
        # available; default to False so that the process can run alone).
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None

        # Rates of the current step, available to other processes.
        self.tip_settling_rate: ArrayLike = 0.0
        self.orgp_settling_rate: ArrayLike = 0.0
        self.orgp_to_tip_hydrolysis_rate: ArrayLike = 0.0

    @ProcessFactory.register("phosphorus")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "Phosphorus":
        return Phosphorus(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry
    ) -> None:
        """Wire Phosphorus to the v3 Model.

        Stores the FloatingAlgae and BenthicAlgae processes, whose
        ``algal_growth_rate``, ``algal_respiration_rate`` and mortality
        routing rates are read in ``run``, and the Model's run-level
        ``Diagnostics``.
        """
        self.diagnostics = getattr(model, "diagnostics", None) or self.diagnostics
        share_parameters(model)
        self.use_floating_algae = model.has_process("FloatingAlgae")
        self.use_benthic_algae = model.has_process("BenthicAlgae")
        if self.use_floating_algae:
            self.floating_algae_process = model.get_process("FloatingAlgae")
        if self.use_benthic_algae:
            self.benthic_algae_process = model.get_process("BenthicAlgae")

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance TIP and OrgP by one substep using Forward Euler.

        Reads the states and forcings, computes the rates, and takes one
        Forward Euler step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.

        """
        # --- State and forcing reads ---
        tip = registry.get_at_time("tip", time)
        orgp = registry.get_at_time("organic_phosphorus", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)
        # Shared suspended-solids input (clearwater_modules_v3_solid_input_source):
        # prefer the canonical per-cell ``Solid`` registry forcing when a provider
        # registered it; otherwise fall back to the constructor scalar
        # ``self.Solid``.
        solid = (
            registry.get_at_time("Solid", time)
            if "Solid" in registry
            else self.Solid
        )

        # --- Fused rate composition ---
        # Division by the depth of a dry cell is undefined; those rates are
        # set to 0.
        with np.errstate(divide="ignore", invalid="ignore"):
            dtip_dt, dorgp_dt, components = self._change_with_components(
                tip=tip,
                orgp=orgp,
                water_temperature=water_temperature,
                depth=depth,
                solid=solid,
            )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Some of these attributes are also set, to the same value, by
        # ``_change_with_components``.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days ---
        dt_days = self.time_step.total_seconds() / 86400.0
        tip_new = tip + dtip_dt * dt_days
        orgp_new = orgp + dorgp_dt * dt_days

        # --- Set negative values to zero and log them ---
        tip_new = clip_negative_state(tip_new, "tip", self.diagnostics)
        orgp_new = clip_negative_state(
            orgp_new, "organic_phosphorus", self.diagnostics
        )

        # --- Persist primary outputs ---
        registry.set_at_time("tip", time, tip_new)
        registry.set_at_time("organic_phosphorus", time, orgp_new)

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        tip: ArrayLike,
        orgp: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
        solid: ArrayLike | None = None,
    ) -> tuple[ArrayLike, ArrayLike, dict]:
        """Compute ``(dtip_dt, dorgp_dt, components)`` for Phosphorus.

        Per-day rates (mg-P/L/d). Also sets
        ``self.orgp_to_tip_hydrolysis_rate``, ``self.tip_settling_rate`` and
        ``self.orgp_settling_rate``.
        """
        # Temperature-corrected rates.
        kop_tc = arrhenius_correction(
            water_temperature, self.kop_20, self.kop_theta
        )
        rpo4_tc = arrhenius_correction(
            water_temperature, self.rpo4_20, self.rpo4_theta
        )

        # Dissolved fraction. With ``kdpo4=0`` (v3 default), fdp = 1.0
        # which means (1 - fdp) * TIP = 0 and TIP settling is zero. Setting
        # ``kdpo4 > 0`` activates the particulate fraction. ``run`` takes
        # ``solid`` from the registry when present; ``None`` only when a
        # direct caller omitted it -> scalar default.
        if solid is None:
            solid = self.Solid
        fdp = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=solid,
            kdpo4=self.kdpo4,
        )

        ap_orgp_mortality = self._orgp_from_floating_algae_mortality()
        ab_orgp_mortality = self._orgp_from_benthic_algae_mortality()

        # Organic P released to TIP (mg-P/L/d): hydrolysis (v1
        # ``OrgP_DIP_decay``) and the fraction of dead algae P released
        # directly. Without an OrgP state the phosphorus of dead algae has
        # nowhere to be stored, so all of it goes to TIP in the same step.
        orgp_mortality = ap_orgp_mortality + ab_orgp_mortality
        if self.use_OrgP:
            orgp_to_tip = kop_tc * orgp + self.f_tip_mortality * orgp_mortality
        else:
            orgp_to_tip = orgp_mortality

        # TIP settling (mg-P/L/d). v1 ``TIP_Settling``.
        if self.use_TIP:
            tip_settling = self.vs / depth * (1.0 - fdp) * tip
        else:
            tip_settling = 0.0

        # OrgP settling (mg-P/L/d). v1 ``OrgP_Settling``.
        if self.use_OrgP:
            orgp_settling = self.vsop / depth * orgp
        else:
            orgp_settling = 0.0

        # Sediment P release (mg-P/L/d). v1 ``DIPfromBed``.
        # rpo4_tc has units g-P/m^2/d; dividing by depth (m) gives
        # mg-P/L/d (1 g/m^3 == 1 mg/L). At the v3 default ``rpo4_20=0``
        # this term is silently zero.
        if self.use_TIP:
            dip_from_bed = rpo4_tc / depth
        else:
            dip_from_bed = 0.0

        # Algae coupling: rates stored by FloatingAlgae / BenthicAlgae.
        ap_tip_uptake = self._tip_uptake_floating_algae()
        ap_tip_release = self._tip_release_floating_algae_respiration()
        ab_tip_uptake = self._tip_uptake_benthic_algae(depth=depth)
        ab_tip_release = self._tip_release_benthic_algae_respiration(depth=depth)

        # --- TIP rate of change (mg-P/L/d) ---
        # v1 ``dTIPdt`` (line 2058-2091).
        if self.use_TIP:
            dtip_dt = (
                orgp_to_tip
                - tip_settling
                + dip_from_bed
                - ap_tip_uptake
                + ap_tip_release
                - ab_tip_uptake
                + ab_tip_release
            )
        else:
            dtip_dt = xr.zeros_like(tip) if hasattr(tip, "dims") else 0.0

        # --- OrgP rate of change (mg-P/L/d) ---
        # v1 ``dOrgPdt`` (line 1937-1956).
        if self.use_OrgP:
            dorgp_dt = (
                ap_orgp_mortality
                + ab_orgp_mortality
                - orgp_to_tip
                - orgp_settling
            )
        else:
            dorgp_dt = xr.zeros_like(orgp) if hasattr(orgp, "dims") else 0.0

        dtip_dt = zero_in_dry_cells(dtip_dt, depth)
        dorgp_dt = zero_in_dry_cells(dorgp_dt, depth)

        # --- Components dict ---
        # ``tip_algal_growth_rate`` and ``tip_balgae_growth_rate``
        # split the algal TIP uptake by source.
        # ``orgp_algal_mortality_rate`` sums the P of dead floating and
        # benthic algae, including the fraction released to TIP (mirrors the Nitrogen
        # ``nh4_algal_growth_rate`` total convention).
        components = {
            "orgp_hydrolysis_rate": orgp_to_tip,
            "orgp_settling_rate": orgp_settling,
            "tip_settling_rate": tip_settling,
            "dip_from_bed": dip_from_bed,
            "orgp_algal_mortality_rate": orgp_mortality,
            "tip_algal_growth_rate": ap_tip_uptake,
            "tip_balgae_growth_rate": ab_tip_uptake,
        }
        components = {
            name: zero_in_dry_cells(rate, depth)
            for name, rate in components.items()
        }
        self.orgp_to_tip_hydrolysis_rate = components["orgp_hydrolysis_rate"]
        self.tip_settling_rate = components["tip_settling_rate"]
        self.orgp_settling_rate = components["orgp_settling_rate"]

        return dtip_dt, dorgp_dt, components

    # ------------------------------------------------------------------
    # Algal-coupling helpers
    # ------------------------------------------------------------------

    def _rpa(self) -> float:
        """Floating-algae P:Chla stoichiometric ratio (mg-P/ug-Chla).

        Per v1 ``processes.py:308-348`` and v2 ``floating_algae.py:321``,
        ``rpa = AWp / AWa``.
        """
        if self.floating_algae_process is None:
            return 0.0
        return self.floating_algae_process.AWp / self.floating_algae_process.AWa

    def _rpb(self) -> float:
        """Benthic-algae P:dry-weight ratio (mg-P/mg-D).

        Per v2 ``benthic_algae.py:228``, ``rpb = BWp / BWd``.
        """
        if self.benthic_algae_process is None:
            return 0.0
        return self.benthic_algae_process.BWp / self.benthic_algae_process.BWd

    def _tip_uptake_floating_algae(self) -> ArrayLike:
        """TIP -> floating-algae uptake (mg-P/L/d).

        v1 ``DIP_ApGrowth = rpa * ApGrowth``.
        """
        if not self.use_floating_algae:
            return 0.0
        algal_growth = getattr(
            self.floating_algae_process, "algal_growth_rate", 0.0
        )
        return self._rpa() * algal_growth

    def _tip_release_floating_algae_respiration(self) -> ArrayLike:
        """Floating-algae respiration -> TIP (mg-P/L/d).

        v1 ``DIP_ApRespiration = rpa * ApRespiration``.
        """
        if not self.use_floating_algae:
            return 0.0
        algal_resp = getattr(
            self.floating_algae_process, "algal_respiration_rate", 0.0
        )
        return self._rpa() * algal_resp

    def _tip_uptake_benthic_algae(self, depth: ArrayLike) -> ArrayLike:
        """TIP -> benthic-algae uptake (mg-P/L/d).

        v1 ``DIP_AbGrowth = rpb * Fb * AbGrowth / depth``.

        ``balgae_growth_rate`` is the cached per-area benthic biomass
        growth (g/m^2/d) from the BenthicAlgae Process; this method
        applies the depth+Fb area-integration factor.
        """
        if not self.use_benthic_algae:
            return 0.0
        balgae_growth = getattr(
            self.benthic_algae_process, "balgae_growth_rate", 0.0
        )
        return self._rpb() * self.Fb * balgae_growth / depth

    def _tip_release_benthic_algae_respiration(
        self, depth: ArrayLike
    ) -> ArrayLike:
        """Benthic-algae respiration -> TIP (mg-P/L/d).

        v1 ``DIP_AbRespiration = rpb * Fb * AbRespiration / depth``.
        """
        if not self.use_benthic_algae:
            return 0.0
        balgae_resp = getattr(
            self.benthic_algae_process, "balgae_respiration_rate", 0.0
        )
        return self._rpb() * self.Fb * balgae_resp / depth

    def _orgp_from_floating_algae_mortality(self) -> ArrayLike:
        """Floating-algae mortality -> OrgP (mg-P/L/d).

        Reads ``algal_orgp_from_mortality_rate`` set by FloatingAlgae.run.
        """
        if not self.use_floating_algae:
            return 0.0
        return getattr(
            self.floating_algae_process,
            "algal_orgp_from_mortality_rate",
            0.0,
        )

    def _orgp_from_benthic_algae_mortality(self) -> ArrayLike:
        """Benthic-algae mortality -> OrgP (mg-P/L/d).

        Reads the cached ``balgae_orgp_from_mortality_rate`` populated by
        BenthicAlgae.run. The cached value
        already includes the ``Fw * Fb / depth`` factor, so this
        Phosphorus Process consumes it directly.
        """
        if not self.use_benthic_algae:
            return 0.0
        return getattr(
            self.benthic_algae_process,
            "balgae_orgp_from_mortality_rate",
            0.0,
        )

