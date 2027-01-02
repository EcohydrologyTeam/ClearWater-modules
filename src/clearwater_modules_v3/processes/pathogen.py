"""v3 NSM1 Pathogen (PX) Process.

Pathogen does not interact with the other NSM1 processes. It reads its own
state, water temperature, depth and solar radiation, and the optional
light-extinction inputs (Solid / POC / Ap) when they are in the registry.

Kinetics (v1 ``processes.py`` lines 3141-3227):

    dPX/dt = - kdx_tc * PX                                       (natural decay)
             - apx * I0 * (1 - exp(-KEXT * depth)) / (KEXT * depth) * PX
                                                                 (light-induced decay)
             - vx / depth * PX                                   (settling)

Where:

* ``kdx_tc = arrhenius_correction(kdx_20, kdx_theta, T)`` — temperature-
  corrected natural decay rate (1/d).
* ``apx`` — pathogen sunlight-inactivation efficiency
  ((W/m^2)^-1 d^-1). The default is from Chapra (1997, Eq. 27.4); see
  ``parameters/pathogen.py``.
* ``I0`` — surface broadband solar irradiance ``q_solar`` (W/m^2).
  Total broadband irradiance is used, not PAR, because pathogen
  inactivation is largely caused by UVA/UVB. Chapra (1997, Example 27.1)
  and QUAL2K also use it.
* ``KEXT`` — Beer-Lambert composite extinction coefficient (1/m),
  computed via ``utils.light.L``. Inputs (``Solid``, ``POC``, ``Ap``)
  are read from the registry when present. Otherwise the parameter
  ``Solid`` is used, and ``POC`` and ``Ap`` are zero with a one-time
  warning.
* ``vx`` — pathogen net settling velocity (m/d). The default is that of
  the QUAL2K example workbooks; see ``parameters/pathogen.py``.

Every loss is first order in PX, so the step is solved exactly, with the
temperature, light and depth constant over the step:

    PX(t + dt) = PX(t) * exp(-K * dt)
    K = kdx_tc + apx * I0 * (light factor) + vx / depth          (1/d)

The result is between 0 and PX(t) for any time step. The stored death, light
and settling rates are means over the step: each is its rate at the start of
the step times ``(1 - exp(-K * dt)) / (K * dt)``. This divides the loss among
the three in proportion to their rates, and their sum times the step is the
loss of PX.

State variable name: ``pathogen``. A negative value supplied to the process is
set to zero by ``clip_negative_state``, which logs each event.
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
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.light import L, read_doc
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
)
from clearwater_modules_v3.utils.wet_cells import zero_in_dry_cells

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# Inline fallback defaults for non-pathogen parameters that participate in
# the light-extinction calculation but live in other parameter groups
# (global_vars / global_parameters / algae). These are read from the merged
# DEFAULTS dict if the user supplied them, otherwise from this fallback.
# The default values match v3 ``global_vars.DEFAULTS`` /
# ``global_parameters.DEFAULTS`` / ``algae.DEFAULTS``.
_LIGHT_DEFAULTS: dict[str, float | bool] = {
    "lambda0": 0.2,         # 1/m; background extinction (water and color)
    "lambda1": 0.0088,      # 1/m / (ug-Chla/L); linear chlorophyll self-shading
    "lambda2": 0.054,       # 1/m / (ug-Chla/L)^(2/3); non-linear chlorophyll self-shading
    "Solid": 1.0,           # mg/L; suspended solids, as in the algae processes
    "lambdas": 0.052,       # L/mg/m; ISS extinction parameter
    "lambdam": 0.174,       # L/mg/m; POM extinction parameter (matches v3 global_vars and Fortran/QUAL2K)
    "lambdad": 0.0,         # L/mg/m; DOC extinction parameter; 0 leaves the term out
    "fcom": 0.4,            # unitless; carbon-to-organic-matter mass ratio
    "use_Algae": True,      # bool; floating-algae module switch
    "use_POC": True,        # bool; POC module switch
}


class Pathogen(Process):
    """v3 NSM1 Pathogen (PX) Process.

    Independent constituent: reads only its own state plus environmental
    forcings; writes only ``pathogen`` back to the registry. First-order
    loss, solved exactly over each step; see the module docstring.
    """

    variables = [
        "pathogen",
        "water_temperature",
        "depth",
        "solar_radiation",
    ]
    optional_variables = ("Solid", "poc", "doc", "algae_floating", "ap")

    # Class-level v3 defaults, loaded on first instantiation.
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["pathogen"]

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "pathogen_natural_death_rate",
        "pathogen_light_death_rate",
        "pathogen_settling_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        """Initialize the Pathogen Process.

        Args:
            parameters: Optional dict of parameter overrides. Merged
                with the class-level ``DEFAULTS`` (v3
                ``PATHOGEN_DEFAULTS``). Unknown keys log a warning and
                are ignored.
            time_step: Substep cadence for this Process, converted to days
                as ``time_step.total_seconds() / 86400``.
        """
        Process.__init__(self, time_step)

        # --- v3-style parameter merge (DEFAULTS + user overrides) ---
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.pathogen import (
                DEFAULTS as PATHOGEN_DEFAULTS,
            )
            type(self).DEFAULTS = PATHOGEN_DEFAULTS

        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        unknown_keys = set(user_params) - set(self.DEFAULTS) - set(_LIGHT_DEFAULTS)
        for key in sorted(unknown_keys):
            logger.warning(
                "Pathogen: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in PATHOGEN_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k in unknown_keys:
            merged.pop(k)
        for k, v in merged.items():
            setattr(self, k, v)

        # Inline light-extinction defaults from non-pathogen groups. The
        # user can override any of these via ``parameters``; otherwise we
        # use the values from v3 global_vars/global_parameters/algae
        # DEFAULTS (kept inline to avoid coupling Pathogen to those
        # modules at construction time).
        for k, v in _LIGHT_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, user_params.get(k, v))

        # Diagnostics handle: a v3 ``Model`` will replace this with its
        # run-level Diagnostics in ``init_process``. The local default
        # keeps ``run`` callable in unit tests that don't wire a Model.
        self.diagnostics: Diagnostics = Diagnostics()

        # One-time-warning latch for missing optional registry inputs.
        self._warned_missing_poc = False
        self._warned_missing_ap = False

    @ProcessFactory.register("pathogen")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "Pathogen":
        return Pathogen(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry
    ) -> None:
        """Wire Pathogen to the v3 Model.

        Captures the Model's run-level ``Diagnostics`` handle so that
        ``clip_negative_state`` records clip events on the canonical
        per-run diagnostics container.
        """
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics
        share_parameters(model)

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance the pathogen state by one substep with the exact solution.

        Reads the states and forcings, computes the first-order loss rate
        ``K`` (1/d), and multiplies the state by ``exp(-K * dt)``. The mean
        loss rates over the step are stored on ``self``, and any diagnostic
        name present in the registry is updated.
        """
        # --- State and forcing reads ---
        px = registry.get_at_time("pathogen", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)
        q_solar = registry.get_at_time("solar_radiation", time)

        # Optional light-extinction inputs. ``Solid`` is the parameter when it
        # is not in the registry. The others default to zero (with a
        # one-time warning per missing input) so that Pathogen can run alone.
        solid = (
            registry.get_at_time("Solid", time)
            if "Solid" in registry
            else self.Solid
        )
        poc = self._get_optional(registry, "poc", "_warned_missing_poc", time)
        # Canonical floating-algae state is ``algae_floating`` (registered
        # by FloatingAlgae and mapped from the riverine "Ap" constituent).
        # Prefer it; use the older name ``ap`` when it is absent.
        ap = self._get_optional(
            registry, "algae_floating", "_warned_missing_ap", time, fallback="ap"
        )

        # --- Loss rates per unit of pathogen (1/d) ---
        # With a concentration of 1, the rates are the first-order
        # coefficients. Division by the depth of a dry cell is undefined;
        # those rates are set to 0.
        with np.errstate(divide="ignore", invalid="ignore"):
            rate, coefficients = self._rate_with_components(
                px=1.0,
                water_temperature=water_temperature,
                depth=depth,
                q_solar=q_solar,
                solid=solid,
                poc=poc,
                ap=ap,
                doc=read_doc(registry, "doc", time, self.lambdad, "Pathogen"),
            )

        # --- Exact first-order step ---
        # Rates are 1/d; convert dt from seconds to days.
        dt_days = self.time_step.total_seconds() / 86400.0
        x = -rate * dt_days  # K * dt, unitless
        px_new = px * np.exp(-x)

        # Mean over the step of PX / PX(t). ``expm1`` keeps its digits when x
        # is small; the limit for x = 0 is 1.
        with np.errstate(divide="ignore", invalid="ignore"):
            mean_fraction = xr.where(x != 0.0, -np.expm1(-x) / x, 1.0)

        # --- Cache mean rates over the step on ``self.<name>`` ---
        # The state of a dry cell can be NaN; its rates are 0.
        components = {
            name: zero_in_dry_cells(coefficient * px * mean_fraction, depth)
            for name, coefficient in coefficients.items()
        }
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Set negative values to zero and log them ---
        px_new = clip_negative_state(px_new, "pathogen", self.diagnostics)

        # --- Persist primary output ---
        registry.set_at_time("pathogen", time, px_new)

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _rate_with_components(
        self,
        *,
        px: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
        q_solar: ArrayLike,
        solid: ArrayLike,
        poc: ArrayLike,
        ap: ArrayLike,
        doc: ArrayLike = 0.0,
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for Pathogen.

        ``rate`` is the net per-day PX rate of change (cfu/100mL/d or
        whatever PX-unit is supplied). ``components`` carries the three
        positive-magnitude sub-rates: natural death, light-induced
        death, and settling, with
        ``rate = -(natural + light + settling)``. These are the rates at the
        given ``px``; ``run`` passes 1 to get the coefficients in 1/d.

        ``rate()`` returns only the net rate, from this method.
        """
        natural_death = self._rate_natural_decay(px, water_temperature)
        light_death = self._rate_light_decay(px, depth, q_solar, solid, poc, ap, doc)
        settling = self._rate_settling(px, depth)

        rate = -(natural_death + light_death + settling)

        components = {
            "pathogen_natural_death_rate": natural_death,
            "pathogen_light_death_rate": light_death,
            "pathogen_settling_rate": settling,
        }
        components = {
            name: zero_in_dry_cells(value, depth)
            for name, value in components.items()
        }

        return zero_in_dry_cells(rate, depth), components

    # ------------------------------------------------------------------
    # Kinetic helpers
    # ------------------------------------------------------------------

    def rate(
        self,
        px: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
        q_solar: ArrayLike,
        solid: ArrayLike,
        poc: ArrayLike,
        ap: ArrayLike,
        doc: ArrayLike = 0.0,
    ) -> ArrayLike:
        """Compute the per-cell rate of change of PX (1/d * PX).

        Returns the *absolute* rate of change ``dPX/dt`` (cfu/100mL/d
        or whatever unit PX is supplied in), not the lumped 1/d
        coefficient. v1 source: ``dPXdt`` (line 3209-3224).
        """
        return -(
            self._rate_natural_decay(px, water_temperature)
            + self._rate_light_decay(px, depth, q_solar, solid, poc, ap, doc)
            + self._rate_settling(px, depth)
        )

    def _rate_natural_decay(
        self, px: ArrayLike, water_temperature: ArrayLike
    ) -> ArrayLike:
        """Natural pathogen decay (cfu/100mL/d).

        v1 ``kdx_tc`` (line 3141) and ``PathogenDeath`` (line 3158).
        """
        kdx_tc = arrhenius_correction(
            water_temperature, self.kdx_20, self.kdx_theta
        )
        return kdx_tc * px

    def _rate_light_decay(
        self,
        px: ArrayLike,
        depth: ArrayLike,
        q_solar: ArrayLike,
        solid: ArrayLike,
        poc: ArrayLike,
        ap: ArrayLike,
        doc: ArrayLike = 0.0,
    ) -> ArrayLike:
        """Light-induced pathogen decay (cfu/100mL/d).

        v1 ``PathogenDecay`` (line 3172):

            apx * q_solar / (KEXT * depth)
                * (1 - exp(-KEXT * depth)) * PX

        Units note: ``q_solar`` is total incident solar radiation in
        W/m^2 (consistent with ``utils.light.PAR`` and
        ``parameters/global_vars.py``). The v1 docstring gives 1/d, but the
        value (500) and the Beer-Lambert use are in W/m^2. See
        ``parameter_defaults_corrections.md`` Section 2.7.

        Total broadband ``q_solar`` is used, not PAR, as in v1, Fortran,
        Chapra (1997, Example 27.1) and QUAL2K. Pathogen inactivation is
        largely caused by UVA/UVB, and the default ``apx`` is per unit of
        broadband irradiance. See
        ``parameter_defaults_corrections.md`` Section 1.15.
        """
        i0 = q_solar
        kext = L(
            lambda0=self.lambda0,
            lambda1=self.lambda1,
            lambda2=self.lambda2,
            lambdas=self.lambdas,
            lambdam=self.lambdam,
            Solid=solid,
            POC=poc,
            fcom=self.fcom,
            Ap=ap,
            use_Algae=self.use_Algae,
            use_POC=self.use_POC,
            lambdad=self.lambdad,
            DOC=doc,
        )
        # Guard against (KEXT*depth -> 0) by short-circuiting the
        # depth-averaged light-availability factor to 1 in that limit
        # (per L'Hopital: lim_{x->0} (1 - e^{-x}) / x = 1). For typical
        # production cells with KEXT > 0 and depth > 0 this branch is
        # not exercised; it exists so a degenerate registry (depth==0
        # or KEXT==0) does not produce NaN.
        kd = kext * depth
        light_avail = xr.where(
            kd > 0.0,
            (1.0 - np.exp(-kd)) / xr.where(kd > 0.0, kd, 1.0),
            1.0,
        )
        return self.apx * i0 * light_avail * px

    def _rate_settling(self, px: ArrayLike, depth: ArrayLike) -> ArrayLike:
        """Pathogen settling (cfu/100mL/d).

        v1 ``PathogenSettling`` (line 3193):

            vx / depth * PX
        """
        return self.vx / depth * px

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _get_optional(
        self,
        registry: VariableRegistry,
        name: str,
        warn_attr: str,
        time: datetime,
        fallback: str | None = None,
    ) -> ArrayLike:
        """Read an optional registry variable; default to 0 with a
        one-time warning when missing.

        Used for the light-extinction inputs ``poc`` and ``algae_floating``.

        When ``fallback`` is given, it is read only if ``name`` is absent
        (``algae_floating``, then the older name ``ap``). The value is 0,
        with a warning, when neither name is present.
        """
        if name in registry:
            return registry.get_at_time(name, time)
        if fallback is not None and fallback in registry:
            return registry.get_at_time(fallback, time)
        if not getattr(self, warn_attr):
            logger.warning(
                "Pathogen: optional registry variable %r not present; "
                "treating as 0 for the light-extinction calculation.",
                name,
            )
            setattr(self, warn_attr, True)
        return 0.0
