"""v3 NSM1 ``Carbon`` Process (POC, DOC, DIC).

One process holds three state variables (mg/L):

* ``poc``  -- particulate organic carbon
* ``doc``  -- dissolved organic carbon
* ``dic``  -- dissolved inorganic carbon

Kinetics (mirrors v1 ``processes.py:2439-2870`` and Fortran
``modCarbon.f90``):

    dPOC/dt =   algal_poc_from_mortality_rate                # FloatingAlgae
              + balgae_poc_from_mortality_rate               # BenthicAlgae
              - kpoc_tc * POC                                # POC -> DOC hydrolysis
                                                             # (no DOX-Monod, per
                                                             # Fortran modCarbon.f90:170
                                                             # and v1 processes.py:2455)
              - vsoc / depth * POC                           # settling

    dDOC/dt = + kpoc_tc * POC                                # POC hydrolysis source
              + algal_doc_from_mortality_rate                # FloatingAlgae
              + balgae_doc_from_mortality_rate               # BenthicAlgae
              + pom_doc_source_rate                          # bed POM -> DOC; zero unless POM has
                                                             # pom_dissolution_to_doc=True
              - DOX_attenuation * kdoc_tc * DOC              # DOC -> DIC oxidation

    dDIC/dt = + DOX_attenuation * kdoc_tc * DOC              # DOC oxidation -> DIC (mg-C/L/d)
              + 0.923 * ka_tc * (KH * pCO2 / 1e6 * 12000
                                  - FCO2 * DIC)              # CO2 reaeration (atm); Henry's law converted from mol-C/L to mg-C/L
              + rca * (algal_respiration_rate
                       - algal_growth_rate)                  # FloatingAlgae C
              + rcb * Fb / depth *
                       (balgae_respiration_rate
                        - balgae_growth_rate)                # BenthicAlgae C
              + cbod_oxidation_rate / roc                    # CBOD -> DIC oxidation
              + SOD_tc / roc / depth                         # sediment release (use_SedFlux False)
                or JDIC / depth                              # sediment release (use_SedFlux True)

Where:

* ``DOX_attenuation = DOX / (KsOxmc + DOX)`` (Monod attenuation by
  dissolved oxygen). DOX is read from the registry; without it the value
  ``8.0 mg/L``, a typical surface-water saturation value, is used.
* ``kpoc_tc``, ``kdoc_tc`` -- Arrhenius-corrected rate constants from
  ``CARBON_DEFAULTS`` (``kpoc_20``, ``kdoc_20``, ``kpoc_theta``,
  ``kdoc_theta``).
* ``vsoc`` -- POC settling velocity (m/d), from ``GLOBAL_VAR_DEFAULTS``.
* ``ka_tc`` -- effective reaeration coefficient from
  ``utils.reaeration.ka_tc``. The factor 0.923 is the exchange coefficient
  of CO2 divided by that of oxygen; see
  ``utils.reaeration.CO2_TO_O2_EXCHANGE``. The exchange and
  the sum of the other DIC terms are solved together, exactly over the step
  for the free CO2 fraction at its start, with the other terms constant;
  see ``_co2_exchange``. Carbon shares the reaeration settings with DOX and
  N2; see ``parameters/shared.py``.
* ``KH`` -- Henry's-law constant for CO2 (mol/L/atm), temperature-
  corrected via the v1 empirical formula
  ``10**(2385.73 / Tk + 0.0152642 * Tk - 14.0184)``.
* ``pCO2`` -- atmospheric CO2 partial pressure (ppm; default 383).
* ``FCO2`` -- fraction of DIC present as free CO2 (unitless). It is
  computed each step from alkalinity, DIC and temperature with
  ``utils.carbonate`` when ``alkalinity`` is in the registry. A value
  given in ``parameters`` is used as a constant instead. With no
  alkalinity and no user value, the constant 0.2 from the Fortran
  (``modCarbon.f90:90``) is used and a warning is logged. That value
  corresponds to about pH 7; the true fraction falls about tenfold for
  each pH unit above that.
* ``rca = AWc / AWa`` -- floating algal C:Chl-a stoichiometric ratio
  (mg-C/ug-Chla; per v1 ``rca`` helper at ``processes.py:337-348``).
  ``rcb = BWc / BWd`` -- benthic algal C:dry-weight ratio (mg-C/mg-D;
  per v1 ``rcb`` helper at ``processes.py:776-786``). Both are computed
  once at the top of ``run``. ``Fb`` -- bottom-area fraction.
* Sediment release -- with ``use_SedFlux`` False, the carbon oxidized by
  the sediment oxygen demand returns as DIC, ``SOD_tc / roc / depth``
  (Fortran ``modCarbon.f90:240-244``; v1 ``DIC_sed_release``). The SOD
  flux is the one the DOX process removes from oxygen. With
  ``use_SedFlux`` True, the user value ``JDIC`` (g-C/m^2/d) replaces it.
  ``JDIC`` must then be given; otherwise DOX would remove oxygen for the
  sediment and no carbon would return.
* Switches, as in Fortran ``modCarbon.f90``:

  - ``use_POC`` False: ``poc`` does not change and gives no hydrolysis to DOC.
  - ``use_DOC`` False: ``doc`` does not change and is not oxidized.
  - ``use_DIC`` False: ``dic`` does not change.
  - ``use_DOX`` False: DOC oxidation has no oxygen limit (factor 1).
  - ``use_POM`` False: no DOC from dissolution of bed POM.
  - ``use_Algae`` / ``use_Balgae`` False: no terms from those algae.

The DOC->DIC oxidation flux ``self.doc_dic_oxidation_rate`` (mg-C/L/d) is
stored after ``run``. DOX uses it as an O2 sink, multiplied by
``roc = 32/12``.

POC and DOC take a Forward Euler step. The exchange of CO2 is its mean over
the step, so DIC uses the same form: rates are mg-C/L/d, ``dt_days =
time_step.total_seconds() / 86400``, ``state_new = state +
rate * dt_days``, then ``clip_negative_state`` with diagnostics, then
``set_at_time``.

DEFAULTS sources: the v3 ``CARBON_DEFAULTS`` dict (``parameters.carbon``)
holds carbon-specific kinetics; reaeration and sediment-flux parameters
live in ``parameters.dox`` and ``parameters.global_vars`` respectively.
The merged DEFAULTS are applied to the instance as ``self.<name>``
attributes.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.parameters.shared import (
    share_parameters,
    use_temperature_wind_height,
)
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.carbonate import (
    apparent_constants,
    dic_at_co2,
    solve_ph,
    speciation,
)
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)
from clearwater_modules_v3.utils.reaeration import (
    CO2_TO_O2_EXCHANGE,
    ka_tc,
    kah_20,
    kaw_20,
    mean_exchange_rate,
    validate_reaeration_options,
    warn_missing_reaeration_inputs,
    warn_no_reaeration,
)
from clearwater_modules_v3.utils.sediment import SOD_tc


if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# DOX concentration used when ``oxygen_dissolved`` is not in the registry.
# 8.0 mg/L is a typical surface-water saturation value.
_DOX_FALLBACK_MG_PER_L: float = 8.0


def henrys_k_co2(t_water_c: ArrayLike) -> ArrayLike:
    """Temperature-dependent Henry's-law constant for CO2 (mol/L/atm).

    v1 source: ``clearwater_modules/nsm1/processes.py:Henrys_k`` (2687-2695).

    Note: this is the v1 empirical formula, retained here because no
    closed-form Henry's-law constant for CO2 is exposed in
    ``utils.reaeration``. Tk is water temperature in Kelvin.
    """
    t_water_k = t_water_c + 273.15
    return 10.0 ** (
        2385.73 / t_water_k + 0.0152642 * t_water_k - 14.0184
    )


class Carbon(Process):
    """v3 NSM1 Carbon Process (POC, DOC, DIC).

    Each step advances POC and DOC by Forward Euler, and solves the exchange
    of CO2 together with the other DIC terms. Negative cells are clipped to zero
    via ``clip_negative_state`` with diagnostics on
    ``self.diagnostics``.

    Step-scoped rate caches consumed by sibling Processes:

    * ``self.doc_dic_oxidation_rate`` -- mg-C/L/d, read by DOX as a sink
      (multiplied by ``roc``).
    * ``self.poc_hydrolysis_rate``    -- mg-C/L/d, a diagnostic.
    """

    variables = [
        "poc",
        "doc",
        "dic",
        "water_temperature",
        "depth",
    ]

    # Inputs that ``run`` uses when they are in the registry. Without them it
    # uses the parameter of the same name, 8.0 mg/L for oxygen, the constant
    # ``FCO2`` instead of alkalinity, or no wind shelter.
    optional_variables = (
        "oxygen_dissolved",
        "alkalinity",
        "velocity",
        "flow",
        "topwidth",
        "slope",
        "shear_velocity",
        "wind_speed",
        "wind_shelter_coefficient",
    )

    # Class-level v3 defaults. Lazy-loaded on first instantiation; the
    # composed dict pulls from ``parameters.carbon`` (kinetics),
    # ``parameters.dox`` (reaeration menu), ``parameters.global_vars``
    # (POC settling velocity, hydraulic forcings), and
    # ``parameters.algae`` / ``parameters.balgae`` (stoichiometric
    # ratios used in the algal-coupling terms).
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["poc", "doc", "dic"]

    # Processes whose rates Carbon reads in ``run``. Those in the model must
    # be listed before Carbon.
    upstream_processes = ("FloatingAlgae", "BenthicAlgae", "POM", "CBOD")

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "poc_hydrolysis_rate",
        "doc_dic_oxidation_rate",
        "dic_atm_exchange_rate",
        "dic_sed_release_rate",
        "carbon_algal_resp_rate",
        "carbon_balgae_resp_rate",
        "carbon_algal_photo_rate",
        "carbon_balgae_photo_rate",
        "carbon_cbod_oxidation_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        """Initialize the Carbon process.

        Args:
            parameters: Optional dict of v3 Carbon parameter overrides.
                Merged with the class-level composed ``DEFAULTS``.
                Unknown keys are warned and ignored.
            time_step: Substep cadence for this Process.
        """
        Process.__init__(self, time_step)

        # Lazy-load composed DEFAULTS (parameters.carbon is augmented by
        # selected entries from dox / global_vars / algae / balgae /
        # global_parameters so that Carbon can compute the CO2
        # reaeration term and the algal-coupling terms without requiring
        # those to be passed in by the user).
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.carbon import (
                DEFAULTS as CARBON_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.dox import (
                DEFAULTS as DOX_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_vars import (
                DEFAULTS as GLOBAL_VAR_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_parameters import (
                DEFAULTS as GLOBAL_PARAM_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.algae import (
                DEFAULTS as ALGAE_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.balgae import (
                DEFAULTS as BALGAE_DEFAULTS,
            )

            composed: dict[str, float | int | bool] = {}
            # Carbon-specific kinetics (kpoc_20, kdoc_20, kpoc_theta,
            # kdoc_theta, KsOxmc, pCO2, FCO2, roc, f_pocp, f_pocb).
            composed.update(CARBON_DEFAULTS)
            # Reaeration menu (used for the CO2 atmospheric exchange term).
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
                # Sediment oxygen demand (sediment DIC release term).
                "SOD_20",
                "SOD_theta",
                "KsSOD",
            ):
                composed[k] = DOX_DEFAULTS[k]
            # POC settling velocity + hydraulic forcings.
            for k in (
                "vsoc",
                "velocity",
                "flow",
                "topwidth",
                "slope",
                "shear_velocity",
                "wind_speed",
            ):
                composed[k] = GLOBAL_VAR_DEFAULTS[k]
            # Feature flags.
            for k in (
                "use_DOX",
                "use_Algae",
                "use_Balgae",
                "use_POC",
                "use_DOC",
                "use_DIC",
                "use_POM",
                "use_SedFlux",
            ):
                composed[k] = GLOBAL_PARAM_DEFAULTS.get(k, True)
            # Algal stoichiometric ratios for DIC photosynthesis /
            # respiration coupling. v3 derives ``rca = AWc / AWa`` and
            # ``rcb = BWc / BWd`` at run time, as in Fortran
            # ``modAlgae.f90`` / ``modBenthicAlgae.f90``.
            composed["AWc"] = ALGAE_DEFAULTS["AWc"]   # mg-C raw weight
            composed["AWa"] = ALGAE_DEFAULTS["AWa"]   # ug-Chla per algal unit
            composed["BWc"] = BALGAE_DEFAULTS["BWc"]  # mg-C / g-D raw weight
            composed["BWd"] = BALGAE_DEFAULTS["BWd"]  # mg-D / g-D dry-weight
            # Sediment DIC release (g-C/m^2/d), used when use_SedFlux
            # is True.
            composed["JDIC"] = 0.0
            # Benthic-area fraction (used in the BenthicAlgae DIC
            # coupling term). v2 BenthicAlgae stores this as ``Fb``.
            composed["Fb"] = float(BALGAE_DEFAULTS.get("Fb", 1.0))
            type(self).DEFAULTS = composed

        # Merge user overrides over the composed defaults.
        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        unknown_keys = set(user_params) - set(self.DEFAULTS)
        for key in sorted(unknown_keys):
            logger.warning(
                "Carbon: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in CARBON_DEFAULTS / dox / global_vars / "
                "global_parameters / algae / balgae).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k, v in merged.items():
            setattr(self, k, v)
        validate_reaeration_options(
            "Carbon",
            self.hydraulic_reaeration_option,
            self.wind_reaeration_option,
        )
        if self.use_SedFlux and "JDIC" not in user_params:
            raise ValueError(
                "Carbon: use_SedFlux is True, so the release of DIC from the "
                "sediment is the parameter JDIC (g-C/m2/d), which is not "
                "given. Set JDIC, or set use_SedFlux to False to compute the "
                "release from the sediment oxygen demand."
            )

        # Rates of the current step. DOX multiplies
        # ``doc_dic_oxidation_rate`` by ``roc = 32/12 mg-O2/mg-C`` and uses
        # it as a sink.
        self.doc_dic_oxidation_rate: ArrayLike = 0.0
        self.poc_hydrolysis_rate: ArrayLike = 0.0

        # Carbon added by the clip at zero DIC (mg-C/L/d).
        self.dic_clip_source_rate: ArrayLike = 0.0
        self._warned_dic_clip: bool = False

        # Last pH from the free CO2 calculation, used for any cell where
        # the solver does not converge.
        self._prev_ph: ArrayLike | None = None
        self._warned_constant_fco2: bool = False

        # Diagnostics handle: a fresh v3 ``Diagnostics`` until
        # ``init_process`` overrides with the v3 Model's run-level
        # handle.
        self.diagnostics: Diagnostics = Diagnostics()

        # Coupling flags. Defaulted False so ``run`` works without an
        # explicit ``init_process`` call.
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.use_pom: bool = False
        self.use_dox: bool = False
        self.use_cbod: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None
        self.pom_process = None
        self.dox_process = None
        self.cbod_process = None

    @ProcessFactory.register("carbon")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "Carbon":
        return Carbon(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Capture cross-process refs and the run-level Diagnostics handle."""
        # Capture v3 Model's run-level Diagnostics if present.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

        # Optional couplings. Each Process is read with
        # ``hasattr/has_process`` so absent sibling Processes degrade to
        # zero source/sink contributions in ``run``.
        if hasattr(model, "has_process"):
            share_parameters(model)
            self.use_floating_algae = model.has_process("FloatingAlgae")
            self.use_benthic_algae = model.has_process("BenthicAlgae")
            self.use_pom = model.has_process("POM")
            self.use_dox = model.has_process("DOX")
            self.use_cbod = model.has_process("CBOD")
            if self.use_floating_algae:
                self.floating_algae_process = model.get_process("FloatingAlgae")
            if self.use_benthic_algae:
                self.benthic_algae_process = model.get_process("BenthicAlgae")
            if self.use_pom:
                self.pom_process = model.get_process("POM")
            if self.use_dox:
                self.dox_process = model.get_process("DOX")
            if self.use_cbod:
                self.cbod_process = model.get_process("CBOD")

            use_temperature_wind_height(self, model)

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance POC, DOC and DIC by one time step.

        Reads the states and forcings and computes the rates. POC and DOC take
        a Forward Euler step. DIC uses the mean CO2 exchange over the step
        (``_co2_exchange``). Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.
        """
        # --- State reads ---
        poc = registry.get_at_time("poc", time)
        doc = registry.get_at_time("doc", time)
        dic = registry.get_at_time("dic", time)
        t_water_c = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        # Oxygen at the start of the step, or 8.0 mg/L when the model has none.
        dox = _dox_from_registry(registry, time, poc)

        # Hydraulic and wind forcings come from the registry when present,
        # and from the constructor values otherwise.
        wind_speed = (
            registry.get_at_time("wind_speed", time)
            if "wind_speed" in registry else self.wind_speed
        )
        # Wind shelter (wind_shelter_coefficient): the same optional per-cell
        # forcing the TSM wind function consumes, threaded (with wind_speed)
        # into the CO2-reaeration kaw_20 so a sheltered cell gets reduced wind
        # for gas transfer as well as heat exchange. Absent -> 1.0 (no shelter).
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
        alkalinity = (
            registry.get_at_time("alkalinity", time)
            if "alkalinity" in registry and "FCO2" not in self.user_parameters
            else None
        )

        # --- Fused rate composition ---
        d_poc, d_doc, d_dic, components = self._change_with_components(
            poc=poc,
            doc=doc,
            dic=dic,
            t_water_c=t_water_c,
            depth=depth,
            dox=dox,
            free_co2_fraction=self._free_co2_fraction(
                registry, time, dic, t_water_c
            ),
            wind_speed=wind_speed,
            velocity=velocity,
            flow=flow,
            topwidth=topwidth,
            slope=slope,
            shear_velocity=shear_velocity,
            wind_shelter=wind_shelter,
            alkalinity=alkalinity,
        )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Names match REGISTRY_DIAGNOSTICS. DOX reads
        # ``doc_dic_oxidation_rate`` by name.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- New states ---
        dt_days = self.time_step.total_seconds() / 86400.0
        poc_new = poc + d_poc * dt_days
        doc_new = doc + d_doc * dt_days
        dic_new = dic + d_dic * dt_days

        # --- Set negative values to zero and log them ---
        poc_new = clip_negative_state(poc_new, "poc", self.diagnostics)
        doc_new = clip_negative_state(doc_new, "doc", self.diagnostics)
        dic_unclipped = dic_new
        dic_new = clip_negative_state(dic_new, "dic", self.diagnostics)
        self._record_dic_clip(dic_new - dic_unclipped, dt_days)

        # --- Persist primary outputs ---
        registry.set_at_time("poc", time, poc_new)
        registry.set_at_time("doc", time, doc_new)
        registry.set_at_time("dic", time, dic_new)

        # --- Opportunistic diagnostic registry writes ---
        # Each name is written ONLY if the user has
        # pre-registered it. Zero cost when not subscribed; lets
        # calibration / validation runs subscribe to any subset.
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        poc: ArrayLike,
        doc: ArrayLike,
        dic: ArrayLike,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        dox: ArrayLike,
        free_co2_fraction: ArrayLike | None = None,
        wind_speed: ArrayLike | None = None,
        velocity: ArrayLike | None = None,
        flow: ArrayLike | None = None,
        topwidth: ArrayLike | None = None,
        slope: ArrayLike | None = None,
        shear_velocity: ArrayLike | None = None,
        wind_shelter: ArrayLike | float = 1.0,
        alkalinity: ArrayLike | None = None,
    ) -> tuple[ArrayLike, ArrayLike, ArrayLike, dict]:
        """Compute ``(d_poc, d_doc, d_dic, components)``.

        The ``components`` dict holds the same terms that make up the net
        rates. ``alkalinity`` (mg-CaCO3/L) is given when
        ``free_co2_fraction`` was computed from it, and is None when that
        fraction is a constant.
        """
        # --- Temperature-corrected rate constants (Arrhenius / van't Hoff) ---
        kpoc_tc_value = arrhenius_correction(
            t_water_c, self.kpoc_20, self.kpoc_theta
        )
        kdoc_tc_value = arrhenius_correction(
            t_water_c, self.kdoc_20, self.kdoc_theta
        )

        # --- DOX-Monod attenuation (DOC -> DIC oxidation only) ---
        # Per Fortran ``modCarbon.f90:198`` and v1 ``processes.py:2629``,
        # DOC oxidation uses ``DOX / (KsOxmc + DOX)`` Monod attenuation.
        # POC hydrolysis does not depend on DOX in either reference.
        # Without oxygen in the model there is no limit.
        dox_attenuation = dox / (self.KsOxmc + dox) if self.use_DOX else 1.0

        # --- C:Chla and C:dry-weight ratios from the raw weights, as in
        # Fortran ``modAlgae.f90`` and v1 ``processes.py``. ---
        rca = self.AWc / self.AWa     # mg-C / ug-Chla
        rcb = self.BWc / self.BWd     # mg-C / mg-D

        # --- POC kinetic terms (mg-C/L/d) ---
        # POC hydrolysis: pure first-order (no DOX-Monod), per Fortran
        # and v1.
        poc_hydrolysis = kpoc_tc_value * poc * bool(self.use_POC)
        poc_settling = self.vsoc / depth * poc
        poc_algal_mortality = self._poc_algal_mortality(poc)
        poc_balgae_mortality = self._poc_balgae_mortality(depth, poc)

        d_poc = (
            poc_algal_mortality
            + poc_balgae_mortality
            - poc_hydrolysis
            - poc_settling
        )

        # --- DOC kinetic terms (mg-C/L/d) ---
        doc_oxidation = (
            kdoc_tc_value * doc * dox_attenuation * bool(self.use_DOC)
        )
        doc_algal_mortality = self._doc_algal_mortality(doc)
        doc_balgae_mortality = self._doc_balgae_mortality(depth, doc)
        # POM dissolution -> DOC source (mg-C/L_water/d). Zero unless
        # POM was built with ``pom_dissolution_to_doc=True``. The cache
        # ``pom_doc_source_rate`` on POM Process is in water-column
        # volumetric mg-C/L/d, with ``fcom`` (mg-C/mg-D) and ``h2/depth``
        # (sediment->water-column volume) already applied, so it is added
        # directly to dDOC/dt. Defaults to 0 when POM is absent.
        if self.use_pom and self.use_POM and self.pom_process is not None:
            pom_doc_source = getattr(
                self.pom_process, "pom_doc_source_rate", 0
            )
        else:
            pom_doc_source = 0

        d_doc = (
            poc_hydrolysis
            + doc_algal_mortality
            + doc_balgae_mortality
            + pom_doc_source
            - doc_oxidation
        )

        # --- DIC kinetic terms (mg-C/L/d) ---
        # DIC is stored in mg-C/L, and every term below is in mg-C/L/d.
        # Fortran ``modCarbon.f90:268`` divides these terms by 12000, which
        # gives mol-C/L/d. The Henry's-law term is converted from mol-C/L to
        # mg-C/L with ``MG_C_PER_MOL_C = 12 g/mol * 1000 mg/g = 12000``. See
        # ``parameter_defaults_corrections.md`` Section 1.11.
        MG_C_PER_MOL_C = 12000.0  # 12 g-C/mol * 1000 mg-C/g = mg-C per mol-C

        # CO2 atmospheric reaeration: 0.923 * ka_tc * ([CO2*]_eq - [CO2]).
        # KH is mol/L/atm; pCO2 is ppm (= 1e-6 atm). Henry's-law product
        # ``KH * pCO2 / 1e6`` is in mol-C/L; multiply by MG_C_PER_MOL_C
        # to convert to mg-C/L for unit consistency with ``FCO2 * DIC``
        # (both terms now mg-C/L; resulting rate mg-C/L/d).
        # The reaeration coefficient gets all registry forcings: wind
        # (wind_speed, wind_shelter) and hydraulics (velocity, flow,
        # topwidth, slope, shear_velocity).
        ka_tc_value = self._ka_tc(
            t_water_c, depth,
            wind_speed=wind_speed, wind_shelter=wind_shelter,
            velocity=velocity, flow=flow, topwidth=topwidth,
            slope=slope, shear_velocity=shear_velocity,
        )
        kh_co2 = henrys_k_co2(t_water_c)
        if free_co2_fraction is None:
            free_co2_fraction = self.FCO2
        if self.min_reaeration_ka > 0.0:
            ka_tc_value = np.maximum(ka_tc_value, self.min_reaeration_ka)
        warn_no_reaeration(self, ka_tc_value, depth)

        # Algal photosynthesis / respiration -> DIC source/sink.
        # Floating algae: rates are stored as ug-Chla/L/d on the
        # FloatingAlgae Process; ``rca = AWc / AWa`` is mg-C per
        # ug-Chla, so the product is in mg-C/L/d.
        algae_growth = self._floating_algae_growth_rate()
        algae_respiration = self._floating_algae_respiration_rate()
        dic_algal_resp = algae_respiration * rca
        dic_algal_photo = algae_growth * rca

        # Benthic algae: rates are g-D/m^2/d on the BenthicAlgae
        # Process; ``rcb = BWc / BWd`` is mg-C per mg-D = g-C/g-D.
        # ``rcb * balgae * Fb / depth``: g-C/m^2/d / m = g-C/m^3/d =
        # mg-C/L/d.
        balgae_growth = self._benthic_algae_growth_rate()
        balgae_respiration = self._benthic_algae_respiration_rate()
        dic_balgae_resp = balgae_respiration * rcb * self.Fb / depth
        dic_balgae_photo = balgae_growth * rcb * self.Fb / depth

        # Sediment release (mg-C/L/d). ``JDIC`` is g-C/m^2/d, and
        # g-C/m^2/d / m = mg-C/L/d. Without a sediment flux model, the
        # oxygen used by SOD returns ``1 / roc`` mg-C per mg-O2, as in
        # Fortran ``modCarbon.f90:240-244`` (which divides by 12000
        # because it writes the rate in mol-C/L/d).
        if self.use_SedFlux:
            dic_sed_release = self.JDIC / depth
        else:
            dic_sed_release = self._sod_flux(t_water_c, depth, dox) / self.roc

        # CBOD oxidation -> DIC source. Per Fortran
        # ``modCarbon.f90:262-266`` and v1 ``processes.py:2793-2814``.
        # ``cbod_oxidation_rate`` is mg-O2/L/d; dividing by ``roc =
        # 32/12 g-O2/g-C`` gives mg-C/L/d.
        if self.use_cbod and self.cbod_process is not None:
            cbod_ox_rate = getattr(
                self.cbod_process, "cbod_oxidation_rate", 0
            )
            if cbod_ox_rate is None:
                cbod_ox_rate = 0
            dic_cbod_oxidation = cbod_ox_rate / self.roc
        else:
            dic_cbod_oxidation = 0.0

        dic_source = (
            doc_oxidation
            + dic_algal_resp
            - dic_algal_photo
            + dic_balgae_resp
            - dic_balgae_photo
            + dic_cbod_oxidation
            + dic_sed_release
        )
        dt_days = self.time_step.total_seconds() / 86400.0
        co2_reaeration = self._co2_exchange(
            CO2_TO_O2_EXCHANGE * ka_tc_value,
            kh_co2 * self.pCO2 / 1.0e6 * MG_C_PER_MOL_C,
            free_co2_fraction,
            dic,
            dic_source,
            t_water_c,
            alkalinity,
            dt_days,
        )
        d_dic = dic_source + co2_reaeration

        # --- NaN guards on the rates (mirrors Nitrogen) ---
        # A state that is switched off does not change.
        d_poc = sanitize_rate(d_poc) * bool(self.use_POC)
        d_doc = sanitize_rate(d_doc) * bool(self.use_DOC)
        d_dic = sanitize_rate(d_dic)

        # --- Limit on CO2 loss to the air ---
        # The algae processes limit their uptake to the DIC present, and the
        # other terms add DIC. CO2 loss can therefore not exceed the rest of
        # the DIC in this step. The small remainder keeps round-off from
        # making DIC negative.
        shortfall = 1.0e-9 * dic - (dic + d_dic * dt_days)
        reduce = (shortfall > 0.0) & (co2_reaeration < 0.0)
        if np.any(np.asarray(reduce)):
            excess = np.minimum(shortfall / dt_days, -co2_reaeration)
            co2_reaeration = xr.where(
                reduce, co2_reaeration + excess, co2_reaeration
            )
            d_dic = xr.where(reduce, d_dic + excess, d_dic)
        d_dic = d_dic * bool(self.use_DIC)

        # --- Components dict ---
        # Names match REGISTRY_DIAGNOSTICS. NaN is replaced here because a
        # NaN would spread through DOX's rate sum and set the whole DOX rate
        # of that cell to zero. When DOC or POC is 0 the contribution is 0.
        components = {
            "poc_hydrolysis_rate": sanitize_rate(poc_hydrolysis),
            "doc_dic_oxidation_rate": sanitize_rate(doc_oxidation),
            "dic_atm_exchange_rate": sanitize_rate(co2_reaeration),
            "dic_sed_release_rate": sanitize_rate(dic_sed_release),
            "carbon_algal_resp_rate": sanitize_rate(dic_algal_resp),
            "carbon_balgae_resp_rate": sanitize_rate(dic_balgae_resp),
            "carbon_algal_photo_rate": sanitize_rate(dic_algal_photo),
            "carbon_balgae_photo_rate": sanitize_rate(dic_balgae_photo),
            "carbon_cbod_oxidation_rate": sanitize_rate(dic_cbod_oxidation),
        }
        if not self.use_DIC:
            # The remaining terms act on DIC only, which does not change.
            for name in self.REGISTRY_DIAGNOSTICS:
                if name not in ("poc_hydrolysis_rate", "doc_dic_oxidation_rate"):
                    components[name] = components[name] * 0.0

        return d_poc, d_doc, d_dic, components

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _record_dic_clip(self, added: ArrayLike, dt_days: float) -> None:
        """Store the carbon added by the zero clip and warn the first time.

        Algal uptake and CO2 loss are limited to the DIC present, so the clip
        acts only if another term removes too much DIC, such as a negative
        ``JDIC``. It then adds ``added`` (mg-C/L) that no other state
        supplied, and ``dic_clip_source_rate`` (mg-C/L/d) reports it.
        """
        self.dic_clip_source_rate = sanitize_rate(added / dt_days)
        if not self._warned_dic_clip and np.any(
            np.asarray(self.dic_clip_source_rate) > 0.0
        ):
            logger.warning(
                "Carbon: more DIC was removed than was present, and DIC was "
                "set to zero, which adds carbon. See dic_clip_source_rate. "
                "Check JDIC and the time steps of the processes."
            )
            self._warned_dic_clip = True

    def _co2_exchange(
        self,
        k: ArrayLike,
        co2_sat: ArrayLike,
        free_co2_fraction: ArrayLike,
        dic: ArrayLike,
        source: ArrayLike,
        t_water_c: ArrayLike,
        alkalinity: ArrayLike | None,
        dt_days: float,
    ) -> ArrayLike:
        """Mean rate of CO2 exchange with the air over the step (mg-C/L/d).

        ``dDIC/dt = k * (co2_sat - f * DIC) + S``, where ``S`` is the sum of
        the other DIC terms and ``f`` is the free CO2 fraction at the start of
        the step. For that ``f`` and a constant ``S`` the exact solution over
        the step is used (``mean_exchange_rate``).

        When ``f`` comes from alkalinity it changes as DIC changes. DIC then
        goes to the value at which free CO2 is ``co2_sat + S / k`` at the
        present alkalinity, and the total change is limited to that value.
        It is computed only when a cell could reach it. The total change is
        ``gain * (co2_sat + S / k - f * DIC)``, and DIC must change by at
        least the difference in CO2, so a ``gain`` of 1 or less cannot pass
        it. If ``co2_sat + S / k`` is negative, the value is 0. The exchange is
        never above ``k * co2_sat``, its rate at zero DIC.

        Args:
            k | 1/d | exchange coefficient of CO2.
            co2_sat | mg-C/L | CO2 in equilibrium with the air.
            free_co2_fraction | unitless | CO2 / DIC at the start of the step.
            dic | mg-C/L | DIC at the start of the step.
            source | mg-C/L/d | sum of the other DIC terms.
            t_water_c | deg C | water temperature.
            alkalinity | mg-CaCO3/L | None when the fraction is a constant.
            dt_days | d | time step.

        Returns:
            mg-C/L/d | positive into the water.
        """
        rate = mean_exchange_rate(
            k, co2_sat, dic, source, dt_days, free_co2_fraction
        )
        if alkalinity is None:
            return rate

        with np.errstate(divide="ignore", invalid="ignore"):
            x = k * free_co2_fraction * dt_days
            gain = xr.where(x > 0.0, -np.expm1(-x) / x, 1.0) * k * dt_days
            co2_end = co2_sat + source / k
        can_pass = ((gain > 1.0) | (co2_end < 0.0)) & (k > 0.0) & np.isfinite(k)
        if not np.any(np.asarray(can_pass)):
            return rate
        kw, k1, k2 = apparent_constants(t_water_c)
        co2_end = xr.where(can_pass, np.maximum(co2_end, 0.0), co2_sat)
        to_end = (
            dic_at_co2(co2_end, alkalinity, kw, k1, k2) - dic
        ) / dt_days
        net = rate + source
        limited = xr.where(
            to_end > 0.0,
            np.clip(net, 0.0, np.maximum(to_end, 0.0)),
            np.clip(net, np.minimum(to_end, 0.0), 0.0),
        )
        limited = np.minimum(limited - source, k * co2_sat)
        return xr.where(can_pass, limited, rate)

    def _free_co2_fraction(
        self,
        registry: VariableRegistry,
        time: datetime,
        dic: ArrayLike,
        t_water_c: ArrayLike,
    ) -> ArrayLike:
        """Fraction of DIC present as free CO2 (unitless).

        Solves the carbonate equilibrium for pH from alkalinity
        (mg-CaCO3/L), DIC (mg-C/L) and water temperature (deg C) at zero
        ionic strength, then returns ``[CO2*] / DIC``. A user value of
        ``FCO2`` takes precedence and is returned unchanged.
        """
        if "FCO2" in self.user_parameters:
            return self.FCO2
        if "alkalinity" not in registry:
            if not self._warned_constant_fco2:
                logger.warning(
                    "Carbon: no 'alkalinity' in the registry, so the free CO2 "
                    "fraction is the constant FCO2 = %s. If that is above "
                    "the true fraction, too much DIC is lost to the air. "
                    "Add the Alkalinity process or set FCO2.",
                    self.FCO2,
                )
                self._warned_constant_fco2 = True
            return self.FCO2

        alkalinity = registry.get_at_time("alkalinity", time)
        kw, k1, k2 = apparent_constants(t_water_c)
        ph, _ = solve_ph(alkalinity, dic, kw, k1, k2, prev_ph=self._prev_ph)
        self._prev_ph = ph
        return speciation(ph, 1.0, k1, k2)[0]

    def _sod_flux(
        self,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        dox: ArrayLike,
    ) -> ArrayLike:
        """Oxygen used by the sediment oxygen demand (mg-O2/L/d).

        Returns the DOX process's own flux when that process is in the
        model. Carbon runs before DOX in each step, so both use the oxygen
        value from the start of the step. Without a DOX process the flux is
        ``SOD_tc / depth`` with no oxygen limit, as in Fortran
        ``modGlobalParam.f90:249-256`` when ``use_DOX`` is off.
        """
        if self.use_dox and self.dox_process is not None:
            return self.dox_process._sod_flux(t_water_c, depth, dox)
        return SOD_tc(self.SOD_20, self.SOD_theta, t_water_c) / depth

    def _ka_tc(
        self,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        *,
        wind_speed: ArrayLike | None = None,
        velocity: ArrayLike | None = None,
        flow: ArrayLike | None = None,
        topwidth: ArrayLike | None = None,
        slope: ArrayLike | None = None,
        shear_velocity: ArrayLike | None = None,
        wind_shelter: ArrayLike | float = 1.0,
    ) -> ArrayLike:
        """Effective reaeration coefficient (1/d), temperature-corrected.

        Uses the same hydraulic and wind formulas as DOX and N2.
        """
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
        return ka_tc(
            kah_20=kah_20_value,
            kaw_20=kaw_20_value,
            kah_theta=self.kah_theta,
            kaw_theta=self.kaw_theta,
            T_water_C=t_water_c,
            depth=depth,
            min_depth=getattr(self, "min_reaeration_depth", 0.0),
        )

    # --- Floating algae coupling (rates cached on the FloatingAlgae Process) ---

    def _floating_algae_growth_rate(self) -> ArrayLike:
        if not (self.use_floating_algae and self.use_Algae):
            return 0.0
        if self.floating_algae_process is None:
            return 0.0
        return getattr(
            self.floating_algae_process, "algal_growth_rate", 0.0
        )

    def _floating_algae_respiration_rate(self) -> ArrayLike:
        if not (self.use_floating_algae and self.use_Algae):
            return 0.0
        if self.floating_algae_process is None:
            return 0.0
        return getattr(
            self.floating_algae_process, "algal_respiration_rate", 0.0
        )

    def _poc_algal_mortality(self, poc: ArrayLike) -> ArrayLike:
        """Floating algal mortality routed to POC (mg-C/L/d).

        Reads ``algal_poc_from_mortality_rate`` set by FloatingAlgae
        (``f_pocp * rca * ap_death``).
        """
        if not (self.use_floating_algae and self.use_Algae):
            return _zeros_like(poc)
        if self.floating_algae_process is None:
            return _zeros_like(poc)
        return getattr(
            self.floating_algae_process,
            "algal_poc_from_mortality_rate",
            _zeros_like(poc),
        )

    def _doc_algal_mortality(self, doc: ArrayLike) -> ArrayLike:
        """Floating algal mortality routed to DOC (mg-C/L/d).

        Reads ``algal_doc_from_mortality_rate`` set by FloatingAlgae
        (``(1 - f_pocp) * rca * ap_death``).
        """
        if not (self.use_floating_algae and self.use_Algae):
            return _zeros_like(doc)
        if self.floating_algae_process is None:
            return _zeros_like(doc)
        return getattr(
            self.floating_algae_process,
            "algal_doc_from_mortality_rate",
            _zeros_like(doc),
        )

    # --- Benthic algae coupling (rates cached on the BenthicAlgae Process) ---

    def _benthic_algae_growth_rate(self) -> ArrayLike:
        if not (self.use_benthic_algae and self.use_Balgae):
            return 0.0
        if self.benthic_algae_process is None:
            return 0.0
        return getattr(
            self.benthic_algae_process, "balgae_growth_rate", 0.0
        )

    def _benthic_algae_respiration_rate(self) -> ArrayLike:
        if not (self.use_benthic_algae and self.use_Balgae):
            return 0.0
        if self.benthic_algae_process is None:
            return 0.0
        return getattr(
            self.benthic_algae_process, "balgae_respiration_rate", 0.0
        )

    def _poc_balgae_mortality(
        self, depth: ArrayLike, poc: ArrayLike
    ) -> ArrayLike:
        """Benthic algal mortality routed to POC (mg-C/L/d).

        Reads ``balgae_poc_from_mortality_rate`` set by BenthicAlgae
        (``f_pocb * rcb * (kdb_tc * Ab * Fb * Fw) / depth``).
        """
        if not (self.use_benthic_algae and self.use_Balgae):
            return _zeros_like(poc)
        if self.benthic_algae_process is None:
            return _zeros_like(poc)
        return getattr(
            self.benthic_algae_process,
            "balgae_poc_from_mortality_rate",
            _zeros_like(poc),
        )

    def _doc_balgae_mortality(
        self, depth: ArrayLike, doc: ArrayLike
    ) -> ArrayLike:
        """Benthic algal mortality routed to DOC (mg-C/L/d).

        Reads ``balgae_doc_from_mortality_rate`` set by BenthicAlgae.
        """
        if not (self.use_benthic_algae and self.use_Balgae):
            return _zeros_like(doc)
        if self.benthic_algae_process is None:
            return _zeros_like(doc)
        return getattr(
            self.benthic_algae_process,
            "balgae_doc_from_mortality_rate",
            _zeros_like(doc),
        )


# ---------------------------------------------------------------------------
# Module-level helpers
# ---------------------------------------------------------------------------


def _dox_from_registry(
    registry: VariableRegistry,
    time: datetime,
    template: ArrayLike,
) -> ArrayLike:
    """Read DOX from the registry; use a constant when it is absent.

    The constant 8.0 mg/L is a typical surface-water saturation value.
    """
    if "oxygen_dissolved" in registry:
        return registry.get_at_time("oxygen_dissolved", time)
    if isinstance(template, xr.DataArray):
        return xr.full_like(template, _DOX_FALLBACK_MG_PER_L)
    return _DOX_FALLBACK_MG_PER_L


def _zeros_like(template: ArrayLike) -> ArrayLike:
    """Return zeros with the same dims as ``template`` (or scalar 0.0)."""
    if isinstance(template, xr.DataArray):
        return xr.zeros_like(template)
    return 0.0


