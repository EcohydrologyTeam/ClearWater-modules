"""v3 NSM1 ``DOX`` (dissolved oxygen) Process.

DOX is a sink, and partly a source, for most other processes. It reads the
rates stored by the algae, Nitrogen, Carbon and CBOD processes, so it runs
after them. Several of those processes read the state ``oxygen_dissolved``
from the start of the step.

Kinetics (mirrors v1 ``processes.py`` lines 2876-3135):

    dDOX/dt = + ka_tc * (O2sat - DOX)                 (atmospheric reaeration)
              + ApGrowth * rca * roc * (138/106 - 32/106 * ApUptakeFr_NH4)
                                                       (floating algae photosynthesis)
              - ApRespiration * rca * roc              (floating algae respiration)
              + AbGrowth * rcb * roc * Fb / depth * (138/106 - 32/106 * AbUptakeFr_NH4)
                                                       (benthic algae photosynthesis,
                                                        depth-integrated)
              - AbRespiration * rcb * roc * Fb / depth (benthic algae respiration)
              - ron * nitrification_flux_rate          (nitrification O2 sink;
                                                        flux read from
                                                        Nitrogen)
              - roc * doc_dic_oxidation_rate           (DOC -> DIC oxidation O2 sink)
              - cbod_oxidation_rate                    (CBOD oxidation: 1 mg-O2 per
                                                        mg-CBOD by definition)
              - SOD_tc / depth                         (sediment oxygen demand,
                                                        area-integrated)

Where:

* ``ka_tc`` -- ``utils.reaeration.ka_tc`` (combined hydraulic + wind
  reaeration, temperature-corrected). The exchange and the sum of the other
  terms are solved together, exactly over the step, with the other terms
  constant; see ``utils.reaeration.mean_exchange_rate``. DOX, N2 and Carbon
  share the reaeration settings; see ``parameters/shared.py``. ``run`` warns once when
  a wet cell has no reaeration. ``min_reaeration_ka`` sets a lower limit
  like ``MINKL`` in CE-QUAL-W2 (default ``0.0``, which is off).
* ``O2sat`` -- APHA / QUAL2E formulation; v1 lines 2901-2923. Requires
  ``T_water_K`` (Kelvin), ``pressure_mb`` (mb), and the empirical
  ``DOs_atm_alpha`` correction, and the salinity term of Fortran
  ``modDOX.f90:97-99``. ``salinity`` (ppt) comes from the registry, or from
  the parameter of that name, which is 0 by default. See ``dox_sat_apha``.
* ``ron = 4.57`` -- v1 default ratio of O2 mass per N nitrified
  (= 2.0 * 32.0 / 14.0). Lives in ``DOX_DEFAULTS``.
* ``roc = 32/12`` -- O2 mass per C oxidized. Lives in
  ``CARBON_DEFAULTS``; DOX composes it on the instance.
* ``rca = AWc / AWa`` -- algal C:Chla stoichiometric ratio
  (mg-C/ug-Chla). Lives in ``ALGAE_DEFAULTS`` as the raw weights;
  derived at run time (Fortran ``modAlgae.f90`` and v1
  ``processes.py:337-348`` derive the same way).
* ``rcb = BWc / BWd`` -- benthic algae C:dry-weight ratio
  (mg-C/mg-D). Lives in ``BALGAE_DEFAULTS`` as raw weights; derived
  at run time (Fortran ``modBenthicAlgae.f90``
  and v1 ``processes.py:776-786``).
* ``138/106 - 32/106 * X`` -- v1 Redfield-derived photosynthesis
  stoichiometric factor that fractionates O2 production by NH4 vs NO3
  uptake. With ``ApUptakeFr_NH4 == 1`` (all NH4) the factor is 1.0;
  with ``ApUptakeFr_NH4 == 0`` (all NO3) the factor is 138/106 ≈ 1.30,
  reflecting the extra O2 produced when reducing NO3 back to organic-N.
* ``SOD_tc`` -- ``utils.sediment.SOD_tc`` (Arrhenius-corrected SOD).
  The utility is pure Arrhenius; the Fortran ``modGlobalParam.f90:254``
  factor ``DOX / (DOX + KsSOD)`` is applied here. It drops SOD toward zero
  at low DOX, because the sediment cannot use oxygen that is not there.

Coupling: rates of the other processes are read with ``getattr(...)`` and a
default of ``0``, so an absent process contributes nothing:

* FloatingAlgae:  ``algal_growth_rate``, ``algal_respiration_rate``,
                  ``algal_nh4_uptake_fraction``
* BenthicAlgae:   ``balgae_growth_rate``, ``balgae_respiration_rate``,
                  ``balgae_nh4_uptake_fraction``
* Nitrogen:       ``nitrification_flux_rate`` (mg-N/L/d, positive
                  magnitude). DOX multiplies by ``ron`` to get the O2 sink.
* Carbon:         ``doc_dic_oxidation_rate``
* CBOD:           ``cbod_oxidation_rate``

DEFAULTS sources (v3 ``parameters.dox`` provides the DOX-specific
kinetics: ``ron``, ``KsSOD``, ``SOD_20``, ``SOD_theta``, ``kaw_20_user``,
``kah_20_user``, ``kaw_theta``, ``kah_theta``,
``hydraulic_reaeration_option``, ``wind_reaeration_option``,
``salinity``, ``wind_input_height``). DOX additionally composes onto the
instance:

* ``parameters.global_parameters``: ``pressure_mb`` (atmospheric pressure),
  ``use_NH4``, ``use_DOC``, ``use_Algae``, ``use_Balgae`` (False removes the
  matching terms from the oxygen balance), ``use_DOX`` (False leaves
  ``oxygen_dissolved`` unchanged and removes the oxygen limit on SOD)
* ``parameters.global_vars``: hydraulic forcings (``velocity``, ``flow``,
  ``topwidth``, ``slope``, ``shear_velocity``, ``wind_speed``)
* ``parameters.algae``: ``AWc``, ``AWa`` (rca = AWc / AWa)
* ``parameters.balgae``: ``BWc``, ``BWd``, ``Fb``
  (rcb = BWc / BWd)
* ``parameters.carbon``:   ``roc``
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
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)
from clearwater_modules_v3.utils.reaeration import (
    ka_tc,
    kah_20,
    kaw_20,
    mean_exchange_rate,
    validate_reaeration_options,
    warn_missing_reaeration_inputs,
    warn_no_reaeration,
    warn_unused_pressure,
)
from clearwater_modules_v3.utils.sediment import SOD_tc as sod_tc_util

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# DO saturation primitives (stateless; v1 NSM1 lines 2876-2923, APHA form)
# ---------------------------------------------------------------------------


def _kelvin(t_c: ArrayLike) -> ArrayLike:
    """deg C -> K."""
    return t_c + 273.15


def _pwv_atm(t_water_k: ArrayLike) -> ArrayLike:
    """Partial pressure of water vapor (atm), v1 ``pwv`` (lines 2878-2886)."""
    return np.exp(11.8571 - 3840.70 / t_water_k - 216961.0 / t_water_k**2)


def _do_atm_alpha(t_water_c: ArrayLike) -> ArrayLike:
    """DO-saturation atmospheric correction coefficient.

    v1 ``DOs_atm_alpha`` (lines 2890-2898). Empirical fit in degrees C
    (note: v1 docstring incorrectly labels the input as Kelvin; the
    formula and the calling site both use Celsius).
    """
    return 0.000975 - 1.426e-5 * t_water_c + 6.436e-8 * t_water_c**2


def dox_sat_apha(
    t_water_c: ArrayLike,
    pressure_mb: ArrayLike,
    salinity: ArrayLike = 0.0,
) -> ArrayLike:
    """Dissolved oxygen saturation concentration (mg-O2/L), APHA form.

    Mirrors v1 ``DOX_sat`` (lines 2901-2923) and adds the salinity term of
    Fortran ``modDOX.f90:97-99``. The uncorrected (1 atm,
    fresh water) saturation is the Benson-Krause form; the pressure
    correction multiplies by ``P_atm * (1 - p_wv/P_atm) * (1 - alpha *
    P_atm) / ((1 - p_wv) * (1 - alpha))``. The salinity term is
    ``exp(-S * (0.017674 - 10.754 / T + 2140.7 / T**2))`` with ``T`` in
    Kelvin, which is 1 in fresh water. At 20 deg C and 35 ppt it is 0.81.

    Args:
        t_water_c | deg C | water temperature.
        pressure_mb | mb | atmospheric pressure (use 1013.25 for sea level).
        salinity | ppt | salinity. Values below 0 are taken as 0.

    Returns:
        mg-O2/L | dissolved oxygen saturation concentration.
    """
    t_k = _kelvin(t_water_c)
    pressure_atm = pressure_mb * 0.000986923
    pwv_atm = _pwv_atm(t_k)
    alpha = _do_atm_alpha(t_water_c)

    # Uncorrected saturation (Benson-Krause).
    log_uncorrected = (
        -139.34410
        + 1.575701e5 / t_k
        - 6.642308e7 / (t_k**2)
        + 1.243800e10 / (t_k**3)
        - 8.621949e11 / (t_k**4)
    )
    dox_sat_uncorrected = np.exp(log_uncorrected)

    salinity_factor = np.exp(
        -np.maximum(salinity, 0.0)
        * (0.017674 - 10.754 / t_k + 2140.7 / t_k**2)
    )

    # Pressure correction.
    return (
        dox_sat_uncorrected
        * pressure_atm
        * (1.0 - pwv_atm / pressure_atm)
        * (1.0 - alpha * pressure_atm)
        / ((1.0 - pwv_atm) * (1.0 - alpha))
        * salinity_factor
    )


# ---------------------------------------------------------------------------
# DOX Process
# ---------------------------------------------------------------------------


class DOX(Process):
    """v3 NSM1 dissolved oxygen Process.

    State variable: ``oxygen_dissolved`` (mg-O2/L).

    Sources / sinks (mg-O2/L/d):

    * Atmospheric reaeration:                   ``ka_tc * (O2sat - DOX)``
    * Algal photosynthesis (floating + benthic): O2 produced, fractionated
      by the NH4 vs NO3 uptake split via the Redfield 138/106 factor.
    * Algal respiration (floating + benthic):    O2 consumed.
    * Nitrification (NH4 -> NO3):                ``ron * knit_tc * NH4 *
      (1 - exp(-KNR * DOX))`` (computed by Nitrogen)
    * DOC oxidation (DOC -> DIC):                ``roc *
      doc_dic_oxidation_rate`` from Carbon.
    * CBOD oxidation:                            ``cbod_oxidation_rate``
      from CBOD (1 mg-O2 per mg-CBOD by definition).
    * Sediment oxygen demand (SOD):              ``SOD_tc / depth``.

    Stores these rates of the current step:

    * ``self.dox_sat``                  -- saturation concentration (mg/L)
    * ``self.atm_reaeration_rate``      -- atmospheric reaeration flux (mg/L/d)
    * ``self.dox_nitrification_rate``   -- O2 sink from nitrification (mg/L/d)
    * ``self.dox_sod_rate``             -- O2 sink from SOD (mg/L/d)
    """

    # DOX reads rates from
    # Nitrogen (nitrification_flux_rate), FloatingAlgae (algal_growth_rate,
    # algal_respiration_rate, algal_nh4_uptake_fraction), BenthicAlgae
    # (balgae_growth_rate, balgae_respiration_rate, balgae_nh4_uptake_fraction),
    # Carbon (doc_dic_oxidation_rate), and CBOD (cbod_oxidation_rate).
    # Each must run BEFORE DOX in the same substep; the Model checks the
    # process order against this list.
    upstream_processes = (
        "Nitrogen", "FloatingAlgae", "BenthicAlgae", "Carbon", "CBOD",
    )

    variables = [
        "oxygen_dissolved",
        "water_temperature",
        "depth",
    ]

    # Inputs that ``run`` uses when they are in the registry. Without them it
    # uses the parameter of the same name (``pressure_mb`` for
    # ``atmospheric_pressure``) or no wind shelter.
    optional_variables = (
        "ammonium",
        "atmospheric_pressure",
        "salinity",
        "velocity",
        "flow",
        "topwidth",
        "slope",
        "shear_velocity",
        "wind_speed",
        "wind_shelter_coefficient",
    )

    # Class-level v3 defaults. Lazy-loaded on first instantiation;
    # composed from the relevant v3 parameter groups (see module
    # docstring).
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["oxygen_dissolved"]

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # ``sod_rate`` and ``dox_sod_rate`` are two names for the same
    # volumetric SOD sink (mg-O2/L/d).
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "dox_sat",
        "atm_reaeration_rate",
        "dox_nitrification_rate",
        "dox_sod_rate",
        "sod_rate",
        "dox_doc_oxidation_rate",
        "dox_cbod_oxidation_rate",
        "dox_algal_photo_rate",
        "dox_algal_resp_rate",
        "dox_balgae_photo_rate",
        "dox_balgae_resp_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        # DEFAULTS are composed from the relevant v3 parameter groups on
        # first instantiation.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.dox import (
                DEFAULTS as DOX_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_parameters import (
                DEFAULTS as GLOBAL_PARAM_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_vars import (
                DEFAULTS as GLOBAL_VAR_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.algae import (
                DEFAULTS as ALGAE_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.balgae import (
                DEFAULTS as BALGAE_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.carbon import (
                DEFAULTS as CARBON_DEFAULTS,
            )

            composed: dict[str, float | int | bool] = {}
            # DOX-specific kinetics (DOX is the canonical home of these).
            composed.update(DOX_DEFAULTS)
            # Atmospheric pressure + use_* feature flags.
            composed["pressure_mb"] = GLOBAL_PARAM_DEFAULTS["pressure_mb"]
            for k in (
                "use_NH4",
                "use_DOC",
                "use_Algae",
                "use_Balgae",
                "use_DOX",
            ):
                composed[k] = GLOBAL_PARAM_DEFAULTS.get(k, True)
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
            # Algal stoichiometry. v3 derives ``rca = AWc / AWa`` and
            # ``rcb = BWc / BWd`` at run time. The raw weights
            # ``AWc``/``BWc`` are 40 mg-C, while ``rca`` is 0.04
            # mg-C/ug-Chla and ``rcb`` is 0.4 mg-C/mg-D.
            composed["AWc"] = ALGAE_DEFAULTS["AWc"]   # mg-C raw weight
            composed["AWa"] = ALGAE_DEFAULTS["AWa"]   # ug-Chla algal unit
            # Benthic algal stoichiometry and the bottom-area fraction.
            composed["BWc"] = BALGAE_DEFAULTS["BWc"]  # mg-C / g-D raw
            composed["BWd"] = BALGAE_DEFAULTS["BWd"]  # mg-D / g-D raw
            composed["Fb"] = BALGAE_DEFAULTS.get("Fb", 0.9)
            # Carbon stoichiometry.
            composed["roc"] = CARBON_DEFAULTS["roc"]

            type(self).DEFAULTS = composed

        # Merge user overrides over the composed defaults.
        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        unknown_keys = set(user_params) - set(self.DEFAULTS)
        for key in sorted(unknown_keys):
            logger.warning(
                "DOX: unknown parameter %r in 'parameters' dict; ignoring "
                "(not in DOX_DEFAULTS / global_parameters / global_vars / "
                "algae / balgae / carbon).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k, v in merged.items():
            setattr(self, k, v)
        validate_reaeration_options(
            "DOX",
            self.hydraulic_reaeration_option,
            self.wind_reaeration_option,
        )

        # Rates of the current step.
        self.dox_sat: ArrayLike = 0.0
        self.atm_reaeration_rate: ArrayLike = 0.0
        self.dox_nitrification_rate: ArrayLike = 0.0
        self.dox_sod_rate: ArrayLike = 0.0
        # Net dDOX/dt at the current step (mg/L/d).
        self.dox_rate: ArrayLike = 0.0
        # Oxygen added by the clip at zero (mg-O2/L/d).
        self.dox_clip_source_rate: ArrayLike = 0.0
        self._warned_dox_clip: bool = False

        # Diagnostics handle (replaced by the model's run-level handle in
        # ``init_process`` if available).
        self.diagnostics = Diagnostics()

        # Coupling flags. Defaulted here so ``run`` works without an
        # explicit ``init_process`` call.
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.use_nitrogen: bool = False
        self.use_carbon: bool = False
        self.use_cbod: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None
        self.nitrogen_process = None
        self.carbon_process = None
        self.cbod_process = None
        self.n2_process = None

    @ProcessFactory.register("dox")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "DOX":
        return DOX(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Wire up sibling-process couplings and capture run-level diagnostics."""
        # Capture run-level Diagnostics if the v3 Model exposes one.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

        # Optional couplings — every sibling Process is detected via
        # ``has_process``. v2's Model also exposes this method so the
        # same code path serves both.
        has_proc = getattr(model, "has_process", None)
        if has_proc is None:
            return
        share_parameters(model)

        if model.has_process("FloatingAlgae"):
            self.use_floating_algae = True
            self.floating_algae_process = model.get_process("FloatingAlgae")
        if model.has_process("BenthicAlgae"):
            self.use_benthic_algae = True
            self.benthic_algae_process = model.get_process("BenthicAlgae")
        if model.has_process("Nitrogen"):
            self.use_nitrogen = True
            self.nitrogen_process = model.get_process("Nitrogen")
        if model.has_process("Carbon"):
            self.use_carbon = True
            self.carbon_process = model.get_process("Carbon")
        if model.has_process("CBOD"):
            self.use_cbod = True
            self.cbod_process = model.get_process("CBOD")
        if model.has_process("N2"):
            self.n2_process = model.get_process("N2")

        use_temperature_wind_height(self, model)

    # ------------------------------------------------------------------
    # Per-source helpers (each returns mg-O2/L/d; missing siblings -> 0)
    # ------------------------------------------------------------------

    def _atm_reaeration_flux(
        self,
        dox: ArrayLike,
        dox_sat: ArrayLike,
        ka_tc_value: ArrayLike,
        source: ArrayLike,
        dt_days: float,
    ) -> ArrayLike:
        """Mean atmospheric O2 reaeration over the step (mg/L/d).

        ``source`` is the sum of all other terms (mg/L/d).
        """
        return mean_exchange_rate(ka_tc_value, dox_sat, dox, source, dt_days)

    def _floating_algae_growth_flux(self) -> ArrayLike:
        """Floating-algae photosynthesis O2 source (mg/L/d). v1 ``DOX_ApGrowth``.

        ``ApGrowth * rca * roc * (138/106 - 32/106 * ApUptakeFr_NH4)``.

        Reads the cached ``algal_growth_rate`` (ug-Chla/L/d) and
        ``algal_nh4_uptake_fraction`` written by FloatingAlgae.run.
        Returns 0 when FloatingAlgae is not wired up or ``use_Algae`` is
        False.
        """
        if not (self.use_floating_algae and self.use_Algae):
            return 0
        if self.floating_algae_process is None:
            return 0
        ap_growth = getattr(
            self.floating_algae_process, "algal_growth_rate", 0
        )
        ap_uptake_fr_nh4 = getattr(
            self.floating_algae_process, "algal_nh4_uptake_fraction", 0.5
        )
        # rca: algal C:Chla stoichiometric ratio = AWc / AWa
        # (mg-C/ug-Chla). algal_growth_rate is in ug-Chla/L/d, so rca *
        # algal_growth_rate is in mg-C/L/d. Fortran ``modDOX.f90:135`` and v1
        # ``processes.py:2942-2959`` derive the ratio in the same way.
        rca = self.AWc / self.AWa
        return (
            ap_growth
            * rca
            * self.roc
            * (138.0 / 106.0 - 32.0 / 106.0 * ap_uptake_fr_nh4)
        )

    def _floating_algae_respiration_flux(self) -> ArrayLike:
        """Floating-algae respiration O2 sink (mg/L/d). v1 ``DOX_ApRespiration``.

        ``ApRespiration * rca * roc``. Reads cached
        ``algal_respiration_rate`` (ug-Chla/L/d).
        """
        if not (self.use_floating_algae and self.use_Algae):
            return 0
        if self.floating_algae_process is None:
            return 0
        ap_resp = getattr(
            self.floating_algae_process, "algal_respiration_rate", 0
        )
        # rca = AWc / AWa (Fortran modDOX.f90:136, v1
        # processes.py:2962-2977).
        rca = self.AWc / self.AWa
        return ap_resp * rca * self.roc

    def _benthic_algae_growth_flux(self, depth: ArrayLike) -> ArrayLike:
        """Benthic-algae photosynthesis O2 source (mg/L/d). v1 ``DOX_AbGrowth``.

        ``(138/106 - 32/106 * AbUptakeFr_NH4) * roc * rcb * AbGrowth * Fb / depth``.

        Reads cached ``balgae_growth_rate`` and ``balgae_nh4_uptake_fraction``.
        """
        if not (self.use_benthic_algae and self.use_Balgae):
            return 0
        if self.benthic_algae_process is None:
            return 0
        ab_growth = getattr(
            self.benthic_algae_process, "balgae_growth_rate", 0
        )
        ab_uptake_fr_nh4 = getattr(
            self.benthic_algae_process, "balgae_nh4_uptake_fraction", 0.5
        )
        # rcb: benthic algae C-to-dry-weight stoichiometric ratio =
        # BWc / BWd (mg-C/mg-D), as in Fortran ``modDOX.f90:143`` and v1
        # ``processes.py:3032-3054``.
        rcb = self.BWc / self.BWd
        return (
            (138.0 / 106.0 - 32.0 / 106.0 * ab_uptake_fr_nh4)
            * self.roc
            * rcb
            * ab_growth
            * self.Fb
            / depth
        )

    def _benthic_algae_respiration_flux(self, depth: ArrayLike) -> ArrayLike:
        """Benthic-algae respiration O2 sink (mg/L/d). v1 ``DOX_AbRespiration``.

        ``roc * rcb * AbRespiration * Fb / depth``.
        """
        if not (self.use_benthic_algae and self.use_Balgae):
            return 0
        if self.benthic_algae_process is None:
            return 0
        ab_resp = getattr(
            self.benthic_algae_process, "balgae_respiration_rate", 0
        )
        # rcb = BWc / BWd (Fortran modDOX.f90:144, v1
        # processes.py:3057-3078).
        rcb = self.BWc / self.BWd
        return self.roc * rcb * ab_resp * self.Fb / depth

    def _nitrification_flux(
        self,
        ammonium: ArrayLike,
        t_water_c: ArrayLike,
        dox: ArrayLike,
    ) -> ArrayLike:
        """Nitrification O2 sink (mg/L/d). v1 ``DOX_Nitrification`` (line 2997).

        ``ron * nitrification_flux_rate``.

        Reads ``nitrification_flux_rate`` (mg-N/L/d, positive magnitude) set
        by ``Nitrogen.run`` and multiplies by ``ron`` (O2 mass per N
        nitrified, default 4.57).

        Returns 0 when ``use_NH4`` is False or Nitrogen is not in the model,
        even if NH4 is in the registry.
        """
        if not self.use_NH4:
            return 0
        if not (self.use_nitrogen and self.nitrogen_process is not None):
            return 0
        nitrification_flux = getattr(
            self.nitrogen_process, "nitrification_flux_rate", 0
        )
        if nitrification_flux is None:
            nitrification_flux = 0
        # ``ron`` from DOX_DEFAULTS = 4.5714... (= 2 * 32 / 14).
        return self.ron * nitrification_flux

    def _doc_oxidation_flux(self) -> ArrayLike:
        """DOC -> DIC oxidation O2 sink (mg/L/d). v1 ``DOX_DOC_oxidation``.

        ``roc * doc_dic_oxidation_rate`` from the Carbon process. The v1
        function (line 3013) multiplies by ``roc`` (carbon-to-O2 ratio).

        Returns 0 when Carbon is not in the model or ``use_DOC`` is False.
        """
        if not (self.use_carbon and self.use_DOC):
            return 0
        if self.carbon_process is None:
            return 0
        doc_dic = getattr(self.carbon_process, "doc_dic_oxidation_rate", 0)
        return self.roc * doc_dic

    def _cbod_oxidation_flux(self) -> ArrayLike:
        """CBOD oxidation O2 sink (mg/L/d). v1 ``DOX_CBOD_oxidation``.

        Returns ``cbod_oxidation_rate`` directly because by definition
        1 mg-CBOD == 1 mg-O2 (CBOD is an oxygen-demand quantity).
        """
        if not self.use_cbod:
            return 0
        if self.cbod_process is None:
            return 0
        return getattr(self.cbod_process, "cbod_oxidation_rate", 0)

    def _sod_flux(
        self,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        dox: ArrayLike,
    ) -> ArrayLike:
        """Sediment oxygen demand O2 sink (mg/L/d). v1 ``DOX_SOD``.

        ``SOD_tc * DOX / (DOX + KsSOD) / depth``, where ``SOD_tc`` is
        Arrhenius-corrected ``SOD_20`` (g-O2/m^2/d). Dividing by
        ``depth`` (m) yields mg-O2/L/d (since 1 g/m^2/d / 1 m ==
        1 g/m^3/d == 1 mg/L/d).

        The factor ``DOX / (DOX + KsSOD)`` is applied here, not in
        ``utils.sediment.SOD_tc``. Matches Fortran ``modGlobalParam.f90:254``
        (``SOD_tc *= DOX / (DOX + KsSod)`` when ``use_DOX``) and v1
        ``shared.processes.SOD_tc:200``. As DOX goes to 0 the SOD sink goes
        to zero, because the sediment cannot use oxygen that is not present.
        """
        sod = sod_tc_util(self.SOD_20, self.SOD_theta, t_water_c)
        if self.use_DOX:
            sod = sod * dox / (dox + self.KsSOD)
        return sod / depth

    # ------------------------------------------------------------------
    # Forward-Euler integrator
    # ------------------------------------------------------------------

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance oxygen by one time step.

        Reads the states and forcings, computes the rates, and solves the
        exchange with the air together with the other terms, which are
        constant over the step. Rates that other processes read are stored on
        ``self``, and any diagnostic name present in the registry is updated.

        A negative result is set to zero and logged. The other processes have
        then used more oxygen than there was, and ``dox_clip_source_rate``
        (mg-O2/L/d) reports the difference.

        With ``use_DOX`` False, ``oxygen_dissolved`` is left unchanged.

        Reads (at ``t = time``):
        * ``oxygen_dissolved`` (mg-O2/L)
        * ``water_temperature`` (deg C)
        * ``depth`` (m)
        * ``ammonium`` (mg-N/L) — optional; falls back to 0 when absent.
        * ``atmospheric_pressure`` (mb) — optional; falls back to
          ``self.pressure_mb``.
        * ``salinity`` (ppt) — optional; falls back to ``self.salinity``.
        * ``velocity``, ``flow``, ``topwidth``, ``slope``,
          ``shear_velocity``, ``wind_speed`` — optional; each falls back to
          the parameter of the same name. ``run`` warns once when the
          selected reaeration formula needs one that nobody supplied.

        Writes (at ``t = time``):
        * ``oxygen_dissolved`` (mg-O2/L) — in-place state update.
        * Each diagnostic in ``REGISTRY_DIAGNOSTICS`` — only
          if the user has pre-registered it.
        """
        # --- State and forcing reads ---
        dox = registry.get_at_time("oxygen_dissolved", time)
        t_water_c = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        # Optional inputs.
        if "ammonium" in registry:
            ammonium = registry.get_at_time("ammonium", time)
        else:
            # Zero-NH4 fallback: nitrification flux is 0 regardless of DOX.
            ammonium = xr.zeros_like(dox) if hasattr(dox, "dims") else 0.0
        if "atmospheric_pressure" in registry:
            pressure_mb = registry.get_at_time("atmospheric_pressure", time)
            warn_unused_pressure(self, pressure_mb)
        else:
            pressure_mb = self.pressure_mb

        # Hydraulic and wind forcings come from the registry when present,
        # and from the constructor values (defaults in
        # ``parameters/global_vars.py``) otherwise. The Temperature process
        # reads the same registry ``wind_speed``.
        wind_speed = (
            registry.get_at_time("wind_speed", time)
            if "wind_speed" in registry else self.wind_speed
        )
        # Wind shelter (wind_shelter_coefficient): the same optional per-cell
        # forcing the TSM wind function consumes. Threaded into kaw_20 so a
        # sheltered cell gets reduced wind for gas transfer as well as heat
        # exchange (CE-QUAL-W2 applies WSC once to drive both). Absent -> 1.0
        # (no shelter), preserving prior numerical output.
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

        salinity = (
            registry.get_at_time("salinity", time)
            if "salinity" in registry else self.salinity
        )
        warn_missing_reaeration_inputs(self, registry)

        # --- Fused rate composition ---
        delta_dox, rate, components = self._change_with_components(
            dox=dox,
            t_water_c=t_water_c,
            depth=depth,
            ammonium=ammonium,
            pressure_mb=pressure_mb,
            wind_speed=wind_speed,
            velocity=velocity,
            flow=flow,
            topwidth=topwidth,
            slope=slope,
            shear_velocity=shear_velocity,
            wind_shelter=wind_shelter,
            salinity=salinity,
        )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Names match REGISTRY_DIAGNOSTICS.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])
        # Net-rate cache retained for downstream debugging (not exposed
        # via REGISTRY_DIAGNOSTICS, because it is the integrator's own
        # argument).
        self.dox_rate = rate

        # --- New state ---
        dox_new = dox + delta_dox if self.use_DOX else dox
        dox_unclipped = dox_new

        # Set negative values to zero and log them.
        # ``clip_negative_state`` accepts non-DataArray input and no
        # diagnostics.
        dox_new = clip_negative_state(dox_new, "oxygen_dissolved", self.diagnostics)
        self._record_dox_clip(dox_new - dox_unclipped)

        # --- Persist primary state ---
        registry.set_at_time("oxygen_dissolved", time, dox_new)

        # --- Opportunistic diagnostic registry writes ---
        # Each name is written ONLY if the user has
        # pre-registered it. Zero cost when not subscribed.
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

        # Total dissolved gas needs oxygen and N2 at the same time. N2 usually
        # runs before DOX, so its value is renewed with the new oxygen.
        if self.n2_process is not None:
            self.n2_process.update_total_dissolved_gas(time, registry)

    def _record_dox_clip(self, added: ArrayLike) -> None:
        """Store the oxygen added by the zero clip and warn the first time.

        ``added`` (mg-O2/L) is oxygen that the sinks used beyond what was
        present and what came from the air. Cells without water are left out.
        """
        dt_days = self.time_step.total_seconds() / 86400.0
        rate = sanitize_rate(added / dt_days)
        dry = getattr(self.diagnostics, "dry_cells", None)
        if dry is not None and np.shape(dry) == np.shape(rate):
            rate = xr.where(np.asarray(dry), 0.0, rate)
        self.dox_clip_source_rate = rate
        if not self._warned_dox_clip and np.any(np.asarray(rate) > 0.0):
            logger.warning(
                "DOX: the oxygen sinks used more oxygen than was present, and "
                "oxygen was set to zero, which adds oxygen. See "
                "dox_clip_source_rate. A shorter time step reduces this."
            )
            self._warned_dox_clip = True

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        dox: ArrayLike,
        t_water_c: ArrayLike,
        depth: ArrayLike,
        ammonium: ArrayLike,
        pressure_mb: ArrayLike,
        wind_speed: ArrayLike | None = None,
        velocity: ArrayLike | None = None,
        flow: ArrayLike | None = None,
        topwidth: ArrayLike | None = None,
        slope: ArrayLike | None = None,
        shear_velocity: ArrayLike | None = None,
        wind_shelter: ArrayLike | float = 1.0,
        salinity: ArrayLike | None = None,
    ) -> tuple[ArrayLike, ArrayLike, dict]:
        """Compute ``(delta_dox, rate, components)``.

        The ``components`` dict holds the same terms that make up the net
        rate.
        ``delta_dox`` is the change over the step, ``rate * dt_days``
        (mg-O2/L). ``rate`` is the mean net rate over the step in mg-O2/L/d.
        Both are returned so ``run`` can apply the increment and store
        ``rate`` on ``self.dox_rate``.

        The hydraulic and wind arguments take registry values from
        ``run()``. One that is ``None`` uses the constructor value.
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
        if salinity is None:
            salinity = self.salinity
        # --- O2 saturation (APHA / Benson-Krause) ---
        dox_sat = dox_sat_apha(t_water_c, pressure_mb, salinity)

        # --- Effective reaeration coefficient ka_tc (1/d) ---
        # Mirrors the N2 fast path: when both menu options are
        # user-defined (==1) and both user values are zero, ``ka_tc``
        # is identically zero and we short-circuit to avoid the
        # numpy.select shape quirk in ``utils.reaeration.kah_20``.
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

        # ``min_reaeration_ka`` (default 0.0, which is off) is a lower limit,
        # like ``MINKL`` in CE-QUAL-W2.
        if self.min_reaeration_ka > 0.0:
            ka_tc_value = np.maximum(ka_tc_value, self.min_reaeration_ka)
        warn_no_reaeration(self, ka_tc_value, depth)

        # --- Compute per-source / per-sink fluxes (mg/L/d) ---
        # Each sub-flux is individually sanitized so that a NaN at a single
        # cell in one term cannot poison the entire ``rate`` array via the
        # subsequent sum. Without this, a stale NaN in (e.g.) the cached
        # ``balgae_growth_rate`` at a newly-wet cell — where benthic algae
        # density is 0 and the rate should be 0 — produces ``0 + ... + NaN
        # = NaN`` for the whole cell, which ``sanitize_rate`` then drops to
        # 0, leaving DOX integration as ``dox + 0 = dox`` and freezing the
        # cell at IC indefinitely. Sanitizing per sub-flux preserves the
        # contributions of the well-behaved terms.
        algal_grow = sanitize_rate(self._floating_algae_growth_flux())
        algal_resp = sanitize_rate(self._floating_algae_respiration_flux())
        balgae_grow = sanitize_rate(self._benthic_algae_growth_flux(depth))
        balgae_resp = sanitize_rate(self._benthic_algae_respiration_flux(depth))
        nitr_sink  = sanitize_rate(self._nitrification_flux(ammonium, t_water_c, dox))
        doc_sink   = sanitize_rate(self._doc_oxidation_flux())
        cbod_sink  = sanitize_rate(self._cbod_oxidation_flux())
        sod_sink   = sanitize_rate(self._sod_flux(t_water_c, depth, dox))

        # --- Net rate (mg/L/d). Mirrors v1 ``dDOXdt`` (line 3119) ---
        source = (
            algal_grow
            - algal_resp
            + balgae_grow
            - balgae_resp
            - nitr_sink
            - doc_sink
            - cbod_sink
            - sod_sink
        )
        dt_days = self.time_step.total_seconds() / 86400.0
        atm_reaer = sanitize_rate(
            self._atm_reaeration_flux(dox, dox_sat, ka_tc_value, source, dt_days)
        )
        rate = atm_reaer + source

        # NaN/inf guard (final defense-in-depth, in addition to per-sub-flux
        # sanitization above). Catches any residual NaN from the sum.
        rate = sanitize_rate(rate)

        # --- Change over the step (caller applies as ``dox + delta_dox``) ---
        delta_dox = rate * dt_days

        # --- Components dict ---
        # ``sod_rate`` is exposed as an alias for ``dox_sod_rate`` (the
        # volumetric SOD sink in mg-O2/L/d). Both names map to the
        # same sanitized value.
        components = {
            "dox_sat": dox_sat,
            "atm_reaeration_rate": atm_reaer,
            "dox_nitrification_rate": nitr_sink,
            "dox_sod_rate": sod_sink,
            "sod_rate": sod_sink,
            "dox_doc_oxidation_rate": doc_sink,
            "dox_cbod_oxidation_rate": cbod_sink,
            "dox_algal_photo_rate": algal_grow,
            "dox_algal_resp_rate": algal_resp,
            "dox_balgae_photo_rate": balgae_grow,
            "dox_balgae_resp_rate": balgae_resp,
        }

        return delta_dox, rate, components
