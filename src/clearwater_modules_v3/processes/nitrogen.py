from datetime import timedelta, datetime
import logging

import numpy as np
import xarray as xr

from clearwater_modules_v3.parameters.shared import share_parameters
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.fractions import check_fraction
from clearwater_modules_v3.utils.numerics import clip_negative_state
from clearwater_modules_v3.utils.wet_cells import zero_in_dry_cells

logger = logging.getLogger(__name__)


from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


# v2 keyword arguments that have no term in the NSM1 nitrogen equations, and
# what to use instead.
_REMOVED_ARGUMENTS: dict[str, str] = {
    "ammonium_decay_rate": "ammonium is lost by nitrification; set nitrification_rate (knit_20)",
    "ammonium_decay_theta": "ammonium is lost by nitrification; set nitrification_theta (knit_theta)",
    "settling_velocity": "set 'vson_20' in 'parameters' for organic nitrogen, or the settling velocity of FloatingAlgae",
    "death_rate": "set the death rate of FloatingAlgae",
    "float_algea_faction_uptake_from_nitrate": "the uptake fraction is calculated each step; set 'PN' in 'parameters' for the ammonium preference",
}


class Nitrogen(Process):
    """v3 NSM1 Nitrogen Process.

    States: ammonium, nitrate and organic nitrogen (mg-N/L), advanced with
    additive Forward Euler in days.

    ``NITROGEN_DEFAULTS`` is the class attribute ``DEFAULTS`` and is merged
    with the ``parameters`` dict at construction; each merged key becomes a
    ``self.<name>`` attribute.

    The v2 keyword arguments that set an NSM1 parameter
    (``nitrification_rate``, ``denitrification_rate``,
    ``floating_algae_preference_factor``, etc.) are also accepted. Any other
    keyword argument raises ``TypeError``.

    With ``use_OrgN=False`` the organic nitrogen state is not changed, and the
    nitrogen of dead algae goes directly to ammonium.
    """

    variables = [
        "nitrate",
        "ammonium",
        "organic_nitrogen",
        "oxygen_dissolved",
        "water_temperature",
        "depth",
    ]

    # Class-level v3 defaults, loaded on first instantiation; see the
    # module-level note about the circular import.
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["ammonium", "nitrate", "organic_nitrogen"]

    # Processes whose rates Nitrogen reads in ``run``. Those in the model must
    # be listed before Nitrogen.
    upstream_processes = ("FloatingAlgae", "BenthicAlgae")

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # DOX, Alkalinity and N2 read ``nitrification_flux_rate`` and
    # ``denitrification_flux_rate`` by name.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "nitrification_flux_rate",
        "denitrification_flux_rate",
        "nh4_from_bed",
        "no3_from_bed_denit",
        "orgn_hydrolysis_rate",
        "orgn_settling_rate",
        "nh4_algal_growth_rate",
        "no3_algal_growth_rate",
        "nh4_algal_resp_rate",
        "nh4_balgae_resp_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
        denitrification_rate: ArrayLike | None = None,
        denitrification_theta: ArrayLike | None = None,
        nitrification_rate: ArrayLike | None = None,
        nitrification_theta: ArrayLike | None = None,
        sediment_denitrification_rate: ArrayLike | None = None,
        sediment_denitrification_theta: ArrayLike | None = None,
        sediment_ammonium_release_rate: ArrayLike | None = None,
        sediment_ammonium_release_theta: ArrayLike | None = None,
        floating_algae_preference_factor: ArrayLike | None = None,
        nitrification_oxygen_inhibition_factor: ArrayLike | None = None,
        **unsupported,
    ) -> None:
        for name in unsupported:
            advice = _REMOVED_ARGUMENTS.get(name)
            raise TypeError(
                f"Nitrogen: {name!r} is not an argument of this process"
                + (f"; {advice}." if advice else ".")
            )

        Process.__init__(self, time_step)

        # --- Parameter merge (DEFAULTS + user overrides) ---
        # Unknown keys log a warning, so that YAML typos are visible.
        # NITROGEN_DEFAULTS is loaded here because of the circular import.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.nitrogen import DEFAULTS as NITROGEN_DEFAULTS
            type(self).DEFAULTS = NITROGEN_DEFAULTS

        user_params = parameters or {}
        self.user_parameters = dict(user_params)

        # ``run`` applies ammonium_from_bed and nitrate_bed_denitrification
        # whatever ``use_SedFlux`` is; both are zero with the defaults
        # ``rnh4_20 = 0`` and ``vno3_20 = 0``. ``use_SedFlux=True`` asks for a
        # sediment diagenesis model, which is outside the scope of NSM1, so
        # raise an error. See Section 2.1 of
        # parameter_defaults_corrections.md.
        if user_params.get("use_SedFlux", False):
            raise NotImplementedError(
                "Nitrogen: use_SedFlux=True asks for a sediment diagenesis "
                "model, which is outside the scope of this process. Set "
                "rnh4_20 and vno3_20 for constant sediment exchange rates, "
                "without use_SedFlux. See parameter_defaults_corrections.md "
                "Section 2.1."
            )

        unknown_keys = set(user_params) - set(self.DEFAULTS) - {"use_SedFlux"}
        for key in sorted(unknown_keys):
            logger.warning(
                "Nitrogen: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in NITROGEN_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k in unknown_keys | {"use_SedFlux"}:
            merged.pop(k, None)
        for k, v in merged.items():
            setattr(self, k, v)
        check_fraction("Nitrogen", "f_nh4_mortality", self.f_nh4_mortality)

        # --- Older v2 keyword arguments ---
        # The kinetic methods read the DEFAULTS names (``self.knit_20``,
        # ``self.kdnit_20``, ``self.rnh4_20``, etc.). An older keyword
        # argument defaults to ``None`` and overrides the DEFAULTS value only
        # when the caller gives it.
        #
        # Older keyword argument -> DEFAULTS key:
        #   nitrification_rate                       -> knit_20
        #   nitrification_theta                      -> knit_theta
        #   denitrification_rate                     -> kdnit_20
        #   denitrification_theta                    -> kdnit_theta
        #   sediment_ammonium_release_rate           -> rnh4_20
        #   sediment_ammonium_release_theta          -> rnh4_theta
        #   sediment_denitrification_rate            -> vno3_20
        #   sediment_denitrification_theta           -> vno3_theta
        #   nitrification_oxygen_inhibition_factor   -> KNR
        #   floating_algae_preference_factor         -> PN
        _legacy_to_defaults = {
            "nitrification_rate": ("knit_20", nitrification_rate),
            "nitrification_theta": ("knit_theta", nitrification_theta),
            "denitrification_rate": ("kdnit_20", denitrification_rate),
            "denitrification_theta": ("kdnit_theta", denitrification_theta),
            "sediment_ammonium_release_rate": ("rnh4_20", sediment_ammonium_release_rate),
            "sediment_ammonium_release_theta": ("rnh4_theta", sediment_ammonium_release_theta),
            "sediment_denitrification_rate": ("vno3_20", sediment_denitrification_rate),
            "sediment_denitrification_theta": ("vno3_theta", sediment_denitrification_theta),
            "nitrification_oxygen_inhibition_factor": ("KNR", nitrification_oxygen_inhibition_factor),
            "floating_algae_preference_factor": ("PN", floating_algae_preference_factor),
        }
        for legacy_name, (defaults_key, legacy_value) in _legacy_to_defaults.items():
            if legacy_value is not None:
                # User explicitly supplied the legacy kwarg; sync both
                # naming schemes onto the same value.
                setattr(self, legacy_name, legacy_value)
                setattr(self, defaults_key, legacy_value)
                self.user_parameters[defaults_key] = legacy_value
            else:
                # Legacy kwarg not supplied; keep DEFAULTS-key value and
                # mirror it onto the legacy attribute for back-compat
                # with any caller still reading the legacy name.
                setattr(self, legacy_name, getattr(self, defaults_key))

        # Attributes for algal uptake, taken from ``ALGAE_DEFAULTS`` and
        # ``BALGAE_DEFAULTS``. A caller can set them on the instance after
        # construction.
        from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS
        from clearwater_modules_v3.parameters.balgae import DEFAULTS as BALGAE_DEFAULTS
        # AWn / BWn / AWa are raw stoichiometric weights "per stoichiometric
        # unit", not concentration ratios. The mg-N/ug-Chla ratio is
        # rna = AWn/AWa, and the mg-N/mg-D mass fraction is rnb = BWn/BWd.
        # Using AWn directly as mg-N/ug-Chla would overstate algal N by
        # AWa = 1000x.
        self.floating_algae_nitrogen_weight = ALGAE_DEFAULTS["AWn"]      # mg-N per stoichiometric unit
        self.benthic_algae_nitrogen_weight = BALGAE_DEFAULTS["BWn"]      # mg-N per stoichiometric unit
        self.algal_chlorophyll = ALGAE_DEFAULTS["AWa"]                   # ug-Chla per stoichiometric unit

        # Diagnostics for values set to zero. ``init_process`` replaces this
        # with the Model's run-level Diagnostics; code that calls ``run``
        # without a Model keeps this local instance.
        from clearwater_modules_v3.utils.numerics import Diagnostics
        self.diagnostics = Diagnostics()

        # Rates of the current step, read by other processes (N2
        # denitrification source, DOX nitrification O2 sink, Alkalinity).
        # Set to 0 here so they can be read before Nitrogen.run.
        self.nitrification_flux_rate: ArrayLike = 0.0
        self.denitrification_flux_rate: ArrayLike = 0.0

    @ProcessFactory.register("nitrogen")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "Nitrogen":
        return Nitrogen(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        share_parameters(model)
        self.use_floating_algae = model.has_process("FloatingAlgae")
        self.use_benthic_algae = model.has_process("BenthicAlgae")

        if self.use_floating_algae:
            self.floating_algae_process = model.get_process("FloatingAlgae")
        if self.use_benthic_algae:
            self.benthic_algae_process = model.get_process("BenthicAlgae")

        # Use the Model's run-level Diagnostics for clip events. A model
        # without that attribute leaves the local instance in place.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run the Nitrogen process for one time step.

        Reads the states and forcings, computes the rates, and takes one
        Forward Euler step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.
        """
        # --- State and forcing reads ---
        nitrate = registry.get_at_time("nitrate", time)
        ammonium = registry.get_at_time("ammonium", time)
        temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)
        oxygen_dissolved = registry.get_at_time("oxygen_dissolved", time)

        # OrgN may be absent from a v2 registry. ``None`` has the same effect
        # as ``use_OrgN=False``.
        organic_nitrogen = (
            registry.get_at_time("organic_nitrogen", time)
            if "organic_nitrogen" in registry
            else None
        )

        # --- Fused rate composition ---
        # Division by the depth of a dry cell is undefined; those rates are
        # set to 0.
        with np.errstate(divide="ignore", invalid="ignore"):
            ammonium_rate, nitrate_rate, orgn_rate, components = (
                self._change_with_components(
                    nitrate=nitrate,
                    ammonium=ammonium,
                    organic_nitrogen=organic_nitrogen,
                    temperature=temperature,
                    depth=depth,
                    oxygen_dissolved=oxygen_dissolved,
                )
            )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Names match REGISTRY_DIAGNOSTICS.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days ---
        dt_days = self.time_step.total_seconds() / 86400.0
        ammonium_new = ammonium + ammonium_rate * dt_days
        nitrate_new = nitrate + nitrate_rate * dt_days

        # --- Set negative values to zero and log them ---
        ammonium_new = clip_negative_state(ammonium_new, "ammonium", self.diagnostics)
        nitrate_new = clip_negative_state(nitrate_new, "nitrate", self.diagnostics)

        # --- Persist primary outputs ---
        registry.set_at_time("ammonium", time, ammonium_new)
        registry.set_at_time("nitrate", time, nitrate_new)
        if self._has_organic_nitrogen(organic_nitrogen):
            organic_nitrogen_new = clip_negative_state(
                organic_nitrogen + orgn_rate * dt_days,
                "organic_nitrogen",
                self.diagnostics,
            )
            registry.set_at_time("organic_nitrogen", time, organic_nitrogen_new)

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _has_organic_nitrogen(self, organic_nitrogen: ArrayLike | None) -> bool:
        """True when organic nitrogen is supplied and ``use_OrgN`` is on."""
        return self.use_OrgN and organic_nitrogen is not None

    def _change_with_components(
        self,
        *,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
        organic_nitrogen: ArrayLike,
        temperature: ArrayLike,
        depth: ArrayLike,
        oxygen_dissolved: ArrayLike,
    ) -> tuple[ArrayLike, ArrayLike, ArrayLike, dict]:
        """Compute ``(ammonium_rate, nitrate_rate, orgn_rate, components)``.

        The sub-flux helpers (``ammonium_nitrification``,
        ``nitrate_denitrification``, ``ammonium_from_bed``,
        ``nitrate_bed_denitrification``,
        ``organic_nitrogen_to_ammonium_hydrolysis``,
        ``organic_nitrogen_settling`` and the algal terms) are pure
        functions. They are called here for the ``components`` dict, and
        again by ``change_ammonium``, ``change_nitrate`` and
        ``change_organic_nitrogen``, which gives the same values.
        """
        # --- Fluxes read by DOX, Alkalinity and N2 ---
        nitrification_flux = self.ammonium_nitrification(
            ammonium,
            temperature,
            oxygen_dissolved,
        )
        denitrification_flux = self.nitrate_denitrification(
            oxygen_dissolved,
            self.KsOxdn,
            nitrate,
            temperature,
        )

        # --- Net rate of each state ---
        ammonium_rate = self.change_ammonium(
            nitrate,
            ammonium,
            temperature,
            depth,
            oxygen_dissolved,
            organic_nitrogen=organic_nitrogen,
        )
        nitrate_rate = self.change_nitrate(
            nitrate,
            ammonium,
            temperature,
            depth,
            oxygen_dissolved,
        )
        orgn_rate = self.change_organic_nitrogen(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
            depth=depth,
        )

        # --- Sub-fluxes for the components dict ---
        # Each is a pure-function recompute mirroring what the change_*
        # methods invoke internally; same arguments → identical values.
        nh4_from_bed = self.ammonium_from_bed(depth=depth, temperature=temperature)
        no3_from_bed_denit = self.nitrate_bed_denitrification(
            depth, nitrate, temperature
        )
        orgn_hydrolysis = self.organic_nitrogen_to_ammonium_hydrolysis(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
        )
        orgn_settling = self.organic_nitrogen_settling(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
            depth=depth,
        )

        # Algal NH4 / NO3 coupling diagnostics (sums of floating +
        # benthic). The change_ammonium / change_nitrate methods sum
        # the per-source contributions internally; we mirror that sum
        # here so the components dict carries the consumer-visible
        # totals. Float / benthic per-source values stay accessible via
        # the per-source attribute caches on FloatingAlgae / BenthicAlgae.
        nh4_algal_resp = self.ammonium_floating_respiration()
        nh4_balgae_resp = self.ammonium_benthic_respiration()
        nh4_algal_growth = (
            self.ammonium_floating_growth() + self.ammonium_benthic_growth()
        )

        if self.use_floating_algae:
            float_algae_growth = getattr(
                self.floating_algae_process, "algal_growth_rate", 0
            )
        else:
            float_algae_growth = 0
        if self.use_benthic_algae:
            benthic_algae_growth = getattr(
                self.benthic_algae_process, "balgae_growth_rate", 0
            )
        else:
            benthic_algae_growth = 0
        no3_algal_growth = (
            self.nitrate_uptake_floating_algae(nitrate, ammonium, float_algae_growth)
            + self.nitrate_uptake_benthic_algae(
                nitrate, ammonium, benthic_algae_growth, depth
            )
        )

        components = {
            "nitrification_flux_rate": nitrification_flux,
            "denitrification_flux_rate": denitrification_flux,
            "nh4_from_bed": nh4_from_bed,
            "no3_from_bed_denit": no3_from_bed_denit,
            "orgn_hydrolysis_rate": orgn_hydrolysis,
            "orgn_settling_rate": orgn_settling,
            "nh4_algal_growth_rate": nh4_algal_growth,
            "no3_algal_growth_rate": no3_algal_growth,
            "nh4_algal_resp_rate": nh4_algal_resp,
            "nh4_balgae_resp_rate": nh4_balgae_resp,
        }
        components = {
            name: zero_in_dry_cells(rate, depth)
            for name, rate in components.items()
        }

        return ammonium_rate, nitrate_rate, orgn_rate, components

    def change_ammonium(
        self,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
        temperature: ArrayLike,
        depth: ArrayLike,
        oxygen_dissolved: ArrayLike,
        organic_nitrogen: ArrayLike | None = None,
    ) -> None:
        # OrgN -> NH4 hydrolysis source (v1 OrgN_NH4_Decay), with the nitrogen
        # of dead algae that goes directly to NH4.
        orgn_to_nh4 = self.organic_nitrogen_to_ammonium_hydrolysis(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
        )

        # v1 processes.py:1584, Fortran modNitrogen.f90:296.
        rate = (
            -self.ammonium_nitrification(
                ammonium,
                temperature,
                oxygen_dissolved,
            )
            + self.ammonium_from_bed(
                depth=depth,
                temperature=temperature,
            )
            + self.ammonium_floating_respiration()
            - self.ammonium_floating_growth()
            + self.ammonium_benthic_respiration()
            - self.ammonium_benthic_growth()
            + orgn_to_nh4
        )
        return zero_in_dry_cells(rate, depth)

    def ammonium_floating_respiration(self) -> ArrayLike:
        if not self.use_floating_algae:
            return 0
        return self.floating_algae_process.ammonium_respiration()

    def ammonium_benthic_respiration(self) -> ArrayLike:
        if not self.use_benthic_algae:
            return 0
        return self.benthic_algae_process.ammonium_respiration()

    def ammonium_floating_growth(self) -> ArrayLike:
        if not self.use_floating_algae:
            return 0
        return self.floating_algae_process.ammonium_growth()

    def ammonium_benthic_growth(self) -> ArrayLike:
        if not self.use_benthic_algae:
            return 0
        return self.benthic_algae_process.ammonium_growth()

    def change_nitrate(
        self,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
        temperature: ArrayLike,
        depth: ArrayLike,
        oxygen_dissolved: ArrayLike,
    ) -> None:
        # Algal growth rates stored by FloatingAlgae / BenthicAlgae. They
        # are 0 when the algae process is off or has not run yet.
        if self.use_floating_algae:
            float_algae_growth = getattr(
                self.floating_algae_process, "algal_growth_rate", 0
            )
        else:
            float_algae_growth = 0
        if self.use_benthic_algae:
            benthic_algae_growth = getattr(
                self.benthic_algae_process, "balgae_growth_rate", 0
            )
        else:
            benthic_algae_growth = 0

        rate = (
            self.ammonium_nitrification(
                ammonium,
                temperature,
                oxygen_dissolved,
            )
            - self.nitrate_denitrification(
                oxygen_dissolved,
                # Half-saturation O2 from ``KsOxdn`` (NITROGEN_DEFAULTS).
                self.KsOxdn,
                nitrate,
                temperature,
            )
            - self.nitrate_bed_denitrification(
                depth,
                nitrate,
                temperature,
            )
            - self.nitrate_uptake_floating_algae(
                nitrate,
                ammonium,
                float_algae_growth,
            )
            - self.nitrate_uptake_benthic_algae(
                nitrate,
                ammonium,
                benthic_algae_growth,
                depth,
            )
        )
        return zero_in_dry_cells(rate, depth)

    def ammonium_from_bed(self, depth: ArrayLike, temperature: ArrayLike) -> ArrayLike:
        # ``rnh4_20`` defaults to 0, as in v1 and Fortran.
        rate = arrhenius_correction(
            temperature,
            self.rnh4_20,
            self.rnh4_theta,
        )
        return rate / depth

    def ammonium_nitrification(
        self,
        ammonium: ArrayLike,
        temperature: ArrayLike,
        oxygen_dissolved: ArrayLike,
    ) -> ArrayLike:
        # Defaults ``knit_20=0.1`` and ``knit_theta=1.083``, as in v1 and
        # Fortran.
        rate_corrected = arrhenius_correction(
            temperature, self.knit_20, self.knit_theta
        )

        return (
            ammonium * rate_corrected * self.nitrification_inhibition(oxygen_dissolved)
        )

    def nitrate_denitrification(
        self,
        dissolved_oxygen: ArrayLike,
        half_saturation_oxygen: ArrayLike,
        nitrate: ArrayLike,
        temperature: ArrayLike,
    ) -> ArrayLike:
        # First-order loss of nitrate in the water column, reduced by oxygen.
        # ``kdnit_20`` is the rate (1/d) at 20 C without oxygen. The factor
        # 1 - O2/(O2 + K) equals K/(K + O2) of Bowie and others (1985,
        # Table 5-4).
        rate_corrected = arrhenius_correction(
            temperature, self.kdnit_20, self.kdnit_theta
        )

        rate = (
            nitrate
            * rate_corrected
            * (1.0 - (dissolved_oxygen / (dissolved_oxygen + half_saturation_oxygen)))
        )

        # 0 / 0 when both the oxygen and its half-saturation value are 0: no
        # oxygen is present, so there is no inhibition (modNitrogen.f90:309).
        no_oxygen = (dissolved_oxygen + half_saturation_oxygen) == 0.0
        if np.any(np.asarray(no_oxygen)):
            where = xr.where if isinstance(rate, xr.DataArray) else np.where
            rate = where(no_oxygen, nitrate * rate_corrected, rate)
        return rate

    def nitrate_bed_denitrification(
        self,
        depth: ArrayLike,
        nitrate: ArrayLike,
        temperature: ArrayLike,
    ) -> ArrayLike:
        # ``vno3_20`` defaults to 0, as in v1 and Fortran.
        rate_corrected = arrhenius_correction(
            temperature,
            self.vno3_20,
            self.vno3_theta,
        )

        return nitrate * rate_corrected / depth

    def nitrate_uptake_floating_algae(
        self, nitrate: ArrayLike, ammonium: ArrayLike, algea_growth_rate: ArrayLike
    ) -> ArrayLike:
        """v1 NO3_ApGrowth: ApUptakeFr_NO3 * rna * ApGrowth (mg-N/L/d).

        The NO3 uptake fraction is ``1 - algal_nh4_uptake_fraction``, read
        from FloatingAlgae each step, so NH4 and NO3 uptake sum exactly to
        ``rna * ApGrowth``. Matches v1 ``processes.py:1675`` and Fortran
        ``modNitrogen.f90:321``.
        """
        if not self.use_floating_algae:
            return 0.0

        # Dynamic NO3 uptake fraction = 1 - dynamic NH4 uptake fraction.
        algal_nh4_uptake_fraction = getattr(
            self.floating_algae_process, "algal_nh4_uptake_fraction", 0.5
        )
        algal_no3_uptake_fraction = 1.0 - algal_nh4_uptake_fraction

        # rna = AWn / AWa (mg-N/ug-Chla).
        rna = self.floating_algae_nitrogen_weight / self.algal_chlorophyll
        return rna * algea_growth_rate * algal_no3_uptake_fraction

    def nitrate_uptake_benthic_algae(
        self,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
        algea_growth_rate: ArrayLike,
        depth: ArrayLike,
    ) -> ArrayLike:
        """v1 NO3_AbGrowth: AbUptakeFr_NO3 * rnb * Fb * AbGrowth / depth.

        ``AbUptakeFr_NO3 = 1 - balgae_nh4_uptake_fraction`` is read from
        BenthicAlgae each step, ``rnb = BWn / BWd`` (mg-N/mg-D), ``Fb`` is the
        fraction of bottom area, and ``AbGrowth`` is in g/m^2/d. Matches v1
        ``processes.py:1697`` and Fortran ``modNitrogen.f90:328``.
        """
        if not self.use_benthic_algae:
            return 0.0

        # Dynamic NO3 fraction = 1 - dynamic NH4 fraction (recomputed
        # per step in BenthicAlgae.run via _ab_uptake_fr_nh4).
        balgae_nh4_uptake_fraction = getattr(
            self.benthic_algae_process, "balgae_nh4_uptake_fraction", 0.5
        )
        balgae_no3_uptake_fraction = 1.0 - balgae_nh4_uptake_fraction

        # rnb = BWn / BWd (mg-N/mg-D); read directly from BenthicAlgae
        # for parity with the NH4 path (benthic_algae.py:508).
        bwn = getattr(self.benthic_algae_process, "BWn", self.benthic_algae_nitrogen_weight)
        bwd = getattr(self.benthic_algae_process, "BWd", 100.0)
        rnb = bwn / bwd

        # Fb from BenthicAlgae (default 0.9).
        fb = getattr(self.benthic_algae_process, "Fb", 0.9)

        return balgae_no3_uptake_fraction * rnb * fb * algea_growth_rate / depth

    def nitrification_inhibition(self, oxygen_dissolved: ArrayLike) -> ArrayLike:
        # ``KNR`` defaults to 0.6, as in v1 and Fortran.
        return 1.0 - np.exp(-self.KNR * oxygen_dissolved)

    # ------------------------------------------------------------------
    # Organic Nitrogen
    # ------------------------------------------------------------------
    # OrgN is a third state variable. Sources: algal mortality from
    # FloatingAlgae/BenthicAlgae (``algal_orgn_from_mortality_rate`` /
    # ``balgae_orgn_from_mortality_rate``).
    # Sinks: release to NH4 (``kon_tc * OrgN``, and the fraction
    # ``f_nh4_mortality`` of algal mortality) and settling
    # (``vson_tc / depth * OrgN``). v1 source: ``processes.py`` 1173-1420.

    def organic_nitrogen_to_ammonium_hydrolysis(
        self,
        organic_nitrogen: ArrayLike | None,
        temperature: ArrayLike,
    ) -> ArrayLike:
        """Organic N released as NH4 (mg-N/L/d). v1 ``OrgN_NH4_Decay``.

        ``kon_tc * OrgN + f_nh4_mortality * mortality``, where ``mortality`` is
        the nitrogen of dead algae. The second term is NH4 released directly;
        it is 0 with the default ``f_nh4_mortality = 0``. Without an organic
        nitrogen state the nitrogen of dead algae has nowhere to be stored, so
        all of it goes to NH4 in the same step. Alkalinity reads this flux.
        """
        mortality = (
            self.organic_nitrogen_from_floating_algae_mortality()
            + self.organic_nitrogen_from_benthic_algae_mortality()
        )
        if not self._has_organic_nitrogen(organic_nitrogen):
            return mortality
        kon_tc = arrhenius_correction(temperature, self.kon_20, self.kon_theta)
        return kon_tc * organic_nitrogen + self.f_nh4_mortality * mortality

    def organic_nitrogen_settling(
        self,
        organic_nitrogen: ArrayLike,
        temperature: ArrayLike,
        depth: ArrayLike,
    ) -> ArrayLike:
        """OrgN -> bed settling flux (mg-N/L/d). v1 ``OrgN_Settling``.

        ``vson / depth * OrgN``. ``vson_20`` is the raw settling velocity
        (m/d). No Arrhenius temperature correction is applied, as in v1
        (``processes.py:1333``) and Fortran (``modNitrogen.f90:233``).
        Settling depends on water viscosity, which varies only weakly with
        temperature, so settling velocities are not corrected and rate
        constants are. ``temperature`` is not used; it is kept so that the
        rate methods share one signature.
        """
        if not self._has_organic_nitrogen(organic_nitrogen):
            return 0.0
        return self.vson_20 / depth * organic_nitrogen

    def organic_nitrogen_from_floating_algae_mortality(self) -> ArrayLike:
        """Algal-mortality OrgN source (mg-N/L/d). v1 ``ApDeath_OrgN``.

        Reads ``algal_orgn_from_mortality_rate`` from the FloatingAlgae
        process.
        """
        if not self.use_floating_algae:
            return 0.0
        return getattr(
            self.floating_algae_process, "algal_orgn_from_mortality_rate", 0.0
        )

    def organic_nitrogen_from_benthic_algae_mortality(self) -> ArrayLike:
        """Benthic-algal-mortality OrgN source (mg-N/L/d). v1 ``AbDeath_OrgN``.

        Reads ``balgae_orgn_from_mortality_rate`` from the BenthicAlgae
        process.
        """
        if not self.use_benthic_algae:
            return 0.0
        return getattr(
            self.benthic_algae_process, "balgae_orgn_from_mortality_rate", 0.0
        )

    def change_organic_nitrogen(
        self,
        organic_nitrogen: ArrayLike,
        temperature: ArrayLike,
        depth: ArrayLike,
    ) -> ArrayLike:
        """Net OrgN rate of change (mg-N/L/d). v1 ``dOrgNdt`` (line 1383).

        Sources: algal mortality (floating + benthic).
        Sinks: release to NH4 (hydrolysis, and the directly released fraction
        of the mortality), settling to bed.
        0 when ``use_OrgN`` is False or there is no organic nitrogen.
        """
        if not self._has_organic_nitrogen(organic_nitrogen):
            return 0.0

        ap_death_orgn = self.organic_nitrogen_from_floating_algae_mortality()
        ab_death_orgn = self.organic_nitrogen_from_benthic_algae_mortality()
        orgn_to_nh4 = self.organic_nitrogen_to_ammonium_hydrolysis(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
        )
        orgn_settling = self.organic_nitrogen_settling(
            organic_nitrogen=organic_nitrogen,
            temperature=temperature,
            depth=depth,
        )

        rate = ap_death_orgn + ab_death_orgn - orgn_to_nh4 - orgn_settling
        return zero_in_dry_cells(rate, depth)
