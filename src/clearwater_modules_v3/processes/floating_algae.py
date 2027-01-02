"""v3 NSM1 FloatingAlgae Process.

The state ``algae_floating`` (ug-Chla/L) is advanced with additive Forward
Euler, ``algae + rate * dt_days``, with rates in 1/d.

Irradiance basis: the ``solar_radiation`` registry variable is total
broadband shortwave (W/m^2). Algal photosynthesis responds to
photosynthetically active radiation only, and ``KL``
(``light_limitation_constant``) is a PAR-scale half-saturation value.
``run`` therefore converts ``PAR = solar_radiation * Fr_PAR``
(``Fr_PAR=0.47``) before ``limit_light``, as in v1 ``processes.py:287``.
The registry variable itself is not changed.

``ALGAE_DEFAULTS`` is the class ``DEFAULTS`` and is merged with the
``parameters`` dict at construction. The older v2 keyword arguments are
also accepted.

Algal mortality routing methods compute per-cell
mortality rates as instance attributes so downstream Processes
(``Nitrogen``, ``Phosphorus``, ``Carbon``) can read them after
``run`` completes:

- ``algal_orgn_from_mortality_rate``  (mg-N/L/d)
- ``algal_orgp_from_mortality_rate``  (mg-P/L/d)
- ``algal_poc_from_mortality_rate``   (mg-C/L/d)
- ``algal_doc_from_mortality_rate``   (mg-C/L/d)
- ``algal_pom_from_settling_rate``    (mg/L/d) -- consumed by ``POM``;
  v1 ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2``. This is a
  settling flux, not a mortality flux. ``h2`` (active sediment layer
  thickness) is composed onto the FloatingAlgae instance from
  ``parameters.pom``.

Growth is limited so that floating and benthic algae together use no more than
the dissolved inorganic carbon (DIC) present at the start of each step; see
``_limit_growth_to_dic``. v1 and Fortran have no such limit.

These rates hold for the current step only. Other processes read them as
``floating_algae_process.<rate_name>``.
"""

import copy
from datetime import datetime, timedelta
import logging

import numpy as np
import xarray as xr

from clearwater_modules_v3.parameters.shared import share_parameters
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import clip_negative_state
from clearwater_modules_v3.utils.light import (
    L as compute_light_extinction,
    read_doc,
)


def _sanitize_cache(value):
    """Replace NaN cells with 0 in a downstream-consumer cache.

    Cached rate variables (``algal_growth_rate``, ``algal_respiration_rate``,
    etc.) are read by sibling processes (DOX, Nitrogen, Phosphorus, Carbon)
    that sum many sub-fluxes into a per-cell rate. A NaN in one sub-flux
    poisons the entire cell's rate via the final NaN-guard sanitization,
    which zeroes the cell rather than just the bad term — freezing the
    cell's state at IC indefinitely (observed at newly-wet cells whose
    inputs were NaN at earlier dry steps).

    The semantically correct value when the rate computation produces NaN
    is 0 (mass conservation: ``rate * 0 algae = 0`` regardless of what
    upstream computations produced). Sanitizing at the cache source ensures
    all downstream consumers receive a finite contribution.
    """
    if isinstance(value, xr.DataArray):
        return xr.where(value.isnull(), 0, value)
    if isinstance(value, np.ndarray):
        return np.where(np.isnan(value), 0, value)
    if isinstance(value, (int, float)):
        if value != value:  # NaN
            return 0
    return value

# Defer v3 imports to break a circular-import chain that fires when v2
# is imported FIRST (test path) or via v3.processes:
#   v2.processes.__init__ imports BenthicAlgae early in RUN_ORDER
#   -> v2.benthic_algae imports v3.parameters.balgae
#   -> v3.__init__ runs and triggers v3.processes.benthic_algae
#   -> v3.processes.benthic_algae re-exports v2.benthic_algae (still loading)
# By deferring the v3 imports to first-use inside __init__/run, the v3
# package finishes its own initialization before we reach back to it.

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model
    from clearwater_modules_v3.utils.numerics import Diagnostics


logger = logging.getLogger(__name__)


# Defaults for partitioning inputs that live in the v3 phosphorus and
# global_vars modules. Used when the user does not pass them in the
# parameters dict.
_FDP_DEFAULTS = {
    "kdpo4": 0.0,   # L/kg; matches v3 phosphorus DEFAULTS (TIP partitioning disabled)
    "Solid": 1.0,   # mg/L; matches v3 global_vars DEFAULTS
    "use_TIP": True,
    # mortality routing fractions (v1 carbon: f_pocp; not in algae DEFAULTS).
    # CE-QUAL-W2 ``APOM`` is 0.8 (v4.2.2 manual, ALG STOICH card) and the NSM
    # report (ERDC/EL TR-16-1, Table 6) and v1 use 0.9. Carbon reads the rate
    # computed here, so keep this value equal to ``parameters/carbon.py`` f_pocp.
    # See parameter_defaults_corrections.md.
    "f_pocp": 0.8,  # fraction of algal mortality C that goes to POC; (1-f_pocp) -> DOC
    # NH4 preference factor; matches v3 nitrogen DEFAULTS. ``share_parameters``
    # copies a value set on Nitrogen to this process and the reverse.
    "PN": 0.5,      # unitless; 1 = NH4 only, 0 = NO3 only
}

# Optical coefficients for the computed light-extinction coefficient lambda:
#   lambda = lambda0 + lambdas*Solid + lambdad*DOC
#                    + (use_POC) lambdam*POC/fcom
#                    + (use_Algae) lambda1*Ap + lambda2*Ap**(2/3)
# ``utils.light`` gives the sources, and ``parameters.global_vars`` those of
# ``lambda0``. Pathogen's _LIGHT_DEFAULTS has the same values. Applied in
# __init__ from ``user_params.get(...)`` so a caller can override.
_LIGHT_EXT_DEFAULTS = {
    "lambda0": 0.2,     # 1/m; background attenuation (water and color)
    "lambda1": 0.0088,  # 1/m / (ug-Chla/L); linear algal self-shading
    "lambda2": 0.054,   # 1/m / (ug-Chla/L)^(2/3); nonlinear algal self-shading
    "lambdas": 0.052,   # L/mg/m; inorganic suspended-solids attenuation
    "lambdam": 0.174,   # L/mg/m; organic-matter (POC/fcom) attenuation
    "lambdad": 0.0,     # L/mg/m; DOC attenuation; 0 leaves the term out
    "fcom": 0.4,        # mg-C/mg-D; carbon-to-organic-matter mass ratio
    "use_POC": True,    # include the POC attenuation term
    "use_Algae": True,  # include the algal self-shading terms
}


# Largest part of the DIC that algae can use in one step. The small remainder
# keeps round-off from making DIC negative.
_MAX_DIC_FRACTION_USED = 1.0 - 1.0e-9

# Largest part of the algae that can settle in one step, for the same reason.
_MAX_FRACTION_SETTLED = 1.0 - 1.0e-9


def _wet_algae_and_depth(
    algae: ArrayLike, depth: ArrayLike
) -> tuple[ArrayLike, ArrayLike]:
    """Return the algae and depth to use in the rates.

    A cell is dry when its depth is not above zero. There the algae are
    taken as 0 and the depth as 1 m, so that every rate, and every source that
    other processes read, is zero instead of a division by zero. Wet cells are
    not changed.
    """
    wet = depth > 0.0
    if np.all(np.asarray(wet)):
        return algae, depth
    return xr.where(wet, algae, 0.0), xr.where(wet, depth, 1.0)


class FloatingAlgae(Process):
    variables = [
        "algae_floating",
        "solar_radiation",
        "depth",
        "water_temperature",
    ]
    optional_variables = (
        "ammonium",
        "nitrate",
        "tip",
        "phosphorus_total_inorganic",
        "dic",
        "poc",
        "doc",
        "Solid",
    )

    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["algae_floating"]

    # Class-level v3 defaults, filled on first instantiation from
    # ``v3.parameters.algae`` to avoid the circular import described above.
    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # Other processes read these attributes by name: DOX and Carbon read
    # ``algal_growth_rate`` and ``algal_respiration_rate``; Nitrogen and
    # Phosphorus read ``algal_nh4_uptake_fraction``; Carbon, Nitrogen,
    # Phosphorus and POM read ``algal_*_from_mortality_rate``.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "algal_growth_rate",
        "algal_respiration_rate",
        "algal_death_rate",
        "algal_settling_rate",
        "algal_orgn_from_mortality_rate",
        "algal_orgp_from_mortality_rate",
        "algal_poc_from_mortality_rate",
        "algal_doc_from_mortality_rate",
        "algal_pom_from_settling_rate",
        "algal_nh4_uptake_fraction",
        "algal_light_limitation",
        "algal_nutrient_limitation_n",
        "algal_nutrient_limitation_p",
        "algal_carbon_limitation",
    )

    # Names used by the inorganic carbon limit: the growth rate and the limit
    # in ``components``, the other algae process, and the Carbon parameter
    # that turns uptake by these algae on.
    _GROWTH_NAME = "algal_growth_rate"
    _CARBON_LIMIT_NAME = "algal_carbon_limitation"
    _OTHER_ALGAE = "BenthicAlgae"
    _CARBON_FLAG = "use_Algae"

    # Defaults of parameters that live in other parameter tables.
    _EXTRA_DEFAULTS: dict[str, float | int | bool] = _FDP_DEFAULTS

    # Allowed values of the two selectors.
    _GROWTH_RATE_OPTIONS: dict[int, str] = {
        1: "multiplicative", 2: "limiting nutrient", 3: "harmonic mean",
    }
    _LIGHT_LIMITATION_OPTIONS: dict[int, str] = {
        1: "half-saturation", 2: "Smith", 3: "Steele",
    }

    # Older v2 keyword argument -> name in DEFAULTS. When the keyword
    # argument is omitted, the rate methods use the DEFAULTS value. When it
    # is given, both attributes are set to it.
    _LEGACY_TO_DEFAULTS: dict[str, str] = {
        "growth_rate_max": "mu_max_20",
        "growth_rate_correction": "mu_max_theta",
        "death_rate": "kdp_20",
        "death_rate_correction_factor": "kdp_theta",
        "repiration_rate": "krp_20",
        "repiration_rate_correction_factor": "krp_theta",
        "settling_velocity": "vsap",
        "light_limitation_constant": "KL",
        "nitrogen_michaelis_menton_constant": "KsN",
        "phosphorus_michaelis_menton_constant": "KsP",
    }

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
        settling_velocity: float | None = None,
        repiration_rate: float | None = None,
        repiration_rate_correction_factor: float | None = None,
        death_rate: float | None = None,
        death_rate_correction_factor: float | None = None,
        growth_rate_option: int | None = None,
        growth_rate_max: float | None = None,
        growth_rate_correction: float | None = None,
        phosphorus_michaelis_menton_constant: float | None = None,
        nitrogen_michaelis_menton_constant: float | None = None,
        light_limitation_option: int | None = None,
        light_limitation_constant: float | None = None,
        light_attenuation_coefficient: float = 1.0,
        use_computed_light_extinction: bool = True,
    ) -> None:
        """Initialize the floating algae process.

        Args:
            parameters: Optional dict of v3 algae parameter overrides.
                Merged with the class-level ``DEFAULTS`` (v3
                ``ALGAE_DEFAULTS``). The partitioning and light-extinction
                keys in ``_FDP_DEFAULTS`` and ``_LIGHT_EXT_DEFAULTS`` are
                also accepted. Other keys log a warning and have no effect.
            time_step: Substep cadence for this Process.
            settling_velocity: Settling velocity of floating algae (m/d).
                If None, defaults to v3 ``vsap`` (0.15) from ALGAE_DEFAULTS.
            repiration_rate: Respiration rate (1/d). If None, defaults
                to v3 ``krp_20`` (0.10).
            death_rate: Death rate (1/d). If None, defaults to v3
                ``kdp_20`` (0.05).
            growth_rate_option: 1=Multiplicative, 2=Limiting Nutrient,
                3=Harmonic Mean. If None, defaults to v3 ``growth_rate_option``.

        The ratios of carbon, nitrogen, phosphorus and dry weight to
        chlorophyll are set with ``AWc``, ``AWn``, ``AWp``, ``AWd`` and
        ``AWa`` in ``parameters``.

        Keyword arguments that map to a DEFAULTS key (see
        ``_LEGACY_TO_DEFAULTS``) default to ``None``, which selects the
        DEFAULTS value. A given value sets both attribute names, so all
        rate methods read the same value.

        Raises:
            ValueError: ``growth_rate_option`` or ``light_limitation_option``
                is not one of the allowed values.
        """
        # --- Parameter merge (DEFAULTS + user overrides) ---
        # ALGAE_DEFAULTS is loaded on the first instantiation; see the
        # module-level note about the circular import. ``h2`` (active
        # sediment layer thickness) is added from POM_DEFAULTS so
        # ``algal_pom_from_settling_rate`` can be computed without the user
        # passing ``h2``.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS
            from clearwater_modules_v3.parameters.pom import DEFAULTS as POM_DEFAULTS
            composed: dict[str, float | int | bool] = {}
            composed.update(ALGAE_DEFAULTS)
            # h2: active sediment layer thickness (m). Lives in POM_DEFAULTS
            # but is needed by the POM<-FloatingAlgae settling coupling.
            composed["h2"] = POM_DEFAULTS["h2"]
            type(self).DEFAULTS = composed

        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        unknown_keys = (
            set(user_params)
            - set(self.DEFAULTS)
            - set(self._EXTRA_DEFAULTS)
            - set(_LIGHT_EXT_DEFAULTS)
        )
        for key in sorted(unknown_keys):
            logger.warning(
                "%s: unknown parameter %r in 'parameters' dict; ignoring.",
                type(self).__name__,
                key,
            )
        merged = {
            **self.DEFAULTS,
            **{k: v for k, v in user_params.items() if k not in unknown_keys},
        }
        for k, v in merged.items():
            setattr(self, k, v)

        # Inline partitioning defaults that come from non-algae v3 groups.
        for k, v in self._EXTRA_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, v)

        # --- Older v2 keyword arguments ---
        # Each one takes the value supplied by the user, which is also set
        # on the DEFAULTS name, or else the merged DEFAULTS value.
        legacy_kwargs = {
            "settling_velocity": settling_velocity,
            "repiration_rate": repiration_rate,
            "repiration_rate_correction_factor": repiration_rate_correction_factor,
            "death_rate": death_rate,
            "death_rate_correction_factor": death_rate_correction_factor,
            "growth_rate_max": growth_rate_max,
            "growth_rate_correction": growth_rate_correction,
            "light_limitation_constant": light_limitation_constant,
            "nitrogen_michaelis_menton_constant": nitrogen_michaelis_menton_constant,
            "phosphorus_michaelis_menton_constant": phosphorus_michaelis_menton_constant,
        }
        for legacy_name, defaults_name in self._LEGACY_TO_DEFAULTS.items():
            user_val = legacy_kwargs.get(legacy_name)
            if user_val is None:
                # Fall back to the DEFAULTS-aligned attribute (already
                # set above by the merged-dict loop). Mirror onto the
                # legacy name so downstream code reading either name
                # sees the same value.
                setattr(self, legacy_name, getattr(self, defaults_name))
            else:
                # User supplied an explicit override; sync both names.
                setattr(self, legacy_name, user_val)
                setattr(self, defaults_name, user_val)

        # Selector kwargs: growth_rate_option / light_limitation_option are
        # already in ALGAE_DEFAULTS so the merge above set them; only
        # override if the caller explicitly passed a value.
        if growth_rate_option is not None:
            self.growth_rate_option = growth_rate_option
        if light_limitation_option is not None:
            self.light_limitation_option = light_limitation_option
        self._check_option(
            "growth_rate_option",
            self.growth_rate_option,
            self._GROWTH_RATE_OPTIONS,
        )
        self._check_option(
            "light_limitation_option",
            self.light_limitation_option,
            self._LIGHT_LIMITATION_OPTIONS,
        )

        # Light-extinction coefficient lambda. By default
        # (``use_computed_light_extinction=True``) it is computed each step
        # from the optical constituents (Solid / POC / Ap) with
        # ``utils.light.L``, as in Fortran nsmi_global_params.f90:421-427.
        # With ``use_computed_light_extinction=False`` the scalar
        # ``light_attenuation_coefficient`` is used instead.
        self.light_attenuation_coefficient = light_attenuation_coefficient
        self.use_computed_light_extinction = use_computed_light_extinction
        # Optical coefficients for the computed lambda (NSM1-I defaults;
        # overridable via the ``parameters`` dict, like _FDP_DEFAULTS).
        for k, v in _LIGHT_EXT_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, user_params.get(k, v))
        # Per-step lambda cache read by ``limit_light``. Defaults to the
        # scalar so a bare/direct ``limit_light`` call (no ``run``) and the
        # override path both behave as the pre-computed-lambda model did.
        # ``run`` overwrites this with the computed per-cell field each step
        # when ``use_computed_light_extinction`` is True.
        self._light_extinction = self.light_attenuation_coefficient

        # Rates of the current step. Nitrogen.run reads these as
        # ``floating_algae_process.<name>``.
        self.algal_growth_rate: ArrayLike = 0.0
        self.algal_respiration_rate: ArrayLike = 0.0
        self.algal_death_rate: ArrayLike = 0.0
        self.algal_settling_rate: ArrayLike = 0.0
        self.algal_nh4_uptake_fraction: ArrayLike = 0.5
        self.algal_orgn_from_mortality_rate: ArrayLike = 0.0
        self.algal_orgp_from_mortality_rate: ArrayLike = 0.0
        self.algal_poc_from_mortality_rate: ArrayLike = 0.0
        self.algal_doc_from_mortality_rate: ArrayLike = 0.0
        # POM reads this rate instead of computing the settling flux again.
        # v1 ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2`` (mg/L/d).
        self.algal_pom_from_settling_rate: ArrayLike = 0.0

        # Processes that share the DIC; set in ``init_process``. The uptake
        # (mg-C/L/d) and its time let the algae process that runs second use
        # only the DIC that is left.
        self.carbon_process = None
        self.other_algae_process = None
        self._carbon_uptake_rate: ArrayLike = 0.0
        self._carbon_uptake_time: datetime | None = None

        # Diagnostics handle is set in init_process when a v3 Model is
        # available; otherwise a local Diagnostics is used so
        # clip_negative_state has somewhere to record. Lazy-imported
        # for the same circular-import reason as ALGAE_DEFAULTS.
        from clearwater_modules_v3.utils.numerics import Diagnostics
        self.diagnostics = Diagnostics()

        # Nutrients that limit growth. ``_read_nutrients`` sets these in each
        # step: a nutrient limits growth when its concentration is in the
        # registry. They are on here for direct calls to the limit methods.
        self.use_nitrate = True
        self.use_ammonium = True
        self.use_phosphate = True

        Process.__init__(self, time_step)

    def _check_option(
        self, name: str, value: int, allowed: dict[int, str]
    ) -> None:
        """Raise ``ValueError`` if ``value`` is not a key of ``allowed``."""
        if value not in allowed:
            choices = ", ".join(f"{k} ({v})" for k, v in allowed.items())
            raise ValueError(
                f"{type(self).__name__}: {name}={value!r} is not valid. "
                f"Use one of: {choices}."
            )

    @ProcessFactory.register("floating_algae")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "FloatingAlgae":
        return FloatingAlgae(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        share_parameters(model)
        self._find_carbon(model)

        # Use the Model's run-level Diagnostics for clip events. A model
        # without that attribute leaves the local instance in place.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run the floating algae process.

        Reads the states and forcings, computes the rates, and takes one
        Forward Euler step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.

        """
        algae, depth, rate, components = self._evaluate(time, registry)
        rate, components = self._limit_growth_to_dic(
            time, registry, depth, rate, components
        )
        rate, components = self._limit_settling_to_algae(
            algae, depth, rate, components
        )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # Names match REGISTRY_DIAGNOSTICS. Some of these attributes are also
        # set, to the same value, by the helpers that
        # ``_change_with_components`` calls.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days ---
        dt_days = self.time_step.total_seconds() / 86400.0
        algae_new = algae + rate * dt_days

        # --- Set negative values to zero and log them ---
        # Monod ratios are well defined at a concentration of 0.
        algae_new = clip_negative_state(
            algae_new, "algae_floating", self.diagnostics
        )

        # --- Persist primary output ---
        registry.set_at_time("algae_floating", time, algae_new)

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    def _evaluate(
        self, time: datetime, registry: VariableRegistry
    ) -> tuple[ArrayLike, ArrayLike, ArrayLike, dict]:
        """Read the inputs and return ``(algae, depth, rate, components)``.

        The growth rate here is not yet limited by inorganic carbon. In dry
        cells the rates are zero and the returned depth is 1 m; see
        ``_wet_algae_and_depth``.
        """
        # --- State and forcing reads ---
        algae = registry.get_at_time("algae_floating", time)
        ammonium, nitrate, phosphorus_total_inorganic = self._read_nutrients(
            time, registry
        )
        wet_algae, depth = _wet_algae_and_depth(
            algae, registry.get_at_time("depth", time)
        )
        water_temperature = registry.get_at_time("water_temperature", time)
        # ``solar_radiation`` is total broadband shortwave (W/m^2). Algal
        # photosynthesis responds to photosynthetically active radiation
        # only, and ``KL`` (``light_limitation_constant``) is a PAR-scale
        # half-saturation value, so convert here as in v1
        # ``processes.py:287`` (``PAR = q_solar * Fr_PAR``).
        solar_shortwave = registry.get_at_time("solar_radiation", time)
        solar = solar_shortwave * self.Fr_PAR

        # Shared suspended-solids input (clearwater_modules_v3_solid_input_source):
        # prefer the canonical per-cell ``Solid`` registry forcing when present,
        # else fall back to the constructor scalar ``self.Solid``. Mirrors
        # Temperature's optional wind_shelter_coefficient read; runs without
        # ``Solid`` use ``self.Solid``.
        solid = (
            registry.get_at_time("Solid", time)
            if "Solid" in registry
            else self.Solid
        )

        # Light-extinction coefficient lambda (1/m), computed each step from the
        # optical constituents via utils.light.L: background + suspended solids +
        # POC + DOC (when ``lambdad`` is set) + algal self-shading. POC is an optional shared input, like Solid; when
        # absent its term is 0. When use_computed_light_extinction is False, the
        # scalar value is used. limit_light reads self._light_extinction.
        if self.use_computed_light_extinction:
            poc = (
                registry.get_at_time("poc", time) if "poc" in registry else 0.0
            )
            self._light_extinction = compute_light_extinction(
                lambda0=self.lambda0,
                lambda1=self.lambda1,
                lambda2=self.lambda2,
                lambdas=self.lambdas,
                lambdam=self.lambdam,
                Solid=solid,
                POC=poc,
                fcom=self.fcom,
                Ap=algae,
                use_Algae=self.use_Algae,
                use_POC=self.use_POC,
                lambdad=self.lambdad,
                DOC=read_doc(
                    registry, "doc", time, self.lambdad, "FloatingAlgae"
                ),
            )
        else:
            self._light_extinction = self.light_attenuation_coefficient

        # --- Rates and their components ---
        rate, components = self._change_with_components(
            algae=wet_algae,
            depth=depth,
            water_temperature=water_temperature,
            phosphorus_total_inorganic=phosphorus_total_inorganic,
            ammonium=ammonium,
            nitrate=nitrate,
            solar=solar,
            solid=solid,
        )
        return algae, depth, rate, components

    def _read_nutrients(
        self, time: datetime, registry: VariableRegistry
    ) -> tuple[ArrayLike, ArrayLike, ArrayLike]:
        """Return ``(ammonium, nitrate, total inorganic phosphorus)``.

        A nutrient limits growth when its concentration is in the registry,
        whether or not the process that changes it is in the model. One that
        is not in the registry is returned as 0 and does not limit growth,
        like a constituent that is switched off in Fortran and v1.
        """
        self.use_ammonium = "ammonium" in registry
        self.use_nitrate = "nitrate" in registry
        ammonium = (
            registry.get_at_time("ammonium", time) if self.use_ammonium else 0.0
        )
        nitrate = (
            registry.get_at_time("nitrate", time) if self.use_nitrate else 0.0
        )
        # "phosphorus_total_inorganic" is an older name of "tip".
        self.use_phosphate = True
        if "tip" in registry:
            phosphorus = registry.get_at_time("tip", time)
        elif "phosphorus_total_inorganic" in registry:
            phosphorus = registry.get_at_time(
                "phosphorus_total_inorganic", time
            )
        else:
            phosphorus = 0.0
            self.use_phosphate = False
        return ammonium, nitrate, phosphorus

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        algae: ArrayLike,
        depth: ArrayLike,
        water_temperature: ArrayLike,
        phosphorus_total_inorganic: ArrayLike,
        ammonium: ArrayLike,
        nitrate: ArrayLike,
        solar: ArrayLike,
        solid: ArrayLike | None = None,
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for FloatingAlgae.

        ``rate`` is the net per-day algal rate of change (ug-Chla/L/d).
        ``components`` is the dict[str, ArrayLike] indexed by
        ``REGISTRY_DIAGNOSTICS``.

        ``algal_light_limitation`` and ``algal_nutrient_limitation_*`` come
        from separate calls to ``limit_light``, ``limit_nitrogen`` and
        ``limit_phosphorus``. ``rate()`` calls the same pure functions.

        """
        # Dissolved fraction of inorganic P from the partitioning utility.
        from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition
        # ``run`` takes ``solid`` from the registry when present; ``None``
        # only when a direct caller omitted it -> scalar default.
        if solid is None:
            solid = self.Solid
        phosphate_fraction_dissolved = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=solid,
            kdpo4=self.kdpo4,
        )

        # Net per-day rate. Side effects: rate() invokes rate_growth /
        # rate_respiration / rate_settling, each of which writes
        # ``self.algal_growth_rate`` / ``algal_respiration_rate`` /
        # ``algal_settling_rate`` as cache attributes. _cache_mortality_rates
        # then writes the death / orgn / orgp / poc / doc / pom-settling
        # mortality routing caches.
        rate = self.rate(
            algae=algae,
            depth=depth,
            water_temperature=water_temperature,
            phosphorus_total_inorganic=phosphorus_total_inorganic,
            phosphate_fraction_dissolved=phosphate_fraction_dissolved,
            ammonium=ammonium,
            nitrate=nitrate,
            solar=solar,
        )

        # Cache mortality routing variables (sets the algal_*_from_*
        # caches as side effects).
        self._cache_mortality_rates(algae, water_temperature)

        # NH4-uptake fraction, which Nitrogen.run uses to split algal N
        # uptake between NH4 and NO3 (v1 ApUptakeFr_NH4).
        nh4_uptake_fraction = self._ap_uptake_fr_nh4(
            ammonium=ammonium, nitrate=nitrate
        )
        self.algal_nh4_uptake_fraction = nh4_uptake_fraction

        # Limitation diagnostics (pure-function recomputes; same values
        # as those used inside rate()).
        limit_phosphorus = self.limit_phosphorus(
            concentration=phosphorus_total_inorganic,
            fraction_dissolved=phosphate_fraction_dissolved,
        )
        limit_nitrogen = self.limit_nitrogen(
            ammonium=ammonium, nitrate=nitrate
        )
        limit_light = self.limit_light(
            algae=algae, depth=depth, surface_light_intensity=solar
        )

        components = {
            "algal_growth_rate": self.algal_growth_rate,
            "algal_respiration_rate": self.algal_respiration_rate,
            "algal_death_rate": self.algal_death_rate,
            "algal_settling_rate": self.algal_settling_rate,
            "algal_orgn_from_mortality_rate": self.algal_orgn_from_mortality_rate,
            "algal_orgp_from_mortality_rate": self.algal_orgp_from_mortality_rate,
            "algal_poc_from_mortality_rate": self.algal_poc_from_mortality_rate,
            "algal_doc_from_mortality_rate": self.algal_doc_from_mortality_rate,
            "algal_pom_from_settling_rate": self.algal_pom_from_settling_rate,
            "algal_nh4_uptake_fraction": nh4_uptake_fraction,
            "algal_light_limitation": limit_light,
            "algal_nutrient_limitation_n": limit_nitrogen,
            "algal_nutrient_limitation_p": limit_phosphorus,
        }

        return rate, components

    def _cache_mortality_rates(
        self, algae: ArrayLike, water_temperature: ArrayLike
    ) -> None:
        """Compute and cache the algal mortality routing rates.

        Per v1 (``processes.py`` ApDeath_OrgN, ApDeath_OrgP,
        POC_algal_mortality, DOC_algal_mortality):

        - ApDeath_OrgN = rna * ApDeath
        - ApDeath_OrgP = rpa * ApDeath
        - POC_algal_mortality = f_pocp * kdp_tc * rca * Ap
                              = f_pocp * rca * ApDeath
        - DOC_algal_mortality = (1 - f_pocp) * kdp_tc * rca * Ap
                              = (1 - f_pocp) * rca * ApDeath

        rna/rpa/rca are AWn/AWa, AWp/AWa, AWc/AWa per v1 (lines 308-348).
        ApDeath is computed from rate_death (kdp_tc * Ap).

        Also stores ``algal_pom_from_settling_rate`` per v1
        ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2`` (mg/L/d). This
        is a settling flux, not a mortality flux. It is computed here because
        POM reads it in the same way as the mortality rates.
        """
        ap_death = self.rate_death(algae, water_temperature)

        rna = self.AWn / self.AWa  # mg-N/ug-Chla
        rpa = self.AWp / self.AWa  # mg-P/ug-Chla
        rca = self.AWc / self.AWa  # mg-C/ug-Chla

        self.algal_death_rate = ap_death
        self.algal_orgn_from_mortality_rate = rna * ap_death
        self.algal_orgp_from_mortality_rate = rpa * ap_death
        self.algal_poc_from_mortality_rate = self.f_pocp * rca * ap_death
        self.algal_doc_from_mortality_rate = (1.0 - self.f_pocp) * rca * ap_death

        # POM source from settling of algal biomass (mg/L/d).
        # v1 dPOMdt term: vsap * Ap * (AWd/AWa) / h2.
        self.algal_pom_from_settling_rate = (
            self.vsap * algae * (self.AWd / self.AWa) / self.h2
        )

    def rate(
        self,
        algae: ArrayLike,
        depth: ArrayLike,
        water_temperature: ArrayLike,
        phosphorus_total_inorganic: ArrayLike,
        phosphate_fraction_dissolved: ArrayLike,
        ammonium: ArrayLike,
        nitrate: ArrayLike,
        solar: ArrayLike,
    ) -> ArrayLike:
        """Compute the rate of change of floating algae (ug-Chla/L/d)."""
        # growth limiting factors
        limit_phosphorus = self.limit_phosphorus(
            concentration=phosphorus_total_inorganic,
            fraction_dissolved=phosphate_fraction_dissolved,
        )
        limit_nitrogen = self.limit_nitrogen(ammonium=ammonium, nitrate=nitrate)
        limit_light = self.limit_light(
            algae=algae,
            depth=depth,
            surface_light_intensity=solar,
        )

        return (
            self.rate_growth(
                algae,
                water_temperature,
                limit_phosphorus,
                limit_nitrogen,
                limit_light,
            )
            - self.rate_death(algae, water_temperature)
            - self.rate_respiration(algae, water_temperature)
            - self.rate_settling(algae, depth)
        )

    def rate_growth(
        self,
        algae: ArrayLike,
        water_temperature: ArrayLike,
        limit_phosphorus: ArrayLike,
        limit_nitrogen: ArrayLike,
        limit_light: ArrayLike,
    ) -> ArrayLike:
        """Compute the rate of growth of floating algae."""

        growth_rate = arrhenius_correction(
            water_temperature,
            self.growth_rate_max,
            self.growth_rate_correction,
        )

        # Multiplicative
        if self.growth_rate_option == 1:
            rate = growth_rate * limit_phosphorus * limit_nitrogen * limit_light
        # Limiting Nutrient
        elif self.growth_rate_option == 2:
            rate = xr.where(
                limit_phosphorus > limit_nitrogen,
                growth_rate * limit_nitrogen * limit_light,
                growth_rate * limit_phosphorus * limit_light,
            )
        # Harmonic Mean
        # Return zero when FN or FP is 0, which avoids division by zero in
        # 1/FN + 1/FP. v1 and Fortran use ``(FN == 0) | (FP == 0)``.
        elif self.growth_rate_option == 3:
            rate_raw = (
                growth_rate
                * limit_light
                * 2.0
                / (1.0 / limit_nitrogen + 1.0 / limit_phosphorus)
            )
            rate = xr.where(
                (limit_nitrogen == 0.0) | (limit_phosphorus == 0.0),
                0,
                rate_raw,
            )
        else:
            self._check_option(
                "growth_rate_option",
                self.growth_rate_option,
                self._GROWTH_RATE_OPTIONS,
            )

        result = rate * algae
        # Stored for other processes. NaN is replaced here, because a NaN
        # would spread through the DOX, Nitrogen and Phosphorus rate sums;
        # see the ``_sanitize_cache`` docstring.
        result = _sanitize_cache(result)
        self.algal_growth_rate = result
        return result

    def rate_death(self, algae: ArrayLike, water_temperature: ArrayLike) -> ArrayLike:
        """Compute the rate of death of floating algae."""
        corrected_death_rate = arrhenius_correction(
            water_temperature,
            self.death_rate,
            self.death_rate_correction_factor,
        )
        return _sanitize_cache(algae * corrected_death_rate)

    def rate_respiration(
        self, algae: ArrayLike, water_temperature: ArrayLike
    ) -> ArrayLike:
        """Compute the rate of respiration of floating algae."""
        corrected_respiration_rate = arrhenius_correction(
            water_temperature,
            self.repiration_rate,
            self.repiration_rate_correction_factor,
        )
        result = algae * corrected_respiration_rate
        # See ``rate_growth`` — sanitize NaN at the cache source.
        result = _sanitize_cache(result)
        self.algal_respiration_rate = result
        return result

    def rate_settling(self, algae: ArrayLike, depth: ArrayLike) -> ArrayLike:
        """Compute the rate of settling of floating algae."""
        result = _sanitize_cache(algae / depth * self.settling_velocity)
        self.algal_settling_rate = result
        return result

    def limit_phosphorus(
        self,
        concentration: ArrayLike,
        fraction_dissolved: ArrayLike,
    ) -> ArrayLike:
        """Compute the limiting phosphorus for floating algae."""

        # if we are not modeling phosphate assume this is not limiting
        if not (self.use_phosphate and self.use_TIP):
            return 1.0

        rate_raw = (
            fraction_dissolved
            * concentration
            / (
                self.phosphorus_michaelis_menton_constant
                + fraction_dissolved * concentration
            )
        )

        # ``x == np.nan`` is always False (IEEE 754), so use isnull.
        if isinstance(rate_raw, xr.DataArray):
            rate = xr.where(rate_raw.isnull(), 0.0, rate_raw)
        else:
            rate = xr.where(np.isnan(rate_raw), 0.0, rate_raw)
        # any rates > 1 are limiting
        rate = xr.where(rate > 1, 1, rate)

        return rate

    def limit_nitrogen(
        self,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
    ) -> ArrayLike:
        """Compute the limiting nitrogen for floating algae."""
        if not self.use_nitrate and not self.use_ammonium:
            return 1.0

        n_concentration = nitrate if self.use_nitrate else 0.0
        n_concentration = n_concentration + (ammonium if self.use_ammonium else 0.0)

        rate_raw = n_concentration / (
            self.nitrogen_michaelis_menton_constant + n_concentration
        )

        # ``x == np.nan`` is always False (IEEE 754), so use isnull.
        if isinstance(rate_raw, xr.DataArray):
            rate = xr.where(rate_raw.isnull(), 0.0, rate_raw)
        else:
            rate = xr.where(np.isnan(rate_raw), 0.0, rate_raw)
        # any rates > 1 are limiting
        rate = xr.where(rate > 1, 1, rate)

        return rate

    def limit_light(
        self,
        algae: ArrayLike,
        depth: ArrayLike,
        surface_light_intensity: ArrayLike,
    ) -> ArrayLike:
        """Compute the limiting light for floating algae."""

        # Light-extinction coefficient lambda. ``run`` sets
        # ``self._light_extinction`` each step: the computed per-cell
        # utils.light.L field (default) or the scalar
        # ``light_attenuation_coefficient`` override. Direct callers (no
        # ``run``) get the scalar default set in __init__, preserving the
        # pre-computed-lambda behavior. See ``_light_extinction`` /
        # ``use_computed_light_extinction``.
        lambda_ext = self._light_extinction

        # Radiometers can record a few W/m^2 below zero at night.
        surface_light_intensity = xr.where(
            surface_light_intensity < 0, 0.0, surface_light_intensity
        )

        # Half-saturation light limitation
        # The ``np.log`` argument is the ratio (KL+PAR) / (KL+PAR*exp(-Ld)).
        if self.light_limitation_option == 1:
            raw_rate = (
                (1.0 / (lambda_ext * depth))
                * np.log(
                    (self.light_limitation_constant + surface_light_intensity)
                    / (
                        self.light_limitation_constant
                        + surface_light_intensity
                        * np.exp(-(lambda_ext * depth))
                    )
                )
            )
        # Smith Model
        elif self.light_limitation_option == 2:
            raw_rate = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                1,
                (
                    (1.0 / (lambda_ext * depth))
                    * np.log(
                        (
                            surface_light_intensity / self.light_limitation_constant
                            + (
                                (
                                    1.0
                                    + (
                                        surface_light_intensity
                                        / self.light_limitation_constant
                                    )
                                    ** 2.0
                                )
                                ** 0.5
                            )
                        )
                        / (
                            surface_light_intensity
                            * np.exp(-lambda_ext * depth)
                            / self.light_limitation_constant
                            + (
                                (
                                    1.0
                                    + (
                                        surface_light_intensity
                                        * np.exp(
                                            -lambda_ext * depth
                                        )
                                        / self.light_limitation_constant
                                    )
                                    ** 2.0
                                )
                                ** 0.5
                            )
                        )
                    )
                ),
            )
        # Steele Model
        elif self.light_limitation_option == 3:
            raw_rate = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                0,
                (
                    (2.718 / (lambda_ext * depth))
                    * (
                        np.exp(
                            -surface_light_intensity
                            / self.light_limitation_constant
                            * np.exp(-lambda_ext * depth)
                        )
                        - np.exp(
                            -surface_light_intensity / self.light_limitation_constant
                        )
                    )
                ),
            )
        else:
            self._check_option(
                "light_limitation_option",
                self.light_limitation_option,
                self._LIGHT_LIMITATION_OPTIONS,
            )

        rate = xr.where(raw_rate > 1, 1.0, raw_rate)
        # conditions where growth is limited to zero
        # no algae present
        rate = xr.where(algae <= 0, 0, rate)
        # light cannot penetrate deep enough
        rate = xr.where(lambda_ext * depth <= 0, 0, rate)
        # there is no light
        rate = xr.where(surface_light_intensity <= 0, 0.0, rate)
        return rate

    # ------------------------------------------------------------------
    # Inorganic carbon limit on growth
    # ------------------------------------------------------------------

    def _find_carbon(self, model: "Model") -> None:
        """Store the Carbon process and the other algae process, if any."""
        if not hasattr(model, "has_process"):
            return
        if model.has_process("Carbon"):
            self.carbon_process = model.get_process("Carbon")
        if model.has_process(self._OTHER_ALGAE):
            self.other_algae_process = model.get_process(self._OTHER_ALGAE)

    def _uses_dic(self) -> bool:
        """True if the Carbon process takes DIC for the growth of these algae."""
        return self.carbon_process is not None and bool(
            getattr(self.carbon_process, self._CARBON_FLAG, True)
        )

    def _carbon_uptake(self, growth: ArrayLike, depth: ArrayLike) -> ArrayLike:
        """Carbon taken up by ``growth`` (ug-Chla/L/d), in mg-C/L/d."""
        return growth * (self.AWc / self.AWa)

    def _maximum_carbon_uptake(
        self, time: datetime, registry: VariableRegistry
    ) -> ArrayLike:
        """Uptake without limits on light, nutrients or density (mg-C/L/d)."""
        growth = registry.get_at_time(
            self.output_variables[0], time
        ) * arrhenius_correction(
            registry.get_at_time("water_temperature", time),
            self.growth_rate_max,
            self.growth_rate_correction,
        )
        return self._carbon_uptake(growth, registry.get_at_time("depth", time))

    def _limit_growth_to_dic(
        self,
        time: datetime,
        registry: VariableRegistry,
        depth: ArrayLike,
        rate: ArrayLike,
        components: dict,
    ) -> tuple[ArrayLike, dict]:
        """Limit growth so that uptake in this step does not exceed the DIC.

        Floating and benthic algae share the DIC present at the start of the
        step (mg-C/L). If their uptake together would use more, both growth
        rates are multiplied by supply / demand. The process that runs first
        calculates the demand of the other one, and the process that runs
        second can use only what the first one left. Nitrogen, Phosphorus,
        Carbon, DOX and Alkalinity read the limited growth rate, so their
        algal terms agree with it. Where DIC is sufficient, nothing changes.

        Without a Carbon process there is no limit.
        """
        growth = components[self._GROWTH_NAME]
        factor = growth * 0.0 + 1.0
        components[self._CARBON_LIMIT_NAME] = factor
        if not self._uses_dic() or "dic" not in registry:
            return rate, components

        dt_days = self.time_step.total_seconds() / 86400.0
        dic = registry.get_at_time("dic", time)
        supply = (
            xr.where(dic > 0.0, dic, 0.0) * _MAX_DIC_FRACTION_USED / dt_days
        )
        uptake = self._carbon_uptake(growth, depth)
        demand = uptake

        other = self.other_algae_process
        if other is not None and other._uses_dic():
            if other._carbon_uptake_time == time:
                supply = supply - other._carbon_uptake_rate
                supply = xr.where(supply > 0.0, supply, 0.0)
                other._carbon_uptake_time = None
            else:
                self._carbon_uptake_time = time
                # The full calculation is needed only if the largest possible
                # demand is above the supply.
                demand = uptake + other._maximum_carbon_uptake(time, registry)
                if np.any(np.asarray(demand > supply)):
                    # A copy, so that the other process does not change.
                    _, _, _, other_components = copy.copy(other)._evaluate(
                        time, registry
                    )
                    demand = uptake + other._carbon_uptake(
                        other_components[other._GROWTH_NAME], depth
                    )

        # Dry cells with zero depth have infinite demand and are not limited.
        limited = (demand > supply) & np.isfinite(demand)
        if np.any(np.asarray(limited)):
            factor = xr.where(
                limited, supply / xr.where(limited, demand, 1.0), factor
            )
            limited_growth = xr.where(limited, growth * factor, growth)
            rate = xr.where(limited, rate - growth + limited_growth, rate)
            uptake = self._carbon_uptake(limited_growth, depth)
            components[self._GROWTH_NAME] = limited_growth
            components[self._CARBON_LIMIT_NAME] = factor
        self._carbon_uptake_rate = uptake
        return rate, components

    # ------------------------------------------------------------------
    # Limit on settling
    # ------------------------------------------------------------------

    def _limit_settling_to_algae(
        self,
        algae: ArrayLike,
        depth: ArrayLike,
        rate: ArrayLike,
        components: dict,
    ) -> tuple[ArrayLike, dict]:
        """Limit settling to the algae that are left after the other terms.

        In very shallow water ``vsap * dt`` can be larger than the depth, and
        ``vsap / depth * Ap`` would then remove more algae than the cell
        holds. The source to the bed is reduced by the same amount, so the bed
        gains what the water loses.
        """
        dt_days = self.time_step.total_seconds() / 86400.0
        settling = components["algal_settling_rate"]
        other_terms = (
            components["algal_growth_rate"]
            - components["algal_death_rate"]
            - components["algal_respiration_rate"]
        )
        available = (algae / dt_days + other_terms) * _MAX_FRACTION_SETTLED
        available = xr.where(available > 0.0, available, 0.0)
        limited = settling > available
        if np.any(np.asarray(limited)):
            components["algal_settling_rate"] = xr.where(
                limited, available, settling
            )
            components["algal_pom_from_settling_rate"] = xr.where(
                limited,
                available * depth * (self.AWd / self.AWa) / self.h2,
                components["algal_pom_from_settling_rate"],
            )
            rate = xr.where(limited, other_terms - available, rate)
        return rate, components

    # ------------------------------------------------------------------
    # NH4 uptake fractionation (v1 ApUptakeFr_NH4) and ammonium coupling
    # ------------------------------------------------------------------

    def _ap_uptake_fr_nh4(
        self, ammonium: ArrayLike, nitrate: ArrayLike
    ) -> ArrayLike:
        """v1 ApUptakeFr_NH4 (lines 1206-1247).

        Returns the NH4 fraction of total inorganic-N uptake by floating
        algae. Uses the ammonium preference factor ``PN`` and the
        Monod-style competitive form when both NH4 and NO3 are
        active.
        """
        pn = self.PN

        if self.use_ammonium and not self.use_nitrate:
            return xr.ones_like(ammonium) * 1.0 if isinstance(ammonium, xr.DataArray) else 1.0
        if not self.use_ammonium and self.use_nitrate:
            return xr.zeros_like(nitrate) if isinstance(nitrate, xr.DataArray) else 0.0
        if not self.use_ammonium and not self.use_nitrate:
            return 0.5

        # Both NH4 and NO3 active: competitive Monod form.
        denom = pn * ammonium + (1.0 - pn) * nitrate
        # Avoid div/0 at very low N: fall back to PN
        result = xr.where(denom > 0, pn * ammonium / denom, pn)
        if isinstance(result, xr.DataArray):
            result = xr.where(result.isnull(), pn, result)
        return result

    def ammonium_respiration(self) -> ArrayLike:
        """v1 NH4_ApRespiration (line 1486): rna * ApRespiration.

        Returns mg-N/L/d transferred from algal respiration to NH4.
        Uses the cached ``algal_respiration_rate`` written by ``run``;
        falls back to 0 if ``run`` has not yet been called.
        """
        rna = self.AWn / self.AWa  # mg-N/ug-Chla
        return rna * self.algal_respiration_rate

    def ammonium_growth(self) -> ArrayLike:
        """v1 NH4_ApGrowth (line 1504): ApUptakeFr_NH4 * rna * ApGrowth.

        Returns mg-N/L/d removed from NH4 by algal growth.
        Uses the cached ``algal_growth_rate`` and
        ``algal_nh4_uptake_fraction`` written by ``run``.
        """
        rna = self.AWn / self.AWa  # mg-N/ug-Chla
        return self.algal_nh4_uptake_fraction * rna * self.algal_growth_rate

    # ------------------------------------------------------------------
    # Algal mortality routing helpers
    # ------------------------------------------------------------------

    def death_to_orgn(self) -> ArrayLike:
        """rna * ApDeath -> OrgN (mg-N/L/d). v1 ApDeath_OrgN."""
        return self.algal_orgn_from_mortality_rate

    def death_to_orgp(self) -> ArrayLike:
        """rpa * ApDeath -> OrgP (mg-P/L/d). v1 ApDeath_OrgP."""
        return self.algal_orgp_from_mortality_rate

    def death_to_poc(self) -> ArrayLike:
        """f_pocp * rca * ApDeath -> POC (mg-C/L/d). v1 POC_algal_mortality."""
        return self.algal_poc_from_mortality_rate

    def death_to_doc(self) -> ArrayLike:
        """(1 - f_pocp) * rca * ApDeath -> DOC (mg-C/L/d). v1 DOC_algal_mortality."""
        return self.algal_doc_from_mortality_rate
