"""v3 NSM1 FloatingAlgae Process (v3-native; not a v2 re-export).

As-implemented record (Phase 2.A, v3 NSM1 design spec Section 11 +
Section 6 bug list). The following v2-inherited bugs are **fixed and
regression-tested**, and the v3 patterns are adopted:

- Bug #4 (fixed): the broken multiplicative integrator
  ``algae * rate * dt * 86400`` was replaced with additive Forward
  Euler ``algae + rate * dt_days``.
- Bug #13 (fixed): ``ammonium_respiration`` is implemented (was
  returning 0 in v2).
- Bug #14 (fixed): ``ammonium_growth`` is implemented (was returning 0
  in v2).
- Bug #15 (fixed): the hard-coded ``phosphate_fraction_dissolved=0.5``
  was replaced with the v3 ``fdp`` partitioning utility.
- Bug #16: re-add ``set_at_time`` persistence after the integrator step
  (the prior fix was lost when streaming branch was rebased onto
  ``upstream/memory-refactor-pytestUpdate`` via the C8 sync).
- NaN guards: replace broken ``rate == np.nan`` comparisons with
  ``rate.isnull()`` / ``np.isnan`` (IEEE 754 makes ``x == np.nan``
  always False, so the prior guards were no-ops).

Irradiance basis (NSM1-SCI-A3, gold-standard spec B1): the
``solar_radiation`` registry variable is **total broadband shortwave**
(W/m^2). Algal photosynthesis responds to photosynthetically active
radiation only; ``KL`` (``light_limitation_constant``) is a PAR-scale
half-saturation value. ``run`` therefore converts at the process
boundary, ``PAR = solar_radiation * Fr_PAR`` (``Fr_PAR=0.47``), before
``limit_light`` -- mirroring NSM1 v1 ``processes.py:287``. The registry
variable itself is not mutated.

Adopt the Phase 1.3 DEFAULTS-merge pattern established by ``Nitrogen``:
the v3 ``ALGAE_DEFAULTS`` is the class ``DEFAULTS`` and is merged with
a user ``parameters`` dict at construction time. Legacy v2 kwargs are
preserved for backward compatibility.

Also adds algal-mortality routing methods that compute and stash per-cell
mortality rates as instance attributes so downstream Processes
(``Nitrogen``, ``Phosphorus``, ``Carbon``) can read them after
``run`` completes:

- ``algal_orgn_from_mortality_rate``  (mg-N/L/d)
- ``algal_orgp_from_mortality_rate``  (mg-P/L/d)
- ``algal_poc_from_mortality_rate``   (mg-C/L/d)
- ``algal_doc_from_mortality_rate``   (mg-C/L/d)
- ``algal_pom_from_settling_rate``    (mg/L/d) -- consumed by ``POM``;
  v1 ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2``. Note: this is
  a *settling* flux (Bug-#-fix-symmetry with the mortality flux pattern),
  not a mortality flux. ``h2`` (active sediment layer thickness) is
  composed onto the FloatingAlgae instance from ``parameters.pom`` via
  the DEFAULTS-composition pattern (Phase 5.B DOX precedent).

Per the resolved Q10 GS-rates contract, these are step-scoped (NOT
time-indexed). The full registry-side rate-variable plumbing
(``Registry.set_rate_variable`` / ``clear_rate_variables``) is a Phase
2.A.1 follow-up; for now downstream Nitrogen.run reads them via
``floating_algae_process.<rate_name>`` directly.
"""

from datetime import datetime, timedelta
import logging

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    clip_negative_state,
    record_floor_seed_injection,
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


# Inline fallback defaults for partitioning inputs that live in the
# v3 phosphorus / global_vars modules (not algae). Used only when the
# user does not pass them in the merged parameters dict; the
# Phase 2.A.1 follow-up will pull these via the global parameter
# registry rather than inline.
_FDP_DEFAULTS = {
    "kdpo4": 0.0,   # L/kg; matches v3 phosphorus DEFAULTS (TIP partitioning disabled)
    "Solid": 1.0,   # mg/L; matches v3 global_vars DEFAULTS
    "use_TIP": True,
    # mortality routing fractions (v1 carbon: f_pocp; not in algae DEFAULTS).
    # NSM1-SCI-A2 (gold-standard spec C1, E1 author decision 2026-05-16):
    # 0.5 -> 0.8. Dead algal carbon is predominantly particulate
    # (CE-QUAL-W2 ``APOM`` ~0.8; QUAL2K/Bowie/Chapra; v1 used 0.9). The
    # pre-fix 0.5 mis-routed ~40% of mortality C to DOC, biasing
    # DOC->DIC and DO demand. This is the *operative* value (Carbon
    # consumes the FloatingAlgae-cached rate); keep it consistent with
    # ``parameters/carbon.py`` f_pocp. See parameter_defaults_corrections.md.
    "f_pocp": 0.8,  # fraction of algal mortality C that goes to POC; (1-f_pocp) -> DOC
}


class FloatingAlgae(Process):
    variables = [
        "floating_algae",
        "solar_radiation",
        "depth",
        "water_temperature",
    ]

    # Class-level v3 defaults (Section 3.4 of design spec). Populated
    # lazily on first instantiation from ``v3.parameters.algae`` to
    # avoid the v2 <-> v3 circular import described above. After the
    # first ``FloatingAlgae(...)`` call, this attribute is the same
    # ALGAE_DEFAULTS dict every subsequent instance reads.
    DEFAULTS: dict[str, float | int | bool] = {}

    # Step-1 multi-group: the xarray dim name a >1-group instance stores
    # per-group numeric parameters on. BenthicAlgae overrides this with
    # ``"balgae_group"`` and reuses the same resolver.
    _GROUP_DIM: str = "algae_group"

    # Pattern-alignment spec §4 / Appendix A diff: the registry-diagnostics
    # surface FloatingAlgae exposes via the opportunistic-write loop in
    # ``run``. Each name maps to a ``self.<name>`` cache attribute set
    # inside ``_change_with_components`` (or as a side effect of the
    # rate / mortality-routing helpers it calls) and matches the
    # inventory in ``design/clearwater_modules_v3_nsm1_appendix_a_diff.md``
    # §3.
    #
    # All four cache attributes consumed by sibling Processes
    # (DOX / Carbon read ``algal_growth_rate`` and ``algal_respiration_rate``;
    # Nitrogen / Phosphorus read ``algal_nh4_uptake_fraction``;
    # Carbon / Nitrogen / Phosphorus / POM read the
    # ``algal_*_from_mortality_rate`` family) are preserved attribute
    # names — Phase 5 keeps them exact.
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
    )

    # Legacy v2 kwarg name -> v3 DEFAULTS-aligned attribute name.
    # Phase 9.A.1 wiring fix: when a legacy kwarg is omitted, the
    # rate methods read the corresponding DEFAULTS-merged attribute
    # (v1/Fortran-aligned values). When a legacy kwarg is supplied
    # explicitly, both the legacy attribute and the DEFAULTS-aligned
    # attribute are set so older callers continue to work.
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
        parameters: dict | list[dict] | None = None,
        nal: int = 1,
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
        density_michaelis_menton_constant: float | None = None,
        light_limitation_option: int | None = None,
        light_limitation_constant: float | None = None,
        light_attenuation_coefficient: float = 1.0,
        ratio_chla_carbon: float = 40.0,
        ratio_chla_nitrogen: float = 7.2,
        ratio_chla_phosphorus: float = 1.0,
    ) -> None:
        """Initialize the floating algae process.

        Args:
            parameters: Optional dict of v3 algae parameter overrides.
                Merged with the class-level ``DEFAULTS`` (v3
                ``ALGAE_DEFAULTS``). Unknown keys are warned and ignored.
            time_step: Substep cadence for this Process.
            settling_velocity: Settling velocity of floating algae (m/d).
                If None, defaults to v3 ``vsap`` (0.15) from ALGAE_DEFAULTS.
            repiration_rate: Respiration rate (1/d). If None, defaults
                to v3 ``krp_20`` (0.2).
            death_rate: Death rate (1/d). If None, defaults to v3
                ``kdp_20`` (0.15).
            growth_rate_option: 1=Multiplicative, 2=Limiting Nutrient,
                3=Harmonic Mean. If None, defaults to v3 ``growth_rate_option``.
            ratio_chla_nitrogen, ratio_chla_phosphorus, ratio_chla_carbon:
                Stoichiometric mass ratios (mg/ug-Chla). NOTE: these
                kwargs are kept for backward compatibility but are NOT
                the per-Chla ratios used by v1's algal-mortality
                routing — those are derived from
                ``self.AWn / self.AWa`` (and AWp/AWc/AWd) per the v3
                ``rna``/``rpa``/``rca``/``rda`` helpers.

        Phase 9.A.1 wiring fix: legacy kwargs that map to v3 DEFAULTS
        keys (see ``_LEGACY_TO_DEFAULTS``) now default to ``None``. When
        a kwarg is None, the DEFAULTS value is used (v1/Fortran-aligned).
        When a kwarg is provided, it overrides both the legacy attribute
        name and the DEFAULTS-aligned name so all rate methods see the
        same value regardless of which name they read.
        """
        # --- Phase 1.3 / 2.A: v3-style parameter merge (DEFAULTS + user overrides) ---
        # Lazy-load ALGAE_DEFAULTS on the first instantiation; see
        # the module-level note about the v2 <-> v3 circular import.
        # Phase 3.5 inter-process coupling: compose ``h2`` (active sediment
        # layer thickness) from POM_DEFAULTS onto the algae DEFAULTS so
        # ``algal_pom_from_settling_rate`` can be cached without requiring
        # the user to pass ``h2`` explicitly. Mirrors the Phase 5.B DOX
        # multi-group composition pattern.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS
            from clearwater_modules_v3.parameters.pom import DEFAULTS as POM_DEFAULTS
            composed: dict[str, float | int | bool] = {}
            composed.update(ALGAE_DEFAULTS)
            # h2: active sediment layer thickness (m). Lives in POM_DEFAULTS
            # but is needed by the POM<-FloatingAlgae settling coupling.
            composed["h2"] = POM_DEFAULTS["h2"]
            type(self).DEFAULTS = composed

        # --- Step-1 Phase 2/4: per-group parameter resolution ---
        # Extracted to ``_resolve_group_params`` so BenthicAlgae can
        # pre-resolve with its own group dim (``balgae_group``) before
        # ``FloatingAlgae.__init__`` runs. The guard prevents this
        # scalar/DataArray setattr from clobbering a subclass's already
        # resolved per-group attributes.
        if not hasattr(self, "group_params"):
            self._resolve_group_params(parameters, nal)
        user_params = self._group0_overrides

        # Inline partitioning defaults that come from non-algae v3 groups.
        for k, v in _FDP_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, user_params.get(k, v))

        # --- Legacy v2 kwargs (preserved for backward compatibility) ---
        # Phase 9.A.1 wiring fix: each legacy kwarg either takes the
        # value supplied by the user (and is also mirrored onto the
        # DEFAULTS-aligned attribute), or falls back to the
        # DEFAULTS-merged value (v1/Fortran-aligned). This guarantees
        # that default-instantiated FloatingAlgae() produces the
        # v1/Fortran-aligned rates rather than zero.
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
            "density_michaelis_menton_constant": density_michaelis_menton_constant,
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

        # ``density_michaelis_menton_constant`` is only meaningful for
        # BenthicAlgae (whose ``_LEGACY_TO_DEFAULTS`` includes it). For
        # FloatingAlgae the legacy attribute does not appear in the
        # mapping; if a caller supplied it explicitly, mirror it onto
        # ``self.density_michaelis_menton_constant`` so subclasses that
        # set it directly (legacy behavior) still see it. This is a
        # no-op for default-instantiated FloatingAlgae().
        if (
            density_michaelis_menton_constant is not None
            and "density_michaelis_menton_constant"
            not in self._LEGACY_TO_DEFAULTS
        ):
            self.density_michaelis_menton_constant = (
                density_michaelis_menton_constant
            )

        # Selector kwargs: growth_rate_option / light_limitation_option are
        # already in ALGAE_DEFAULTS so the merge above set them; only
        # override if the caller explicitly passed a value.
        if growth_rate_option is not None:
            self.growth_rate_option = growth_rate_option
        if light_limitation_option is not None:
            self.light_limitation_option = light_limitation_option

        # ``light_attenuation_coefficient`` (lambda) is not in ALGAE_DEFAULTS
        # (Fortran/v1 compute lambda from the POM/Chla sum in modGlobalParam).
        # Keep the v2 scalar default as the wiring-only fallback per audit O4.
        self.light_attenuation_coefficient = light_attenuation_coefficient
        self.ratio_chla_carbon = ratio_chla_carbon
        self.ratio_chla_nitrogen = ratio_chla_nitrogen
        self.ratio_chla_phosphorus = ratio_chla_phosphorus

        # Step-scoped rate-variable cache (resolved Q10 GS-rates pattern,
        # Phase 2.A workaround until full Registry-side rate-variable
        # plumbing lands in 2.A.1). Downstream Nitrogen.run reads these
        # via ``floating_algae_process.<name>``.
        self.algal_growth_rate: ArrayLike = 0.0
        self.algal_respiration_rate: ArrayLike = 0.0
        self.algal_death_rate: ArrayLike = 0.0
        # H2-2 N-fixation cross-process caches (default -> the
        # DIN-drawing growth equals the full growth, nothing fixed/sunk
        # -> Nitrogen/N2 byte-unchanged -> bit-identical).
        self.algal_din_growth_rate: ArrayLike = 0.0
        self.algal_n_fixation_rate: ArrayLike = 0.0
        self.algal_n2_fixation_sink: ArrayLike = 0.0
        # H2-2 low-DO: persisted per-(group,cell) continuous-low-DO
        # clock + the run()-computed elevated-mortality mask / DOX the
        # DO3 respiration gate consults. None -> inactive (default).
        self._low_do_clock = None
        self._low_do_mortality_active = None
        self._dox_for_lowdo = None
        self.algal_settling_rate: ArrayLike = 0.0
        self.algal_nh4_uptake_fraction: ArrayLike = 0.5
        self.algal_orgn_from_mortality_rate: ArrayLike = 0.0
        self.algal_orgp_from_mortality_rate: ArrayLike = 0.0
        self.algal_poc_from_mortality_rate: ArrayLike = 0.0
        self.algal_doc_from_mortality_rate: ArrayLike = 0.0
        # Phase 3.5 inter-process coupling: POM consumer reads this
        # cache to avoid re-computing the v1 settling flux inline.
        # v1 ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2`` (mg/L/d).
        self.algal_pom_from_settling_rate: ArrayLike = 0.0

        # Diagnostics handle is set in init_process when a v3 Model is
        # available; otherwise a local Diagnostics is used so
        # clip_negative_state has somewhere to record. Lazy-imported
        # for the same circular-import reason as ALGAE_DEFAULTS.
        from clearwater_modules_v3.utils.numerics import Diagnostics
        self.diagnostics = Diagnostics()

        # H2-5: persisted per-(cell[,group]) previous-wet state for the
        # rewet-seed dry->wet transition detector (the _low_do_clock
        # persisted-state precedent). None until the first run().
        # Inherited by BenthicAlgae (its __init__ calls this one).
        self._prev_wet = None

        Process.__init__(self, time_step)

    def _resolve_group_params(self, parameters, ngroups: int) -> None:
        """Resolve per-group parameters onto the instance.

        ``parameters`` is the legacy flat dict (single group, or broadcast
        to all groups) or a list of per-group override dicts.
        ``self.group_params`` is the length-``ngroups`` list of merged
        dicts. ``ngroups == 1`` takes the *exact* pre-refactor scalar path
        (the spec-sanctioned "exact-shape preservation when nal=1"
        mitigation, multi-group spec Section 7), so the single-group
        trajectory is bit-identical to the terminal gold-standard baseline
        (plan Section 1.1). ``ngroups > 1`` stores each numeric parameter
        as a ``self._GROUP_DIM``-dimensioned DataArray that xarray
        broadcasts cell x group; the elementwise rate/limit/mortality math
        is unchanged and broadcasts naturally. Selectors stay scalar (the
        option ladders are not array-valued; per-group selectors are the
        deferred xr.where follow-up).
        """
        self.nal = int(ngroups)
        if isinstance(parameters, list):
            group_overrides = [dict(p or {}) for p in parameters]
        else:
            group_overrides = [dict(parameters or {}) for _ in range(self.nal)]
        if len(group_overrides) != self.nal:
            raise ValueError(
                f"{type(self).__name__}: parameters list length "
                f"{len(group_overrides)} != group count {self.nal}"
            )

        all_override_keys = (
            set().union(*group_overrides) if group_overrides else set()
        )
        for key in sorted(all_override_keys - set(self.DEFAULTS)):
            logger.warning(
                "%s: unknown parameter %r in 'parameters'; ignoring "
                "(not in DEFAULTS).",
                type(self).__name__, key,
            )

        self.group_params: list[dict] = [
            {**self.DEFAULTS, **ov} for ov in group_overrides
        ]
        # group-0 overrides reproduce the pre-refactor behavior exactly
        # at single-group; used by the _FDP fallback in __init__.
        self._group0_overrides = group_overrides[0]

        if self.nal == 1:
            merged = self.group_params[0]
            for k, v in merged.items():
                setattr(self, k, v)
        else:
            # Per-group: every parameter -- including the growth/light
            # selectors -- becomes a ``_GROUP_DIM``-dimensioned array.
            # The rate_growth / limit_light option ladders handle a
            # per-group selector via xr.where; the scalar nal=1 path
            # above is byte-unchanged (bit-identical to the baseline).
            for k in self.DEFAULTS:
                values = [gp[k] for gp in self.group_params]
                setattr(
                    self, k,
                    xr.DataArray(np.asarray(values), dims=self._GROUP_DIM),
                )

    @ProcessFactory.register("floating_algae")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "FloatingAlgae":
        return FloatingAlgae(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        # The nutrient-availability flags are enabled unconditionally by
        # design (NSM1 floating algae always couples to N and P; the
        # actual limitation is governed by KsN/KsP and the registry
        # concentrations, not by a process-presence gate). This matches
        # the v1 kinetic contract and the parity-test fixtures, which
        # set the same three flags. Not an incomplete stub.
        self.use_nitrate = True
        self.use_ammonium = True
        self.use_phosphate = True

        # Phase 2.A: capture the v3 Model's run-level Diagnostics handle
        # so clip_negative_state can route clip events into the run
        # diagnostics. v2's Model does not have this attribute; in that
        # case the Process keeps its locally-instantiated Diagnostics.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run the floating algae process.

        Pattern-alignment spec §3 patterns A–J: reads forcings at top
        (A); delegates rate composition to ``_change_with_components``
        (B); applies Forward Euler with unconditional clip-with-log
        (C, D); persists primary output (E); caches step-scoped rates
        on ``self.<name>`` (F); opportunistically writes diagnostics
        (G).

        """
        # --- State and forcing reads (pattern A) ---
        algae = registry.get_at_time("algae_floating", time)
        ammonium = registry.get_at_time("ammonium", time)
        nitrate = registry.get_at_time("nitrate", time)
        # Phase 8.A: read the canonical v3 inorganic-P state name "tip".
        # The legacy v2 name "phosphorus_total_inorganic" (still used by
        # v2 Riverine and a handful of v2-era YAML configs) is supported
        # as a fallback so older configs continue to run unchanged.
        if "tip" in registry:
            phosphorus_total_inorganic = registry.get_at_time("tip", time)
        else:
            phosphorus_total_inorganic = registry.get_at_time(
                "phosphorus_total_inorganic", time
            )
        depth = registry.get_at_time("depth", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        # S4-2 lagged silica coupling: the previous sub-step DSi (the
        # Silica Process fires after the algae processes). Absent when
        # use_silica=false -> None -> f_Si unused (the
        # si_limitation_option=1 default also skips it) -> bit-identical.
        self._lagged_dsi = (
            registry.get_at_time("DSi", time) if "DSi" in registry else None
        )
        # S4-3 lagged CO2 coupling: previous sub-step [CO2*] from the
        # Alkalinity carbonate solver (fires after algae). Absent when
        # use_pH_solver=false -> None -> f_CO2 unused (the
        # co2_limitation_option=1 default also skips it) -> bit-identical.
        self._lagged_co2star = (
            registry.get_at_time("CO2_star", time)
            if "CO2_star" in registry else None
        )
        # ``solar_radiation`` is total broadband shortwave (W/m^2). Algal
        # photosynthesis responds to photosynthetically active radiation
        # only, and ``KL`` (``light_limitation_constant``) is a PAR-scale
        # half-saturation value. Convert at the process boundary, mirroring
        # NSM1 v1 ``processes.py:287`` (``PAR = q_solar * Fr_PAR``).
        # NSM1-SCI-A3 fix (gold-standard spec B1): pre-fix v3 passed total
        # shortwave straight into ``limit_light`` against the PAR-scale
        # ``KL``, under-limiting light and over-predicting algal growth
        # ~30-60% wherever light is the binding constraint (a v1->v3
        # regression -- v1 applied Fr_PAR, v3 had dropped it).
        solar_shortwave = registry.get_at_time("solar_radiation", time)
        solar = solar_shortwave * self.Fr_PAR

        # --- H2-2 low-DO algal response (gated; default-off
        # short-circuits -> no-op -> bit-identical). Advances the
        # persisted per-(group,cell) continuous-low-DO clock ONCE per
        # substep here, and sets the elevated-mortality mask + the DOX
        # the DO3 respiration gate consults (rate_death /
        # rate_respiration self-consult these). ``oxygen_dissolved`` is
        # an OPTIONAL read (lagged-style; not in ``variables``) so the
        # default algae trajectory and wet-mask set are unchanged. ---
        dox_lowdo = (
            registry.get_at_time("oxygen_dissolved", time)
            if "oxygen_dissolved" in registry
            else None
        )
        self._update_low_do_state(dox_lowdo, depth)

        # --- Fused rate composition (pattern B) ---
        rate, components = self._change_with_components(
            algae=algae,
            depth=depth,
            water_temperature=water_temperature,
            phosphorus_total_inorganic=phosphorus_total_inorganic,
            ammonium=ammonium,
            nitrate=nitrate,
            solar=solar,
        )

        # --- Cache step-scoped rates on ``self.<name>`` (pattern F) ---
        # Names match REGISTRY_DIAGNOSTICS. The growth/respiration/
        # settling/death/mortality-routing/nh4-uptake-fraction caches
        # are *also* set as side effects of the helpers called inside
        # ``_change_with_components``; the setattr loop here is
        # idempotent on those names (same value) and adds the new
        # ``algal_light_limitation`` / ``algal_nutrient_limitation_*``
        # entries that did not have a self-cache before Phase 5.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- H2-2 N-fixation cross-process caches (gated). Uses the
        # finalized ``self.algal_growth_rate``. ``algal_n_fixation_rate``
        # = the bypassed-N demand the group does NOT draw from DIN
        # (Nitrogen subtracts it from algal DIN uptake; options 1 & 2);
        # ``algal_n2_fixation_sink`` = the part N2 sinks (option 2 only,
        # so total N closes). Default option 0 -> both 0 -> Nitrogen/N2
        # byte-unchanged -> bit-identical. ---
        self._cache_n_fixation(nitrate, ammonium)

        # --- Forward Euler in days (pattern C; Bug #4) ---
        dt_days = self.time_step.total_seconds() / 86400.0
        algae_new = algae + rate * dt_days

        # --- Clip-with-log per the resolved Q7 contract (pattern D) ---
        # Clip target is exactly 0 (Monod ratios are well-defined at C=0).
        # Step attribution is automatic via ``diagnostics.current_step``
        # (Phase 0.6 Q1); import is module-level (Phase 1.C).
        algae_new = clip_negative_state(
            algae_new, "algae_floating", self.diagnostics
        )

        # --- H2-5 biomass floor + rewet seeding (gated; default off
        # short-circuits -> object unchanged -> bit-identical). After
        # clip, before persist, so the persisted state carries the
        # floor (spec §2.7). Non-conservative by design; the injected
        # mass is ledgered to Diagnostics (the contract). ---
        algae_new = self._apply_biomass_floor_and_rewet(
            algae_new, depth, "algae_floating"
        )

        # --- Persist primary output (pattern E; Bug #16) ---
        registry.set_at_time("algae_floating", time, algae_new)

        # --- Opportunistic diagnostic registry writes (pattern G) ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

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
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for FloatingAlgae.

        ``rate`` is the net per-day algal rate of change (ug-Chla/L/d).
        ``components`` is the dict[str, ArrayLike] indexed by
        ``REGISTRY_DIAGNOSTICS``.

        Code-motion-only refactor of ``run``'s former inline
        composition (§11.6): operand order, intermediate names, and
        kinetic-helper calls are preserved verbatim. The new
        ``algal_light_limitation`` / ``algal_nutrient_limitation_*``
        diagnostics are computed by separate (pure-function) calls to
        ``limit_light`` / ``limit_nitrogen`` / ``limit_phosphorus``;
        ``rate()`` invokes the same helpers internally and the values
        are bit-identical.

        """
        # Bug #15: compute fdp via the v3 partitioning utility instead of
        # the previous hard-coded 0.5.
        from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition
        phosphate_fraction_dissolved = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=self.Solid,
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

        # NH4-uptake fraction so Nitrogen.run can split algal N uptake
        # between NH4 and NO3 (v1 ApUptakeFr_NH4). Side-effect parity
        # with the pre-Phase-5 ``run`` body, which assigned this
        # attribute directly. The pattern F setattr loop in ``run``
        # (which iterates REGISTRY_DIAGNOSTICS) is idempotent on this
        # name.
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

        Also caches ``algal_pom_from_settling_rate`` (Phase 3.5
        inter-process coupling) per v1
        ``POM_algal_settling = vsap * Ap * (AWd/AWa) / h2`` (mg/L/d).
        Note: this is a *settling* flux, not a mortality flux. It is
        cached here for symmetry with the mortality routing helpers and
        because the POM consumer reads it via the same step-scoped Q10
        GS-rates pattern.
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

    def _compute_f_si(self) -> ArrayLike:
        """Per-group silica growth-limitation factor f_Si (S4-2).

        ``FSi = DSi / (DSi + KsSi)`` capped at 1.0, with the Fortran
        guard ``DSi+KsSi<=0 -> 0`` (NSM2 ``modAlgae``
        ``AlgaeNutrientLimitation``). ``KsSi`` is the Step-1 reserved
        per-group hook (≡ Fortran ``KsSip``; D-Si-2). ``DSi`` is the
        previous sub-step value cached by ``run`` in
        ``self._lagged_dsi`` (lagged coupling -- the Silica Process
        fires after the algae processes). Returns ``1.0`` when DSi is
        unavailable; the ``si_limitation_option`` gating in
        ``rate_growth`` is what actually decides whether this is used.
        """
        dsi = getattr(self, "_lagged_dsi", None)
        if dsi is None:
            return 1.0
        kssi = self.KsSi
        denom = dsi + kssi
        if (
            isinstance(denom, xr.DataArray)
            or isinstance(dsi, xr.DataArray)
            or isinstance(kssi, xr.DataArray)
        ):
            f = xr.where(
                denom <= 0.0,
                0.0,
                dsi / xr.where(denom <= 0.0, 1.0, denom),
            )
            return xr.where(f > 1.0, 1.0, f)
        if denom <= 0.0:
            return 0.0
        f = dsi / denom
        return 1.0 if f > 1.0 else f

    def _compute_f_co2(self) -> ArrayLike:
        """Per-group CO2 growth-limitation factor f_CO2 (S4-3, D-A-5).

        ``f_CO2 = [CO2*] / ([CO2*] + KsCO2)`` capped at 1.0 (Monod;
        same form as f_Si). ``[CO2*]`` (mg-C/L) is the previous
        sub-step value cached by ``run`` in ``self._lagged_co2star``
        (lagged -- the Alkalinity carbonate solver fires after the
        algae processes). ``KsCO2`` is the reserved per-group hook
        (default 0.0 -> f_CO2 == 1, inert even at
        co2_limitation_option=2 until calibrated). Returns 1.0 when
        [CO2*] is unavailable (solver off); the gating in
        ``rate_growth`` decides whether this is used.
        """
        co2 = getattr(self, "_lagged_co2star", None)
        if co2 is None:
            return 1.0
        ksco2 = self.KsCO2
        denom = co2 + ksco2
        if (
            isinstance(denom, xr.DataArray)
            or isinstance(co2, xr.DataArray)
            or isinstance(ksco2, xr.DataArray)
        ):
            f = xr.where(
                denom <= 0.0,
                0.0,
                co2 / xr.where(denom <= 0.0, 1.0, denom),
            )
            return xr.where(f > 1.0, 1.0, f)
        if denom <= 0.0:
            return 0.0
        f = co2 / denom
        return 1.0 if f > 1.0 else f

    def _fold_extra_limiters(
        self,
        rate: ArrayLike,
        growth_rate: ArrayLike,
        lp: ArrayLike,
        ln: ArrayLike,
        ll: ArrayLike,
    ) -> ArrayLike:
        """Fold the gated Step-4 extra growth limiters (Si: D-Si-1;
        CO2: D-A-5) into ``rate``, symmetric with N/P per
        ``growth_rate_option``.

        A group's factor binds ONLY where its ``*_limitation_option ==
        2`` (it is neutralized to 1.0 elsewhere -- the exact no-op for
        the multiplicative and min composes). When no group activates
        Si or CO2 the input ``rate`` is returned unchanged ->
        byte-identical -> bit-identical to 6c10f36. Reproduces the
        S4-2 Si-only behavior exactly (extras = {f_Si}: mult x f_Si;
        min(fN,fP,f_Si); 3-term harmonic). With both active: mult x
        f_Si x f_CO2; min(fN,fP,f_Si,f_CO2); per-group n-term harmonic
        (n = 2 + #active), selected via the explicit
        neither/Si/CO2/both cases so a group with no active extra
        keeps its original 2-term harmonic.
        """
        si_opt = getattr(self, "si_limitation_option", 1)
        co2_opt = getattr(self, "co2_limitation_option", 1)
        si_on = isinstance(si_opt, xr.DataArray) or si_opt != 1
        co2_on = isinstance(co2_opt, xr.DataArray) or co2_opt != 1
        if not (si_on or co2_on):
            return rate

        si_b = (si_opt == 2)
        co2_b = (co2_opt == 2)
        f_si = (
            xr.where(si_b, self._compute_f_si(), 1.0) if si_on else 1.0
        )
        f_co2 = (
            xr.where(co2_b, self._compute_f_co2(), 1.0) if co2_on else 1.0
        )

        mult = growth_rate * lp * ln * ll * f_si * f_co2

        m = xr.where(lp > ln, ln, lp)
        m = xr.where(f_si < m, f_si, m)
        m = xr.where(f_co2 < m, f_co2, m)
        lim = growth_rate * m * ll

        # Harmonic: per-group variable-n. Safe-divide the extra terms
        # (the bad-mask zeroes any cell where an *active* term is 0).
        inv_si = xr.where(si_b, 1.0 / xr.where(f_si > 0.0, f_si, 1.0), 0.0)
        inv_co2 = xr.where(
            co2_b, 1.0 / xr.where(f_co2 > 0.0, f_co2, 1.0), 0.0
        )
        inv = 1.0 / ln + 1.0 / lp + inv_si + inv_co2
        nterm = (
            2.0
            + xr.where(si_b, 1.0, 0.0)
            + xr.where(co2_b, 1.0, 0.0)
        )
        bad = (
            (ln == 0.0)
            | (lp == 0.0)
            | (si_b & (f_si == 0.0))
            | (co2_b & (f_co2 == 0.0))
        )
        harm = xr.where(bad, 0, growth_rate * ll * nterm / inv)

        opt = self.growth_rate_option
        if isinstance(opt, xr.DataArray):
            rate_x = xr.where(
                opt == 1, mult, xr.where(opt == 2, lim, harm)
            )
        elif opt == 1:
            rate_x = mult
        elif opt == 2:
            rate_x = lim
        elif opt == 3:
            rate_x = harm
        else:
            raise ValueError("Invalid growth rate option")

        # Groups with NO active extra keep the original ``rate``
        # (incl. their original 2-term harmonic); groups with >=1
        # active extra use the folded rate.
        any_extra = si_b | co2_b
        return xr.where(any_extra, rate_x, rate)

    # ------------------------------------------------------------------
    # H2-1 D-HAB-T: 4-coefficient Thornton-Lessem temperature response
    # (W2 w2modules.F90:375-384 FR/FF; water-quality.f90:241-245
    # ATRMR/ATRMF/ATRM). Gated per-group by ``t_response_option``
    # (0 = legacy arrhenius f_T, default). The ``_t_response_active``
    # short-circuit reproduces the ``_fold_extra_limiters`` precedent:
    # when no group activates option 1 the existing arrhenius path is
    # byte-unchanged -> bit-identical, and the (potentially degenerate
    # for placeholder defaults) FR/FF math is never evaluated.
    # ------------------------------------------------------------------
    def _t_response_active(self) -> bool:
        opt = self.t_response_option
        return isinstance(opt, xr.DataArray) or opt != 0

    def _t_response_factor(self, water_temperature: ArrayLike):
        """Return ``(ATRM, ATRMR, ATRMF)`` -- the Thornton-Lessem
        rising/falling-limb temperature factors (W2 verbatim)."""
        t = water_temperature
        # FR (rising limb): w2modules.F90:375-379.
        lam1 = self.ak1 * np.exp(
            np.log(self.ak2 * (1.0 - self.ak1) / (self.ak1 * (1.0 - self.ak2)))
            / (self.at2 - self.at1) * (t - self.at1)
        )
        # FF (falling limb): w2modules.F90:380-384.
        lam2 = self.ak4 * np.exp(
            np.log(self.ak3 * (1.0 - self.ak4) / (self.ak4 * (1.0 - self.ak3)))
            / (self.at4 - self.at3) * (self.at4 - t)
        )
        atrmr = lam1 / (1.0 + lam1 - self.ak1)
        atrmf = lam2 / (1.0 + lam2 - self.ak4)
        return atrmr * atrmf, atrmr, atrmf

    def _apply_t_response(
        self,
        legacy_rate: ArrayLike,
        base_20: ArrayLike,
        water_temperature: ArrayLike,
        *,
        mortality: bool = False,
    ) -> ArrayLike:
        """Per-group select between the existing arrhenius-corrected
        ``legacy_rate`` (t_response_option == 0) and the Thornton-Lessem
        rate. Growth/respiration use ``ATRM * base_20``; mortality uses
        the double-limb ``(ATRMR + 1 - ATRMF) * base_20`` (W2
        water-quality.f90:701). Short-circuits to ``legacy_rate``
        (byte-unchanged) when no group activates -> bit-identical."""
        if not self._t_response_active():
            return legacy_rate
        atrm, atrmr, atrmf = self._t_response_factor(water_temperature)
        tl_rate = (
            (atrmr + 1.0 - atrmf) * base_20 if mortality else atrm * base_20
        )
        return xr.where(self.t_response_option == 0, legacy_rate, tl_rate)

    # ------------------------------------------------------------------
    # H2-2 D-HAB-NFIX / D-HAB-LOWDO / D-H22-DO3 (all per-group,
    # default-off, short-circuited -> bit-identical). Cyanobacterial
    # N-fixation (W2 uptake-bypass wq.f90:691-694,1505,1579) and the
    # W2 low-DO algal response (elevated-mortality clock + anoxic DO3
    # respiration gate, wq.f90:298-305,700-702).
    # ------------------------------------------------------------------
    def _n_fix_any(self) -> bool:
        opt = getattr(self, "n_fixation_option", 0)
        return isinstance(opt, xr.DataArray) or opt != 0

    def _low_do_any(self) -> bool:
        opt = getattr(self, "low_do_option", 0)
        return isinstance(opt, xr.DataArray) or opt != 0

    # ------------------------------------------------------------------
    # H2-5 (D1 / D-HAB-FLOOR-LEDGER): biomass floor + rewet seeding.
    # NON-CONSERVATIVE-BY-DESIGN calibration device (W2 ALG_MIN
    # precedent -- ALG_MIN is NOT in the in-use W2 tree, so a
    # prior-W2-version precedent, not a Tier-5 oracle; rewet seed is
    # v3-native). The injected mass is ledgered to Diagnostics; that
    # ledger IS the contract (NOT closure). Enforced AFTER the
    # Forward-Euler + clip and BEFORE the registry persist, so the
    # persisted state already carries the floor (spec §2.7). Inherited
    # by BenthicAlgae. Both params 0.0 default -> short-circuit (the
    # algae_new object is returned unchanged) -> bit-identical.
    # ------------------------------------------------------------------
    def _floor_seed_any(self) -> bool:
        bf = getattr(self, "biomass_floor", 0.0)
        rs = getattr(self, "rewet_seed", 0.0)
        return (
            isinstance(bf, xr.DataArray) or bf != 0.0
            or isinstance(rs, xr.DataArray) or rs != 0.0
        )

    def _apply_biomass_floor_and_rewet(
        self, algae_new: ArrayLike, depth: ArrayLike, name: str
    ) -> ArrayLike:
        """Enforce ``biomass >= biomass_floor`` on wet cells and reseed
        to ``rewet_seed`` on a dry->wet transition; ledger the injected
        mass. ``wet = depth > 1e-8`` (the v3 dry-cell signal, the
        ``_update_low_do_state`` ``is_dry = depth<=1e-8`` precedent).
        No floor/seed set -> the input object is returned unchanged ->
        byte-for-byte the integrated base."""
        if not self._floor_seed_any():
            return algae_new
        wet = depth > 1.0e-8
        prev = self._prev_wet
        if prev is None or np.shape(np.asarray(prev)) != np.shape(
            np.asarray(wet)
        ):
            # First call / shape change: no transition on this step
            # (the IC is the start biomass, not a rewet event).
            prev = wet
        rewet = (~prev) & wet
        self._prev_wet = wet

        bf = self.biomass_floor
        rs = self.rewet_seed
        before = algae_new
        # Floor: max(biomass, biomass_floor) where the cell is wet.
        floored = xr.where(
            wet, xr.where(algae_new < bf, bf, algae_new), algae_new
        )
        # Rewet seed: max(biomass, rewet_seed) on dry->wet only.
        seeded = xr.where(
            rewet, xr.where(floored < rs, rs, floored), floored
        )
        record_floor_seed_injection(
            name, "floor", floored - before, self.diagnostics
        )
        record_floor_seed_injection(
            name, "rewet", seeded - floored, self.diagnostics
        )
        return seeded

    def _n_fix_active(self, nitrate: ArrayLike, ammonium: ArrayLike):
        """Per-group/cell N-fixation-active mask: option!=0 &
        is_n_fixer & TIN < crit_tin (W2 wq.f90:692-694). ``None`` when
        no group enables N-fixation (caller short-circuits)."""
        if not self._n_fix_any():
            return None
        tin = nitrate + ammonium
        return (
            (self.n_fixation_option != 0)
            & (self.is_n_fixer)
            & (tin < self.crit_tin)
        )

    def _update_low_do_state(self, dox: ArrayLike, depth: ArrayLike):
        """Advance the persisted continuous-low-DO clock ONCE per
        substep (W2 ``DELT_LOW_DO = (DELT_LOW_DO + DLT)*DO4``,
        wq.f90:300-305) and set the elevated-mortality mask. The clock
        is zeroed where DO recovers (W2) AND where the cell is dry
        (depth<=eps; v3 dry-cell-robustness contract -- W2 has no dry
        handling). Short-circuits (state stays None) when no group
        enables the low-DO response -> rate_death/rate_respiration are
        byte-unchanged -> bit-identical."""
        if not self._low_do_any() or dox is None:
            self._low_do_mortality_active = None
            self._dox_for_lowdo = None
            return
        dt_days = self.time_step.total_seconds() / 86400.0
        zeros = dox * 0.0
        clock = self._low_do_clock
        if clock is None or np.shape(np.asarray(clock)) != np.shape(
            np.asarray(dox)
        ):
            clock = zeros
        is_low = dox < self.o2lim          # W2 DO4 (1 when O2<ALG_O2LIM)
        is_dry = depth <= 1.0e-8           # v3 dry-cell signal
        clock = xr.where(
            is_dry, 0.0, (clock + dt_days) * xr.where(is_low, 1.0, 0.0)
        )
        self._low_do_clock = clock
        self._low_do_mortality_active = (
            (self.low_do_option != 0) & (clock > self.crit_t_low_do)
        )
        self._dox_for_lowdo = dox

    def _cache_n_fixation(
        self, nitrate: ArrayLike, ammonium: ArrayLike
    ) -> None:
        """Cache the bypassed-N demand for the cross-process N
        accounting (uses the finalized ``self.algal_growth_rate``).
        ``algal_n_fixation_rate`` = growth N demand the group does NOT
        draw from DIN (Nitrogen subtracts it; options 1 & 2);
        ``algal_n2_fixation_sink`` = the part N2 sinks (option 2 only).
        Default option 0 -> mask None -> both 0 -> bit-identical."""
        mask = self._n_fix_active(nitrate, ammonium)
        if mask is None:
            # Default / no N-fixer: DIN-drawing growth == full growth
            # (byte-identical), nothing fixed.
            self.algal_din_growth_rate = self.algal_growth_rate
            self.algal_n_fixation_rate = 0.0
            self.algal_n2_fixation_sink = 0.0
            return
        rna = self.AWn / self.AWa  # mg-N/ug-Chla
        # The growth that still draws DIN (0 for the fixing fraction):
        # ammonium_growth() and Nitrogen's NO3 uptake both consume this,
        # so the DIN debit and the bypassed-N demand below are
        # algebraically the same quantity -> conservation closes by
        # construction. Biomass still grows at the full algal_growth_rate
        # (DOX/Carbon/P consumers are unaffected).
        self.algal_din_growth_rate = xr.where(
            mask, 0.0, self.algal_growth_rate
        )
        demand = self.algal_growth_rate * rna  # bypassed-N demand
        self.algal_n_fixation_rate = xr.where(mask, demand, 0.0)
        self.algal_n2_fixation_sink = xr.where(
            mask & (self.n_fixation_option == 2), demand, 0.0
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
        # H2-1 D-HAB-T: per-group Thornton-Lessem swap (no-op /
        # byte-unchanged at the default t_response_option == 0).
        growth_rate = self._apply_t_response(
            growth_rate, self.growth_rate_max, water_temperature
        )

        # Per-group selector (nal>1): the option is a per-group array;
        # compute every candidate and select per group. The scalar
        # nal=1 branches below are byte-unchanged (bit-identical).
        if isinstance(self.growth_rate_option, xr.DataArray):
            _opt = self.growth_rate_option
            _bad = set(
                int(v) for v in np.unique(np.asarray(_opt.values))
            ) - {1, 2, 3}
            if _bad:
                raise ValueError(
                    f"Invalid growth rate option(s): {sorted(_bad)}"
                )
            _mult = growth_rate * limit_phosphorus * limit_nitrogen * limit_light
            _lim = xr.where(
                limit_phosphorus > limit_nitrogen,
                growth_rate * limit_nitrogen * limit_light,
                growth_rate * limit_phosphorus * limit_light,
            )
            _harm_raw = (
                growth_rate
                * limit_light
                * 2.0
                / (1.0 / limit_nitrogen + 1.0 / limit_phosphorus)
            )
            _harm = xr.where(
                (limit_nitrogen == 0.0) | (limit_phosphorus == 0.0),
                0,
                _harm_raw,
            )
            rate = xr.where(
                _opt == 1, _mult, xr.where(_opt == 2, _lim, _harm)
            )
        # Multiplicative
        elif self.growth_rate_option == 1:
            rate = growth_rate * limit_phosphorus * limit_nitrogen * limit_light
        # Limiting Nutrient
        elif self.growth_rate_option == 2:
            rate = xr.where(
                limit_phosphorus > limit_nitrogen,
                growth_rate * limit_nitrogen * limit_light,
                growth_rate * limit_phosphorus * limit_light,
            )
        # Harmonic Mean
        # Phase 9.A.1 audit F14: zero-guard should fire when FN==0 OR
        # FP==0 (avoid division by zero in 1/FN + 1/FP). The previous
        # form fired when FP==1 (i.e. when phosphorus is fully
        # non-limiting), shutting down growth precisely when P is
        # saturating — opposite of intent. v1/Fortran fire on
        # ``(FN == 0) | (FP == 0)``.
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
            raise ValueError("Invalid growth rate option")

        # --- S4-2/S4-3 extra growth limiters (Si: D-Si-1; CO2: D-A-5),
        # folded symmetric with N/P per growth_rate_option. Skipped
        # entirely when no group activates option 2 -> ``rate`` is
        # byte-unchanged -> bit-identical to 6c10f36. ---
        rate = self._fold_extra_limiters(
            rate,
            growth_rate,
            limit_phosphorus,
            limit_nitrogen,
            limit_light,
        )

        result = rate * algae
        # Cache for downstream consumers (Q10 GS-rates pattern).
        # Sanitize NaN at the cache source — see ``_sanitize_cache`` docstring
        # for rationale (NaN here poisons DOX/Nitrogen/Phosphorus rate sums).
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
        # H2-1 D-HAB-T: double-limb mortality (ATRMR+1-ATRMF)*kdp_20
        # when t_response_option == 1; byte-unchanged at default 0.
        corrected_death_rate = self._apply_t_response(
            corrected_death_rate,
            self.death_rate,
            water_temperature,
            mortality=True,
        )
        # H2-2 D-HAB-LOWDO: once the continuous-low-DO clock exceeds
        # crit_t_low_do the group's mortality switches to the elevated
        # am_low_do (W2 wq.f90:701-702). Self-consults the
        # run()-computed mask; None (default / no low_do group) ->
        # byte-unchanged -> bit-identical.
        if self._low_do_mortality_active is not None:
            corrected_death_rate = xr.where(
                self._low_do_mortality_active,
                self.am_low_do,
                corrected_death_rate,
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
        # H2-1 D-HAB-T: ATRM*krp_20 when t_response_option == 1;
        # byte-unchanged at default 0. (W2 also gates respiration by a
        # low-DO anoxia switch DO3 -- that is H2-2 scope, not H2-1.)
        corrected_respiration_rate = self._apply_t_response(
            corrected_respiration_rate,
            self.repiration_rate,
            water_temperature,
        )
        # H2-2 D-H22-DO3: anoxic-respiration gate -- zero dark
        # respiration where low_do_option is active AND the cell is
        # anoxic (W2 DO3 = step(O2>1e-10); ARR=ATRM*AR*DO3,
        # wq.f90:298,700). Self-consults the run()-computed DOX; None
        # (default / no low_do group) -> byte-unchanged -> bit-identical.
        if self._dox_for_lowdo is not None:
            corrected_respiration_rate = corrected_respiration_rate * xr.where(
                (self.low_do_option != 0)
                & (self._dox_for_lowdo <= 1.0e-10),
                0.0,
                1.0,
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
        if not self.use_phosphate:
            return 1.0

        rate_raw = (
            fraction_dissolved
            * concentration
            / (
                self.phosphorus_michaelis_menton_constant
                + fraction_dissolved * concentration
            )
        )

        # Bug fix: x == np.nan is always False per IEEE 754. Use isnull.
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

        # Bug fix: x == np.nan is always False per IEEE 754. Use isnull.
        if isinstance(rate_raw, xr.DataArray):
            rate = xr.where(rate_raw.isnull(), 0.0, rate_raw)
        else:
            rate = xr.where(np.isnan(rate_raw), 0.0, rate_raw)
        # any rates > 1 are limiting
        rate = xr.where(rate > 1, 1, rate)

        # H2-2 D-HAB-NFIX: a diazotroph below its critical TIN is not
        # N-limited (W2 wq.f90:692-694 forces ANLIM ~ 1). f_N -> 1
        # where N-fixation is active. Short-circuits (mask None) when
        # no group enables N-fixation -> byte-unchanged -> bit-identical.
        nfix = self._n_fix_active(nitrate, ammonium)
        if nfix is not None:
            rate = xr.where(nfix, 1.0, rate)

        return rate

    # ------------------------------------------------------------------
    # H2-1 D-HAB-BUOY (Q1 (a)): buoyant-cyanobacteria surface-light
    # sub-model. A group with (is_buoyant and surface_light_option==1)
    # has its depth-integrated light factor evaluated over the top
    # ``f_surf`` fraction of the depth only. Short-circuits to the
    # original ``depth`` object when no group activates -> the existing
    # formulas are byte-unchanged -> bit-identical. Vertical migration
    # (Q1 (b)) is excluded (transport). Floating algae only.
    # ------------------------------------------------------------------
    def _surface_light_active(self) -> bool:
        opt = getattr(self, "surface_light_option", 0)
        return isinstance(opt, xr.DataArray) or opt != 0

    def _effective_light_depth(self, depth: ArrayLike) -> ArrayLike:
        if not self._surface_light_active():
            return depth  # same object -> byte-unchanged at default
        gate = (self.is_buoyant) & (self.surface_light_option == 1)
        return xr.where(gate, self.f_surf * depth, depth)

    # H2-1 D-H21-PI/D-H21-PJ: Platt-Jassby (light option 4). No
    # elementary closed-form depth integral over the Beer-Lambert
    # profile (cf. the closed-form options 1-3), so the depth-averaged
    # factor is a fixed n-point midpoint quadrature of the instantaneous
    # Platt & Jassby (1976) factor (1 - e^{-alpha*I})*e^{-beta*I} over
    # the light profile I(z) = I_surf * e^{-lambda*z}, z in [0, depth].
    # Selected only when a group sets light_limitation_option == 4.
    _PJ_QUAD_N: int = 25

    def _platt_jassby(
        self,
        depth: ArrayLike,
        surface_light_intensity: ArrayLike,
    ) -> ArrayLike:
        lam = self.light_attenuation_coefficient
        n = self._PJ_QUAD_N
        acc = 0.0
        for i in range(n):
            z = ((i + 0.5) / n) * depth
            i_z = surface_light_intensity * np.exp(-lam * z)
            acc = acc + (1.0 - np.exp(-self.alpha_pi * i_z)) * np.exp(
                -self.beta_pi * i_z
            )
        return acc / n

    def limit_light(
        self,
        algae: ArrayLike,
        depth: ArrayLike,
        surface_light_intensity: ArrayLike,
    ) -> ArrayLike:
        """Compute the limiting light for floating algae."""
        # H2-1 (a): top-f_surf weighting for buoyant groups (no-op /
        # same object at the default -> bit-identical).
        depth = self._effective_light_depth(depth)

        # Per-group selector (nal>1): compute every light-model
        # candidate and select per group. Scalar nal=1 branches below
        # are byte-unchanged (bit-identical).
        if isinstance(self.light_limitation_option, xr.DataArray):
            _opt = self.light_limitation_option
            _bad = set(
                int(v) for v in np.unique(np.asarray(_opt.values))
            ) - {1, 2, 3, 4}
            if _bad:
                raise ValueError(
                    f"Invalid light limitation option(s): {sorted(_bad)}"
                )
            _rr1 = (
                (1.0 / (self.light_attenuation_coefficient * depth))
                * np.log(
                    (self.light_limitation_constant + surface_light_intensity)
                    / (
                        self.light_limitation_constant
                        + surface_light_intensity
                        * np.exp(-(self.light_attenuation_coefficient * depth))
                    )
                )
            )
            _rr2 = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                1,
                (
                    (1.0 / (self.light_attenuation_coefficient * depth))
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
                            * np.exp(-self.light_attenuation_coefficient * depth)
                            / self.light_limitation_constant
                            + (
                                (
                                    1.0
                                    + (
                                        surface_light_intensity
                                        * np.exp(
                                            -self.light_attenuation_coefficient * depth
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
            _rr3 = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                0,
                (
                    # H2-1 D-H21-E: W2 / exact e (was the truncated
                    # 2.718; default light option is 1 so the coupled-
                    # demo trajectory is unaffected -> bit-identical).
                    (np.e / (self.light_attenuation_coefficient * depth))
                    * (
                        np.exp(
                            -surface_light_intensity
                            / self.light_limitation_constant
                            * np.exp(-self.light_attenuation_coefficient * depth)
                        )
                        - np.exp(
                            -surface_light_intensity / self.light_limitation_constant
                        )
                    )
                ),
            )
            # H2-1 D-H21-PI/PJ: option 4 = Platt-Jassby (quadrature).
            _rr4 = self._platt_jassby(depth, surface_light_intensity)
            raw_rate = xr.where(
                _opt == 1,
                _rr1,
                xr.where(
                    _opt == 2,
                    _rr2,
                    xr.where(_opt == 3, _rr3, _rr4),
                ),
            )
        # Half-saturation light limitation
        # Phase 9.A.1 audit F5: the ``np.log`` argument must be the
        # ratio (KL+PAR) / (KL+PAR*exp(-Ld)). The previous form split
        # numerator and denominator across the *  /  operators so the
        # log received only (KL+PAR), and the divisor multiplied the
        # final result instead of forming the log argument.
        elif self.light_limitation_option == 1:
            raw_rate = (
                (1.0 / (self.light_attenuation_coefficient * depth))
                * np.log(
                    (self.light_limitation_constant + surface_light_intensity)
                    / (
                        self.light_limitation_constant
                        + surface_light_intensity
                        * np.exp(-(self.light_attenuation_coefficient * depth))
                    )
                )
            )
        # Smith Model
        elif self.light_limitation_option == 2:
            raw_rate = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                1,
                (
                    (1.0 / (self.light_attenuation_coefficient * depth))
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
                            * np.exp(-self.light_attenuation_coefficient * depth)
                            / self.light_limitation_constant
                            + (
                                (
                                    1.0
                                    + (
                                        surface_light_intensity
                                        * np.exp(
                                            -self.light_attenuation_coefficient * depth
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
                    # H2-1 D-H21-E: W2 / exact e (was 2.718). Default
                    # light option is 1, so the coupled-demo trajectory
                    # is unaffected -> bit-identical gate holds.
                    (np.e / (self.light_attenuation_coefficient * depth))
                    * (
                        np.exp(
                            -surface_light_intensity
                            / self.light_limitation_constant
                            * np.exp(-self.light_attenuation_coefficient * depth)
                        )
                        - np.exp(
                            -surface_light_intensity / self.light_limitation_constant
                        )
                    )
                ),
            )
        # Platt-Jassby Model (H2-1 D-H21-PI/PJ; numerical quadrature)
        elif self.light_limitation_option == 4:
            raw_rate = self._platt_jassby(depth, surface_light_intensity)
        else:
            raise ValueError("Invalid light limitation option")

        # conditions where growth is limited to zero
        # no algae present
        rate = xr.where(algae <= 0, 0, raw_rate)
        # light cannot penetrate deep enough
        rate = xr.where(self.light_attenuation_coefficient * depth <= 0, 0, rate)
        rate = xr.where(raw_rate > 1, 1.0, rate)
        return rate

    # ------------------------------------------------------------------
    # NH4 uptake fractionation (v1 ApUptakeFr_NH4) and ammonium coupling
    # ------------------------------------------------------------------

    def _ap_uptake_fr_nh4(
        self, ammonium: ArrayLike, nitrate: ArrayLike
    ) -> ArrayLike:
        """v1 ApUptakeFr_NH4 (lines 1206-1247).

        Returns the NH4 fraction of total inorganic-N uptake by floating
        algae. Uses the algae preference factor PN
        (= ``floating_algae_preference_factor`` here, mirroring v1 PN) and
        the Monod-style competitive form when both NH4 and NO3 are
        active.
        """
        # PN preference factor: prefer the v3 DEFAULTS-merged name PN if
        # the user supplied it; otherwise fall back to a standard 0.5.
        pn = getattr(self, "PN", 0.5)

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
        # H2-2: the NH4 draw uses the DIN-drawing growth (== full
        # growth at default -> byte-identical; 0 for the N-fixing
        # fraction so a diazotroph draws no DIN -- the W2 bypass).
        din_growth = getattr(
            self, "algal_din_growth_rate", self.algal_growth_rate
        )
        return self.algal_nh4_uptake_fraction * rna * din_growth

    # ------------------------------------------------------------------
    # Algal mortality routing helpers (Q10 GS-rates contract)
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
