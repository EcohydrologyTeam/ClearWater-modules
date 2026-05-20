"""v3 NSM1 BenthicAlgae Process (v3-native; not a v2 re-export).

As-implemented record (Phase 2.A, v3 NSM1 design spec Section 11 +
Section 6 bug list). The parallel set of v2-inherited bugs that
Phase 2.A fixed for ``FloatingAlgae`` are **fixed and regression-tested**
here too:

- Integrator (fixed): the broken multiplicative integrator inherited
  from ``FloatingAlgae.run`` was replaced with additive Forward Euler.
- ``ammonium_respiration`` / ``ammonium_growth`` (implemented) per v1
  benthic algae kinetics (NH4_AbRespiration / NH4_AbGrowth) using the
  benthic stoichiometry (BWn) and the depth/Fb area-integration factor.
- NaN guards (fixed): the broken ``rate == np.nan`` comparisons were
  replaced with ``isnull`` / ``np.isnan``.
- Persistence (fixed): updated state is persisted via
  ``registry.set_at_time``.

Irradiance basis (NSM1-SCI-A3, gold-standard spec B1): the
``solar_radiation`` registry variable is **total broadband shortwave**
(W/m^2); benthic photosynthesis responds to PAR and ``KLb`` is a
PAR-scale half-saturation value. ``run`` converts at the process
boundary, ``PAR = solar_radiation * Fr_PAR`` (``Fr_PAR=0.47``), before
``limit_light`` -- mirroring NSM1 v1. The registry variable is not
mutated.

Adopt the v3 ``BALGAE_DEFAULTS`` merge pattern. Algal-mortality routing
methods are added that mirror FloatingAlgae's, using benthic
stoichiometry (BWn, BWp, BWc) and the v1 ``Fw`` (fraction to water
column) and ``Fb`` (fraction of bottom area) factors.
"""

from datetime import datetime, timedelta
import logging

import numpy as np
import xarray as xr

from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from .floating_algae import FloatingAlgae

from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.multigroup import collapse_groups
from clearwater_modules_v3.utils.numerics import clip_negative_state


def _sanitize_cache(value):
    """Replace NaN cells with 0 in a downstream-consumer cache.

    Cached rate variables (``balgae_growth_rate``, ``balgae_respiration_rate``)
    are read by sibling processes (DOX, Nitrogen, Phosphorus) that sum many
    sub-fluxes into a per-cell rate. A NaN in one sub-flux poisons the entire
    cell's rate via the final ``where(isnull, 0, rate)`` sanitization, which
    zeroes the cell rather than just the bad term — freezing the cell's
    state at IC indefinitely.

    The semantically correct value when the rate computation produces NaN
    (typically at cells whose inputs were NaN at an earlier dry step, or
    where ``algae == 0`` makes the rate mathematically 0) is 0, not NaN.
    Sanitizing at the cache source ensures all downstream consumers receive
    a finite contribution.
    """
    if isinstance(value, xr.DataArray):
        return xr.where(value.isnull(), 0, value)
    if isinstance(value, np.ndarray):
        return np.where(np.isnan(value), 0, value)
    if isinstance(value, (int, float)):
        if value != value:  # NaN
            return 0
    return value


# Defer v3 imports to first use; see floating_algae.py for the full
# discussion of the v2 <-> v3 circular-import chain.

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# Inline fallback defaults for partitioning inputs that live in the
# v3 phosphorus / global_vars / carbon modules. Used only when the user
# does not pass them in the merged parameters dict.
_BENTHIC_FDP_DEFAULTS = {
    "kdpo4": 0.0,
    "Solid": 1.0,
    "use_TIP": True,
    # mortality routing fractions (v1 carbon: f_pocb).
    # NSM1-SCI-A2 (gold-standard spec C1, E1 author decision 2026-05-16):
    # 0.5 -> 0.8 (CE-QUAL-W2 ``APOM`` ~0.8; v1 used 0.9). Operative value
    # (Carbon consumes the BenthicAlgae-cached rate); keep consistent with
    # ``parameters/carbon.py`` f_pocb. See parameter_defaults_corrections.md.
    "f_pocb": 0.8,  # fraction of benthic algal mortality C that goes to POC
}


class BenthicAlgae(FloatingAlgae):
    variables = ["benthic_algae", "solar_radiation"]

    # Class-level v3 defaults for benthic algae parameters. Lazy-loaded
    # on first instantiation to avoid the v2 <-> v3 circular import.
    DEFAULTS: dict[str, float | int | bool] = {}

    # Step-1 multi-group: benthic per-group parameters live on the
    # ``balgae_group`` dim (independent of FloatingAlgae's
    # ``algae_group``). Reuses ``FloatingAlgae._resolve_group_params``.
    _GROUP_DIM: str = "balgae_group"

    # Pattern-alignment spec §4 / Appendix A diff: the registry-diagnostics
    # surface BenthicAlgae exposes via the opportunistic-write loop in
    # ``run``. Each name maps to a ``self.<name>`` cache attribute set
    # inside ``_change_with_components`` (or as a side effect of the
    # rate / mortality-routing helpers it calls) and matches the
    # inventory in ``design/clearwater_modules_v3_nsm1_appendix_a_diff.md``
    # §3.
    #
    # The cache attribute names consumed by sibling Processes
    # (Carbon / DOX read ``balgae_growth_rate`` and
    # ``balgae_respiration_rate``; Nitrogen reads
    # ``balgae_nh4_uptake_fraction``; Carbon / Nitrogen / Phosphorus /
    # POM read the ``balgae_*_from_mortality_rate`` family) are
    # preserved attribute names — Phase 5 keeps them exact.
    #
    # Note: this tuple shadows ``FloatingAlgae.REGISTRY_DIAGNOSTICS``;
    # BenthicAlgae's ``run`` (defined below) iterates *this* class's
    # tuple via ``self.REGISTRY_DIAGNOSTICS``.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "balgae_growth_rate",
        "balgae_respiration_rate",
        "balgae_death_rate",
        "balgae_orgn_from_mortality_rate",
        "balgae_orgp_from_mortality_rate",
        "balgae_poc_from_mortality_rate",
        "balgae_doc_from_mortality_rate",
        "balgae_nh4_uptake_fraction",
        "balgae_light_limitation",
        "balgae_nutrient_limitation_n",
        "balgae_nutrient_limitation_p",
    )

    # Phase 9.A.1 wiring fix: BenthicAlgae overrides the legacy-kwarg
    # to v3-DEFAULTS mapping inherited from FloatingAlgae so that
    # benthic-specific defaults (e.g. ``KsNb`` instead of ``KsN``,
    # ``mub_max_20`` instead of ``mu_max_20``) flow into the legacy
    # attribute names that the rate methods read.
    _LEGACY_TO_DEFAULTS: dict[str, str] = {
        "growth_rate_max": "mub_max_20",
        "growth_rate_correction": "mub_max_theta",
        "death_rate": "kdb_20",
        "death_rate_correction_factor": "kdb_theta",
        "repiration_rate": "krb_20",
        "repiration_rate_correction_factor": "krb_theta",
        "light_limitation_constant": "KLb",
        "nitrogen_michaelis_menton_constant": "KsNb",
        "phosphorus_michaelis_menton_constant": "KsPb",
        "density_michaelis_menton_constant": "Ksb",
    }

    def __init__(
        self,
        parameters: dict | list[dict] | None = None,
        nalb: int = 1,
        *args,
        density_michaelis_menton_constant: float | None = None,
        **kwargs,
    ) -> None:
        """Initialize the benthic algae process.

        Args:
            parameters: Optional dict of v3 balgae parameter overrides.
                Merged with the class-level ``DEFAULTS`` (v3
                ``BALGAE_DEFAULTS``). Unknown keys are warned and ignored.
            density_michaelis_menton_constant: Michaelis-Menton constant
                for benthic-density limitation (v1 Ksb). If None, falls
                back to ``Ksb`` (10.0 g-D/m^2) from BALGAE_DEFAULTS.

        Phase 9.A.1 wiring fix: see FloatingAlgae.__init__ for the
        contract. BenthicAlgae overrides ``_LEGACY_TO_DEFAULTS`` so
        the rate methods (most of which are inherited) read benthic-
        specific values (``mub_max_20``, ``kdb_20``, ``KsNb``, etc.)
        rather than the floating-algae shadows.
        """
        # --- Phase 2.A: v3-style parameter merge for BALGAE_DEFAULTS ---
        # Done here rather than relying on FloatingAlgae.__init__ because
        # BenthicAlgae has its own DEFAULTS (BALGAE_DEFAULTS) that
        # override ALGAE_DEFAULTS for benthic-specific parameters.
        # Lazy-load BALGAE_DEFAULTS to break the v2 <-> v3 circular
        # import. Phase 3.5 inter-process coupling: compose ``h2``
        # (active sediment layer thickness) from POM_DEFAULTS so
        # ``balgae_pom_from_mortality_rate`` can be cached without
        # requiring ``h2`` to be passed explicitly. Mirrors the
        # Phase 5.B DOX multi-group composition pattern.
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.balgae import DEFAULTS as BALGAE_DEFAULTS
            from clearwater_modules_v3.parameters.pom import DEFAULTS as POM_DEFAULTS
            composed: dict[str, float | int | bool] = {}
            composed.update(BALGAE_DEFAULTS)
            # h2: active sediment layer thickness (m). Lives in POM_DEFAULTS
            # but is needed by the POM<-BenthicAlgae mortality coupling.
            composed["h2"] = POM_DEFAULTS["h2"]
            # Selector-name remap: BALGAE_DEFAULTS uses
            # ``b_growth_rate_option`` and ``b_light_limitation_option``;
            # the FloatingAlgae rate methods read ``growth_rate_option``
            # and ``light_limitation_option``. Mirror the benthic
            # selectors onto the floating-algae names so the inherited
            # methods read the benthic-specific values.
            if "b_growth_rate_option" in composed:
                composed["growth_rate_option"] = composed["b_growth_rate_option"]
            if "b_light_limitation_option" in composed:
                composed["light_limitation_option"] = composed[
                    "b_light_limitation_option"
                ]
            type(self).DEFAULTS = composed

        # Step-1 Phase 4: resolve per-group benthic parameters via the
        # shared FloatingAlgae resolver, using the ``balgae_group`` dim
        # (``_GROUP_DIM``). nalb==1 is the exact scalar path -- the
        # coupled demo includes BenthicAlgae, so this stays bit-identical
        # to the terminal gold-standard baseline (plan Section 1.1).
        # This also fixes a pre-existing latent bug: BenthicAlgae used to
        # merge ``parameters`` overrides here and then
        # ``FloatingAlgae.__init__(parameters=None)`` reset every attr to
        # the benthic DEFAULTS, silently discarding the overrides.
        # Routing through ``_resolve_group_params`` (plus the guard in
        # ``FloatingAlgae.__init__``) honors them.
        self._resolve_group_params(parameters, nalb)

        # Inline partitioning / routing defaults from non-balgae groups.
        for k, v in _BENTHIC_FDP_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, self._group0_overrides.get(k, v))

        # FloatingAlgae.__init__ does NOT take a `parameters` kwarg here;
        # we already applied the BALGAE_DEFAULTS merge above. Pass
        # parameters=None to FloatingAlgae to skip a second merge against
        # ALGAE_DEFAULTS (which would overwrite our BALGAE values for any
        # non-overlapping keys with algae-pelagic defaults). Legacy v2
        # kwargs pass through unchanged. The Phase 9.A.1 wiring fix
        # (resolving the legacy-kwarg shadow with self._LEGACY_TO_DEFAULTS)
        # runs inside FA.__init__ and uses BenthicAlgae's overridden
        # mapping (``mub_max_20``, ``kdb_20``, ``KsNb``, etc.) because
        # ``self._LEGACY_TO_DEFAULTS`` resolves to the leaf class.
        # ``density_michaelis_menton_constant`` is handled by FA.__init__
        # via the inherited legacy-kwarg path; pass it through kwargs.
        if density_michaelis_menton_constant is not None:
            kwargs["density_michaelis_menton_constant"] = (
                density_michaelis_menton_constant
            )
        FloatingAlgae.__init__(self, parameters=None, *args, **kwargs)

        # Step-scoped rate-variable cache for benthic algae, keyed for the
        # benthic-specific consumer side (v1 NH4_AbRespiration etc.).
        self.balgae_growth_rate: ArrayLike = 0.0
        # H2-2 benthic N-fixation caches (default -> DIN-drawing growth
        # == full growth, nothing fixed/sunk -> bit-identical).
        self.balgae_din_growth_rate: ArrayLike = 0.0
        self.balgae_n_fixation_rate: ArrayLike = 0.0
        self.balgae_n2_fixation_sink: ArrayLike = 0.0
        self.balgae_respiration_rate: ArrayLike = 0.0
        self.balgae_death_rate: ArrayLike = 0.0
        # H2-4 D-HAB-LUXP benthic Droop (default p_luxury_option=0 ->
        # caches 0 / quota None -> Phosphorus/Nitrogen use the existing
        # fixed-stoich path -> bit-identical). balgae_p_uptake /
        # balgae_n_uptake are the volumetric (mg-P|N/L/d) Droop uptake
        # Phosphorus/Nitrogen debit from TIP/DIN instead of
        # rpb*Fb*growth/depth (conservation-by-construction, the H2-2
        # cached-flux precedent). _droop_qp/_droop_qn are the
        # run()-computed cell-quota diagnostics (mg/g-D, QUAL2Kw
        # NIPb/NINb basis) the limit/death helpers self-consult.
        self.balgae_p_uptake: ArrayLike = 0.0
        self.balgae_n_uptake: ArrayLike = 0.0
        self._droop_qp = None
        self._droop_qn = None
        self._droop_intra_p = None
        self._droop_intra_n = None
        self.balgae_nh4_uptake_fraction: ArrayLike = 0.5
        self.balgae_orgn_from_mortality_rate: ArrayLike = 0.0
        self.balgae_orgp_from_mortality_rate: ArrayLike = 0.0
        self.balgae_si_from_mortality_rate: ArrayLike = 0.0  # S4-2 D-Si-3; 0 at BWsi=0
        self.balgae_poc_from_mortality_rate: ArrayLike = 0.0
        self.balgae_doc_from_mortality_rate: ArrayLike = 0.0
        # Phase 3.5 inter-process coupling: POM consumer reads this
        # cache. v1 ``POM_benthic_algae_mortality = Ab * kdb_tc * Fb *
        # (1 - Fw) / h2`` (mg/L/d). Note: this uses ``(1 - Fw)`` (the
        # fraction of mortality NOT released to the water column, which
        # ends up as POM in the active sediment layer); the OrgN / OrgP
        # / POC / DOC routings above use ``Fw`` (the fraction released
        # to the water column) instead.
        self.balgae_pom_from_mortality_rate: ArrayLike = 0.0

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        # Phase 1.D: replace the hardcoded ``use_* = True`` with sibling
        # discovery via ``model.has_process``, matching the FloatingAlgae
        # pattern. Defaults remain ``True`` when ``model`` does not
        # expose ``has_process`` (e.g., legacy test harnesses) for back-compat.
        has_proc = getattr(model, "has_process", None)
        if has_proc is None:
            # Legacy / fixture-only path: keep prior behaviour so isolated
            # unit tests that exercise BenthicAlgae without a real Model
            # continue to work.
            self.use_nitrate = True
            self.use_ammonium = True
            self.use_phosphate = True
        else:
            # When wired through a Model, the per-state-variable flags
            # follow the sibling-Process presence. BenthicAlgae's
            # nutrient-limitation kinetics need NH4 / NO3 / TIP whether
            # or not the matching Process is present, but the *uptake*
            # path (which writes to NH4/NO3/TIP via the rate cache) is
            # only meaningful when a sibling Process consumes those
            # values. Match FloatingAlgae's convention exactly:
            self.use_nitrate = model.has_process("Nitrogen")
            self.use_ammonium = model.has_process("Nitrogen")
            self.use_phosphate = model.has_process("Phosphorus")

        # Capture run-level Diagnostics (Phase 2.0 prerequisite).
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run the benthic algae process.

        Pattern-alignment spec §3 patterns A–J: reads forcings at top
        (A); delegates rate composition to ``_change_with_components``
        (B); applies Forward Euler with unconditional clip-with-log
        (C, D); persists primary output (E); caches step-scoped rates
        on ``self.<name>`` (F); opportunistically writes diagnostics
        (G).

        redundant ``rate_death`` invocation that was deferred from
        Phase 1: ``_change_with_components`` computes ``ab_death`` once
        and reuses it for both the rate composition and the mortality
        routing caches.
        """
        # --- State and forcing reads (pattern A) ---
        algae = registry.get_at_time("benthic_algae", time)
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
        # S4-2 lagged silica coupling: previous sub-step DSi (Silica
        # fires after the algae processes). Absent when use_silica=false
        # -> None -> f_Si unused (si_limitation_option=1 default also
        # skips it) -> bit-identical.
        self._lagged_dsi = (
            registry.get_at_time("DSi", time) if "DSi" in registry else None
        )
        # S4-3 lagged CO2 coupling: previous sub-step [CO2*] from the
        # Alkalinity carbonate solver. Absent when use_pH_solver=false
        # -> None -> f_CO2 unused (co2_limitation_option=1 default also
        # skips it) -> bit-identical.
        self._lagged_co2star = (
            registry.get_at_time("CO2_star", time)
            if "CO2_star" in registry else None
        )
        # ``solar_radiation`` is total broadband shortwave (W/m^2);
        # benthic photosynthesis responds to PAR and ``KLb`` is PAR-scale.
        # Convert at the process boundary (mirrors NSM1 v1 PAR = q_solar *
        # Fr_PAR). NSM1-SCI-A3 fix (gold-standard spec B1): pre-fix v3
        # passed total shortwave straight into ``limit_light`` against the
        # PAR-scale ``KLb`` (v1->v3 regression -- v1 applied Fr_PAR).
        solar_shortwave = registry.get_at_time("solar_radiation", time)
        solar = solar_shortwave * self.Fr_PAR

        # Cache depth for v1 NH4_AbRespiration / NH4_AbGrowth (which
        # divide by depth to convert g/m^2/d areal rates into mg-N/L/d
        # volumetric rates). Used as a side-channel by helpers reached
        # via getattr from sibling Processes; preserved here.
        self._cached_depth = depth

        # --- H2-2 low-DO algal response (gated; default-off
        # short-circuits -> no-op -> bit-identical). Inherited helper;
        # advances the persisted per-(group,cell) clock once per
        # substep + sets the mask/DOX the inherited rate_death /
        # benthic rate_respiration self-consult. ---
        dox_lowdo = (
            registry.get_at_time("oxygen_dissolved", time)
            if "oxygen_dissolved" in registry
            else None
        )
        self._update_low_do_state(dox_lowdo, depth)

        # --- H2-4 D-HAB-LUXP: recompute the cell quota q=Q/biomass from
        # the carried volumetric state BEFORE _change so the Droop
        # limit_phosphorus/limit_nitrogen overrides and the death-cache
        # _eff_rpb/_eff_rnb (all reached inside _change) self-consult it.
        # Feature off / no quota state -> quotas None -> bit-identical. ---
        self._update_droop_quota(registry, time, algae, depth)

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
        # Names match REGISTRY_DIAGNOSTICS. Most are already populated
        # as side effects of the helpers called inside
        # ``_change_with_components``; the setattr loop is idempotent on
        # those names and adds the new ``balgae_light_limitation`` /
        # ``balgae_nutrient_limitation_*`` entries.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- H2-2 benthic N-fixation caches (gated; uses the finalized
        # balgae_growth_rate + benthic rnb/Fb/depth so the suppressed
        # DIN uptake and the N2 sink are algebraically identical ->
        # option-2 N closes by construction. Default option 0 -> both
        # 0, din==growth -> Nitrogen/N2 byte-unchanged). ---
        self._cache_n_fixation(nitrate, ammonium, depth)

        # --- H2-4 D-HAB-LUXP: cache the Droop uptake the Phosphorus /
        # Nitrogen processes debit, and Forward-Euler the volumetric
        # quota state, using the now-finalized
        # balgae_orgp/orgn_from_mortality_rate (at the current quota via
        # _eff_rpb/_eff_rnb). No-op when the feature is off
        # (_droop_qp None) -> Phosphorus/Nitrogen keep the fixed-stoich
        # path -> bit-identical. ---
        self._integrate_droop_quota(
            registry, time, algae, depth,
            phosphorus_total_inorganic, ammonium, nitrate,
        )

        # --- Forward Euler in days (pattern C) ---
        dt_days = self.time_step.total_seconds() / 86400.0
        algae_new = algae + rate * dt_days

        # --- Clip-with-log per the resolved Q7 contract (pattern D) ---
        # Import is module-level (Phase 1.C); step attribution is
        # automatic via ``diagnostics.current_step`` (Phase 0.6 Q1).
        algae_new = clip_negative_state(
            algae_new, "benthic_algae", self.diagnostics
        )

        # --- H2-5 biomass floor + rewet seeding (inherited helper;
        # gated, default off -> object unchanged -> bit-identical).
        # After clip, before persist (spec §2.7). Benthic units are
        # g-D/m^2. Non-conservative by design; injected mass ledgered. ---
        algae_new = self._apply_biomass_floor_and_rewet(
            algae_new, depth, "benthic_algae"
        )

        # --- Persist primary output (pattern E; Bug #16 parallel) ---
        registry.set_at_time("benthic_algae", time, algae_new)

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
        """Compute ``(rate, components)`` for BenthicAlgae.

        ``rate`` is the net per-day rate of change of benthic-algae
        density (g-D/m^2/d). ``components`` is the dict[str, ArrayLike]
        indexed by ``REGISTRY_DIAGNOSTICS``.

        **Phase 5 dedup**: ``rate_death`` is called exactly once here
        (computing ``ab_death``) and the cached value feeds both the
        rate composition AND the mortality routing. Pre-Phase-5 ran
        ``rate_death`` twice — once inside ``rate()`` and once inside
        ``_cache_benthic_mortality_rates`` — producing two identical
        values from the pure function. The new path is bit-identical to
        the old (``rate_death`` is pure: same inputs → same output).
        Spec §6 Phase 5 explicitly authorises this dedup.

        Code-motion-only refactor of ``run``'s former inline
        composition (§11.6): operand order, intermediate names, and
        kinetic-helper calls are preserved verbatim, except for the
        ``rate_death`` cache substitution noted above.

        """
        # Use v3 fdp utility for the dissolved P fraction.
        from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition
        phosphate_fraction_dissolved = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=self.Solid,
            kdpo4=self.kdpo4,
        )

        # Phase 5 dedup: compute ab_death ONCE and reuse below.
        ab_death = self.rate_death(algae, water_temperature)

        # Inline ``rate()``'s body using the cached ``ab_death`` (vs the
        # pre-Phase-5 ``rate()`` invocation that recomputed it). Operand
        # order, helper signatures, and the four growth-limit factors
        # are preserved verbatim from the override at lines 437-435 (pre-Phase-5).
        limit_phosphorus = self.limit_phosphorus(
            concentration=phosphorus_total_inorganic,
            fraction_dissolved=phosphate_fraction_dissolved,
        )
        limit_nitrogen = self.limit_nitrogen(
            ammonium=ammonium, nitrate=nitrate
        )
        limit_light = self.limit_light(
            algae=algae,
            depth=depth,
            surface_light_intensity=solar,
        )
        limit_density = self.limit_density(algae=algae)

        rate = (
            self.rate_growth(
                algae,
                water_temperature,
                limit_phosphorus,
                limit_nitrogen,
                limit_light,
                limit_density,
            )
            - ab_death
            - self.rate_respiration(algae, water_temperature)
        )

        # Mortality routing — uses the cached ab_death rather than
        # invoking rate_death a second time. Sets the same five
        # ``self.balgae_*_from_mortality_rate`` cache attributes that
        # ``_cache_benthic_mortality_rates`` does, so consumers
        # (Carbon / Nitrogen / Phosphorus / POM) read identical values.
        self._compute_balgae_mortality_components_from_death(ab_death, depth)

        # NH4-uptake fraction. Side-effect parity with the pre-Phase-5
        # ``run`` body, which assigned this attribute directly. The
        # pattern F setattr loop in ``run`` is idempotent on this name.
        nh4_uptake_fraction = self._ab_uptake_fr_nh4(
            ammonium=ammonium, nitrate=nitrate
        )
        self.balgae_nh4_uptake_fraction = nh4_uptake_fraction

        components = {
            "balgae_growth_rate": self.balgae_growth_rate,
            "balgae_respiration_rate": self.balgae_respiration_rate,
            "balgae_death_rate": self.balgae_death_rate,
            "balgae_orgn_from_mortality_rate": self.balgae_orgn_from_mortality_rate,
            "balgae_orgp_from_mortality_rate": self.balgae_orgp_from_mortality_rate,
            "balgae_poc_from_mortality_rate": self.balgae_poc_from_mortality_rate,
            "balgae_doc_from_mortality_rate": self.balgae_doc_from_mortality_rate,
            "balgae_nh4_uptake_fraction": nh4_uptake_fraction,
            "balgae_light_limitation": limit_light,
            "balgae_nutrient_limitation_n": limit_nitrogen,
            "balgae_nutrient_limitation_p": limit_phosphorus,
        }

        return rate, components

    def _compute_balgae_mortality_components_from_death(
        self,
        ab_death: ArrayLike,
        depth: ArrayLike,
    ) -> None:
        """Mortality routing math — verbatim copy of
        ``_cache_benthic_mortality_rates``'s body MINUS the
        ``self.rate_death(...)`` call. Takes the pre-computed
        ``ab_death`` as input.

        Phase 5 dedup helper; spec §6 Phase 5 explicit deliverable.
        """
        rnb = self.BWn / self.BWd  # mg-N/mg-D
        rpb = self.BWp / self.BWd  # mg-P/mg-D
        rcb = self.BWc / self.BWd  # mg-C/mg-D

        fw = self.Fw
        fb = self.Fb

        # S4-2 D-Si-3: benthic-algae Si mortality flux (mg-Si/L/d),
        # same Fw*Fb/depth convention as orgn/orgp. rsib_si = BWsi/BWd
        # uses the Step-1 reserved per-group hook ``BWsi`` (default 0.0
        # -> this cache is 0 -> bit-identical to 6c10f36; the Silica
        # Process is the only consumer). Documented v3 extension BEYOND
        # the floating-only NSM2 Fortran modSilica.
        rsib_si = self.BWsi / self.BWd  # mg-Si/mg-D

        self.balgae_death_rate = ab_death
        # H2-4 D-HAB-LUXP: death routes the internal nutrient to OrgN/
        # OrgP at the CURRENT cell quota (QUAL2Kw classIntegral.f90:4483,
        # 4577). ``_eff_rnb``/``_eff_rpb`` return ``q_n``/``q_p`` where
        # Droop is active, else the literal ``rnb``/``rpb`` (None ->
        # literal -> bit-identical to the fixed-stoich default).
        self.balgae_orgn_from_mortality_rate = (
            self._eff_rnb() * fw * fb * ab_death / depth
        )
        self.balgae_orgp_from_mortality_rate = (
            self._eff_rpb() * fw * fb * ab_death / depth
        )
        self.balgae_si_from_mortality_rate = rsib_si * fw * fb * ab_death / depth
        self.balgae_poc_from_mortality_rate = (
            self.f_pocb * fb * fw * rcb * ab_death / depth
        )
        self.balgae_doc_from_mortality_rate = (
            (1.0 - self.f_pocb) * fb * fw * rcb * ab_death / depth
        )
        # POM source from benthic algae mortality (mg/L/d). Uses (1-Fw)
        # and h2 (sediment layer thickness), NOT Fw and depth.
        self.balgae_pom_from_mortality_rate = (
            ab_death * fb * (1.0 - fw) / self.h2
        )
    def _cache_benthic_mortality_rates(
        self,
        algae: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
    ) -> None:
        """Compute and cache benthic-algae mortality routing rates.

        Per v1 (AbDeath_OrgN, AbDeath_OrgP, POC_benthic_algae_mortality,
        DOC_benthic_algae_mortality, POM_benthic_algae_mortality):

        - AbDeath_OrgN = rnb * Fw * Fb * AbDeath / depth
        - AbDeath_OrgP = rpb * Fw * Fb * AbDeath / depth
        - POC_balgae_mortality = (1 / depth) * f_pocb * Fb * Fw * rcb * AbDeath
        - DOC_balgae_mortality = (1 / depth) * (1 - f_pocb) * Fb * Fw * rcb * AbDeath
        - POM_balgae_mortality = Ab * kdb_tc * Fb * (1 - Fw) / h2
                               = AbDeath * Fb * (1 - Fw) / h2

        v1 rnb / rpb / rcb are BWn/BWd, BWp/BWd, BWc/BWd. Here we use
        the v3 BALGAE_DEFAULTS keys directly.

        Note on the POM term: the OrgN / OrgP / POC / DOC routings use
        ``Fw`` (fraction released to water column) divided by ``depth``
        (water column depth). The POM routing uses ``(1 - Fw)`` (the
        complementary fraction NOT released to water; it ends up as
        POM in the active sediment layer) divided by ``h2`` (active
        sediment layer thickness, m). Per the Phase 4 Phosphorus agent
        report, the mortality-routing caches return consumer-ready
        fluxes: the consumer reads them directly without re-multiplying
        by ``Fw``, ``Fb``, ``depth``, or ``h2``.
        """
        ab_death = self.rate_death(algae, water_temperature)

        rnb = self.BWn / self.BWd  # mg-N/mg-D
        rpb = self.BWp / self.BWd  # mg-P/mg-D
        rcb = self.BWc / self.BWd  # mg-C/mg-D

        fw = self.Fw
        fb = self.Fb

        # S4-2 D-Si-3: benthic-algae Si mortality flux (mg-Si/L/d),
        # same Fw*Fb/depth convention as orgn/orgp. rsib_si = BWsi/BWd
        # uses the Step-1 reserved per-group hook ``BWsi`` (default 0.0
        # -> this cache is 0 -> bit-identical to 6c10f36; the Silica
        # Process is the only consumer). Documented v3 extension BEYOND
        # the floating-only NSM2 Fortran modSilica.
        rsib_si = self.BWsi / self.BWd  # mg-Si/mg-D

        self.balgae_death_rate = ab_death
        # H2-4 D-HAB-LUXP: death routes the internal nutrient to OrgN/
        # OrgP at the CURRENT cell quota (QUAL2Kw classIntegral.f90:4483,
        # 4577). ``_eff_rnb``/``_eff_rpb`` return ``q_n``/``q_p`` where
        # Droop is active, else the literal ``rnb``/``rpb`` (None ->
        # literal -> bit-identical to the fixed-stoich default).
        self.balgae_orgn_from_mortality_rate = (
            self._eff_rnb() * fw * fb * ab_death / depth
        )
        self.balgae_orgp_from_mortality_rate = (
            self._eff_rpb() * fw * fb * ab_death / depth
        )
        self.balgae_si_from_mortality_rate = rsib_si * fw * fb * ab_death / depth
        self.balgae_poc_from_mortality_rate = (
            self.f_pocb * fb * fw * rcb * ab_death / depth
        )
        self.balgae_doc_from_mortality_rate = (
            (1.0 - self.f_pocb) * fb * fw * rcb * ab_death / depth
        )
        # POM source from benthic algae mortality (mg/L/d). Uses (1-Fw)
        # and h2 (sediment layer thickness), NOT Fw and depth.
        self.balgae_pom_from_mortality_rate = (
            ab_death * fb * (1.0 - fw) / self.h2
        )

    def _ab_uptake_fr_nh4(
        self, ammonium: ArrayLike, nitrate: ArrayLike
    ) -> ArrayLike:
        """v1 AbUptakeFr_NH4 (lines 1263-1302). Same shape as
        ``ApUptakeFr_NH4`` but uses the benthic preference factor PNb."""
        pnb = getattr(self, "PNb", 0.5)

        if self.use_ammonium and not self.use_nitrate:
            return 1.0
        if not self.use_ammonium and self.use_nitrate:
            return 0.0
        if not self.use_ammonium and not self.use_nitrate:
            return 0.5

        denom = pnb * ammonium + (1.0 - pnb) * nitrate
        result = xr.where(denom > 0, pnb * ammonium / denom, pnb)
        if isinstance(result, xr.DataArray):
            result = xr.where(result.isnull(), pnb, result)
        return result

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
        """Compute the rate of change of benthic algae."""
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
        limit_density = self.limit_density(algae=algae)

        return (
            self.rate_growth(
                algae,
                water_temperature,
                limit_phosphorus,
                limit_nitrogen,
                limit_light,
                limit_density,
            )
            - self.rate_death(algae, water_temperature)
            - self.rate_respiration(algae, water_temperature)
        )

    def _fold_extra_limiters(
        self,
        rate: ArrayLike,
        growth_rate: ArrayLike,
        lp: ArrayLike,
        ln: ArrayLike,
        ll: ArrayLike,
        limit_density: ArrayLike,
    ) -> ArrayLike:
        """Benthic override of the Step-4 extra-limiter fold (Si:
        D-Si-1; CO2: D-A-5). Benthic has 2 ``growth_rate_option``s
        (1 multiplicative, 2 limiting-nutrient), the ``limit_density``
        space factor, and no harmonic. A group's factor binds only
        where its ``*_limitation_option == 2`` (neutral 1.0 elsewhere
        -- the exact no-op for x / min). No active extra -> ``rate``
        returned unchanged (bit-identical to 6c10f36); reproduces the
        S4-2 benthic Si-only behavior exactly. Inherits
        ``_compute_f_si`` / ``_compute_f_co2`` from FloatingAlgae.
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

        mult = (
            growth_rate * lp * ln * ll * limit_density * f_si * f_co2
        )
        m = xr.where(lp > ln, ln, lp)
        m = xr.where(f_si < m, f_si, m)
        m = xr.where(f_co2 < m, f_co2, m)
        lim = growth_rate * m * ll * limit_density

        opt = self.growth_rate_option
        if isinstance(opt, xr.DataArray):
            rate_x = xr.where(opt == 1, mult, lim)
        elif opt == 1:
            rate_x = mult
        elif opt == 2:
            rate_x = lim
        else:
            raise ValueError("Invalid growth rate option")

        any_extra = si_b | co2_b
        return xr.where(any_extra, rate_x, rate)

    def rate_growth(
        self,
        algae: ArrayLike,
        water_temperature: ArrayLike,
        limit_phosphorus: ArrayLike,
        limit_nitrogen: ArrayLike,
        limit_light: ArrayLike,
        limit_density: ArrayLike,
    ) -> ArrayLike:
        """Compute the rate of growth of benthic algae."""

        growth_rate = arrhenius_correction(
            water_temperature,
            self.growth_rate_max,
            self.growth_rate_correction,
        )
        # H2-1 D-HAB-T: per-group Thornton-Lessem swap, inherited from
        # FloatingAlgae (short-circuit -> byte-unchanged at the default
        # t_response_option == 0). rate_death is inherited and already
        # carries the double-limb mortality (no benthic override).
        growth_rate = self._apply_t_response(
            growth_rate, self.growth_rate_max, water_temperature
        )

        # Per-group selector (nalb>1): compute every candidate and
        # select per group. Scalar nalb=1 branches below are
        # byte-unchanged (bit-identical).
        if isinstance(self.growth_rate_option, xr.DataArray):
            _opt = self.growth_rate_option
            _bad = set(
                int(v) for v in np.unique(np.asarray(_opt.values))
            ) - {1, 2}
            if _bad:
                raise ValueError(
                    f"Invalid growth rate option(s): {sorted(_bad)}"
                )
            _mult = (
                growth_rate
                * limit_phosphorus
                * limit_nitrogen
                * limit_light
                * limit_density
            )
            _lim = xr.where(
                limit_phosphorus > limit_nitrogen,
                growth_rate * limit_nitrogen * limit_light * limit_density,
                growth_rate * limit_phosphorus * limit_light * limit_density,
            )
            rate = xr.where(_opt == 1, _mult, _lim)
        # Multiplicative
        elif self.growth_rate_option == 1:
            rate = (
                growth_rate
                * limit_phosphorus
                * limit_nitrogen
                * limit_light
                * limit_density
            )
        # Limiting Nutrient
        elif self.growth_rate_option == 2:
            rate = xr.where(
                limit_phosphorus > limit_nitrogen,
                growth_rate * limit_nitrogen * limit_light * limit_density,
                growth_rate * limit_phosphorus * limit_light * limit_density,
            )
        else:
            raise ValueError("Invalid growth rate option")

        # --- S4-2/S4-3 extra growth limiters (Si: D-Si-1; CO2: D-A-5),
        # folded symmetric with N/P per growth_rate_option (benthic:
        # 2 options + limit_density, no harmonic). Skipped when no
        # group activates option 2 -> bit-identical to 6c10f36. ---
        rate = self._fold_extra_limiters(
            rate,
            growth_rate,
            limit_phosphorus,
            limit_nitrogen,
            limit_light,
            limit_density,
        )

        result = rate * algae
        # Cache for downstream consumers (Q10 GS-rates pattern).
        # Sanitize NaN at the cache source: a per-cell NaN here propagates
        # via DOX / Nitrogen / Phosphorus rate sums and zeroes the *entire*
        # cell's rate after their final ``sanitize_rate`` step, freezing the
        # state at IC indefinitely. When ``algae == 0`` the contribution is
        # mathematically 0 regardless of upstream computation, so NaN -> 0
        # is the semantically correct value at dry / never-wet cells.
        result = _sanitize_cache(result)
        self.balgae_growth_rate = result
        return result

    def rate_respiration(
        self, algae: ArrayLike, water_temperature: ArrayLike
    ) -> ArrayLike:
        """Compute the rate of respiration of benthic algae.

        Mirrors v1 AbRespiration but uses ``corrected_respiration_rate *
        algae``. We override FloatingAlgae's so we can cache the benthic
        rate variable separately.
        """
        corrected_respiration_rate = arrhenius_correction(
            water_temperature,
            self.repiration_rate,
            self.repiration_rate_correction_factor,
        )
        # H2-1 D-HAB-T: ATRM*krp_20 when t_response_option == 1;
        # byte-unchanged at default 0 (inherited helper). The W2
        # DO3 anoxia respiration gate is H2-2 scope, not H2-1.
        corrected_respiration_rate = self._apply_t_response(
            corrected_respiration_rate,
            self.repiration_rate,
            water_temperature,
        )
        # H2-2 D-H22-DO3: anoxic-respiration gate -- zero dark
        # respiration where low_do_option is active AND the cell is
        # anoxic (W2 DO3 = step(O2>1e-10); wq.f90:298,700). Inherited
        # _dox_for_lowdo (set by run()'s _update_low_do_state); None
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
        self.balgae_respiration_rate = result
        return result

    def limit_light(
        self,
        algae: ArrayLike,
        depth: ArrayLike,
        surface_light_intensity: ArrayLike,
    ) -> ArrayLike:
        """Compute the limiting light for benthic algae."""

        light_at_depth_coefficent = np.exp(-self.light_attenuation_coefficient * depth)

        # Per-group selector (nalb>1): compute every light-model
        # candidate and select per group. Scalar nalb=1 branches below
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
                surface_light_intensity
                * light_at_depth_coefficent
                / (
                    self.light_limitation_constant
                    + surface_light_intensity * light_at_depth_coefficent
                )
            )
            _rr2 = (
                surface_light_intensity
                * light_at_depth_coefficent
                / (
                    (
                        self.light_limitation_constant**2
                        + (surface_light_intensity * light_at_depth_coefficent) ** 2
                    )
                    ** 0.5
                )
            )
            _rr3 = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                0,
                (
                    surface_light_intensity
                    * light_at_depth_coefficent
                    / self.light_limitation_constant
                    * np.exp(
                        1.0
                        - surface_light_intensity
                        * light_at_depth_coefficent
                        / self.light_limitation_constant
                    )
                ),
            )
            # H2-1 D-H21-PI/PJ: option 4 = Platt-Jassby. Benthic light
            # models are POINT-form at the mat light I_b (not
            # depth-integrated), so PJ here is the point factor at
            # I_b -- NOT the inherited floating depth-quadrature.
            _Ib = surface_light_intensity * light_at_depth_coefficent
            _rr4 = (1.0 - np.exp(-self.alpha_pi * _Ib)) * np.exp(
                -self.beta_pi * _Ib
            )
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
        elif self.light_limitation_option == 1:
            raw_rate = (
                surface_light_intensity
                * light_at_depth_coefficent
                / (
                    self.light_limitation_constant
                    + surface_light_intensity * light_at_depth_coefficent
                )
            )
        # Smith Model
        elif self.light_limitation_option == 2:
            raw_rate = (
                surface_light_intensity
                * light_at_depth_coefficent
                / (
                    (
                        self.light_limitation_constant**2
                        + (surface_light_intensity * light_at_depth_coefficent) ** 2
                    )
                    ** 0.5
                )
            )
        # Steele Model
        # Phase 9.A.1 audit B6: with x = PAR*KEXT/KLb, the Steele form
        # is ``x * exp(1 - x)``. The previous form used division
        # (``x / exp(1-x)`` = ``x * exp(x-1)``), which is the wrong
        # sign for the exponent argument. v1/Fortran use ``x * exp(1-x)``.
        elif self.light_limitation_option == 3:
            raw_rate = xr.where(
                abs(self.light_limitation_constant) < 1e-10,
                0,
                (
                    surface_light_intensity
                    * light_at_depth_coefficent
                    / self.light_limitation_constant
                    * np.exp(
                        1.0
                        - surface_light_intensity
                        * light_at_depth_coefficent
                        / self.light_limitation_constant
                    )
                ),
            )
        # Platt-Jassby Model (H2-1 D-H21-PI/PJ; benthic point-form at
        # the mat light I_b, consistent with options 1-3).
        elif self.light_limitation_option == 4:
            _Ib = surface_light_intensity * light_at_depth_coefficent
            raw_rate = (1.0 - np.exp(-self.alpha_pi * _Ib)) * np.exp(
                -self.beta_pi * _Ib
            )
        else:
            raise ValueError("Invalid light limitation option")

        # conditions where growth is limited to zero
        # no algae present
        rate = xr.where(algae <= 0, 0, raw_rate)
        # light cannot pententrate deep enough to benethic layer
        rate = xr.where(light_at_depth_coefficent <= 0, 0, rate)
        # there is no light
        rate = xr.where(surface_light_intensity <= 0, 0.0, rate)
        return rate

    def limit_density(self, algae: ArrayLike) -> ArrayLike:
        """Compute the limiting density for benthic algae.

        Matches v1 ``FSb(Ab, Ksb) = 1 - Ab / (Ab + Ksb)``.

        Multi-group: benthic groups occupy the *same* bottom area, so
        the space (density) limitation is a shared-per-cell resource and
        uses the **total** benthic biomass across ``balgae_group``
        (``collapse_groups``), not the per-group biomass. Using per-group
        biomass would under-state crowding (each group would only "see"
        its own biomass), breaking the group-additivity contract
        (multi-group spec Tier 3; surfaced by the Phase-5 end-to-end
        2-group-identical vs 1-group-doubled check). At ``nalb == 1``
        there is no group dim and ``collapse_groups`` is the identity, so
        this stays bit-identical to the single-group path (plan
        Section 1.1). Independent per-group kinetics (growth/death/
        respiration/light/nutrient) remain per-group; only this
        shared-resource term is collapsed.
        """
        total_algae = collapse_groups(algae)
        limit_raw = 1.0 - (
            total_algae
            / (total_algae + self.density_michaelis_menton_constant)
        )
        limit = xr.where(limit_raw > 1, 1, limit_raw)
        # Bug fix: x == np.nan is always False per IEEE 754. Use isnull.
        if isinstance(limit, xr.DataArray):
            limit = xr.where(limit.isnull(), 0, limit)
        else:
            limit = xr.where(np.isnan(limit), 0, limit)

        return limit

    # ------------------------------------------------------------------
    # NH4 coupling for benthic algae (v1 NH4_AbRespiration / NH4_AbGrowth)
    # ------------------------------------------------------------------

    def ammonium_respiration(self) -> ArrayLike:
        """v1 NH4_AbRespiration (line 1525): (rnb * AbRespiration * Fb) / depth.

        Returns mg-N/L/d transferred from benthic algal respiration to
        NH4. Uses cached ``balgae_respiration_rate``. We use a stored
        depth value cached during ``run``; if ``run`` has not been
        called yet, returns 0.
        """
        rnb = self.BWn / self.BWd  # mg-N/mg-D
        fb = self.Fb
        depth = getattr(self, "_cached_depth", None)
        if depth is None:
            return 0.0
        return rnb * self.balgae_respiration_rate * fb / depth

    def ammonium_growth(self) -> ArrayLike:
        """v1 NH4_AbGrowth (line 1547): (AbUptakeFr_NH4 * rnb * Fb * AbGrowth) / depth.

        Returns mg-N/L/d removed from NH4 by benthic algal growth.
        Uses the cached ``balgae_growth_rate`` and
        ``balgae_nh4_uptake_fraction`` written by ``run``.
        """
        rnb = self.BWn / self.BWd  # mg-N/mg-D
        fb = self.Fb
        depth = getattr(self, "_cached_depth", None)
        if depth is None:
            return 0.0
        # H2-2: NH4 draw uses the benthic DIN-drawing growth (== full
        # balgae_growth_rate at default -> byte-identical; 0 for the
        # N-fixing fraction -- the W2 bypass).
        din_growth = getattr(
            self, "balgae_din_growth_rate", self.balgae_growth_rate
        )
        return self.balgae_nh4_uptake_fraction * rnb * fb * din_growth / depth

    def _cache_n_fixation(
        self, nitrate: ArrayLike, ammonium: ArrayLike, depth: ArrayLike
    ) -> None:
        """Benthic override of the inherited N-fixation cache (benthic
        rnb/Fb/depth units). ``balgae_n_fixation_rate`` equals the
        TOTAL benthic DIN uptake Nitrogen would debit when N-fix is
        active (= rnb*Fb*balgae_growth_rate/depth, the NH4+NO3 sum),
        and ``balgae_din_growth_rate`` is the growth that still draws
        DIN -- the same quantity entering ammonium_growth() and
        Nitrogen's benthic NO3 uptake, so option-2 N closes by
        construction. Default option 0 -> mask None -> din==growth,
        rates 0 -> Nitrogen/N2 byte-unchanged -> bit-identical."""
        mask = self._n_fix_active(nitrate, ammonium)
        if mask is None:
            self.balgae_din_growth_rate = self.balgae_growth_rate
            self.balgae_n_fixation_rate = 0.0
            self.balgae_n2_fixation_sink = 0.0
            return
        rnb = self.BWn / self.BWd  # mg-N/mg-D
        fb = self.Fb
        demand = rnb * fb * self.balgae_growth_rate / depth
        self.balgae_din_growth_rate = xr.where(
            mask, 0.0, self.balgae_growth_rate
        )
        self.balgae_n_fixation_rate = xr.where(mask, demand, 0.0)
        self.balgae_n2_fixation_sink = xr.where(
            mask & (self.n_fixation_option == 2), demand, 0.0
        )

    # ------------------------------------------------------------------
    # H2-4 D-HAB-LUXP / D-H24-SCOPE: benthic Droop variable-internal-quota
    # (P-luxury). BENTHIC ALGAE ONLY -- FloatingAlgae has no
    # ``p_luxury_option`` attribute (ALGAE_DEFAULTS) and does NOT inherit
    # these overrides' active branch, so suspended phytoplankton stays
    # fixed-stoich external-Monod (the W2/QUAL2Kw-beta/WASP/NSM1
    # consensus). Forms = D-H24-FORM (QUAL2Kw classIntegral.f90:4011-4070
    # growth ``1-q0/q``; :4245-4282 uptake
    # ``rho_max*[ext/(Ks+ext)]*[Kq/(Kq+(q-q0))]``; :4301-4302
    # ``dQ = U - q*death`` emergent dilution; WASP Eq.23/40 corroborate).
    #
    # Conservation (D-H24-CONS, bulletproof volumetric invariant): the
    # quota state ``balgae_intra_p`` (and ``balgae_intra_n`` option 2) is
    # carried in VOLUMETRIC mg-P|N/L -- the SAME units as TIP/OrgP/DIN --
    # and integrated as
    #   ``d(intra) = U_vol - balgae_orgp_from_mortality_rate``
    # while Phosphorus debits EXACTLY ``balgae_p_uptake`` (=
    # ``collapse_groups(U_vol)``) from TIP and OrgP gains EXACTLY
    # ``collapse_groups(balgae_orgp_from_mortality_rate)``. Each H2-4 P
    # flux thus appears equal-and-opposite in exactly two pools, so
    # Sum{TIP, OrgP, intra} closes to 0 by construction regardless of
    # any Fb / depth / fw*fb / group convention (the per-group
    # ``U_vol``/``orgp_mort`` group-sums are exactly the collapsed
    # quantities the consumers move). ``q_p`` (mg-P/g-D, QUAL2Kw NIPb
    # basis) is derived self-consistently from the volumetric state for
    # the Droop nonlinear forms only; conservation does NOT depend on
    # the ``q0/Kq`` calibration. Excretion term = 0 (QUAL2Kw-faithful
    # simplification; v3 benthic has no separate excretion -- closes
    # with uptake/death only). Default ``p_luxury_option == 0`` (no
    # ``balgae_intra_p`` registered) -> ``_droop_qp`` stays None ->
    # external-Monod limitation + fixed-stoich ``rpb`` coupling, no
    # quota state -> byte-for-byte the integrated base.
    # ------------------------------------------------------------------

    def _droop_p_active(self) -> bool:
        """Scalar gate: any benthic group runs Droop-P (option 1 or 2).
        Mirrors ``_n_fix_any`` / ``_low_do_any``."""
        opt = getattr(self, "p_luxury_option", 0)
        return isinstance(opt, xr.DataArray) or opt != 0

    def _droop_n_active(self) -> bool:
        """Scalar gate: any benthic group runs Droop-N (option 2 only)."""
        opt = getattr(self, "p_luxury_option", 0)
        return isinstance(opt, xr.DataArray) or opt == 2

    @staticmethod
    def _clip01(x: ArrayLike) -> ArrayLike:
        """Clamp to [0, 1] (the QUAL2Kw FBnb/NLIM clamp)."""
        return xr.where(x < 0.0, 0.0, xr.where(x > 1.0, 1.0, x))

    def _eff_rpb(self) -> ArrayLike:
        """Effective P:biomass ratio for the death->OrgP routing:
        the current cell quota ``q_p`` where Droop-P is active, else
        the fixed-stoich ``rpb = BWp/BWd``. ``_droop_qp is None``
        (default / feature off) -> literal ``rpb`` -> bit-identical."""
        rpb = self.BWp / self.BWd
        if self._droop_qp is None:
            return rpb
        return xr.where(self.p_luxury_option != 0, self._droop_qp, rpb)

    def _eff_rnb(self) -> ArrayLike:
        """Effective N:biomass ratio for the death->OrgN routing:
        ``q_n`` where Droop-N (option 2) is active, else ``rnb``.
        ``_droop_qn is None`` -> literal ``rnb`` -> bit-identical."""
        rnb = self.BWn / self.BWd
        if self._droop_qn is None:
            return rnb
        return xr.where(self.p_luxury_option == 2, self._droop_qn, rnb)

    def limit_phosphorus(
        self,
        concentration: ArrayLike,
        fraction_dissolved: ArrayLike,
    ) -> ArrayLike:
        """Benthic P growth-limitation. Default path = the inherited
        FloatingAlgae external-Monod factor (byte-unchanged). When
        Droop-P is active for a group, that group's P limitation is the
        classic Droop factor ``1 - q0_p/q_p`` clamped [0,1] (QUAL2Kw
        ``phip = 1 - NIPbmin/NIPb``, classIntegral.f90:4011-4070; WASP
        Eq.23). Groups with ``p_luxury_option == 0`` keep external Monod
        (per-group ``xr.where``). ``_droop_qp is None`` (feature off /
        no quota state) -> the inherited factor verbatim ->
        bit-identical."""
        f = FloatingAlgae.limit_phosphorus(
            self, concentration=concentration,
            fraction_dissolved=fraction_dissolved,
        )
        if self._droop_qp is None:
            return f
        q_p = xr.where(self._droop_qp <= 0.0, 1.0, self._droop_qp)
        droop = self._clip01(1.0 - self.q0_p / q_p)
        return xr.where(self.p_luxury_option != 0, droop, f)

    def limit_nitrogen(
        self,
        nitrate: ArrayLike,
        ammonium: ArrayLike,
    ) -> ArrayLike:
        """Benthic N growth-limitation. Default path = the inherited
        FloatingAlgae factor (external Monod, incl. the H2-2 N-fixation
        f_N->1 override) byte-unchanged. When Droop-N (option 2) is
        active for a group, that group's N limitation is the Droop
        factor ``1 - q0_n/q_n`` clamped [0,1] (symmetric with
        ``limit_phosphorus``; QUAL2Kw ``phint``). ``_droop_qn is None``
        -> the inherited factor verbatim -> bit-identical."""
        f = FloatingAlgae.limit_nitrogen(
            self, nitrate=nitrate, ammonium=ammonium
        )
        if self._droop_qn is None:
            return f
        q_n = xr.where(self._droop_qn <= 0.0, 1.0, self._droop_qn)
        droop = self._clip01(1.0 - self.q0_n / q_n)
        return xr.where(self.p_luxury_option == 2, droop, f)

    def _update_droop_quota(
        self,
        registry: VariableRegistry,
        time: datetime,
        algae: ArrayLike,
        depth: ArrayLike,
    ) -> None:
        """Recompute the cell quota ``q = Q/biomass`` from the carried
        VOLUMETRIC quota state, BEFORE ``_change_with_components`` so
        ``limit_phosphorus`` / ``limit_nitrogen`` / the death-cache
        ``_eff_rpb``/``_eff_rnb`` (all reached inside ``_change``)
        self-consult it. ``q_p`` (mg-P/g-D, QUAL2Kw NIPb basis) is the
        self-consistent inverse of the ``U_vol = U_areal*Fb/depth``
        volumetric mapping: ``q = intra_vol*depth/(Fb*biomass)``.
        Redfield ``rpb``/``rnb`` fallback at zero biomass (QUAL2Kw
        ``ana/ada``, ``apa/ada`` fallback, classIntegral.f90:392-393).
        Feature off / no quota state -> quotas None -> the existing
        external-Monod + fixed-stoich path -> bit-identical."""
        if not self._droop_p_active() or "balgae_intra_p" not in registry:
            self._droop_qp = None
            self._droop_qn = None
            self._droop_intra_p = None
            self._droop_intra_n = None
            return
        fb = self.Fb
        biomass_safe = xr.where(algae <= 1.0e-12, 1.0, algae)
        intra_p = registry.get_at_time("balgae_intra_p", time)
        self._droop_intra_p = intra_p
        rpb = self.BWp / self.BWd
        q_p_raw = intra_p * depth / (fb * biomass_safe)
        self._droop_qp = xr.where(algae <= 1.0e-12, rpb, q_p_raw)
        if self._droop_n_active() and "balgae_intra_n" in registry:
            intra_n = registry.get_at_time("balgae_intra_n", time)
            self._droop_intra_n = intra_n
            rnb = self.BWn / self.BWd
            q_n_raw = intra_n * depth / (fb * biomass_safe)
            self._droop_qn = xr.where(algae <= 1.0e-12, rnb, q_n_raw)
        else:
            self._droop_qn = None
            self._droop_intra_n = None

    def _integrate_droop_quota(
        self,
        registry: VariableRegistry,
        time: datetime,
        algae: ArrayLike,
        depth: ArrayLike,
        phosphorus_total_inorganic: ArrayLike,
        ammonium: ArrayLike,
        nitrate: ArrayLike,
    ) -> None:
        """Compute the Droop uptake flux, cache the volumetric debit the
        Phosphorus / Nitrogen processes consume, and Forward-Euler the
        quota state. Called AFTER the REGISTRY_DIAGNOSTICS setattr loop
        so ``balgae_orgp_from_mortality_rate`` is finalized at the
        current quota (via ``_eff_rpb``). Uptake (QUAL2Kw
        classIntegral.f90:4245-4282; WASP Eq.40):
        ``U_areal = rho_max * [ext/(Ks+ext)] * [Kq/(Kq+(q-q0))] *
        biomass``; ``U_vol = U_areal*Fb/depth`` (SAME basis as the
        ``rpb*Fb*growth/depth`` it replaces in Phosphorus). Quota
        dynamics (QUAL2Kw :4301-4302, emergent dilution -- no explicit
        -mu*q; respiration NOT a quota sink; excretion = 0):
        ``d(intra_vol) = U_vol - balgae_orgp_from_mortality_rate``. No-op
        when the feature is off (``_droop_qp is None``)."""
        if self._droop_qp is None:
            return
        dt_days = self.time_step.total_seconds() / 86400.0
        fb = self.Fb

        # SRP via the SAME fdp partition benthic _change uses (the
        # external dissolved-P the Droop Monod sees).
        from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition
        fdp = fdp_partition(
            use_TIP=self.use_TIP, Solid=self.Solid, kdpo4=self.kdpo4
        )
        srp = phosphorus_total_inorganic * fdp
        ext_monod_p = xr.where(
            (self.ks_p_droop + srp) > 0.0,
            srp / (self.ks_p_droop + srp),
            0.0,
        )
        downreg_p = self._clip01(
            self.kq_p / (self.kq_p + (self._droop_qp - self.q0_p))
        )
        u_areal_p = self.qup_max_p * ext_monod_p * downreg_p * algae
        u_vol_p = u_areal_p * fb / depth
        # What Phosphorus debits from TIP (collapsed per-cell). The
        # per-group ``u_vol_p`` group-sum equals this exactly.
        self.balgae_p_uptake = collapse_groups(u_vol_p)
        intra_p = (
            self._droop_intra_p
            if self._droop_intra_p is not None
            else registry.get_at_time("balgae_intra_p", time)
        )
        # Equal-and-opposite: TIP loses collapse(u_vol_p); OrgP gains
        # collapse(orgp_mort); intra gains (u_vol_p - orgp_mort) ->
        # Sum closes to 0 by construction.
        dintra_p = u_vol_p - self.balgae_orgp_from_mortality_rate
        intra_p_new = clip_negative_state(
            intra_p + dintra_p * dt_days,
            "balgae_intra_p",
            self.diagnostics,
        )
        registry.set_at_time("balgae_intra_p", time, intra_p_new)

        if self._droop_qn is not None and "balgae_intra_n" in registry:
            din = ammonium + nitrate
            ext_monod_n = xr.where(
                (self.ks_n_droop + din) > 0.0,
                din / (self.ks_n_droop + din),
                0.0,
            )
            downreg_n = self._clip01(
                self.kq_n / (self.kq_n + (self._droop_qn - self.q0_n))
            )
            u_areal_n = self.qup_max_n * ext_monod_n * downreg_n * algae
            u_vol_n = u_areal_n * fb / depth
            self.balgae_n_uptake = collapse_groups(u_vol_n)
            intra_n = (
                self._droop_intra_n
                if self._droop_intra_n is not None
                else registry.get_at_time("balgae_intra_n", time)
            )
            dintra_n = u_vol_n - self.balgae_orgn_from_mortality_rate
            intra_n_new = clip_negative_state(
                intra_n + dintra_n * dt_days,
                "balgae_intra_n",
                self.diagnostics,
            )
            registry.set_at_time("balgae_intra_n", time, intra_n_new)
        else:
            self.balgae_n_uptake = 0.0

    # ------------------------------------------------------------------
    # Algal mortality routing helpers (Q10 GS-rates contract)
    # ------------------------------------------------------------------

    def death_to_orgn(self) -> ArrayLike:
        """v1 AbDeath_OrgN: rnb * Fw * Fb * AbDeath / depth (mg-N/L/d)."""
        return self.balgae_orgn_from_mortality_rate

    def death_to_orgp(self) -> ArrayLike:
        """v1 AbDeath_OrgP: rpb * Fw * Fb * AbDeath / depth (mg-P/L/d)."""
        return self.balgae_orgp_from_mortality_rate

    def death_to_poc(self) -> ArrayLike:
        """v1 POC_benthic_algae_mortality: (1/depth) * f_pocb * Fb * Fw * rcb * AbDeath."""
        return self.balgae_poc_from_mortality_rate

    def death_to_doc(self) -> ArrayLike:
        """v1 DOC_benthic_algae_mortality: (1/depth) * (1-f_pocb) * Fb * Fw * rcb * AbDeath."""
        return self.balgae_doc_from_mortality_rate
