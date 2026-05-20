"""v3 NSM1 Phosphorus Process.

Phase 4 of the v3 NSM1 implementation plan
(``design/clearwater_modules_v3_nsm1_design_specification.md`` Section 11
Phase 4, Section 5 Phosphorus design notes). v3-native (NOT a v2
overlay). A single ``Phosphorus`` Process owns both phosphorus state
variables:

* ``tip``                 — Total Inorganic Phosphorus (mg-P/L)
* ``organic_phosphorus``  — Organic Phosphorus (mg-P/L)

Kinetics (mirrors v1 ``processes.py:1833-2168`` and v3 design spec
Section 5):

    dTIP/dt = + kop_tc * OrgP                              (hydrolysis from OrgP)
              - vs / depth * (1 - fdp) * TIP               (settling of particulate fraction)
              + DIPfromBed                                 (sediment release; rpo4_tc / depth)
              - rpa * algal_growth_rate                    (algal P uptake; floating)
              + rpa * algal_respiration_rate               (algal P release; floating)
              - rpb * Fb * algal_growth_rate / depth       (algal P uptake; benthic)
              + rpb * Fb * algal_respiration_rate / depth  (algal P release; benthic)

    dOrgP/dt = + algal_orgp_from_mortality_rate            (floating algae mortality)
               + balgae_orgp_from_mortality_rate           (benthic algae mortality)
               - kop_tc * OrgP                             (hydrolysis to TIP)
               - vsop / depth * OrgP                       (settling)

Where:

* ``kop_tc = arrhenius_correction(kop_20, kop_theta, T)`` — OrgP -> TIP
  hydrolysis rate (1/d).
* ``rpo4_tc = arrhenius_correction(rpo4_20, rpo4_theta, T)`` —
  temperature-corrected sediment P release rate (g-P/m^2/d). The default
  ``rpo4_20=0`` keeps this term silently zero (Phase 0 audit
  ``FIXME(phase1-audit)`` in ``parameters/phosphorus.py``).
* ``fdp = fdp(use_TIP, Solid, kdpo4)`` from
  ``clearwater_modules_v3.utils.partitioning``. With ``kdpo4=0`` (the
  v3 default; FIXME(phase1-audit)), ``fdp = 1.0`` which means TIP is
  fully dissolved and ``(1 - fdp) * TIP = 0``: TIP settling is silently
  disabled at default parameters. Setting ``kdpo4 > 0`` activates the
  particulate fraction.
* ``rpa`` (mg-P/ug-Chla) — floating algae P:Chla stoichiometric ratio.
  Per v1 ``processes.py:308-348`` and v2 floating_algae.py:321,
  ``rpa = AWp / AWa``. Read from ``self.floating_algae_process``.
* ``rpb`` (mg-P/mg-D) — benthic algae P:dry-weight ratio,
  ``rpb = BWp / BWd``. Read from ``self.benthic_algae_process``.

Algal coupling reads (Q10 GS-rates contract; resolved Q10 in spec
Section 14):

* ``floating_algae_process.algal_growth_rate``       — ug-Chla/L/d
* ``floating_algae_process.algal_respiration_rate``  — ug-Chla/L/d
* ``floating_algae_process.algal_orgp_from_mortality_rate``  — mg-P/L/d
* ``benthic_algae_process.balgae_growth_rate``       — g/m^2/d (the
  cached attribute is the per-area benthic biomass rate; the depth
  and Fb area-integration is applied here, mirroring v1
  ``DIP_AbGrowth`` / ``DIP_AbRespiration``).
* ``benthic_algae_process.balgae_respiration_rate``  — g/m^2/d
* ``benthic_algae_process.balgae_orgp_from_mortality_rate``  — mg-P/L/d
  (the cached attribute already includes the ``Fw * Fb / depth`` factor
  per v2 benthic_algae.py:236, so this Phosphorus Process consumes it
  directly without additional area integration).

Forward Euler integrator (resolved Q1 / Q4):

    state_new = state_old + rate * dt_days

with ``dt_days = time_step.total_seconds() / 86400``. Both states are
clipped via ``clip_negative_state`` (resolved Q7 clip-with-log) and
persisted via ``registry.set_at_time``.

Out of scope for Phase 4: ProcessFactory.register / Model integration
(Phase 5.5), DIP partitioning audit (NSM2 territory), full SedFlux
sediment-P budget (NSM2).
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.multigroup import collapse_groups
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)
from clearwater_modules_v3.utils.partitioning import fdp as fdp_partition

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)


# Inline fallback defaults for non-phosphorus parameters consumed by the
# fdp partitioning calculation. The user can override via ``parameters``;
# otherwise these match the v3 ``global_parameters`` / ``global_vars``
# DEFAULTS. Kept inline to avoid coupling Phosphorus to those modules at
# construction time, mirroring the Pathogen pattern.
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
    substep. Algal coupling is read from FloatingAlgae and BenthicAlgae
    processes through the step-scoped rate cache (Q10 GS-rates
    workaround) when those Processes are present in the Model.

    State variable registry keys (matching the Tier 1 conftest
    fixture and ``total_p`` helper):

    * ``tip`` — Total Inorganic Phosphorus (mg-P/L)
    * ``organic_phosphorus`` — Organic Phosphorus (mg-P/L)

    Phase 5.5 integration note: v2 algae processes register the
    inorganic phosphorus pool under ``phosphorus_total_inorganic``
    (see ``v2/processes/floating_algae.py:244``). The Phase 4
    Phosphorus Process and the Tier 1 fixture both use ``tip``;
    Phase 5 integration should reconcile these two names by
    standardizing on one (the v3 convention is ``tip``).
    """

    variables = [
        "tip",
        "organic_phosphorus",
        "water_temperature",
        "depth",
    ]

    # Class-level v3 defaults. Lazy-loaded on first instantiation to
    # mirror the v2 nitrogen.py:91-93 pattern (the lazy idiom is also
    # used in v3 Pathogen for consistency).
    DEFAULTS: dict[str, float | int | bool] = {}

    # Pattern-alignment spec §4 / Appendix A diff: the registry-diagnostics
    # surface Phosphorus exposes via the opportunistic-write loop in
    # ``run``. Each name maps to a ``self.<name>`` cache attribute set
    # inside ``_change_with_components`` and matches the inventory in
    # ``design/clearwater_modules_v3_nsm1_appendix_a_diff.md`` §3.
    #
    # Note: ``orgp_hydrolysis_rate`` is the Appendix A name (matches the
    # NSM1 1.0.0 registry-coupling convention). It aliases the existing
    # ``orgp_to_tip_hydrolysis_rate`` cache attribute that
    # ``test_phosphorus_v1_parity_v3.py`` reads via ``getattr``; both
    # names point at the same value (set as side effects in
    # ``_change_with_components``) for back-compat.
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
                ``kdpo4``, ``vsop``, ``vs``. Recognized partitioning /
                module-switch keys include ``use_TIP``, ``use_OrgP``,
                ``Solid``, ``Fb``.
            time_step: Substep cadence for this Process. Forward Euler
                converts to days as ``time_step.total_seconds() / 86400``.
        """
        Process.__init__(self, time_step)

        # --- v3-style parameter merge (DEFAULTS + user overrides) ---
        # Lazy-load PHOSPHORUS_DEFAULTS (mirror v2 nitrogen.py:91-93).
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.phosphorus import (
                DEFAULTS as PHOSPHORUS_DEFAULTS,
            )
            type(self).DEFAULTS = PHOSPHORUS_DEFAULTS

        user_params = parameters or {}

        # Phase 9.F.C defensive guard: v3 1.0.0 Phosphorus.run() gates
        # ``dip_from_bed`` by ``use_TIP`` only, NOT by ``use_SedFlux``.
        # The bed-flux term is silenced solely by the ``rpo4_20 = 0``
        # default. If a user opts into ``use_SedFlux=True`` they are
        # signaling intent to enable the full sediment-flux feature,
        # which requires the NSM2 diagenesis path that is not
        # implemented in v3 1.0.0. Refuse explicitly rather than
        # silently producing partial behavior. See corrections doc
        # Section 2.1.
        # S3-3: the NSM2 SedFlux diagenesis path now exists (Step-3).
        # When ``use_SedFlux=True`` the phosphate bed term is sourced
        # from the SedFlux-provided ``JDIP`` registry flux; when False
        # the parameterized path runs byte-unchanged — Decision #1
        # "parallel" / the Tier-2 bit-identical contract. The
        # Phase-9.F.C ``NotImplementedError`` guard is retired here.
        self.use_SedFlux = bool(user_params.get("use_SedFlux", False))
        self._sed_jdip = None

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
        merged.pop("use_SedFlux", None)
        for k, v in merged.items():
            setattr(self, k, v)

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
        # available; default to False so Tier 1 standalone runs work).
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None

        # Step-scoped rate-variable cache (Q10 GS-rates contract).
        # Phase 5+ DOX / sediment may consume these; cached for parity
        # with the CBOD pattern.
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

        Captures algae-process handles so the kinetic terms can read
        ``algal_growth_rate``, ``algal_respiration_rate``, and the
        mortality routing rates from the FloatingAlgae and BenthicAlgae
        Processes (resolved Q10 GS-rates contract). Also captures the
        Model's run-level ``Diagnostics`` handle.
        """
        self.diagnostics = getattr(model, "diagnostics", None) or self.diagnostics
        self.use_floating_algae = model.has_process("FloatingAlgae")
        self.use_benthic_algae = model.has_process("BenthicAlgae")
        if self.use_floating_algae:
            self.floating_algae_process = model.get_process("FloatingAlgae")
        if self.use_benthic_algae:
            self.benthic_algae_process = model.get_process("BenthicAlgae")

    def _run_multipool(self, time: datetime, registry: VariableRegistry) -> None:
        """Step-4 NSM2 multi-pool organic phosphorus (RPOP/LPOP/DOP).

        Reached only when ``multipool_om=true`` (the ``run`` guard). The
        legacy lumped TIP/OrgP body is byte-unchanged and never runs
        here, so ``multipool_om=false`` stays bit-identical to 6c10f36.

        TIP is computed exactly as the lumped path with one substitution:
        the single-pool OrgP->TIP hydrolysis source (``orgp_to_tip``) is
        replaced by DO-limited DOP->TIP mineralization (``dop_min``). The
        non-organic TIP terms (settling, sediment release, algal
        uptake/release) are byte-for-byte the lumped composition and
        reuse the same helpers. OrgP is replaced by RPOP/LPOP/DOP. There
        is no D2-style defect for P: a single dissolved pool means no
        refractory/labile crossover is possible. Constants come only from
        ``parameters/phosphorus.py`` (verbatim from
        ``design/nsm2_multipool_om_fortran_extraction.md``; multipool P
        thetas krpop/klpop=1.07, kdop=1.08, distinct from the lumped
        ``kop_theta=1.047``). Unlike the lumped OrgP->TIP hydrolysis
        (no DO limit), the multipool DOP->TIP mineralization is DO-Monod
        limited (``KsOxmp``), per the NSM2 Fortran.
        """
        tip = registry.get_at_time("tip", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)
        oxygen_dissolved = registry.get_at_time("oxygen_dissolved", time)
        rpop = registry.get_at_time("RPOP", time)
        lpop = registry.get_at_time("LPOP", time)
        dop = registry.get_at_time("DOP", time)

        rpo4_tc = arrhenius_correction(
            water_temperature, self.rpo4_20, self.rpo4_theta
        )
        fdp = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=self.Solid,
            kdpo4=self.kdpo4,
        )

        # --- Multi-pool organic-P kinetics (mg-P/L/d) ---
        krpop_tc = arrhenius_correction(
            water_temperature, self.krpop_20, self.krpop_theta
        )
        klpop_tc = arrhenius_correction(
            water_temperature, self.klpop_20, self.klpop_theta
        )
        kdop_tc = arrhenius_correction(
            water_temperature, self.kdop_20, self.kdop_theta
        )
        f_oxmp = oxygen_dissolved / (self.KsOxmp + oxygen_dissolved)

        if self.use_OrgP:
            rpop_hyd = krpop_tc * rpop          # -> DOP
            lpop_hyd = klpop_tc * lpop          # -> DOP
            dop_min = f_oxmp * kdop_tc * dop    # -> TIP (DO-limited)
            rpop_settling = self.vsr / depth * rpop
            lpop_settling = self.vsl / depth * lpop
        else:
            rpop_hyd = 0.0
            lpop_hyd = 0.0
            dop_min = 0.0
            rpop_settling = 0.0
            lpop_settling = 0.0

        # TIP non-organic terms: identical to the lumped composition.
        if self.use_TIP:
            tip_settling = self.vs / depth * (1.0 - fdp) * tip
        else:
            tip_settling = 0.0
        self.tip_settling_rate = tip_settling
        # Step-3 SedFlux gate symmetric to the legacy lumped path
        # (J-0 merge integration fix). Step-4 introduced this multipool
        # branch after Step-3 was committed, so the Step-3 gate at the
        # legacy site (_change_with_components) wasn't reproduced here
        # by the auto-merge. use_SedFlux=False -> existing branches
        # byte-identical to Step-4's 9e3d157 baseline.
        if self.use_SedFlux:
            # SedFlux net sediment-water phosphate flux JDIP
            # (g-P/m^2/d, +=sediment->water). /depth -> mg-P/L/d.
            dip_from_bed = self._sed_jdip / depth
        elif self.use_TIP:
            dip_from_bed = rpo4_tc / depth
        else:
            dip_from_bed = 0.0

        ap_tip_uptake = self._tip_uptake_floating_algae()
        ap_tip_release = self._tip_release_floating_algae_respiration()
        ab_tip_uptake = self._tip_uptake_benthic_algae(depth=depth)
        ab_tip_release = self._tip_release_benthic_algae_respiration(
            depth=depth
        )

        # Algal / benthic P death -> pool fan-out (the helpers already
        # collapse_groups the total algal/benthic P death).
        ap_orgp_mortality = self._orgp_from_floating_algae_mortality()
        ab_orgp_mortality = self._orgp_from_benthic_algae_mortality()
        algae_dop_res = 1.0 - self.Frpopp - self.Flpopp
        benth_dop_res = 1.0 - self.Frpopb - self.Flpopb
        algae_rpop = self.Frpopp * ap_orgp_mortality
        algae_lpop = self.Flpopp * ap_orgp_mortality
        algae_dop = algae_dop_res * ap_orgp_mortality     # residual -> DOP
        benth_rpop = self.Frpopb * ab_orgp_mortality
        benth_lpop = self.Flpopb * ab_orgp_mortality
        benth_dop = benth_dop_res * ab_orgp_mortality     # residual -> DOP

        # --- State rates (mg-P/L/d) ---
        if self.use_TIP:
            dtip_dt = (
                dop_min                       # replaces lumped orgp_to_tip
                - tip_settling
                + dip_from_bed
                - ap_tip_uptake
                + ap_tip_release
                - ab_tip_uptake
                + ab_tip_release
            )
        else:
            dtip_dt = xr.zeros_like(tip) if hasattr(tip, "dims") else 0.0

        if self.use_OrgP:
            d_rpop = (
                algae_rpop + benth_rpop - rpop_hyd - rpop_settling
            )
            d_lpop = (
                algae_lpop + benth_lpop - lpop_hyd - lpop_settling
            )
            d_dop = (
                algae_dop + benth_dop + rpop_hyd + lpop_hyd - dop_min
            )
        else:
            zero = xr.zeros_like(tip) if hasattr(tip, "dims") else 0.0
            d_rpop = zero
            d_lpop = zero
            d_dop = zero

        dtip_dt = sanitize_rate(dtip_dt)
        d_rpop = sanitize_rate(d_rpop)
        d_lpop = sanitize_rate(d_lpop)
        d_dop = sanitize_rate(d_dop)

        # --- Diagnostic caches. orgp_hydrolysis/settling carry their
        # multi-pool analogues (DOP mineralization / particulate
        # settling); tip_* and dip_from_bed are bit-identical. ---
        self.orgp_to_tip_hydrolysis_rate = dop_min
        self.orgp_settling_rate = sanitize_rate(
            rpop_settling + lpop_settling
        )
        components = {
            "orgp_hydrolysis_rate": dop_min,
            "orgp_settling_rate": sanitize_rate(
                rpop_settling + lpop_settling
            ),
            "tip_settling_rate": tip_settling,
            "dip_from_bed": dip_from_bed,
            "orgp_algal_mortality_rate": (
                ap_orgp_mortality + ab_orgp_mortality
            ),
            "tip_algal_growth_rate": ap_tip_uptake,
            "tip_balgae_growth_rate": ab_tip_uptake,
        }
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler, clip-with-log, persist ---
        dt_days = self.time_step.total_seconds() / 86400.0
        tip_new = clip_negative_state(
            tip + dtip_dt * dt_days, "tip", self.diagnostics
        )
        rpop_new = clip_negative_state(
            rpop + d_rpop * dt_days, "RPOP", self.diagnostics
        )
        lpop_new = clip_negative_state(
            lpop + d_lpop * dt_days, "LPOP", self.diagnostics
        )
        dop_new = clip_negative_state(
            dop + d_dop * dt_days, "DOP", self.diagnostics
        )
        registry.set_at_time("tip", time, tip_new)
        registry.set_at_time("RPOP", time, rpop_new)
        registry.set_at_time("LPOP", time, lpop_new)
        registry.set_at_time("DOP", time, dop_new)
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance TIP and OrgP by one substep using Forward Euler.

        Pattern-alignment spec §3 patterns A–J: reads forcings at top
        (A); delegates rate composition to ``_change_with_components``
        (B); applies Forward Euler with unconditional clip-with-log
        (C, D); persists primary outputs (E); caches step-scoped rates
        on ``self.<name>`` (F); opportunistically writes diagnostics
        (G).

        """
        # SedFlux wiring — HOISTED above the multipool_om dispatch in
        # J-2. Must execute regardless of which OM path is taken: both
        # ``run`` (legacy) and ``_run_multipool`` (Step-4 multipool)
        # compute ``dip_from_bed`` inline with a ``self._sed_jdip``
        # reference, so the registry-read must already have populated
        # ``self._sed_jdip`` when either path runs. Skipping when
        # use_SedFlux=False preserves byte-identity (the False path
        # never reads JDIP).
        if self.use_SedFlux:
            self._sed_jdip = registry.get_at_time("JDIP", time)

        # Step-4 multi-pool OM seam: when ``multipool_om`` is enabled the
        # organic-P state is RPOP/LPOP/DOP (TIP unchanged) and the legacy
        # lumped TIP/OrgP body below does not run. At the default
        # ``multipool_om=false`` this guard is False and the existing
        # body executes verbatim -> bit-identical to 6c10f36 (Tier-2
        # gate, structural; same discipline as carbon 2a).
        if getattr(self, "multipool_om", False):
            return self._run_multipool(time, registry)
        # --- State and forcing reads (pattern A) ---
        tip = registry.get_at_time("tip", time)
        orgp = registry.get_at_time("organic_phosphorus", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        # --- Fused rate composition (pattern B) ---
        dtip_dt, dorgp_dt, components = self._change_with_components(
            tip=tip,
            orgp=orgp,
            water_temperature=water_temperature,
            depth=depth,
        )

        # --- Cache step-scoped rates on ``self.<name>`` (pattern F) ---
        # The first three names (orgp_settling_rate, tip_settling_rate,
        # orgp_to_tip_hydrolysis_rate / orgp_hydrolysis_rate) were
        # already populated as side effects of _change_with_components;
        # the setattr loop is idempotent on those. The remaining four
        # are new caches with this phase.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days (pattern C) ---
        dt_days = self.time_step.total_seconds() / 86400.0
        tip_new = tip + dtip_dt * dt_days
        orgp_new = orgp + dorgp_dt * dt_days

        # --- Clip-with-log per the Q7 contract (pattern D) ---
        # Step attribution is automatic via ``diagnostics.current_step``
        # (Phase 0.6 Q1).
        tip_new = clip_negative_state(tip_new, "tip", self.diagnostics)
        orgp_new = clip_negative_state(
            orgp_new, "organic_phosphorus", self.diagnostics
        )

        # --- Persist primary outputs (pattern E) ---
        registry.set_at_time("tip", time, tip_new)
        registry.set_at_time("organic_phosphorus", time, orgp_new)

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
        tip: ArrayLike,
        orgp: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
    ) -> tuple[ArrayLike, ArrayLike, dict]:
        """Compute ``(dtip_dt, dorgp_dt, components)`` for Phosphorus.

        Per-day rates (mg-P/L/d). Code-motion-only refactor of ``run``'s
        former inline composition (§11.6): operand order, intermediate
        names, kinetic-helper calls, and the use_TIP / use_OrgP gating
        are preserved verbatim.


        Side effect: sets ``self.orgp_to_tip_hydrolysis_rate``,
        ``self.tip_settling_rate``, ``self.orgp_settling_rate``
        (preserved attribute names that the existing v3 code and
        ``test_phosphorus_v1_parity_v3.py`` depend on). The pattern F
        ``setattr`` loop in ``run`` is idempotent on these names.
        """
        # Temperature-corrected rates.
        kop_tc = arrhenius_correction(
            water_temperature, self.kop_20, self.kop_theta
        )
        rpo4_tc = arrhenius_correction(
            water_temperature, self.rpo4_20, self.rpo4_theta
        )

        # Dissolved fraction. With ``kdpo4=0`` (v3 default), fdp = 1.0
        # which means (1 - fdp) * TIP = 0 and TIP settling is silently
        # zero. Setting ``kdpo4 > 0`` activates the particulate fraction.
        fdp = fdp_partition(
            use_TIP=self.use_TIP,
            Solid=self.Solid,
            kdpo4=self.kdpo4,
        )

        # OrgP -> TIP hydrolysis (mg-P/L/d). v1 ``OrgP_DIP_decay``.
        if self.use_OrgP:
            orgp_to_tip = kop_tc * orgp
        else:
            orgp_to_tip = 0.0
        self.orgp_to_tip_hydrolysis_rate = orgp_to_tip

        # TIP settling (mg-P/L/d). v1 ``TIP_Settling``.
        if self.use_TIP:
            tip_settling = self.vs / depth * (1.0 - fdp) * tip
        else:
            tip_settling = 0.0
        self.tip_settling_rate = tip_settling

        # OrgP settling (mg-P/L/d). v1 ``OrgP_Settling``.
        if self.use_OrgP:
            orgp_settling = self.vsop / depth * orgp
        else:
            orgp_settling = 0.0
        self.orgp_settling_rate = orgp_settling

        # Sediment P release (mg-P/L/d). v1 ``DIPfromBed``.
        # rpo4_tc has units g-P/m^2/d; dividing by depth (m) gives
        # mg-P/L/d (1 g/m^3 == 1 mg/L). At the v3 default ``rpo4_20=0``
        # this term is silently zero.
        if self.use_SedFlux:
            # SedFlux net sediment-water phosphate flux JDIP
            # (g-P/m^2/d, +=sediment->water). /depth -> mg-P/L/d, the
            # same source convention as the parameterized term it
            # replaces (this is ADDED in the change eq). Takes
            # precedence over the parameterized rpo4_20 path.
            dip_from_bed = self._sed_jdip / depth
        elif self.use_TIP:
            dip_from_bed = rpo4_tc / depth
        else:
            dip_from_bed = 0.0

        # Algae coupling. Read step-scoped rate-variable cache from
        # FloatingAlgae / BenthicAlgae per the Q10 GS-rates contract.
        ap_tip_uptake = self._tip_uptake_floating_algae()
        ap_tip_release = self._tip_release_floating_algae_respiration()
        ab_tip_uptake = self._tip_uptake_benthic_algae(depth=depth)
        ab_tip_release = self._tip_release_benthic_algae_respiration(depth=depth)

        ap_orgp_mortality = self._orgp_from_floating_algae_mortality()
        ab_orgp_mortality = self._orgp_from_benthic_algae_mortality()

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

        # NaN guard (mirrors v3 Nitrogen / FloatingAlgae pattern).
        dtip_dt = sanitize_rate(dtip_dt)
        dorgp_dt = sanitize_rate(dorgp_dt)

        # --- Components dict ---
        # ``orgp_hydrolysis_rate`` is the Appendix A name; aliases the
        # existing ``orgp_to_tip_hydrolysis_rate`` attribute set above.
        # ``tip_algal_growth_rate`` and ``tip_balgae_growth_rate``
        # split the algal TIP uptake by source per Appendix A.
        # ``orgp_algal_mortality_rate`` sums floating + benthic
        # mortality contributions to OrgP (mirrors the Nitrogen
        # ``nh4_algal_growth_rate`` total convention).
        components = {
            "orgp_hydrolysis_rate": orgp_to_tip,
            "orgp_settling_rate": orgp_settling,
            "tip_settling_rate": tip_settling,
            "dip_from_bed": dip_from_bed,
            "orgp_algal_mortality_rate": ap_orgp_mortality + ab_orgp_mortality,
            "tip_algal_growth_rate": ap_tip_uptake,
            "tip_balgae_growth_rate": ab_tip_uptake,
        }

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
        return collapse_groups(self._rpa() * algal_growth)

    def _tip_release_floating_algae_respiration(self) -> ArrayLike:
        """Floating-algae respiration -> TIP (mg-P/L/d).

        v1 ``DIP_ApRespiration = rpa * ApRespiration``.
        """
        if not self.use_floating_algae:
            return 0.0
        algal_resp = getattr(
            self.floating_algae_process, "algal_respiration_rate", 0.0
        )
        return collapse_groups(self._rpa() * algal_resp)

    def _tip_uptake_benthic_algae(self, depth: ArrayLike) -> ArrayLike:
        """TIP -> benthic-algae uptake (mg-P/L/d).

        v1 ``DIP_AbGrowth = rpb * Fb * AbGrowth / depth``.

        ``balgae_growth_rate`` is the cached per-area benthic biomass
        growth (g/m^2/d) from the BenthicAlgae Process; this method
        applies the depth+Fb area-integration factor.
        """
        if not self.use_benthic_algae:
            return 0.0
        # H2-4 D-HAB-LUXP / D-H24-CONS: when benthic Droop-P is active,
        # TIP is debited by EXACTLY the cached Droop uptake flux
        # ``balgae_p_uptake`` (= collapse(U_areal*Fb/depth)) that the
        # quota gained -- conservation by construction (the H2-2
        # cached-flux precedent), NOT the fixed-stoich rpb*growth.
        # ``_droop_qp is None`` (feature off) -> the existing path,
        # byte-identical default.
        if getattr(self.benthic_algae_process, "_droop_qp", None) is not None:
            return getattr(
                self.benthic_algae_process, "balgae_p_uptake", 0.0
            )
        balgae_growth = getattr(
            self.benthic_algae_process, "balgae_growth_rate", 0.0
        )
        return collapse_groups(self._rpb() * self.Fb * balgae_growth / depth)

    def _tip_release_benthic_algae_respiration(
        self, depth: ArrayLike
    ) -> ArrayLike:
        """Benthic-algae respiration -> TIP (mg-P/L/d).

        v1 ``DIP_AbRespiration = rpb * Fb * AbRespiration / depth``.
        """
        if not self.use_benthic_algae:
            return 0.0
        # H2-4 D-HAB-LUXP: respiration is NOT a quota sink (QUAL2Kw
        # classIntegral.f90:4301-4302 -- only uptake / death / excretion
        # touch INb/IPb). Under Droop-P the respired P stays in the
        # internal quota, so there is no respiration->TIP release.
        # ``_droop_qp is None`` (feature off) -> existing path,
        # byte-identical default.
        if getattr(self.benthic_algae_process, "_droop_qp", None) is not None:
            return 0.0
        balgae_resp = getattr(
            self.benthic_algae_process, "balgae_respiration_rate", 0.0
        )
        return collapse_groups(self._rpb() * self.Fb * balgae_resp / depth)

    def _orgp_from_floating_algae_mortality(self) -> ArrayLike:
        """Floating-algae mortality -> OrgP (mg-P/L/d).

        Reads the cached ``algal_orgp_from_mortality_rate`` populated by
        FloatingAlgae.run (Phase 2.A; v2 floating_algae.py:326).
        """
        if not self.use_floating_algae:
            return 0.0
        return collapse_groups(getattr(
            self.floating_algae_process,
            "algal_orgp_from_mortality_rate",
            0.0,
        ))

    def _orgp_from_benthic_algae_mortality(self) -> ArrayLike:
        """Benthic-algae mortality -> OrgP (mg-P/L/d).

        Reads the cached ``balgae_orgp_from_mortality_rate`` populated by
        BenthicAlgae.run (v2 benthic_algae.py:236). The cached value
        already includes the ``Fw * Fb / depth`` factor, so this
        Phosphorus Process consumes it directly.
        """
        if not self.use_benthic_algae:
            return 0.0
        return collapse_groups(getattr(
            self.benthic_algae_process,
            "balgae_orgp_from_mortality_rate",
            0.0,
        ))

