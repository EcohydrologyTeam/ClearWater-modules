"""v3 NSM2 Sediment-Flux Process — S3-0 inert scaffolding.

Phase **S3-0** of the sediment-diagenesis implementation
(``design/clearwater_modules_v3_sediment_diagenesis_design_specification.md``
§3/§6/§8; gap analysis ``design/nsm2_sediment_diagenesis_gap_analysis.md``).

This module is the **swappable flux-provider abstraction** and the
``SedFlux`` Process shell. It is deliberately **inert** in S3-0:

* It is **not** imported by ``processes/__init__.py``, **not** in the
  hardcoded ``build_nsm1_demo`` process list, and **not** in
  ``config/nsm1_default.yml``. The Tier-2 baseline-parity contract
  (bit-identical vs. ``baseline_coupled_trajectory_6c10f36.nc``) is
  therefore preserved *by construction* — the active code path is
  byte-unchanged. (Confirmed: ``build_nsm1_demo`` uses an explicit
  11-instance list, ``nsm1_demo_setup.py:406-418``; it never consults
  ``ProcessFactory``.)
* The ``use_SedFlux`` ``NotImplementedError`` guards in ``nitrogen.py``
  / ``phosphorus.py`` and the ``carbon.py`` ``use_SedFlux``/``JDIC``
  wiring are **untouched**. Lifting the guards and routing
  ``JNH4``/``JNO3``/``JDIP`` through the consumers (review finding R1)
  is the deliberate **S3-3** "provider swap" change, not S3-0
  (gap analysis §3).

Author decisions consumed (spec §9): #1 parallel (NSM1 ``POM``
untouched on the parameterized path; Di Toro pools mechanistic-mode
only), #2 model sub-step, #3 fixed ``H2`` = v3 ``h2``, #4 single
total-sulfide, #5 simple oxic-P trap, #6 aqueous CH4 first, #8 SOD =
in-sediment CSOD only + escaping ``JCH4``/``JH2S`` mass fluxes.

The mechanistic ``DiToroProvider`` and the persistent two-layer
multi-G bed state land in **S3-1**; here it is an explicit stub so
the abstraction is complete and unit-testable.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, fields
from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

import numpy as np

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.sediment import SOD_tc
from clearwater_modules_v3.utils import sediment_diagenesis as _sd
from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Fixed flux set (the central contract — spec §3.3)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class SedimentFluxes:
    """The fixed sediment-water flux set returned by every provider.

    **Areal** fluxes (per unit bed area). Each water-column consumer
    divides by water depth to obtain a volumetric rate (existing
    ``JDIC/depth``, ``SOD_tc/depth`` pattern; spec §3.3). The exact
    per-consumer reconciliation is the **S3-3** guard-lift wiring
    (gap analysis §3/§10) — S3-0 fixes only the symbol set, units,
    and sign convention.

    Sign convention (spec §3.3, review finding R2):

    * Solute fluxes (``JNH4``, ``JNO3``, ``JDIP``, ``JDIC``, ``JCH4``,
      ``JH2S``, ``JSi``) are positive = **sediment -> water column**
      (a water-column source).
    * ``SOD`` is the exception: it is an oxygen **sink** on the water
      column (oxygen consumed at/into the bed). The DOX consumer
      subtracts it.

    Oxygen-demand partition (spec §3.3, review finding R3 /
    Decision #8): ``SOD`` carries only the CH4/H2S oxidized **within
    the sediment** (CSOD). ``JCH4``/``JH2S`` are the **escaping**
    aqueous fluxes, re-oxidized by the Step-4 water-column kinetics;
    their demand is excluded from ``SOD`` (Tier-1 O2-budget
    non-overlap test, S3-1+).

    **Units corrected per D-F1 (extraction §9.4):** NSM2 emits
    ``JCH4``/``JH2S``/``JSO4`` in **g-O2/m^2/d (oxygen equivalents)**,
    not g-C/g-S. The provider matches the Fortran (Decision #7
    port-fidelity); Step-4 consumers convert from O2-equivalents as
    needed. This is exactly NSM2's native ``JCH4 = CSODmax -
    CSOD_CH4`` structure (extraction §7), so Decision #8 is the
    source's own partition, not an imposed one.
    """

    SOD: ArrayLike = 0.0   # g-O2 / m^2 / d  — DO SINK (sign exception)
    JNH4: ArrayLike = 0.0  # g-N  / m^2 / d
    JNO3: ArrayLike = 0.0  # g-N  / m^2 / d
    JDIP: ArrayLike = 0.0  # g-P  / m^2 / d
    JDIC: ArrayLike = 0.0  # g-C  / m^2 / d
    JCH4: ArrayLike = 0.0  # g-O2 / m^2 / d  — escaping aqueous, O2-equiv (D-F1)
    JH2S: ArrayLike = 0.0  # g-O2 / m^2 / d  — escaping aqueous, O2-equiv (D-F1)
    JSi: ArrayLike = 0.0   # g-Si / m^2 / d  — extension (Step-4 silica)

    @classmethod
    def symbols(cls) -> tuple[str, ...]:
        """The fixed flux-symbol set (interface contract)."""
        return tuple(f.name for f in fields(cls))


# ---------------------------------------------------------------------------
# Provider abstraction (spec §3.1) — any provider meeting this interface
# is interchangeable; water-column kinetics never change on a swap.
# ---------------------------------------------------------------------------

class SedimentFluxProvider(ABC):
    """Abstract sediment-flux provider.

    Implementations: :class:`ParameterizedProvider` (S3-0, the only
    provider exercised until S3-1) and :class:`DiToroProvider`
    (mechanistic two-layer multi-G; S3-1 stub here).
    """

    #: Whether this provider carries persistent, hotstart-bearing bed
    #: state (Di Toro pools have multi-year time constants; spec §4.1).
    has_persistent_state: bool = False

    @abstractmethod
    def compute(
        self,
        *,
        overlying: dict[str, ArrayLike],
        water_temperature: ArrayLike,
        depth: ArrayLike,
        deposition: dict[str, ArrayLike] | None = None,
        time_step: timedelta,
    ) -> SedimentFluxes:
        """Return the fixed flux set for one sub-step.

        Args:
            overlying: previous-sub-step overlying-water concentrations
                (operator-split lag, spec §6 / R7): keys among
                ``do``, ``nh4``, ``no3``, ``dip``, ``dic``, ``ch4``,
                ``h2s``, ``dsi``, ``so4``.
            water_temperature: overlying-water temperature (deg C).
            depth: water depth (m) — carried for providers that need it;
                consumers still divide the areal flux by depth.
            deposition: depositional particulate-OM flux by reactivity
                class (spec §3.2; R6 mapping is an S3-1 item). The
                parameterized provider **ignores** this.
            time_step: model operator-split sub-step (Decision #2).
        """
        raise NotImplementedError

    def init_state(self, registry: VariableRegistry, n_cells_like: ArrayLike) -> None:
        """Fresh-start persistent bed state. No-op unless overridden."""
        return None

    def from_hotstart(self, attrs: dict) -> None:
        """Restore persistent bed state from saved ``attrs``. No-op unless overridden."""
        return None


class ParameterizedProvider(SedimentFluxProvider):
    """Prescribed-constant provider — the NSM1 v3 1.0 "now" pattern.

    Encapsulates the Catalog-A parameters (gap analysis §2). It
    **ignores** the depositional-OM input (spec §3.2) and carries no
    persistent state. Returns Arrhenius-corrected **areal** bed fluxes
    in the Di Toro-interface form (sediment->water positive; ``SOD`` a
    sink). NSM1 applies theta to SOD/NH4/NO3 but **not** to ``rpo4_20``
    (DIP) — mirrored here (gap analysis §2). ``JDIC`` and the Step-4
    ``*_sed_release`` scalars pass through.

    S3-0 scope note: this provider is exercised only by isolated unit
    tests. Its exact reconciliation against each existing consumer's
    expression (e.g. ``nitrogen.py`` returns a depth-divided value;
    ``nitrate_bed_denitrification`` is nitrate-proportional) is the
    **S3-3** guard-lift wiring, deliberately deferred (gap analysis
    §3/§10). Defaults reproduce NSM1 (all zero except ``SOD_20=1.0``),
    so with defaults every flux is zero except a non-zero ``SOD``.
    """

    has_persistent_state = False

    # Catalog-A defaults (gap analysis §2). Overridable via SedFlux params.
    _DEFAULTS: dict[str, float] = {
        "SOD_20": 1.0, "SOD_theta": 1.060,
        "rnh4_20": 0.0, "rnh4_theta": 1.074,
        "vno3_20": 0.0, "vno3_theta": 1.074,
        "rpo4_20": 0.0,                       # no theta in NSM1 (gap analysis §2)
        "JDIC": 0.0,
        "CH4_sed_release": 0.0,
        "H2S_sed_release": 0.0,
        "Si_sed_release": 0.0,
    }

    def __init__(self, **params: float) -> None:
        merged = {**self._DEFAULTS, **params}
        for k, v in merged.items():
            setattr(self, k, v)

    def compute(
        self,
        *,
        overlying: dict[str, ArrayLike],
        water_temperature: ArrayLike,
        depth: ArrayLike,
        deposition: dict[str, ArrayLike] | None = None,
        time_step: timedelta,
    ) -> SedimentFluxes:
        # deposition deliberately ignored (parameterized; spec §3.2).
        T = water_temperature
        nitrate = overlying.get("no3", 0.0)
        return SedimentFluxes(
            SOD=SOD_tc(self.SOD_20, self.SOD_theta, T),                       # DO sink
            JNH4=arrhenius_correction(T, self.rnh4_20, self.rnh4_theta),
            JNO3=arrhenius_correction(T, self.vno3_20, self.vno3_theta) * nitrate,
            JDIP=self.rpo4_20,                                                # no theta
            JDIC=self.JDIC,
            JCH4=self.CH4_sed_release,
            JH2S=self.H2S_sed_release,
            JSi=self.Si_sed_release,
        )


class DiToroProvider(SedimentFluxProvider):
    """Mechanistic Di Toro two-layer multi-G provider (S3-1).

    Faithful port of NSM2 ``modSedFlux.f90`` via
    :mod:`clearwater_modules_v3.utils.sediment_diagenesis` (extraction
    doc is the constant source-of-record). Persistent two-layer
    (aerobic H1 / anaerobic H2) three-reactivity-class bed state;
    steady (opt 1, default — D-F3) or operator-split transient (opt 2,
    Decision #2); iterative SOD with graceful failure (no Fortran
    ``stop`` — extraction §9); active simplified benthic stress
    (D-F2); single total-sulfide (Decision #4); simple oxic-P trap
    (Decision #5); aqueous CH4 + surfaced ``JCH4g`` gas, not consumed
    (Decision #6); SOD = in-sediment CSOD only (Decision #8 = NSM2
    native).

    **S3-1 contract:** the ext §4 deposition routing (settling x
    split-fractions) is the S3-3 wiring boundary; in S3-1 the provider
    consumes already-routed reactivity-class fluxes via
    ``deposition={'JPOC','JPON','JPOP'[,'JBSi']}`` each shape ``(3,n)``
    (JBSi shape ``(n,)``). Exercised in isolation only.
    """

    has_persistent_state = True

    def __init__(self, **params) -> None:
        # Split kernel-parameter overrides from defaults.
        valid = set(_sd.DiagenesisParameters().__dict__)
        unknown = set(params) - valid
        if unknown:
            raise ValueError(
                f"DiToroProvider: unknown parameter(s) {sorted(unknown)}; "
                f"expected a subset of {sorted(valid)}."
            )
        self.params = _sd.DiagenesisParameters(**params)
        self._state: _sd.DiagenesisState | None = None
        self.last_JCH4g = None
        self.last_sod_not_converged = None
        self.last_singular_fallback = None

    # --- persistent-state hooks (spec §4.1/§6 hotstart contract) ---
    def init_state(self, registry: VariableRegistry, n_cells_like) -> None:
        n = int(np.asarray(n_cells_like).shape[0]) if np.ndim(n_cells_like) else 1
        self._state = _sd.DiagenesisState.zeros(n)

    def from_hotstart(self, attrs: dict) -> None:
        sd = attrs.get("sediment_diagenesis_state")
        if sd is not None:
            self._state = _sd.DiagenesisState.from_attrs(sd)

    def state_attrs(self) -> dict:
        return {} if self._state is None else {
            "sediment_diagenesis_state": self._state.to_attrs()
        }

    def compute(
        self,
        *,
        overlying: dict,
        water_temperature,
        depth,
        deposition: dict | None = None,
        time_step,
    ) -> SedimentFluxes:
        if deposition is None or not {"JPOC", "JPON", "JPOP"} <= set(deposition):
            raise ValueError(
                "DiToroProvider requires deposition={'JPOC','JPON','JPOP'} "
                "(each (3,n)); ext §4 routing is the S3-3 wiring boundary."
            )
        JPOC = np.asarray(deposition["JPOC"], dtype=np.float64)
        JPON = np.asarray(deposition["JPON"], dtype=np.float64)
        JPOP = np.asarray(deposition["JPOP"], dtype=np.float64)
        n = JPOC.shape[1]
        if self._state is None:
            self._state = _sd.DiagenesisState.zeros(n)

        def ov(key, default=0.0):
            return _sd._arr(overlying.get(key, default), n)

        Tsed = _sd._arr(overlying.get("tsed", water_temperature), n)
        dt_days = time_step.total_seconds() / 86400.0
        use_si = "dsi" in overlying or "JBSi" in (deposition or {})

        fl = _sd.step(
            params=self.params, state=self._state,
            dt_days=dt_days, t_days=float(overlying.get("t_days", 1.0)),
            TsedC=Tsed, depth=_sd._arr(depth, n),
            Salinity=ov("salinity"), DOX=ov("do", 0.01),
            NH4=ov("nh4"), NO3=ov("no3"), TIP=ov("dip"), DIC=ov("dic"),
            CH4=ov("ch4"), H2S=ov("h2s"),
            DSi=ov("dsi") if use_si else None,
            JPOC=JPOC, JPON=JPON, JPOP=JPOP,
            JBSi=np.asarray(deposition.get("JBSi", np.zeros(n)), dtype=np.float64),
            use_Si=use_si,
            use_CH4=bool(overlying.get("use_CH4", True)),
            use_HxS=bool(overlying.get("use_HxS", True)),
        )
        self.last_JCH4g = fl.JCH4g
        self.last_sod_not_converged = fl.sod_not_converged
        self.last_singular_fallback = fl.singular_fallback
        return SedimentFluxes(
            SOD=fl.SOD, JNH4=fl.JNH4, JNO3=fl.JNO3, JDIP=fl.JDIP,
            JDIC=fl.JDIC, JCH4=fl.JCH4, JH2S=fl.JH2S, JSi=fl.JDSi,
        )


# ---------------------------------------------------------------------------
# SedFlux Process shell (spec §6) — inert until S3-3 registers it
# ---------------------------------------------------------------------------

_PROVIDERS: dict[str, type[SedimentFluxProvider]] = {
    "parameterized": ParameterizedProvider,
    "ditoro": DiToroProvider,
}


class SedFlux(Process):
    """v3 NSM2 Sediment-Flux Process (spec §6).

    Runs **first** in the Step-4 process order so bed fluxes are
    available to all consumers within the sub-step (spec §5); it
    therefore consumes the **previous** sub-step's overlying-water
    concentrations (operator-split lag, spec §6 / R7). Selects a
    provider by config (``provider: parameterized|ditoro``).

    **Inert in S3-0:** intentionally absent from
    ``processes/__init__.py``, the demo list, and the default YAML, so
    the Tier-2 byte-identical contract holds by construction. ``run``
    is coherent but never invoked by the NSM1 demo in S3-0.
    """

    variables = ["water_temperature", "depth"]
    #: Wet-mask C5 contract (gap analysis §6): only declared outputs are
    #: NaN-masked on dry cells. Step-4 consumers read these flux symbols.
    output_variables: list[str] = list(SedimentFluxes.symbols())

    DEFAULTS: dict[str, object] = {
        "provider": "parameterized",
        # Process-level OM settling velocities used by the J-1 live
        # deposition routing (extraction §4 / modSedFlux SedimentPOM).
        # Canonical NSM2 modGlobalParam values; should match the Step-4
        # carbon/nitrogen/phosphorus per-process ``vsl``/``vsr``.
        "vsl": 0.01,    # m/d, labile particulate OM settling
        "vsr": 0.01,    # m/d, refractory particulate OM settling
    }

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)
        user_params = dict(parameters or {})
        provider_name = str(user_params.pop("provider", self.DEFAULTS["provider"]))
        if provider_name not in _PROVIDERS:
            raise ValueError(
                f"SedFlux: unknown provider {provider_name!r}; "
                f"expected one of {sorted(_PROVIDERS)}."
            )
        # Process-level params (kept on self, not passed to the provider).
        self.vsl = float(user_params.pop("vsl", self.DEFAULTS["vsl"]))
        self.vsr = float(user_params.pop("vsr", self.DEFAULTS["vsr"]))
        self.provider_name = provider_name
        self.provider: SedimentFluxProvider = _PROVIDERS[provider_name](**user_params)
        # K-1 cross-process binding state; populated by ``init_process``
        # when a Model with a CBOD process is supplied. Defaults here
        # so callers that exercise ``_compute_deposition_from_registry``
        # without going through ``init_process`` (e.g., unit tests on
        # the J-1 LPOC/RPOC routing) don't trip ``AttributeError``.
        self.use_CBOD = False
        self.cbod_process = None

    @ProcessFactory.register("sediment_flux")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "SedFlux":
        return SedFlux(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Delegate fresh-start bed-state init to the provider (spec §6);
        bind cross-process refs for K-1 CBOD direct-to-bed routing."""
        if self.provider.has_persistent_state:
            ref = registry.get_at_time("water_temperature", None) if hasattr(
                registry, "get_at_time"
            ) else None
            self.provider.init_state(registry, ref)
        # K-1: cross-process bind to CBOD (mirror POM's binding pattern).
        # Used by ``_compute_deposition_from_registry`` in the Di Toro
        # path to close the Step-4 CBOD sedimentation mass leak
        # (cbod.py:340 subtracts settling without routing the mass).
        # Always bound when CBOD is in the model; the contribution is
        # zero when ksbod_20=0 (the v3/v1/Fortran/QUAL2E default).
        self.use_CBOD = (
            model.has_process("CBOD") if hasattr(model, "has_process") else False
        )
        if self.use_CBOD:
            self.cbod_process = model.get_process("CBOD")
        else:
            self.cbod_process = None

    def from_hotstart(self, attrs: dict) -> None:
        """Restore persistent bed state (spec §4.1/§6 hotstart contract)."""
        self.provider.from_hotstart(attrs)

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Compute bed fluxes and publish them to the registry.

        Reads overlying-water concentrations (previous sub-step by
        operator-split ordering), calls the provider, and writes each
        flux symbol present in the registry via ``set_at_time``.
        """
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        overlying_keys = {
            "do": "DOX", "nh4": "NH4", "no3": "NO3", "dip": "TIP",
            "dic": "DIC", "ch4": "CH4", "h2s": "H2S", "dsi": "DSi",
            "so4": "SO4",
            # J-3: salinity is first-class (post-2026-05-17 reframing;
            # Lake Pontchartrain / ACTIONS). The kernel switches to the
            # saltwater SO4 branch when salinity > 0.01 (extraction
            # §6.6 / modSedFlux:1136-1142). Default 0 (freshwater) ->
            # kernel takes ``SO4_fresh`` branch -> previous behaviour.
            "salinity": "salinity",
        }
        overlying = {
            k: registry.get_at_time(v, time)
            for k, v in overlying_keys.items()
            if v in registry
        }

        # J-1 live deposition routing: when the Di Toro provider is
        # selected, compute JPOC/JPON/JPOP G1/G2/G3 from Step-4
        # multi-pool OM (registry RPOC/LPOC/RPON/LPON/RPOP/LPOP) per
        # extraction §4. The parameterized provider ignores deposition
        # (spec §3.2) so the routing is skipped — keeps the
        # parameterized path byte-unchanged.
        deposition = None
        if isinstance(self.provider, DiToroProvider):
            deposition = self._compute_deposition_from_registry(registry, time)

        fluxes = self.provider.compute(
            overlying=overlying,
            water_temperature=water_temperature,
            depth=depth,
            deposition=deposition,
            time_step=self.time_step,
        )

        for symbol in SedimentFluxes.symbols():
            if symbol in registry:
                registry.set_at_time(symbol, time, getattr(fluxes, symbol))

    def _compute_deposition_from_registry(
        self, registry: VariableRegistry, time: datetime,
    ) -> dict:
        """J-1 — route Step-4 multi-pool OM particulate settling to the
        reactivity-class ``JPOC``/``JPON``/``JPOP`` G1/G2/G3 arrays the
        Di Toro kernel consumes. Mirrors the Fortran ``SedimentPOM``
        particulate block (extraction §4 / modSedFlux.f90:944-952):

            JPOC[0] = vsl·FLPOC1·LPOC + vsr·FRPOC1·RPOC                (G1)
            JPOC[1] = vsl·(1-FLPOC1)·LPOC + vsr·FRPOC2·RPOC            (G2)
            JPOC[2] = vsr·(1-FRPOC1-FRPOC2)·RPOC                       (G3)

        Analogous JPON (FLPON1/FRPON1/FRPON2) and JPOP. Labile
        particulate contributes nothing to G3 (Fortran convention).

        **J-1b / K-1 audit conclusion — partial direct-to-bed routing.**
        The Fortran ``SedimentPOM`` (modSedFlux.f90:956-990) adds three
        direct-to-bed contributions beyond the LPOC/RPOC particulate
        block above. The J-1b audit
        (``design/nsm2_sediment_diagenesis_j1b_audit.md``) determined
        their disposition in v3 Step-4's "parallel" architecture:

        * **Algae settling (``vsap·Ap``)** and **benthic-algae death
          (``BenthicDeath·(1-Fw)·rcb``)** route through the v3 *legacy
          POM Process* (``floating_algae`` / ``benthic_algae`` caches
          ``algal_pom_from_settling_rate`` /
          ``balgae_pom_from_mortality_rate`` consumed by ``pom.py``).
          The legacy POM is active in the NSM2 demo. Adding the Fortran
          direct terms here would **double-count vs the legacy POM**
          — they remain intentionally absent.
        * **CBOD sedimentation (``ksbod_tc·CBOD/roc``)** was a Step-4
          mass leak (``cbod.py:340`` subtracted settling from CBOD
          without routing the mass) and is **CLOSED IN K-1**: this
          method adds the Fortran term in mechanistic mode with the
          unit-correct ``* depth`` factor (the Fortran formula was
          dimensionally ambiguous against JPOC's documented
          g-C/m²/d). Legacy POM does not consume CBOD, so no
          double-count. Cross-process binding to CBOD is set up in
          ``init_process``.

        The Fortran NSM2 collapsed these flows into one Di Toro
        accounting because it has no parallel legacy POM. v3 routes
        two of the three through the legacy POM (deliberate design,
        Decision #1) and the third (CBOD) through this method (K-1).
        The structural invariant is asserted by
        ``tests/v3/test_sediment_diagenesis_j1b_v3.py``.
        """
        required = ("RPOC", "LPOC", "RPON", "LPON", "RPOP", "LPOP")
        missing = [p for p in required if p not in registry]
        if missing:
            raise RuntimeError(
                "SedFlux: J-1 live deposition routing requires the "
                "Step-4 multi-pool OM pools in the registry "
                f"(missing: {missing}). Enable ``multipool_om=True`` "
                "on the Carbon/Nitrogen/Phosphorus processes, or pass "
                "routed ``deposition={'JPOC','JPON','JPOP'}`` "
                "explicitly via a direct provider call."
            )
        RPOC = np.asarray(registry.get_at_time("RPOC", time), dtype=np.float64)
        LPOC = np.asarray(registry.get_at_time("LPOC", time), dtype=np.float64)
        RPON = np.asarray(registry.get_at_time("RPON", time), dtype=np.float64)
        LPON = np.asarray(registry.get_at_time("LPON", time), dtype=np.float64)
        RPOP = np.asarray(registry.get_at_time("RPOP", time), dtype=np.float64)
        LPOP = np.asarray(registry.get_at_time("LPOP", time), dtype=np.float64)

        P = self.provider.params   # DiagenesisParameters: FLPO*/FRPO* fractions
        vsl, vsr = self.vsl, self.vsr

        def _route(L, R, FL1, FR1, FR2):
            return np.stack([
                vsl * FL1 * L + vsr * FR1 * R,
                vsl * (1.0 - FL1) * L + vsr * FR2 * R,
                vsr * (1.0 - FR1 - FR2) * R,
            ])

        JPOC = _route(LPOC, RPOC, P.FLPOC1, P.FRPOC1, P.FRPOC2)
        JPON = _route(LPON, RPON, P.FLPON1, P.FRPON1, P.FRPON2)
        JPOP = _route(LPOP, RPOP, P.FLPOP1, P.FRPOP1, P.FRPOP2)

        # K-1: close the Step-4 CBOD sedimentation mass leak.
        # ``cbod.py:340`` subtracts ``settling_rate = ksbod_tc * cbod``
        # from CBOD but does not route the mass. The Fortran
        # ``SedimentPOM`` (modSedFlux.f90:956-960) routes settled CBOD
        # to JPOC via ``ksbod_tc · FCBOD{g} · CBOD / roc``. The Fortran
        # formula is missing an explicit ``* depth`` factor; v3 adds it
        # so the resulting flux is dimensionally correct (g-C/m²/d, not
        # g-C/m³/d). Algebra: ``ksbod_tc * cbod`` is mg-O₂/L/d (= g-O₂/m³/d);
        # multiplying by depth (m) gives g-O₂/m²/d; ``/ ROC`` gives g-C/m²/d.
        # Mass routed only to JPOC (CBOD has no N/P composition in v3);
        # JPON/JPOP unaffected. Algae/benthic-algae direct paths remain
        # absent (legacy POM parallel architecture; J-1b audit).
        if self.use_CBOD and self.cbod_process is not None:
            cbod_settling = np.asarray(
                getattr(self.cbod_process, "cbod_settling_rate", 0.0),
                dtype=np.float64,
            )
            depth_arr = np.asarray(
                registry.get_at_time("depth", time), dtype=np.float64,
            )
            FCBOD3 = 1.0 - P.FCBOD1 - P.FCBOD2
            # Areal CBOD-derived C flux to bed (g-C/m²/d).
            cbod_to_bed_C = cbod_settling * depth_arr / _sd.ROC
            JPOC = JPOC + np.stack([
                P.FCBOD1 * cbod_to_bed_C,
                P.FCBOD2 * cbod_to_bed_C,
                FCBOD3 * cbod_to_bed_C,
            ])

        return {"JPOC": JPOC, "JPON": JPON, "JPOP": JPOP}


__all__ = [
    "SedimentFluxes",
    "SedimentFluxProvider",
    "ParameterizedProvider",
    "DiToroProvider",
    "SedFlux",
]
