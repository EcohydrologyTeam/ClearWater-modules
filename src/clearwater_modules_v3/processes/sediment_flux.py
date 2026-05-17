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

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.sediment import SOD_tc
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
    the sediment** (CSOD). ``JCH4`` (g-C) / ``JH2S`` (g-S) are the
    **escaping** aqueous mass fluxes, re-oxidized by the Step-4
    water-column kinetics; their demand is excluded from ``SOD``
    (a Tier-1 O2-budget non-overlap test is required in S3-1+).
    """

    SOD: ArrayLike = 0.0   # g-O2 / m^2 / d  — DO SINK (sign exception)
    JNH4: ArrayLike = 0.0  # g-N  / m^2 / d
    JNO3: ArrayLike = 0.0  # g-N  / m^2 / d
    JDIP: ArrayLike = 0.0  # g-P  / m^2 / d
    JDIC: ArrayLike = 0.0  # g-C  / m^2 / d
    JCH4: ArrayLike = 0.0  # g-C  / m^2 / d  — escaping aqueous (Decision #8)
    JH2S: ArrayLike = 0.0  # g-S  / m^2 / d  — escaping aqueous (Decision #8)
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
    """Mechanistic Di Toro two-layer multi-G provider — **S3-1**.

    Persistent two-layer (aerobic H1 / anaerobic H2) three-reactivity-
    class bed state; transient G-pool integration on the model
    operator-split sub-step (Decision #2); iterative SOD solve with
    graceful failure; single total-sulfide (Decision #4); simple
    oxic-P trap (Decision #5); aqueous CH4 first (Decision #6);
    SOD = in-sediment CSOD only (Decision #8). Reserved extension
    slots per spec §1.5/§4.1. Not implemented in S3-0.
    """

    has_persistent_state = True

    def compute(self, **kwargs) -> SedimentFluxes:  # noqa: D401
        raise NotImplementedError(
            "DiToroProvider lands in S3-1 (sediment-diagenesis spec §8). "
            "S3-0 ships the abstraction + ParameterizedProvider only."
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

    DEFAULTS: dict[str, object] = {"provider": "parameterized"}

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
        self.provider_name = provider_name
        self.provider: SedimentFluxProvider = _PROVIDERS[provider_name](**user_params)

    @ProcessFactory.register("sediment_flux")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "SedFlux":
        return SedFlux(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Delegate fresh-start bed-state init to the provider (spec §6)."""
        if self.provider.has_persistent_state:
            ref = registry.get_at_time("water_temperature", None) if hasattr(
                registry, "get_at_time"
            ) else None
            self.provider.init_state(registry, ref)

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
        }
        overlying = {
            k: registry.get_at_time(v, time)
            for k, v in overlying_keys.items()
            if v in registry
        }

        fluxes = self.provider.compute(
            overlying=overlying,
            water_temperature=water_temperature,
            depth=depth,
            deposition=None,  # R6 deposition wiring is S3-1
            time_step=self.time_step,
        )

        for symbol in SedimentFluxes.symbols():
            if symbol in registry:
                registry.set_at_time(symbol, time, getattr(fluxes, symbol))


__all__ = [
    "SedimentFluxes",
    "SedimentFluxProvider",
    "ParameterizedProvider",
    "DiToroProvider",
    "SedFlux",
]
