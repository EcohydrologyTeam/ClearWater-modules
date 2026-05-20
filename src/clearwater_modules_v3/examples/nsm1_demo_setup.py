"""Headless NSM1 demo construction helper.

Phase 8.A (v3 NSM1 implementation plan): a programmatic builder that
constructs all 11 v3 NSM1 Process classes against a synthetic in-memory
registry, wires them together via a minimal ``Model`` stand-in, and
returns a runnable handle. The helper closes the gap between the v3
``init_from_file`` YAML entry point (which requires a Riverine mesh or
fully-specified ``data_sources`` mapping) and the NSM1 unit tests
(which build their own ad-hoc fixtures). It is the recommended
"NSM1-only, no transport, no I/O" entry point.

Why this exists
---------------

The Phase 7.C demo notebook (`examples/V3/04_Example_NSM1.ipynb`)
manually constructed a 5-cell synthetic mesh, instantiated each
Process class with parameter overrides, set five legacy attributes on
the v2 ``Nitrogen`` overlay that the YAML config path normally
injects, mirrored the Phosphorus state into the legacy
``phosphorus_total_inorganic`` registry name, and built a private
``_DemoModel`` stand-in to satisfy the ``init_process(model, registry)``
hook. That construction was correct but fragile — every consumer had
to repeat the same five workarounds.

Phase 8.A (this module) consolidates the construction into a single
helper. The legacy-attribute and state-name workarounds are no longer
needed because:

* v2 ``Nitrogen.__init__`` now seeds the five legacy attributes from
  the v3 ``ALGAE_DEFAULTS`` / ``BALGAE_DEFAULTS`` (``Fix 1``).
* v2 ``FloatingAlgae.run`` and ``BenthicAlgae.run`` now read the
  canonical v3 inorganic-P state name ``tip`` (``Fix 2``).

Public API
----------

* :class:`InMemoryRegistry` — minimal ``VariableRegistry`` stand-in
  supporting the subset of the API the Process classes call
  (``register``, ``get``, ``get_at_time``, ``set_at_time``,
  ``__contains__``, ``keys``).
* :func:`default_initial_conditions` — returns a fresh dict mapping
  every NSM1 state variable + forcing to a 5-cell ``xr.DataArray`` with
  physically reasonable mesotrophic-stream values.
* :func:`default_process_parameters` — returns a fresh dict mapping
  each Process class name to its parameter-override dict. Every
  Process gets ``{}`` (use v3 defaults) except ``DOX``, which enables
  hydraulic reaeration so the kinetics run in physical equilibrium.
* :func:`build_nsm1_demo` — constructs the registry, the 11 Process
  instances, the firing schedule, and a minimal Model stand-in;
  returns a :class:`Nsm1Demo` handle with a ``step()`` method.

Usage
-----

::

    from datetime import datetime, timedelta
    from clearwater_modules_v3.examples import build_nsm1_demo

    demo = build_nsm1_demo(time_step=timedelta(minutes=5))
    t = datetime(2026, 1, 1)
    for _ in range(12):  # 1 hour at 5-min substep
        demo.step(t)
        t += demo.time_step

    # Inspect any state variable on the registry.
    final_dox = demo.registry.get("oxygen_dissolved")
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import Any, Iterable

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae
from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.pathogen import Pathogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.pom import POM
from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.processes.methane_sulfide import MethaneSulfide
from clearwater_modules_v3.processes.toxin import Toxin
from clearwater_modules_v3.processes.attribution_tracer import (
    AttributionTracer,
)
from clearwater_modules_v3.utils.numerics import Diagnostics

# Default mesh dimension for the synthetic demo. Five cells matches the
# Tier 1 conservation-test fixture in tests/v3/nsm1/conftest.py so the
# demo and the test suite produce comparable trajectories.
N_CELLS_DEFAULT = 5


# ---------------------------------------------------------------------------
# In-memory registry stand-in
# ---------------------------------------------------------------------------


class InMemoryRegistry:
    """Minimal ``VariableRegistry`` stand-in for headless demos.

    Implements just the subset of the registry API that the Process
    classes call: ``register``, ``get``, ``get_at_time``, ``set_at_time``,
    ``__contains__``, ``keys``. Mirrors the fixture in
    ``tests/v3/nsm1/conftest.py`` so demos and unit tests use the same
    shape.
    """

    def __init__(self) -> None:
        self._data: dict[str, xr.DataArray] = {}

    def register(self, name: str, value: xr.DataArray) -> None:
        self._data[name] = value

    def get(self, name: str) -> xr.DataArray:
        return self._data[name]

    def get_at_time(self, name: str, time: datetime) -> xr.DataArray:
        return self._data[name]

    def set_at_time(self, name: str, time: datetime, value: xr.DataArray) -> None:
        self._data[name] = value

    def get_variable(self, name: str) -> Any:
        # The Tier 1 conftest raises KeyError; the v3 Model only calls
        # ``get_variable`` for output-variable bookkeeping, which is
        # not exercised by this demo.
        raise KeyError(name)

    def __contains__(self, name: str) -> bool:
        return name in self._data

    def keys(self) -> Iterable[str]:
        return self._data.keys()

    def snapshot(self) -> dict[str, xr.DataArray]:
        """Return a deep copy of every registry variable.

        Useful for time-series tracking in demo loops without having to
        re-derive each variable's name list.
        """
        return {k: v.copy() for k, v in self._data.items()}


# ---------------------------------------------------------------------------
# Default initial conditions and parameters
# ---------------------------------------------------------------------------


def _da(values: list[float], dim: str = "cell") -> xr.DataArray:
    return xr.DataArray(np.asarray(values, dtype=float), dims=dim)


def default_initial_conditions(
    n_cells: int = N_CELLS_DEFAULT,
    nal: int = 1,
    nalb: int = 1,
    multipool_om: bool = False,
    use_silica: bool = False,
    salinity: float = 0.0,
    use_CH4: bool = False,
    use_HxS: bool = False,
    n_toxins: int = 0,
    p_luxury_option: int = 0,
    n_attrib_tracers: int = 0,
) -> dict[str, xr.DataArray]:
    """Return a fresh dict of NSM1 initial conditions on an ``n_cells`` mesh.

    Values are physically reasonable for a mesotrophic stream and
    overlap with the Tier 1 conservation-test fixture in
    ``tests/v3/nsm1/conftest.py`` so demo runs and unit tests are
    cross-comparable. Forcings are encoded as cell-aligned constants so
    the demo can reuse the same registry plumbing as the state
    variables.

    When ``multipool_om`` is True (Step-4 NSM2 multi-pool organic
    matter), the four lumped organic states (``poc``, ``doc``,
    ``organic_nitrogen``, ``organic_phosphorus``) are replaced by the
    ten multi-pool states (RPOC/LPOC/RDOC/LDOC, RPON/LPON/DON,
    RPOP/LPOP/DOP). The inorganic states (``dic``, ``tip``,
    ``ammonium``, ``nitrate``) and every non-OM state/forcing are
    unchanged. Per-pool ICs sum to the same totals as the lumped values
    they replace, so the multipool demo is mass-comparable to the
    lumped demo. ``poc`` is intentionally absent in multipool mode:
    POM's ``if "poc" in registry`` POC->sediment source then degrades
    to zero, which is the conservative (non-double-counting) behavior
    given that RPOC/LPOC water-column settling is handled inside
    ``Carbon._run_multipool`` and the Step-3<->Step-4 deposition
    reconciliation is a deferred post-both adapter (S4-0 plan §5), not
    S4-1 scope.
    """

    def const(value: float) -> xr.DataArray:
        return _da([value] * n_cells)

    def grouped(value: float, ngroups: int, group_dim: str) -> xr.DataArray:
        """Per-group IC. ``ngroups == 1`` returns the exact ``(cell,)``
        single-group array (bit-identical path); ``ngroups > 1`` returns
        ``(cell, group_dim)`` with the value broadcast across groups."""
        if ngroups == 1:
            return const(value)
        return xr.DataArray(
            np.full((n_cells, ngroups), value, dtype=float),
            dims=("cell", group_dim),
        )

    ic: dict[str, xr.DataArray] = {
        # --- Nitrogen ---
        "ammonium":           const(0.05),    # mg-N/L
        "nitrate":            const(5.0),     # mg-N/L
        "n2":                 const(1.0),     # mg-N/L
        # --- Phosphorus (canonical v3 name "tip") ---
        "tip":                const(0.07),    # mg-P/L
        # --- Carbon ---
        "dic":                const(1.0),     # mg-C/L
        # --- Particulate organic matter ---
        "pom":                const(10.0),    # mg/L
        # --- CBOD (single group) ---
        "cbod":               const(5.0),     # mg-O2/L
        # --- DOX ---
        "oxygen_dissolved":   const(8.0),     # mg-O2/L
        # --- Pathogen ---
        "pathogen":           const(1.0),     # count/100mL (relative)
        # --- Alkalinity ---
        "alkalinity":         const(1.0),     # mg-CaCO3/L (small for visibility)
        # --- Algae ---
        "algae_floating":     grouped(40.0, nal, "algae_group"),   # ug-Chla/L
        "benthic_algae":      grouped(24.0, nalb, "balgae_group"), # g-D/m^2
        # --- Forcings ---
        "water_temperature":   const(20.0),    # deg C
        "depth":               const(1.5),     # m
        "solar_radiation":     const(250.0),   # W/m^2
        "atmospheric_pressure": const(1013.25), # mb
    }
    if multipool_om:
        # Step-4: ten multi-pool organic states replace the four lumped
        # organics. Per-pool ICs sum to the lumped totals (organic-N
        # 1.726 mg-N/L; organic-P 0.24 mg-P/L; POC 4.0 + DOC 1.0
        # mg-C/L) so the multipool demo is mass-comparable to the
        # lumped demo. Refractory-heavy splits reflect a mesotrophic
        # stream's slowly-cycling organic pool.
        ic.update({
            # Carbon: RPOC+LPOC = 4.0; RDOC+LDOC = 1.0 (mg-C/L)
            "RPOC": const(3.0),
            "LPOC": const(1.0),
            "RDOC": const(0.5),
            "LDOC": const(0.5),
            # Nitrogen: RPON+LPON+DON = 1.726 (mg-N/L)
            "RPON": const(0.86),
            "LPON": const(0.69),
            "DON":  const(0.176),
            # Phosphorus: RPOP+LPOP+DOP = 0.24 (mg-P/L)
            "RPOP": const(0.12),
            "LPOP": const(0.10),
            "DOP":  const(0.02),
        })
    else:
        ic.update({
            "organic_nitrogen":   const(1.726),   # mg-N/L
            "organic_phosphorus": const(0.24),    # mg-P/L
            "poc":                const(4.0),     # mg-C/L
            "doc":                const(1.0),     # mg-C/L
        })
    if use_silica:
        # S4-2: DSi (dissolved available silica) + PBSi (particulate
        # biogenic silica / opal). Reasonable mesotrophic-stream values
        # (DSi well below the Sis=40 mg-Si/L saturation -> dissolution
        # drives DSi up). Additive: coexist with the lumped/multipool
        # organic states.
        ic.update({
            "DSi":  const(2.0),    # mg-Si/L
            "PBSi": const(0.5),    # mg-Si/L
        })
    # S4-2.5: the model-wide salinity forcing (practical salinity, PSU)
    # is registered ONLY for a brackish/estuary run (salinity != 0).
    # Freshwater (the default) registers no `salinity` variable -> the
    # trajectory variable set is unchanged -> bit-identical to 6c10f36
    # (the use_silica / multipool_om feature-off discipline; DOX's
    # ``"salinity" in registry`` else-0.0 fallback keeps the freshwater
    # path byte-identical).
    if salinity != 0.0:
        ic["salinity"] = const(salinity)
    # S4-4: CH4 / HxS registered ONLY when their flag is on (the
    # feature-off-no-new-variable discipline -> bit-identical to
    # 9e3d157 at the defaults). O2-equivalent mg-O2/L (D-MS-2);
    # small mesotrophic-river values.
    if use_CH4:
        ic["CH4"] = const(0.1)    # mg-O2/L (O2-equivalent)
    if use_HxS:
        ic["HxS"] = const(0.05)   # mg-O2/L (O2-equivalent, total sulfide)
    # H2-3 (D-H23-COUNT/STATE): toxin state registered ONLY when
    # n_toxins>0 (feature-off-no-new-variable -> bit-identical at the
    # default). Group-aggregated -> dims (cell, toxin); zero-initialized
    # (a fresh water column carries no cyanotoxin).
    if n_toxins > 0:
        zeros_ct = xr.DataArray(
            np.zeros((n_cells, n_toxins), dtype=float),
            dims=("cell", "toxin"),
        )
        ic["toxin_intra"] = zeros_ct.copy()
        ic["toxin_extra"] = zeros_ct.copy()
    # H2-4 (D-HAB-LUXP / D-H24-SCOPE): the benthic Droop internal-quota
    # state is registered ONLY when p_luxury_option>0 (the
    # feature-off-no-new-variable discipline -> bit-identical at the
    # default). VOLUMETRIC mg-P|N/L (the bulletproof conservation
    # basis), per ``balgae_group``. Seeded at the Redfield-equivalent
    # quota (q == rpb / rnb) so the run starts at a physically sensible
    # internal store (QUAL2Kw's biomass=0 Redfield fallback), not an
    # empty-cell artifact: from q = intra_vol*depth/(Fb*biomass),
    # intra_vol|_{q=r} = r*Fb*biomass/depth.
    if p_luxury_option > 0:
        from clearwater_modules_v3.parameters.balgae import (
            DEFAULTS as _BAL,
        )
        _fb = _BAL["Fb"]
        _bd = _BAL["BWd"]
        _ba = ic["benthic_algae"]
        _dp = ic["depth"]
        _rpb = _BAL["BWp"] / _bd
        ic["balgae_intra_p"] = _rpb * _fb * _ba / _dp
        if p_luxury_option == 2:
            _rnb = _BAL["BWn"] / _bd
            ic["balgae_intra_n"] = _rnb * _fb * _ba / _dp
    # H2-5 (D-HAB-ATTRIB): source-attribution / water-age tracer state
    # registered ONLY when n_attrib_tracers>0 (feature-off-no-new-
    # variable -> bit-identical at the default). Dims (cell,
    # attrib_tracer); zero-initialized (a fresh water column carries no
    # tagged tracer / zero age) -- the H2-3 toxin precedent.
    if n_attrib_tracers > 0:
        ic["attrib_tracer"] = xr.DataArray(
            np.zeros((n_cells, n_attrib_tracers), dtype=float),
            dims=("cell", "attrib_tracer"),
        )
    return ic


def default_process_parameters() -> dict[str, dict[str, Any]]:
    """Return per-Process parameter overrides for the headless demo.

    All Process classes default to v3 ``DEFAULTS`` (empty override
    dict). The exception is ``DOX``, which enables hydraulic
    reaeration with ``kah_20_user=20.0 1/d`` so air-water exchange can
    balance algal photosynthesis at the demo's solar forcing. Without
    that override, DOX would accumulate non-physically because the v3
    default ``kah_20_user=0.0`` disables reaeration.
    """
    return {
        "FloatingAlgae": {},
        "BenthicAlgae":  {},
        "Nitrogen":      {},
        "Phosphorus":    {},
        "Carbon":        {},
        "POM":           {},
        "CBOD":          {},
        "DOX": {
            "pressure_mb": 1013.25,
            "kah_20_user": 20.0,
            "hydraulic_reaeration_option": 1,
        },
        "N2": {
            "pressure_mb": 1013.25,
        },
        "Pathogen":   {},
        "Alkalinity": {},
    }


# ---------------------------------------------------------------------------
# Minimal Model stand-in
# ---------------------------------------------------------------------------


class _DemoModel:
    """Minimal ``Model`` stand-in for ``init_process(model, registry)``.

    The real v3 ``Model`` carries a process schedule, registry, output
    store, etc. The Process ``init_process`` hooks query just two
    methods on the model: ``has_process`` and ``get_process``. Plus a
    ``diagnostics`` attribute for clip-with-log routing. This stand-in
    matches the same surface so demos avoid the YAML data-source
    plumbing.
    """

    def __init__(self, processes: list) -> None:
        self._processes = list(processes)
        self.diagnostics = Diagnostics()

    def has_process(self, name_or_type) -> bool:
        if isinstance(name_or_type, str):
            return any(type(p).__name__ == name_or_type for p in self._processes)
        return any(isinstance(p, name_or_type) for p in self._processes)

    def get_process(self, name_or_type):
        if isinstance(name_or_type, str):
            return next(p for p in self._processes if type(p).__name__ == name_or_type)
        return next(p for p in self._processes if isinstance(p, name_or_type))


# ---------------------------------------------------------------------------
# Public builder
# ---------------------------------------------------------------------------


@dataclass
class Nsm1Demo:
    """Handle returned by :func:`build_nsm1_demo`.

    Attributes:
        registry: The in-memory registry holding state and forcings.
        processes: The 11 Process instances in firing order. Producers
            (FloatingAlgae, BenthicAlgae, Nitrogen, POM, CBOD) precede
            consumers (Carbon, Phosphorus, N2, DOX, Pathogen,
            Alkalinity) so step-scoped rate caches are populated
            before they are read.
        model: The minimal ``_DemoModel`` stand-in passed to each
            Process's ``init_process`` hook.
        time_step: Per-Process substep length (every Process fires
            every step in this demo).
    """

    registry: InMemoryRegistry
    processes: list
    model: _DemoModel
    time_step: timedelta

    def step(self, time: datetime) -> None:
        """Advance every Process by one substep at ``time``."""
        for process in self.processes:
            process.run(time, self.registry)

    def run(
        self,
        start: datetime,
        n_steps: int,
        snapshot_every: int | None = None,
    ) -> list[dict[str, xr.DataArray]]:
        """Advance the demo by ``n_steps`` substeps.

        Args:
            start: Initial wall-clock time. Mostly cosmetic for the
                in-memory registry (``get_at_time`` ignores its
                argument), but the value is forwarded to each
                Process's ``run`` for any process that observes it.
            n_steps: Number of substeps to execute.
            snapshot_every: If given, capture a deep-copy of the
                registry every ``snapshot_every`` substeps and return
                the list. Defaults to ``None`` (no snapshots; returns
                an empty list).

        Returns:
            A list of registry snapshots (each a dict mapping name to
            ``xr.DataArray``). Empty list when ``snapshot_every`` is
            ``None``.
        """
        snapshots: list[dict[str, xr.DataArray]] = []
        t = start
        for i in range(n_steps):
            self.step(t)
            t += self.time_step
            if snapshot_every is not None and (i + 1) % snapshot_every == 0:
                snapshots.append(self.registry.snapshot())
        return snapshots


def build_nsm1_demo(
    time_step: timedelta = timedelta(minutes=5),
    n_cells: int = N_CELLS_DEFAULT,
    nal: int = 1,
    nalb: int = 1,
    initial_conditions: dict[str, xr.DataArray] | None = None,
    process_parameters: dict[str, dict[str, Any]] | None = None,
    multipool_om: bool = False,
    use_silica: bool = False,
    salinity: float | None = None,
    specific_conductance: float | None = None,
    use_pH_solver: bool = False,
    use_CH4: bool = False,
    use_HxS: bool = False,
    use_SedFlux: bool = False,
    n_toxins: int = 0,
    p_luxury_option: int = 0,
    n_attrib_tracers: int = 0,
) -> Nsm1Demo:
    """Build a runnable headless v3 NSM1 demo.

    Constructs a 5-cell synthetic mesh by default, instantiates all 11
    NSM1 Process classes with v3 ``DEFAULTS`` (plus the DOX reaeration
    override), wires them through the ``init_process(model, registry)``
    hook on a minimal ``_DemoModel`` stand-in, and returns a
    :class:`Nsm1Demo` handle. Callers can step the demo via
    ``demo.step(t)`` or ``demo.run(start, n_steps)``.

    Args:
        time_step: Per-Process substep length. Every Process fires
            every step. Default: 5 minutes.
        n_cells: Number of mesh cells in the default initial
            conditions. Ignored when ``initial_conditions`` is
            supplied. Default: 5.
        initial_conditions: Optional override dict mapping registry
            variable names to ``xr.DataArray`` values. When supplied,
            ``n_cells`` is ignored and the caller is responsible for
            providing every state and forcing variable the 11
            Processes read.
        process_parameters: Optional override dict mapping Process
            class names (``"FloatingAlgae"``, ``"Nitrogen"``, etc.) to
            parameter-override dicts. Missing class names fall back to
            :func:`default_process_parameters`. Pass ``{"DOX": {}}``
            to disable the hydraulic-reaeration override.
        multipool_om: When True, builds the Step-4 NSM2 multi-pool
            organic-matter demo: ``multipool_om=True`` is merged into
            the Carbon / Nitrogen / Phosphorus parameter dicts (so all
            three take the ``_run_multipool`` path consistently), and
            (unless ``initial_conditions`` is supplied explicitly) the
            default ICs swap the four lumped organics for the ten
            multi-pool states. Default False -> the verbatim lumped
            demo, bit-identical to the 6c10f36 baseline.
        use_silica: When True (S4-2), adds the ``Silica`` Process to
            the firing order (after the OM consumers, before N2/DOX)
            and (unless ``initial_conditions`` is supplied) registers
            DSi/PBSi ICs. The per-group algal f_Si term still defaults
            off via the reserved ``si_limitation_option=1`` hook, so a
            bare ``use_silica=True`` demo perturbs the algal trajectory
            only if a group sets ``si_limitation_option=2`` (and
            ``AWsi``). Default False -> no Silica process, no DSi/PBSi,
            bit-identical to 6c10f36.

    Returns:
        :class:`Nsm1Demo` with the populated registry, the 11 Process
        instances in firing order, the ``_DemoModel`` stand-in, and
        the time step.
    """
    # --- Registry ---
    registry = InMemoryRegistry()
    # S4-2.5 both-configurable salinity (D-SAL-2): practical salinity
    # (PSU) takes precedence; else convert specific conductance; else
    # 0.0 (freshwater -> bit-identical).
    from clearwater_modules_v3.utils.salinity import resolve_salinity
    resolved_salinity = float(
        resolve_salinity(salinity, specific_conductance)
    )
    ic = (
        dict(initial_conditions)
        if initial_conditions is not None
        else default_initial_conditions(
            n_cells=n_cells, nal=nal, nalb=nalb,
            multipool_om=multipool_om, use_silica=use_silica,
            salinity=resolved_salinity,
            use_CH4=use_CH4, use_HxS=use_HxS,
            n_toxins=n_toxins,
            p_luxury_option=p_luxury_option,
            n_attrib_tracers=n_attrib_tracers,
        )
    )
    for name, da in ic.items():
        registry.register(name, da)

    # J-2: pre-register the 8 SedFlux output symbols so SedFlux.run's
    # ``set_at_time`` writes succeed and consumers' ``get_at_time``
    # reads find a slot. Zero-initialized to a depth-shape DataArray.
    # Skipped when use_SedFlux=False -> registry byte-unchanged ->
    # Tier-2 9e3d157 bit-identical.
    if use_SedFlux:
        from clearwater_modules_v3.processes.sediment_flux import SedimentFluxes
        if "depth" in registry:
            _depth_da = registry.get("depth")
            for _sym in SedimentFluxes.symbols():
                if _sym not in registry:
                    registry.register(_sym, xr.zeros_like(_depth_da))

    # --- Process parameters ---
    base_params = default_process_parameters()
    user_params = dict(process_parameters) if process_parameters else {}
    for k, v in user_params.items():
        # Caller-supplied Process keys override the defaults wholesale
        # (no nested merge); this matches the v3 ``Process.DEFAULTS``
        # semantics where the caller passes a complete parameter dict.
        base_params[k] = v

    # Step-4: thread the global multipool_om flag into the three
    # pool-processes consistently. Merged (not clobbered) so any
    # caller-supplied Carbon/Nitrogen/Phosphorus params are preserved;
    # an explicit caller multipool_om wins (``{**flag, **caller}``).
    if multipool_om:
        for proc in ("Carbon", "Nitrogen", "Phosphorus"):
            base_params[proc] = {
                "multipool_om": True,
                **base_params.get(proc, {}),
            }

    # S4-3: thread the carbonate-solver flag. OFF (default) -> solver
    # inert, no pH/[CO2*]/... variables -> non-`alkalinity` state
    # bit-identical (the SCI-A1 `alkalinity` change is unconditional).
    # ON -> Alkalinity runs the pH/speciation solver.
    if use_pH_solver:
        base_params["Alkalinity"] = {
            "use_pH_solver": True,
            **base_params.get("Alkalinity", {}),
        }

    # S4-4: thread the independent CH4/HxS flags into the
    # MethaneSulfide process params (merged, caller wins).
    if use_CH4 or use_HxS:
        base_params["MethaneSulfide"] = {
            "use_CH4": use_CH4,
            "use_HxS": use_HxS,
            **base_params.get("MethaneSulfide", {}),
        }

    # J-2: thread use_SedFlux=True into the consumers whose bed terms
    # are gated. Carbon already composes use_SedFlux (S3-3);
    # Nitrogen/Phosphorus/DOX acquired the gate in S3-3;
    # MethaneSulfide/Silica acquired it in J-2. Merged-caller-wins.
    if use_SedFlux:
        for _proc in ("Carbon", "Nitrogen", "Phosphorus", "DOX",
                      "MethaneSulfide", "Silica"):
            base_params[_proc] = {
                "use_SedFlux": True,
                **base_params.get(_proc, {}),
            }

    # H2-3: thread n_toxins into the Toxin process (merged, caller
    # wins). n_toxins == 0 (default) -> Toxin not wired, no toxin
    # state -> bit-identical to the integrated base.
    if n_toxins > 0:
        base_params["Toxin"] = {
            "n_toxins": n_toxins,
            **base_params.get("Toxin", {}),
        }

    # H2-4 (D-HAB-LUXP): thread the benthic Droop p_luxury_option into
    # the BenthicAlgae process params (merged, caller wins).
    # p_luxury_option == 0 (default) -> no quota state registered, the
    # external-Monod + fixed-stoich path -> bit-identical.
    if p_luxury_option > 0:
        base_params["BenthicAlgae"] = {
            "p_luxury_option": p_luxury_option,
            **base_params.get("BenthicAlgae", {}),
        }

    # H2-5 (D-HAB-ATTRIB): thread n_attrib_tracers into the
    # AttributionTracer process (merged, caller wins).
    # n_attrib_tracers == 0 (default) -> AttributionTracer not wired,
    # no tracer state -> bit-identical to the integrated base.
    if n_attrib_tracers > 0:
        base_params["AttributionTracer"] = {
            "n_attrib_tracers": n_attrib_tracers,
            **base_params.get("AttributionTracer", {}),
        }

    # --- Processes ---
    floating_algae = FloatingAlgae(parameters=base_params["FloatingAlgae"], nal=nal, time_step=time_step)
    benthic_algae  = BenthicAlgae(parameters=base_params["BenthicAlgae"],   nalb=nalb, time_step=time_step)
    nitrogen       = Nitrogen(parameters=base_params["Nitrogen"],           time_step=time_step)
    phosphorus     = Phosphorus(parameters=base_params["Phosphorus"],       time_step=time_step)
    carbon         = Carbon(parameters=base_params["Carbon"],               time_step=time_step)
    pom            = POM(parameters=base_params["POM"],                     time_step=time_step)
    cbod           = CBOD(parameters=base_params["CBOD"],                   time_step=time_step)
    dox            = DOX(parameters=base_params["DOX"],                     time_step=time_step)
    n2             = N2(parameters=base_params["N2"],                       time_step=time_step)
    pathogen       = Pathogen(parameters=base_params["Pathogen"],           time_step=time_step)
    alkalinity     = Alkalinity(parameters=base_params["Alkalinity"],       time_step=time_step)

    # --- Firing order ---
    # Producers fire before consumers so step-scoped rate caches are
    # populated before they are read.
    process_order = [
        floating_algae,    # produces algal_*_rate caches
        benthic_algae,     # produces balgae_*_rate caches
        nitrogen,          # produces nitrification_flux_rate, denitrification_flux_rate
        pom,               # consumes algae mortality
        cbod,              # produces cbod_oxidation_rate
        carbon,            # consumes pom + algae rates
        phosphorus,        # consumes algae rates
        n2,                # consumes nitrogen denitrification rate
        dox,               # consumes everything
        pathogen,          # standalone
        alkalinity,        # consumes nitrogen + algae rates
    ]

    # S4-2: the Silica Process consumes the algae per-group rate caches
    # and updates DSi/PBSi. It fires after the OM consumers (Carbon /
    # Phosphorus) and before N2 so the algae processes, which fire
    # first, read the *previous* sub-step DSi (lagged f_Si coupling).
    if use_silica:
        silica = Silica(
            parameters=base_params.get("Silica", {}), time_step=time_step
        )
        process_order.insert(
            process_order.index(phosphorus) + 1, silica
        )

    # S4-4: MethaneSulfide fires AFTER Carbon, BEFORE DOX (§5 order):
    # DOX consumes its O2-sink caches same-step; Carbon reads its
    # ch4_oxidation_rate lagged (Carbon is earlier in the list). Only
    # when use_CH4/use_HxS -> default off -> bit-identical to 9e3d157.
    if use_CH4 or use_HxS:
        methane_sulfide = MethaneSulfide(
            parameters=base_params.get("MethaneSulfide", {}),
            time_step=time_step,
        )
        process_order.insert(
            process_order.index(carbon) + 1, methane_sulfide
        )

    # J-2: SedFlux runs FIRST per spec §5 so JNH4/JNO3/JDIP/SOD/JDIC/
    # JCH4/JH2S/JSi are available to every consumer in the same
    # sub-step. Consumers see the previous sub-step's values for the
    # first substep (operator-split lag, spec §6 / R7). Default
    # use_SedFlux=False -> SedFlux not in the order -> bit-identical
    # to 9e3d157.
    if use_SedFlux:
        from clearwater_modules_v3.processes.sediment_flux import SedFlux
        sed_flux = SedFlux(
            parameters=base_params.get("SedFlux", {}),
            time_step=time_step,
        )
        process_order.insert(0, sed_flux)

    # H2-3: the Toxin tracer reads FloatingAlgae's biomass +
    # algal_death_rate cache (set when FloatingAlgae fires first), so
    # it goes after the algae; placed just before Alkalinity so the
    # carbonate/pH solver stays strictly last (the Section-5
    # contract). n_toxins==0 (default) -> not wired -> bit-identical.
    if n_toxins > 0:
        toxin = Toxin(
            parameters=base_params.get("Toxin", {}), time_step=time_step
        )
        process_order.insert(
            process_order.index(alkalinity), toxin
        )

    # H2-5: the AttributionTracer is a decoupled passive/first-order/
    # water-age constituent (reads only its own state +
    # water_temperature -> order-independent); placed just before
    # Alkalinity (the H2-3 Toxin slot) so the carbonate/pH solver
    # stays strictly §5-last. n_attrib_tracers==0 (default) -> not
    # wired -> bit-identical.
    if n_attrib_tracers > 0:
        attribution_tracer = AttributionTracer(
            parameters=base_params.get("AttributionTracer", {}),
            time_step=time_step,
        )
        process_order.insert(
            process_order.index(alkalinity), attribution_tracer
        )

    # --- Model stand-in + init_process wiring ---
    model = _DemoModel(process_order)
    for process in process_order:
        process.init_process(model, registry)

    return Nsm1Demo(
        registry=registry,
        processes=process_order,
        model=model,
        time_step=time_step,
    )


def build_nsm2_demo(
    time_step: timedelta = timedelta(minutes=5),
    n_cells: int = N_CELLS_DEFAULT,
    nal: int = 1,
    nalb: int = 1,
    initial_conditions: dict[str, xr.DataArray] | None = None,
    process_parameters: dict[str, dict[str, Any]] | None = None,
    salinity: float | None = None,
    specific_conductance: float | None = None,
    use_pH_solver: bool = False,
) -> Nsm1Demo:
    """Convenience wrapper: a runnable headless v3 NSM2 demo with the
    full integrated sediment-diagenesis path.

    Equivalent to :func:`build_nsm1_demo` with the Step-4 multi-pool
    OM, silica, methane/sulfide stack ON, plus Step-3
    ``use_SedFlux=True`` for the mechanistic Di Toro sediment flux.
    SedFlux runs first per spec §5; consumers
    (Carbon/Nitrogen/Phosphorus/DOX/MethaneSulfide/Silica) read its
    JNH4/JNO3/JDIP/SOD/JDIC/JCH4/JH2S/JSi fluxes from the registry
    (the latter three in O₂-equivalents per Decision #8 / D-F1).
    The carbonate-solver (S4-3) defaults off — opt in via the
    ``use_pH_solver`` flag.

    The SedFlux provider defaults to ``"ditoro"`` here (the
    mechanistic Di Toro two-layer multi-G kernel that consumes the
    Step-4 multi-pool OM); callers can override via
    ``process_parameters={"SedFlux": {"provider": "parameterized",
    ...}}`` if a constant-flux comparison is wanted.
    """
    pp = dict(process_parameters or {})
    # Default the SedFlux provider to ``ditoro`` (the mechanistic
    # path) while letting any caller-supplied SedFlux keys win.
    pp["SedFlux"] = {"provider": "ditoro", **pp.get("SedFlux", {})}
    return build_nsm1_demo(
        time_step=time_step, n_cells=n_cells, nal=nal, nalb=nalb,
        initial_conditions=initial_conditions,
        process_parameters=pp,
        multipool_om=True,
        use_silica=True,
        use_CH4=True, use_HxS=True,
        use_pH_solver=use_pH_solver,
        salinity=salinity,
        specific_conductance=specific_conductance,
        use_SedFlux=True,
    )


__all__ = [
    "InMemoryRegistry",
    "Nsm1Demo",
    "build_nsm1_demo",
    "build_nsm2_demo",
    "default_initial_conditions",
    "default_process_parameters",
    "N_CELLS_DEFAULT",
]
