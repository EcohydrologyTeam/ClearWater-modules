"""Fixtures and helpers for the closed-system tests of v3 NSM1.

In a closed system, with no boundaries or settling and with every source
balanced by a sink, the totals of N, P, C, oxygen equivalents and alkalinity
stay constant to round-off and ``diagnostics.clip_events`` stays empty.

* ``ClosedSystemConfig``: the parameter overrides that turn off boundaries,
  settling, sediment exchange and atmospheric exchange.
* ``InMemoryRegistry``: a small replacement for ``VariableRegistry`` with
  ``register`` / ``get`` / ``get_at_time`` / ``set_at_time`` and no time axis.
* ``closed_system_config`` (fixture): the default ``ClosedSystemConfig``.
* ``initial_state_5cell`` (fixture): initial conditions for five cells, with
  positive values of moderate size, so that the sources and sinks are not
  zero.
* ``in_memory_registry`` (fixture): ``initial_state_5cell`` in a new
  ``InMemoryRegistry``.
* ``total_n`` / ``total_p`` / ``total_c`` / ``total_o2_equivalents`` /
  ``total_alkalinity``: the total of each quantity over all pools, with the
  ratios from ``clearwater_modules_v3.parameters``.

The helpers add every pool that is in the registry and skip the others.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import Any, Iterable

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS
from clearwater_modules_v3.parameters.balgae import DEFAULTS as BALGAE_DEFAULTS


# ---------------------------------------------------------------------------
# Stoichiometric ratios (from the parameter modules)
# ---------------------------------------------------------------------------
# Floating algae (mg-X / ug-Chla): ``AWn``, ``AWp`` and ``AWc`` are weights.
#   The ratio is ``AWx / AWa``, where ``AWa`` is 1000 ug-Chla, as in v1
#   (``processes.py`` lines 308-348: ``rna``, ``rpa``, ``rca``).
#
# Benthic algae (mg-X / mg-D): the ratio is ``BWx / BWd``, where ``BWd`` is
#   100 mg-D, as in v1 (``rnb``, ``rpb``, ``rcb``).

AP_N_PER_CHLA: float = float(ALGAE_DEFAULTS["AWn"]) / float(ALGAE_DEFAULTS["AWa"])  # mg-N per ug-Chla
AP_P_PER_CHLA: float = float(ALGAE_DEFAULTS["AWp"]) / float(ALGAE_DEFAULTS["AWa"])  # mg-P per ug-Chla
AP_C_PER_CHLA: float = float(ALGAE_DEFAULTS["AWc"]) / float(ALGAE_DEFAULTS["AWa"])  # mg-C per ug-Chla
AB_N_PER_GD: float = float(BALGAE_DEFAULTS["BWn"]) / float(BALGAE_DEFAULTS["BWd"])  # mg-N per g-D
AB_P_PER_GD: float = float(BALGAE_DEFAULTS["BWp"]) / float(BALGAE_DEFAULTS["BWd"])  # mg-P per g-D
AB_C_PER_GD: float = float(BALGAE_DEFAULTS["BWc"]) / float(BALGAE_DEFAULTS["BWd"])  # mg-C per g-D

# C:N ratio (near Redfield) used to convert POM and CBOD to N equivalents.
POM_C_TO_N: float = 5.68    # mg-C per mg-N (Redfield 106:16)
POM_C_TO_P: float = 41.1    # mg-C per mg-P (Redfield 106:1 by atoms => 41.1 by mass)

# CBOD-to-O2 coupling: 1 mg CBOD == 1 mg-O2 by definition (BOD is an
# oxygen-demand quantity).
CBOD_O2_PER_MASS: float = 1.0

# DOC-to-O2 oxidation stoichiometry: roughly 32/12 = 2.67 mg-O2 per mg-C.
DOC_O2_PER_C: float = 32.0 / 12.0


# ---------------------------------------------------------------------------
# Closed-system config
# ---------------------------------------------------------------------------


@dataclass
class ClosedSystemConfig:
    """Parameter overrides for a closed v3 NSM1 system.

    Each one turns off a term that would add mass to the system or remove it:

    * Settling velocities (``vsap``, ``vsbp``, ``vs``, ``vsop``, ``vsom``,
      ``vsoc``).
    * Sediment fluxes (``NH4fromBed`` / ``rnh4_20``, ``DIPfromBed``,
      ``NO3_BedDenit`` / ``vno3_20``, ``DIC_sed_release``, ``SOD_20``).
    * Atmospheric exchange (``kah_20_user``, ``kaw_20_user``).
    """

    # Settling velocities (m/d). Each turns off settling for one reservoir.
    vsap: float = 0.0
    vsbp: float = 0.0
    vs: float = 0.0
    vsop: float = 0.0
    vsom: float = 0.0
    vsoc: float = 0.0

    # Sediment fluxes, with the names used in v1 and in the v3 DEFAULTS.
    rnh4_20: float = 0.0           # NH4 from bed; nitrogen.DEFAULTS key
    DIPfromBed: float = 0.0
    vno3_20: float = 0.0           # NO3 bed denitrification
    DIC_sed_release: float = 0.0
    SOD_20: float = 0.0
    SOD_theta: float = 1.0         # benign even if SOD_20 == 0

    # Atmospheric exchange. ``-1`` selectors in the v1 menu mean
    # "user-supplied"; setting to 0 disables atmospheric flux entirely.
    kah_20_user: float = 0.0
    kaw_20_user: float = 0.0
    hydraulic_reaeration_option: int = -1
    wind_reaeration_option: int = -1

    # Overrides that a test adds.
    extra: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        """Flat dict suitable for passing as ``**kwargs`` to a Process."""
        out = {
            "vsap": self.vsap,
            "vsbp": self.vsbp,
            "vs": self.vs,
            "vsop": self.vsop,
            "vsom": self.vsom,
            "vsoc": self.vsoc,
            "rnh4_20": self.rnh4_20,
            "DIPfromBed": self.DIPfromBed,
            "vno3_20": self.vno3_20,
            "DIC_sed_release": self.DIC_sed_release,
            "SOD_20": self.SOD_20,
            "SOD_theta": self.SOD_theta,
            "kah_20_user": self.kah_20_user,
            "kaw_20_user": self.kaw_20_user,
            "hydraulic_reaeration_option": self.hydraulic_reaeration_option,
            "wind_reaeration_option": self.wind_reaeration_option,
        }
        out.update(self.extra)
        return out


# ---------------------------------------------------------------------------
# In-memory registry
# ---------------------------------------------------------------------------


class InMemoryRegistry:
    """Minimal ``VariableRegistry`` stand-in for closed-system tests.

    The real ``clearwater_data.variables.VariableRegistry`` carries a time
    axis and chunk-store hooks. Closed-system conservation tests
    need neither: they read pre-step state, write post-step state, and
    sum across cells. ``InMemoryRegistry`` matches the subset of the
    interface that v3 ``Process.run`` and the v3 ``Model`` actually call
    (``register``, ``get``, ``get_at_time``, ``set_at_time``,
    ``get_variable``, ``__contains__``).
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

    def get_variable(self, name: str):
        raise KeyError(name)

    def __contains__(self, name: str) -> bool:
        return name in self._data

    def keys(self) -> Iterable[str]:
        return self._data.keys()

    def snapshot(self) -> dict[str, xr.DataArray]:
        """Shallow copy for end-of-run conservation comparison."""
        return {k: v.copy() for k, v in self._data.items()}


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="function")
def n_cells() -> int:
    """Number of cells in the synthetic mesh."""
    return 5


@pytest.fixture(scope="function")
def closed_system_config() -> ClosedSystemConfig:
    """Default closed-system parameter overrides (everything zero)."""
    return ClosedSystemConfig()


@pytest.fixture(scope="function")
def initial_state_5cell(n_cells: int) -> dict[str, xr.DataArray]:
    """Physically reasonable non-zero initial conditions on a 5-cell mesh.

    Units (matching v1 NSM1 conventions):
    * NH4, NO3, OrgN, TIP, OrgP, POC, DOC, DIC, POM, CBOD, DOX -- mg/L
    * Ap (floating algae) -- ug-Chla / L
    * Ab (benthic algae)  -- g-D / m^2
    * N2 (TDG)            -- mg-N / L
    * Alk                 -- mg-CaCO3 / L
    * Pathogen (PX)       -- count / 100 mL (units not used)
    * water_temperature   -- degC
    * depth, volume, surface_area -- m, m^3, m^2

    Values are spread across cells to avoid trivial uniform-state tests.
    """

    def _da(values: list[float]) -> xr.DataArray:
        return xr.DataArray(np.array(values, dtype=float), dims="cell")

    return {
        # Nitrogen reservoirs
        "ammonium": _da([0.05, 0.10, 0.15, 0.20, 0.30]),       # NH4, mg-N/L
        "nitrate": _da([1.0, 2.0, 3.0, 4.0, 5.0]),             # NO3, mg-N/L
        "organic_nitrogen": _da([0.20, 0.25, 0.30, 0.35, 0.40]),
        "n2": _da([10.0, 10.5, 11.0, 11.5, 12.0]),
        # Phosphorus reservoirs
        "tip": _da([0.10, 0.12, 0.14, 0.16, 0.18]),
        "organic_phosphorus": _da([0.05, 0.06, 0.07, 0.08, 0.09]),
        # Carbon reservoirs
        "poc": _da([1.0, 1.2, 1.4, 1.6, 1.8]),
        "doc": _da([2.0, 2.2, 2.4, 2.6, 2.8]),
        "dic": _da([5.0, 5.5, 6.0, 6.5, 7.0]),
        # Particulate organic matter
        "pom": _da([3.0, 3.5, 4.0, 4.5, 5.0]),
        # CBOD
        "cbod": _da([2.0, 2.5, 3.0, 3.5, 4.0]),
        # DOX
        "oxygen_dissolved": _da([8.0, 8.5, 9.0, 9.5, 10.0]),
        # Alkalinity
        "alkalinity": _da([100.0, 105.0, 110.0, 115.0, 120.0]),
        # Pathogen
        "pathogen": _da([1e3, 5e3, 1e4, 5e4, 1e5]),
        # Algae
        "ap": _da([5.0, 6.0, 7.0, 8.0, 10.0]),                 # ug-Chla/L
        "ab": _da([1.0, 1.5, 2.0, 2.5, 3.0]),                  # g-D/m^2
        # Forcings (unchanged through a closed-system test)
        "water_temperature": _da([20.0, 20.0, 20.0, 20.0, 20.0]),
        "depth": _da([1.0, 1.5, 2.0, 2.5, 3.0]),
        "volume": _da([1.0, 1.0, 1.0, 1.0, 1.0]),
        "surface_area": _da([1.0, 1.0, 1.0, 1.0, 1.0]),
    }


@pytest.fixture(scope="function")
def in_memory_registry(initial_state_5cell: dict[str, xr.DataArray]) -> InMemoryRegistry:
    """Fresh ``InMemoryRegistry`` pre-loaded with ``initial_state_5cell``."""
    registry = InMemoryRegistry()
    for name, value in initial_state_5cell.items():
        registry.register(name, value)
    return registry


@pytest.fixture(scope="function")
def closed_system_time_window() -> tuple[datetime, datetime, timedelta]:
    """``(start_time, end_time, time_step)`` for 100 steps of 5 minutes."""
    start = datetime(2026, 1, 1, 0, 0, 0)
    time_step = timedelta(minutes=5)
    end = start + 100 * time_step
    return start, end, time_step


# ---------------------------------------------------------------------------
# Conservation helpers
# ---------------------------------------------------------------------------
# Each helper returns the total over all cells as a 0-d DataArray. Variables
# that are not in the registry are skipped. The tests compare the initial and
# final totals with ``np.testing.assert_allclose(rtol=1e-12)``.


def _get(registry, name: str) -> xr.DataArray | None:
    """Return ``registry[name]`` or ``None`` if not present.

    Both ``InMemoryRegistry`` and the real ``VariableRegistry`` support
    ``__contains__`` and ``.get(name)``.
    """
    if name not in registry:
        return None
    return registry.get(name)


def _sum_over_cells(da: xr.DataArray) -> xr.DataArray:
    """Sum across the cell dimension, returning a 0-d DataArray."""
    if "cell" in da.dims:
        return da.sum(dim="cell")
    return da.sum()


def total_n(registry: Any) -> xr.DataArray:
    """Total nitrogen (mg-N) over all pools.

    Pools included when present:
    * NH4, NO3, OrgN and N2, in mg-N/L
    * floating algae: Ap * AWn/AWa
    * benthic algae: Ab * BWn/BWd

    POM, POC and DOC are counted as carbon and CBOD as oxygen demand, not as
    nitrogen.
    """
    pieces: list[xr.DataArray] = []
    for name in ("ammonium", "nitrate", "organic_nitrogen", "n2"):
        da = _get(registry, name)
        if da is not None:
            pieces.append(_sum_over_cells(da))

    # Algae N-equivalent
    ap = _get(registry, "ap")
    if ap is not None:
        pieces.append(_sum_over_cells(ap * AP_N_PER_CHLA))
    ab = _get(registry, "ab")
    if ab is not None:
        # g-D/m^2 -> mg-N per cell (per unit area; the test sums
        # cell-sums, so the area factor is constant by construction).
        pieces.append(_sum_over_cells(ab * AB_N_PER_GD))

    if not pieces:
        return xr.DataArray(0.0)
    return sum(pieces[1:], pieces[0])


def total_p(registry: Any) -> xr.DataArray:
    """Total phosphorus mass (mg-P) summed across all reservoirs.

    Reservoirs included (when present):
    * TIP, OrgP - direct mg-P/L pools
    * Ap * AWp, Ab * BWp - algal P-equivalent
    """
    pieces: list[xr.DataArray] = []
    for name in ("tip", "organic_phosphorus"):
        da = _get(registry, name)
        if da is not None:
            pieces.append(_sum_over_cells(da))

    ap = _get(registry, "ap")
    if ap is not None:
        pieces.append(_sum_over_cells(ap * AP_P_PER_CHLA))
    ab = _get(registry, "ab")
    if ab is not None:
        pieces.append(_sum_over_cells(ab * AB_P_PER_GD))

    if not pieces:
        return xr.DataArray(0.0)
    return sum(pieces[1:], pieces[0])


def total_c(registry: Any) -> xr.DataArray:
    """Total carbon (mg-C) over all pools.

    Pools included when present:
    * POC, DOC and DIC, in mg-C/L
    * floating algae: Ap * AWc/AWa, and benthic algae: Ab * BWc/BWd
    * CBOD / DOC_O2_PER_C, because oxidation of CBOD produces DIC at that
      ratio

    POM is not included.
    """
    pieces: list[xr.DataArray] = []
    for name in ("poc", "doc", "dic"):
        da = _get(registry, name)
        if da is not None:
            pieces.append(_sum_over_cells(da))

    ap = _get(registry, "ap")
    if ap is not None:
        pieces.append(_sum_over_cells(ap * AP_C_PER_CHLA))
    ab = _get(registry, "ab")
    if ab is not None:
        pieces.append(_sum_over_cells(ab * AB_C_PER_GD))

    cbod = _get(registry, "cbod")
    if cbod is not None:
        pieces.append(_sum_over_cells(cbod / DOC_O2_PER_C))

    if not pieces:
        return xr.DataArray(0.0)
    return sum(pieces[1:], pieces[0])


def total_o2_equivalents(registry: Any) -> xr.DataArray:
    """Total oxygen equivalents (mg-O2) over all pools.

    Pools included when present:
    * DOX, in mg-O2/L
    * CBOD, in mg-O2/L of oxygen demand
    * DOC and POC times 32/12 mg-O2/mg-C, the oxygen used to oxidize them to
      DIC
    """
    pieces: list[xr.DataArray] = []
    dox = _get(registry, "oxygen_dissolved")
    if dox is not None:
        pieces.append(_sum_over_cells(dox))

    cbod = _get(registry, "cbod")
    if cbod is not None:
        pieces.append(_sum_over_cells(cbod * CBOD_O2_PER_MASS))

    for c_name in ("doc", "poc"):
        da = _get(registry, c_name)
        if da is not None:
            pieces.append(_sum_over_cells(da * DOC_O2_PER_C))

    if not pieces:
        return xr.DataArray(0.0)
    return sum(pieces[1:], pieces[0])


def total_alkalinity(registry: Any) -> xr.DataArray:
    """Total alkalinity (mg-CaCO3) summed across cells.

    v3 treats Alk as a tracer with source and sink terms, so in a closed
    system the sum of the Alk pool is constant.
    """
    alk = _get(registry, "alkalinity")
    if alk is None:
        return xr.DataArray(0.0)
    return _sum_over_cells(alk)


__all__ = [
    "ClosedSystemConfig",
    "InMemoryRegistry",
    "AP_N_PER_CHLA",
    "AP_P_PER_CHLA",
    "AP_C_PER_CHLA",
    "AB_N_PER_GD",
    "AB_P_PER_GD",
    "AB_C_PER_GD",
    "POM_C_TO_N",
    "POM_C_TO_P",
    "CBOD_O2_PER_MASS",
    "DOC_O2_PER_C",
    "total_n",
    "total_p",
    "total_c",
    "total_o2_equivalents",
    "total_alkalinity",
]
