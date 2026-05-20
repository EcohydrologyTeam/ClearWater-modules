"""K-2 — Salinity-aware CH4/H2S solubility & degassing (S4-4 gap closeout).

Per the salinity-first-class memory: S4-4 shipped with `C_sat == 0`
and no salinity term; K-2 closes the gap by multiplying the CH4/H2S
degassing flux by 1/Ks(T,S) where Ks is the Wiesenburg & Guinasso
(1979) salting-out factor for CH4 and the Hershey et al. (1988)
Setschenow factor for H2S. Both factors are exactly 1.0 at S=0
(the clean S=0 carve-out, same pattern as S4-2.5 DOX O2sat and
S4-2.5b N2/CO2 Henry).

See ``design/k2_ch4_h2s_salinity_research.md`` for source choices,
Tier-6 anchors, and the (degassing-enhancement) sign convention.
"""

from datetime import datetime, timedelta
import numpy as np
import pytest

from clearwater_modules_v3.processes.methane_sulfide import (
    MethaneSulfide,
    ch4_salinity_factor,
    h2s_salinity_factor,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm2_demo

TS = timedelta(minutes=5)
T = datetime(2026, 5, 19)


# --- S=0 carve-out (IEEE-exact) ------------------------------------------

def test_ch4_salinity_factor_is_one_at_salinity_zero():
    """exp(0)=1.0 exactly; S=0 is byte-identical to no-correction."""
    for tc in (5.0, 15.0, 20.0, 25.0, 30.0):
        assert ch4_salinity_factor(tc, salinity=0.0) == 1.0, tc


def test_h2s_salinity_factor_is_one_at_salinity_zero():
    assert h2s_salinity_factor(salinity=0.0) == 1.0


# --- Salting-out direction and magnitude ---------------------------------

def test_ch4_salting_out_decreases_with_salinity():
    """Wiesenburg & Guinasso 1979 — Ks_CH4 < 1 at S>0, monotonically
    decreasing in S over the brackish-to-seawater range."""
    tc = 20.0
    f0 = ch4_salinity_factor(tc, 0.0)
    f5 = ch4_salinity_factor(tc, 5.0)
    f18 = ch4_salinity_factor(tc, 18.0)
    f35 = ch4_salinity_factor(tc, 35.0)
    assert f0 == 1.0
    assert f5 < f0 and f18 < f5 and f35 < f18
    # Tier-6 anchor: ≈ 0.74 at T=25 °C, S=35 PSU (W&G 1979 Table III).
    f_anchor = ch4_salinity_factor(25.0, 35.0)
    assert 0.70 < float(f_anchor) < 0.78


def test_h2s_salting_out_decreases_with_salinity():
    """Hershey et al. 1988 — Setschenow form, < 1 at S>0, monotonic."""
    f0 = h2s_salinity_factor(0.0)
    f18 = h2s_salinity_factor(18.0)
    f35 = h2s_salinity_factor(35.0)
    assert f0 == 1.0
    assert f18 < f0 and f35 < f18
    # Tier-6 anchor: ≈ 0.94 at S=35 PSU (Hershey 1988 fig 2 trend).
    assert 0.92 < float(f35) < 0.96


# --- Wiring: salinity in registry propagates to MethaneSulfide.run ------

class _FakeRegistry:
    def __init__(self, data):
        self._d = dict(data)

    def __contains__(self, k):
        return k in self._d

    def get_at_time(self, name, time):
        return self._d[name]

    def set_at_time(self, name, time, value):
        self._d[name] = value


def _run_demo_ch4_after(salinity_value, n_steps=10):
    """Run build_nsm2_demo for ``n_steps`` at the given salinity and
    return the mean final CH4 across cells. Uses the real
    (xarray-backed) registry; the K-2 salting-out is the only
    salinity-sensitive piece in the CH4 budget for this configuration."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3, salinity=salinity_value)
    t = T
    for _ in range(n_steps):
        demo.step(t)
        t += TS
    return float(np.asarray(demo.registry.get("CH4")).mean())


def test_nsm2_demo_brackish_salinity_degasses_ch4_faster_than_freshwater():
    """Salting-out -> 1/Ks_CH4 > 1 at S>0 -> CH4 degassing flux
    enhanced -> LOWER final CH4 vs freshwater after the same number
    of steps, holding everything else fixed via build_nsm2_demo."""
    ch4_fresh = _run_demo_ch4_after(0.0)
    ch4_brackish = _run_demo_ch4_after(2.0)
    ch4_marine = _run_demo_ch4_after(35.0)
    # K-2 direction: more salinity -> more degassing -> less CH4.
    # Magnitudes are small with default kinetics + short horizon, but
    # the direction is robust and the ordering must be monotonic.
    assert ch4_brackish < ch4_fresh + 1e-12
    assert ch4_marine <= ch4_brackish + 1e-12
    assert ch4_marine < ch4_fresh


# --- End-to-end NSM2 demo with brackish salinity ------------------------

def test_nsm2_demo_brackish_salinity_runs_with_k2():
    """Lake-Pontchartrain-relevant integration smoke test: full NSM2
    demo with salinity=2 PSU steps end-to-end with the K-2 salinity-
    aware CH4/H2S degassing active; all flux/state variables remain
    finite (the brackish saltwater H2S pathway from J-3 + the K-2
    salting-out interact safely)."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3, salinity=2.0)
    for _ in range(10):
        demo.step(T)
    for sym in ("CH4", "HxS", "SOD", "JCH4", "JH2S"):
        if sym in demo.registry:
            arr = np.asarray(demo.registry.get(sym))
            assert np.all(np.isfinite(arr)), sym
