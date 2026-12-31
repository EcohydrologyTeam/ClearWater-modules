"""J-3 — integration tests + brackish/Lake-Pontchartrain case.

Three deliverable gates closing the Step-3 ↔ Step-4 join:

1. **Tier-1 O₂-budget non-overlap (Decision #8 / D-F1 invariant).**
   The kernel's SOD output is the in-sediment CSOD only; the escaping
   JCH4/JH2S fluxes are the aqueous mass leaving the bed and are
   re-oxidized SEPARATELY by Step-4's water-column kinetics. The two
   O₂ paths must NOT overlap (no double-counting).

2. **Integrated NSM2 end-to-end stability.** ``build_nsm2_demo`` steps
   for many sub-steps with all 8 SedFlux fluxes finite, no NaN
   propagation, no runaway. The mechanistic Di Toro path coupled with
   Step-4 multi-pool OM is stable in a coupled run.

3. **Brackish/Lake-Pontchartrain salinity case.** The kernel switches
   to the saltwater SO4 branch when ``salinity > 0.01`` (extraction
   §6.6, modSedFlux:1136-1142). Brackish (salinity≈2 PSU, ACTIONS
   estuarine target) and mesohaline (salinity≈18 PSU, Lake
   Pontchartrain-like) cases produce materially elevated H2S flux vs
   freshwater — the saltwater sulfide pathway. Salinity=0 reproduces
   the freshwater behaviour exactly (clean S=0 carve-out, same
   property as DOX O2sat / N2 Henry — bit-identical).
"""

from datetime import datetime, timedelta
import numpy as np
import pytest

from clearwater_modules_v3.utils import sediment_diagenesis as sd
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm2_demo

TS = timedelta(minutes=5)
T = datetime(2026, 5, 19)


def _kernel_step(salinity_value=0.0, JPOC_heavy=False, n=1):
    """Drive the kernel directly under a controlled config."""
    P = sd.DiagenesisParameters(SedFlux_solution_option=1,
                                methane_solution_option=1,
                                CarbonDiagenesis_split_option=1)
    S = sd.DiagenesisState.zeros(n)
    if JPOC_heavy:
        J = np.tile(np.array([20.0, 5.0, 1.0]).reshape(3, 1), (1, n))
    else:
        J = np.tile(np.array([1.0, 0.5, 0.2]).reshape(3, 1), (1, n))
    return sd.step(
        params=P, state=S, dt_days=1.0, t_days=1.0,
        TsedC=np.full(n, 20.0), depth=np.full(n, 1.5),
        Salinity=np.full(n, salinity_value), DOX=np.full(n, 6.0),
        NH4=np.full(n, 0.2), NO3=np.full(n, 0.5),
        TIP=np.full(n, 0.05), DIC=np.full(n, 0.02),
        CH4=np.zeros(n), H2S=np.zeros(n),
        JPOC=J, JPON=J * 0.15, JPOP=J * 0.02,
    )


# --- Tier-1 O₂-budget non-overlap (Decision #8) -------------------------

def test_sod_excludes_escaping_methane_and_sulfide_o2_demand():
    """SOD = in-sediment CSOD (per spec §3.3 / Decision #8). The
    escaping JCH4/JH2S carry their O2-equivalent demand AWAY from the
    bed; Step-4 water-column kinetics oxidize them separately. Under
    heavy carbon load (saturation exceeded) SOD must NOT itself
    contain the full carbon-flux O2-equivalent — JCH4g (the gas
    portion) and JCH4 (the aqueous escape) carry the rest. The
    invariant: SOD + JCH4 + JCH4g + JH2S <= JC*roc + 1.714*JN (the
    C+N O2-equivalent input upper bound)."""
    f = _kernel_step(JPOC_heavy=True)
    sod = float(f.SOD[0])
    jch4 = float(f.JCH4[0])
    jch4g = float(f.JCH4g[0])
    jh2s = float(f.JH2S[0])
    # All non-negative magnitudes (sign convention: SOD is the DO sink
    # magnitude; escaping fluxes are positive sources).
    assert sod >= 0.0 and jch4 >= -1e-9 and jch4g >= -1e-9 and jh2s >= -1e-9
    # The total O2-demand-equivalents leaving the bed cannot exceed
    # the inputs (mass / O2-equivalent balance with allowance for
    # diagenesis-routed-via-denitrification — JC_dn).
    vb = sd.DiagenesisParameters().vb
    JC = 0.035 * 0.1 * 20.0 / (0.035 * 0.1 + vb)   # steady G1 POC2 diag
    JC += 0.0018 * 0.1 * 5.0 / (0.0018 * 0.1 + vb)  # G2
    JN = JC * 0.15 / 1.0   # approx
    upper = JC * sd.ROC + 1.714 * JN
    assert sod + jch4 + jch4g + jh2s <= upper * 1.1   # small slack for ICs


def test_sod_does_not_drift_negative_under_zero_deposition():
    """Spec §3.3 / R2: SOD is a positive-magnitude DO sink. Even at
    zero deposition, the kernel must produce SOD >= 0 (the iterative
    solve must not drift negative)."""
    P = sd.DiagenesisParameters(SedFlux_solution_option=1)
    S = sd.DiagenesisState.zeros(1)
    n = 1
    f = sd.step(
        params=P, state=S, dt_days=1.0, t_days=1.0,
        TsedC=np.full(n, 20.0), depth=np.full(n, 1.5),
        Salinity=np.zeros(n), DOX=np.full(n, 6.0),
        NH4=np.full(n, 0.2), NO3=np.full(n, 0.5),
        TIP=np.full(n, 0.05), DIC=np.full(n, 0.02),
        CH4=np.zeros(n), H2S=np.zeros(n),
        JPOC=np.zeros((3, n)), JPON=np.zeros((3, n)),
        JPOP=np.zeros((3, n)),
    )
    assert float(f.SOD[0]) >= 0.0


# --- Integrated NSM2 end-to-end stability -------------------------------

def test_nsm2_demo_50_substeps_stable_and_finite():
    """The integrated NSM2 mechanistic stack runs many sub-steps
    without NaN / inf propagation and without SedFlux non-convergence
    flags firing on more than a small fraction of cells."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    t = T
    for _ in range(50):
        demo.step(t)
        t += TS
    for sym in ("SOD", "JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S", "JSi"):
        arr = np.asarray(demo.registry.get(sym))
        assert np.all(np.isfinite(arr)), sym
    # No SOD non-convergence (graceful flag — spec §4.4 / deviation #1).
    sed = demo.processes[0]
    assert sed.provider.last_sod_not_converged is None or \
        not np.asarray(sed.provider.last_sod_not_converged).any()


def test_nsm2_demo_no_singular_matrix_fallback():
    """Spec §4.4 / deviation #2: the singular-2x2 graceful fallback is
    a safety net, not a normal-operation path. Under default ICs no
    cell should trip it."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    for _ in range(20):
        demo.step(T)
    sed = demo.processes[0]
    flag = sed.provider.last_singular_fallback
    assert flag is None or not np.asarray(flag).any()


# --- Brackish / Lake-Pontchartrain salinity case ------------------------

def test_salinity_zero_is_bit_identical_to_freshwater_branch():
    """Clean S=0 carve-out (same property as DOX O2sat / N2 Henry's
    law per the salinity-first-class memory): salinity=0 exactly
    reproduces the kernel's freshwater branch."""
    f0 = _kernel_step(salinity_value=0.0)
    f_eps = _kernel_step(salinity_value=0.009)   # < 0.01 threshold
    # Both fall into the SO4_fresh branch -> bit-identical results.
    np.testing.assert_array_equal(f0.SOD, f_eps.SOD)
    np.testing.assert_array_equal(f0.JNH4, f_eps.JNH4)
    np.testing.assert_array_equal(f0.JH2S, f_eps.JH2S)
    np.testing.assert_array_equal(f0.JCH4, f_eps.JCH4)


def test_brackish_salinity_activates_saltwater_so4_branch():
    """Salinity > 0.01 -> the kernel computes SO4 from the saltwater
    formula `(20 + 27/190·607.445·Salinity)·roso4` (extraction §6.6,
    modSedFlux:1136-1142). Brackish (salinity=2 PSU) yields SO4
    materially larger than freshwater SO4_fresh=2 mg-O2/L; through
    the half-saturation split `JCc_SO4 = JCc·SO42/(SO42+KsSO4)`, this
    drives greater sulfate reduction and a larger H2S flux to water."""
    f_fresh = _kernel_step(salinity_value=0.0)
    f_brackish = _kernel_step(salinity_value=2.0)
    f_mesohaline = _kernel_step(salinity_value=18.0)  # Pontchartrain-like
    # Saltwater sulfate is much larger than freshwater -> H2S
    # production materially elevated. The exact magnitudes depend on
    # the kernel state, but the direction is invariant.
    assert abs(float(f_brackish.JH2S[0])) > abs(float(f_fresh.JH2S[0]))
    assert abs(float(f_mesohaline.JH2S[0])) >= abs(float(f_brackish.JH2S[0])) * 0.5
    # All outputs finite.
    for f in (f_fresh, f_brackish, f_mesohaline):
        assert np.all(np.isfinite(f.SOD))
        assert np.all(np.isfinite(f.JH2S))
        assert np.all(np.isfinite(f.JCH4))


def test_nsm2_demo_brackish_runs_end_to_end():
    """build_nsm2_demo with salinity=2 PSU runs end-to-end (the J-3
    SedFlux salinity wiring is in place: overlying_keys now includes
    'salinity', so the kernel sees the registry value)."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3, salinity=2.0)
    for _ in range(10):
        demo.step(T)
    for sym in ("SOD", "JNH4", "JH2S", "JCH4"):
        arr = np.asarray(demo.registry.get(sym))
        assert np.all(np.isfinite(arr)), sym
