"""S3-2 — transient G-pool solver: MMS, sub-cycle, conservation.

Deliverable gates (spec §7.2/§8): a method-of-manufactured-solutions
test for the unsteady (operator-split transient) G-pool integrator,
the discrete transient mass-conservation identity, the reserved
Decision-#2 ``n_sed_substep`` sub-cycle (exactness + no-op), and a
strengthened steady<->unsteady consistency check.

The transient mechanism itself shipped in S3-1 (the ``opt==2``
backward-Euler G-pool update over ``dt_days``); S3-2 verifies it.
"""

import numpy as np
import pytest

from clearwater_modules_v3.utils import sediment_diagenesis as sd

N = 1
TS20 = 20.0  # KPOCG1 std-Arrhenius at 20degC == rc20 == 0.035 exactly


def _params(**kw):
    return sd.DiagenesisParameters(SedFlux_solution_option=2, **kw)


def _const_over(n=N):
    """Forcing other than the manufactured JPOC[0] (irrelevant to the
    G1 POC2 recurrence, which is self-contained)."""
    return dict(TsedC=np.full(n, TS20), depth=np.full(n, 1.5),
                Salinity=np.zeros(n), DOX=np.full(n, 6.0),
                NH4=np.full(n, 0.2), NO3=np.full(n, 0.5),
                TIP=np.full(n, 0.05), DIC=np.full(n, 0.02),
                CH4=np.zeros(n), H2S=np.zeros(n))


def _a_C1(P):
    """Continuous G1-POC decay coeff a = K*h2 + vb (extraction §5).
    At 20degC KPOCG1_tc == 0.035 exactly."""
    return P.KPOCG1[0] * P.h2 + P.vb


# --- MMS: first-order backward-Euler convergence ------------------------

def _mms_final_error(P, n_steps, T=120.0):
    """Drive the real kernel (opt 2) with the manufactured forcing for
    y*(t)=p0+p1 sin(w t) on the G1-POC ODE h2 y' = JPOC - a y, and
    return |POC2_G1(T) - y*(T)|. Backward Euler uses new-time forcing."""
    p0, p1, w = 5.0, 2.0, 2.0 * np.pi / T
    a = _a_C1(P)
    dt = T / n_steps
    S = sd.DiagenesisState.zeros(N)
    S.POC2[0, :] = p0                     # y(0) = y*(0)
    over = _const_over()
    for k in range(n_steps):
        t1 = (k + 1) * dt                  # new time level
        ystar = p0 + p1 * np.sin(w * t1)
        dystar = p1 * w * np.cos(w * t1)
        Jc1 = P.h2 * dystar + a * ystar    # manufactured forcing
        JPOC = np.array([[Jc1], [0.4], [0.1]])
        sd.step(params=P, state=S, dt_days=dt, t_days=t1, JPOC=JPOC,
                JPON=np.array([[0.1], [0.05], [0.02]]),
                JPOP=np.array([[0.01], [0.005], [0.002]]), **over)
    ystar_T = p0 + p1 * np.sin(w * T)
    return abs(float(S.POC2[0, 0]) - ystar_T)


def test_mms_transient_gpool_is_first_order():
    """Error must fall ~linearly with dt (backward Euler is O(dt));
    halving dt roughly halves the error -> observed order ~1."""
    P = _params()
    e1 = _mms_final_error(P, 60)
    e2 = _mms_final_error(P, 120)
    e3 = _mms_final_error(P, 240)
    order12 = np.log(e1 / e2) / np.log(2.0)
    order23 = np.log(e2 / e3) / np.log(2.0)
    assert 0.8 < order12 < 1.25, (e1, e2, order12)
    assert 0.8 < order23 < 1.25, (e2, e3, order23)
    assert e3 < e2 < e1                       # monotone refinement


# --- n_sed_substep: exactness + no-op (Decision #2) ---------------------

def test_n_sed_substep_1_is_bit_identical_single_backward_euler():
    """n_sed_substep=1 reproduces the closed-form single backward-Euler
    step exactly (refactor is a no-op vs S3-1; Tier-2 safe)."""
    P = _params(n_sed_substep=1)
    S = sd.DiagenesisState.zeros(N)
    S.POC2[0, :] = 3.0
    Jc = 0.7
    sd.step(params=P, state=S, dt_days=2.0, t_days=1.0,
            JPOC=np.array([[Jc], [0.4], [0.1]]),
            JPON=np.array([[0.1], [0.05], [0.02]]),
            JPOP=np.array([[0.01], [0.005], [0.002]]), **_const_over())
    a = _a_C1(P)
    expect = (Jc + 3.0 * P.h2 / 2.0) / (P.h2 / 2.0 + a)
    assert float(S.POC2[0, 0]) == pytest.approx(expect, rel=1e-13)


def test_n_sed_substep_k_equals_k_steps_of_dt_over_k():
    """One step of dt with n_sed_substep=K equals K successive
    single-substep steps of dt/K (same constant forcing). Proves the
    reserved sub-cycle is a correct internal refinement of the G-pools."""
    Jc = 0.7
    JPOC = np.array([[Jc], [0.4], [0.1]])
    JPON = np.array([[0.1], [0.05], [0.02]])
    JPOP = np.array([[0.01], [0.005], [0.002]])
    K, dt = 8, 4.0

    Pa = _params(n_sed_substep=K)
    Sa = sd.DiagenesisState.zeros(N)
    Sa.POC2[0, :] = 3.0
    sd.step(params=Pa, state=Sa, dt_days=dt, t_days=1.0,
            JPOC=JPOC, JPON=JPON, JPOP=JPOP, **_const_over())

    Pb = _params(n_sed_substep=1)
    Sb = sd.DiagenesisState.zeros(N)
    Sb.POC2[0, :] = 3.0
    for _ in range(K):
        sd.step(params=Pb, state=Sb, dt_days=dt / K, t_days=1.0,
                JPOC=JPOC, JPON=JPON, JPOP=JPOP, **_const_over())
    # G-pool sub-system only (what n_sed_substep governs).
    np.testing.assert_allclose(Sa.POC2, Sb.POC2, rtol=1e-12)
    np.testing.assert_allclose(Sa.PON2, Sb.PON2, rtol=1e-12)
    np.testing.assert_allclose(Sa.POP2, Sb.POP2, rtol=1e-12)


# --- Discrete transient mass conservation (R8, transient mode) ----------

def test_unsteady_discrete_backward_euler_balance_per_class():
    """After one opt-2 step: h2*(POC2_new - POC2_old) ==
    dt*(JPOC - (K*h2+vb)*POC2_new) per G-class, exact to round-off.
    Burial (vb) is the accounted sink (R8) in transient mode."""
    P = _params(n_sed_substep=1)
    S = sd.DiagenesisState.zeros(N)
    S.POC2[:, :] = np.array([[4.0], [3.0], [2.0]])
    old = S.POC2.copy()
    dt = 1.5
    JPOC = np.array([[0.8], [0.3], [0.1]])
    sd.step(params=P, state=S, dt_days=dt, t_days=1.0, JPOC=JPOC,
            JPON=np.array([[0.1], [0.05], [0.02]]),
            JPOP=np.array([[0.01], [0.005], [0.002]]), **_const_over())
    K = np.array([P.KPOCG1[0], P.KPOCG2[0], 0.0]).reshape(3, 1)
    lhs = P.h2 * (S.POC2 - old)
    rhs = dt * (JPOC - (K * P.h2 + P.vb) * S.POC2)
    np.testing.assert_allclose(lhs, rhs, rtol=1e-12, atol=1e-14)


# --- Strengthened steady <-> unsteady consistency -----------------------

def test_unsteady_relaxes_to_steady_pools_and_solute_fluxes():
    """Constant forcing, opt-2 integrated to quasi-equilibrium ->
    opt-1 steady state, now across POC2/PON2/POP2 AND a solute flux
    (JNH4), not just POC2/SOD (extends the S3-1 check)."""
    n = 1
    over = _const_over(n)
    JPOC = np.array([[1.0], [0.5], [0.2]])
    JPON = np.array([[0.15], [0.07], [0.03]])
    JPOP = np.array([[0.02], [0.01], [0.004]])

    Ps = sd.DiagenesisParameters(SedFlux_solution_option=1)
    Ss = sd.DiagenesisState.zeros(n)
    fs = sd.step(params=Ps, state=Ss, dt_days=1.0, t_days=1.0,
                 JPOC=JPOC, JPON=JPON, JPOP=JPOP, **over)

    Pu = sd.DiagenesisParameters(SedFlux_solution_option=2)
    Su = sd.DiagenesisState.zeros(n)
    fu = None
    for _ in range(4000):
        fu = sd.step(params=Pu, state=Su, dt_days=50.0, t_days=1.0,
                     JPOC=JPOC, JPON=JPON, JPOP=JPOP, **over)
    np.testing.assert_allclose(Su.POC2, Ss.POC2, rtol=2e-2)
    np.testing.assert_allclose(Su.PON2, Ss.PON2, rtol=2e-2)
    np.testing.assert_allclose(Su.POP2, Ss.POP2, rtol=2e-2)
    np.testing.assert_allclose(fu.JNH4, fs.JNH4, rtol=5e-2)
    np.testing.assert_allclose(fu.SOD, fs.SOD, rtol=5e-2)
