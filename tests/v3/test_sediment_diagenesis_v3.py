"""S3-1 verification of the Di Toro two-layer multi-G kernel.

Deliverable gates (spec §8): analytical methane-at-saturation +
closed-system C/N/P conservation; plus steady<->unsteady consistency,
constant-fidelity vs the Fortran extraction (anti-transcription guard),
and graceful-failure (the two Fortran ``stop``s replaced — extraction
§9). Exercised in isolation; the provider is unwired (Tier-2 parity
unaffected, asserted separately).
"""

from datetime import timedelta

import numpy as np
import pytest

from clearwater_modules_v3.utils import sediment_diagenesis as sd
from clearwater_modules_v3.processes.sediment_flux import DiToroProvider

N = 4


def _J(triplet, n=N):
    return np.tile(np.asarray(triplet, float).reshape(3, 1), (1, n))


def _run(opt=1, msol=1, split=1, n=N, **over):
    P = sd.DiagenesisParameters(
        SedFlux_solution_option=opt, methane_solution_option=msol,
        CarbonDiagenesis_split_option=split)
    S = sd.DiagenesisState.zeros(n)
    base = dict(TsedC=np.full(n, 20.0), depth=np.full(n, 1.5),
                Salinity=np.zeros(n), DOX=np.full(n, 6.0),
                NH4=np.full(n, 0.2), NO3=np.full(n, 0.5),
                TIP=np.full(n, 0.05), DIC=np.full(n, 0.02),
                CH4=np.zeros(n), H2S=np.zeros(n),
                JPOC=_J([1.0, 0.5, 0.2], n), JPON=_J([0.15, 0.07, 0.03], n),
                JPOP=_J([0.02, 0.01, 0.004], n))
    base.update(over)
    f = sd.step(params=P, state=S, dt_days=1.0, t_days=1.0, **base)
    return P, S, f


# --- Anti-transcription constant fidelity (extraction §1/§2) -------------

def test_stoichiometric_constants_match_fortran_expressions():
    assert sd.RONDN == 32.0 / 12.0 * 10.0 / 8.0 * 12.0 / 14.0
    assert sd.RCDN == 5.0 * 12.0 / (4.0 * 14.0)
    assert sd.ROC == 32.0 / 12.0
    assert sd.RON == 2.0 * 32.0 / 14.0
    assert sd.ROSO4 == 2.0 * 32.0 / 98.0
    assert sd.TEMPBEN == 10.0


def test_canonical_parameter_defaults_match_extraction():
    P = sd.DiagenesisParameters()
    assert P.h2 == 0.1 and P.focm2 == 0.4
    # m/d: 0.0025 m/yr / 365 (modSedFlux.f90:688)
    assert P.vb == 0.0025 / 365.0
    assert P.KPOCG1 == (0.035, 1.1) and P.KPOCG2 == (0.0018, 1.15)
    assert P.vnh41 == (0.1313, 1.123) and P.vch41 == (0.7, 1.079)
    assert P.FLPOC1 == 0.8 and P.FRPOC1 == 0.15 and P.FRPOC2 == 0.35
    assert P.FAP1 == 0.6 and P.FAP2 == 0.2
    assert P.kdpo42 == 20.0 and P.delta_kpo41 == 20.0 and P.DOcr == 2.0
    assert (P.SedFlux_solution_option, P.methane_solution_option,
            P.CarbonDiagenesis_split_option) == (1, 1, 1)


def test_temp_correction_forms_standard_vs_sqrt():
    # standard at 20degC == rc20; velocity sqrt-form at 20degC == rc20
    assert sd._tc_standard((0.035, 1.1), np.array([20.0]))[0] == pytest.approx(0.035)
    assert sd._tc_velocity((0.1313, 1.123), np.array([20.0]))[0] == pytest.approx(0.1313)
    # the /2 exponent: velocity at 30degC = rc20*theta**5, not theta**10
    assert sd._tc_velocity((0.1, 1.08), np.array([30.0]))[0] == pytest.approx(
        0.1 * 1.08 ** 5.0)


# --- Closed-system conservation: deposition = diagenesis + burial (R8) ---

def test_steady_state_per_class_mass_balance_C_N_P():
    """Steady state (opt 1): for every G-class, JPO* exactly equals
    diagenesis + burial (extraction §5: POC2=JPO*/(K*h2+vb) =>
    K*h2*POC2 + vb*POC2 == JPO*). Burial is the accounted sink (R8)."""
    P, S, _ = _run(opt=1)
    T = np.full(N, 20.0)
    for pool, J in ((S.POC2, _J([1.0, 0.5, 0.2])),
                    (S.PON2, _J([0.15, 0.07, 0.03])),
                    (S.POP2, _J([0.02, 0.01, 0.004]))):
        K = np.stack([sd._tc_standard((0.035, 1.1), T),
                      sd._tc_standard((0.0018, 1.15), T), np.zeros(N)])
        diag = K * P.h2 * pool
        burial = P.vb * pool
        np.testing.assert_allclose(diag + burial, J, rtol=1e-12, atol=1e-12)


def test_g3_is_inert_pure_burial():
    """G3 has zero diagenesis rate (extraction §3): all G3 deposition
    leaves only by burial; JC/JN/JP exclude G3."""
    P, S, _ = _run(opt=1)
    # KPOC_tc[2]=0 -> POC2[2] = JPOC3/vb ; diagenesis G3 == 0
    np.testing.assert_allclose(S.POC2[2], 0.2 / P.vb, rtol=1e-12)


# --- Analytical methane at saturation (spec §8 gate; extraction §6) ------

def test_methane_csodmax_is_saturation_capped():
    """CSODmax = min(sqrt(2*KL12*CH4s*JCc_CH4), JCc_CH4). Under heavy
    carbon load the sqrt (saturation) branch binds and the excess is
    vented as JCH4g gas, with JCH4 (escaping aqueous) >= 0."""
    # heavy labile-C deposition drives JCc_CH4 large -> saturation branch
    _, _, f = _run(opt=1, msol=1, JPOC=_J([50.0, 10.0, 2.0]))
    assert np.all(np.isfinite(f.JCH4)) and np.all(f.JCH4 >= -1e-9)
    assert np.all(f.JCH4g > 0.0)            # excess methane vented (gas)
    # SOD finite and positive, solver converged
    assert np.all(f.SOD > 0) and not f.sod_not_converged.any()


def test_methane_analytical_vs_numerical_agree_away_from_saturation():
    """Light carbon load (no saturation): analytical (opt 1) and
    numerical (opt 2) methane solutions agree closely (TR-16-11
    internal consistency)."""
    _, _, fa = _run(opt=1, msol=1, JPOC=_J([0.3, 0.15, 0.05]))
    _, _, fn = _run(opt=1, msol=2, JPOC=_J([0.3, 0.15, 0.05]))
    np.testing.assert_allclose(fa.SOD, fn.SOD, rtol=0.05)


# --- Steady <-> unsteady consistency (TR-16-11) -------------------------

def test_unsteady_relaxes_to_steady_under_constant_forcing():
    """Opt 2 (operator-split transient, Decision #2) integrated to
    quasi-equilibrium under constant forcing approaches the opt-1
    algebraic steady state."""
    P1, S1, f1 = _run(opt=1)
    P2 = sd.DiagenesisParameters(SedFlux_solution_option=2)
    S2 = sd.DiagenesisState.zeros(N)
    over = dict(TsedC=np.full(N, 20.0), depth=np.full(N, 1.5),
                Salinity=np.zeros(N), DOX=np.full(N, 6.0),
                NH4=np.full(N, 0.2), NO3=np.full(N, 0.5),
                TIP=np.full(N, 0.05), DIC=np.full(N, 0.02),
                CH4=np.zeros(N), H2S=np.zeros(N),
                JPOC=_J([1.0, 0.5, 0.2]), JPON=_J([0.15, 0.07, 0.03]),
                JPOP=_J([0.02, 0.01, 0.004]))
    f2 = None
    for _ in range(4000):  # large dt, many steps -> quasi-equilibrium
        f2 = sd.step(params=P2, state=S2, dt_days=50.0, t_days=1.0, **over)
    np.testing.assert_allclose(S2.POC2, S1.POC2, rtol=2e-2)
    np.testing.assert_allclose(f2.SOD, f1.SOD, rtol=5e-2)


# --- Graceful failure: no Fortran `stop` (extraction §9) ----------------

def test_singular_matrix_falls_back_not_raises():
    """Deviation #2: a singular 2x2 returns a flagged fallback, never
    aborts."""
    a = np.array([1.0, 1.0]); b = np.array([2.0, 2.0])
    x1, x2, sing = sd._matrix_solution(a, a, b, a, a, b)  # det == 0
    assert sing.all()
    assert np.all(x1 == 0.0) and np.all(x2 == 0.0)


def test_zero_deposition_is_finite_and_converges():
    """Degenerate (zero carbon) input: finite fluxes, no raise, no
    hard stop (deviation #1)."""
    _, _, f = _run(opt=1, JPOC=_J([0.0, 0.0, 0.0]),
                   JPON=_J([0.0, 0.0, 0.0]), JPOP=_J([0.0, 0.0, 0.0]))
    for v in (f.SOD, f.JNH4, f.JNO3, f.JDIP, f.JDIC, f.JCH4, f.JH2S):
        assert np.all(np.isfinite(v))


def test_oxic_p_trap_direction():
    """Oxic-P trap (extraction §7, Decision #5): high DO (>DOcr)
    enhances aerobic-P sorption -> bed retains P (JDIP <= ~0); anoxic
    releases more P than oxic."""
    _, _, fox = _run(DOX=np.full(N, 8.0))
    _, _, fan = _run(DOX=np.full(N, 0.2))
    assert np.all(fan.JDIP > fox.JDIP)


# --- POM2 derived diagnostic (Decision #1; extraction §8) ---------------

def test_pom2_diagnostic_formula():
    P, S, _ = _run(opt=1)
    np.testing.assert_allclose(
        sd.pom2_diagnostic(S, P.focm2), S.POC2.sum(axis=0) / P.focm2,
        rtol=1e-12)


# --- Provider integration + hotstart roundtrip --------------------------

def test_provider_hotstart_roundtrip_preserves_state():
    p = DiToroProvider()
    dep = {"JPOC": _J([1.0, 0.5, 0.2]), "JPON": _J([0.15, 0.07, 0.03]),
           "JPOP": _J([0.02, 0.01, 0.004])}
    ov = dict(do=6.0, nh4=0.2, no3=0.5, dip=0.05, dic=0.02, ch4=0.0, h2s=0.0)
    p.compute(overlying=ov, water_temperature=20.0, depth=1.5,
              deposition=dep, time_step=timedelta(minutes=5))
    attrs = p.state_attrs()
    p2 = DiToroProvider()
    p2.from_hotstart(attrs)
    np.testing.assert_allclose(p2._state.POC2, p._state.POC2, rtol=1e-12)
    np.testing.assert_allclose(p2._state.SOD, p._state.SOD, rtol=1e-12)


def test_provider_unknown_param_rejected():
    with pytest.raises(ValueError, match="unknown parameter"):
        DiToroProvider(not_a_real_param=1.0)
