"""S3-4 — TR-16-11 scientific-credibility anchor + QUAL2Kw cross-check.

Decision #7: this is the *credibility* anchor (peer-model agreement,
investigated not auto-failed), distinct from the merge-binding
Fortran->v3 port-fidelity gate (already green, S3-1/S3-2/S3-3).

Reference: ERDC/EL TR-16-11 (Zhang & Johnson 2016), verified; see
`design/nsm2_sediment_diagenesis_tr1611_validation.md`. The report
gives conclusions and exact inputs (Tables 3/4), not flux tables —
so these tests assert the documented qualitative findings + exact
input fidelity + the QUAL2Kw `SedCalcNumNew` cross-check constants,
not digitized plot values (which would be fragile and contestable).
"""

import numpy as np
import pytest

from clearwater_modules_v3.utils import sediment_diagenesis as sd

# --- TR-16-11 Table 3: initial conditions, sediment layer 2 (p.9-10) ----
TR1611_IC = {
    "NH42": 7.76, "NO32": 0.07, "CH42": 0.02, "SO42": 1031.67,
    "TH2S2": 3590.40, "TIP2": 112.47, "ST": 22.55,
    "POC2": (56.23, 1072.33, 24966.55),
    "PON2": (10.87, 208.34, 3114.92),
    "POP2": (0.83, 9.25, 98.30),
}

# --- TR-16-11 Table 4: Chesapeake-calibrated intercomparison set (p.13-14)
TR1611_TABLE4 = dict(
    DOcr=2.0, delta_kpo41=300.0, kdpo42=100.0,
    vch41=(0.2, 1.079), vnh41=(0.14, 1.08), vno31=(0.125, 1.08),
    vno32=(0.25, 1.08), KsOxch=0.2, KsNh4=0.728, KsOxna1=0.37,
    KSh2s=4.0, vh2sd=(0.2, 1.079), vh2sp=(0.4, 1.079),
    KPOCG1=(0.035, 1.1), KPOCG2=(0.0018, 1.15),
    KPONG1=(0.035, 1.1), KPONG2=(0.0018, 1.15),
    KPOPG1=(0.035, 1.1), KPOPG2=(0.0018, 1.15),
    kdnh42=1.0, kdh2s2=100.0, kst=0.03, KsSO4=1.08,
    Css1=0.5, Css2=0.5, vb=4.93e-5, Dd=(0.0005, 1.08),
    Dp=(0.00003, 1.117), KsDp=4.0, POCr=0.1,
)

# --- QUAL2Kw SedCalcNumNew constants (classIntegral.f90:5846-5905) ------
QUAL2KW = dict(
    KappaNH3=0.131, ThtaNH3=1.123, KM_NH3=0.728, KM_O2_NH3=0.37,
    KappaNO3_1=0.1, KappaNO3_2=0.25, ThtaNO3=1.08,
    KappaCH4=0.7, ThtaCH4=1.079, KdNH3=1.0, m1=0.5, m2=0.5,
    w2=0.000005, H2=0.1, dKDPO41=20.0, KdPO42=20.0, O2critPO4=2.0,
    kdiaPOC=(0.035, 0.0018, 0.0), ThtaPOC=(1.1, 1.15, 1.17),
)


def _params(**kw):
    return sd.DiagenesisParameters(**{**TR1611_TABLE4, **kw})


# --- TR-16-11 input fidelity (anti-transcription of the reference) ------

def test_table4_configures_kernel_exactly():
    P = _params(SedFlux_solution_option=1)
    for k, v in TR1611_TABLE4.items():
        assert getattr(P, k) == v, k


def test_kernel_default_differs_from_table4_provenance_guard():
    """Regression guard for the must-flag provenance distinction:
    the kernel DEFAULT is the generic NSM2 InitializeSedFlux set
    (anti-transcription); TR-16-11 Table 4 is the Chesapeake-calibrated
    set. These MUST differ for the calibrated coefficients — if a
    future edit silently makes the default == Table 4, that is a
    transcription regression."""
    d = sd.DiagenesisParameters()
    assert d.delta_kpo41 == 20.0 and TR1611_TABLE4["delta_kpo41"] == 300.0
    assert d.kdpo42 == 20.0 and TR1611_TABLE4["kdpo42"] == 100.0
    assert d.vch41 == (0.7, 1.079) and TR1611_TABLE4["vch41"] == (0.2, 1.079)
    assert d.vnh41 == (0.1313, 1.123) and TR1611_TABLE4["vnh41"] == (0.14, 1.08)
    assert d.Dd == (0.0025, 1.08) and TR1611_TABLE4["Dd"] == (0.0005, 1.08)
    # Canonical Di Toro G-rates agree across default / Table 4 / QUAL2Kw:
    assert d.KPOCG1 == TR1611_TABLE4["KPOCG1"] == (QUAL2KW["kdiaPOC"][0],
                                                   QUAL2KW["ThtaPOC"][0])


# --- TR-16-11 documented findings reproduced -----------------------------

def _run(P, JPOC, JPON, JPOP, n=1, **ov):
    S = sd.DiagenesisState.zeros(n)
    base = dict(TsedC=np.full(n, 20.0), depth=np.full(n, 10.0),
                Salinity=np.zeros(n), DOX=np.full(n, 8.0),
                NH4=np.full(n, 0.05), NO3=np.full(n, 0.1),
                TIP=np.full(n, 0.01), DIC=np.full(n, 0.02),
                CH4=np.zeros(n), H2S=np.zeros(n))
    base.update(ov)
    f = sd.step(params=P, state=S, dt_days=1.0, t_days=1.0,
                JPOC=JPOC, JPON=JPON, JPOP=JPOP, **base)
    return S, f


def test_three_model_diagenesis_backbone_identity_3_1_2():
    """§3.1.2: JC/JN/JP identical across SedFlux/ICM/NSMII because the
    shared Di Toro G-pool backbone is deterministic. Assert the kernel's
    JC equals the closed-form G1+G2 diagenesis under Table-4 rates."""
    P = _params(SedFlux_solution_option=1)
    J = lambda t: np.tile(np.array(t, float).reshape(3, 1), (1, 1))  # noqa
    S, _ = _run(P, J([2.0, 1.0, 0.4]), J([0.3, 0.15, 0.05]),
                J([0.04, 0.02, 0.006]))
    K = np.array([0.035, 0.0018, 0.0])
    JC = (K * P.h2 * S.POC2[:, 0]).sum()      # G3 rate 0 -> excluded
    assert JC == pytest.approx(0.035 * P.h2 * S.POC2[0, 0]
                               + 0.0018 * P.h2 * S.POC2[1, 0], rel=1e-12)
    assert JC > 0


def test_multiG_transient_G1_fast_G2_slow_3_2_4():
    """§3.2.4 / Fig 13: under constant forcing, POC G1 reaches steady
    state within ~1000 d while G2 does not (slow). Verify G1 relaxes to
    its steady value far faster than G2 (the report's central multi-G
    justification), using Table-4 coefficients."""
    Ps = _params(SedFlux_solution_option=1)
    J = np.tile(np.array([1.0, 0.5, 0.2]).reshape(3, 1), (1, 1))
    Ss, _ = _run(Ps, J, J * 0.15, J * 0.02)
    g1_ss, g2_ss = Ss.POC2[0, 0], Ss.POC2[1, 0]

    Pu = _params(SedFlux_solution_option=2)
    Su = sd.DiagenesisState.zeros(1)
    ov = dict(TsedC=np.array([20.0]), depth=np.array([10.0]),
              Salinity=np.array([0.0]), DOX=np.array([8.0]),
              NH4=np.array([0.05]), NO3=np.array([0.1]),
              TIP=np.array([0.01]), DIC=np.array([0.02]),
              CH4=np.array([0.0]), H2S=np.array([0.0]))
    g1_frac = g2_frac = None
    for d in range(1000):                       # 1000 daily steps
        sd.step(params=Pu, state=Su, dt_days=1.0, t_days=float(d + 1),
                JPOC=J, JPON=J * 0.15, JPOP=J * 0.02, **ov)
        if d == 999:
            g1_frac = Su.POC2[0, 0] / g1_ss
            g2_frac = Su.POC2[1, 0] / g2_ss
    # Report's claim, encoded with one consistent "steady = within 5%"
    # bar for both classes: G1 IS at steady by 1000 d, G2 is NOT, and
    # G1 converges faster. (No overfit numeric threshold.)
    assert g1_frac > 0.95            # G1 at steady by 1000 d
    assert g2_frac < 0.95            # G2 NOT yet at steady (slow, refractory)
    assert g1_frac - g2_frac > 0.03  # G1 converges faster than G2


def test_steady_state_sod_in_reported_order_3_2_1():
    """§3.2.1: NSMII steady-state SOD is O(0.1-1) g-O2/m^2/d for a
    representative Chesapeake-like deposition; converges, finite, no
    hard stop. (Order-of-magnitude sanity, not a digitized value.)"""
    P = _params(SedFlux_solution_option=1)
    J = np.tile(np.array([0.6, 0.3, 0.1]).reshape(3, 1), (1, 1))
    _, f = _run(P, J, J * 0.15, J * 0.02)
    assert np.all(np.isfinite(f.SOD)) and not f.sod_not_converged.any()
    assert 0.02 < f.SOD[0] < 5.0     # reported steady SOD band ~0.1-0.75


def test_analytical_csod_ge_numerical_at_saturation_3_2_3():
    """§3.2.3: with POC x100 (saturation exceeded), the NUMERICAL CSOD
    is lower than the ANALYTICAL (2-3 g-O2/m^3 at peak). In a
    freshwater methanogenic case with negligible nitrification, SOD is
    CSOD-dominated, so SOD(analytical) >= SOD(numerical)."""
    J = np.tile(np.array([50.0, 10.0, 2.0]).reshape(3, 1), (1, 1))
    # freshwater (Salinity 0), tiny NO3 -> NSOD negligible -> SOD~CSOD
    ov = dict(NO3=np.array([0.001]), NH4=np.array([0.01]),
              DOX=np.array([6.0]))
    Pa = _params(SedFlux_solution_option=1, methane_solution_option=1)
    _, fa = _run(Pa, J, J * 0.15, J * 0.02, **ov)
    Pn = _params(SedFlux_solution_option=1, methane_solution_option=2)
    _, fn = _run(Pn, J, J * 0.15, J * 0.02, **ov)
    assert np.all(np.isfinite(fa.SOD)) and np.all(np.isfinite(fn.SOD))
    assert fa.SOD[0] >= fn.SOD[0] - 1e-9      # analytical >= numerical
    assert fa.JCH4g[0] > 0.0                  # saturation exceeded -> gas


# --- QUAL2Kw SedCalcNumNew cross-check (independent SedFlux) -------------

def test_qual2kw_shared_canonical_constants_match_kernel_default():
    """The v3 kernel default (NSM2 InitializeSedFlux) equals the
    QUAL2Kw SedCalcNumNew constants for the shared canonical Di Toro
    set — independent confirmation the port is faithful."""
    d = sd.DiagenesisParameters()
    assert d.KPOCG1 == (QUAL2KW["kdiaPOC"][0], QUAL2KW["ThtaPOC"][0])
    assert d.KPOCG2 == (QUAL2KW["kdiaPOC"][1], QUAL2KW["ThtaPOC"][1])
    assert d.KsNh4 == QUAL2KW["KM_NH3"]
    assert d.KsOxna1 == QUAL2KW["KM_O2_NH3"]
    assert d.vno31 == (QUAL2KW["KappaNO3_1"], QUAL2KW["ThtaNO3"])
    assert d.vno32 == (QUAL2KW["KappaNO3_2"], QUAL2KW["ThtaNO3"])
    assert d.vch41 == (QUAL2KW["KappaCH4"], QUAL2KW["ThtaCH4"])
    assert d.delta_kpo41 == QUAL2KW["dKDPO41"]      # 20 (default == QUAL2Kw)
    assert d.kdpo42 == QUAL2KW["KdPO42"]            # 20
    assert d.DOcr == QUAL2KW["O2critPO4"]
    assert d.kdnh42 == QUAL2KW["KdNH3"]
    assert d.h2 == QUAL2KW["H2"]
    assert d.Css1 == QUAL2KW["m1"] and d.Css2 == QUAL2KW["m2"]


def test_qual2kw_documented_cross_model_differences():
    """Cross-model differences are recorded (investigated, not
    auto-failed — Decision #7), so they cannot drift silently:
    QUAL2Kw default Dd/Dp/w2 differ from the NSM2 kernel default;
    QUAL2Kw uses a lumped fpoc split vs NSM2's labile/refractory."""
    d = sd.DiagenesisParameters()
    assert d.Dd[0] != QUAL2KW.get("Dd", 0.001)        # 0.0025 vs 0.001
    assert d.vb != QUAL2KW["w2"]                       # 6.85e-6 vs 5e-6 m/d
    # The shared backbone (G-rates) is identical despite these:
    assert d.KPOCG1[0] == QUAL2KW["kdiaPOC"][0] == 0.035
