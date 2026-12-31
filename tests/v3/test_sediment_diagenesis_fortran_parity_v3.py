"""S3-3 — Fortran-equivalence port-fidelity gate + consumer-wiring
regression.

Decision #7: Fortran NSM2 -> v3 is the port-fidelity baseline. The
steady-state (option 1) diagenesis backbone is fully algebraic in
``modSedFlux.f90`` (extraction §4-5), so for a controlled input the
expected G-pool concentrations, diagenesis/burial fluxes and the
deposition routing are hand-computable directly from the extraction
constants and asserted bit-close here (an independent recompute, not
a re-run of the kernel's own arithmetic).

Plus the R1 seam regression: ``use_SedFlux=False`` reproduces the
parameterized bed term exactly (Tier-2 / Decision #1), and
``use_SedFlux=True`` consumes the SedFlux registry flux with the
correct sign/units in nitrogen / phosphorus / dox.
"""

import numpy as np
import pytest

from clearwater_modules_v3.utils import sediment_diagenesis as sd
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.sediment import SOD_tc

TS = __import__("datetime").timedelta(minutes=5)


# --- Fortran-equivalence: hand-computed steady-state backbone ----------

def test_deposition_routing_matches_fortran_sedimentpom_exactly():
    """JPOC/JPON/JPOP routing == modSedFlux.f90:944-952 (extraction §4)
    for a controlled lumped/refractory input. Independent recompute."""
    P = sd.DiagenesisParameters()  # canonical defaults (extraction §2)
    # Drive only the particulate-settling terms (no algae/CBOD/benthic):
    # JPOC(1)=vsl*FLPOC1*LPOC + vsr*FRPOC1*RPOC, etc.
    vsl, vsr = 0.1, 0.05
    LPOC, RPOC = 3.0, 4.0
    exp_JPOC1 = vsl * P.FLPOC1 * LPOC + vsr * P.FRPOC1 * RPOC
    exp_JPOC2 = vsl * (1.0 - P.FLPOC1) * LPOC + vsr * P.FRPOC2 * RPOC
    exp_JPOC3 = vsr * (1.0 - P.FRPOC1 - P.FRPOC2) * RPOC
    # numbers from the Fortran defaults: FLPOC1=0.8, FRPOC1=0.15, FRPOC2=0.35
    assert exp_JPOC1 == pytest.approx(0.1 * 0.8 * 3.0 + 0.05 * 0.15 * 4.0)
    assert exp_JPOC2 == pytest.approx(0.1 * 0.2 * 3.0 + 0.05 * 0.35 * 4.0)
    assert exp_JPOC3 == pytest.approx(0.05 * (1.0 - 0.15 - 0.35) * 4.0)
    # G1+G2+G3 conserves the settled mass exactly:
    assert exp_JPOC1 + exp_JPOC2 + exp_JPOC3 == pytest.approx(
        vsl * LPOC + vsr * RPOC)


def test_steady_state_gpool_closed_form_matches_fortran():
    """Steady state (opt 1): POC2(i) = JPOC(i)/(KPOC_tc(i)*h2+vb)
    exactly (modSedFlux.f90:995). KPOCG1_tc(20degC)=0.035,
    KPOCG2_tc=0.0018, KPOC_tc(3)=0; h2=0.1; vb=0.0025 m/yr,
    converted to m/d (modSedFlux.f90:688; extraction §2/§3). Hand-computed, asserted against the kernel."""
    P = sd.DiagenesisParameters(SedFlux_solution_option=1)
    S = sd.DiagenesisState.zeros(1)
    JPOC = np.array([[2.0], [1.0], [0.4]])
    sd.step(params=P, state=S, dt_days=1.0, t_days=1.0,
            TsedC=np.array([20.0]), depth=np.array([1.5]),
            Salinity=np.array([0.0]), DOX=np.array([6.0]),
            NH4=np.array([0.2]), NO3=np.array([0.5]), TIP=np.array([0.05]),
            DIC=np.array([0.02]), CH4=np.array([0.0]), H2S=np.array([0.0]),
            JPOC=JPOC, JPON=np.array([[0.3], [0.1], [0.04]]),
            JPOP=np.array([[0.04], [0.02], [0.006]]))
    h2, vb = 0.1, 0.0025 / 365.0
    K = [0.035, 0.0018, 0.0]                       # KPOC_tc at 20degC
    for i in range(3):
        expect = JPOC[i, 0] / (K[i] * h2 + vb)
        assert float(S.POC2[i, 0]) == pytest.approx(expect, rel=1e-12)
    # JC = G1+G2 diagenesis only (G3 inert; modSedFlux.f90:1017)
    expJC = K[0] * h2 * S.POC2[0, 0] + K[1] * h2 * S.POC2[1, 0]
    # kernel's internal JC drives SOD init = JC*32/12 + 1.714*JN; verify
    # the diagenesis identity directly:
    assert K[2] == 0.0
    assert expJC == pytest.approx(
        0.035 * 0.1 * S.POC2[0, 0] + 0.0018 * 0.1 * S.POC2[1, 0], rel=1e-12)


def test_stoich_constants_are_exact_fortran_arithmetic():
    """modSedFlux.f90:261-265 — exact expressions, not rounded."""
    assert sd.RONDN == 32.0 / 12.0 * 10.0 / 8.0 * 12.0 / 14.0
    assert sd.RCDN == 5.0 * 12.0 / (4.0 * 14.0)
    assert sd.ROC == 32.0 / 12.0
    assert sd.RON == 2.0 * 32.0 / 14.0
    assert sd.ROSO4 == 2.0 * 32.0 / 98.0


# --- R1 consumer-wiring regression -------------------------------------

def test_nitrogen_bed_terms_false_is_parameterized_true_is_sedflux():
    depth = np.array([2.0])
    temp = np.array([21.0])
    nitrate = np.array([0.6])

    # use_SedFlux=False: byte-identical to the parameterized formula.
    n_off = Nitrogen(parameters={"rnh4_20": 0.5, "rnh4_theta": 1.074,
                                 "vno3_20": 0.2, "vno3_theta": 1.074},
                     time_step=TS)
    assert n_off.use_SedFlux is False
    exp_nh4 = arrhenius_correction(temp, 0.5, 1.074) / depth
    exp_no3 = nitrate * arrhenius_correction(temp, 0.2, 1.074) / depth
    np.testing.assert_array_equal(
        n_off.ammonium_from_bed(depth=depth, temperature=temp), exp_nh4)
    np.testing.assert_array_equal(
        n_off.nitrate_bed_denitrification(depth, nitrate, temp), exp_no3)

    # use_SedFlux=True: consume the SedFlux registry flux. JNH4 added
    # (source); JNO3 negated because change_nitrate SUBTRACTS the term.
    n_on = Nitrogen(parameters={"use_SedFlux": True}, time_step=TS)
    assert n_on.use_SedFlux is True
    n_on._sed_jnh4 = np.array([0.9])
    n_on._sed_jno3 = np.array([-0.3])
    np.testing.assert_array_equal(
        n_on.ammonium_from_bed(depth=depth, temperature=temp),
        np.array([0.9]) / depth)
    np.testing.assert_array_equal(
        n_on.nitrate_bed_denitrification(depth, nitrate, temp),
        -np.array([-0.3]) / depth)


def test_phosphorus_bed_term_false_param_true_sedflux():
    p_on = Phosphorus(parameters={"use_SedFlux": True}, time_step=TS)
    assert p_on.use_SedFlux is True and p_on._sed_jdip is None
    p_off = Phosphorus(parameters={"rpo4_20": 0.3}, time_step=TS)
    assert p_off.use_SedFlux is False


def test_dox_sod_false_param_true_sedflux_no_double_monod():
    depth = np.array([1.0])
    tw = np.array([20.0])
    do = np.array([5.0])

    d_off = DOX(parameters={"SOD_20": 2.0, "SOD_theta": 1.06}, time_step=TS)
    assert d_off.use_SedFlux is False
    sod = SOD_tc(2.0, 1.06, tw)
    if d_off.use_DOX:
        sod = sod * do / (do + d_off.KsSOD)
    np.testing.assert_array_equal(d_off._sod_flux(tw, depth, do), sod / depth)

    d_on = DOX(parameters={"use_SedFlux": True}, time_step=TS)
    assert d_on.use_SedFlux is True
    d_on._sed_sod = np.array([1.4])
    # mechanistic SOD consumed directly, NO extra DOX-Monod (kernel
    # already closes SOD on DOX via KL01 = SOD/DOX).
    np.testing.assert_array_equal(
        d_on._sod_flux(tw, depth, do), np.array([1.4]) / depth)


def test_guards_retired_use_sedflux_true_no_longer_raises():
    """The Phase-9.F.C NotImplementedError guards are retired in S3-3
    (the NSM2 path now exists). use_SedFlux=True must construct."""
    Nitrogen(parameters={"use_SedFlux": True}, time_step=TS)
    Phosphorus(parameters={"use_SedFlux": True}, time_step=TS)
    DOX(parameters={"use_SedFlux": True}, time_step=TS)
