"""J-1 — live SedFlux deposition routing from Step-4 multi-pool OM.

Asserts the SedFlux Process routes registry RPOC/LPOC/RPON/LPON/
RPOP/LPOP through the canonical Fortran ``SedimentPOM`` particulate
formula (extraction §4, modSedFlux.f90:944-952) into JPOC/JPON/JPOP
G1/G2/G3 arrays that the Di Toro kernel consumes, and that the
end-to-end SedFlux.run() pipeline produces finite fluxes published to
the registry.

J-1 ships ONLY the particulate-OM contribution; algae/CBOD/benthic-
algae direct-to-bed contributions are deferred to J-1b (see the
docstring of ``SedFlux._compute_deposition_from_registry``).
"""

from datetime import datetime, timedelta
import numpy as np
import pytest

from clearwater_modules_v3.processes.sediment_flux import (
    DiToroProvider, ParameterizedProvider, SedFlux,
)
from clearwater_modules_v3.utils import sediment_diagenesis as sd

TS = timedelta(minutes=5)
T = datetime(2026, 5, 19)


class _FakeRegistry:
    """Minimal registry implementing __contains__ / get_at_time /
    set_at_time, matching the v3 Process.run contract."""

    def __init__(self, data):
        self._d = dict(data)

    def __contains__(self, k):
        return k in self._d

    def get_at_time(self, name, time):
        return self._d[name]

    def set_at_time(self, name, time, value):
        self._d[name] = value


# --- Canonical routing match (extraction §4 / modSedFlux:944-952) -------

def test_route_matches_fortran_sedimentpom_particulate_block_exactly():
    """Hand-compute the expected JPOC/JPON/JPOP per the canonical
    Fortran formula and assert byte-equality against the kernel's
    output via the public SedFlux pipeline."""
    n = 3
    LPOC = np.array([2.0, 1.5, 1.0])
    RPOC = np.array([3.0, 2.5, 2.0])
    LPON = np.array([0.3, 0.2, 0.1])
    RPON = np.array([0.5, 0.4, 0.3])
    LPOP = np.array([0.04, 0.03, 0.02])
    RPOP = np.array([0.06, 0.05, 0.04])
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    routed = sed._compute_deposition_from_registry(
        _FakeRegistry({
            "RPOC": RPOC, "LPOC": LPOC, "RPON": RPON, "LPON": LPON,
            "RPOP": RPOP, "LPOP": LPOP,
        }),
        T,
    )
    # Hand-computed using defaults from DiagenesisParameters (extraction §2):
    P = sd.DiagenesisParameters()
    vsl, vsr = sed.vsl, sed.vsr   # 0.01 / 0.01

    def _expect(L, R, FL1, FR1, FR2):
        return np.stack([
            vsl * FL1 * L + vsr * FR1 * R,
            vsl * (1.0 - FL1) * L + vsr * FR2 * R,
            vsr * (1.0 - FR1 - FR2) * R,
        ])

    np.testing.assert_array_equal(
        routed["JPOC"], _expect(LPOC, RPOC, P.FLPOC1, P.FRPOC1, P.FRPOC2))
    np.testing.assert_array_equal(
        routed["JPON"], _expect(LPON, RPON, P.FLPON1, P.FRPON1, P.FRPON2))
    np.testing.assert_array_equal(
        routed["JPOP"], _expect(LPOP, RPOP, P.FLPOP1, P.FRPOP1, P.FRPOP2))


def test_route_g3_inert_labile_contributes_nothing():
    """Extraction §3/§4: G3 has zero diagenesis rate (inert) and the
    Fortran convention is that labile particulate contributes nothing
    to G3 — only the refractory inert fraction `(1-FR1-FR2)*R` does."""
    LPOC = np.array([10.0])
    RPOC = np.array([0.0])         # zero refractory -> G3 must be zero
    other = np.zeros(1)
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    routed = sed._compute_deposition_from_registry(
        _FakeRegistry({"RPOC": RPOC, "LPOC": LPOC, "RPON": other,
                       "LPON": other, "RPOP": other, "LPOP": other}),
        T,
    )
    assert float(routed["JPOC"][2, 0]) == 0.0


# --- Process-level vsl/vsr override + propagation -----------------------

def test_vsl_vsr_override_propagates_into_routing():
    LPOC = np.array([2.0])
    RPOC = np.array([3.0])
    other = np.zeros(1)
    sed = SedFlux(parameters={"provider": "ditoro", "vsl": 0.05,
                              "vsr": 0.02}, time_step=TS)
    assert sed.vsl == 0.05 and sed.vsr == 0.02
    routed = sed._compute_deposition_from_registry(
        _FakeRegistry({"RPOC": RPOC, "LPOC": LPOC, "RPON": other,
                       "LPON": other, "RPOP": other, "LPOP": other}),
        T,
    )
    P = sd.DiagenesisParameters()
    expected_g1 = 0.05 * P.FLPOC1 * 2.0 + 0.02 * P.FRPOC1 * 3.0
    assert float(routed["JPOC"][0, 0]) == pytest.approx(expected_g1)


# --- End-to-end SedFlux.run() with full registry ------------------------

def test_sedflux_run_end_to_end_with_multipool_registry():
    """SedFlux(ditoro).run(...) with multipool OM + overlying-water +
    output slots in the registry should produce finite fluxes written
    back to the registry. Exercises the full J-1 pipeline:
    routing -> DiToroProvider.compute -> kernel.step -> registry."""
    reg = _FakeRegistry({
        "water_temperature": 20.0, "depth": 1.5,
        # Step-4 multi-pool OM pools (J-1 inputs)
        "RPOC": np.array([3.0]), "LPOC": np.array([2.0]),
        "RPON": np.array([0.5]), "LPON": np.array([0.3]),
        "RPOP": np.array([0.06]), "LPOP": np.array([0.04]),
        # overlying water (previous sub-step; operator-split lag)
        "DOX": np.array([6.0]), "NH4": np.array([0.2]),
        "NO3": np.array([0.3]), "TIP": np.array([0.05]),
        "DIC": np.array([0.02]), "CH4": np.array([0.0]),
        "H2S": np.array([0.0]),
        # output flux slots
        "SOD": None, "JNH4": None, "JNO3": None, "JDIP": None,
        "JDIC": None, "JCH4": None, "JH2S": None,
    })
    SedFlux(parameters={"provider": "ditoro"}, time_step=TS).run(T, reg)
    for key in ("SOD", "JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S"):
        v = reg.get_at_time(key, T)
        assert np.all(np.isfinite(v)), key
    assert float(np.asarray(reg.get_at_time("SOD", T))[0]) > 0.0   # bed O2 sink
    # NH4 sign depends on overlying NH4 vs porewater NH41; assert
    # finite only (the smoke-test invariant). Magnitudes are exercised
    # by the kernel/Fortran-equivalence/TR-16-11 suites.


def test_sedflux_run_missing_multipool_raises_clearly():
    """If multipool pools are absent (multipool_om=False or pre-Step-4
    config), the J-1 routing surfaces a clear RuntimeError, not a
    silent wrong answer."""
    reg = _FakeRegistry({"water_temperature": 20.0, "depth": 1.5,
                         "SOD": None})
    with pytest.raises(RuntimeError, match="multi-pool OM"):
        SedFlux(parameters={"provider": "ditoro"},
                time_step=TS).run(T, reg)


# --- Parameterized path is untouched (Tier-2 byte preservation) ---------

def test_parameterized_provider_ignores_multipool_registry():
    """Spec §3.2 invariant: the parameterized provider IGNORES
    deposition. With the same multipool registry that the Di Toro
    provider would route, the parameterized provider must produce its
    constant-flux output unchanged — proves the J-1 routing is gated
    to DiToro only and the parameterized path is byte-preserved."""
    reg_data = {
        "water_temperature": 20.0, "depth": 1.5,
        "RPOC": np.array([3.0]), "LPOC": np.array([2.0]),
        "RPON": np.array([0.5]), "LPON": np.array([0.3]),
        "RPOP": np.array([0.06]), "LPOP": np.array([0.04]),
        "SOD": None,
    }
    SedFlux(parameters={"provider": "parameterized", "SOD_20": 0.7},
            time_step=TS).run(T, _FakeRegistry(reg_data.copy()))
    # SOD reproduces ParameterizedProvider's NSM1 mirror exactly.
    r = _FakeRegistry(reg_data.copy())
    SedFlux(parameters={"provider": "parameterized", "SOD_20": 0.7},
            time_step=TS).run(T, r)
    assert float(r.get_at_time("SOD", T)) == pytest.approx(
        ParameterizedProvider(SOD_20=0.7).compute(
            overlying={}, water_temperature=20.0, depth=1.5,
            time_step=TS).SOD,
        rel=1e-12,
    )
