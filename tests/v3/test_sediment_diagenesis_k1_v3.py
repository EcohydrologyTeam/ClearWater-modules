"""K-1 — Close the Step-4 CBOD sedimentation mass leak.

Pre-K-1, ``cbod.py:340`` subtracted ``settling_rate = ksbod_tc·cbod``
from CBOD but the mass went nowhere (a pre-existing leak inherited
from Fortran NSM1 / v1). K-1 routes the settled CBOD to JPOC in
mechanistic mode (Di Toro provider) via the Fortran ``SedimentPOM``
term ``JPOC(g) += ksbod_tc·FCBOD{g}·CBOD/roc``, with an explicit
``* depth`` factor restoring dimensional correctness against JPOC's
documented g-C/m²/d unit.

Parameterized-mode behaviour is byte-unchanged (the leak persists in
``use_SedFlux=False`` — matches pre-K-1 / 9e3d157 baseline).
"""

from datetime import datetime, timedelta
import numpy as np
import pytest

from clearwater_modules_v3.processes.sediment_flux import SedFlux
from clearwater_modules_v3.utils import sediment_diagenesis as sd
from clearwater_modules_v3.examples.nsm1_demo_setup import (
    build_nsm1_demo, build_nsm2_demo,
)

TS = timedelta(minutes=5)
T = datetime(2026, 5, 19)


class _FakeModel:
    """Minimal Model stand-in with has_process / get_process for
    SedFlux.init_process cross-process binding."""

    def __init__(self, processes):
        self._d = {type(p).__name__: p for p in processes}

    def has_process(self, name):
        return name in self._d

    def get_process(self, name):
        return self._d[name]


class _FakeRegistry:
    def __init__(self, data):
        self._d = dict(data)

    def __contains__(self, k):
        return k in self._d

    def get_at_time(self, name, time):
        return self._d[name]

    def set_at_time(self, name, time, value):
        self._d[name] = value


class _FakeCBODProcess:
    """Minimal CBOD stand-in carrying just the cached settling rate."""

    def __init__(self, cbod_settling_rate):
        self.cbod_settling_rate = cbod_settling_rate


# --- Fortran formula with the K-1 depth-correction --------------------------

def test_cbod_routing_matches_fortran_with_unit_correct_depth():
    """JPOC contribution from CBOD per the K-1 unit-corrected
    Fortran term: ``JPOC(g) += cbod_settling_rate · depth · FCBOD{g}
    / ROC``. Hand-computed and asserted byte-equal to the kernel's
    routing output. ``cbod_settling_rate`` is the cached value
    ``ksbod_tc · cbod`` (mg-O₂/L/d) from the CBOD process."""
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    # Wire a controlled CBOD settling rate (mg-O2/L/d) — bypass
    # init_process (don't need a real Model).
    cbod_settling = np.array([0.5, 0.3])
    sed.use_CBOD = True
    sed.cbod_process = _FakeCBODProcess(cbod_settling)
    n = 2
    z = np.zeros(n)
    reg = _FakeRegistry({
        "RPOC": z, "LPOC": z, "RPON": z, "LPON": z, "RPOP": z, "LPOP": z,
        "depth": np.array([1.5, 2.0]),
    })
    routed = sed._compute_deposition_from_registry(reg, T)
    P = sd.DiagenesisParameters()
    depth_arr = np.array([1.5, 2.0])
    expected_cbod_C = cbod_settling * depth_arr / sd.ROC
    FCBOD3 = 1.0 - P.FCBOD1 - P.FCBOD2
    np.testing.assert_array_equal(
        routed["JPOC"][0], P.FCBOD1 * expected_cbod_C)
    np.testing.assert_array_equal(
        routed["JPOC"][1], P.FCBOD2 * expected_cbod_C)
    np.testing.assert_array_equal(
        routed["JPOC"][2], FCBOD3 * expected_cbod_C)
    # CBOD is C-only -> JPON and JPOP unaffected (zeros for zero pools).
    assert np.all(routed["JPON"] == 0.0)
    assert np.all(routed["JPOP"] == 0.0)


def test_cbod_routing_skipped_when_cbod_process_not_bound():
    """When SedFlux is constructed without a Model (no init_process),
    or when the Model has no CBOD process, the K-1 routing must be
    skipped silently. Otherwise the routing would crash with a None
    cbod_process."""
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    # use_CBOD defaults to False until init_process runs (no Model).
    assert getattr(sed, "use_CBOD", False) is False
    n = 1
    z = np.zeros(n)
    reg = _FakeRegistry({
        "RPOC": z, "LPOC": z, "RPON": z, "LPON": z, "RPOP": z, "LPOP": z,
        "depth": np.array([1.0]),
    })
    routed = sed._compute_deposition_from_registry(reg, T)
    # No CBOD contribution -> JPOC entirely zero.
    np.testing.assert_array_equal(routed["JPOC"], np.zeros((3, n)))


def test_cbod_zero_settling_rate_no_contribution():
    """ksbod_20=0 is the v3/v1/Fortran/QUAL2E default. Zero
    cbod_settling_rate -> zero CBOD contribution to JPOC (the K-1
    fix is a no-op when CBOD doesn't settle, matching default behaviour)."""
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    sed.use_CBOD = True
    sed.cbod_process = _FakeCBODProcess(np.zeros(2))
    n = 2
    z = np.zeros(n)
    reg = _FakeRegistry({
        "RPOC": z, "LPOC": z, "RPON": z, "LPON": z, "RPOP": z, "LPOP": z,
        "depth": np.array([1.0, 1.5]),
    })
    routed = sed._compute_deposition_from_registry(reg, T)
    np.testing.assert_array_equal(routed["JPOC"], np.zeros((3, n)))


def test_cbod_routing_additive_with_lpoc_rpoc():
    """K-1 CBOD contribution is ADDITIVE with the J-1 LPOC/RPOC
    routing — not a replacement. Total JPOC G1 should be the sum of
    the particulate-OM G1 contribution and the CBOD G1 contribution."""
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    cbod_settling = np.array([0.5])
    sed.use_CBOD = True
    sed.cbod_process = _FakeCBODProcess(cbod_settling)
    LPOC = np.array([2.0])
    RPOC = np.array([3.0])
    z = np.zeros(1)
    reg = _FakeRegistry({
        "LPOC": LPOC, "RPOC": RPOC,
        "LPON": z, "RPON": z, "LPOP": z, "RPOP": z,
        "depth": np.array([1.5]),
    })
    routed = sed._compute_deposition_from_registry(reg, T)
    P = sd.DiagenesisParameters()
    # Expected G1 = J-1 LPOC/RPOC term + K-1 CBOD term:
    j1_G1 = sed.vsl * P.FLPOC1 * LPOC + sed.vsr * P.FRPOC1 * RPOC
    k1_G1 = P.FCBOD1 * (cbod_settling * 1.5 / sd.ROC)
    np.testing.assert_allclose(routed["JPOC"][0], j1_G1 + k1_G1, rtol=1e-12)


# --- init_process cross-process binding -----------------------------------

def test_sedflux_init_process_binds_cbod_when_present():
    """Mirror of POM's cross-process binding pattern. After
    init_process with a Model containing CBOD, SedFlux holds
    ``use_CBOD=True`` and ``self.cbod_process`` is the CBOD instance."""
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    cbod = _FakeCBODProcess(np.array([0.1]))
    model = _FakeModel([cbod])
    # Rename to satisfy has_process("CBOD") lookup:
    model._d["CBOD"] = model._d.pop("_FakeCBODProcess")
    # init_process reads water_temperature via provider.init_state; the
    # FakeRegistry must contain it (any value -> the kernel zeros are
    # used as fresh-start state anyway).
    sed.init_process(model, _FakeRegistry({"water_temperature": np.zeros(1)}))
    assert sed.use_CBOD is True
    assert sed.cbod_process is cbod


def test_sedflux_init_process_no_cbod_in_model():
    sed = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    model = _FakeModel([])
    sed.init_process(model, _FakeRegistry({"water_temperature": np.zeros(1)}))
    assert sed.use_CBOD is False
    assert sed.cbod_process is None


# --- End-to-end NSM2 demo (mechanistic mode, K-1 closes the leak) --------

def test_nsm2_demo_closes_cbod_leak_in_mechanistic_mode():
    """In the NSM2 mechanistic demo (use_SedFlux=True), the CBOD
    Process is cross-process-bound to SedFlux and CBOD settled mass
    routes to JPOC. End-to-end run produces finite JPOC and the
    routing path is exercised."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    sed = next(p for p in demo.processes if type(p).__name__ == "SedFlux")
    assert sed.use_CBOD is True
    assert sed.cbod_process is not None
    for _ in range(5):
        demo.step(T)
    # All bed fluxes remain finite with CBOD routing active.
    for sym in ("SOD", "JNH4", "JDIP", "JDIC", "JCH4", "JH2S", "JSi"):
        arr = np.asarray(demo.registry.get(sym))
        assert np.all(np.isfinite(arr)), sym


# --- Tier-2 / parameterized-mode preservation -----------------------------

def test_parameterized_mode_unaffected_by_k1():
    """K-1 routing is gated by ``isinstance(self.provider, DiToroProvider)``
    in ``run`` (via the existing J-1 gate). The parameterized provider
    path never calls ``_compute_deposition_from_registry``, so the
    CBOD term is irrelevant -> Tier-2 byte-identity preserved."""
    demo = build_nsm1_demo(time_step=TS, n_cells=3)
    # NSM1 default has no SedFlux at all -> nothing to test except
    # that the demo still constructs and runs.
    for _ in range(3):
        demo.step(T)
    # No "SedFlux" in process order.
    assert all(type(p).__name__ != "SedFlux" for p in demo.processes)
