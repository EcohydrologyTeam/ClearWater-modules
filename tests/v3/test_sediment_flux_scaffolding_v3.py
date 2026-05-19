"""S3-0 isolated unit tests for the sediment-flux provider scaffolding.

Exercises the abstraction in isolation only (no coupled-model wiring;
no consumer/guard changes — those are S3-3). The Tier-2 coupled-demo
parity is asserted separately by
``tests/v3/nsm1/baseline/check_baseline_parity.py`` and is green by
construction because this scaffolding is absent from the demo list,
``processes/__init__.py``, and ``config/nsm1_default.yml``.

Spec: ``design/clearwater_modules_v3_sediment_diagenesis_design_specification.md``
§3 (flux interface), §6 (Process), §9 (Decisions #1/#2/#8).
"""

from datetime import datetime, timedelta

import pytest

from clearwater_modules_v3.processes.base import ProcessFactory
from clearwater_modules_v3.processes.sediment_flux import (
    DiToroProvider,
    ParameterizedProvider,
    SedFlux,
    SedimentFluxProvider,
    SedimentFluxes,
)
from clearwater_modules_v3.utils.sediment import SOD_tc

TS = timedelta(minutes=5)
EXPECTED_SYMBOLS = ("SOD", "JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S", "JSi")


# --- Fixed flux set (spec §3.3) -------------------------------------------

def test_flux_symbol_set_is_the_fixed_contract():
    assert SedimentFluxes.symbols() == EXPECTED_SYMBOLS


def test_default_fluxes_all_zero():
    f = SedimentFluxes()
    assert all(getattr(f, s) == 0.0 for s in EXPECTED_SYMBOLS)


def test_fluxes_is_frozen():
    f = SedimentFluxes()
    with pytest.raises(Exception):
        f.SOD = 5.0  # frozen dataclass


# --- ParameterizedProvider (spec §3.1; gap analysis §2) -------------------

def test_parameterized_defaults_reproduce_nsm1_only_sod_nonzero():
    """NSM1 defaults: all bed fluxes zero except SOD (SOD_20=1.0)."""
    p = ParameterizedProvider()
    f = p.compute(overlying={"no3": 2.0}, water_temperature=20.0,
                  depth=1.0, time_step=TS)
    # At 20 degC Arrhenius factor is 1 -> SOD == SOD_20.
    assert f.SOD == SOD_tc(1.0, 1.060, 20.0) == 1.0
    for s in ("JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S", "JSi"):
        assert getattr(f, s) == 0.0, s


def test_parameterized_ignores_deposition_input():
    """Spec §3.2: the parameterized provider ignores depositional OM."""
    p = ParameterizedProvider(JDIC=0.3)
    a = p.compute(overlying={}, water_temperature=15.0, depth=2.0,
                  deposition=None, time_step=TS)
    b = p.compute(overlying={}, water_temperature=15.0, depth=2.0,
                  deposition={"LPOC_G1": 99.0, "RPOC_G2": 42.0}, time_step=TS)
    assert a == b


def test_parameterized_overrides_and_arrhenius_and_no3_proportional():
    p = ParameterizedProvider(rnh4_20=0.5, rnh4_theta=1.074,
                              vno3_20=0.2, vno3_theta=1.074,
                              rpo4_20=0.1, JDIC=0.4,
                              CH4_sed_release=0.7, H2S_sed_release=0.05,
                              Si_sed_release=0.9)
    f20 = p.compute(overlying={"no3": 3.0}, water_temperature=20.0,
                    depth=1.0, time_step=TS)
    # theta on NH4; none on DIP (gap analysis §2)
    assert f20.JNH4 == pytest.approx(0.5)
    assert f20.JDIP == pytest.approx(0.1)
    # JNO3 is nitrate-proportional (mirrors nitrogen.py denit form)
    assert f20.JNO3 == pytest.approx(0.2 * 3.0)
    assert f20.JDIC == pytest.approx(0.4)
    assert f20.JCH4 == pytest.approx(0.7)
    assert f20.JH2S == pytest.approx(0.05)
    assert f20.JSi == pytest.approx(0.9)
    # Arrhenius temperature dependence is real (>20 degC raises NH4 flux)
    f25 = p.compute(overlying={"no3": 3.0}, water_temperature=25.0,
                    depth=1.0, time_step=TS)
    assert f25.JNH4 > f20.JNH4


def test_sod_sign_is_a_positive_magnitude_consumed_as_sink():
    """R2/spec §3.3: SOD is a positive magnitude; the DOX consumer
    subtracts it (sink). Solute fluxes are sediment->water sources."""
    p = ParameterizedProvider(SOD_20=2.0, rnh4_20=0.3)
    f = p.compute(overlying={}, water_temperature=20.0, depth=1.0,
                  time_step=TS)
    assert f.SOD > 0.0          # magnitude; sink semantics by contract
    assert f.JNH4 > 0.0         # positive = sediment -> water (source)


# --- Provider abstraction / swappability (spec §3.1) ----------------------

def test_provider_is_subclass_contract():
    assert issubclass(ParameterizedProvider, SedimentFluxProvider)
    assert issubclass(DiToroProvider, SedimentFluxProvider)
    assert ParameterizedProvider().has_persistent_state is False
    assert DiToroProvider().has_persistent_state is True


def test_ditoro_provider_requires_routed_deposition():
    """S3-1: DiToroProvider is implemented; the ext §4 deposition
    routing is the S3-3 wiring boundary, so compute() without routed
    JPOC/JPON/JPOP raises a clear contract error (not a crash)."""
    with pytest.raises(ValueError, match="JPOC"):
        DiToroProvider().compute(overlying={}, water_temperature=20.0,
                                 depth=1.0, time_step=TS)


# --- SedFlux Process shell (spec §6) --------------------------------------

def test_sedflux_registered_but_inert():
    """Registered in the factory (importable) yet inert: not in the
    demo list / __init__ / default YAML (asserted by construction)."""
    assert "sediment_flux" in ProcessFactory.processes
    # Config shape mirrors the other v3 processes: ``Class(**config)``,
    # so provider/params go under the ``parameters`` key.
    proc = ProcessFactory.from_config(
        "sediment_flux", {"parameters": {"provider": "parameterized"}}, None
    )
    assert isinstance(proc, SedFlux)
    assert proc.provider_name == "parameterized"


def test_sedflux_default_provider_and_output_variables():
    s = SedFlux(time_step=TS)
    assert s.provider_name == "parameterized"
    assert isinstance(s.provider, ParameterizedProvider)
    # Wet-mask C5 contract: declared outputs == the fixed flux set.
    assert s.output_variables == list(EXPECTED_SYMBOLS)


def test_sedflux_rejects_unknown_provider():
    with pytest.raises(ValueError, match="unknown provider"):
        SedFlux(parameters={"provider": "nope"}, time_step=TS)


def test_sedflux_selects_ditoro_provider():
    s = SedFlux(parameters={"provider": "ditoro"}, time_step=TS)
    assert isinstance(s.provider, DiToroProvider)


class _FakeRegistry:
    """Minimal registry honoring the Process.run contract."""

    def __init__(self, data: dict):
        self._d = dict(data)

    def __contains__(self, k):
        return k in self._d

    def get_at_time(self, name, time):
        return self._d[name]

    def set_at_time(self, name, time, value):
        self._d[name] = value


def test_sedflux_run_publishes_present_symbols_only():
    """run() writes flux symbols that exist in the registry and skips
    absent ones; never raises on a partial registry."""
    reg = _FakeRegistry({
        "water_temperature": 20.0, "depth": 1.0,
        "NO3": 2.0,            # overlying input present
        "SOD": None, "JNH4": None,   # consumers present
        # JNO3..JSi absent -> must be skipped, not error
    })
    SedFlux(parameters={"provider": "parameterized", "SOD_20": 1.5,
                        "rnh4_20": 0.4},
            time_step=TS).run(datetime(2026, 5, 17), reg)
    assert reg.get_at_time("SOD", None) == pytest.approx(1.5)
    assert reg.get_at_time("JNH4", None) == pytest.approx(0.4)
    assert "JNO3" not in reg  # absent symbol left untouched


def test_sedflux_ditoro_run_requires_multipool_om():
    """Post-J-1: SedFlux(ditoro).run computes the live deposition
    routing from the Step-4 multi-pool OM pools. If those pools are
    missing from the registry (multipool_om=False or pre-Step-4
    config), surface a clear RuntimeError directing the user to
    enable multipool_om — not a silent wrong answer or generic crash."""
    reg = _FakeRegistry({"water_temperature": 20.0, "depth": 1.0,
                         "SOD": None})
    with pytest.raises(RuntimeError, match="multi-pool OM"):
        SedFlux(parameters={"provider": "ditoro"},
                time_step=TS).run(datetime(2026, 5, 17), reg)
