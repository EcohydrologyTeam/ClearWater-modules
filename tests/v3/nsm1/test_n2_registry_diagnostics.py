"""Registry diagnostics of N2, including ``total_dissolved_gas``."""

from __future__ import annotations

from datetime import datetime

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    InMemoryRegistry,
    build_nsm1_demo,
    default_initial_conditions,
)


N_STEPS = 60
START = datetime(2026, 1, 1, 0, 0, 0)


def _n2_process(demo):
    return next(p for p in demo.processes if type(p).__name__ == "N2")


def _as_array(value) -> np.ndarray:
    if isinstance(value, xr.DataArray):
        return value.values
    return np.asarray(value)


def test_diagnostics_written_when_pre_registered() -> None:
    from clearwater_modules_v3.processes.n2 import N2

    ic = default_initial_conditions()
    reference = ic["n2"]
    for name in N2.REGISTRY_DIAGNOSTICS:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    n2 = _n2_process(demo)

    demo.run(START, n_steps=N_STEPS)

    for name in n2.REGISTRY_DIAGNOSTICS:
        assert name in demo.registry
        arr = _as_array(demo.registry.get(name))
        assert np.isfinite(arr).all()


def test_total_dissolved_gas_written_alone() -> None:
    """``total_dissolved_gas`` is written when only that name is registered."""
    ic = default_initial_conditions()
    reference = ic["n2"]
    # Register only total_dissolved_gas.
    ic["total_dissolved_gas"] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    demo.step(START)

    assert "total_dissolved_gas" in demo.registry
    tdg = _as_array(demo.registry.get("total_dissolved_gas"))
    assert np.isfinite(tdg).all()
    assert np.all(tdg > 0.0), "TDG fraction should be positive"


def test_diagnostics_skipped_when_not_pre_registered() -> None:
    demo_a = build_nsm1_demo()
    demo_a.run(START, n_steps=N_STEPS)
    a = demo_a.registry.get("n2").values.copy()

    demo_b = build_nsm1_demo()
    demo_b.run(START, n_steps=N_STEPS)
    b = demo_b.registry.get("n2").values.copy()

    np.testing.assert_array_equal(a, b)


def test_state_bit_identical_with_and_without_diagnostics() -> None:
    """Registering the diagnostics does not change the n2 state."""
    from clearwater_modules_v3.processes.n2 import N2

    demo_a = build_nsm1_demo()
    demo_a.run(START, n_steps=N_STEPS)

    ic_b = default_initial_conditions()
    reference = ic_b["n2"]
    for name in N2.REGISTRY_DIAGNOSTICS:
        ic_b[name] = xr.zeros_like(reference)
    demo_b = build_nsm1_demo(initial_conditions=ic_b)
    demo_b.run(START, n_steps=N_STEPS)

    a = demo_a.registry.get("n2").values
    b = demo_b.registry.get("n2").values
    np.testing.assert_array_equal(a, b)


def test_diagnostics_attribute_caches_match_registry_writes() -> None:
    from clearwater_modules_v3.processes.n2 import N2

    ic = default_initial_conditions()
    reference = ic["n2"]
    for name in N2.REGISTRY_DIAGNOSTICS:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    n2 = _n2_process(demo)

    demo.step(START)

    for name in n2.REGISTRY_DIAGNOSTICS:
        cached = _as_array(getattr(n2, name))
        from_registry = _as_array(demo.registry.get(name))
        np.testing.assert_array_equal(cached, from_registry)


def test_tdg_alias_to_total_dissolved_gas(demo_stub=None) -> None:
    """``self.tdg`` (back-compat attribute name) and
    ``self.total_dissolved_gas`` are two
    names for the same value."""
    demo = build_nsm1_demo()
    n2 = _n2_process(demo)
    demo.step(START)

    tdg_short_name = _as_array(n2.tdg)
    tdg_new_name = _as_array(n2.total_dissolved_gas)
    np.testing.assert_array_equal(
        tdg_short_name, tdg_new_name,
        err_msg="self.tdg and self.total_dissolved_gas must be aliases",
    )


def test_partial_subscription_writes_only_requested_names() -> None:
    from clearwater_modules_v3.processes.n2 import N2

    subscribed = (N2.REGISTRY_DIAGNOSTICS[0], N2.REGISTRY_DIAGNOSTICS[2])
    unsubscribed = (N2.REGISTRY_DIAGNOSTICS[1], N2.REGISTRY_DIAGNOSTICS[3])
    assert subscribed and unsubscribed

    ic = default_initial_conditions()
    reference = ic["n2"]
    for name in subscribed:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    demo.step(START)

    for name in subscribed:
        assert name in demo.registry
    for name in unsubscribed:
        assert name not in demo.registry
