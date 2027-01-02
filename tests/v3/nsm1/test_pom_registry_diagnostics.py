"""Registry diagnostics of POM."""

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


def _pom_process(demo):
    return next(p for p in demo.processes if type(p).__name__ == "POM")


def _as_array(value) -> np.ndarray:
    if isinstance(value, xr.DataArray):
        return value.values
    return np.asarray(value)


def test_diagnostics_written_when_pre_registered() -> None:
    from clearwater_modules_v3.processes.pom import POM

    ic = default_initial_conditions()
    reference = ic["pom"]
    for name in POM.REGISTRY_DIAGNOSTICS:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    pom = _pom_process(demo)

    demo.run(START, n_steps=N_STEPS)

    for name in pom.REGISTRY_DIAGNOSTICS:
        assert name in demo.registry
        arr = _as_array(demo.registry.get(name))
        assert np.isfinite(arr).all()


def test_diagnostics_skipped_when_not_pre_registered() -> None:
    demo_a = build_nsm1_demo()
    demo_a.run(START, n_steps=N_STEPS)
    a = demo_a.registry.get("pom").values.copy()

    demo_b = build_nsm1_demo()
    demo_b.run(START, n_steps=N_STEPS)
    b = demo_b.registry.get("pom").values.copy()

    np.testing.assert_array_equal(a, b)


def test_state_bit_identical_with_and_without_diagnostics() -> None:
    from clearwater_modules_v3.processes.pom import POM

    demo_a = build_nsm1_demo()
    demo_a.run(START, n_steps=N_STEPS)

    ic_b = default_initial_conditions()
    reference = ic_b["pom"]
    for name in POM.REGISTRY_DIAGNOSTICS:
        ic_b[name] = xr.zeros_like(reference)
    demo_b = build_nsm1_demo(initial_conditions=ic_b)
    demo_b.run(START, n_steps=N_STEPS)

    for state_name in ("pom", "doc"):
        a = demo_a.registry.get(state_name).values
        b = demo_b.registry.get(state_name).values
        np.testing.assert_array_equal(
            a, b,
            err_msg=(
                f"{state_name} differs between subscribed and unsubscribed "
                "runs"
            ),
        )


def test_diagnostics_attribute_caches_match_registry_writes() -> None:
    from clearwater_modules_v3.processes.pom import POM

    ic = default_initial_conditions()
    reference = ic["pom"]
    for name in POM.REGISTRY_DIAGNOSTICS:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    pom = _pom_process(demo)

    demo.step(START)

    for name in pom.REGISTRY_DIAGNOSTICS:
        cached = _as_array(getattr(pom, name))
        from_registry = _as_array(demo.registry.get(name))
        np.testing.assert_array_equal(cached, from_registry)


def test_partial_subscription_writes_only_requested_names() -> None:
    from clearwater_modules_v3.processes.pom import POM

    subscribed = (POM.REGISTRY_DIAGNOSTICS[0],)
    unsubscribed = POM.REGISTRY_DIAGNOSTICS[1:]
    assert subscribed and unsubscribed

    ic = default_initial_conditions()
    reference = ic["pom"]
    for name in subscribed:
        ic[name] = xr.zeros_like(reference)

    demo = build_nsm1_demo(initial_conditions=ic)
    demo.step(START)

    for name in subscribed:
        assert name in demo.registry
    for name in unsubscribed:
        assert name not in demo.registry


def test_pom_doc_source_rate_remains_on_self_after_run() -> None:
    """Carbon reads ``pom_doc_source_rate`` from the process, so ``run`` sets
    it whether or not the registry holds it. It is not in
    REGISTRY_DIAGNOSTICS, so it is not written to the registry."""
    demo = build_nsm1_demo()
    pom = _pom_process(demo)
    demo.step(START)

    cached = _as_array(getattr(pom, "pom_doc_source_rate"))
    assert np.isfinite(cached).all()
    assert "pom_doc_source_rate" not in demo.registry, (
        "pom_doc_source_rate is not in REGISTRY_DIAGNOSTICS; "
        "it should not be written to the registry"
    )
