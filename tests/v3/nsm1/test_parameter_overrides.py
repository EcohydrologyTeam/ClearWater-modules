"""User parameters reach the rates, and shared values agree across processes."""
from __future__ import annotations

import logging

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import build_nsm1_demo
from clearwater_modules_v3.parameters.shared import SHARED_PARAMETERS
from clearwater_modules_v3.processes import (
    CBOD, DOX, N2, POM, Alkalinity, BenthicAlgae, Carbon, FloatingAlgae,
    Nitrogen, Pathogen, Phosphorus, ProcessFactory,
)

ALL_PROCESSES = (
    FloatingAlgae, BenthicAlgae, Nitrogen, Phosphorus, POM, CBOD, Carbon, DOX,
    N2, Pathogen, Alkalinity,
)


def _changed(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        # 10 is the largest option number, so it is changed to 9.
        return value + 1 if value < 10 else value - 1
    return value * 2.0 + 0.125


@pytest.mark.parametrize("cls", ALL_PROCESSES, ids=lambda c: c.__name__)
def test_every_default_can_be_overridden(cls):
    cls()  # fills the class DEFAULTS
    overrides = {
        key: _changed(value)
        for key, value in cls.DEFAULTS.items()
        # Nitrogen and Phosphorus refuse use_SedFlux=True.
        if key != "use_SedFlux"
        # BenthicAlgae copies its b_ selectors onto these two names.
        and not (
            cls is BenthicAlgae
            and key in ("growth_rate_option", "light_limitation_option")
        )
    }
    process = cls(parameters=overrides)
    lost = {k: getattr(process, k) for k, v in overrides.items()
            if getattr(process, k) != v}
    assert lost == {}


def test_benthic_growth_uses_the_configured_rate():
    """mub_max_20 = 1.5 1/d with every limit at 1 gives 1.5 * Ab at 20 C."""
    process = ProcessFactory.from_config(
        "benthic_algae", {"parameters": {"mub_max_20": 1.5}}, None
    )
    algae = xr.DataArray([10.0], dims="cell")
    one = xr.ones_like(algae)
    rate = process.rate_growth(algae, 20.0 * one, one, one, one, one)
    np.testing.assert_allclose(rate.values, 15.0, rtol=1e-14)


@pytest.mark.parametrize("name", ["growth_rate_option", "light_limitation_option"])
def test_benthic_selectors_reach_the_rate_methods(name):
    process = BenthicAlgae(parameters={f"b_{name}": 2})
    assert getattr(process, name) == 2


@pytest.mark.parametrize("name", sorted(SHARED_PARAMETERS))
def test_shared_value_reaches_every_process(name):
    """Setting a value on any one holder sets it on all of them."""
    holders = SHARED_PARAMETERS[name]
    value = 3 if name.endswith("_option") else 0.7
    for source, attribute in holders:
        if attribute != name:
            continue  # older Nitrogen name, not a ``parameters`` key
        if name == "velocity" and source != "DOX":
            continue  # the demo sets velocity on DOX; another holder would conflict
        demo = build_nsm1_demo(process_parameters={source: {name: value}})
        values = {
            process: getattr(demo.model.get_process(process), attr)
            for process, attr in holders
        }
        assert values == {process: value for process, _ in holders}


def test_conflicting_shared_values_are_refused():
    with pytest.raises(ValueError, match="AWc.*FloatingAlgae.*DOX"):
        build_nsm1_demo(process_parameters={
            "FloatingAlgae": {"AWc": 60.0}, "DOX": {"AWc": 50.0},
        })


def test_explicit_default_conflicts_with_a_different_value():
    """A user value equal to the default still counts as set by the user."""
    with pytest.raises(ValueError, match="Fb"):
        build_nsm1_demo(process_parameters={
            "BenthicAlgae": {"Fb": 0.9}, "Carbon": {"Fb": 0.5},
        })


def test_equal_shared_values_are_accepted():
    demo = build_nsm1_demo(process_parameters={
        "Carbon": {"vsoc": 0.5}, "POM": {"vsoc": 0.5},
    })
    assert demo.model.get_process("POM").vsoc == 0.5


@pytest.mark.parametrize(
    "parameters",
    [
        {"Nitrogen": {"PN": 0.9, "PNb": 0.9}},
        {"FloatingAlgae": {"PN": 0.9}, "BenthicAlgae": {"PNb": 0.9}},
    ],
    ids=["set-on-Nitrogen", "set-on-algae"],
)
def test_ammonium_preference_sets_the_uptake_fraction(parameters):
    """fNH4 = PN*NH4 / (PN*NH4 + (1-PN)*NO3) = 0.09 / 0.18 = 0.5."""
    demo = build_nsm1_demo(process_parameters=parameters)
    nh4 = xr.DataArray([0.1], dims="cell")
    no3 = xr.DataArray([0.9], dims="cell")
    floating = demo.model.get_process("FloatingAlgae")
    benthic = demo.model.get_process("BenthicAlgae")
    np.testing.assert_allclose(floating._ap_uptake_fr_nh4(nh4, no3), 0.5, rtol=1e-14)
    np.testing.assert_allclose(benthic._ab_uptake_fr_nh4(nh4, no3), 0.5, rtol=1e-14)


def test_accepted_keys_do_not_log_a_warning(caplog):
    with caplog.at_level(logging.WARNING):
        FloatingAlgae(parameters={"PN": 0.9, "kdpo4": 0.1, "lambda0": 0.03})
        BenthicAlgae(parameters={"PNb": 0.9, "f_pocb": 0.7, "lambdas": 0.05})
    assert caplog.records == []


def test_unknown_key_logs_the_process_name(caplog):
    with caplog.at_level(logging.WARNING):
        BenthicAlgae(parameters={"no_such_key": 1.0})
    assert [r.getMessage().split(":")[0] for r in caplog.records] == ["BenthicAlgae"]
