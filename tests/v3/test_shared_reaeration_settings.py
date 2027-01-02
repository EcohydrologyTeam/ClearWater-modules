"""DOX, N2 and Carbon use one set of reaeration settings.

One formula gives the exchange coefficient of oxygen. Those of N2 and CO2 are
``(32 / M) ** 0.25`` times it: 1.034 for N2 (M = 28) and 0.923 for CO2 (M = 44).
"""
from __future__ import annotations

from datetime import datetime, timedelta
import logging

import numpy as np
import pytest

from clearwater_modules_v3.examples import build_nsm1_demo
from clearwater_modules_v3.parameters.shared import (
    REAERATION_PARAMETERS,
    REAERATION_PROCESSES,
)
from clearwater_modules_v3.processes import DOX, N2, Carbon
from clearwater_modules_v3.utils.reaeration import (
    CO2_TO_O2_EXCHANGE,
    N2_TO_O2_EXCHANGE,
)

OPTION = "hydraulic_reaeration_option"


def _demo(**process_parameters):
    return build_nsm1_demo(process_parameters=process_parameters).model


def _get(model, name):
    return {p: getattr(model.get_process(p), name) for p in REAERATION_PROCESSES}


def test_gas_factors_follow_molecular_weight():
    assert CO2_TO_O2_EXCHANGE == pytest.approx((32.0 / 44.0) ** 0.25, abs=5e-4)
    assert N2_TO_O2_EXCHANGE == pytest.approx((32.0 / 28.0) ** 0.25, abs=5e-4)


@pytest.mark.parametrize("cls", [DOX, N2, Carbon])
def test_every_process_holds_every_setting(cls):
    process = cls()
    assert [n for n in REAERATION_PARAMETERS if not hasattr(process, n)] == []


@pytest.mark.parametrize("source", REAERATION_PROCESSES)
def test_setting_on_one_process_reaches_the_others(source):
    model = _demo(**{source: {OPTION: 1, "kah_20_user": 20.0, "slope": 0.01}})
    assert _get(model, OPTION) == dict.fromkeys(REAERATION_PROCESSES, 1)
    assert _get(model, "kah_20_user") == dict.fromkeys(REAERATION_PROCESSES, 20.0)
    assert _get(model, "slope") == dict.fromkeys(REAERATION_PROCESSES, 0.01)


@pytest.mark.parametrize("first, second", [
    ("DOX", "N2"), ("DOX", "Carbon"), ("N2", "Carbon")])
def test_different_options_without_an_override_are_refused(first, second):
    with pytest.raises(
        ValueError, match=f"{OPTION}.*{first}.*{second}.*reaeration_override"
    ):
        _demo(**{first: {OPTION: 2}, second: {OPTION: 3}})


def test_explicit_default_conflicts_with_another_option():
    with pytest.raises(ValueError, match="reaeration_override"):
        _demo(DOX={OPTION: 10}, N2={OPTION: 5})


@pytest.mark.parametrize("own", REAERATION_PROCESSES)
def test_override_keeps_the_settings_of_one_gas(own):
    others = [p for p in REAERATION_PROCESSES if p != own]
    model = _demo(**{
        own: {OPTION: 2, "reaeration_override": True},
        others[0]: {OPTION: 1, "kah_20_user": 4.0},
    })
    assert _get(model, OPTION) == {own: 2, others[0]: 1, others[1]: 1}
    assert _get(model, "kah_20_user") == {own: 0.0, others[0]: 4.0, others[1]: 4.0}


def test_override_without_own_values_uses_the_defaults():
    model = _demo(DOX={OPTION: 1, "kah_20_user": 4.0}, N2={"reaeration_override": True})
    assert _get(model, OPTION) == {"DOX": 1, "N2": 10, "Carbon": 1}


def _remaining_fraction(demo, process, name, saturation, k):
    """``(c_new - c_eq) / (c0 - c_eq)`` after one step, ``c_eq = c_sat + S / k``.

    S is the sum of the terms other than the exchange with the air.
    """
    start = demo.registry.get(name).copy()
    demo.step(datetime(2026, 7, 1))
    gas = demo.model.get_process(process)
    source = (
        gas.dox_rate - gas.atm_reaeration_rate if process == "DOX"
        else gas.n2_denit_source_rate)
    end = getattr(gas, saturation) + source / k
    return (demo.registry.get(name) - end) / (start - end)


@pytest.mark.parametrize("process, name, saturation, factor", [
    ("DOX", "oxygen_dissolved", "dox_sat", 1.0), ("N2", "n2", "n2_sat", 1.034)])
def test_gases_exchange_at_related_rates(process, name, saturation, factor):
    """kah_20 = 4 1/d on DOX only: exp(-4 * f * dt) remains after 300 s."""
    demo = build_nsm1_demo(
        time_step=timedelta(seconds=300),
        process_parameters={"DOX": {OPTION: 1, "kah_20_user": 4.0, "kah_theta": 1.0}})
    k = factor * 4.0
    np.testing.assert_allclose(
        _remaining_fraction(demo, process, name, saturation, k),
        np.exp(-k * 300.0 / 86400.0), rtol=1e-9)


@pytest.mark.parametrize("process, name, saturation, factor", [
    ("DOX", "oxygen_dissolved", "dox_sat", 1.0), ("N2", "n2", "n2_sat", 1.034)])
def test_lower_limit_applies_to_every_gas(process, name, saturation, factor):
    """A limit of 6 1/d on DOX acts where the formula gives 0."""
    demo = build_nsm1_demo(
        time_step=timedelta(seconds=300),
        process_parameters={
            "DOX": {OPTION: 1, "kah_20_user": 0.0, "min_reaeration_ka": 6.0}})
    k = factor * 6.0
    np.testing.assert_allclose(
        _remaining_fraction(demo, process, name, saturation, k),
        np.exp(-k * 300.0 / 86400.0), rtol=1e-9)
    carbon = demo.model.get_process("Carbon")
    assert np.all(np.abs(np.asarray(carbon.dic_atm_exchange_rate)) > 0.0)


def test_shared_input_gives_no_missing_input_warning(caplog):
    """Inputs of option 6 given on DOX also supply N2 and Carbon."""
    demo = build_nsm1_demo(process_parameters={
        "DOX": {OPTION: 6, "velocity": 0.3, "slope": 0.001, "flow": 2.0}})
    assert "slope" not in demo.registry
    with caplog.at_level(logging.WARNING):
        demo.step(datetime(2026, 7, 1))
    messages = [r.getMessage() for r in caplog.records]
    assert [m for m in messages if "does not supply" in m] == []


def test_wind_height_comes_from_any_gas_process_before_temperature():
    """A height given on N2 is used by the three gases."""
    assert _get(_demo(N2={"wind_input_height": 5.0}), "wind_input_height") == (
        dict.fromkeys(REAERATION_PROCESSES, 5.0))
