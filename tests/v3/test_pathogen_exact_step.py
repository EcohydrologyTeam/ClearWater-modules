"""Exact first-order step of Pathogen against hand calculations.

With kdx = 0.8 1/d at 20 deg C, 500 W/m2, an extinction of 0.2 1/m, a depth of
0.5 m and the default ``apx`` and ``vx``, the loss rates are

    death      0.8 1/d
    light      0.086 * 500 * (1 - exp(-0.1)) / 0.1 = 40.919910244537384 1/d
    settling   1.0 / 0.5 = 2.0 1/d
    K          43.719910244537384 1/d
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry
from clearwater_modules_v3.processes.pathogen import Pathogen

TIME = datetime(2026, 1, 1)
DEATH, LIGHT, SETTLING = 0.8, 40.919910244537384, 2.0
PARAMETERS = {"lambda0": 0.2, "Solid": 0.0}


def _run(parameters, seconds, steps=1, **values):
    """Run Pathogen and return (process, state in the first cell)."""
    registry = InMemoryRegistry()
    values = {
        "pathogen": 1000.0, "water_temperature": 20.0, "depth": 0.5,
        "solar_radiation": 500.0, "poc": 0.0, "algae_floating": 0.0, **values,
    }
    for name, value in values.items():
        registry.register(name, xr.DataArray([value], dims="cell"))
    process = Pathogen(parameters=parameters, time_step=timedelta(seconds=seconds))
    for _ in range(steps):
        process.run(TIME, registry)
    return process, float(registry.get("pathogen").values[0])


def _stored_rates(process):
    return [
        float(np.asarray(getattr(process, name)).ravel()[0])
        for name in (
            "pathogen_natural_death_rate",
            "pathogen_light_death_rate",
            "pathogen_settling_rate",
        )
    ]


@pytest.mark.parametrize(
    "seconds, expected",
    [
        # 1000 * exp(-K * seconds / 86400)
        (60, 970.0952186158579),
        (900, 634.1842626262438),
        (3600, 161.75653786419415),
    ],
)
def test_one_step_equals_the_analytical_solution(seconds, expected):
    _, px = _run(PARAMETERS, seconds)
    assert px == pytest.approx(expected, rel=1e-13)


@pytest.mark.parametrize("seconds", [60, 900, 3600])
def test_one_hour_does_not_depend_on_the_time_step(seconds):
    _, px = _run(PARAMETERS, seconds, steps=3600 // seconds)
    assert px == pytest.approx(161.75653786419415, rel=1e-12)


@pytest.mark.parametrize("seconds", [60, 900, 3600])
def test_stored_rates_sum_to_the_change_in_proportion(seconds):
    process, px = _run(PARAMETERS, seconds)
    rates = _stored_rates(process)
    assert sum(rates) * seconds / 86400 == pytest.approx(1000.0 - px, rel=1e-12)
    # Each pathway has the same share of the loss as of K.
    total = DEATH + LIGHT + SETTLING
    for rate, coefficient in zip(rates, (DEATH, LIGHT, SETTLING)):
        assert rate / sum(rates) == pytest.approx(coefficient / total, rel=1e-13)


@pytest.mark.parametrize(
    "k_dt, expected",
    [
        # 1000 * exp(-k_dt)
        (0.1, 904.8374180359595),
        (1.0, 367.87944117144235),
        (5.0, 6.737946999085467),
        (50.0, 1.9287498479639178e-19),
    ],
)
def test_long_steps_are_not_clipped(k_dt, expected):
    """Death alone, at 20 deg C, with a step of one day, so K * dt is kdx_20."""
    process, px = _run({"kdx_20": k_dt, "apx": 0.0, "vx": 0.0}, 86400)
    assert px > 0.0
    assert px == pytest.approx(expected, rel=1e-13)
    assert process.diagnostics.clip_events == {}
    assert sum(_stored_rates(process)) == pytest.approx(1000.0 - px, rel=1e-13)


def test_rates_keep_their_digits_for_a_very_small_loss():
    """K * dt = 1e-12: the mean rate is K * PX * (1 - K * dt / 2)."""
    process, _ = _run({"kdx_20": 1e-12, "apx": 0.0, "vx": 0.0}, 86400)
    assert _stored_rates(process)[0] == pytest.approx(1e-9, rel=1e-11)


def test_no_loss_leaves_the_state_and_gives_zero_rates():
    process, px = _run({"kdx_20": 0.0, "apx": 0.0, "vx": 0.0}, 3600)
    assert px == 1000.0
    assert _stored_rates(process) == [0.0, 0.0, 0.0]


def test_cell_without_water_keeps_its_state():
    process, px = _run(PARAMETERS, 3600, depth=0.0)
    assert px == 1000.0
    assert _stored_rates(process) == [0.0, 0.0, 0.0]


def test_cell_without_water_and_without_a_value_has_zero_rates():
    process, _ = _run(PARAMETERS, 3600, depth=0.0, pathogen=np.nan)
    assert _stored_rates(process) == [0.0, 0.0, 0.0]


def test_rates_at_the_start_of_the_step_are_returned_by_rate():
    """``rate`` is the instantaneous change, -K * PX, for any time step."""
    one = xr.DataArray([1.0], dims="cell")
    process = Pathogen(parameters=PARAMETERS, time_step=timedelta(hours=1))
    rate = process.rate(1000.0 * one, 20.0 * one, 0.5 * one, 500.0 * one,
                        0.0, 0.0, 0.0)
    assert float(rate.values[0]) == pytest.approx(
        -1000.0 * (DEATH + LIGHT + SETTLING), rel=1e-13
    )
