"""Default rates of denitrification and pathogen loss against hand calculations."""
import math
from datetime import datetime

import pytest
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.pathogen import Pathogen

TIME = datetime(2026, 1, 1)


def _run_pathogen(parameters, **values):
    registry = InMemoryRegistry()
    for name, value in values.items():
        registry.register(name, xr.DataArray([value], dims="cell"))
    process = Pathogen(parameters=parameters)
    process.run(TIME, registry)
    return process


def _mean_over_step(loss_rate):
    """Mean of exp(-K * t) over the default step of 5 minutes, K in 1/d."""
    x = loss_rate * 300.0 / 86400.0
    return (1.0 - math.exp(-x)) / x


@pytest.mark.parametrize(
    "oxygen, expected",
    [
        (0.0, 0.1),  # 0.05 1/d * 2 mg-N/L
        (0.1, 0.05),  # half of it: 0.1 / (0.1 + 0.1)
        (8.0, 0.01 / 8.1),  # 0.1 * 0.1 / (0.1 + 8.0)
    ],
)
def test_default_denitrification_rate(oxygen, expected):
    """kdnit * NO3 * K / (K + O2), in mg-N/L/d, at 20 deg C with K = 0.1 mg-O2/L
    (Bowie and others, 1985, Table 5-4)."""
    one = xr.DataArray([1.0], dims="cell")
    process = Nitrogen()
    rate = process.nitrate_denitrification(
        dissolved_oxygen=oxygen * one,
        half_saturation_oxygen=process.KsOxdn,
        nitrate=2.0 * one,
        temperature=20.0 * one,
    )
    assert float(rate.values[0]) == pytest.approx(expected, rel=1e-12)


def test_default_light_loss_matches_chapra_example_27_1():
    """Chapra (1997, p. 509): 350 ly/d over 4 m with ke = 74.3 1/m gives
    (350 / 24) / (74.3 * 4) = 0.049 1/d.

    350 ly/d * 41840 J/m2 per ly / 86400 s/d = 169.49 W/m2. The stored rate is
    the mean over the step, with death (0.8 * 1.07^5 1/d at 25 deg C) and
    settling (1.0 / 4 1/d).
    """
    process = _run_pathogen(
        {"lambda0": 74.3, "Solid": 0.0},
        pathogen=1.0, water_temperature=25.0, depth=4.0,
        solar_radiation=169.49, poc=0.0, algae_floating=0.0,
    )
    loss = float(process.pathogen_light_death_rate.values[0])
    light = 350.0 / 24.0 / (74.3 * 4.0)
    mean = _mean_over_step(light + 0.8 * 1.07**5 + 1.0 / 4.0)
    assert loss == pytest.approx(light * mean, rel=1e-3)
    assert round(loss, 3) == 0.049


def test_default_light_loss_at_noon():
    """0.086 * 500 W/m2 = 43 1/d at the surface. With k = 0.2 + 0.052 * 1 = 0.252 1/m
    over 1 m the depth factor is (1 - exp(-0.252)) / 0.252. The stored rate is
    the mean over the step, with death (0.8 1/d) and settling (1.0 1/d)."""
    process = _run_pathogen(
        {},
        pathogen=1.0, water_temperature=20.0, depth=1.0,
        solar_radiation=500.0, poc=0.0, algae_floating=0.0,
    )
    light = 43.0 * (1.0 - math.exp(-0.252)) / 0.252
    expected = light * _mean_over_step(light + 0.8 + 1.0)
    assert float(process.pathogen_light_death_rate.values[0]) == pytest.approx(
        expected, rel=1e-12
    )


def test_default_settling_loss():
    """1.0 m/d / 2 m * 100 cfu/100mL = 50 cfu/100mL/d at the start of the step.

    The stored rate is the mean over the step, with death (0.8 1/d).
    """
    process = _run_pathogen(
        {},
        pathogen=100.0, water_temperature=20.0, depth=2.0,
        solar_radiation=0.0, poc=0.0, algae_floating=0.0,
    )
    assert float(process.pathogen_settling_rate.values[0]) == pytest.approx(
        50.0 * _mean_over_step(0.5 + 0.8), rel=1e-12
    )
