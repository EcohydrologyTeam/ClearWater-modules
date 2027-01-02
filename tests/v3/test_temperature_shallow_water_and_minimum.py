"""Shallow water without the flux ramp, and the lowest water temperature.

The expected heat is volume * density * specific heat * temperature
difference, with the class's own density and specific heat, which other tests
compare with the published equations.
"""

from __future__ import annotations

import inspect
import warnings
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.examples.nsm1_demo_setup import InMemoryRegistry

NOW = datetime(2026, 1, 15)
STEP = timedelta(minutes=5)

# A clear winter night at -20 deg C with wind.
WINTER = {
    "water_temperature": 0.05, "cloudiness": 0.1, "air_temperature": -20.0,
    "solar_radiation": 0.0, "wind_speed": 5.0, "atmospheric_pressure": 1013.0,
    "atmospheric_vapor_pressure": 1.0, "sediment_temperature": 2.0,
    "sediment_thickness": 0.1, "wetted_surface_area": 10.0, "volume": 5.0,
}


def _registry(n: int = 1, **changes) -> InMemoryRegistry:
    registry = InMemoryRegistry()
    for name, value in {**WINTER, **changes}.items():
        registry.register(
            name, xr.DataArray(np.broadcast_to(np.array(value, float), n).copy(),
                               dims="cell"))
    return registry


def _run(process, registry, steps: int = 1) -> None:
    process.from_hotstart({})
    for i in range(steps):
        process.run(NOW + i * STEP, registry)


def _quiet_run(process, registry, steps: int = 1) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        _run(process, registry, steps)


def _water(registry) -> np.ndarray:
    return np.asarray(registry.get("water_temperature"))


# ---------- flux ramp ----------


def test_flux_ramp_is_off_by_default():
    assert inspect.signature(Temperature).parameters[
        "q_net_depth_ramp_ref"].default == 0.0


def test_shallow_water_receives_the_full_flux_by_default():
    """dT = q_net dt / (depth rho cp) with the saved step-mean q_net. The
    means at 0.1 m and 1 m differ by half the change of ``x``, about 2
    percent, so 0.1 m changes nearly 10 times as much as 1 m. With a ramp of
    0.3 m it is nearly a third of that."""
    summer = dict(water_temperature=20.0, air_temperature=25.0,
                  solar_radiation=500.0, atmospheric_vapor_pressure=15.0,
                  sediment_temperature=20.0, volume=[10.0, 1.0])
    registry = _registry(2, **summer)
    process = Temperature(time_step=STEP)
    _run(process, registry)
    deep, shallow = _water(registry) - 20.0
    assert shallow == pytest.approx(10.0 * deep, rel=0.03)
    deep_flux, shallow_flux = np.asarray(process.q_net)
    assert shallow == pytest.approx(
        10.0 * deep * shallow_flux / deep_flux, rel=1e-9)

    registry = _registry(2, **summer)
    _run(Temperature(time_step=STEP, q_net_depth_ramp_ref=0.3), registry)
    ramped = _water(registry) - 20.0
    assert ramped == pytest.approx([deep, shallow / 3.0], rel=0.03)


# ---------- lowest water temperature ----------


def test_water_stays_at_zero_by_default_and_the_heat_is_counted():
    """The heat withheld is the difference between the heat budget without
    the limit and the heat that the water lost."""
    limited, free = _registry(), _registry()
    for registry in (limited, free):
        registry.register("q_net", xr.DataArray(np.zeros(1), dims="cell"))
    process = Temperature(time_step=STEP)
    _quiet_run(process, limited)
    _run(Temperature(time_step=STEP, minimum_water_temperature=None), free)

    assert _water(free)[0] < 0.0
    assert _water(limited)[0] == 0.0
    rho_cp = float(process.water_density(0.05) * process.water_specific_heat(0.05))
    withheld = -_water(free)[0] * 5.0 * rho_cp
    assert float(process.minimum_temperature_heat[0]) == pytest.approx(withheld)
    # q_net (W/m2) is the heat that left the water: 0.05 deg C in 5 m3.
    assert float(registry_value(limited, "q_net")) == pytest.approx(
        -0.05 * 5.0 * rho_cp / 10.0 / 300.0)
    assert float(registry_value(limited, "q_net") - registry_value(free, "q_net")
                 ) == pytest.approx(withheld / 10.0 / 300.0)


def registry_value(registry, name):
    return np.asarray(registry.get(name))[0]


def test_heat_accumulates_per_cell_and_is_saved_when_registered():
    """Cells: at the limit, warm, and without water."""
    registry = _registry(3, water_temperature=[0.0, 10.0, -3.0],
                         volume=[5.0, 5.0, 0.0])
    registry.register("minimum_temperature_heat",
                      xr.DataArray(np.full(3, -1.0), dims="cell"))
    process = Temperature(time_step=STEP)
    _quiet_run(process, registry)
    first = np.asarray(registry.get("minimum_temperature_heat")).copy()
    assert first[0] > 0.0 and first[1] == 0.0
    _quiet_run(process, registry, steps=3)
    total = np.asarray(process.minimum_temperature_heat)
    assert total[0] > 3.5 * first[0] and total[1] == 0.0 and total[2] == 0.0
    # Water in cell 2 is absent, so its value is not changed.
    assert _water(registry)[2] == -3.0


@pytest.mark.parametrize("limit", [-1.8, 0.0, 2.0])
def test_limit_is_the_users_value(limit):
    registry = _registry(water_temperature=limit + 0.5, volume=0.5)
    _quiet_run(Temperature(time_step=STEP, minimum_water_temperature=limit),
               registry, steps=200)
    assert _water(registry)[0] == limit


def test_none_turns_the_limit_off():
    registry = _registry()
    process = Temperature(time_step=STEP, minimum_water_temperature=None)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _run(process, registry, steps=50)
    assert _water(registry)[0] < -0.5
    assert process.minimum_temperature_heat == 0.0


def test_colder_water_from_transport_is_raised_to_the_limit():
    registry = _registry(water_temperature=-2.0, air_temperature=5.0,
                         atmospheric_vapor_pressure=6.0, solar_radiation=300.0)
    process = Temperature(time_step=STEP)
    _quiet_run(process, registry)
    assert _water(registry)[0] == 0.0
    assert process.minimum_temperature_heat[0] > 0.0


def test_water_warms_again_from_the_limit():
    registry = _registry(water_temperature=0.0, air_temperature=10.0,
                         solar_radiation=500.0, atmospheric_vapor_pressure=8.0)
    process = Temperature(time_step=STEP)
    _run(process, registry)
    assert _water(registry)[0] > 0.0
    assert process.minimum_temperature_heat == 0.0


def test_one_warning_per_run():
    process = Temperature(time_step=STEP)
    for _ in range(2):  # init_process starts a new run
        process.init_process(None, _registry())
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _run(process, _registry(), steps=5)
        messages = [str(w.message) for w in caught
                    if "minimum_water_temperature" in str(w.message)]
        assert len(messages) == 1
        assert "Ice is not simulated" in messages[0]


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_limit_that_is_not_finite_is_rejected(value):
    with pytest.raises(ValueError, match="minimum_water_temperature"):
        Temperature(minimum_water_temperature=value)


def test_plain_arrays_give_the_same_result():
    """HMS and GSSHA hold NumPy arrays in their registries."""
    labeled, plain = _registry(2, volume=[5.0, 0.5]), InMemoryRegistry()
    for name in WINTER:
        plain.register(name, np.asarray(labeled.get(name)).copy())
    a, b = Temperature(time_step=STEP), Temperature(time_step=STEP)
    _quiet_run(a, labeled, steps=3)
    _quiet_run(b, plain, steps=3)
    np.testing.assert_array_equal(_water(labeled), _water(plain))
    np.testing.assert_array_equal(np.asarray(a.minimum_temperature_heat),
                                  np.asarray(b.minimum_temperature_heat))
