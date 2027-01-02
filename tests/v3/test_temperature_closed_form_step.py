"""The time step of ``Temperature``: a linearized heat budget, solved exactly.

With K = -d(q_net)/dT, C = rho_w cp depth (J/m2/deg C) and x = K dt / C, the
step is T + q_net dt / C * (1 - exp(-x)) / x. The expected values here come
from that formula written out, from a difference of ``flux_net``, or from an
explicit integration with a very short step.
"""

from __future__ import annotations

import warnings
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.examples.nsm1_demo_setup import InMemoryRegistry

NOW = datetime(2026, 7, 1)

SUMMER = {
    "cloudiness": 0.1, "air_temperature": 25.0, "solar_flux": 600.0,
    "wind_speed": 3.0, "atmospheric_pressure": 1013.0,
    "atmospheric_vapor_pressure": 16.0, "sediment_temperature": 20.0,
    "sediment_thickness": 0.1,
}
# Warm humid air over cold water in light wind: with the stability function
# the heat from condensation grows as the water warms, and K is negative.
CONDENSING = {
    "cloudiness": 0.5, "air_temperature": 6.0, "solar_flux": 0.0,
    "wind_speed": 1.0, "atmospheric_pressure": 1013.0,
    "atmospheric_vapor_pressure": 30.0, "sediment_temperature": 5.0,
    "sediment_thickness": 0.0,
}


def _process(seconds=900, **settings) -> Temperature:
    return Temperature(time_step=timedelta(seconds=seconds), **settings)


def _change(process, water_temperature, depth, weather=SUMMER):
    return process.temperature_change(
        water_temperature=np.asarray(water_temperature, float),
        surface_area=1.0, volume=np.asarray(depth, float), **weather)


def _heat_capacity(process, water_temperature, depth):
    """rho_w cp depth in J/m2/deg C."""
    return depth * process.water_density(water_temperature) * (
        process.water_specific_heat(water_temperature))


def _difference_slope(process, water_temperature, weather, h=1e-3):
    """Centered difference of every flux over 2 h (W/m2/deg C)."""
    low, high = (
        process.flux_components(water_temperature=water_temperature + d, **weather)
        for d in (-h, h))
    return {name: (high[name] - low[name]) / (2 * h) for name in low}


def _equilibrium(process, weather=SUMMER):
    """Temperature (deg C) where ``flux_net`` is zero, by bisection."""
    low, high = -40.0, 90.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if process.flux_net(water_temperature=middle, **weather) > 0.0:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def _registry(depth, water_temperature, weather=SUMMER, **extra):
    depth = np.atleast_1d(np.asarray(depth, float))
    registry = InMemoryRegistry()
    values = {**weather, "water_temperature": water_temperature,
              "wetted_surface_area": 1.0, "volume": depth, **extra}
    values["solar_radiation"] = values.pop("solar_flux")
    for name, value in values.items():
        registry.register(name, xr.DataArray(
            np.broadcast_to(np.asarray(value, float), depth.shape).copy(),
            dims="cell"))
    return registry


def _run(process, registry, steps=1):
    """Water temperature at the start and after each step."""
    process.from_hotstart({})
    temperatures = [np.array(registry.get("water_temperature"), float)]
    for i in range(steps):
        process.run(NOW + i * process.time_step, registry)
        temperatures.append(np.array(registry.get("water_temperature"), float))
    return np.array(temperatures)


# ---------- heat exchange coefficient ----------


@pytest.mark.parametrize("stability, water, air, wind, vapor", [
    (False, 1.0, -10.0, 5.0, 2.0),
    (False, 20.0, 25.0, 3.0, 16.0),
    (False, 40.0, 30.0, 0.0, 20.0),
    (True, 20.0, 25.0, 3.0, 16.0),    # stable air
    (True, 25.0, 15.0, 3.0, 10.0),    # unstable air
    (True, 30.0, 10.0, 0.5, 8.0),     # at the limit Ri = -1
    (True, 20.0, 25.0, 0.0, 16.0),    # no wind
    (True, 5.0, 6.0, 1.0, 30.0),      # condensation
])
def test_slopes_are_the_derivatives_of_the_fluxes(
        stability, water, air, wind, vapor):
    weather = {**SUMMER, "air_temperature": air, "wind_speed": wind,
               "atmospheric_vapor_pressure": vapor}
    process = _process(use_richardson_stability=stability)
    slopes = process._flux_slopes(
        water, air, wind, weather["atmospheric_pressure"], vapor, 0.1)
    expected = _difference_slope(process, water, weather)
    for name in ("q_sensible", "q_latent", "q_longwave_up", "q_sediment", "q_net"):
        assert float(slopes[name]) == pytest.approx(
            float(expected[name]), rel=1e-5, abs=1e-5), name
    assert expected["q_solar"] == expected["q_longwave_down"] == 0.0


def test_slopes_of_back_radiation_and_sediment_by_hand():
    """4 * 0.97 * 5.67e-8 * 293.15^3 = 5.5424, and
    -1600 * 1673 * 0.0432 / 86400 / 0.05 = -26.768 W/m2/deg C."""
    slopes = _process()._flux_slopes(20.0, 25.0, 3.0, 1013.0, 16.0, 0.1)
    assert float(slopes["q_longwave_up"]) == pytest.approx(5.5424, rel=1e-4)
    assert float(slopes["q_sediment"]) == pytest.approx(-26.768, rel=1e-6)


# ---------- the step ----------


@pytest.mark.parametrize("depth, seconds", [
    (10.0, 30), (1.0, 300), (0.05, 900), (0.01, 900), (0.003, 900)])
def test_step_is_the_solution_of_the_linear_budget(depth, seconds):
    """Cooling water, so the tangent is used as it is."""
    process = _process(seconds)
    water = 38.0
    net = float(process.flux_net(water_temperature=water, **SUMMER))
    k = -float(_difference_slope(process, water, SUMMER)["q_net"])
    assert net < 0.0
    x = k * seconds / float(_heat_capacity(process, water, depth))
    expected = net / k * (1.0 - np.exp(-x))
    assert float(_change(process, water, depth)) == pytest.approx(
        expected, rel=1e-6)


def test_short_step_is_the_explicit_step_to_second_order():
    """The difference from q_net dt / C is -q_net dt / C * x / 2, so it falls
    by 4 when the step is halved."""
    water, depth = 15.0, 0.5
    differences = []
    for seconds in (240, 120, 60):
        process = _process(seconds)
        capacity = float(_heat_capacity(process, water, depth))
        explicit = float(process.flux_net(
            water_temperature=water, **SUMMER)) * seconds / capacity
        difference = float(_change(process, water, depth)) - explicit
        x = -float(_difference_slope(process, water, SUMMER)["q_net"]
                   ) * seconds / capacity
        assert difference == pytest.approx(-explicit * x / 2.0, rel=x)
        differences.append(difference)
    ratios = np.array(differences[:-1]) / differences[1:]
    assert ratios == pytest.approx([4.0, 4.0], rel=0.01)


@pytest.mark.parametrize("x", [0.1, 1.0, 10.0, 100.0])
@pytest.mark.parametrize("start", [-15.0, 15.0])
def test_water_approaches_equilibrium_from_one_side(x, start):
    """Constant weather, starting 15 deg C below and above equilibrium. The
    depth gives K dt / C = x at the equilibrium temperature."""
    process = _process(900, evolve_sediment_temperature=False)
    equilibrium = _equilibrium(process)
    k = -float(_difference_slope(process, equilibrium, SUMMER)["q_net"])
    depth = k * 900.0 / (x * float(_heat_capacity(process, equilibrium, 1.0)))
    water = _run(process, _registry(depth, equilibrium + start), steps=60)[:, 0]
    distance = (water - equilibrium) * np.sign(start)
    assert distance.min() > -1e-4  # not past equilibrium
    assert np.diff(distance).max() < 1e-6  # never away from it
    assert distance[-1] < 15.0 * np.exp(-0.5 * 60 * min(x, 1.0))


@pytest.mark.parametrize("x", [0.1, 1.0, 3.0])
def test_distance_to_equilibrium_falls_by_exp_minus_x(x):
    """Starting 0.01 deg C from equilibrium, where the budget is linear."""
    process = _process(900, evolve_sediment_temperature=False)
    equilibrium = _equilibrium(process)
    k = -float(_difference_slope(process, equilibrium, SUMMER)["q_net"])
    depth = k * 900.0 / (x * float(_heat_capacity(process, equilibrium, 1.0)))
    water = _run(process, _registry(depth, equilibrium + 0.01))[:, 0]
    assert (water[1] - equilibrium) / 0.01 == pytest.approx(np.exp(-x), rel=1e-2)


@pytest.mark.parametrize("seconds", [30, 300, 900, 3600])
@pytest.mark.parametrize("initial", [1.0, 15.0, 45.0])
@pytest.mark.parametrize("wind", [0.0, 3.0, 12.0])
def test_water_stays_between_start_and_equilibrium_at_any_depth(
        seconds, initial, wind):
    weather = {**SUMMER, "wind_speed": wind}
    process = _process(seconds, evolve_sediment_temperature=False)
    equilibrium = _equilibrium(process, weather)
    depths = [0.001, 0.005, 0.01, 0.1, 1.0, 10.0]
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # a long step gives no warning
        water = _run(process, _registry(depths, initial, weather), steps=40)
    low, high = sorted((initial, equilibrium))
    assert water.min() >= low - 1e-4
    assert water.max() <= high + 1e-4
    toward = np.sign(equilibrium - initial) * np.diff(water, axis=0)
    assert toward.min() > -1e-4


def test_warming_water_does_not_follow_the_tangent_past_equilibrium():
    """Evaporation grows faster than linearly, so the tangent at 5 deg C
    meets zero far above the equilibrium temperature."""
    process = _process(3600)
    equilibrium = _equilibrium(process)
    net = float(process.flux_net(water_temperature=5.0, **SUMMER))
    k = -float(_difference_slope(process, 5.0, SUMMER)["q_net"])
    assert 5.0 + net / k > equilibrium + 3.0
    end = 5.0 + float(_change(process, 5.0, 0.001))
    assert 5.0 < end <= equilibrium + 1e-4


def test_diurnal_cycle_agrees_with_an_explicit_solution_with_a_short_step():
    """Water of 0.05 and 1 m through one summer day at 300 s, against a 5 s
    explicit integration of the same fluxes with the same weather, which is
    constant over each 300 s."""
    step, short = 300, 5
    process = _process(step)
    water, sediment = np.array([18.0, 22.0]), np.array([20.0, 20.0])
    registry = _registry([0.05, 1.0], water)
    process.from_hotstart({})
    largest = np.zeros(2)
    for i in range(86400 // step):
        hour = i * step / 3600.0
        weather = {
            **SUMMER,
            "air_temperature": 25 + 6 * np.sin(2 * np.pi * (hour - 9) / 24),
            "solar_flux": max(0.0, 900 * np.sin(np.pi * (hour - 6) / 12)),
        }
        registry.get("air_temperature")[:] = weather["air_temperature"]
        registry.get("solar_radiation")[:] = weather["solar_flux"]
        process.run(NOW + i * process.time_step, registry)
        for _ in range(step // short):
            net = process.flux_net(water_temperature=water, **{
                **weather, "sediment_temperature": sediment})
            # 0.0432 m2/day / (0.5 * 0.1^2 m2) / 86400 s/day = 1e-4 1/s
            new_sediment = sediment + 1e-4 * (water - sediment) * short
            water = water + net * short / _heat_capacity(
                process, water, np.array([0.05, 1.0]))
            sediment = new_sediment
        error = np.abs(np.asarray(registry.get("water_temperature")) - water)
        largest = np.maximum(largest, error)
    assert largest[0] < 0.15 and largest[1] < 0.01


# ---------- stability function ----------


def test_step_is_explicit_where_the_slope_is_not_negative():
    process = _process(1, use_richardson_stability=True)
    slope = float(_difference_slope(process, 5.0, CONDENSING)["q_net"])
    assert slope > 0.0
    net = float(process.flux_net(water_temperature=5.0, **CONDENSING))
    assert float(_change(process, 5.0, 0.5, CONDENSING)) == pytest.approx(
        net / float(_heat_capacity(process, 5.0, 0.5)), rel=1e-12)


@pytest.mark.parametrize("seconds", [300, 3600])
def test_stability_function_does_not_take_water_past_equilibrium(seconds):
    """Random weather, with steps of the stability function and slopes of
    both signs, in 0.001 m of water."""
    rng = np.random.default_rng(3)
    n = 5000
    weather = {
        "cloudiness": rng.uniform(0, 1, n), "air_temperature": rng.uniform(-20, 40, n),
        "solar_flux": rng.uniform(0, 900, n), "wind_speed": rng.uniform(0, 8, n),
        "atmospheric_pressure": np.full(n, 1013.0),
        "atmospheric_vapor_pressure": rng.uniform(0, 35, n),
        "sediment_temperature": rng.uniform(0, 30, n),
        "sediment_thickness": np.full(n, 0.1)}
    water = rng.uniform(0, 40, n)
    process = _process(seconds, use_richardson_stability=True)
    with np.errstate(invalid="ignore"):  # powers in the branches not used
        start = process.flux_net(water_temperature=water, **weather)
        new = water + process.temperature_change(
            water_temperature=water, surface_area=np.ones(n),
            volume=np.full(n, 0.001), **weather)
        end = process.flux_net(water_temperature=new, **weather)
    # The flux has not changed sign, apart from rounding at equilibrium.
    assert (end * np.sign(start) >= -2e-6 * np.abs(start)).all()


# ---------- saved fluxes ----------


@pytest.mark.parametrize("seconds", [30, 900, 3600])
@pytest.mark.parametrize("initial", [5.0, 38.0])
def test_saved_fluxes_are_means_over_the_step(seconds, initial):
    """``q_net`` is the heat gained by the water, the components add up to
    it, and ``q_sediment`` is the heat lost by the sediment, which has
    1600 kg/m3 * 1673 J/kg/deg C * 0.1 m = 267680 J/m2/deg C."""
    depths = np.array([0.002, 0.05, 2.0])
    process = _process(seconds)
    registry = _registry(depths, initial)
    water = _run(process, registry)
    gained = (water[1] - water[0]) * _heat_capacity(process, initial, depths)
    np.testing.assert_allclose(process.q_net * seconds, gained, rtol=1e-9)
    total = (
        process.q_sensible + process.q_solar + process.q_sediment
        + process.q_longwave_down - process.q_longwave_up - process.q_latent)
    np.testing.assert_allclose(total, process.q_net, rtol=1e-9, atol=1e-9)
    lost = (20.0 - registry.get("sediment_temperature")) * 267680.0
    np.testing.assert_allclose(process.q_sediment * seconds, lost, rtol=1e-9)


def test_sediment_under_water_held_at_the_minimum_exchanges_with_that_water():
    """0.005 m of water at 0 deg C in freezing weather for 900 s. Without the
    limit it would cool far below 0. The sediment at 4 deg C loses
    1e-4 1/s * 900 s * (4 - 0) = 0.36 deg C to water at 0 deg C, and the heat
    withheld is the loss of water at 0 deg C."""
    winter = {**SUMMER, "air_temperature": -15.0, "solar_flux": 0.0,
              "atmospheric_vapor_pressure": 1.0, "sediment_temperature": 4.0}
    process = _process(900)
    registry = _registry(0.005, 0.0, winter)
    net = float(process.flux_net(water_temperature=0.0, **winter))
    assert net < 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        _run(process, registry)
    assert float(registry.get("water_temperature")[0]) == 0.0
    assert float(registry.get("sediment_temperature")[0]) == pytest.approx(3.64)
    assert float(process.minimum_temperature_heat[0]) == pytest.approx(-net * 900)
    assert float(process.q_net[0]) == pytest.approx(0.0, abs=1e-9)


# ---------- hosts ----------


def test_plain_arrays_give_the_same_result():
    """HMS and GSSHA hold NumPy arrays in their registries."""
    labeled = _registry([1.0, 0.002, 0.0], [20.0, 5.0, 7.0])
    plain = InMemoryRegistry()
    for name in (*SUMMER, "solar_radiation", "water_temperature",
                 "wetted_surface_area", "volume"):
        if name != "solar_flux":
            plain.register(name, np.asarray(labeled.get(name)).copy())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a = _run(_process(), labeled, steps=3)
        b = _run(_process(), plain, steps=3)
    np.testing.assert_array_equal(a, b)
    assert (a[:, 2] == 7.0).all()  # no water
