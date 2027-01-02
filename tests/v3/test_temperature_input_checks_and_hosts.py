"""Input checks, the saved net flux, and hosts with a minimal interface.

HMS and GSSHA drive ``Temperature`` with their own registry, which holds plain
arrays and whose ``get_variable`` raises ``KeyError``, and with a model that has
no ``start_time``. ``build_nsm1_demo`` has the same interface.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.examples.nsm1_demo_setup import InMemoryRegistry

NOW = datetime(2026, 7, 1, 12)
STEP = timedelta(minutes=5)


class _HostModel:
    """Only what ``Process.init_process`` may use."""

    diagnostics = None

    def has_process(self, name) -> bool:
        return False

    def get_process(self, name):
        raise KeyError(name)


# The hand-calculated case in ``test_fluxes_match_the_report_equations``.
CASE = {
    "water_temperature": 20.0, "cloudiness": 0.3, "air_temperature": 25.0,
    "solar_radiation": 500.0, "wind_speed": 3.0,
    "atmospheric_pressure": 1013.25, "atmospheric_vapor_pressure": 15.0,
    "sediment_temperature": 15.0, "sediment_thickness": 0.1,
    "wetted_surface_area": 1.0, "volume": 2.0,
}


def _registry(n: int = 2, **changes) -> InMemoryRegistry:
    registry = InMemoryRegistry()
    for name, value in {**CASE, **changes}.items():
        registry.register(
            name, xr.DataArray(np.broadcast_to(np.array(value, float), n).copy(),
                               dims="cell"))
    return registry


def _run(registry, steps: int = 1, **settings) -> Temperature:
    process = Temperature(time_step=STEP, **settings)
    process.init_process(_HostModel(), registry)
    process.from_hotstart({})  # no skipped first call
    for i in range(steps):
        process.run(NOW + i * STEP, registry)
    return process


def test_sediment_evolves_per_cell_with_a_minimal_model_and_registry():
    """First step by hand, from equation 2.15 of ERDC/EL TR-16-1:
    dTs = alphas / (0.5 h2^2) (Tw - Ts) dt = 0.0432 / 0.005 * dT * 300/86400
    = 0.03 * (Tw - Ts), so 15 and 10 deg C under water at 20 deg C become
    15.15 and 10.3. The water is so deep that it stays at 20 deg C."""
    registry = _registry(sediment_temperature=[15.0, 10.0], volume=2e6)
    _run(registry)
    np.testing.assert_allclose(
        registry.get("sediment_temperature"), [15.15, 10.3], rtol=1e-9)

    _run(registry, steps=50)
    sediment = registry.get("sediment_temperature").values
    assert (sediment > [16.0, 12.0]).all() and sediment[0] > sediment[1]


def test_fluxes_match_the_report_equations():
    """Equations 2.1 to 2.16 of ERDC/EL TR-16-1, evaluated by hand for
    ``CASE`` with f(u) = (4.59 + 0.2295 * 3^2) 1e-6, Lv = 2452284.2 J/kg,
    rho_w = 998.2067 kg/m3 and e_s = 23.3565 mb. The wind function is at the
    height of the wind, 2 m.

    The saved fluxes are means over the step. In 20,000 m of water the
    temperature changes by 1e-6 deg C, so they are the fluxes at 20 deg C."""
    f = (4.59 + 0.2295 * 9.0) * 1e-6
    expected = {
        "q_longwave_down": 0.937e-5 * (1 + 0.17 * 0.09) * 5.67e-8 * 298.15**6,
        "q_longwave_up": 0.97 * 5.67e-8 * 293.15**4,
        "q_latent": 0.622 / 1013.25 * 2452284.2 * 998.2067 * (23.3565 - 15) * f,
        "q_sensible": 1005.0 * 998.2067 * 5.0 * f,
        "q_sediment": 1600 * 1673 * 0.0432 / 86400 / 0.05 * -5.0,
        "q_solar": 500.0,
        "q_net": 288.695,
    }
    registry = _registry(volume=2e4)
    process = _run(registry, wind_function_height=2.0)
    for name, value in expected.items():
        assert float(getattr(process, name)[0]) == pytest.approx(value, rel=1e-5)
    # 2e4 m of water, cp = 4182 J/kg/C at 20 deg C, 300 s.
    assert float(registry.get("water_temperature")[0]) - 20.0 == pytest.approx(
        288.695 * 300 / (2e4 * 998.2067 * 4182), rel=1e-5)


@pytest.mark.parametrize("settings", [
    {}, {"dTdt_max_per_hour": 0.1}, {"q_net_depth_skip_threshold": 0.15},
    {"q_net_depth_ramp_ref": 0.3},
])
def test_saved_q_net_is_the_heat_the_water_gained(settings):
    """q_net * area * dt = volume * rho * cp * dT, in deep, shallow and dry
    cells, with each of the three limits."""
    registry = _registry(n=3, volume=[2.0, 0.1, 0.0])
    registry.register("q_net", xr.DataArray(np.full(3, -999.0), dims="cell"))
    _run(registry, **settings)
    change = registry.get("water_temperature").values - 20.0
    gained = change * [2.0, 0.1, 0.0] * np.float64(998.2067 * 4182) / 300.0
    np.testing.assert_allclose(registry.get("q_net"), gained, rtol=1e-6,
                               atol=1e-6)


@pytest.mark.parametrize("name, value", [
    ("atmospheric_pressure", 1.0),       # atm
    ("atmospheric_pressure", 101.3),     # kPa
    ("atmospheric_pressure", 101325.0),  # Pa
    ("atmospheric_vapor_pressure", 1500.0),  # Pa
    ("atmospheric_vapor_pressure", -1.0),
    ("cloudiness", 50.0),                # percent
    ("air_temperature", 298.0),          # K
    ("water_temperature", 293.0),        # K
    ("sediment_temperature", 288.0),     # K
    ("wind_speed", -2.0),
    ("solar_radiation", np.inf),
])
def test_input_in_the_wrong_unit_raises(name, value):
    registry = _registry(**{name: [CASE[name], value]})
    with pytest.raises(ValueError, match=f"{name} is .* 1 of 2 .*index 1.*unit"):
        _run(registry)
    assert (registry.get("water_temperature")[0] == 20.0).all()


def test_extreme_weather_is_accepted():
    """World records: 870 and 1084 mb, -89 and 57 deg C; dew point 35 deg C,
    about 56 mb; and about 337 mb on the highest mountain."""
    registry = _registry(
        n=3, atmospheric_pressure=[870.0, 1084.0, 337.0],
        air_temperature=[57.0, -89.0, 20.0],
        atmospheric_vapor_pressure=[56.0, 0.0, 1.0], cloudiness=[0.0, 1.0, 0.5],
        wind_speed=[0.0, 90.0, 5.0], solar_radiation=[1400.0, -5.0, 0.0])
    _run(registry)
    assert np.isfinite(registry.get("water_temperature")).all()


def test_unused_sediment_input_is_not_checked():
    registry = _registry(sediment_temperature=np.nan)
    _run(registry, use_sediment_temperature=False)
    assert np.isfinite(registry.get("water_temperature")).all()
