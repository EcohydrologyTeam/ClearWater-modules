"""Height of the wind in the wind function of ``Temperature``, and the default
limit on the rate of change."""

from __future__ import annotations

import inspect

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3 import Temperature


# ---------- height of the wind function ----------


def test_default_heights():
    """Wind measured at 2 m, and a wind function for wind at 7 m."""
    t = Temperature()
    assert (t.wind_input_height, t.wind_function_height) == (2.0, 7.0)


def test_2_m_wind_is_converted_to_7_m():
    """ln(7 / 0.001) / ln(2 / 0.001) = 8.853665 / 7.600902 = 1.164818."""
    t = Temperature()
    assert t._compute_effective_wind(3.0) == pytest.approx(3.494453, rel=1e-6)
    # Wind is stronger farther from the water.
    assert Temperature(wind_input_height=10.0)._compute_effective_wind(3.0) < 3.0


@pytest.mark.parametrize("height", [2.0, 7.0])
def test_wind_at_the_height_of_the_function_is_not_changed(height):
    t = Temperature(wind_input_height=height, wind_function_height=height)
    assert t._compute_effective_wind(3.7) == 3.7


@pytest.mark.parametrize("height, wind, value, w_per_m2_mmhg", [
    # (4.59 + 0.2295 W^2) for W = wind, and the published form 9.2 + 0.46 W^2
    (2.0, 1.0, 4.8195, 9.660),
    (2.0, 3.0, 6.6555, 13.340),
    (2.0, 6.0, 12.8520, 25.760),
    # the same for W = 1.164818 * wind = 1.164818, 3.494453 and 6.988906
    (7.0, 1.0, 4.901386, 9.824),
    (7.0, 3.0, 7.392473, 14.817),
    (7.0, 6.0, 15.799890, 31.669),
])
def test_wind_function_by_hand(height, wind, value, w_per_m2_mmhg):
    """f(W) in 1e-6 m/s for a wind measured at 2 m. Times
    0.622 / P * Lv * rho_w * 1.33322 mb/mmHg (20 deg C, 1013.25 mb) it is the
    function of Brady, Graves and Geyer (1969) in W/m2/mmHg."""
    f = Temperature(wind_function_height=height).wind_function(wind, 1.0)
    assert f * 1e6 == pytest.approx(value, rel=1e-6)
    assert (f * 0.622 / 1013.25 * 2.45228e6 * 998.207 * 1.33322
            == pytest.approx(w_per_m2_mmhg, rel=1e-3))


def test_richardson_number_uses_the_wind_at_2_m_for_any_function_height():
    density = {"density_air_sat": xr.DataArray([1.19]),
               "density_air": xr.DataArray([1.20])}
    wind = xr.DataArray([3.0])
    at_2, at_7 = (
        Temperature(use_richardson_stability=True, wind_function_height=height)
        ._stability_function(wind, **density) for height in (2.0, 7.0))
    assert float(at_2[0]) != 1.0
    assert float(at_7[0]) == float(at_2[0])


@pytest.mark.parametrize("height", [0.0, -1.0, np.nan, np.inf, 0.0005])
def test_height_that_is_not_possible_is_rejected(height):
    with pytest.raises(ValueError, match="wind_function_height"):
        Temperature(wind_function_height=height)


# ---------- limit on the rate of change ----------


def test_rate_of_change_is_not_limited_by_default():
    assert inspect.signature(Temperature).parameters[
        "dTdt_max_per_hour"].default == float("inf")
