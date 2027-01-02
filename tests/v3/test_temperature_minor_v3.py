"""Unit tests of ``Temperature``: mixing ratio, missing values, disabled
sediment exchange and cells without water.
"""
from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.temperature import Temperature


@pytest.fixture(scope="module")
def temperature_module() -> Temperature:
    """Stub Temperature instance.

    Wind parameters are arbitrary stub values; none of the methods
    exercised in this file depend on the specific wind coefficients.
    """
    return Temperature(0.3, 1.5, 3.0)


# ---------- mixing_ratio_air ----------


def test_mixing_ratio_air_below_at_and_above_the_air_pressure(
    temperature_module: Temperature,
) -> None:
    """``mixing_ratio_air`` for an ordinary vapor pressure, for a vapor
    pressure equal to the air pressure, for one above it, and for an array
    with all three."""
    # 1. Normal case: e_air = 20 mb, P_air = 1013 mb returns the
    # standard formula value to floating-point precision.
    e_normal = 20.0
    P_normal = 1013.0
    expected_normal = 0.622 * e_normal / (P_normal - e_normal)
    result_normal = float(
        temperature_module.mixing_ratio_air(e_normal, P_normal)
    )
    assert result_normal == pytest.approx(
        expected_normal, rel=1e-12, abs=1e-15
    ), (
        f"normal case: mixing_ratio_air({e_normal}, {P_normal}) "
        f"= {result_normal}; expected {expected_normal}"
    )

    # 2. Equality case: e_air == P_air -> denom == 0, guard returns 0.0.
    result_eq = float(temperature_module.mixing_ratio_air(1013.0, 1013.0))
    assert result_eq == 0.0, (
        f"equal pressures: got {result_eq}; expected 0.0"
    )

    # 3. e_air > P_air -> 0.0, not a negative mixing ratio.
    result_neg = float(temperature_module.mixing_ratio_air(1100.0, 1013.0))
    assert result_neg == 0.0, (
        f"vapor pressure above air pressure: got {result_neg}; "
        "expected 0.0. A value of about -7.86 is the formula without the "
        "check for a negative denominator."
    )
    assert result_neg >= 0.0, (
        f"mixing_ratio_air returned a negative value ({result_neg}); "
        "expected 0.0."
    )

    # 4. Vectorized mixed case: a DataArray with cells in normal /
    # equality / e>P regimes returns [normal, 0.0, 0.0].
    e_vec = xr.DataArray(np.array([20.0, 1013.0, 1100.0]))
    P_vec = xr.DataArray(np.array([1013.0, 1013.0, 1013.0]))
    out = temperature_module.mixing_ratio_air(e_vec, P_vec)
    out_np = np.asarray(out)
    expected_vec = np.array([expected_normal, 0.0, 0.0])
    np.testing.assert_allclose(
        out_np,
        expected_vec,
        rtol=1e-12,
        atol=1e-15,
        err_msg=(
            "vectorized mixing_ratio_air result does not match "
            "[normal, 0.0, 0.0]; check that "
            "the divide-safe denominator and outer ``> 0.0`` guard are "
            "consistent."
        ),
    )
    assert out_np[2] >= 0.0, (
        "Array input: the e>P cell produced a "
        "negative value."
    )


# ---------- water_specific_heat with NaN ----------


def test_water_specific_heat_propagates_nan(
    temperature_module: Temperature,
) -> None:
    """``water_specific_heat(NaN)`` is NaN.

    ``np.select`` evaluates every comparison with NaN as False and would
    return its default, 4178.0, which would hide a missing value.
    """
    result_scalar = temperature_module.water_specific_heat(np.nan)
    assert np.isnan(result_scalar), (
        "water_specific_heat(NaN) returned "
        f"{result_scalar!r}; expected NaN. A finite return value "
        "(typically 4178.0) is the default of ``np.select``."
    )

    # Vectorized case: NaN cells must remain NaN, finite cells must
    # return the calibrated lookup value.
    temperatures = xr.DataArray(np.array([np.nan, 12.0, 22.0]))
    result_vec = temperature_module.water_specific_heat(temperatures)
    result_np = np.asarray(result_vec)
    assert np.isnan(result_np[0]), (
        "Array input: the NaN cell returned a finite value."
    )
    assert result_np[1] == pytest.approx(4186.0)
    assert result_np[2] == pytest.approx(4180.0)


# ---------- flux_sediment when disabled ----------


def test_flux_sediment_disabled_returns_dataarray_zeros(
    temperature_module: Temperature,
) -> None:
    """``flux_sediment`` with ``use_sediment_temperature=False`` returns a
    DataArray of zeros with the shape of ``water_temperature``."""
    disabled = Temperature(0.3, 1.5, 3.0, use_sediment_temperature=False)
    water_temperature = xr.DataArray(np.array([20.0, 21.0, 22.0]))
    sediment_temperature = xr.DataArray(np.array([15.0, 15.0, 15.0]))
    sediment_thickness = xr.DataArray(np.array([0.1, 0.1, 0.1]))

    result = disabled.flux_sediment(
        water_temperature=water_temperature,
        sediment_temperature=sediment_temperature,
        sediment_thickness=sediment_thickness,
    )

    assert isinstance(result, xr.DataArray), (
        f"flux_sediment(disabled) returned "
        f"{type(result).__name__}, expected xr.DataArray. The disabled "
        "branch must return ``xr.zeros_like(water_temperature)`` rather "
        "than the Python float 0.0."
    )
    assert result.shape == water_temperature.shape, (
        f"shape: got {result.shape}, expected "
        f"{water_temperature.shape}."
    )
    np.testing.assert_array_equal(
        np.asarray(result),
        np.zeros_like(np.asarray(water_temperature)),
        err_msg="disabled branch must return zeros.",
    )


# ---------- cells without water ----------


def test_temperature_change_is_zero_at_zero_volume() -> None:
    """``temperature_change`` is 0 in a cell with no water, without a division
    by zero."""
    process = Temperature(0.3, 1.5, 3.0, use_sediment_temperature=False,
                          dTdt_max_per_hour=float("inf"))

    water_temperature = xr.DataArray(np.array([20.0, 20.0, 20.0]))
    surface_area = xr.DataArray(np.array([10.0, 10.0, 10.0]))
    volume = xr.DataArray(np.array([100.0, 0.0, 100.0]))
    cloudiness = xr.DataArray(np.array([0.0, 0.0, 0.0]))
    air_temperature = xr.DataArray(np.array([25.0, 25.0, 25.0]))
    solar_flux = xr.DataArray(np.array([200.0, 200.0, 200.0]))
    wind_speed = xr.DataArray(np.array([3.0, 3.0, 3.0]))
    sediment_temperature = xr.DataArray(np.array([15.0, 15.0, 15.0]))
    sediment_thickness = xr.DataArray(np.array([0.1, 0.1, 0.1]))
    atmospheric_pressure = xr.DataArray(np.array([1013.0, 1013.0, 1013.0]))
    atmospheric_vapor_pressure = xr.DataArray(np.array([20.0, 20.0, 20.0]))

    with np.errstate(divide="raise", invalid="raise"):
        delta = process.temperature_change(
            water_temperature=water_temperature,
            surface_area=surface_area,
            volume=volume,
            cloudiness=cloudiness,
            air_temperature=air_temperature,
            solar_flux=solar_flux,
            wind_speed=wind_speed,
            sediment_temperature=sediment_temperature,
            sediment_thickness=sediment_thickness,
            atmospheric_pressure=atmospheric_pressure,
            atmospheric_vapor_pressure=atmospheric_vapor_pressure,
        )

    delta_np = np.asarray(delta)

    # Outer cells (volume = 100) must produce finite, nonzero deltas.
    assert np.isfinite(delta_np[0]), (
        f"unexpected non-finite delta on wet cell 0: {delta_np[0]!r}."
    )
    assert np.isfinite(delta_np[2]), (
        f"unexpected non-finite delta on wet cell 2: {delta_np[2]!r}."
    )

    assert delta_np[1] == 0.0
