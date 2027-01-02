"""Air mixing ratio of ``Temperature``, including vapor pressures at or above
the air pressure.

The mass mixing ratio of water vapor in air (kg/kg) is

    r = 0.622 * e_air / (P_air - e_air)

with the vapor pressure ``e_air`` and the air pressure ``P_air`` in mb. The
denominator is zero at ``e_air == P_air`` and negative for
``e_air > P_air``, which wrong units or sensor noise in the forcing can
produce. ``mixing_ratio_air`` returns 0.0 in both cases. A negative mixing
ratio would give a wrong sign or a near-singular value in the
``(1 + r) / (1 + 1.61 r)`` factor of ``density_air``.
"""
from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.temperature import Temperature


@pytest.fixture(scope="module")
def temperature_module() -> Temperature:
    """Stub Temperature instance.

    The mixing-ratio method does not depend on wind or sediment
    parameters, so any valid stub values for the constructor are fine.
    """
    return Temperature(0.3, 1.5, 3.0)


def _r(temp: Temperature, e_air: float, P_air: float) -> float:
    """Helper: invoke the mixing-ratio formula on scalar inputs and
    return the float result.

    Note the kernel signature is
    ``mixing_ratio_air(atmospheric_vapor_pressure, atmospheric_pressure)``
    -- vapor pressure first, total pressure second.
    """
    return float(temp.mixing_ratio_air(e_air, P_air))


def test_mixing_ratio_normal_case(temperature_module: Temperature):
    """Normal case: ``e_air = 20 mb``, ``P_air = 1013 mb`` returns the
    standard formula value to floating-point precision.

    This is the dominant operating regime; an error here
    changes every flux that depends on the air density.
    """
    e_air = 20.0
    P_air = 1013.0
    expected = 0.622 * e_air / (P_air - e_air)
    result = _r(temperature_module, e_air, P_air)
    assert result == pytest.approx(expected, rel=1e-12, abs=1e-15), (
        f"mixing_ratio_air({e_air}, {P_air}) = {result}; "
        f"expected {expected} (= 0.622 * e / (P - e))"
    )


def test_mixing_ratio_equality_case(temperature_module: Temperature):
    """Equal pressures, ``e_air == P_air``, give 0.0."""
    e_air = 1013.0
    P_air = 1013.0
    result = _r(temperature_module, e_air, P_air)
    assert result == 0.0, (
        f"mixing_ratio_air({e_air}, {P_air}) = {result}; "
        "expected 0.0 (equality-case guard)."
    )


def test_mixing_ratio_negative_denominator(temperature_module: Temperature):
    """``e_air > P_air`` gives 0.0.

    The formula itself would give ``0.622 * 1100 / (-87) ~= -7.86``.
    """
    e_air = 1100.0
    P_air = 1013.0
    result = _r(temperature_module, e_air, P_air)
    assert result == 0.0, (
        f"mixing_ratio_air({e_air}, {P_air}) = {result}; "
        "expected 0.0. A value of about -7.86 is the formula without the "
        "check for a negative denominator."
    )
    # The result must not be negative.
    assert result >= 0.0, (
        f"mixing_ratio_air returned a negative value ({result}); "
        "expected 0.0."
    )


def test_mixing_ratio_vectorized_mixed_case(temperature_module: Temperature):
    """Vectorized mixed case: a DataArray with cells in normal /
    equality / e>P regimes returns ``[normal, 0.0, 0.0]``.

    This exercises the ``xr.where`` path for both branches of the guard
    simultaneously and confirms the array-valued kernel matches the
    scalar-valued behavior cell-by-cell.
    """
    e_air = xr.DataArray(np.array([20.0, 1013.0, 1100.0]))
    P_air = xr.DataArray(np.array([1013.0, 1013.0, 1013.0]))

    expected_normal = 0.622 * 20.0 / (1013.0 - 20.0)
    expected = np.array([expected_normal, 0.0, 0.0])

    out = temperature_module.mixing_ratio_air(e_air, P_air)
    out_np = np.asarray(out)

    assert out_np.shape == (3,), (
        f"vectorized output has shape {out_np.shape}; expected (3,)"
    )
    np.testing.assert_allclose(
        out_np,
        expected,
        rtol=1e-12,
        atol=1e-15,
        err_msg=(
            "vectorized mixing_ratio_air result does not match "
            "expected [normal, 0.0, 0.0]; check that the ``<= 0.0`` "
            "guard is applied in both inner and outer ``xr.where``."
        ),
    )

    # Check each cell separately, for a readable failure message.
    assert out_np[0] == pytest.approx(expected_normal, rel=1e-12, abs=1e-15)
    assert out_np[1] == 0.0
    assert out_np[2] == 0.0
    assert out_np[2] >= 0.0, (
        "The e>P cell returned a negative value."
    )
