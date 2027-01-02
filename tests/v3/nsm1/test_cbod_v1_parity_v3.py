"""v3 CBOD rates compared with stored v1 reference values.

Each test builds a v3 ``CBOD``, calls ``run`` with an in-memory registry, and
compares ``cbod_oxidation_rate`` and ``cbod_settling_rate`` with v1. The
reference arrays were computed with the v1 functions ``kbod_tc`` and
``CBOD_oxidation`` from the same 5-cell inputs, so the tests do not import v1.
If v3 is changed to differ from v1, update the reference and explain the
difference here.

Settling in v1 and Fortran is ``ksbod_tc * CBOD``, a first-order rate in 1/d
with no division by depth (Fortran ``modCBOD.f90:114``; QUAL2E). Its reference
is computed in the test. The term is zero with the default ``ksbod_20=0.0``.
"""
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.utils.conversions import arrhenius_correction


# ---------------------------------------------------------------------------
# v1 reference values (computed with clearwater_modules.nsm1.processes from
# the 5-cell fixtures below)
# ---------------------------------------------------------------------------

V1_OXIDATION_WITH_DOX_REFERENCE = np.array([
    0.1695607429727131,
    0.2526188682295775,
    0.336,
    0.4333249694117647,
    0.5751555921142887,
])

V1_OXIDATION_NO_DOX_REFERENCE = np.array([
    0.19075583584430222,
    0.2736704405820423,
    0.36,
    0.46040777999999993,
    0.6039133717200031,
])

# The settling reference is computed in ``test_cbod_settling_matches_v1_*``.


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


class _StubRegistry:
    """Minimal stand-in for VariableRegistry; supports get_at_time /
    set_at_time / __contains__."""

    def __init__(self) -> None:
        self._data: dict[str, xr.DataArray] = {}

    def register(self, name: str, value: xr.DataArray) -> None:
        self._data[name] = value

    def get_at_time(self, name: str, time: datetime) -> xr.DataArray:
        if name not in self._data:
            raise KeyError(name)
        return self._data[name]

    def set_at_time(self, name: str, time: datetime, value: xr.DataArray) -> None:
        self._data[name] = value

    def __contains__(self, name: str) -> bool:
        return name in self._data


@pytest.fixture(scope="function")
def cbod_5cell():
    return xr.DataArray(np.array([2.0, 2.5, 3.0, 3.5, 4.0]))


@pytest.fixture(scope="function")
def water_temp_5cell():
    return xr.DataArray(np.array([15.0, 18.0, 20.0, 22.0, 25.0]))


@pytest.fixture(scope="function")
def depth_5cell():
    return xr.DataArray(np.array([0.5, 1.0, 1.5, 2.0, 3.0]))


@pytest.fixture(scope="function")
def dox_5cell():
    return xr.DataArray(np.array([4.0, 6.0, 7.0, 8.0, 10.0]))


@pytest.fixture(scope="function")
def loaded_registry(cbod_5cell, water_temp_5cell, depth_5cell, dox_5cell):
    reg = _StubRegistry()
    reg.register("cbod", cbod_5cell)
    reg.register("water_temperature", water_temp_5cell)
    reg.register("depth", depth_5cell)
    reg.register("oxygen_dissolved", dox_5cell)
    return reg


@pytest.fixture(scope="function")
def time_zero() -> datetime:
    return datetime(2026, 1, 1)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


def test_cbod_oxidation_matches_v1_CBOD_oxidation(loaded_registry, time_zero):
    """v3 cached ``cbod_oxidation_rate`` matches v1
    ``CBOD_oxidation = (DOX / (KsOxbod + DOX)) * kbod_tc * CBOD``.
    """
    cbod = CBOD(
        parameters={
            "kbod_20": 0.12,
            "kbod_theta": 1.047,
            "ksbod_20": 0.0,
            "ksbod_theta": 1.047,
            "KsOxbod": 0.5,
        },
        time_step=timedelta(minutes=5),
    )
    cbod.use_DOX = True
    cbod.run(time_zero, loaded_registry)

    np.testing.assert_allclose(
        np.asarray(cbod.cbod_oxidation_rate),
        V1_OXIDATION_WITH_DOX_REFERENCE,
        rtol=1e-6,
    )


def test_cbod_oxidation_no_dox_matches_v1_first_order(loaded_registry, time_zero):
    """When ``use_DOX=False`` v3 ``cbod_oxidation_rate`` matches v1's
    first-order branch ``kbod_tc * CBOD`` (DOX attenuation off)."""
    cbod = CBOD(
        parameters={
            "kbod_20": 0.12,
            "kbod_theta": 1.047,
            "ksbod_20": 0.0,
            "ksbod_theta": 1.047,
            "KsOxbod": 0.5,
        },
        time_step=timedelta(minutes=5),
    )
    cbod.use_DOX = False
    cbod.run(time_zero, loaded_registry)

    np.testing.assert_allclose(
        np.asarray(cbod.cbod_oxidation_rate),
        V1_OXIDATION_NO_DOX_REFERENCE,
        rtol=1e-6,
    )


def test_cbod_settling_matches_v1_CBOD_sedimentation_1d_rate(
    loaded_registry, time_zero, cbod_5cell, water_temp_5cell, depth_5cell
):
    """v3 ``cbod_settling_rate`` matches the v1 and Fortran form
    ``CBOD_sedimentation = ksbod_tc * CBOD`` in 1/d, with no division by depth
    (Fortran ``modCBOD.f90:114``).

    The reference is computed here from the ``ksbod_theta`` test input.
    """
    ksbod_20 = 0.05
    ksbod_theta = 1.047  # explicit test input; the form must match at any theta
    cbod = CBOD(
        parameters={
            "kbod_20": 0.12,
            "kbod_theta": 1.047,
            "ksbod_20": ksbod_20,
            "ksbod_theta": ksbod_theta,
            "KsOxbod": 0.5,
        },
        time_step=timedelta(minutes=5),
    )
    cbod.use_DOX = True
    cbod.run(time_zero, loaded_registry)

    # Faithful v1/Fortran 1/d form: ksbod_tc * CBOD, NO depth division.
    ksbod_tc = arrhenius_correction(water_temp_5cell, ksbod_20, ksbod_theta)
    expected_1d = np.asarray(ksbod_tc * cbod_5cell)

    np.testing.assert_allclose(
        np.asarray(cbod.cbod_settling_rate), expected_1d, rtol=1e-6
    )
    # It must differ from the form that divides by depth.
    settling_per_depth = expected_1d / np.asarray(depth_5cell)
    assert not np.allclose(
        np.asarray(cbod.cbod_settling_rate), settling_per_depth, rtol=1e-6
    ), "CBOD settling must not be divided by depth"
