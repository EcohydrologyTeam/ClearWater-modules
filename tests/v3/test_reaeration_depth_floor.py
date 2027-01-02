"""Optional depth floor of the reaeration functions.

The reaeration coefficient has inverse-depth terms (``depth**-1.85`` in
``kah_20``; ``kaw_tc / depth`` in ``ka_tc``). Coupled HEC-RAS-2D runs have
cells of about 1e-6 m, or exactly 0, at a wetting front. There ``ka_tc``
reaches about 1e11 1/d, and the Forward Euler update of the gases is unstable.

``min_reaeration_depth`` replaces the depth by
``max(depth, min_reaeration_depth)`` before these terms are evaluated. The
default ``0.0`` is off. It is a parameter of ``kah_20`` and ``ka_tc``, and of
DOX, N2 and Carbon through ``parameters.dox``. The tests check that the
default leaves the formulas unchanged, that the floor limits very small and
zero depths, and that the parameter reaches the DOX process.
"""
from __future__ import annotations

from datetime import datetime

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.utils.reaeration import kah_20, ka_tc
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.examples import InMemoryRegistry


def _da(value, n=2):
    return xr.DataArray(np.full(n, value, dtype=float), dims=["cell"])


def _kah(depth, *, min_depth=0.0, option=5, velocity=0.1):
    """``kah_20`` with the non-depth forcings held at benign values so the
    depth-piecewise option-5 (Cover/Owens) branch isolates the depth term."""
    return kah_20(
        kah_20_user=_da(0.0),
        hydraulic_reaeration_option=option,
        velocity=_da(velocity),
        depth=_da(depth),
        flow=_da(1.0),
        topwidth=_da(5.0),
        slope=_da(0.001),
        shear_velocity=_da(0.1),
        min_depth=min_depth,
    )


def _katc_wind_only(depth, *, min_depth=0.0, kaw=2.0):
    """``ka_tc`` with the hydraulic component zeroed and theta=1 at T=20,
    so the result reduces to the wind term ``kaw / depth``."""
    return ka_tc(
        kah_20=_da(0.0),
        kaw_20=_da(kaw),
        kah_theta=_da(1.024),
        kaw_theta=_da(1.024),
        T_water_C=_da(20.0),
        depth=_da(depth),
        min_depth=min_depth,
    )


# ---------------------------------------------------------------------------
# kah_20 (hydraulic inverse-depth term)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("depth", [0.05, 0.5, 1.0, 3.0])
def test_kah_20_default_off_is_backcompat(depth):
    """min_depth=0.0 (default) reproduces the unfloored output exactly."""
    base = _kah(depth)
    explicit_off = _kah(depth, min_depth=0.0)
    np.testing.assert_array_equal(
        np.asarray(base.values), np.asarray(explicit_off.values)
    )


def test_kah_20_no_op_when_depth_above_floor():
    """A floor below the actual depth leaves the result untouched."""
    deep = _kah(1.0, min_depth=0.0)
    floored = _kah(1.0, min_depth=0.01)
    np.testing.assert_array_equal(
        np.asarray(deep.values), np.asarray(floored.values)
    )


def test_kah_20_floor_clamps_tiny_depth():
    """At a sub-physical depth the floor makes kah_20 equal the value AT
    the floor depth, and that is vastly smaller than the unfloored spike."""
    floored = np.asarray(_kah(1e-6, min_depth=0.01).values)
    at_floor = np.asarray(_kah(0.01, min_depth=0.0).values)
    unfloored = np.asarray(_kah(1e-6, min_depth=0.0).values)

    np.testing.assert_allclose(floored, at_floor, rtol=1e-12, atol=0.0)
    # The unfloored spike is enormous (depth**-1.85 at 1e-6 m).
    assert np.all(unfloored > 1e9)
    assert np.all(floored < unfloored / 1e6)


# ---------------------------------------------------------------------------
# ka_tc (wind inverse-depth term)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("depth", [0.05, 0.5, 1.0, 3.0])
def test_ka_tc_default_off_is_backcompat(depth):
    base = _katc_wind_only(depth)
    explicit_off = _katc_wind_only(depth, min_depth=0.0)
    np.testing.assert_array_equal(
        np.asarray(base.values), np.asarray(explicit_off.values)
    )


def test_ka_tc_floor_clamps_tiny_depth():
    floored = np.asarray(_katc_wind_only(1e-6, min_depth=0.01).values)
    at_floor = np.asarray(_katc_wind_only(0.01, min_depth=0.0).values)
    unfloored = np.asarray(_katc_wind_only(1e-6, min_depth=0.0).values)

    np.testing.assert_allclose(floored, at_floor, rtol=1e-12, atol=0.0)
    # kaw=2 m/d at depth 0.01 m -> 200/d; unfloored at 1e-6 m -> 2e6/d.
    np.testing.assert_allclose(floored, 200.0, rtol=1e-9)
    assert np.all(unfloored > 1e6)


def test_ka_tc_floor_handles_zero_depth():
    """depth == 0 yields inf/nan unfloored; the floor makes it finite."""
    unfloored = np.asarray(_katc_wind_only(0.0, min_depth=0.0).values)
    floored = np.asarray(_katc_wind_only(0.0, min_depth=0.01).values)
    assert not np.all(np.isfinite(unfloored))
    assert np.all(np.isfinite(floored))
    np.testing.assert_allclose(floored, 200.0, rtol=1e-9)


# ---------------------------------------------------------------------------
# DOX process integration (parameter threads through the reaeration menu)
# ---------------------------------------------------------------------------


def _dox_hydraulic_only(min_reaeration_depth=0.0):
    """DOX with only the hydraulic reaeration path active (option 5,
    wind off, no SOD), so atm_reaeration_rate isolates the depth-driven
    kah_20."""
    return DOX(
        parameters={
            "SOD_20": 0.0,
            "hydraulic_reaeration_option": 5,
            "wind_reaeration_option": 1, "kaw_20_user": 0.0,  # wind off
            "min_reaeration_depth": min_reaeration_depth,
        },
    )


def _dox_registry(depth, n=2):
    reg = InMemoryRegistry()
    reg.register("oxygen_dissolved", _da(5.0, n))   # below saturation
    reg.register("water_temperature", _da(25.0, n))
    reg.register("depth", _da(depth, n))
    reg.register("ammonium", _da(0.1, n))
    reg.register("wind_speed", _da(0.0, n))
    return reg


def _atm_rate(proc, reg):
    proc.run(datetime(2026, 1, 1), reg)
    return np.asarray(proc.atm_reaeration_rate, dtype=float)


def test_dox_min_reaeration_depth_default_off_backcompat():
    """With no floor, or a floor of zero, the results are the same."""
    rate_absent = _atm_rate(DOX(parameters={
        "SOD_20": 0.0,
        "hydraulic_reaeration_option": 5,
        "wind_reaeration_option": 1, "kaw_20_user": 0.0,
    }), _dox_registry(1e-6))
    rate_explicit_off = _atm_rate(_dox_hydraulic_only(0.0), _dox_registry(1e-6))
    np.testing.assert_array_equal(rate_absent, rate_explicit_off)


def test_dox_min_reaeration_depth_sets_the_rate():
    """With a limit of 0.2 m a cell of 1e-6 m has the rate of a cell of 0.2 m.
    Without a limit the cell reaches saturation in one step and stays there."""
    registry = _dox_registry(1e-6)
    process = _dox_hydraulic_only(0.0)
    _atm_rate(process, registry)
    np.testing.assert_allclose(
        registry.get("oxygen_dissolved"), process.dox_sat, rtol=1e-12)

    rate_floored = _atm_rate(_dox_hydraulic_only(0.2), _dox_registry(1e-6))
    rate_at_floor = _atm_rate(_dox_hydraulic_only(0.0), _dox_registry(0.2))
    np.testing.assert_allclose(rate_floored, rate_at_floor, rtol=1e-9, atol=0.0)

