"""CBOD settling is a first-order rate (1/d at 20 C), not a velocity.

Fortran NSM1 (``modCBOD.f90:114``) and QUAL2E use ``ksbod_tc * CBOD`` with no
division by depth, and the settling coefficient ``ksbod_theta = 1.024``
(Bowie 1985; QUAL2E). The default ``ksbod_20 = 0`` turns the term off, so the
tests set a nonzero value.

The expected values use constants written in this file, not values read from
the process.
"""
from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.cbod import CBOD

from .conftest import InMemoryRegistry


KSBOD_20 = 0.2          # 1/d at 20 C (a nonzero settling rate)
KSBOD_THETA_LIT = 1.024  # independently hardcoded; the constant under test
KSBOD_THETA_OXIDATION = 1.047  # coefficient for oxidation, not settling
T_WATER = 25.0
CBOD_CONC = 12.0
DT = timedelta(minutes=5)


def _registry(depth: float) -> InMemoryRegistry:
    reg = InMemoryRegistry()
    one = lambda v: xr.DataArray(np.array([v]), dims="cell")
    reg.register("cbod", one(CBOD_CONC))
    reg.register("water_temperature", one(T_WATER))
    reg.register("depth", one(depth))
    reg.register("oxygen_dissolved", one(8.0))
    return reg


def test_ksbod_theta_default_is_1024():
    c = CBOD(time_step=DT)
    assert c.ksbod_theta == KSBOD_THETA_LIT
    assert c.ksbod_theta != KSBOD_THETA_OXIDATION


def test_settling_is_first_order_rate_no_depth_division():
    """Nonzero ksbod_20: settling rate equals the Fortran 1/d form and
    is identical at two very different depths (proves no 1/depth)."""
    # Independent expectation (van't Hoff, theta = 1.024, no depth).
    ksbod_tc = KSBOD_20 * (KSBOD_THETA_LIT ** (T_WATER - 20.0))
    expected_settling = ksbod_tc * CBOD_CONC  # mg-O2/L/d

    c_shallow = CBOD(parameters={"ksbod_20": KSBOD_20}, time_step=DT)
    c_deep = CBOD(parameters={"ksbod_20": KSBOD_20}, time_step=DT)
    t = datetime(2026, 5, 16)
    c_shallow.run(t, _registry(depth=1.0))
    c_deep.run(t, _registry(depth=5.0))

    s_shallow = np.asarray(c_shallow.cbod_settling_rate)
    s_deep = np.asarray(c_deep.cbod_settling_rate)

    # 1/d form: settling is independent of depth.
    np.testing.assert_allclose(s_shallow, s_deep, rtol=1e-12)
    # Matches the independently computed Fortran 1/d form.
    np.testing.assert_allclose(s_shallow, expected_settling, rtol=1e-12)
    # A velocity divided by depth would give 1/depth of this value.
    per_depth_shallow = expected_settling / 1.0
    per_depth_deep = expected_settling / 5.0
    assert not np.allclose(s_deep, per_depth_deep), (
        "settling must not be divided by depth"
    )
    # At depth = 1.0 the two forms are equal; depth = 5.0 separates them.
    assert np.all(np.abs(s_deep - expected_settling) < 1e-12)
