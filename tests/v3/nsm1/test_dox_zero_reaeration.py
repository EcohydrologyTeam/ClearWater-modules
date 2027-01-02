"""DOX warns when reaeration is zero, and has an optional lower limit.

With ``hydraulic_reaeration_option == 1``, ``kah_20_user == 0.0`` and no wind
reaeration, oxygen has no exchange with the air. ``DOX`` logs one warning.
``min_reaeration_ka`` (1/d, default 0.0, which is off) sets a lower limit, like
``MINKL`` in CE-QUAL-W2. The expected value uses a constant in this file.
"""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.dox import DOX

from .conftest import InMemoryRegistry


DT = timedelta(minutes=5)
FLOOR_LITERAL = 2.0  # independently hardcoded opt-in floor (1/d)

# Hydraulic and wind reaeration both zero.
_ZERO_REAERATION = {
    "hydraulic_reaeration_option": 1,
    "kah_20_user": 0.0,
    "wind_reaeration_option": 1,
    "kaw_20_user": 0.0,
}


def _registry() -> InMemoryRegistry:
    reg = InMemoryRegistry()
    one = lambda v: xr.DataArray(np.array([v]), dims="cell")
    reg.register("oxygen_dissolved", one(6.0))      # undersaturated
    reg.register("water_temperature", one(22.0))
    reg.register("depth", one(1.5))
    return reg


def test_zero_reaeration_warns_once(caplog):
    """Default ``min_reaeration_ka`` is OFF (0.0); the zero path
    produces zero atmospheric reaeration (v1 parity preserved) and warns
    exactly once across substeps."""
    d = DOX(parameters=dict(_ZERO_REAERATION), time_step=DT)
    assert d.min_reaeration_ka == 0.0  # default OFF (parity-preserving)

    t0 = datetime(2026, 5, 16)
    with caplog.at_level(logging.WARNING):
        for k in range(3):
            d.run(t0 + k * DT, _registry())

    zero_warnings = [
        r for r in caplog.records if "kah_20_user == 0.0" in r.message
    ]
    assert len(zero_warnings) == 1, (
        f"expected exactly one warning, got {len(zero_warnings)}"
    )
    # Without a lower limit, reaeration is zero.
    np.testing.assert_allclose(
        np.asarray(d.atm_reaeration_rate), 0.0, atol=1e-12
    )


def test_optin_floor_applies():
    """With ``min_reaeration_ka`` > 0 ``ka`` has a lower limit, so
    atmospheric reaeration is nonzero. Without other terms its mean over
    the step is (1 - exp(-floor * dt)) / dt * (DOsat - DOX)."""
    t0 = datetime(2026, 5, 16)

    no_floor = DOX(parameters=dict(_ZERO_REAERATION), time_step=DT)
    no_floor.run(t0, _registry())
    assert float(np.asarray(no_floor.atm_reaeration_rate)[0]) == 0.0

    floored = DOX(
        parameters={
            **_ZERO_REAERATION, "min_reaeration_ka": FLOOR_LITERAL, "SOD_20": 0.0,
        },
        time_step=DT,
    )
    floored.run(t0, _registry())

    sat = float(np.asarray(floored.dox_sat)[0])
    dox = 6.0
    dt = DT.total_seconds() / 86400.0
    expected_atm = (1.0 - np.exp(-FLOOR_LITERAL * dt)) / dt * (sat - dox)
    np.testing.assert_allclose(
        np.asarray(floored.atm_reaeration_rate), expected_atm, rtol=1e-9
    )
    # The opt-in floor strictly increased atmospheric reaeration vs the
    # default, which is zero.
    assert float(np.asarray(floored.atm_reaeration_rate)[0]) > 0.0


def test_default_options_do_not_warn(caplog):
    """The defaults (hydraulic_reaeration_option=10) compute reaeration, so
    there is no warning."""
    d = DOX(time_step=DT)  # all defaults
    t0 = datetime(2026, 5, 16)
    with caplog.at_level(logging.WARNING):
        d.run(t0, _registry())
    assert not any("kah_20_user == 0.0" in r.message for r in caplog.records)
