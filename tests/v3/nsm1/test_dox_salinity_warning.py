"""DOX lowers the saturation of oxygen with ``salinity``, without a warning.

The factor is ``exp(-S * (0.017674 - 10.754 / T + 2140.7 / T**2))`` with S in
ppt and T in Kelvin (Fortran ``modDOX.f90:97-99``).
"""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.dox import DOX

from .conftest import InMemoryRegistry


DT = timedelta(minutes=5)


def _registry(with_salinity: float | None = None) -> InMemoryRegistry:
    reg = InMemoryRegistry()
    one = lambda v: xr.DataArray(np.array([v]), dims="cell")
    reg.register("oxygen_dissolved", one(7.5))
    reg.register("water_temperature", one(22.0))
    reg.register("depth", one(1.5))
    if with_salinity is not None:
        reg.register("salinity", one(with_salinity))
    return reg


def _run(salinity: float | None) -> float:
    dox = DOX(time_step=DT)
    dox.run(datetime(2026, 5, 16), _registry(with_salinity=salinity))
    return float(np.asarray(dox.dox_sat)[0])


def test_zero_salinity_gives_the_fresh_water_value():
    assert _run(0.0) == _run(None)


def test_salinity_lowers_the_saturation(caplog):
    """At 22 C (295.15 K) and 35 ppt the factor is exp(-0.203419)."""
    with caplog.at_level(logging.WARNING):
        ratio = _run(35.0) / _run(None)
    t_k = 22.0 + 273.15
    expected = np.exp(-35.0 * (0.017674 - 10.754 / t_k + 2140.7 / t_k**2))
    np.testing.assert_allclose(ratio, expected, rtol=1e-12)
    assert not any("salinity" in r.message.lower() for r in caplog.records)
