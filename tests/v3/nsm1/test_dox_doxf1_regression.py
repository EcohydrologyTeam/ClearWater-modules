"""NSM1-DOX-F1 / audit-C6 RETIREMENT regression (S4-2.5).

Gold-standard spec Workstream C3 (audit C6) deferred the APHA/Benson &
Krause **salinity** correction in ``dox_sat_apha`` (freshwater-only,
matched v1). **S4-2.5 retires that deferral** (decision D-SAL-3,
Todd-approved): ``dox_sat_apha`` now applies the salinity term VERBATIM
from NSM2 Fortran ``modDOX.f90:114-116`` — a faithful port that
*restores* NSM2 fidelity (not a divergence), so ClearWater is correct
for brackish/estuary systems (Lake Pontchartrain; ACTIONS).

This regression now asserts the **post-retirement** contract:

* freshwater / absent / zero salinity -> byte-identical to the prior
  freshwater value, and no deferral warning (the warn-latch is gone);
* nonzero salinity -> the NSM2-faithful salinity correction IS applied
  (DOsat reduced; matches the modDOX formula exactly), and no
  freshwater-deferral warning is emitted.

(Intended behavior change, not a regression — the same disposition as
the S4-1 Phase-6 selector test.)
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
    one = lambda v: xr.DataArray(np.array([v]), dims="cell")  # noqa: E731
    reg.register("oxygen_dissolved", one(7.5))
    reg.register("water_temperature", one(22.0))
    reg.register("depth", one(1.5))
    if with_salinity is not None:
        reg.register("salinity", one(with_salinity))
    return reg


def test_doxf1_freshwater_byte_identical_and_no_warning(caplog):
    """No salinity (or zero salinity) -> no warning, and dox_sat is the
    fresh-water APHA value byte-identical to the no-salinity run (the
    S=0 bit-identical contract; exp(-0*corr)==1 exactly)."""
    t = datetime(2026, 5, 16)

    d_none = DOX(time_step=DT)
    with caplog.at_level(logging.WARNING):
        d_none.run(t, _registry(with_salinity=None))
    sat_no_salinity = float(np.asarray(d_none.dox_sat)[0])
    assert not any(
        "salinity" in r.message.lower() for r in caplog.records
    ), "freshwater run must not warn about salinity"

    caplog.clear()
    d_zero = DOX(time_step=DT)
    with caplog.at_level(logging.WARNING):
        d_zero.run(t, _registry(with_salinity=0.0))
    sat_zero_salinity = float(np.asarray(d_zero.dox_sat)[0])
    assert not any(
        "salinity" in r.message.lower() for r in caplog.records
    ), "zero-salinity run must not warn"

    # Zero salinity does not alter the fresh-water saturation (exp(0)=1).
    np.testing.assert_allclose(
        sat_zero_salinity, sat_no_salinity, rtol=1e-12
    )


def test_doxf1_brackish_applies_nsm2_faithful_correction_no_warning(caplog):
    """Nonzero salinity -> the NSM2-faithful Benson & Krause salinity
    correction IS applied (DOsat reduced; equals the modDOX.f90:114-116
    formula exactly), and NO freshwater-deferral warning is emitted (the
    deferral is retired)."""
    t0 = datetime(2026, 5, 16)
    t1 = datetime(2026, 5, 16, 0, 5)

    fresh_ref = DOX(time_step=DT)
    fresh_ref.run(t0, _registry(with_salinity=None))
    fresh_sat = float(np.asarray(fresh_ref.dox_sat)[0])

    d = DOX(time_step=DT)
    with caplog.at_level(logging.WARNING):
        d.run(t0, _registry(with_salinity=35.0))
        d.run(t1, _registry(with_salinity=35.0))

    # Retirement: no freshwater-deferral warning anywhere.
    assert not any(
        "salinity" in r.message.lower() for r in caplog.records
    ), "the NSM1-DOX-F1 deferral warning must be retired"

    brackish_sat = float(np.asarray(d.dox_sat)[0])
    # NSM2-faithful: DOsat is reduced by the salting-out term.
    assert brackish_sat < fresh_sat, (
        "salinity correction not applied (DOsat should drop with salinity)"
    )
    # Matches NSM2 modDOX.f90:114-116 exactly.
    tk = 22.0 + 273.15
    corr = 0.017674 - 10.754 / tk + 2140.7 / (tk**2)
    np.testing.assert_allclose(
        brackish_sat, fresh_sat * np.exp(-35.0 * corr), rtol=1e-12
    )
