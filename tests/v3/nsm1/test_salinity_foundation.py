"""S4-2.5 salinity-foundation tests.

Covers the grounded core: the salinity utilities, the both-configurable
input, and the NSM2-Fortran-faithful DOX O2sat salinity term (which
retires NSM1-DOX-F1 / audit-C6). The N2/CO2 Henry salting-out (Weiss
1974 / Hamme & Emerson 2004) was the S4-2.5 D-SAL-3 deferral; it is
now implemented in S4-2.5b and exercised in
``test_henry_salinity_tier6.py`` (not here).

Bit-identical contract: every salinity correction is x1 at S=0 and
``ionic_strength_from_salinity(0)==0.0`` exactly, so the default
freshwater path is byte-unchanged (the all-variables parity script
is the coupled-demo proof; these are the unit-level guards).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np

from clearwater_modules_v3.processes.dox import dox_sat_apha
from clearwater_modules_v3.utils.salinity import (
    ionic_strength_from_salinity,
    practical_salinity_from_specific_conductance,
    resolve_salinity,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo


def test_ionic_strength_zero_at_freshwater_and_seawater_magnitude():
    # Exact 0.0 at S=0 -> the S4-3 carbonate bit-identical contract.
    assert ionic_strength_from_salinity(0.0) == 0.0
    # Standard Millero relation: seawater (S=35) -> I ~ 0.72 mol/L.
    assert abs(float(ionic_strength_from_salinity(35.0)) - 0.7226) < 1e-3
    # Monotone increasing.
    assert (
        ionic_strength_from_salinity(5.0)
        < ionic_strength_from_salinity(15.0)
        < ionic_strength_from_salinity(35.0)
    )


def test_specific_conductance_to_salinity_and_resolver_precedence():
    assert float(practical_salinity_from_specific_conductance(0.0)) < 0.05
    s_sea = float(practical_salinity_from_specific_conductance(50000.0))
    assert 25.0 < s_sea < 40.0  # ~brackish/marine plausibility
    # D-SAL-2: PSU precedence; SC fallback; freshwater default.
    assert resolve_salinity(15.0, 99999.0) == 15.0
    assert float(resolve_salinity(None, 50000.0)) == s_sea
    assert resolve_salinity(None, None) == 0.0


def test_dox_sat_salinity_s0_byte_identical_and_nsm2_faithful():
    """S=0 byte-identical to the no-salinity call (bit-identical
    contract); S>0 matches NSM2 Fortran modDOX.f90:114-116 exactly."""
    t_c, p_mb = 20.0, 1013.25
    fresh = dox_sat_apha(t_c, p_mb)
    assert dox_sat_apha(t_c, p_mb, 0.0) == fresh  # exact, not approx

    tk = t_c + 273.15
    corr = 0.017674 - 10.754 / tk + 2140.7 / (tk**2)
    for s in (5.0, 15.0, 35.0):
        expected = float(fresh) * np.exp(-s * corr)  # NSM2 modDOX form
        np.testing.assert_allclose(
            float(dox_sat_apha(t_c, p_mb, s)), expected, rtol=1e-12
        )
    # Physically: O2sat decreases monotonically with salinity.
    assert (
        dox_sat_apha(t_c, p_mb, 0.0)
        > dox_sat_apha(t_c, p_mb, 15.0)
        > dox_sat_apha(t_c, p_mb, 35.0)
    )


def test_demo_salinity_forcing_only_when_brackish():
    # Bit-identical discipline: the default freshwater demo registers
    # NO `salinity` variable -> the trajectory variable set is
    # unchanged vs 6c10f36 (DOX's "salinity" in registry else-0.0
    # fallback keeps freshwater byte-identical). Same feature-off rule
    # as use_silica / multipool_om.
    d0 = build_nsm1_demo()
    assert "salinity" not in d0.registry.keys()

    d_psu = build_nsm1_demo(salinity=15.0)
    assert "salinity" in d_psu.registry.keys()
    assert float(d_psu.registry.get("salinity").values[0]) == 15.0

    d_sc = build_nsm1_demo(specific_conductance=50000.0)
    expected = float(
        practical_salinity_from_specific_conductance(50000.0)
    )
    assert "salinity" in d_sc.registry.keys()
    assert abs(
        float(d_sc.registry.get("salinity").values[0]) - expected
    ) < 1e-9


def test_demo_brackish_run_stable():
    """Coupled salinity=15 PSU demo runs end-to-end finite (the DOX
    O2sat salinity correction is exercised through the full chain)."""
    demo = build_nsm1_demo(salinity=15.0)
    demo.run(datetime(2026, 1, 1), n_steps=60)
    for name in demo.registry.keys():
        da = demo.registry.get(name)
        assert np.isfinite(da.values).all(), (
            f"{name!r} non-finite after 60 brackish substeps"
        )
    # DOX evolved (salinity-corrected O2sat changes the reaeration
    # driving force vs the freshwater run).
    assert np.isfinite(demo.registry.get("oxygen_dissolved").values).all()
