"""S4-2.5b Tier-6 tests: N2 / CO2 Henry's-law salinity (salting-out).

Canonical extension beyond NSM2 *and* beyond W2/QUAL2Kw/WASP (none of
which apply a gas-Henry salting-out) -> a Tier-6 cross-check, not an
NSM2-Fortran-faithful reproduction. Authoritative sources (ratified
2026-05-18, ``design/s4_2_5b_weiss_salinity_research.md``):

* CO2 -- Weiss (1974) B-terms, primary-source-traceable (PyCO2SYS
  ``kCO2_W74``).
* N2  -- Hamme & Emerson (2004) Table 4 (Weiss 1970's own digits are
  not open-traceable; H&E04 is the modern standard, verbatim-traceable).

What is asserted:

1. **S=0 bit-identical contract.** ``*_saline(t, 0.0)`` is byte-for-byte
   the unmodified T-only constant, and ``Ks(...,S=0) == 1.0`` exactly
   (``exp(0.0)==1.0``, ``x*1.0==x``). This is the S4-2.5b structural
   gate -- the freshwater default trajectory is byte-unchanged.
2. **Analytical equation-parity (rtol 1e-12).** The implementation's
   salting-out factor equals the cited closed form recomputed
   independently from the same constants (the Tier-5/6 discipline).
3. **Constant validation via the published check value.** The N2
   B-constants embedded in ``khn2_tc_saline`` reproduce Hamme &
   Emerson (2004)'s published 500.885 umol/kg check value at
   t=10 degC / S=35 -- proving they are the genuine H&E04 digits.
4. **Verified literature anchors** (the corrected memo Sec. 4.3 values;
   the earlier-draft N2 ~0.921 was wrong, see the memo correction note).
"""

from __future__ import annotations

from datetime import datetime

import numpy as np

from clearwater_modules_v3.processes.carbon import (
    henrys_k_co2,
    henrys_k_co2_saline,
)
from clearwater_modules_v3.processes.n2 import (
    khn2_tc,
    khn2_tc_saline,
    _kelvin,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo


# --- Independent oracles (constants verbatim from the cited sources) ---

# Weiss (1974), Mar. Chem. 2:203-215 (PyCO2SYS kCO2_W74 lineage).
_W74_B1, _W74_B2, _W74_B3 = 0.023517, -0.023656, 0.0047036

# Hamme & Emerson (2004), Deep-Sea Res. I 51:1517-1528, Table 4 (N2).
_HE04_A0, _HE04_A1, _HE04_A2, _HE04_A3 = 6.42931, 2.92704, 4.32531, 4.69149
_HE04_B0, _HE04_B1, _HE04_B2 = -7.44129e-3, -8.02566e-3, -1.46775e-2


def _ks_co2_ref(t_c, s):
    tau = (np.asarray(t_c, dtype=float) + 273.15) / 100.0
    return np.exp(s * (_W74_B1 + _W74_B2 * tau + _W74_B3 * tau**2))


def _ts_he04(t_c):
    t = np.asarray(t_c, dtype=float)
    return np.log((298.15 - t) / (273.15 + t))


def _ks_n2_ref(t_c, s):
    ts = _ts_he04(t_c)
    return np.exp(s * (_HE04_B0 + _HE04_B1 * ts + _HE04_B2 * ts**2))


def _he04_n2_solubility(t_c, s):
    """Full Hamme & Emerson (2004) N2 solubility, umol/kg."""
    ts = _ts_he04(t_c)
    return np.exp(
        _HE04_A0 + _HE04_A1 * ts + _HE04_A2 * ts**2 + _HE04_A3 * ts**3
        + s * (_HE04_B0 + _HE04_B1 * ts + _HE04_B2 * ts**2)
    )


_T = np.array([5.0, 12.5, 20.0, 28.0, 35.0])


# ---------------------------------------------------------------------------
# 1. S=0 bit-identical contract
# ---------------------------------------------------------------------------


def test_co2_saline_s0_byte_identical_to_t_only():
    fresh = henrys_k_co2(_T)
    # Exact, not approximate: x * exp(0.0) == x * 1.0 == x (IEEE).
    assert np.array_equal(henrys_k_co2_saline(_T, 0.0), fresh)
    assert henrys_k_co2_saline(20.0, 0.0) == henrys_k_co2(20.0)
    # Default argument is freshwater.
    assert np.array_equal(henrys_k_co2_saline(_T), fresh)
    # The salting-out factor itself is exactly 1.0 at S=0.
    np.testing.assert_array_equal(
        henrys_k_co2_saline(_T, 0.0) / fresh, np.ones_like(_T)
    )


def test_n2_saline_s0_byte_identical_to_t_only():
    fresh = khn2_tc(_kelvin(_T))
    assert np.array_equal(khn2_tc_saline(_T, 0.0), fresh)
    assert khn2_tc_saline(12.5, 0.0) == khn2_tc(_kelvin(12.5))
    assert np.array_equal(khn2_tc_saline(_T), fresh)
    np.testing.assert_array_equal(
        khn2_tc_saline(_T, 0.0) / fresh, np.ones_like(_T)
    )


# ---------------------------------------------------------------------------
# 2. Analytical equation-parity (rtol 1e-12) vs the cited closed forms
# ---------------------------------------------------------------------------


def test_co2_weiss1974_equation_parity():
    for s in (5.0, 15.0, 35.0):
        factor = henrys_k_co2_saline(_T, s) / henrys_k_co2(_T)
        np.testing.assert_allclose(factor, _ks_co2_ref(_T, s), rtol=1e-12)


def test_n2_hamme_emerson2004_equation_parity():
    for s in (5.0, 15.0, 35.0):
        factor = khn2_tc_saline(_T, s) / khn2_tc(_kelvin(_T))
        np.testing.assert_allclose(factor, _ks_n2_ref(_T, s), rtol=1e-12)


# ---------------------------------------------------------------------------
# 3. N2 constant validation against the H&E04 published check value
# ---------------------------------------------------------------------------


def test_n2_constants_reproduce_he04_published_check_value():
    """Hamme & Emerson (2004) Table 4 *Check*: N2 = 500.885 umol/kg at
    t=10 degC, S=35. The full-formula oracle uses the SAME B-constants
    the implementation embeds; reproducing 500.885 proves those B
    digits are the genuine H&E04 ones (the implementation's salting-out
    factor is then validated to be H&E04, not an invented fit)."""
    check = float(_he04_n2_solubility(10.0, 35.0))
    np.testing.assert_allclose(check, 500.885, rtol=2e-5)
    # The implementation's N2 salting-out factor == the H&E04 ratio
    # built from those same constants (ties impl -> published check).
    impl_factor = float(
        khn2_tc_saline(10.0, 35.0) / khn2_tc(_kelvin(10.0))
    )
    he04_ratio = float(
        _he04_n2_solubility(10.0, 35.0) / _he04_n2_solubility(10.0, 0.0)
    )
    np.testing.assert_allclose(impl_factor, he04_ratio, rtol=1e-12)


# ---------------------------------------------------------------------------
# 4. Verified literature anchors (corrected memo Sec. 4.3) + physics
# ---------------------------------------------------------------------------


def test_verified_saltingout_anchors_and_monotonicity():
    # CO2 (Weiss 1974) -- corrected memo Sec. 4.3.
    np.testing.assert_allclose(
        float(henrys_k_co2_saline(25.0, 35.0) / henrys_k_co2(25.0)),
        0.833559,
        rtol=1e-5,
    )
    np.testing.assert_allclose(
        float(henrys_k_co2_saline(10.0, 35.0) / henrys_k_co2(10.0)),
        0.817583,
        rtol=1e-5,
    )
    # N2 (Hamme & Emerson 2004) -- corrected memo Sec. 4.3 (the
    # earlier-draft 0.921 was the documented error; true value ~0.767).
    np.testing.assert_allclose(
        float(khn2_tc_saline(10.0, 35.0) / khn2_tc(_kelvin(10.0))),
        0.766807,
        rtol=1e-5,
    )
    np.testing.assert_allclose(
        float(khn2_tc_saline(25.0, 35.0) / khn2_tc(_kelvin(25.0))),
        0.786797,
        rtol=1e-5,
    )
    # Salting-out: solubility decreases monotonically with salinity.
    assert (
        float(henrys_k_co2_saline(20.0, 0.0))
        > float(henrys_k_co2_saline(20.0, 15.0))
        > float(henrys_k_co2_saline(20.0, 35.0))
    )
    assert (
        float(khn2_tc_saline(20.0, 0.0))
        > float(khn2_tc_saline(20.0, 15.0))
        > float(khn2_tc_saline(20.0, 35.0))
    )


# ---------------------------------------------------------------------------
# 5. Coupled demo: brackish run exercises the saline Henry end-to-end
# ---------------------------------------------------------------------------


def test_demo_brackish_carbon_n2_henry_salinity_stable():
    """salinity=35 PSU coupled demo: Carbon (CO2 Henry) and N2 (N2
    Henry) consume the salinity forcing through the registry; the run
    stays finite over 60 substeps. Freshwater default registers no
    'salinity' variable (the bit-identical discipline; the all-vars
    parity script is the byte-exact proof)."""
    assert "salinity" not in build_nsm1_demo().registry.keys()

    demo = build_nsm1_demo(salinity=35.0)
    assert "salinity" in demo.registry.keys()
    demo.run(datetime(2026, 1, 1), n_steps=60)
    for name in demo.registry.keys():
        assert np.isfinite(demo.registry.get(name).values).all(), (
            f"{name!r} non-finite after 60 brackish substeps"
        )
    for v in ("dic", "n2"):
        if v in demo.registry.keys():
            assert np.isfinite(demo.registry.get(v).values).all()
