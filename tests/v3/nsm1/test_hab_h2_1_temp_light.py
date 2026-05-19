"""H2-1 tests: temperature + light HAB kinetics.

* Default-off / bit-identical: at the reserved defaults
  (t_response_option=0, light_limitation_option=1,
  surface_light_option=0) the new code short-circuits and the
  legacy arrhenius / Half-Saturation path is byte-unchanged. The
  full v3 suite (incl. the coupled-demo baseline parity and the
  algae v1-parity tests) is the authoritative regression; this file
  pins the unit-level contracts.
* Tier-5 Thornton-Lessem (D-HAB-T): _t_response_factor reproduces the
  verbatim W2 FR/FF / ATRMR / ATRMF / ATRM (w2modules.F90:375-384;
  water-quality.f90:241-245) to rtol 1e-12; growth uses ATRM*base,
  respiration ATRM*base, mortality the double-limb (ATRMR+1-ATRMF)*base
  (water-quality.f90:701). Floating and (inherited) benthic.
* Platt-Jassby (D-H21-PI/PJ): floating = 25-pt depth-quadrature of
  (1-e^{-aI(z)})e^{-bI(z)}; benthic = point-form at the mat light.
* Surface-light (D-HAB-BUOY Q1(a)): floating f_surf=1 is byte-identical
  to the full-depth factor; 0<f_surf<1 == the sub-layer factor.
  Benthic has no surface-light (attached).
"""

from __future__ import annotations

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae
from clearwater_modules_v3.utils.conversions import arrhenius_correction


def _t(v):
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


# --- independent W2 Thornton-Lessem oracle (w2modules.F90:375-384) ---
def _fr(t, t1, t2, k1, k2):
    return k1 * np.exp(
        np.log(k2 * (1.0 - k1) / (k1 * (1.0 - k2))) / (t2 - t1) * (t - t1)
    )


def _ff(t, t3, t4, k3, k4):
    return k4 * np.exp(
        np.log(k3 * (1.0 - k4) / (k4 * (1.0 - k3))) / (t4 - t3) * (t4 - t)
    )


_AT = dict(at1=8.0, at2=18.0, at3=26.0, at4=34.0,
           ak1=0.1, ak2=0.99, ak3=0.99, ak4=0.1)


def test_default_off_short_circuits_to_legacy_arrhenius():
    """t_response_option=0 (default) -> _t_response_active False ->
    the existing arrhenius rate is returned byte-for-byte."""
    for cls in (FloatingAlgae, BenthicAlgae):
        p = cls()
        assert p.t_response_option == 0
        assert p._t_response_active() is False
        legacy = arrhenius_correction(
            _t([15.0, 25.0]), p.growth_rate_max, p.growth_rate_correction
        )
        out = p._apply_t_response(
            legacy, p.growth_rate_max, _t([15.0, 25.0])
        )
        # exact same object -> byte-identical (bit-identical contract)
        assert out is legacy


def test_tier5_thornton_lessem_factor_matches_w2_fr_ff():
    p = FloatingAlgae(parameters={"t_response_option": 1, **_AT})
    temps = _t([6.0, 12.0, 20.0, 27.0, 33.0])
    atrm, atrmr, atrmf = p._t_response_factor(temps)

    lam1 = _fr(temps.values, _AT["at1"], _AT["at2"], _AT["ak1"], _AT["ak2"])
    lam2 = _ff(temps.values, _AT["at3"], _AT["at4"], _AT["ak3"], _AT["ak4"])
    ref_r = lam1 / (1.0 + lam1 - _AT["ak1"])
    ref_f = lam2 / (1.0 + lam2 - _AT["ak4"])
    np.testing.assert_allclose(np.asarray(atrmr), ref_r, rtol=1e-12)
    np.testing.assert_allclose(np.asarray(atrmf), ref_f, rtol=1e-12)
    np.testing.assert_allclose(
        np.asarray(atrm), ref_r * ref_f, rtol=1e-12
    )
    # ATRM is a 0..1-ish optimum curve: low at the cold/hot extremes,
    # near its peak in mid-range.
    a = np.asarray(atrm)
    assert a[2] > a[0] and a[2] > a[4]


def test_tier5_growth_resp_use_atrm_mortality_double_limb():
    """growth/resp -> ATRM*base; mortality -> (ATRMR+1-ATRMF)*base."""
    p = FloatingAlgae(parameters={"t_response_option": 1, **_AT})
    T = _t([10.0, 22.0, 31.0])
    atrm, atrmr, atrmf = p._t_response_factor(T)

    g = p._apply_t_response(_t([0, 0, 0]), p.growth_rate_max, T)
    np.testing.assert_allclose(
        np.asarray(g), np.asarray(atrm) * p.growth_rate_max, rtol=1e-12
    )
    m = p._apply_t_response(
        _t([0, 0, 0]), p.death_rate, T, mortality=True
    )
    np.testing.assert_allclose(
        np.asarray(m),
        (np.asarray(atrmr) + 1.0 - np.asarray(atrmf)) * p.death_rate,
        rtol=1e-12,
    )


def test_platt_jassby_floating_quadrature_and_benthic_point():
    # Floating: 25-pt midpoint depth-quadrature of (1-e^{-aI})e^{-bI}.
    pf = FloatingAlgae(
        parameters={"light_limitation_option": 4,
                    "alpha_pi": 0.02, "beta_pi": 0.001}
    )
    depth = _t([1.5, 3.0])
    isurf = _t([300.0, 300.0])
    lam = pf.light_attenuation_coefficient
    n = pf._PJ_QUAD_N
    ref = 0.0
    for i in range(n):
        z = ((i + 0.5) / n) * depth.values
        iz = isurf.values * np.exp(-lam * z)
        ref = ref + (1.0 - np.exp(-0.02 * iz)) * np.exp(-0.001 * iz)
    ref = ref / n
    np.testing.assert_allclose(
        np.asarray(pf._platt_jassby(depth, isurf)), ref, rtol=1e-12
    )
    # alpha=0 -> factor identically 0 (no light harvesting).
    pf0 = FloatingAlgae(
        parameters={"light_limitation_option": 4,
                    "alpha_pi": 0.0, "beta_pi": 0.0}
    )
    assert float(
        np.asarray(pf0._platt_jassby(depth, isurf)).max()
    ) == 0.0

    # Benthic: point-form (1-e^{-aIb})e^{-bIb} at the mat light Ib.
    pb = BenthicAlgae(
        parameters={"light_limitation_option": 4,
                    "alpha_pi": 0.02, "beta_pi": 0.001}
    )
    rr = pb.limit_light(_t([1.0, 1.0]), depth, isurf)
    ib = isurf.values * np.exp(-pb.light_attenuation_coefficient * depth.values)
    ref_b = (1.0 - np.exp(-0.02 * ib)) * np.exp(-0.001 * ib)
    # limit_light applies algae>0 / cap-at-1 guards; the raw point-form
    # should match where unclamped (these values are < 1).
    np.testing.assert_allclose(
        np.asarray(rr), ref_b, rtol=1e-9
    )


def test_surface_light_fsurf1_byte_identical_and_sublayer():
    base = FloatingAlgae(parameters={"light_limitation_option": 3})
    algae, depth, isurf = _t([2.0, 2.0]), _t([2.0, 4.0]), _t([250.0, 250.0])
    ref = base.limit_light(algae, depth, isurf)

    # f_surf = 1.0 with the sub-model ON -> identical to full depth.
    p1 = FloatingAlgae(
        parameters={"light_limitation_option": 3,
                    "is_buoyant": True, "surface_light_option": 1,
                    "f_surf": 1.0}
    )
    np.testing.assert_array_equal(
        np.asarray(p1.limit_light(algae, depth, isurf)), np.asarray(ref)
    )
    # 0<f_surf<1 -> equals the factor evaluated at f_surf*depth.
    p2 = FloatingAlgae(
        parameters={"light_limitation_option": 3,
                    "is_buoyant": True, "surface_light_option": 1,
                    "f_surf": 0.25}
    )
    sub = base.limit_light(algae, 0.25 * depth, isurf)
    np.testing.assert_allclose(
        np.asarray(p2.limit_light(algae, depth, isurf)),
        np.asarray(sub), rtol=1e-12,
    )
    # The sub-model is exactly "evaluate the chosen light model over
    # [0, f_surf*depth]"; the *sign* of the effect on the factor
    # depends on the light model and irradiance (under Steele
    # photo-inhibition at high light, surface confinement lowers the
    # factor -- correct, not a bug). The contract under test is the
    # sub-layer-substitution identity above, not a fixed direction.


def test_benthic_has_no_surface_light():
    """Benthic mats are attached: the surface-light hook is floating
    only (balgae.py has no is_buoyant/surface_light_option)."""
    pb = BenthicAlgae()
    assert not hasattr(pb, "surface_light_option") or \
        "surface_light_option" not in type(pb).DEFAULTS
