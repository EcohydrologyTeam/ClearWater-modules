"""S4-3 tests: NSM1-SCI-A1 (N-flux algal alkalinity) + the NSM2
carbonate equilibrium solver.

* Tier-5: `apparent_constants(T, I=0)` is byte-exact to the NSM2
  Fortran `modAlkalinity` formulas (the D-A-3 mandatory carve-out:
  the Davies I-correction vanishes at I=0).
* Tier-3: analytical charge-balance / speciation properties.
* D-A-4: graceful failure (never raises; fallback mask).
* f_NH3: Emerson (1975) pKa(T).
* SCI-A1: the algal alkalinity term is on the N-flux basis (W2 /
  Stumm & Morgan), ~2% off the retired carbon-routed value.
* Solver gating: use_pH_solver False -> no pH/[CO2*] variables;
  True -> finite physical diagnostics; brackish demo stable.
"""

from __future__ import annotations

from datetime import datetime

import numpy as np
import xarray as xr

from clearwater_modules_v3.utils import carbonate as cb
from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo


def _nsm2_constants(t_c: float):
    tk = t_c + 273.15
    kw = 10.0 ** (-4787.3 / tk - 7.1321 * np.log10(tk)
                  - 0.010365 * tk + 22.80)
    k1 = 10.0 ** (-356.3094 - 0.06091964 * tk + 21834.37 / tk
                  + 126.8339 * np.log10(tk) - 1684915.0 / tk**2)
    k2 = 10.0 ** (-107.8871 - 0.03252849 * tk + 5151.79 / tk
                  + 38.92561 * np.log10(tk) - 563713.9 / tk**2)
    return kw, k1, k2


def test_tier5_apparent_constants_byte_exact_nsm2_at_I0():
    """D-A-3 carve-out: at I=0 the Davies correction vanishes and
    Kw/K1/K2 are byte-identical to the NSM2 modAlkalinity formulas."""
    for t_c in (5.0, 15.0, 22.0, 30.0):
        kw, k1, k2 = cb.apparent_constants(t_c, 0.0)
        nkw, nk1, nk2 = _nsm2_constants(t_c)
        assert kw == nkw and k1 == nk1 and k2 == nk2, (
            f"I=0 not byte-exact to NSM2 at T={t_c}"
        )
    # I>0 must actually shift the constants (the reservoir extension).
    kI = cb.apparent_constants(22.0, 0.7)[1]
    assert kI != _nsm2_constants(22.0)[1]


def test_tier3_solver_residual_and_speciation():
    kw, k1, k2 = _nsm2_constants(25.0)
    alk = np.array([50.0, 100.0, 200.0])
    dic = np.array([18.0, 24.0, 30.0])
    ph, fb = cb.solve_ph(alk, dic, np.array([kw]*3), np.array([k1]*3),
                         np.array([k2]*3))
    res = cb._residual(ph, dic / 12000.0, alk / 50000.0, kw, k1, k2)
    np.testing.assert_allclose(res, 0.0, atol=1e-8)
    assert not fb.any()
    assert np.all((ph > 4.0) & (ph < 11.0))
    # Higher Alk at fixed DIC -> higher pH.
    ph2, _ = cb.solve_ph(np.array([50.0, 150.0]), np.array([24.0, 24.0]),
                         np.array([kw, kw]), np.array([k1, k1]),
                         np.array([k2, k2]))
    assert ph2[1] > ph2[0]
    # Speciation partitions DIC exactly.
    c0, c1, c2 = cb.speciation(ph, dic, k1, k2)
    np.testing.assert_allclose(c0 + c1 + c2, dic, rtol=1e-12)


def test_da4_graceful_failure_never_raises():
    kw, k1, k2 = _nsm2_constants(20.0)
    n = 5

    # (a) Robustness: a spread of extreme/garbage inputs (incl.
    # negative Alk, zero/huge DIC) must never raise or NaN, and the
    # returned pH is always finite and clamped to [3, 13] -- the
    # NSM2 Fortran `stop` is replaced (D-A-4).
    alk = np.array([1e-6, 0.0, 5e4, -1e3, 1e9])
    dic = np.array([0.0, 1e6, 24.0, 24.0, 0.0])
    ph, fb = cb.solve_ph(alk, dic, np.array([kw] * n), np.array([k1] * n),
                         np.array([k2] * n), prev_ph=np.array([7.3] * n))
    assert np.isfinite(ph).all()
    assert np.all((ph >= 3.0) & (ph <= 13.0))
    assert np.isfinite(fb).all()

    # (b) Strongly-negative alkalinity -> the charge-balance residual
    # has no root in [3, 13]; the solver must hold (fallback flagged)
    # rather than abort, returning the clamped held pH.
    ph2, fb2 = cb.solve_ph(np.array([-1.0e9]), np.array([24.0]),
                           np.array([kw]), np.array([k1]),
                           np.array([k2]), prev_ph=np.array([7.3]))
    assert np.isfinite(ph2).all()
    assert bool(fb2[0])
    assert 3.0 <= float(ph2[0]) <= 13.0


def test_f_nh3_emerson_pka():
    # pKa(25C) = 0.09018 + 2729.92/298.15 ~ 9.246; f_NH3(pH=pKa)=0.5.
    pka = 0.09018 + 2729.92 / 298.15
    np.testing.assert_allclose(
        float(cb.f_nh3(np.array([pka]), 25.0)[0]), 0.5, rtol=1e-9
    )
    # Monotone increasing in pH.
    assert cb.f_nh3(np.array([7.0]), 25.0)[0] < \
        cb.f_nh3(np.array([10.0]), 25.0)[0]


def test_sci_a1_algal_alk_is_n_flux_basis():
    """The algal-growth Alk term uses the N-flux basis (W2 / Stumm &
    Morgan), differing from the retired carbon-routed value by the
    documented ~2% off-Redfield basis error."""
    a = Alkalinity()

    class _S:
        pass
    fa = _S()
    fa.algal_growth_rate = xr.DataArray(np.array([5.0]), dims="cell")
    fa.algal_respiration_rate = xr.DataArray(np.array([2.0]), dims="cell")
    fa.algal_nh4_uptake_fraction = 0.6
    a.use_floating_algae = True
    a.use_Algae = True
    a.floating_algae_process = fa

    rna = a.AWn / a.AWa
    expected = float(
        a.caco3_per_eq_n
        * (a.r_alkn_nh4 * 0.6 - a.r_alkn_no3 * 0.4)
        * rna * 5.0
    )
    got = float(np.asarray(a._floating_algae_growth_alk_flux())[0])
    np.testing.assert_allclose(got, expected, rtol=1e-12)

    rca = a.AWc / a.AWa
    carbon_routed = (a.r_alkaa * 0.6 - a.r_alkan * 0.4) * 5.0 * rca * 50000.0
    # ~2% off-Redfield basis difference (the SCI-A1 correction).
    rel = abs(got - carbon_routed) / abs(carbon_routed)
    assert 0.005 < rel < 0.05, f"SCI-A1 delta {rel:.4f} not ~2%"


def test_solver_gating_and_demo():
    # OFF (default): no carbonate diagnostic variables (bit-identical
    # discipline; the SCI-A1 alkalinity change is separate).
    d_off = build_nsm1_demo()
    for v in ("pH", "CO2_star", "HCO3", "CO3", "pCO2", "f_NH3", "NH3"):
        assert v not in d_off.registry.keys()

    # ON: solver runs, diagnostics finite & physical.
    d_on = build_nsm1_demo(use_pH_solver=True)
    d_on.run(datetime(2026, 1, 1), n_steps=30)
    for v in ("pH", "CO2_star", "HCO3", "CO3", "pCO2", "f_NH3", "NH3"):
        assert v in d_on.registry.keys()
        assert np.isfinite(d_on.registry.get(v).values).all()
    ph = d_on.registry.get("pH").values
    assert np.all((ph > 4.0) & (ph < 11.0)), f"pH out of range: {ph}"

    # Brackish + solver (estuary path: salinity -> ionic strength ->
    # apparent constants) runs end-to-end finite.
    d_br = build_nsm1_demo(use_pH_solver=True, salinity=15.0)
    d_br.run(datetime(2026, 1, 1), n_steps=30)
    for name in d_br.registry.keys():
        assert np.isfinite(d_br.registry.get(name).values).all()
