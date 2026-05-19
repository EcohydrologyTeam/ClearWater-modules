"""H2-2 tests: N-fixation + low-DO algal response.

* Default-off / bit-identical: n_fixation_option=0 and low_do_option=0
  short-circuit (mask None, clock None, din==growth, caches 0) so
  limit_nitrogen / rate_death / rate_respiration / Nitrogen / N2 are
  byte-unchanged. The full v3 suite is the authoritative regression;
  these pin the unit contracts.
* Tier-5 W2 N-fixation bypass (wq.f90:691-694,1505,1579): below
  crit_tin a diazotroph's f_N -> 1 and its DIN-drawing growth -> 0
  (no NH4/NO3 draw); the bypassed-N demand is cached.
* Option-2 mass conservation BY CONSTRUCTION: the suppressed DIN
  uptake and the N2 sink are the *same* algebraic quantity, so total
  N closes; option 1 leaves N2 untouched (W2-faithful, non-cons.).
* Low-DO (wq.f90:300-305,701-702 + D-H22-DO3): the persisted
  continuous-low-DO clock accumulates while DO<o2lim, resets on
  recovery AND on dry cells; once it exceeds crit_t_low_do mortality
  switches to am_low_do; respiration is zeroed under anoxia (DO3).
* Benthic mirrors floating (inherited helpers; benthic rnb/Fb/depth
  cache override; no surface-light).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae

_DT = timedelta(minutes=30)


def _c(*v):
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


# ---------------------------------------------------------------------------
# Default-off short-circuit (bit-identical contract)
# ---------------------------------------------------------------------------


def test_default_off_short_circuits():
    for cls in (FloatingAlgae, BenthicAlgae):
        p = cls()
        assert p.n_fixation_option == 0 and p.low_do_option == 0
        assert p._n_fix_any() is False and p._low_do_any() is False
        assert p._n_fix_active(_c(0.0, 0.0), _c(0.0, 0.0)) is None
        # low-DO state stays inactive (None) -> rate methods unchanged.
        p._update_low_do_state(_c(0.0), _c(2.0))
        assert p._low_do_mortality_active is None
        assert p._dox_for_lowdo is None


# ---------------------------------------------------------------------------
# Tier-5 W2 N-fixation bypass + option-2 conservation-by-construction
# ---------------------------------------------------------------------------


def test_nfix_bypass_fN_to_one_and_no_din_draw():
    p = FloatingAlgae(
        parameters={"is_n_fixer": True, "crit_tin": 1.0,
                    "n_fixation_option": 1}
    )
    # use_nitrate/use_ammonium are set by init_process; this is a bare
    # instance, so set them explicitly (as the limit_nitrogen path
    # expects).
    p.use_nitrate = True
    p.use_ammonium = True
    # TIN = 0.1 (< crit_tin) at cell 0; 5.0 (> crit_tin) at cell 1.
    nitrate, ammonium = _c(0.05, 2.5), _c(0.05, 2.5)
    mask = p._n_fix_active(nitrate, ammonium)
    assert bool(np.asarray(mask)[0]) and not bool(np.asarray(mask)[1])

    fn = p.limit_nitrogen(nitrate=nitrate, ammonium=ammonium)
    assert float(np.asarray(fn)[0]) == 1.0          # W2 ANLIM ~ 1
    assert float(np.asarray(fn)[1]) < 1.0           # normal Monod

    # The bypassed-N demand cache: din growth 0 where fixing, full else.
    p.algal_growth_rate = _c(3.0, 4.0)
    p._cache_n_fixation(nitrate, ammonium)
    rna = p.AWn / p.AWa
    np.testing.assert_allclose(
        np.asarray(p.algal_din_growth_rate), [0.0, 4.0], rtol=0, atol=0
    )
    np.testing.assert_allclose(
        np.asarray(p.algal_n_fixation_rate), [3.0 * rna, 0.0], rtol=1e-12
    )
    # ammonium_growth (DIN draw) is 0 where fixing.
    p.algal_nh4_uptake_fraction = _c(0.5, 0.5)
    assert float(np.asarray(p.ammonium_growth())[0]) == 0.0


def test_option2_conservation_by_construction_vs_option1():
    nitrate, ammonium = _c(0.05), _c(0.05)
    for opt, expect_sink in ((1, 0.0), (2, None)):
        p = FloatingAlgae(
            parameters={"is_n_fixer": True, "crit_tin": 1.0,
                        "n_fixation_option": opt}
        )
        p.algal_growth_rate = _c(3.0)
        p._cache_n_fixation(nitrate, ammonium)
        rna = p.AWn / p.AWa
        suppressed = (
            np.asarray(p.algal_growth_rate)
            - np.asarray(p.algal_din_growth_rate)
        ) * rna
        # The N2 sink is EXACTLY the suppressed DIN uptake (option 2)
        # -> total N closes by construction; option 1 -> sink 0.
        if expect_sink == 0.0:
            np.testing.assert_array_equal(
                np.asarray(p.algal_n2_fixation_sink), [0.0]
            )
        else:
            np.testing.assert_allclose(
                np.asarray(p.algal_n2_fixation_sink), suppressed,
                rtol=1e-12,
            )
        # In both options the algae stop drawing DIN (the bypass);
        # only option 2 repays it from N2.
        np.testing.assert_allclose(
            np.asarray(p.algal_n_fixation_rate), suppressed, rtol=1e-12
        )


# ---------------------------------------------------------------------------
# Low-DO clock + DO3 respiration gate (W2 wq.f90:300-305,700-702)
# ---------------------------------------------------------------------------


def test_low_do_clock_accumulates_resets_and_switches_mortality():
    p = FloatingAlgae(
        parameters={"low_do_option": 1, "o2lim": 2.0,
                    "crit_t_low_do": 0.02, "am_low_do": 9.9},
        time_step=_DT,
    )
    depth = _c(1.0, 1.0, 1.0)
    dt_d = _DT.total_seconds() / 86400.0  # ~0.0208 d/substep

    # Cell0 stays anoxic, cell1 recovers, cell2 dry.
    p._update_low_do_state(_c(0.5, 0.5, 0.5), _c(1.0, 1.0, 1.0e-9))
    c1 = np.asarray(p._low_do_clock).copy()
    assert c1[0] > 0 and c1[1] > 0 and c1[2] == 0.0   # dry -> 0
    p._update_low_do_state(_c(0.5, 8.0, 0.5), _c(1.0, 1.0, 1.0e-9))
    c2 = np.asarray(p._low_do_clock)
    assert c2[0] > c1[0]            # cell0 keeps accumulating
    assert c2[1] == 0.0            # cell1 DO recovered -> reset (W2 DO4)
    # cell0 stays anoxic and exceeds crit_t_low_do -> elevated AM;
    # cell1 stays OXIC throughout so it keeps normal mortality.
    for _ in range(3):
        p._update_low_do_state(_c(0.5, 8.0, 0.5), _c(1.0, 1.0, 1.0e-9))
    active = np.asarray(p._low_do_mortality_active)
    assert bool(active[0]) and not bool(active[1])
    md = p.rate_death(_c(10.0, 10.0, 10.0), _c(20.0, 20.0, 20.0))
    # cell0 mortality uses the elevated am_low_do; cell1 the normal
    # (arrhenius) rate -> cell0 strictly greater.
    assert float(np.asarray(md)[0]) > float(np.asarray(md)[1])


def test_do3_anoxic_respiration_gate():
    p = FloatingAlgae(parameters={"low_do_option": 1, "o2lim": 2.0})
    # anoxic cell0 (DO ~ 0), oxic cell1.
    p._update_low_do_state(_c(1.0e-12, 8.0), _c(1.0, 1.0))
    r = p.rate_respiration(_c(5.0, 5.0), _c(20.0, 20.0))
    assert float(np.asarray(r)[0]) == 0.0      # DO3 gate zeroes it
    assert float(np.asarray(r)[1]) > 0.0


# ---------------------------------------------------------------------------
# Benthic mirror (rnb/Fb/depth cache; inherited rate_death/limit_nitrogen)
# ---------------------------------------------------------------------------


def test_benthic_nfix_cache_uses_rnb_fb_depth():
    b = BenthicAlgae(
        parameters={"is_n_fixer": True, "crit_tin": 1.0,
                    "n_fixation_option": 2}
    )
    nitrate, ammonium, depth = _c(0.05), _c(0.05), _c(2.0)
    b.balgae_growth_rate = _c(1.5)
    b._cache_n_fixation(nitrate, ammonium, depth)
    rnb = b.BWn / b.BWd
    demand = rnb * b.Fb * np.asarray(b.balgae_growth_rate) / np.asarray(depth)
    np.testing.assert_allclose(
        np.asarray(b.balgae_n_fixation_rate), demand, rtol=1e-12
    )
    np.testing.assert_allclose(
        np.asarray(b.balgae_n2_fixation_sink), demand, rtol=1e-12
    )
    np.testing.assert_array_equal(
        np.asarray(b.balgae_din_growth_rate), [0.0]
    )


# ---------------------------------------------------------------------------
# Coupled stability (all H2-2 mechanisms on)
# ---------------------------------------------------------------------------


def test_demo_h2_2_all_on_stable():
    from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

    demo = build_nsm1_demo()
    fa = next(p for p in demo.processes if type(p).__name__ == "FloatingAlgae")
    fa.n_fixation_option = 2
    fa.is_n_fixer = True
    fa.crit_tin = 5.0          # force the bypass on (TIN below 5)
    fa.low_do_option = 1
    fa.o2lim = 12.0            # force the low-DO response on
    fa.am_low_do = 0.5
    fa.crit_t_low_do = 0.01
    demo.run(datetime(2026, 1, 1), n_steps=40)
    for name in demo.registry.keys():
        assert np.isfinite(demo.registry.get(name).values).all(), (
            f"{name!r} non-finite with H2-2 all-on"
        )
