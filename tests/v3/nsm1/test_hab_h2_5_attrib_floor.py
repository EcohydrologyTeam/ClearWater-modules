"""H2-5: source-attribution / water-age tracers + biomass floor /
rewet seeding V&V.

Oracles (verified against the in-use W2 tree
``W2_v45_ERDC25coding_2025-02-28``):

* tracers -- ``ENTRY GENERIC_CONST`` (water-quality.f90:1003;
  ``CGSS = -CG0DK*CGQ10**(T-20) - CG1DK*CGQ10**(T-20)*CG``) and
  ``ENTRY WATER_AGE`` (:1156-1159; ``AGESS = 1.0/DAY``);
* biomass floor -- W2 ``ALG_MIN`` is NOT in this W2 tree (D1, Todd-
  locked): a v3-native non-conservative calibration device; the
  contract is the diagnostic ledger, not closure / W2 parity. Rewet
  seeding is a v3-native extension (W2 has no dry/rewet reseed).

Coverage: bit-identical default; conservative-tracer exact mass
conservation (Tier-1); first-order vs the discrete Forward-Euler
solution (exact) and the continuous exponential (Euler tolerance);
the Q10 Arrhenius variant; water-age linear analytical; W2
GENERIC_CONST one-substep parity (rtol 1e-12); floor enforced /
bit-identical at 0 / ledgered; rewet reseed on dry->wet only /
continuously-wet unaffected / ledgered.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.attribution_tracer import (
    AttributionTracer,
)
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.examples.nsm1_demo_setup import (
    _DemoModel,
    build_nsm1_demo,
)
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_DT = timedelta(minutes=5)
_DT_DAYS = (5 * 60) / 86400.0
_T0 = datetime(2026, 1, 1)


def _da(v: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims="cell")


def _ct(rows: list[list[float]]) -> xr.DataArray:
    """(cell, attrib_tracer) tracer array."""
    return xr.DataArray(
        np.array(rows, dtype=float), dims=("cell", "attrib_tracer")
    )


def _tracer_reg(c: xr.DataArray, temp: list[float]) -> InMemoryRegistry:
    r = InMemoryRegistry()
    r.register("attrib_tracer", c)
    r.register("water_temperature", _da(temp))
    return r


def _wire(processes, registry):
    model = _DemoModel(processes)
    diag = Diagnostics()
    model.diagnostics = diag
    for p in processes:
        p.diagnostics = diag
        p.init_process(model, registry)
    return model, diag


# ---------------------------------------------------------------------------
# 1. Bit-identical default gate
# ---------------------------------------------------------------------------


def test_h2_5_default_off_demo_byte_identical():
    """`n_attrib_tracers=0` registers no tracer state and is
    byte-for-byte a plain demo; `biomass_floor=rewet_seed=0` (default)
    short-circuits the floor/seed helper -> the algae trajectory is
    unchanged."""
    d0 = build_nsm1_demo(n_attrib_tracers=0)
    dp = build_nsm1_demo()
    assert "attrib_tracer" not in d0.registry
    t = _T0
    for _ in range(12):
        d0.step(t)
        dp.step(t)
        t += _DT
    for k in dp.registry.keys():
        np.testing.assert_array_equal(
            d0.registry.get(k).values, dp.registry.get(k).values,
            err_msg=f"{k!r} diverged from a plain demo at the default",
        )
    # No floor/seed injected at the default (the ledger stays empty).
    assert dp.model.diagnostics.floor_seed_events == {}
    assert dp.model.diagnostics.floor_seed_log == []


def test_h2_5_attrib_tracer_noop_when_absent():
    """A wired AttributionTracer with n_attrib_tracers=0 (or state
    absent) reads/writes nothing -> no-op."""
    r = InMemoryRegistry()
    r.register("water_temperature", _da([20.0, 22.0]))
    at = AttributionTracer(parameters={"n_attrib_tracers": 0}, time_step=_DT)
    _wire([at], r)
    at.run(_T0, r)
    assert "attrib_tracer" not in r
    assert list(r.keys()) == ["water_temperature"]


# ---------------------------------------------------------------------------
# 2. Conservative tracer -- exact mass conservation (Tier-1)
# ---------------------------------------------------------------------------


def test_h2_5_conservative_tracer_exact_mass_conservation():
    """decay=cg0=0, is_age=0 -> d/dt = 0 -> the tracer mass is
    invariant to machine epsilon over many substeps (Tier-1)."""
    c = _ct([[5.0, 1.0], [7.5, 2.0], [3.0, 0.5]])
    r = _tracer_reg(c, [18.0, 24.0, 30.0])
    at = AttributionTracer(
        parameters={"n_attrib_tracers": 2, "attrib_decay": 0.0,
                     "attrib_cg0": 0.0, "attrib_is_age": 0},
        time_step=_DT,
    )
    _wire([at], r)
    m0 = float(r.get("attrib_tracer").sum())
    t = _T0
    for _ in range(500):
        at.run(t, r)
        t += _DT
    np.testing.assert_allclose(
        float(r.get("attrib_tracer").sum()), m0, rtol=0.0, atol=1e-12,
        err_msg="conservative tracer mass not exactly conserved",
    )
    assert np.array_equal(r.get("attrib_tracer").values, c.values), (
        "a strictly conservative tracer must not change at all"
    )


# ---------------------------------------------------------------------------
# 3. First-order decay -- discrete-Euler exact + continuous exponential
# ---------------------------------------------------------------------------


def test_h2_5_first_order_decay_vs_analytical():
    """First-order ``d/dt = -k C`` (W2 CG1DK, CGQ10=0): the implemented
    Forward Euler must equal the discrete solution ``C0*(1-k*dt)^n``
    EXACTLY (rtol 1e-12) and track the continuous ``C0 e^{-k t}``
    within the Euler truncation tolerance."""
    k = 1.5
    c0 = 8.0
    c = _ct([[c0], [c0], [c0]])
    r = _tracer_reg(c, [20.0, 20.0, 20.0])  # T=20 -> q10 irrelevant
    at = AttributionTracer(
        parameters={"n_attrib_tracers": 1, "attrib_decay": k},
        time_step=_DT,
    )
    _wire([at], r)
    n = 288  # 1 day at 5-min steps
    t = _T0
    for _ in range(n):
        at.run(t, r)
        t += _DT
    got = float(r.get("attrib_tracer").isel(attrib_tracer=0).values[0])
    euler_exact = c0 * (1.0 - k * _DT_DAYS) ** n
    np.testing.assert_allclose(
        got, euler_exact, rtol=1e-12,
        err_msg="not the exact discrete Forward-Euler solution",
    )
    # The continuous solution is matched only within the first-order
    # Euler truncation bound (~k*dt/2 per step accumulated); the exact
    # discrete-Euler parity above is the rigorous check.
    continuous = c0 * np.exp(-k * n * _DT_DAYS)
    np.testing.assert_allclose(got, continuous, rtol=5e-3)


def test_h2_5_q10_arrhenius_variant():
    """CGQ10 != 0 -> the decay is scaled by ``q10**(T-20)`` on the
    first-order term (W2 GENERIC_CONST Arrhenius branch). One substep,
    rtol 1e-12, per cell temperature."""
    k, q10 = 1.0, 1.047
    temps = [10.0, 20.0, 30.0]
    c = _ct([[6.0], [6.0], [6.0]])
    r = _tracer_reg(c, temps)
    at = AttributionTracer(
        parameters={"n_attrib_tracers": 1, "attrib_decay": k,
                     "attrib_q10": q10},
        time_step=_DT,
    )
    _wire([at], r)
    at.run(_T0, r)
    got = r.get("attrib_tracer").isel(attrib_tracer=0).values
    f_t = q10 ** (np.array(temps) - 20.0)
    expect = 6.0 + (-k * f_t * 6.0) * _DT_DAYS
    np.testing.assert_allclose(got, expect, rtol=1e-12)


# ---------------------------------------------------------------------------
# 4. Water age -- analytical linear clock (W2 AGESS = 1/DAY)
# ---------------------------------------------------------------------------


def test_h2_5_water_age_linear_analytical():
    """is_age=1 -> ``AGE(t) = AGE0 + t`` (slope exactly 1/day, the W2
    ``AGESS = 1.0/DAY`` clock); decay is ignored for the age tracer."""
    c = _ct([[0.0], [2.0], [10.0]])  # arbitrary AGE0
    r = _tracer_reg(c, [15.0, 20.0, 28.0])
    at = AttributionTracer(
        parameters={"n_attrib_tracers": 1, "attrib_is_age": 1,
                     "attrib_decay": 5.0},  # decay must be ignored
        time_step=_DT,
    )
    _wire([at], r)
    n = 576  # 2 days
    t = _T0
    for _ in range(n):
        at.run(t, r)
        t += _DT
    got = r.get("attrib_tracer").isel(attrib_tracer=0).values
    expect = np.array([0.0, 2.0, 10.0]) + n * _DT_DAYS
    np.testing.assert_allclose(got, expect, rtol=1e-12)


# ---------------------------------------------------------------------------
# 5. W2 GENERIC_CONST one-substep kinetic-form parity (rtol 1e-12)
# ---------------------------------------------------------------------------


def test_h2_5_w2_generic_const_form_parity():
    """One substep reproduced from the verbatim W2 expression
    ``CGSS = -CG0DK*CGQ10**(T-20) - CG1DK*CGQ10**(T-20)*CG`` (per
    tracer, per cell). rtol 1e-12."""
    cg0 = np.array([0.10, 0.00])
    k = np.array([0.50, 2.00])
    q10 = np.array([1.08, 0.00])  # tracer 1: no Arrhenius
    temps = np.array([12.0, 25.0, 31.0])
    C = _ct([[4.0, 9.0], [4.0, 9.0], [4.0, 9.0]])
    r = _tracer_reg(C, list(temps))
    at = AttributionTracer(
        parameters={
            "n_attrib_tracers": 2,
            "attrib_cg0": list(cg0),
            "attrib_decay": list(k),
            "attrib_q10": list(q10),
            "attrib_is_age": 0,
        },
        time_step=_DT,
    )
    _wire([at], r)
    at.run(_T0, r)

    with np.errstate(divide="ignore"):
        f_t = np.where(
            q10[None, :] != 0.0,
            q10[None, :] ** (temps[:, None] - 20.0),
            1.0,
        )
    cgss = -cg0[None, :] * f_t - k[None, :] * f_t * C.values
    expect = C.values + cgss * _DT_DAYS
    np.testing.assert_allclose(
        r.get("attrib_tracer").values, expect, rtol=1e-12,
        err_msg="not the verbatim W2 GENERIC_CONST one-substep form",
    )


# ---------------------------------------------------------------------------
# 6. Biomass floor (FloatingAlgae)
# ---------------------------------------------------------------------------


def _floating_reg() -> InMemoryRegistry:
    r = InMemoryRegistry()
    for k, v in {
        "algae_floating": _da([40.0, 40.0, 40.0]),
        "ammonium": _da([0.05, 0.05, 0.05]),
        "nitrate": _da([5.0, 5.0, 5.0]),
        "tip": _da([0.07, 0.07, 0.07]),
        "depth": _da([1.5, 1.5, 1.5]),
        "water_temperature": _da([20.0, 20.0, 20.0]),
        "solar_radiation": _da([250.0, 250.0, 250.0]),
        "oxygen_dissolved": _da([8.0, 8.0, 8.0]),
    }.items():
        r.register(k, v)
    return r


def test_h2_5_biomass_floor_enforced_and_ledgered():
    """A wet-cell biomass floor: biomass never drops below the floor,
    and the injected mass is recorded in the diagnostic ledger
    (non-conservative by design -- the ledger IS the contract)."""
    r = _floating_reg()
    fa = FloatingAlgae(
        parameters={"biomass_floor": 100.0},  # >> IC 40 -> floor binds
        nal=1, time_step=_DT,
    )
    _, diag = _wire([fa], r)
    t = _T0
    for _ in range(6):
        fa.run(t, r)
        assert bool(
            (r.get("algae_floating").values >= 100.0 - 1e-9).all()
        ), "wet-cell biomass dropped below biomass_floor"
        t += _DT
    assert diag.floor_seed_events.get("algae_floating", 0.0) > 0.0, (
        "floor injected mass not ledgered"
    )
    assert any(
        rec["kind"] == "floor" and rec["name"] == "algae_floating"
        for rec in diag.floor_seed_log
    )


def test_h2_5_biomass_floor_zero_bit_identical():
    """`biomass_floor=0` (default) -> the floor/seed helper short-
    circuits -> byte-for-byte a run with no floor."""
    ra, rb = _floating_reg(), _floating_reg()
    fa = FloatingAlgae(parameters={"biomass_floor": 0.0,
                                   "rewet_seed": 0.0}, nal=1, time_step=_DT)
    fb = FloatingAlgae(parameters={}, nal=1, time_step=_DT)
    _wire([fa], ra)
    _wire([fb], rb)
    t = _T0
    for _ in range(10):
        fa.run(t, ra)
        fb.run(t, rb)
        t += _DT
    np.testing.assert_array_equal(
        ra.get("algae_floating").values, rb.get("algae_floating").values
    )


# ---------------------------------------------------------------------------
# 7. Rewet seeding (dry -> wet transition only)
# ---------------------------------------------------------------------------


def test_h2_5_rewet_seed_on_dry_to_wet_only():
    """Rewet seeding fires ONLY on a dry->wet transition: a cell that
    goes dry then rewets is reseeded to >= rewet_seed; a continuously-
    wet cell with floor=0 is unaffected; the seeded mass is ledgered."""
    r = _floating_reg()
    # Cell 0 will go dry then rewet; cells 1,2 stay wet throughout.
    r.register("algae_floating", _da([40.0, 40.0, 40.0]))
    fa = FloatingAlgae(
        parameters={"biomass_floor": 0.0, "rewet_seed": 25.0},
        nal=1, time_step=_DT,
    )
    _, diag = _wire([fa], r)

    # Step 1: all wet (establishes prev_wet; no transition).
    fa.run(_T0, r)
    wet_only = r.get("algae_floating").values.copy()
    assert diag.floor_seed_events.get("algae_floating", 0.0) == 0.0, (
        "no seed should fire while continuously wet"
    )

    # Step 2: cell 0 goes DRY (depth ~ 0); biomass crashes via the
    # dry-cell path -> set it low to mimic a dried-out cell.
    r.register("depth", _da([0.0, 1.5, 1.5]))
    r.register("algae_floating", _da([0.0, 40.0, 40.0]))
    fa.run(_T0 + _DT, r)

    # Step 3: cell 0 REWETS -> must be reseeded to >= rewet_seed;
    # cells 1,2 (continuously wet, floor=0) untouched.
    r.register("depth", _da([1.5, 1.5, 1.5]))
    pre = r.get("algae_floating").values.copy()
    fa.run(_T0 + 2 * _DT, r)
    post = r.get("algae_floating").values

    assert post[0] >= 25.0 - 1e-9, (
        f"rewet cell not reseeded to >= rewet_seed (got {post[0]})"
    )
    # Continuously-wet, floor=0 cells: unchanged by the floor/seed step
    # (their value is whatever the kinetics produced -- compare against
    # a no-seed control run).
    rc = _floating_reg()
    fc = FloatingAlgae(parameters={}, nal=1, time_step=_DT)
    _wire([fc], rc)
    fc.run(_T0, rc)
    rc.register("depth", _da([0.0, 1.5, 1.5]))
    rc.register("algae_floating", _da([0.0, 40.0, 40.0]))
    fc.run(_T0 + _DT, rc)
    rc.register("depth", _da([1.5, 1.5, 1.5]))
    fc.run(_T0 + 2 * _DT, rc)
    np.testing.assert_array_equal(
        post[1:], rc.get("algae_floating").values[1:],
    )
    assert diag.floor_seed_events.get("algae_floating", 0.0) > 0.0
    assert any(rec["kind"] == "rewet" for rec in diag.floor_seed_log)


def test_h2_5_coupled_demo_stable_with_attrib_and_floor():
    """Full coupled demo with 2 attribution tracers + a floating
    biomass floor runs finite over 48 substeps and the tracer state
    evolves; nothing blows up."""
    demo = build_nsm1_demo(
        n_attrib_tracers=2,
        process_parameters={
            "AttributionTracer": {"n_attrib_tracers": 2,
                                   "attrib_decay": [0.0, 1.0],
                                   "attrib_is_age": [0, 0]},
            "FloatingAlgae": {"biomass_floor": 1.0},
        },
    )
    # seed the tracers so decay is observable
    demo.registry.register(
        "attrib_tracer",
        demo.registry.get("attrib_tracer") * 0.0
        + xr.DataArray(np.array([3.0, 3.0]), dims="attrib_tracer"),
    )
    snap = demo.registry.get("attrib_tracer").copy()
    demo.run(_T0, n_steps=48)
    for name in demo.registry.keys():
        assert np.isfinite(demo.registry.get(name).values).all(), (
            f"{name!r} non-finite with attrib+floor on"
        )
    assert not np.array_equal(
        demo.registry.get("attrib_tracer").values, snap.values
    ), "attrib_tracer did not evolve -> kinetics inert"
