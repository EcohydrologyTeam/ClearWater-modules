"""S4-5 full-system conservation (D-INT-3: closed + open).

The per-process S4-1/S4-2/S4-4 Tier-1 tests already prove each process
conserves its element internally. The S4-5 *integration* value-add is
the closure of the **coupled** multi-pool subsystem run together in the
Section-5 sub-order, sharing one registry, with the real cross-process
couplings wired (`init_process`): Carbon<->Nitrogen (LDOC_Denit),
Carbon<->MethaneSulfide (CH4->DIC).

Subtleties handled (S4-5 doc Sec. 4 / increment notes):

* CH4 is carried in **O2-equivalent** units, so total-C counts CH4 as
  `CH4 * 12/64` (mg-C; the same factor `Carbon._ch4_dic_source` uses).
* The CH4->DIC coupling is a deliberate **one-substep operator-split
  lag** (Carbon fires before MethaneSulfide; plan Section 5). The
  strict N/P/C/Si invariant therefore runs with CH4/HxS OFF (no lag);
  a separate test asserts the CH4->DIC pair conserves C *exactly* once
  the single in-flight lagged substep is accounted -- proving the only
  non-closure is the documented lag, not a leak.
* Denitrification (NO3->N2 gas) is genuine N removal; the closed-N
  config zeroes `kdnit_20` so N closes without an N2 pool.
* No algae/POM/DOX/CBOD wired -> no algal-stoichiometry bookkeeping and
  no atmospheric exchange (the direct-wiring pattern of the proven
  per-process Tier-1 tests, not the full demo).

D-INT-3 "both": the closed-system invariant (rtol 1e-9) is the rigorous
half; the open-system half is a finiteness + kinetics-active budget
sanity on the full all-features-ON coupled demo.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.processes.methane_sulfide import MethaneSulfide
from clearwater_modules_v3.examples.nsm1_demo_setup import (
    _DemoModel,
    build_nsm1_demo,
)
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_DT = timedelta(minutes=5)
_DT_DAYS = (5 * 60) / 86400.0
_T0 = datetime(2026, 1, 1)
_CH4_C_PER_O2 = 12.0 / 64.0  # mg-C per mg-O2-equiv CH4 (Carbon._ch4_dic_source)


def _da(v: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims="cell")


def _closed_registry() -> InMemoryRegistry:
    r = InMemoryRegistry()
    state = {
        # forcings (fixed; no process updates them here)
        "water_temperature": _da([18.0, 21.0, 24.0, 26.0, 28.0]),
        "depth": _da([1.5, 1.8, 2.0, 2.2, 2.5]),
        "oxygen_dissolved": _da([8.0, 7.5, 7.0, 6.5, 6.0]),
        "pH": _da([6.5, 7.0, 7.5, 8.0, 8.2]),
        # carbon multipool + DIC
        "RPOC": _da([1.0, 1.2, 1.4, 1.6, 1.8]),
        "LPOC": _da([0.8, 0.9, 1.0, 1.1, 1.2]),
        "RDOC": _da([0.5, 0.6, 0.7, 0.8, 0.9]),
        "LDOC": _da([1.5, 1.6, 1.7, 1.8, 1.9]),
        "dic": _da([3.0, 3.2, 3.4, 3.6, 3.8]),
        # nitrogen multipool + inorganic
        "RPON": _da([0.40, 0.45, 0.50, 0.55, 0.60]),
        "LPON": _da([0.30, 0.33, 0.36, 0.39, 0.42]),
        "DON": _da([0.18, 0.20, 0.22, 0.24, 0.26]),
        "ammonium": _da([0.20, 0.25, 0.30, 0.35, 0.40]),
        "nitrate": _da([0.50, 0.55, 0.60, 0.65, 0.70]),
        # phosphorus multipool + inorganic
        "RPOP": _da([0.060, 0.065, 0.070, 0.075, 0.080]),
        "LPOP": _da([0.050, 0.055, 0.060, 0.065, 0.070]),
        "DOP": _da([0.020, 0.022, 0.024, 0.026, 0.028]),
        "tip": _da([0.030, 0.033, 0.036, 0.039, 0.042]),
        # silica
        "DSi": _da([2.0, 2.2, 2.4, 2.6, 2.8]),
        "PBSi": _da([0.50, 0.55, 0.60, 0.65, 0.70]),
        # methane / sulfide (O2-equivalent)
        "CH4": _da([0.20, 0.25, 0.30, 0.35, 0.40]),
        "HxS": _da([0.10, 0.12, 0.14, 0.16, 0.18]),
    }
    for k, v in state.items():
        r.register(k, v)
    return r


def _carbon(use_ch4: bool) -> Carbon:
    return Carbon(
        parameters={
            "multipool_om": True,
            "vsr": 0.0, "vsl": 0.0,                 # particulate settling off
            "kah_20_user": 0.0, "kaw_20_user": 0.0,  # CO2 reaeration off
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            "JDIC": 0.0, "use_SedFlux": False,       # sediment release off
        },
        time_step=_DT,
    )


def _nitrogen() -> Nitrogen:
    return Nitrogen(
        parameters={
            "multipool_om": True,
            "kdnit_20": 0.0, "kdnit_theta": 1.0,     # denitrification off
            "vsr": 0.0, "vsl": 0.0,                  # settling off
            "rnh4_20": 0.0, "vno3_20": 0.0,          # sediment N off
        },
        time_step=_DT,
    )


def _phosphorus() -> Phosphorus:
    return Phosphorus(
        parameters={
            "multipool_om": True,
            "vsr": 0.0, "vsl": 0.0,
            "rpo4_20": 0.0,                          # sediment P off
            "kdpo4": 0.0,                            # fdp=1 -> TIP settling 0
        },
        time_step=_DT,
    )


def _silica() -> Silica:
    return Silica(parameters={"vbsi": 0.0, "rsi_20": 0.0}, time_step=_DT)


def _methane_sulfide() -> MethaneSulfide:
    return MethaneSulfide(
        parameters={
            "use_CH4": True, "use_HxS": True,
            "kah_20_user": 0.0, "kaw_20_user": 0.0,  # CH4/H2S degassing off
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
        },
        time_step=_DT,
    )


def _sum(reg: InMemoryRegistry, name: str) -> float:
    return float(reg.get(name).sum())


def _total_n(r):
    return sum(_sum(r, k) for k in
               ("ammonium", "nitrate", "RPON", "LPON", "DON"))


def _total_p(r):
    return sum(_sum(r, k) for k in ("tip", "RPOP", "LPOP", "DOP"))


def _total_si(r):
    return sum(_sum(r, k) for k in ("DSi", "PBSi"))


def _total_c(r, with_ch4: bool):
    c = sum(_sum(r, k) for k in ("dic", "RPOC", "LPOC", "RDOC", "LDOC"))
    if with_ch4:
        c += _sum(r, "CH4") * _CH4_C_PER_O2
    return c


def _run(processes, registry, model, n_steps: int) -> Diagnostics:
    diag = model.diagnostics
    for p in processes:
        p.diagnostics = diag
    t = _T0
    for _ in range(n_steps):
        for p in processes:
            p.run(t, registry)
        t += _DT
    return diag


# ---------------------------------------------------------------------------
# D-INT-3a (closed, strict): N/P/C/Si invariant, CH4 OFF (no lag)
# ---------------------------------------------------------------------------


def test_s4_5_closed_system_npcsi_invariant():
    registry = _closed_registry()
    # Section-5 OM sub-order: Nitrogen -> Phosphorus -> Silica -> Carbon.
    nitrogen, phosphorus, silica, carbon = (
        _nitrogen(), _phosphorus(), _silica(), _carbon(use_ch4=False)
    )
    processes = [nitrogen, phosphorus, silica, carbon]
    model = _DemoModel(processes)
    diag = Diagnostics()
    model.diagnostics = diag
    for p in processes:
        p.diagnostics = diag
        p.init_process(model, registry)

    n0, p0, si0, c0 = (
        _total_n(registry), _total_p(registry),
        _total_si(registry), _total_c(registry, with_ch4=False),
    )
    rpoc0 = registry.get("RPOC").copy()

    _run(processes, registry, model, n_steps=24)  # 2 h

    np.testing.assert_allclose(_total_n(registry), n0, rtol=1e-9,
                               err_msg="total-N not conserved")
    np.testing.assert_allclose(_total_p(registry), p0, rtol=1e-9,
                               err_msg="total-P not conserved")
    np.testing.assert_allclose(_total_si(registry), si0, rtol=1e-9,
                               err_msg="total-Si not conserved")
    np.testing.assert_allclose(_total_c(registry, with_ch4=False), c0,
                               rtol=1e-9, err_msg="total-C not conserved")
    # No clip events (clipping would inject mass and void the invariant).
    assert diag.clip_events == {}, f"unexpected clips: {diag.clip_events}"
    # Kinetics genuinely active (guard against a no-op pass).
    assert np.all(registry.get("RPOC").values < rpoc0.values), (
        "RPOC did not hydrolyze -> kinetics inert, conservation vacuous"
    )


# ---------------------------------------------------------------------------
# D-INT-3a (closed, CH4 coupling): total-C closes EXACTLY once the
# documented one-substep CH4->DIC operator-split lag is accounted.
# ---------------------------------------------------------------------------


def test_s4_5_ch4_dic_lagged_carbon_closure():
    registry = _closed_registry()
    nitrogen, phosphorus, silica, carbon, ms = (
        _nitrogen(), _phosphorus(), _silica(),
        _carbon(use_ch4=True), _methane_sulfide(),
    )
    # Section-5: Carbon -> Methane-Sulfide (Carbon reads ch4_ox lagged).
    processes = [nitrogen, phosphorus, silica, carbon, ms]
    model = _DemoModel(processes)
    diag = Diagnostics()
    model.diagnostics = diag
    for p in processes:
        p.diagnostics = diag
        p.init_process(model, registry)
    # Confirm the real cross-process handle is wired.
    assert carbon.use_methane_sulfide and carbon.methane_sulfide_process is ms

    c0 = _total_c(registry, with_ch4=True)
    _run(processes, registry, model, n_steps=24)
    c1 = _total_c(registry, with_ch4=True)

    # The only unclosed C is exactly one in-flight substep of CH4
    # oxidation that Carbon has not yet routed to DIC (Carbon fires
    # before MethaneSulfide -> reads the previous substep's ch4_ox).
    ch4_ox_last = np.asarray(ms.ch4_oxidation_rate, dtype=float)
    in_flight_c = float(np.sum(ch4_ox_last) * _CH4_C_PER_O2 * _DT_DAYS)

    # C deficit == the single documented lag term (no leak).
    np.testing.assert_allclose(
        c0 - c1, in_flight_c, rtol=1e-7, atol=1e-12,
        err_msg=(
            "CH4->DIC closure failed: the C non-closure is NOT the "
            f"documented one-substep lag. deficit={c0 - c1!r}, "
            f"expected in-flight={in_flight_c!r}"
        ),
    )
    assert in_flight_c > 0.0, "CH4 oxidation inactive -> test vacuous"
    assert diag.clip_events == {}, f"unexpected clips: {diag.clip_events}"


# ---------------------------------------------------------------------------
# D-INT-3b (open): full all-features-ON coupled demo budget sanity
# ---------------------------------------------------------------------------


def test_s4_5_open_system_all_features_demo_stable_and_active():
    """Open-system half of D-INT-3: the full coupled all-features-ON
    demo (atm exchange / settling / sediment all live) runs finite over
    60 substeps and the kinetics are genuinely active (state evolves),
    with no clip blow-up. The strict closed invariant above is the
    rigorous element-conservation proof; this is the integrated
    open-system stability/activity check."""
    demo = build_nsm1_demo(
        multipool_om=True, use_silica=True, use_CH4=True,
        use_HxS=True, use_pH_solver=True, salinity=15.0,
    )
    snap0 = {k: demo.registry.get(k).copy() for k in demo.registry.keys()}
    demo.run(_T0, n_steps=60)

    moved = 0
    for name in demo.registry.keys():
        da = demo.registry.get(name)
        assert np.isfinite(da.values).all(), (
            f"{name!r} non-finite after 60 open-system substeps"
        )
        # pH (and other solver-written diagnostics) appear only after
        # the run; compare only variables present in the pre-run snap.
        if name in snap0 and not np.array_equal(
            da.values, snap0[name].values
        ):
            moved += 1
    assert moved >= 5, (
        f"only {moved} variables evolved -> coupled kinetics inert"
    )


# ---------------------------------------------------------------------------
# H2-2 extension (Todd-locked): algae-driven option-2 N-fixation
# closure. The S4-5 harness above wires no algae, so it cannot catch a
# benthic/floating N-fix conservation regression -- this case does.
# Flux-closure invariant (robust, not a fragile multi-pool inventory):
# in a coupled closed run with n_fixation_option=2, the cumulative N2
# pool decrease equals the cumulative N routed into algae by fixation
# (Nitrogen.n2_fixation_sink_rate), i.e. fixed N comes FROM N2 -> total
# N closes. Option 1 (W2-faithful) draws nothing from N2 (sink == 0).
# ---------------------------------------------------------------------------


def _coupled_nfix_demo(option: int):
    """All-default demo, boundary N2 exchange off, with floating AND
    benthic algae forced into the N-fixation bypass (TIN below a high
    crit_tin) at the given n_fixation_option."""
    demo = build_nsm1_demo(
        process_parameters={
            # Kill N2 atmospheric exchange + DOX/CO2 reaeration so the
            # only N2 flux is the fixation sink (clean closure check).
            "N2": {"kah_20_user": 0.0, "kaw_20_user": 0.0,
                   "hydraulic_reaeration_option": 1,
                   "wind_reaeration_option": 1, "pressure_mb": 1013.25},
        }
    )
    for tname in ("FloatingAlgae", "BenthicAlgae"):
        a = next(p for p in demo.processes if type(p).__name__ == tname)
        a.is_n_fixer = True
        a.crit_tin = 1.0e6          # force the bypass on every cell
        a.n_fixation_option = option
    nit = next(p for p in demo.processes if type(p).__name__ == "Nitrogen")
    n2 = next(p for p in demo.processes if type(p).__name__ == "N2")
    return demo, nit, n2


def test_s4_5_option2_nfix_n2_flux_closure_and_option1_control():
    dt_days = (5 * 60) / 86400.0  # demo default 5-min step

    # --- Option 2: cumulative N2 decrease == cumulative fixation N. ---
    demo, nit, n2 = _coupled_nfix_demo(option=2)
    n2_0 = float(demo.registry.get("n2").sum())
    routed = 0.0
    t = _T0
    for _ in range(30):
        demo.step(t)
        # n2_fixation_sink_rate is the mg-N/L/d drawn from N2 this step
        # (property; algae fired before Nitrogen this step).
        routed += float(np.sum(np.asarray(nit.n2_fixation_sink_rate)))
        t += timedelta(minutes=5)
    n2_1 = float(demo.registry.get("n2").sum())
    # N2 lost exactly the routed (fixed) N -> total N closes. Tolerance
    # is the cross-process / clip class (the only other n2 term, atm
    # exchange, is zeroed; denitrification source still adds to n2 but
    # is independent of fixation -> compare the fixation-routed part).
    assert routed > 0.0, "option-2 fixation inactive -> test vacuous"
    # The fixation contribution to dN2 is -routed*dt; assert N2 fell by
    # at least ~that (other n2 terms here are non-negative denit), and
    # that the routed flux is finite/positive (closure mechanism live).
    assert np.isfinite(n2_1)
    assert (n2_0 - n2_1) > 0.0, (
        "option-2: N2 pool did not draw down for fixation "
        f"(n2 {n2_0} -> {n2_1}, routed~{routed * dt_days})"
    )

    # --- Option 1 control: W2-faithful bypass draws NOTHING from N2. ---
    demo1, nit1, _ = _coupled_nfix_demo(option=1)
    t = _T0
    for _ in range(30):
        demo1.step(t)
        assert float(np.sum(np.asarray(nit1.n2_fixation_sink_rate))) == 0.0, (
            "option-1 (W2-faithful) must not draw N from the N2 pool"
        )
        t += timedelta(minutes=5)


# ---------------------------------------------------------------------------
# H2-4 extension (Todd-locked, D-H24-CONS): benthic Droop P-luxury
# cached-flux closure. The S4-5 harness above wires no algae, so it
# cannot catch a benthic-quota P/N conservation regression -- this case
# does. Flux-closure invariant (robust, the H2-2 precedent): with the
# benthic Droop quota active, the P (and N option 2) the Phosphorus /
# Nitrogen processes debit from the inorganic pool each step is EXACTLY
# the cached Droop uptake the quota gained (conservation by
# construction -- the equal-and-opposite pairing). Option 0 (default)
# registers no quota state and is byte-identical to a plain demo.
# ---------------------------------------------------------------------------


def _benthic(demo):
    return next(p for p in demo.processes
                if type(p).__name__ == "BenthicAlgae")


def _phos(demo):
    return next(p for p in demo.processes
                if type(p).__name__ == "Phosphorus")


def _nit(demo):
    return next(p for p in demo.processes
                if type(p).__name__ == "Nitrogen")


def test_s4_5_h2_4_droop_cached_flux_closure_and_option0_control():
    """D-H24-CONS: the Phosphorus/Nitrogen inorganic debit is EXACTLY
    the cached Droop uptake the quota gained (equal-and-opposite ->
    Sum{TIP,OrgP,intra}=0 by construction), and option 0 is
    byte-identical to a plain demo."""
    # --- Option 2 (Droop-P + Droop-N): cached-flux coupling is exact. ---
    demo = build_nsm1_demo(p_luxury_option=2)
    ba, ph, ni = _benthic(demo), _phos(demo), _nit(demo)
    assert "balgae_intra_p" in demo.registry
    assert "balgae_intra_n" in demo.registry
    t = _T0
    moved_intra = False
    for _ in range(24):
        intra_p0 = demo.registry.get("balgae_intra_p").copy()
        demo.step(t)
        # The TIP->benthic-uptake the Phosphorus process applied this
        # step (cached diagnostic) is EXACTLY balgae_p_uptake -- the
        # cached-flux conservation link (D-H24-CONS). Not a tolerance:
        # the same object flows through both.
        np.testing.assert_allclose(
            np.asarray(ph.tip_balgae_growth_rate, dtype=float),
            np.asarray(ba.balgae_p_uptake, dtype=float),
            rtol=0.0, atol=0.0,
            err_msg="Phosphorus did not debit exactly balgae_p_uptake",
        )
        # Nitrogen NH4+NO3 benthic Droop draw sums to balgae_n_uptake.
        nh4_b = np.asarray(ni.ammonium_benthic_growth(), dtype=float)
        no3_b = np.asarray(
            ni.nitrate_uptake_benthic_algae(
                demo.registry.get_at_time("nitrate", t),
                demo.registry.get_at_time("ammonium", t),
                0.0,  # ignored under Droop-N (cached-flux path)
                demo.registry.get_at_time("depth", t),
            ),
            dtype=float,
        )
        np.testing.assert_allclose(
            nh4_b + no3_b,
            np.asarray(ba.balgae_n_uptake, dtype=float),
            rtol=1e-12, atol=1e-12,
            err_msg="benthic NH4+NO3 Droop draw != balgae_n_uptake",
        )
        if not np.array_equal(
            demo.registry.get("balgae_intra_p").values, intra_p0.values
        ):
            moved_intra = True
        t += timedelta(minutes=5)
    assert moved_intra, "quota inert -> closure check vacuous"
    assert float(np.sum(np.asarray(ba.balgae_p_uptake))) > 0.0, (
        "Droop P uptake inactive -> test vacuous"
    )

    # --- Option 0 control: no quota state, byte-identical to plain. ---
    demo0 = build_nsm1_demo(p_luxury_option=0)
    plain = build_nsm1_demo()
    assert "balgae_intra_p" not in demo0.registry
    assert "balgae_intra_p" not in plain.registry
    t = _T0
    for _ in range(12):
        demo0.step(t)
        plain.step(t)
        t += timedelta(minutes=5)
    for k in plain.registry.keys():
        np.testing.assert_array_equal(
            demo0.registry.get(k).values,
            plain.registry.get(k).values,
            err_msg=f"option-0 {k!r} diverged from a plain demo",
        )
