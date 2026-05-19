"""H2-4 D-HAB-LUXP / D-H24-SCOPE: benthic Droop variable-internal-quota
(P-luxury) V&V.

V&V principle (locked, extraction doc `hab_h2_4_droop_pluxury_extraction.md`):
**no W2 oracle** (W2 algae are fixed-stoichiometry). The cross-checks
are the verbatim **QUAL2Kw beta source**
(`qual2kw-ver6/beta08a07_ivf/f90/classIntegral.f90`), **WASP8**
(periphyton/macroalgae Eq.23 / Eq.40), and the **Droop (1968/1974)**
primary literature. Droop on **benthic algae only** (D-H24-SCOPE);
suspended phytoplankton stays fixed-stoich (the QUAL2Kw-beta / WASP /
NSM1 consensus -- FloatingAlgae has no `p_luxury_option`).

Coverage:

* bit-identical default gate (`p_luxury_option == 0` -> no quota
  state -> byte-for-byte the integrated base);
* Tier-5 QUAL2Kw source equation parity (rtol 1e-12): growth
  `1 - q0/q` clamp (classIntegral.f90:4011-4070), uptake
  `rho_max*[ext/(Ks+ext)]*[Kq/(Kq+(q-q0))]` (:4245-4282), and the
  quota dynamics `dQ = U - q*death` with death->OrgP at the current
  quota (:4301-4302,4483,4577), excretion 0, respiration not a quota
  sink;
* WASP Eq.23 / Eq.40 structural equivalence;
* Droop (1968/1974) analytical: the `mu/mu_max = 1 - q0/q` growth law
  and the steady-state quota balance `U == q*death`;
* coupled stability of the full demo with the feature on.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae
from clearwater_modules_v3.processes.phosphorus import Phosphorus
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


def _benthic_registry(intra_p: list[float] | None = None) -> InMemoryRegistry:
    r = InMemoryRegistry()
    state = {
        "benthic_algae": _da([20.0, 25.0, 30.0]),
        "ammonium": _da([0.05, 0.08, 0.10]),
        "nitrate": _da([3.0, 4.0, 5.0]),
        "tip": _da([0.20, 0.30, 0.40]),
        "depth": _da([1.2, 1.5, 1.8]),
        "water_temperature": _da([18.0, 20.0, 22.0]),
        "solar_radiation": _da([220.0, 250.0, 280.0]),
        "oxygen_dissolved": _da([8.0, 7.5, 7.0]),
    }
    for k, v in state.items():
        r.register(k, v)
    if intra_p is not None:
        r.register("balgae_intra_p", _da(intra_p))
    return r


def _wire(processes, registry):
    model = _DemoModel(processes)
    diag = Diagnostics()
    model.diagnostics = diag
    for p in processes:
        p.diagnostics = diag
        p.init_process(model, registry)
    return model, diag


def _clip01(x):
    return np.clip(x, 0.0, 1.0)


# ---------------------------------------------------------------------------
# 1. Bit-identical default gate (p_luxury_option == 0)
# ---------------------------------------------------------------------------


def test_h2_4_default_off_bit_identical():
    """Default `p_luxury_option == 0` (no `balgae_intra_p` registered):
    quotas stay None, no cached uptake, the death-cache effective ratio
    is the literal `rpb`, `limit_phosphorus` is the inherited
    external-Monod factor verbatim, and the benthic trajectory is
    byte-for-byte a run with the parameter entirely absent."""
    reg_a = _benthic_registry()  # no balgae_intra_p
    reg_b = _benthic_registry()
    ba_a = BenthicAlgae(parameters={"p_luxury_option": 0}, time_step=_DT)
    ba_b = BenthicAlgae(parameters={}, time_step=_DT)  # param absent
    _wire([ba_a], reg_a)
    _wire([ba_b], reg_b)

    t = _T0
    for _ in range(12):
        ba_a.run(t, reg_a)
        ba_b.run(t, reg_b)
        t += _DT

    # Feature inert.
    assert ba_a._droop_qp is None and ba_a._droop_qn is None
    assert float(np.sum(np.asarray(ba_a.balgae_p_uptake))) == 0.0
    rpb = ba_a.BWp / ba_a.BWd
    np.testing.assert_array_equal(np.asarray(ba_a._eff_rpb()), rpb)
    # limit_phosphorus == the inherited FloatingAlgae factor verbatim.
    from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
    conc = reg_a.get("tip")
    f_inherited = FloatingAlgae.limit_phosphorus(
        ba_a, concentration=conc, fraction_dissolved=1.0
    )
    np.testing.assert_array_equal(
        np.asarray(ba_a.limit_phosphorus(
            concentration=conc, fraction_dissolved=1.0)),
        np.asarray(f_inherited),
    )
    # Byte-identical benthic trajectory: param present-and-0 vs absent.
    np.testing.assert_array_equal(
        reg_a.get("benthic_algae").values,
        reg_b.get("benthic_algae").values,
    )


def test_h2_4_default_off_demo_byte_identical():
    """Demo-level bit-identical gate: a `p_luxury_option=0` demo is
    byte-for-byte a plain demo over 12 substeps (the
    feature-off-no-new-variable discipline)."""
    d0 = build_nsm1_demo(p_luxury_option=0)
    dp = build_nsm1_demo()
    assert "balgae_intra_p" not in d0.registry
    t = _T0
    for _ in range(12):
        d0.step(t)
        dp.step(t)
        t += _DT
    for k in dp.registry.keys():
        np.testing.assert_array_equal(
            d0.registry.get(k).values, dp.registry.get(k).values,
            err_msg=f"{k!r} diverged from a plain demo at p_luxury_option=0",
        )


# ---------------------------------------------------------------------------
# 2. Tier-5 QUAL2Kw source equation parity (rtol 1e-12)
# ---------------------------------------------------------------------------


def test_h2_4_tier5_qual2kw_growth_uptake_quota_parity():
    """QUAL2Kw classIntegral.f90 verbatim forms reproduced rtol 1e-12:

    * growth limit  ``phip = 1 - NIPbmin/NIPb`` clamp[0,1]  (:4011-4070)
    * uptake        ``rho_max*[ext/(ks+ext)]*[Kq/(Kq+(q-q0))]*biomass``
                    (:4245-4282; NLIM internal down-regulation)
    * quota dyn.    ``dIPb = U - NIPb*BotAlgDeath``  emergent dilution,
                    death->OrgP at the current quota (:4301-4302,4577),
                    excretion 0, respiration not a quota sink.
    """
    q0_p, kq_p, qup_max_p, ks_p = 0.5, 0.4, 0.06, 0.5
    intra0 = [0.30, 0.45, 0.60]
    reg = _benthic_registry(intra_p=intra0)
    ba = BenthicAlgae(
        parameters={
            "p_luxury_option": 1,
            "q0_p": q0_p, "kq_p": kq_p,
            "qup_max_p": qup_max_p, "ks_p_droop": ks_p,
        },
        time_step=_DT,
    )
    _wire([ba], reg)

    b0 = reg.get("benthic_algae").values.copy()
    ip0 = np.array(intra0, dtype=float)
    tip0 = reg.get("tip").values.copy()
    dpth = reg.get("depth").values.copy()
    fb, fw = ba.Fb, ba.Fw

    ba.run(_T0, reg)

    # q = Q/biomass on the QUAL2Kw NIPb basis (self-consistent inverse
    # of the U_vol=U_areal*Fb/depth mapping).
    q_exp = ip0 * dpth / (fb * b0)
    np.testing.assert_allclose(
        np.asarray(ba._droop_qp), q_exp, rtol=1e-12,
        err_msg="cell quota q_p != intra*depth/(Fb*biomass)",
    )

    # Growth limit: phip = clip01(1 - q0/q)  (classIntegral.f90:4011-4070)
    fp_exp = _clip01(1.0 - q0_p / q_exp)
    np.testing.assert_allclose(
        np.asarray(ba.limit_phosphorus(
            concentration=reg.get("tip"), fraction_dissolved=1.0)),
        fp_exp, rtol=1e-12,
        err_msg="benthic Droop growth limit != 1 - q0/q (clamped)",
    )

    # Uptake: rho_max*[ext/(ks+ext)]*[Kq/(Kq+(q-q0))]*biomass*Fb/depth
    # (classIntegral.f90:4245-4282). fdp=1 at kdpo4=0 -> srp=tip.
    srp = tip0
    ext = srp / (ks_p + srp)
    nlim = _clip01(kq_p / (kq_p + (q_exp - q0_p)))
    u_vol_exp = qup_max_p * ext * nlim * b0 * fb / dpth
    np.testing.assert_allclose(
        np.asarray(ba.balgae_p_uptake), u_vol_exp, rtol=1e-12,
        err_msg="benthic Droop uptake != QUAL2Kw NLIM form",
    )

    # Death routes the internal P to OrgP at the CURRENT quota
    # (classIntegral.f90:4577): orgp_mort = q * Fw*Fb*BotAlgDeath/depth.
    ab_death = np.asarray(ba.balgae_death_rate, dtype=float)
    orgp_mort_exp = q_exp * fw * fb * ab_death / dpth
    np.testing.assert_allclose(
        np.asarray(ba.balgae_orgp_from_mortality_rate), orgp_mort_exp,
        rtol=1e-12, err_msg="death->OrgP not routed at the current quota",
    )

    # Quota dynamics dIPb = U - q*death (emergent dilution; no -mu*q;
    # excretion 0; respiration not a quota sink) (:4301-4302).
    intra_new_exp = ip0 + (u_vol_exp - orgp_mort_exp) * _DT_DAYS
    np.testing.assert_allclose(
        reg.get("balgae_intra_p").values, intra_new_exp, rtol=1e-12,
        err_msg="quota update != U - q*death (excretion 0)",
    )


def test_h2_4_wasp_eq23_eq40_structural_equivalence():
    """WASP8 periphyton/macroalgae corroboration: Eq.23 growth limit
    ``1 - q0P/qP`` (Droop 1974) and Eq.40 uptake
    ``U_max*[ext/(Ks+ext)]*[Kq/(Kq+(q-q0))]*a`` (Rhee 1973). The WASP
    variable grouping is algebraically identical to QUAL2Kw's NLIM
    grouping -- assert structural equivalence (rtol 1e-12)."""
    q0_p, kq_p, qup_max_p, ks_p = 0.45, 0.6, 0.05, 0.35
    intra0 = [0.50, 0.70, 0.90]
    reg = _benthic_registry(intra_p=intra0)
    ba = BenthicAlgae(
        parameters={
            "p_luxury_option": 1, "q0_p": q0_p, "kq_p": kq_p,
            "qup_max_p": qup_max_p, "ks_p_droop": ks_p,
        },
        time_step=_DT,
    )
    _wire([ba], reg)
    b0 = reg.get("benthic_algae").values.copy()
    ip0 = np.array(intra0, dtype=float)
    tip0 = reg.get("tip").values.copy()
    dpth = reg.get("depth").values.copy()
    ba.run(_T0, reg)
    q = ip0 * dpth / (ba.Fb * b0)

    # WASP Eq.23 (Droop 1974): growth limit factor.
    wasp_growth = _clip01(1.0 - q0_p / q)
    np.testing.assert_allclose(
        np.asarray(ba.limit_phosphorus(
            concentration=reg.get("tip"), fraction_dissolved=1.0)),
        wasp_growth, rtol=1e-12,
        err_msg="not equivalent to WASP Eq.23 1 - q0/q",
    )
    # WASP Eq.40 (Rhee 1973): U_max*Monod(ext)*Kq/(Kq+(q-q0))*a.
    wasp_uptake_areal = (
        qup_max_p
        * (tip0 / (ks_p + tip0))
        * _clip01(kq_p / (kq_p + (q - q0_p)))
        * b0
    )
    wasp_uptake_vol = wasp_uptake_areal * ba.Fb / dpth
    np.testing.assert_allclose(
        np.asarray(ba.balgae_p_uptake), wasp_uptake_vol, rtol=1e-12,
        err_msg="not equivalent to WASP Eq.40 uptake",
    )


# ---------------------------------------------------------------------------
# 3. Droop (1968/1974) analytical
# ---------------------------------------------------------------------------


def test_h2_4_droop_growth_law_analytical():
    """Droop (1968/1974) growth-quota law ``mu/mu_max = 1 - q0/q``:
    zero at the subsistence quota (q == q0), 0.5 at q == 2*q0, and
    asymptotes to 1 as q -> infinity. Set the quota directly to probe
    the closed form (independent of the dynamics)."""
    q0_p = 0.5
    reg = _benthic_registry(intra_p=[0.3, 0.3, 0.3])
    ba = BenthicAlgae(
        parameters={"p_luxury_option": 1, "q0_p": q0_p}, time_step=_DT
    )
    _wire([ba], reg)
    conc = reg.get("tip")
    for q_val, expect in [
        (q0_p, 0.0),            # subsistence -> no growth
        (2.0 * q0_p, 0.5),      # 1 - 1/2
        (10.0 * q0_p, 0.9),     # 1 - 1/10
        (1000.0 * q0_p, 0.999), # -> 1
    ]:
        ba._droop_qp = xr.full_like(conc, float(q_val))
        f = np.asarray(ba.limit_phosphorus(
            concentration=conc, fraction_dissolved=1.0))
        np.testing.assert_allclose(
            f, expect, rtol=1e-12,
            err_msg=f"Droop growth law violated at q={q_val}",
        )
    # Monotone non-decreasing in q (probe the actual limit_phosphorus).
    qs = np.linspace(q0_p, 50.0 * q0_p, 40)
    fs = []
    for q in qs:
        ba._droop_qp = xr.full_like(conc, float(q))
        fs.append(float(np.asarray(ba.limit_phosphorus(
            concentration=conc, fraction_dissolved=1.0))[0]))
    assert all(b >= a - 1e-15 for a, b in zip(fs, fs[1:]))


def test_h2_4_droop_steady_state_quota_balance():
    """Droop steady state (analytical): there is a unique quota q*
    where the uptake balances the death-routed loss (QUAL2Kw
    ``dIPb = U - NIPb*BotAlgDeath -> 0``, excretion 0), and it is a
    STABLE equilibrium (Droop 1968/1974). Root-find q* on the
    implemented forms (single step, fixed time-t biomass -- no
    biomass-decay coupling), confirm ``d(intra) ~ 0`` there, and that
    seeding above / below q* yields a restoring d(intra) (q < q* ->
    uptake-limited gain > 0; q > q* -> loss > 0)."""
    fb, h, b0, tip0 = 0.9, 1.5, 12.0, 5.0
    q0_p, kq_p, qup_max_p, ks_p = 0.4, 0.5, 0.6, 0.5

    def _probe(intra_val: float):
        r = InMemoryRegistry()
        for k, v in {
            "benthic_algae": _da([b0]),
            "ammonium": _da([0.05]), "nitrate": _da([3.0]),
            "tip": _da([tip0]), "depth": _da([h]),
            "water_temperature": _da([20.0]),
            "solar_radiation": _da([250.0]),
            "oxygen_dissolved": _da([8.0]),
        }.items():
            r.register(k, v)
        r.register("balgae_intra_p", _da([intra_val]))
        p = BenthicAlgae(
            parameters={
                "p_luxury_option": 1, "q0_p": q0_p, "kq_p": kq_p,
                "qup_max_p": qup_max_p, "ks_p_droop": ks_p,
            },
            time_step=_DT,
        )
        _wire([p], r)
        p.run(_T0, r)
        u = float(np.asarray(p.balgae_p_uptake).reshape(-1)[0])
        m = float(
            np.asarray(p.balgae_orgp_from_mortality_rate).reshape(-1)[0]
        )
        return u - m  # d(intra)/dt

    # q = intra*depth/(Fb*biomass) -> intra(q) = q*Fb*b0/h.
    def intra_of_q(q):
        return q * fb * b0 / h

    # Bisection for q* where g(q*) = U_vol - orgp_mort = 0. g is
    # decreasing in q (uptake down-regulates, death-routed loss rises).
    lo, hi = q0_p + 1e-6, 50.0 * q0_p
    g_lo, g_hi = _probe(intra_of_q(lo)), _probe(intra_of_q(hi))
    assert g_lo > 0.0 > g_hi, (
        f"no sign change bracketing q* (g_lo={g_lo}, g_hi={g_hi})"
    )
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _probe(intra_of_q(mid)) > 0.0:
            lo = mid
        else:
            hi = mid
    q_star = 0.5 * (lo + hi)

    # At q*: d(intra)/dt -> 0 (the steady-state balance).
    np.testing.assert_allclose(
        _probe(intra_of_q(q_star)), 0.0, atol=1e-9,
        err_msg="d(intra) != 0 at the root-found steady-state quota",
    )
    # Stable: q below q* -> net gain (>0); q above q* -> net loss (<0).
    assert _probe(intra_of_q(0.5 * q_star)) > 0.0, (
        "below q* the quota should refill (restoring) -> unstable SS"
    )
    assert _probe(intra_of_q(2.0 * q_star)) < 0.0, (
        "above q* the quota should draw down (restoring) -> unstable SS"
    )


# ---------------------------------------------------------------------------
# 4. Strict closed-system total-P conservation (Tier-1; the rigorous
#    Sum{TIP, OrgP, intra} = 0 proof -- the bulletproof volumetric
#    invariant, no clips so no injected mass)
# ---------------------------------------------------------------------------


def test_h2_4_closed_system_total_p_conservation():
    """Coupled BenthicAlgae + Phosphorus (lumped OrgP), settling /
    sediment / floating-algae off. Total P = tip + organic_phosphorus
    + sum(balgae_intra_p) is conserved to rtol 1e-9 with NO clip events
    (a clip would inject mass and void the invariant), and the kinetics
    are genuinely active."""
    r = InMemoryRegistry()
    state = {
        "benthic_algae": _da([10.0, 12.0, 14.0]),
        "ammonium": _da([0.05, 0.06, 0.07]),
        "nitrate": _da([3.0, 3.5, 4.0]),
        "tip": _da([5.0, 5.0, 5.0]),                  # large -> no clip
        "organic_phosphorus": _da([0.30, 0.35, 0.40]),
        "depth": _da([1.5, 1.5, 1.5]),
        "water_temperature": _da([20.0, 21.0, 22.0]),
        "solar_radiation": _da([240.0, 250.0, 260.0]),
        "oxygen_dissolved": _da([8.0, 8.0, 8.0]),
    }
    for k, v in state.items():
        r.register(k, v)
    # Redfield-seeded volumetric quota (q == rpb): intra = rpb*Fb*B/depth.
    rpb = 1.0 / 100.0
    fb = 0.9
    intra0 = rpb * fb * r.get("benthic_algae").values / r.get("depth").values
    r.register("balgae_intra_p", _da(list(intra0)))

    ba = BenthicAlgae(
        parameters={
            "p_luxury_option": 1,
            "q0_p": 0.5, "kq_p": 0.5,
            "qup_max_p": 0.05, "ks_p_droop": 0.5,  # gentle uptake
        },
        time_step=_DT,
    )
    ph = Phosphorus(
        parameters={
            "vsop": 0.0, "vs": 0.0,    # OrgP / particulate settling off
            "rpo4_20": 0.0,            # sediment P release off
            "kdpo4": 0.0,              # fdp=1 -> no TIP particulate sink
            "use_SedFlux": False,
        },
        time_step=_DT,
    )
    processes = [ba, ph]               # benthic produces, P consumes
    _, diag = _wire(processes, r)
    assert ph.use_benthic_algae and ph.benthic_algae_process is ba

    def total_p():
        return (
            float(r.get("tip").sum())
            + float(r.get("organic_phosphorus").sum())
            + float(r.get("balgae_intra_p").sum())
        )

    p0 = total_p()
    tip_0 = r.get("tip").values.copy()
    intra_pre = r.get("balgae_intra_p").values.copy()

    t = _T0
    for _ in range(24):  # 2 h
        for p in processes:
            p.run(t, r)
        t += _DT

    np.testing.assert_allclose(
        total_p(), p0, rtol=1e-9,
        err_msg="total-P (tip+OrgP+intra) not conserved",
    )
    # No clips (a clip would inject mass and make the invariant vacuous).
    assert diag.clip_events == {}, f"unexpected clips: {diag.clip_events}"
    # Kinetics genuinely active.
    assert not np.array_equal(r.get("tip").values, tip_0), (
        "TIP did not move -> Droop coupling inert, conservation vacuous"
    )
    assert not np.array_equal(
        r.get("balgae_intra_p").values, intra_pre
    ), "quota did not evolve -> test vacuous"


# ---------------------------------------------------------------------------
# 5. Coupled stability (full demo, feature on)
# ---------------------------------------------------------------------------


def test_h2_4_coupled_demo_stable_and_active():
    """The full coupled demo with Droop-P + Droop-N (option 2) runs
    finite over 60 substeps, the quota states evolve, and nothing
    blows up."""
    demo = build_nsm1_demo(p_luxury_option=2)
    snap0 = {k: demo.registry.get(k).copy() for k in demo.registry.keys()}
    demo.run(_T0, n_steps=60)
    for name in demo.registry.keys():
        da = demo.registry.get(name)
        assert np.isfinite(da.values).all(), (
            f"{name!r} non-finite after 60 substeps with Droop on"
        )
    for q in ("balgae_intra_p", "balgae_intra_n"):
        assert not np.array_equal(
            demo.registry.get(q).values, snap0[q].values
        ), f"{q!r} did not evolve -> Droop dynamics inert"
