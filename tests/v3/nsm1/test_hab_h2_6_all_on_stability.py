"""H2-6 all-HAB-on coupled stability + activity over the full demo.

Spec §5 (H2-6): "all-HAB-on coupled stability ... the HAB analogue of
the order-of-record + parity gates." This file is the open-system
half: every per-group HAB option enabled simultaneously + every NSM2
S4 feature on, run for many substeps; assert finite, kinetics active,
no clip blow-up, and the non-conservative-by-design ledger
(``Diagnostics.floor_seed_events``) populated.

Closure is asserted ELSEWHERE on the closure-capable subset:
``test_s4_5_conservation.py`` -- option-2 N-fixation flux closure
(H2-2) and the H2-4 Droop cached-flux closure + option-0 control;
``test_hab_h2_3_toxin.py`` -- the toxin Tier-1 mass balance;
``test_hab_h2_4_droop.py`` -- the strict closed total-P (rtol 1e-9,
no clips); ``test_hab_h2_5_attrib_floor.py`` -- the conservative
attribution-tracer Tier-1 invariant. Floor / seed and the
biomass-tagged attribution variant are non-conservative by design
(D1, D-HAB-FLOOR-LEDGER); the LEDGER is the contract, not closure.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

_T0 = datetime(2026, 1, 1)
_DT = timedelta(minutes=5)


def _all_hab_on_demo():
    """The maximal HAB + NSM2 demo: every per-group H2 option + every
    S4 feature simultaneously on. The per-group HAB params are the
    spec defaults / well-defined placeholders (calibrate before
    production use)."""
    return build_nsm1_demo(
        # NSM2 / S4 features
        multipool_om=True, use_silica=True,
        use_CH4=True, use_HxS=True, use_pH_solver=True,
        salinity=10.0,
        # H2-3 / H2-4 / H2-5 demo-level switches
        n_toxins=2, n_attrib_tracers=2, p_luxury_option=2,
        process_parameters={
            "FloatingAlgae": {
                # H2-1: Thornton-Lessem + Platt-Jassby + buoyant surface-light
                "t_response_option": 1,
                "light_limitation_option": 4,
                "alpha_pi": 0.01, "beta_pi": 0.001,
                "is_buoyant": True,
                "surface_light_option": 1,
                "f_surf": 0.5,
                # H2-2: N-fix option 2 + low-DO clock + DO3 gate
                "n_fixation_option": 2,
                "is_n_fixer": True,
                "crit_tin": 1.0e6,           # force the bypass on every cell
                "low_do_option": 1,
                "o2lim": 2.0,
                "am_low_do": 0.1,
                "crit_t_low_do": 0.5,
                # H2-5: biomass floor (binds; rewet_seed irrelevant -- no dry/rewet here)
                "biomass_floor": 60.0,        # > algae_floating IC 40 ug-Chla/L
                "rewet_seed": 0.0,
            },
            "BenthicAlgae": {
                "t_response_option": 1,
                "b_light_limitation_option": 4,
                "alpha_pi": 0.01, "beta_pi": 0.001,
                "n_fixation_option": 2,
                "is_n_fixer": True,
                "crit_tin": 1.0e6,
                "low_do_option": 1,
                "o2lim": 2.0,
                "am_low_do": 0.1,
                "crit_t_low_do": 0.5,
                "p_luxury_option": 2,        # H2-4 (also threaded via build_nsm1_demo kwarg)
                "biomass_floor": 30.0,        # > benthic_algae IC 24 g-D/m^2
                "rewet_seed": 0.0,
            },
            # H2-3 toxin: non-zero kinetics so the tracer evolves
            "Toxin": {
                "n_toxins": 2,
                "toxin_prod_frac": 0.05,
                "toxin_yield": 0.02,
                "toxin_release": 0.1,
                "toxin_decay": 0.3,
            },
            # H2-5 attribution: one conservative + one first-order
            "AttributionTracer": {
                "n_attrib_tracers": 2,
                "attrib_decay": [0.0, 1.0],
                "attrib_is_age": [0, 0],
            },
        },
    )


def test_h2_6_all_hab_on_demo_stable_and_active():
    """All-HAB-on demo runs finite over 96 substeps (8 h at 5-min dt),
    every registered variable stays finite, and a meaningful number of
    states actually evolve (the coupled kinetics are not inert)."""
    demo = _all_hab_on_demo()
    # Seed attribution tracers so first-order decay is observable.
    demo.registry.register(
        "attrib_tracer",
        demo.registry.get("attrib_tracer") * 0.0
        + xr.DataArray(np.array([5.0, 5.0]), dims="attrib_tracer"),
    )
    snap0 = {k: demo.registry.get(k).copy() for k in demo.registry.keys()}

    demo.run(_T0, n_steps=96)

    # 1) Every variable finite (no NaN/inf -> no blow-up).
    for name in demo.registry.keys():
        da = demo.registry.get(name)
        assert np.isfinite(da.values).all(), (
            f"{name!r} non-finite after 96 all-HAB-on substeps"
        )

    # 2) The coupled kinetics are genuinely active (many states moved).
    moved = sum(
        1 for name in demo.registry.keys()
        if name in snap0
        and not np.array_equal(
            demo.registry.get(name).values, snap0[name].values
        )
    )
    assert moved >= 10, (
        f"only {moved} variables evolved -> all-HAB-on coupling inert"
    )

    # 3) The H2-3..H2-5 added states all moved (the new mechanisms
    # exercised the integrator, not just the S4 base).
    for q in ("toxin_intra", "toxin_extra", "balgae_intra_p",
              "balgae_intra_n", "attrib_tracer"):
        assert not np.array_equal(
            demo.registry.get(q).values, snap0[q].values
        ), f"{q!r} did not evolve -> H2 mechanism inert under all-on"


def test_h2_6_floor_seed_ledger_populated_under_binding_floor():
    """The biomass floor binds in the all-HAB-on demo (set above the
    IC) -> the non-conservative ledger
    ``Diagnostics.floor_seed_events`` is populated (the contract;
    D-HAB-FLOOR-LEDGER). This is the ASSERTION the spec recommends
    for the floor/seed/attrib-tagged-future non-conservatives -- not
    closure."""
    demo = _all_hab_on_demo()
    demo.run(_T0, n_steps=24)
    diag = demo.model.diagnostics
    # Both the dataclass fields exist (back-compat -- existing
    # Diagnostics() callers see empty dict/list).
    assert isinstance(diag.floor_seed_events, dict)
    assert isinstance(diag.floor_seed_log, list)
    # With floor=60 >> IC 40 on floating algae, the floor binds every
    # step the cell is wet -> the ledger has entries.
    assert "algae_floating" in diag.floor_seed_events, (
        "floating biomass floor did not bind -> ledger empty "
        f"(events={diag.floor_seed_events})"
    )
    assert diag.floor_seed_events["algae_floating"] > 0.0
    assert any(
        rec.get("kind") == "floor" and rec.get("name") == "algae_floating"
        for rec in diag.floor_seed_log
    ), "no per-cell floor record in the ledger detail log"


def test_h2_6_no_clip_blowup_under_all_on():
    """Clip-event blow-up under the all-HAB-on coupling would indicate
    a defect. The contract of the all-on stability test is
    **stability + activity** (closure is asserted ELSEWHERE on the
    closure-capable subset, with ICs sized to prevent clip-injected
    mass -- e.g., ``test_h2_4_closed_system_total_p_conservation``).

    Two narrower assertions:

    1. The **H2-new transported states** (toxin intra/extra, the
       benthic Droop quotas, the attribution tracers) must not clip
       at all under the all-on demo -- their kinetics are well-
       behaved with the wired params.
    2. The **total clip count is bounded** below a blow-up threshold.
       Under the demo's aggressive placeholder Droop uptake
       (``qup_max_p=1.0`` vs ``tip~0.07``) the inorganic pools
       legitimately drain to 0 each substep and clip -- a documented
       placeholder-calibration behaviour (the H2-4 dedicated closure
       tests use sized ICs to avoid it). That is NOT a blow-up; the
       total is O(n_cells*n_substeps), not orders of magnitude more.
    """
    demo = _all_hab_on_demo()
    demo.run(_T0, n_steps=96)
    diag = demo.model.diagnostics

    # (1) H2-new states must not clip.
    for s in ("toxin_intra", "toxin_extra", "balgae_intra_p",
              "balgae_intra_n", "attrib_tracer"):
        assert diag.clip_events.get(s, 0) == 0, (
            f"H2-new state {s!r} clipped {diag.clip_events[s]} times "
            f"-> kinetics defect in the H2 mechanism"
        )

    # (2) Bounded total. With 5 cells * 96 substeps = 480
    # potential-clip slots per state and a few states draining under
    # the placeholder Droop, expect O(1000) clips at most -- a true
    # blow-up would be 10^4-10^5+.
    total_clips = sum(diag.clip_events.values())
    assert total_clips < 5000, (
        f"clip blow-up: total {total_clips} clips, "
        f"events={diag.clip_events}"
    )
