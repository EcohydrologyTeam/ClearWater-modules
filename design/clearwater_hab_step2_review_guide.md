# HAB Step-2 — LimnoTech Review Guide

**Phase:** H2-6 (Step-2 closing phase — V&V hardening + reviewer
docs). **Date:** 2026-05-19. **Branch:** `hab/step2` (parent chain
off Step-4 final `eeb7591`; the integrated NSM2 base also carries
Steps-1 and -3). **Status of HAB code:** H2-0…H2-5 complete,
committed, pushed; full v3 suite **766 passed, 0 failed** at the
last H2-5 gate (the H2-6 closing-phase additions are non-feature
V&V tests; the gate stays green by construction). Every per-group
HAB option is **default-off** and the all-default trajectory is
**byte-for-byte the integrated base** -- the bit-identical structural
gate is re-asserted at every phase.

> **Naming forward-reference (read once).** This document and the
> code/tests use the current `clearwater_modules_v3` import path. The
> repository / package is expected to be renamed to
> **ClearWater-processes** (`from clearwater import processes`); when
> that rename lands, every `clearwater_modules_v3...` path here maps
> 1:1 to the new namespace. Single mention — assume it applies
> throughout. The cutover is the author's out-of-band action.

> **Merge gate (binding).** `hab/step2` is **not** to be merged into
> `streaming` (or `main`) until the author has met with LimnoTech to
> review the branch. The subsequent `streaming → main` merge and the
> probable repository rename are the author's out-of-band actions.

---

## 1. What Step-2 added (feature inventory)

| # | Mechanism | Default | Where it lives |
|---|---|---|---|
| H2-1 | Thornton-Lessem T-response; Platt-Jassby light (+ benthic point-form); buoyant surface-light sub-model | off | `parameters/algae.py`, `parameters/balgae.py`; `processes/floating_algae.py`, `processes/benthic_algae.py` |
| H2-2 | Cyanobacterial N-fixation (options 0/1/2); low-DO mortality clock + W2 DO3 anoxic-respiration gate | off | algae/balgae params; floating_algae.py / benthic_algae.py; `processes/nitrogen.py` (option-2 closure); `processes/n2.py` (option-2 sink) |
| H2-3 | Cyanotoxin tracer (W2 ALGAE_TOXINS, 4-toxin, intra + extra) | off (`n_toxins=0`) | new `parameters/toxin.py`, `processes/toxin.py` |
| H2-4 | Benthic Droop variable-internal-quota P-luxury (+ Droop-N option) | off (`p_luxury_option=0`) | balgae params; `processes/benthic_algae.py` (limit_phosphorus/limit_nitrogen overrides, run-internal quota integrator); cross-process P/N cached-flux debit in `processes/phosphorus.py`, `processes/nitrogen.py` |
| H2-5 | Source-attribution + water-age tracers (W2 GENERIC_CONST + WATER_AGE); biomass floor + rewet seeding | off (`n_attrib_tracers=0`, `biomass_floor=rewet_seed=0`) | new `parameters/attribution_tracer.py`, `processes/attribution_tracer.py`; algae/balgae params; floating_algae floor helper inherited by benthic_algae |

Every transported state H2-3..H2-5 adds (`toxin_intra/extra`,
`balgae_intra_p/n`, `attrib_tracer`) is **registered ONLY when the
owning option is on** — the "feature-off-no-new-variable" discipline
established by CH4/HxS/salinity in S4-2.5/S4-4 and continued through
H2-3..H2-5. The trajectory variable set at the default is unchanged.

## 2. HAB chain (commits, in order)

| Sha | Phase | What landed |
|---|---|---|
| `0e3f656` | spec | HAB Step-2 design specification |
| `2a24910` | H2-0 | Hook reconciliation + locked decision log |
| `4a8d5fc` | join | Integrate Step-3 (sediment diagenesis) into the HAB base |
| `7670fdf` | join | Integration reconciliation: retire stale `use_SedFlux` guards |
| `b415e00` → `ce2356e` | H2-1 | Temperature (Thornton-Lessem) + light (Platt-Jassby, buoyant surface) |
| `73bef83` → `5e10979` | H2-2 | N-fixation (0/1/2) + low-DO clock + DO3 gate |
| `c8a4513` → `c0723f8` | H2-3 | Cyanotoxin tracer (W2 ALGAE_TOXINS) |
| `459795d` → `5ce70bc` | H2-4 | Benthic Droop P-luxury internal quota |
| `6c13b01` | H2-5 | Source-attribution / water-age tracers + biomass floor / rewet seeding |
| (this commit) | H2-6 | Integration / order-of-record / MMS / reviewer guide |

H2-WIP shas are honest intermediate snapshots; phase-complete shas
each carried a full green v3 gate at the time:

* H2-1 → 728+ ; H2-2 → 734+ ; H2-3 → 742 → 746 ;
  H2-4 → 755 ; H2-5 → 766 ; H2-6 (this) → 766 + the closing tests.

## 3. Locked decision summary (H2-0 + each phase's extraction doc)

| ID | Phase | Decision (short) |
|---|---|---|
| **D-HAB-T** | H2-0 | W2 4-coefficient Thornton-Lessem (`at1..at4`, `ak1..ak4`); re-map the Step-1 reserved `t_opt/kt1/kt2`; per-group `t_response_option` (0 legacy, default; 1 TL) |
| **D-HAB-NFIX** | H2-0 | Both options offered; default off. 0=off; 1=W2-faithful uptake-bypass (non-conservative, Tier-5 vs W2); 2=mass-conservative via the NSM1 `N2` process |
| **D-HAB-TOX** | H2-0 | **Full W2 4-toxin** model (overrides spec §4 single-toxin recommendation); intra + extra per (toxin, group); gated by `n_toxins` |
| **D-HAB-LUXP** | H2-0 | Full Droop behind `p_luxury_option` (0 off; 1 Droop-P; 2 Droop-P + Droop-N); default off |
| **D-HAB-BUOY** | H2-0 | (a) surface-light sub-model only, default off; (b) buoyancy-driven vertical migration EXCLUDED |
| **D-H22-DO3** | H2-2 extraction | W2 DO3 anoxic-respiration gate bundled into the low-DO option |
| **D-H22-OPT2-CONS** | H2-2 extraction | Option-2 closure via the explicit N2→algal-N flux on the existing NSM1 N2 process |
| **D-H23-COUNT/STATE** | H2-3 extraction | `n_toxins`-gated `(cell, toxin)` state, group-aggregated production (the W2 ALG-array reading) |
| **D-H24-SCOPE** | H2-4 extraction | **Droop on benthic algae ONLY**; floating phyto stays fixed-stoich (the W2 / QUAL2Kw-beta / WASP / NSM1 consensus) |
| **D-H24-FORM** | H2-4 extraction | QUAL2Kw + WASP consensus: growth `1−q0/q`; uptake `ρmax·[ext/(Ks+ext)]·[Kq/(Kq+(q−q0))]·biomass`; emergent dilution (`q=Q/B`); death→organic + excretion→inorganic at current quota; respiration NOT a quota sink; no `qmax` |
| **D-H24-CONS** | H2-4 extraction | **Bulletproof volumetric invariant**: P/N processes debit the cached Droop uptake EXACTLY (`balgae_p_uptake`/`balgae_n_uptake`); `d(intra) = U_vol − orgp_mort` ⇒ `Σ{TIP, OrgP, intra} = 0` by construction, independent of any Fb/depth/Fw·Fb convention |
| **D-H24-MEM** | H2-4 extraction | Memory `project_qualk-vs-nsm1-algae-findings` corrected (QUAL2Kw-beta is benthic-only Droop; no INp/IPp) |
| **D-HAB-ATTRIB / D2** | H2-5 extraction | Passive / first-order (+ optional Q10) / water-age tracers NOW (fully W2 `GENERIC_CONST` / `WATER_AGE`-grounded, decoupled, headless-testable); biomass-tagged variant reserved as an inert hook (`attrib_biomass_tag`) — needs driver-supplied inflow source fractions, no demo exercise path, no W2 oracle |
| **D1** | H2-5 extraction | W2 `ALG_MIN` is NOT in the in-use W2 tree (`W2_v45_ERDC25coding_2025-02-28`; exhaustively verified) → biomass floor implemented as a **v3-native non-conservative calibration device**, bit-identical at default 0, ledger-logged; W2 `ALG_MIN` cited as a **prior-W2-version precedent** (no this-tree Tier-5 oracle); rewet seeding stays v3-native (as specced) |
| **D-HAB-FLOOR-LEDGER** | H2-5 extraction | Injected floor / seed mass logged to a `Diagnostics.floor_seed_events`/`floor_seed_log` pair symmetric to the clip ledger; the S4-5 conservation harness is **NOT** extended for floor/seed/attrib (non-conservative by design — the ledger IS the contract) |

The per-phase extraction docs (`design/hab_step2_gap_and_hooks.md`,
`design/hab_h2_{1..5}_*_extraction.md`,
`design/hab_step2_integration_extraction.md`) record each decision
with its rationale + the source-oracle citations.

## 4. V&V matrix — what is proven, where, and against which oracle

| Mechanism | Test file | Oracle | Tier |
|---|---|---|---|
| Thornton-Lessem T-response | `test_hab_h2_1_temp_light.py` | W2 `FR/FF/ATRM` (water-quality.f90) | Tier-5 parity rtol 1e-12 |
| Platt-Jassby + buoyant surface | `test_hab_h2_1_temp_light.py` | Platt & Jassby (1976) analytical; W2 surface-light reading | Tier-5 + analytical |
| Double-limb mortality | `test_hab_h2_1_temp_light.py` | W2 `(ATRMR + 1 − ATRMF)·AM` | Tier-5 |
| N-fixation 0/1 (W2 bypass) | `test_hab_h2_2_nfix_lowdo.py` | W2 `wq.f90:692-694` (TIN<crit_tin → ANLIM=1) | Tier-5 parity |
| N-fixation option 2 closure | `test_s4_5_conservation.py::test_s4_5_option2_nfix_n2_flux_closure_and_option1_control` | mass balance (the cumulative N2 drawdown equals fixation routed) | flux-closure |
| Low-DO clock + DO3 gate | `test_hab_h2_2_nfix_lowdo.py` | W2 `DELT_LOW_DO`, `DO4`, `wq.f90:298-305,700-702` | Tier-5 + dry/rewet |
| Cyanotoxin intra/extra kinetics | `test_hab_h2_3_toxin.py` | W2 `ALGAE_TOXINS` (water-quality.f90:1780-1805) | Tier-5 rtol 1e-12 + Tier-1 mass balance |
| Droop growth (`1−q0/q`) | `test_hab_h2_4_droop.py`, `test_hab_h2_4_droop.py::tier5` | QUAL2Kw classIntegral.f90:4011-4070 + WASP Eq.23 | Tier-5 rtol 1e-12 |
| Droop uptake (`ρmax·extMonod·NLIM`) | same | QUAL2Kw :4245-4282 + WASP Eq.40 (Rhee 1973) | Tier-5 rtol 1e-12 |
| Droop quota dynamics (`dQ=U−q·death`) | same | QUAL2Kw :4301-4302,4577 (death at current quota) | Tier-5 rtol 1e-12 |
| Droop growth-law analytical | same | Droop (1968, 1974) | analytical |
| Droop steady-state + stability | same | analytical (root-found fixed point) | analytical |
| Droop P closure (closed system) | `test_hab_h2_4_droop.py::closed_system_total_p` | mass balance | Tier-1 rtol 1e-9, no clips |
| Droop cached-flux coupling | `test_s4_5_conservation.py::test_s4_5_h2_4_droop_cached_flux_closure_and_option0_control` | construction (`tip_balgae_growth_rate == balgae_p_uptake`) | identity |
| Attribution-tracer GENERIC_CONST | `test_hab_h2_5_attrib_floor.py` | W2 `GENERIC_CONST` (water-quality.f90:1003-1041) | Tier-5 rtol 1e-12 |
| Water-age clock | same | W2 `WATER_AGE` `AGESS=1/DAY` (:1156-1159) | analytical rtol 1e-12 |
| Conservative attribution Tier-1 | same | mass balance (decay=0) | Tier-1 zero drift |
| First-order tracer | same | discrete FE exact + continuous `e^{-kt}` | rtol 1e-12 + Euler bound |
| Q10 Arrhenius variant | same | algebraic (one-substep) | rtol 1e-12 |
| Biomass floor | same | non-conservative ledger contract (D1) | unit + ledger |
| Rewet seeding | same | v3-native dry→wet detection | unit + ledger |
| HAB process order-of-record | `test_hab_h2_6_process_order.py` | spec §5 + H2-3/H2-5 slots | executable contract |
| Toxin Forward-Euler convergence | `test_hab_h2_6_mms.py` | linear-ODE analytical | MMS order ≈ 1 |
| All-HAB-on coupled stability | `test_hab_h2_6_all_on_stability.py` | finite + active + ledger | stability + non-conservative ledger |

## 5. Source-oracle citations (verified in-tree at H2-6)

| Oracle | What it grounds | Verified location |
|---|---|---|
| **CE-QUAL-W2** `W2_v45_ERDC25coding_2025-02-28` | `FR/FF/ATRM`, low-DO clock + DO3, ALGAE_TOXINS, GENERIC_CONST, WATER_AGE | `water-quality.f90:298-305,700-702,1003-1050,1156-1159,1780-1805`; `w2modules.F90:553-563` |
| **QUAL2Kw beta08a07** `qual2kw-ver6/beta08a07_ivf/f90` | Droop benthic (`INb/IPb`); growth `1−q0/q`; uptake `NLIM`; `dQ=U−q·death`; death/excretion at current quota | `classIntegralData.f90:14,101-102`; `classIntegral.f90:392-393,4011-4070,4245-4282,4301-4302,4483,4521-4612` |
| **WASP8** (EPA periphyton/macroalgae docs) | Droop benthic Eq.23/40 (Rhee 1973) | Doc A Table 1 vars 19-20, Eq.23, Eq.39, Eq.40 |
| **Droop (1968, 1974) / Rhee (1973)** | growth-quota law, uptake-quota down-regulation | primary literature |

### One flagged divergence — W2 `ALG_MIN`

The spec §2.7 and the H2-0 row ground the biomass floor on "W2 has a
single global floor `ALG_MIN` applied every step
(`update.F90:99-120`)". An exhaustive search of the in-use W2 tree
returns **no `ALG_MIN`/`ALGMIN`/per-step algae floor** anywhere; the
cited file/lines are unrelated macrophyte / `ULTIMATE` code; the
cited `w2modules.F90:321` is a module-variable declaration block.

**Resolution (D1, locked Todd 2026-05-19):** the biomass floor is a
**v3-native non-conservative calibration device**, bit-identical at
default 0, ledger-logged; W2 `ALG_MIN` is cited as a
**prior-W2-version precedent**, not a this-tree Tier-5 oracle. There
is no W2 Tier-5 parity test for the floor (nothing to parity against
in this tree); V&V is the unit + ledger test. Rewet seeding remains
v3-native as the spec already states.

## 6. Non-closure contract (explicit, by design)

Closure is asserted on the **closure-capable subset**:

* Option-2 N-fixation (the cumulative N2 drawdown equals fixation
  routed -- `test_s4_5_conservation`)
* Toxin mass balance (production = Δ(intra+extra) + cumulative
  decay·extra·dt -- `test_hab_h2_3_toxin`)
* Droop P/N (closed-system total-P rtol 1e-9 + cached-flux closure
  `tip_balgae_growth_rate ≡ balgae_p_uptake` --
  `test_hab_h2_4_droop` / `test_s4_5_conservation`)
* Conservative attribution tracers (Tier-1 zero drift --
  `test_hab_h2_5_attrib_floor`)

The following are **non-conservative by design** -- the
`Diagnostics.floor_seed_events`/`floor_seed_log` ledger IS the
contract (NOT closure). The S4-5 conservation harness is
intentionally NOT extended for them:

* N-fixation **option 1** (W2-faithful uptake bypass)
* Biomass **floor** + **rewet seed** (D-HAB-FLOOR-LEDGER)
* The reserved **biomass-tagged attribution variant** (when wired
  later) — driver-supplied inflow fractions, no closure within v3

## 7. Reviewer entry points — read in this order

1. **`design/clearwater_hab_step2_design_specification.md`** (`0e3f656`)
   — the full Step-2 design (W2 grounding, decision forks).
2. **`design/hab_step2_gap_and_hooks.md`** (`2a24910`) — the locked
   decision log and the reserved-hook reconciliation against Step-1.
3. The five per-phase extraction docs in `design/` — each phase's
   verified oracle citations + decisions:
   - `hab_h2_1_temp_light_extraction.md`
   - `hab_h2_2_nfix_lowdo_extraction.md`
   - `hab_h2_3_toxin_extraction.md`
   - `hab_h2_4_droop_pluxury_extraction.md`
   - `hab_h2_5_attrib_floor_extraction.md`
   - `hab_step2_integration_extraction.md` (H2-6 closing-phase plan)
4. The **per-phase tests** (`tests/v3/nsm1/test_hab_h2_*.py`) +
   the **closure tests** (`tests/v3/nsm1/test_s4_5_conservation.py`
   H2-2 and H2-4 sections) — each test docstring names its oracle
   and tier; reading the assertions next to the source-cite is the
   most efficient way to verify the V&V matrix.
5. The **H2-6 closing tests** — `test_hab_h2_6_process_order.py`
   (executable order-of-record), `test_hab_h2_6_mms.py`
   (Forward-Euler convergence on a HAB kinetic),
   `test_hab_h2_6_all_on_stability.py` (the all-HAB-on coupled
   stability + activity + ledger contract).
6. The **non-closure contract** — spec §3 + D1 +
   D-HAB-FLOOR-LEDGER above; the floor/seed/attrib-tagged-future
   ledger is the documented calibration-device contract, not closure.

## 8. What to look for / flag at review

* **Spec-divergence discipline.** Each phase's extraction doc
  records every place we diverged from the spec verbatim
  (`D-H24-SCOPE` and the W2 `ALG_MIN` `D1` are the clearest);
  divergences were surfaced to the author before implementation,
  not papered over.
* **The bit-identical default gate is the structural test
  every phase passes.** A review flag here would be a default
  trajectory that has drifted from the integrated base.
* **Closure tests use sized ICs** so no clip injects mass; the
  all-HAB-on stability test uses the demo's placeholder ICs and
  documents (in the test) the legitimate placeholder-Droop draining
  of `tip` (the bounded clip count is contract, not a defect).
* **Placeholder calibrations** (Droop `q0/Kq/Ks/qup_max`,
  Thornton-Lessem `at*/ak*`, Platt-Jassby `alpha/beta`, toxin CTP/
  CTB/CTREL/CTD, attribution `decay/q10/cg0`, biomass floor/seed)
  carry FIXMEs / "calibrate before production" notes in their
  parameter files. The defaults are oracle-faithful but not
  oracle-validated for a specific site.

---

End of guide. The merge gate and `clearwater_modules_v3 →
clearwater.processes` cutover remain pending — both author actions.
