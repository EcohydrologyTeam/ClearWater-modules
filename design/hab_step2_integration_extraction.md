# H2-6 — HAB Step-2 Integration, Conservation, MMS & Reviewer Prep

**Phase:** H2-6 (closing phase; integration / V&V hardening / docs).
**Branch:** `hab/step2` (H2-5 complete, `6c13b01`, full v3 suite 766
green). **Date:** 2026-05-19. **Parent:** Step-2 spec (`0e3f656`),
H2-0 locked decisions (`2a24910`).

Scope (spec §5): "all-HAB-on coupled stability; closed/open
conservation (reuse the S4-5 harness extended for toxin/quota/
N-fix-2); MMS; the HAB analogue of the order-of-record + parity
gates; migration/reviewer docs." **No new feature code, no new
forks.** H2-6 is V&V hardening + docs that codify what the H2-1..H2-5
chain delivered.

## 1. What is already proven (H2-1..H2-5 V&V matrix)

| H2 | Mechanism | V&V already in tests/v3/nsm1/ |
|---|---|---|
| H2-1 | Thornton-Lessem T, Platt-Jassby, buoyant surface-light | `test_hab_h2_1_temp_light.py` -- W2 Tier-5 FR/FF/ATRM parity, PJ analytical, double-limb mortality, default-off bit-identical |
| H2-2 | N-fixation (options 1 & 2), low-DO clock + DO3 | `test_hab_h2_2_nfix_lowdo.py` -- W2 Tier-5 bypass/clock/threshold/DO3, option-2 N-conservation (floating + benthic), dry/rewet clock reset, default-off bit-identical |
| H2-2 (cross-process) | option-2 N closure | `test_s4_5_conservation.py::test_s4_5_option2_nfix_n2_flux_closure_and_option1_control` (cumulative N2 drawdown == fixation routed) |
| H2-3 | Cyanotoxin tracer (W2 ALGAE_TOXINS) | `test_hab_h2_3_toxin.py` -- W2 Tier-5 intra/extra parity (rtol 1e-12), Tier-1 toxin mass balance (decay-off + decay-on), default-off bit-identical, coupled stable |
| H2-4 | Benthic Droop P-luxury (QUAL2Kw + WASP) | `test_hab_h2_4_droop.py` -- bit-identical default ×2, Tier-5 QUAL2Kw growth/uptake/dQ (rtol 1e-12), WASP Eq.23/40, Droop growth-law analytical, root-found steady-state + stability, strict closed total-P (rtol 1e-9, no clips), coupled stable |
| H2-4 (cross-process) | cached-flux P/N closure | `test_s4_5_conservation.py::test_s4_5_h2_4_droop_cached_flux_closure_and_option0_control` (Phosphorus/Nitrogen debit == cached `balgae_*_uptake`) |
| H2-5 | Attribution / water-age tracers (W2 GENERIC_CONST/WATER_AGE) | `test_hab_h2_5_attrib_floor.py` -- bit-identical default ×2, conservative-tracer exact mass (Tier-1), first-order discrete-Euler (rtol 1e-12) + continuous bound, Q10 Arrhenius, water-age linear (rtol 1e-12), W2 GENERIC_CONST one-substep (rtol 1e-12) |
| H2-5 | Biomass floor + rewet seeding (v3-native) | same file -- floor enforced + ledgered, floor=0 byte-identical, rewet dry->wet only, continuously-wet unaffected, coupled stable |

## 2. H2-6 closing-phase deliverables

No new code (no forks; nothing to lock with Todd). Three test files
+ one reviewer doc:

### 2.1 HAB order-of-record (`test_hab_h2_6_process_order.py`)

Mirror `test_s4_5_process_order.py`. Codify Section-5 + the H2-3/H2-5
slots:

- features-OFF == the S4-5 `_BASE_ORDER` verbatim (no change from H2-6).
- `n_toxins>0`: `Toxin` inserted just before `Alkalinity`.
- `n_attrib_tracers>0`: `AttributionTracer` inserted just before
  `Alkalinity`. (Both on: `Toxin` then `AttributionTracer`, in that
  order, both just before `Alkalinity` -- the demo wiring sequence.)
- `p_luxury_option>0`: BASE_ORDER unchanged (Droop is internal to
  `BenthicAlgae.run` -- no new process).
- Cache-coupling producer-before-consumer constraints reused from
  S4-5 (`FloatingAlgae` / `BenthicAlgae` before `Nitrogen` /
  `Phosphorus`); plus the HAB additions: `FloatingAlgae` before
  `Toxin` (Toxin reads `algae_floating` + `algal_death_rate`);
  `Alkalinity` strictly last in every HAB combination.
- A `test_alkalinity_is_last_in_every_HAB_combination` parametric
  pass.

### 2.2 HAB Forward-Euler MMS (`test_hab_h2_6_mms.py`)

Mirror `test_s4_5_mms.py` (Pathogen 1st-order decay). Pick a HAB
kinetic with a closed-form analytical solution that is NOT already
MMS-tested:

**Toxin intracellular** at fixed biomass `B` and death `D`:
`d(intra)/dt = CTP·CTB·B − CTP·CTB·D − CTREL·intra = S − k·intra`
(linear; analytical `intra(t) = S/k + (intra0 − S/k)·e^{-k t}`).
Refine dt over `40 → 20 → 10 → 5 → 2.5 min`; the observed order
`log2(e_i / e_{i+1}) → 1` (Forward Euler is globally first-order in
dt); finest pair `|p − 1| < 0.06`. Plus a small-dt exact-solution
anchor (rtol 2e-3). This exercises the real v3 Toxin process at fixed
forcings -- the integrator itself is the unit under test, the Pathogen
MMS precedent.

(The toxin extracellular first-order decay and the attribution
tracer first-order decay are already discrete-Euler-exact in H2-3 /
H2-5; the Droop steady-state is already analytical in H2-4. The
H2-6 MMS adds the **convergence-order** angle for a HAB kinetic,
which is what the spec asks for.)

### 2.3 All-HAB-on coupled stability (`test_hab_h2_6_all_on_stability.py`)

Build a demo with **every per-group HAB option enabled simultaneously**
+ all NSM2 features:

- H2-1: `t_response_option=1` (Thornton-Lessem) + `b_light_limitation_option=4` / `light_limitation_option=4` (Platt-Jassby) + `is_buoyant=True`, `surface_light_option=1`, `f_surf=0.5` (buoyant surface-light)
- H2-2: `n_fixation_option=2` + `is_n_fixer=True` + high `crit_tin`; `low_do_option=1` with `o2lim`, `am_low_do`, `crit_t_low_do`
- H2-3: `n_toxins=2`
- H2-4: `p_luxury_option=2` (Droop-P + Droop-N)
- H2-5: `n_attrib_tracers=2` (one conservative, one first-order); `biomass_floor` + `rewet_seed` > 0
- NSM2: `multipool_om`, `use_silica`, `use_pH_solver`, `salinity`, `use_CH4`, `use_HxS`

Assert over 48-96 substeps: every registry variable finite (no
NaN/inf); a meaningful number of states evolved (kinetics genuinely
active); no clip-event blow-up; `Diagnostics.floor_seed_events`
present (the non-conservative ledger contract). **Closure is NOT
asserted** for floor/seed/attrib (the non-conservative-by-design
contract; spec §3 + D1/D-HAB-FLOOR-LEDGER); the S4-5 closure half
already proves option-2 N + Droop P/N + toxin mass balance.

### 2.4 LimnoTech reviewer guide (`design/clearwater_hab_step2_review_guide.md`)

Mirror `nsm2_s4_6_migration_and_review.md` structure. One reviewer
entry-point doc covering:

- HAB chain commits H2-0 → H2-5 (with shas) + the bit-identical
  default at every step
- Locked decision summary: D-HAB-T / D-HAB-NFIX / D-HAB-TOX /
  D-HAB-LUXP / D-HAB-BUOY (H2-0); D-H24-SCOPE (H2-4); D1 (W2
  ALG_MIN-not-in-tree) / D2 (attribution scope) / D-HAB-FLOOR-LEDGER
  (H2-5)
- V&V matrix per H2-# (the §1 table above, expanded)
- Verified W2 / QUAL2Kw / WASP oracles -- with the file:line citations
  and the ONE flagged spec/source divergence (W2 `ALG_MIN`)
- The explicit non-closure contract for floor / seed / attrib-tagged-
  future (the ledger IS the contract)
- "What to look at first" review order for LimnoTech
- LimnoTech merge gate (no merge to `streaming` until the review) +
  the `clearwater_modules_v3 → clearwater.processes` cutover-pending
  note (Todd's out-of-band action)

## 3. V&V plan + gate

- Run the three new test files + the full v3 suite.
- Expected count: 766 (H2-5 baseline) + H2-6 new ⇒ **all 766
  pre-existing pass** (bit-identical reaffirmed) + the new H2-6
  tests.
- ONE H2-6 commit after the gate (explicit per-commit + per-push
  approval; no AI mention). Step-2 closed.
