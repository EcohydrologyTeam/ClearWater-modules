# NSM2 / HAB Roadmap Summary

*Status as of 2026-05-17. Branch: `multigroup-algae`.*

This document summarizes the roadmap to bring ClearWater v3 toward W2/NSM2
feature parity for HAB-relevant river studies, including support for multiple
algal groups. It is a synthesis of the two authoritative planning documents:

- `design/clearwater_modules_v3_multigroup_algae_design_specification.md` — Step 1 spec
- `design/clearwater_modules_v3_nsm2_features_implementation_plan.md` — merged plan
  (Step 1 condensed + Step 3 directive + Step 4 detail), author-approved 2026-05-16
- `design/clearwater_modules_v3_sediment_diagenesis_design_specification.md` —
  Step 3 worked spec (in the `sediment-diagenesis` worktree; draft awaiting
  author final review, 8 decisions resolved 2026-05-17). Supersedes the merged
  plan §4.E/§6 *detail* for Step 3; §4.E remains the binding scope authority.

## Four-step sequence

| Step | Scope | Status | Estimate |
|---|---|---|---|
| **1. Multi-group algae** | `algae_group`/`balgae_group` dimension, per-group parameterization, consumer-collapse seam | **Phases 0–5 done + Phase 6 tests passing; Phase 7 (docs/review) pending** | ~9–12 d |
| **2. HAB capabilities** | N-fixation, toxin tracer, photo-inhibition, bell-curve T-response, P-luxury, low-DO mortality, buoyant-cyano light sub-model | Not started; hooks reserved in Step 1 | — |
| **3. Sediment diagenesis** | ClearWater-native Di Toro two-layer, three-reactivity-class core + designed-in extension points | Worked spec drafted (`sediment-diagenesis` worktree off `streaming`); 8 author decisions resolved 2026-05-17; awaiting final review; S3-0 next | core ~14–20 d |
| **4. Remaining NSM2** | Multi-pool OM, alkalinity/pH carbonate system + SCI-A1, CH₄/H₂S, silica | Not started; Phases S4-0…S4-6 | 13–19 d |

Step 1 introduces the **structural mechanism** (the group dimension and per-group
parameterization). Steps 2–4 layer features onto that structure. Sequential
wall-clock for Step 1 + Step 4 is ~22–31 days (Step 4 begins after Step 1 merge).

## Step 1 — Multi-group algae (current branch `multigroup-algae`)

Phases delivered (commits `894d17f`→`cbba70f`):

| Phase | Scope |
|---|---|
| 0 | Gap analysis (`design/multigroup_algae_gap_analysis.md`): 45 FloatingAlgae sites, 7 BenthicAlgae sites, 6 confirmed downstream consumers |
| 1 | Parameter/config plumbing: `GROUP_DEFAULTS`, list-of-dicts YAML, `nal`/`nalb` globals |
| 2 | FloatingAlgae per-group kinetics: xarray broadcast over `algae_group`, per-group rate caches, mortality partition |
| 3 | Downstream consumer collapse: `.sum("algae_group")`/`.sum("balgae_group")` at 6 files (nitrogen, phosphorus, carbon, dox, pom, alkalinity) |
| 4 | BenthicAlgae per-group mirror + shared resolver |
| 5 | Demo-path multi-group ICs; benthic shared-space density-limit fix |

New `src/clearwater_modules_v3/utils/multigroup.py::collapse_groups()` is the
single audited collapse point (identity on scalars/`(cell,)` arrays, sums group
dims otherwise). Five test files written and passing in `tests/v3/nsm1/`:
`test_multigroup_{algae,balgae,consumers,additivity,yaml_schema}_v3.py`.

**Binding parity contract:** `nal=1` must be **bit-identical** to the terminal
gold-standard baseline `6c10f36` (`numpy.array_equal`, zero tolerance, no
re-baseline). The length-1 group dim is squeezed at the registry boundary; the
parity-test harness code changes, the tolerance never loosens.

**Remaining — Phase 7 (documentation & review prep):**

- README multi-group section
- Migration notes (v2/v3 single-group → multi-group)
- W2 `NAL` / NSM2 `nAp` parameter mapping table
- LimnoTech review materials

## Step 2 — HAB capabilities

Per-group hooks are reserved (inert) in Step 1's `parameters/algae.py` and
`balgae.py`. Step 2 wires:

1. N-fixation logic, biomass floor + rewet seeding
2. Intracellular toxin tracer (no migration)
3. Photo-inhibition selector (Steele-style or Platt–Jassby, per group)
4. Bell-curve temperature response (`t_opt`, `kt1`, `kt2` per group)
5. Optional Droop P-luxury (per group)
6. Per-group source-attribution tracers
7. Low-DO mortality (documented calibration proxy)
8. Buoyant-cyanobacteria vertical light-position sub-model — river-admissible
   optional per-group light weighting, default off. Buoyancy-driven vertical
   *migration* (transport, requires vertical resolution) is explicitly excluded.

## Step 3 — Sediment diagenesis (worked spec drafted)

ClearWater-native Di Toro / Cerco / SedFlux two-layer, three-reactivity-class
(multi-G) sediment-diagenesis Process — **not** a port of NSM2 or W2, not a
depth-resolved sediment column (the latter is research scope, unnecessary for
vertically-averaged rivers). Delivered as a swappable provider behind the fixed
flux interface, replacing the parameterized constant-flux provider with a
mechanistic one.

**Status.** A worked spec exists:
`design/clearwater_modules_v3_sediment_diagenesis_design_specification.md`, in a
dedicated git worktree `/Users/todd/GitHub/ecohydrology/ClearWater-sed-diagenesis`
on branch `sediment-diagenesis` off `streaming` (`a6f3d30`). Eight open
questions resolved by author decision 2026-05-17 (recorded in spec §9); draft
awaiting author final review; S3-0 is the next phase. The spec is untracked /
uncommitted (no commit without per-commit permission).

**Independent of Step 1 (verified).** Confirmed by git topology (`streaming`
HEAD is the exact merge-base of `multigroup-algae`) and by code (the
parameterized flux interface already exists on `streaming`: `SOD_20`→
`utils/sediment.py`, `JDIC` in `carbon.py`, `rpo4_20`/`rnh4_20`). Step 3 swaps
only the flux *provider*, consumes the group-collapsed deposition total, and
never reads `algae_group`. Its meaningful coupling is to **Step 4 §4.A**
per-pool deposition for *mechanistic* fidelity; against parameterized fluxes it
is independent of Steps 1, 2, and 4. It is off the critical path.

**The integration seam is the `use_SedFlux` gate, not "consumers untouched"
(review finding R1).** Water-column kinetic *forms* don't change when the
provider is swapped — but the gate plumbing is asymmetric today: `carbon.py`
honors `use_SedFlux`/`JDIC`; `nitrogen.py` and `phosphorus.py` raise
`NotImplementedError` when `use_SedFlux=True`. Step 3 must lift those guards and
wire `JNH4`/`JNO3`/`JDIP` exactly as `carbon.py` wires `JDIC`. That guard/gate
edit is the deliberate, reviewable Step-3 seam.

**Flux interface (the central contract):** `SOD, JNH4, JNO3, JDIP, JDIC, JCH4,
JH2S` (+ `JSi` extension). Solute fluxes positive = sediment→water (a source);
**`SOD` is the sign exception — a DO *sink*** (review finding R2). CH₄/H₂S
oxidized within the sediment is counted in `SOD` (CSOD); only the *escaping*
aqueous `JCH4`/`JH2S` are delivered as mass fluxes and re-oxidized by the Step-4
water-column kinetics, excluded from `SOD` to avoid O₂ double-count (Decision #8).

**`POM2` reconciliation seam (§1.4, the most consequential decision).** NSM1 v3
1.0 already carries a proto-diagenesis bed pool — the `POM` Process *is* Di
Toro's lumped anaerobic layer-2 `POM2` with first-order burial/dissolution.
**Author Decision Q3-1 = parallel:** keep the NSM1 `POM` Process untouched on
the parameterized path (Tier-2 bit-identity by construction), engage Di Toro
multi-G pools only in mechanistic mode, with `POM2 = G1+G2+G3` a derived
diagnostic there.

**Greenfield (scoping correction).** There is no Di Toro / nutrient-diagenesis
code anywhere in v3 or v2. Commit `303d285` is an unrelated `clearwater_modules_v2`
TSM thermal-diffusivity draft (the `0.0061`/`0.0432` `alphas` episode), already
corrected in v3 and not nutrient diagenesis. The "supersede the draft"
instruction is satisfied trivially; the anti-transcription discipline (every
constant read from the authoritative Fortran NSM2 at implementation time, never
transcribed) is retained in full.

**Transient integration — corrected claim (review finding R5).** Canonical Di
Toro / SedFlux / CE-QUAL-ICM *already* integrate the slow particulate G-pools
transiently as ODEs; the shared legacy limitation is the *porewater*
quasi-steady assumption, and W2's specific defect is relaxing the diagenesis
update over **elapsed simulation time** rather than the coupling step. The
actual, narrower, still-valid differentiator: ClearWater integrates the slow
G-pools on the **operator-split sub-step** (transport-synchronized), fixing
W2's coupling-step inconsistency, while keeping the fast porewater partition
implicit/quasi-steady within the sub-step exactly as Di Toro does. This is *not*
a claim to replace a quasi-steady G-pool treatment the canonical models never had.

**Core (v3 1.x) vs. reserved extension points** — schema slots reserved in S3-0,
each a localized later addition, not a rewrite:

| Built in the v3 1.x core | Reserved extension slot |
|---|---|
| Di Toro two-layer multi-G for C/N/P; 8-flux interface; iterative SOD with graceful failure; either/or CH₄/H₂S; empirical oxic-P trap; fixed `H₂` | Biogenic-silica pool + `JSi` (designed jointly with Step-4 silica); benthic-stress + particle-mixing hysteresis; CH₄ gas store + ebullition (Q8); fresh-deposit "fluff" layer + bed consolidation; mechanistic Fe/Mn/pH-P (Q7); dynamic active-layer depth |

**Validation hierarchy — two-level (Decision #7):** Fortran NSM2 → v3 is the
**primary port-fidelity regression gate (merge-blocking)**, bit/float-level,
catching transcription drift. The TR-16-11 intercomparison vs. SedFlux and
CE-QUAL-ICM is the **primary scientific-credibility anchor** — peer-model
agreement, divergence investigated and explained, *not auto-failed*. (This
replaces the earlier loose "TR-16-11 as primary regression anchor" phrasing.)
W2 v2026.02 is an idea-source cross-check, not a gate; named W2 defects
(`SD_KappaH2Sp1`, `Lin_Sys` hard-stop, older `CSODmax` exponent, Fe/Mn
divide-by-near-zero) are explicitly not inherited.

**Phased plan (spec §8):**

| Phase | Scope | Est. |
|---|---|---|
| S3-0 | Gap analysis + interface & schema lock; `POM2` catalog; resolve Q3-1/Q3-2 | 2–3 d |
| S3-1 | Di Toro core: two-layer multi-G C/N/P, iterative SOD, CH₄/H₂S, oxic-P trap | 6–8 d |
| S3-2 | Transient G-pool integration over the operator-split sub-step; MMS green | 2–3 d |
| S3-3 | Provider swap; zero water-column code change; Section-5 reorder in YAML | 1–2 d |
| S3-4 | Validation: TR-16-11 intercomparison; W2 cross-check | 3–4 d |
| S3-5 | Extension points as needed per application (benthic-stress + silica priority pair) | per app |

Core path S3-0…S3-4: **~14–20 working days** (wider than the merged-plan §6
sketch's ~10–14 d, for the explicit `POM2` reconciliation, MMS/conservation
suite, and TR-16-11 reproduction). Merge gate inherits §1.1: off the critical
path, post-cutover v3.x, in its own worktree off `streaming`.

## Step 4 — Remaining NSM2 features (Phases S4-0…S4-6)

Prerequisite: Step 1 merged (Step 4 modifies the Step-1 consumer-collapse seam
at the mortality partition).

| Phase | Scope | Estimate |
|---|---|---|
| S4-0 | State-variable migration plan & gap analysis; `multipool_om` back-compat decision | 1 d |
| S4-1 | **Multi-pool OM:** split OrgN/OrgP/POC/DOC into RPON/LPON/DON, RPOP/LPOP/DOP, RPOC/LPOC, RDOC/LDOC; hydrolysis/mineralization/settling; `multipool_om:false` reproduces NSM1 lumped | 3–4 d |
| S4-2 | **Silica:** `DSi`/`PBSi`, diatom uptake/return/dissolution, `f_Si` into growth chain; `si_limitation_option=1` reproduces Step-1 behavior | 1–2 d |
| S4-3 | **Alkalinity/pH:** cell-local carbonate solver, CO₂ atmospheric exchange + growth limitation, un-ionized ammonia; **includes NSM1-SCI-A1** (algal Alk carbon-routed → N-flux basis, ~2% correction, documented `alkalinity`-only re-baseline) | 3.5–4.5 d |
| S4-4 | **CH₄ & H₂S:** parameterized sediment source, DO-limited oxidation, degassing; river-ready, no stratification dependence | 2–3 d |
| S4-5 | Integration, process reordering, conservation + MMS, Fortran NSM2 regression | 2–3 d |
| S4-6 | Documentation, migration notes, mapping table extension, v3.x release prep | 1 d |

Step-4 wall-clock: **13–19 days**.

**Silica closes the Step-1↔Step-4 loop:** Step 1 already reserved `AWsi`,
`KsSi`, and `si_limitation_option` per group precisely so S4-2 lands with no
YAML migration.

## V&V baseline

- **NSM2 Fortran (HEC-RAS-WQ)** — authoritative regression baseline (Fortran
  NSM2 → v3); the merge-blocking **port-fidelity** gate
- **TR-16-11 (Johnson & Zhang 2016)** — for Step-3 sediment diagenesis, the
  **scientific-credibility anchor** (intercomparison vs. SedFlux / CE-QUAL-ICM);
  divergence is investigated and explained, *not auto-failed*. It is not a
  regression gate — the two roles are distinct (spec Decision #7).
- **CE-QUAL-W2 v2026.02** — cross-check for carbonate solver, silica, multi-pool OM
- **QUAL2K, WASP, CE-QUAL-ICM, Chapra (1997), Stumm & Morgan** — cross-checks;
  features present in a cross-check but absent in NSM2 are *not* deficiencies.

Validation tiers for Step 4: closed-system N/P/C/Si conservation; backward-compat
parity (`multipool_om=false`, `si_limitation_option=1`, solver off → equivalent
to NSM1 v3 *except* `alkalinity` once SCI-A1 lands); analytical carbonate
equilibria (pH 4–11, T/I grid); MMS for coupled kinetics; Fortran NSM2
regression on a representative depth-averaged reach; W2/WASP/ICM cross-checks
(divergence investigated, not auto-failed).

## Critical constraint — merge gate

Steps 1, 3, and 4 each develop on a separate branch off `streaming` (Step 3 in
its own git worktree, base `a6f3d30`) and **must not merge until after the v3
1.0 cutover**:

1. Close v3 NSM1 review CRITICALs (v3-vs-v1 verification gate)
2. Retire v1; migrate parity tests to frozen reference values
3. Merge `streaming` → upstream `EcohydrologyTeam/ClearWater-modules` `main` (v3 1.0 integration)
4. Rename repository `ClearWater-modules` → `ClearWater-processes`; rename package
   `clearwater_modules*` → `clearwater.processes`

A long-lived branch crosses two porting boundaries (v1-parity re-point at step 2;
package rename at step 4). The plan flags starting Step 1 *after* the rename as
the lower-risk option, since the ~9–12 day Step-1 estimate is short relative to
the porting cost.

## Two items to flag

1. **Phase 7 is the only thing between Step 1 and "done."** Implementation and
   tests are complete and parity-green; the remaining work is documentation and
   LimnoTech review prep, not code.
2. **SCI-A1 is deliberately deferred into Step 4 Phase S4-3**, not Step 1.
   Phase 3's alkalinity consumer-collapse only adds the group-sum; it must not
   pre-empt or regress SCI-A1 (gap analysis Risk R2). That coupling is the one
   place the multi-group seam and the deferred NSM1 kinetics correction touch.
3. **The Step-3 transient-integration claim was corrected (R5).** An earlier
   draft of this summary said a "true transient pore-water integrator removes
   the one quasi-steady assumption neither W2 nor NSM2 fixes." That overclaimed:
   canonical Di Toro already integrates the slow G-pools transiently. The
   defensible claim is the narrower one now in the Step 3 section —
   operator-split-synchronized G-pool integration vs. W2's elapsed-time
   relaxation. Step-3 communications must use the corrected framing.
4. **Step 3 is independent of Step 1, not downstream of it.** Its real coupling
   is to Step 4 §4.A per-pool deposition, and only for mechanistic (not
   parameterized) fidelity. Step 3 never waits on Step 1 or Step 2.
