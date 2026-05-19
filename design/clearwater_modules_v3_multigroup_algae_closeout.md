# Multi-Group Algae (Step 1) — Workstream Closeout & Review Packet

**Status:** Step-1 Phases 0–6 complete on branch `multigroup-algae` (off `streaming` @ `a6f3d30`); **not merged** (held behind the §1.1 / §6 cutover gate).
**Date:** 2026-05-17
**Spec of record:** `clearwater_modules_v3_multigroup_algae_design_specification.md`; merged plan `clearwater_modules_v3_nsm2_features_implementation_plan.md` §1.1 (binding gate), §3.

## 1. What was delivered

`FloatingAlgae` and `BenthicAlgae` are now configurable to any number of functional groups (`nal`/`nalb`); downstream consumers collapse the group dimension at their read boundary; default `nal=nalb=1` is **bit-identical** to the terminal gold-standard baseline `6c10f36`.

| Phase | Commit | Content |
|---|---|---|
| 0 | `7a438de` | Gap analysis — every single-group assumption cataloged with a disposition; five flagged risks (R1–R5) |
| 1 | `894d17f` | `DEFAULTS`→`GROUP_DEFAULTS` + reserved Step-2/Step-4 hooks + alias; `nal`/`nalb` globals; config list-form accept/validate |
| 2 | `28b1175` | `FloatingAlgae` per-group resolution; `nal=1` exact scalar path; `nal>1` `algae_group` DataArrays |
| 3 | `3b3adb7` | `collapse_groups` helper; six consumers collapse at the boundary return (nitrogen, phosphorus, carbon, dox, pom, alkalinity); cbod unchanged |
| 4 | `9ec8d13` | `BenthicAlgae` mirror via shared resolver (`_GROUP_DIM=balgae_group`, `nalb`); **fixed a pre-existing latent bug** |
| 5 | `cbba70f` | Demo-path `nal>1` ICs (`nal`/`nalb` in `build_nsm1_demo`/`default_initial_conditions`); **benthic shared-space density fix** |
| 6 | `24e3e00` | Five committed validation test files (`tests/v3/nsm1/test_multigroup_*_v3.py`) — 25 tests |

## 2. Binding contracts honored (§1.1)

- **Bit-identical `nal=1`/`nalb=1`:** the coupled-demo parity check vs `baseline_coupled_trajectory_6c10f36.nc` passed at **every** code-changing phase (2, 3, 4, 5). Achieved structurally — `nal=1` keeps the verbatim pre-refactor scalar path; `collapse_groups` is the identity when no group dim is present. **No re-baseline.**
- **Merge gate:** developed on the unmerged branch `multigroup-algae`; **not** merged into `streaming` or the integration target. Must not merge until after `clearwater_processes_library_plan.md` §6 step 3 (post-CRITICALs, post-v1-retirement, streaming→main). The two porting boundaries (v1-retirement parity-reference re-point; `clearwater_modules_v3`→`clearwater.processes` rename) still apply if the branch outlives the cutover.
- **Regression suite:** 349 → **374 passed, 0 failed** (349 pre-existing unchanged + 25 new multi-group). No regression at any phase.
- The §1.1 "parity-test harness must change" concern did **not** materialize: because `nal=1` stays group-dim-free, the existing 2-D-buffer `test_coupled_demo_parity.py` needs no change.

## 3. YAML schema & migration

**Single-group (existing configs) — unchanged, bit-identical.** A flat `parameters:` dict and absent `nal`/`nalb` behave exactly as before; no migration required.

**Multi-group.**
```yaml
global:
  nal: 3        # floating-algae groups
  nalb: 1
processes:
  - floating_algae:
      parameters:                 # list, length == nal
        - {label: cyano,   mu_max_20: 1.8, KsN: 0.02}
        - {label: greens,  mu_max_20: 2.5}
        - {label: diatoms, AWsi: 0.5, si_limitation_option: 2}   # Step-4 hooks reserved, inert
```
A length-1 list collapses to the flat dict (bit-identical). A length-`N` list with `N>1` is **accepted and validated at config load but deferred**: production config→registry→ClearWater-Riverine transported per-group state is **Phase 5b**, gated on ClearWater-Riverine coordination (§1.1). Multi-group is fully runnable **now** through the demo path (`build_nsm1_demo(nal=…, nalb=…)` / `default_initial_conditions`), which is what the Phase-6 validation exercises.

## 4. Parameter mapping (v3 ↔ NSM2 ↔ W2)

| v3 | NSM2 (Fortran) | CE-QUAL-W2 | Notes |
|---|---|---|---|
| `nal` / `nalb` | `nAp` | `NAL` / `NEP` | group counts (globals) |
| `mu_max_20[g]` | `mu_max(i,r)` | `AG(JA)` | per-group max growth |
| `KsN[g]`/`KsP[g]` | `KsNp`/`KsPp(i,r)` | `AHSN`/`AHSP(JA)` | per-group half-sats |
| `vsap[g]` | `vsap(i,r)` | `AS(JA)` | per-group settling |
| `AWn[g]` etc. | `AWn(i,r)` | `AN(JA)`×stoich | per-group stoichiometry |
| `growth_rate_option`/`light_limitation_option` | per-group selector | single global | **kept scalar/uniform in Step 1** (see §5.1) |
| `si_limitation_option`/`KsSi`/`AWsi` | `Si_limitation_option(i,r)` | `ASI`/`AHSSI(JA)` | Step-4 hooks reserved, inert |
| `is_n_fixer`/`t_opt`/`toxin_yield`/… | per-group | `CRIT_TIN`/`AT1..4(JA)` | Step-2 hooks reserved, inert |

## 5. Decisions & flagged findings for review

1. **Per-group selectors deferred (author-approved 2026-05-17).** `growth_rate_option`/`light_limitation_option` are kept scalar/uniform (group-0 value; warns if a multi-group config differs). Making them per-group requires restructuring the `if option == k` ladders into `xr.where`; deferred to an isolated follow-up (tracked) to keep the bit-identical regression analysis clean. Same rationale as the spec's Q2.
2. **R4 — consumer-side heterogeneous stoichiometry.** The boundary collapse is exact for identical-kinetics groups (the Phase-3/Tier-3 contract, verified). For groups with *differing* C:N:P/Chl-a stoichiometry consumed via a consumer-side scalar ratio (DOX/carbon/phosphorus/alkalinity `rca`/`rpa`/`rcb`), correctness is the spec's Tier-5 concern; deferred there per spec sequencing.
3. **BenthicAlgae latent-bug FIX (behavior change).** Pre-Phase-4, `BenthicAlgae(parameters={…})` overrides were silently discarded by the old `FloatingAlgae.__init__(parameters=None)` reset. Now honored. Default path unchanged (parity proves the demo unaffected; no re-baseline). **Any benthic application that passed a `parameters` dict was running on benthic *defaults* and will now correctly use its specified values.**
4. **Benthic shared-space density FIX (Tier-3 finding).** `BenthicAlgae.limit_density` (`FSb`) used per-group biomass; benthic groups share one bottom area, so it now uses the `balgae_group`-summed total. Surfaced by the end-to-end 2-group-identical vs 1-group-doubled check; identity at `nalb=1` (bit-identical). Establishes the reusable principle: **shared per-cell resource terms use cross-group totals; independent kinetics stay per-group** (applies to any future floating self-shading).
5. **Phase 5b deferred (riverine-coordination gated).** Production config→zarr→real registry→ClearWater-Riverine transported per-group state is out of Step-1 scope per §1.1; the Phase-1 config helper rejects `nal>1` from YAML with an actionable pointer until 5b lands.
6. **Cross-doc inaccuracy to reconcile (not on this branch).** The merged NSM2 plan (`clearwater_modules_v3_nsm2_features_implementation_plan.md`, committed `a6f3d30` on `streaming`) §4.E item 7 / the `303d285` risk row says "Step 3 must supersede, not patch, this draft." `303d285` is a `clearwater_modules_v2` *temperature-module* change (TSM sediment thermal diffusivity `alphas`, already corrected in v3 as `sediment_diffusivity=0.0432`), **not** a nutrient-diagenesis draft — Step 3 is greenfield for nutrient diagenesis. That plan text should be corrected and reconciled with `clearwater_modules_v3_sediment_diagenesis_design_specification.md` (parallel Step-3 workstream). Flagged for the plan owner; independent of this branch.

## 6. Validation evidence

- Tier 2 (bit-identical single-group): coupled-demo parity vs `6c10f36` green at every phase.
- Tier 3 (group additivity): `test_multigroup_additivity_v3.py` — parametrized `(2,1)/(1,2)/(2,2)/(3,2)`; multi-group-identical == single-group-scaled for algae totals **and** 8 consumer state vars, end-to-end through the coupled demo.
- Unit: per-group DataArray shapes/broadcast, group-0≡scalar, legacy-kwarg remap, latent-bug fix, `collapse_groups` identity/sum, config accept/validate/defer.
- Full suite: `pixi run --environment dev pytest tests/v3/nsm1 tests/v3/test_config_init_robustness_v3.py` → 374 passed.

## 7. Remaining before Step 1 can merge

- §6 cutover gate (CRITICALs closed, v1 retired, `streaming`→`main`) — external to this branch.
- Per-group selector follow-up (tracked; sequence after both algae processes refactored — done).
- Phase 5b production/riverine path (riverine-coordination gated).
- ClearWater-Riverine confirmation that an `algae_group`/`balgae_group` dim on transported state is handled (or a boundary shim) — required before any nal>1 production run.
