# NSM2 Multi-Pool Organic Matter — S4-0 Gap Analysis & Migration Plan

**Status:** S4-0 deliverable (merged plan §S4-0).
**Branch:** `nsm2-features/step4` (off `multigroup-algae` @ `8b02f2c`; descends from completed Step 1).
**Date:** 2026-05-17
**Specs:** merged plan `clearwater_modules_v3_nsm2_features_implementation_plan.md` §4.A, §4.E, §S4-0, §7-Tier-2; Step-3 join contract `nsm2_sediment_diagenesis_fortran_extraction.md §4` (branch `sediment-diagenesis`).

## Scope

Catalog every site that reads the lumped NSM1 organic-matter state (`organic_nitrogen`, `organic_phosphorus`, `poc`, `doc`, `pom`) and the Step-1 algal-mortality-partition seam, define the `multipool_om` back-compat switch, and lock the Step-3 join contract so the eventual deposition adapter is clean. **S4-0 is planning only — no code.**

## 1. Binding contract carried from Step 1

`multipool_om=false` (default) must be **bit-identical** to the terminal gold-standard baseline `baseline_coupled_trajectory_6c10f36.nc` — the merged-plan §7 Tier-2 / Q2 contract, and the exact analogue of Step-1's `nal=1` rule. S4-1 will use the same structural mitigation Step 1 used: the `false` path takes the verbatim pre-refactor lumped code; the seven-pool path is reached only when `multipool_om=true`. The §6 cutover / §1.1 merge gate applies to this branch as it did to Step 1 (do not merge into `streaming` before §6 step 3).

## 2. Lumped → multi-pool migration catalog

| Lumped state | Owner | Sites (file:line) | Target pools (§4.A) | Disposition |
|---|---|---|---|---|
| `organic_nitrogen` | `nitrogen.py` | state get/set 341/383; `organic_nitrogen_to_ammonium_hydrolysis` 923; `organic_nitrogen_settling` 939; `..._from_floating_algae_mortality` 963; `..._from_benthic_algae_mortality` 975; `change_organic_nitrogen` 987 | `RPON`, `LPON`, `DON` | split: particulate (RPON/LPON) hydrolyze→`DON`; `DON`→`NH4` mineralization; particulate settles |
| `organic_phosphorus` | `phosphorus.py` | state get/set 307/343; `_orgp_from_floating_algae_mortality`, `_orgp_from_benthic_algae_mortality`; `change_organic_phosphorus` | `RPOP`, `LPOP`, `DOP` | analogous to N |
| `poc` | `carbon.py` | state get/set 386/437; `_poc_algal_mortality`, `_poc_balgae_mortality` (Phase-3 `collapse_groups`-wrapped) | `RPOC`, `LPOC` | particulate; hydrolyze→`RDOC`/`LDOC` |
| `doc` | `carbon.py` | state get/set 387/438; `_doc_algal_mortality`, `_doc_balgae_mortality` | `RDOC`, `LDOC` | dissolved; oxidize→`DIC` (O₂ demand→DOX) |
| `pom` | `pom.py` | `variables` 127; state get/set 259/296; reads `poc` 270; `algal_pom_from_settling_rate`/`balgae_pom_from_mortality_rate` consumers | `POM` (retained) | kept as mass-balance bookkeeping pool (§4.A); reconciled against the particulate sum |

`cbod` is **not** organic-matter-pool state and is unchanged (NSM1 CBOD is allochthonous-only; consistent with the QUAL2Kw/CE-QUAL-ICM finding).

## 3. The Step-1 mortality-partition seam (the Step-4 edit point)

Producers (per-algae-group, post-Step-1):

| Cache | Producer site | Current (lumped) | Step-4 repartition |
|---|---|---|---|
| `algal_orgn_from_mortality_rate` | `floating_algae.py:691` `_cache_mortality_rates` | `rna * ap_death` | → `f_rpon[g]·`, `f_lpon[g]·`, `f_don[g]·` (per-group lability) |
| `algal_orgp_from_mortality_rate` | `:692` | `rpa * ap_death` | → RPOP/LPOP/DOP fractions |
| `algal_poc_from_mortality_rate` | `:693` | `f_pocp * rca * ap_death` | → RPOC/LPOC fractions |
| `algal_doc_from_mortality_rate` | `:694` | `(1-f_pocp) * rca * ap_death` | → RDOC/LDOC fractions |
| `balgae_*_from_mortality_rate` | `benthic_algae.py:499` `_compute_balgae_mortality_components_from_death` (`:519-520…`, `Fw·Fb/depth`) | benthic analogues | benthic per-group fractions |

`f_pocp`/`f_pocb` (=0.8, from `_FDP_DEFAULTS`/`_BENTHIC_FDP_DEFAULTS`) are the existing POC-vs-DOC split. Step-4 generalizes the single split into per-group `f_rpon/f_lpon/f_don` (+ P/C analogues). **Consumer side:** the six Phase-3 `collapse_groups(...)` boundary returns (nitrogen/phosphorus/carbon/dox/pom/alkalinity) already collapse the group dim; Step-4 changes *which pool* each collapsed flux targets, not the collapse mechanism — the Step-1 seam is preserved, only its routing fans out.

## 4. Back-compat decision (Q2 resolved)

`multipool_om` config flag, **default `false`** → exact NSM1 lumped behavior (single `organic_nitrogen`/`organic_phosphorus`/`poc`/`doc`/`pom`), byte-identical to `6c10f36`. `true` → the seven-pool set. The flag gates: (a) which state variables register; (b) whether the algal-mortality caches route to lumped or fanned pools; (c) hydrolysis/mineralization wiring. Existing NSM1 applications and every current YAML config are untouched until a user opts in. This is the S4 merge gate (Tier-2).

## 5. Step-3 join contract (locked here; the join itself is post-both, not S4)

Step-3 (`nsm2_sediment_diagenesis_fortran_extraction.md §4`, `SedimentPOM` `:944-990`) consumes water-column organic matter as:

```
JPOC(1) = vsl*FLPOC1*LPOC + vsr*FRPOC1*RPOC
JPOC(2) = vsl*(1-FLPOC1)*LPOC + vsr*FRPOC2*RPOC
JPOC(3) = vsr*(1-FRPOC1-FRPOC2)*RPOC          (labile → nothing to G3)
```
identical structure for `JPON` (`FLPON1/FRPON1/FRPON2`) and `JPOP`; **plus additively** Step-3's own algae (`FAP{g}·rca·Ap·vsap`), CBOD (`FCBOD{g}`), and benthic-death (`FAB{g}`) deposition terms.

**Contract Step-4 must satisfy (binding for S4-1):**
- Step-4 exposes water-column particulate pools **named/typed exactly** `LPOC`, `RPOC`, `LPON`, `RPON`, `LPOP`, `RPOP`, each with a labile (`vsl`) or refractory (`vsr`) settling velocity, matching the Step-3 consumption signature. Names already align with merged-plan §4.A — no rename needed.
- Step-4 does **not** split into G1/G2/G3 and does **not** apply the `F*` reactivity fractions — those (`FLPOC1`, `FRPOC1`, `FRPOC2`, defaults 0.8/0.15/0.35; `KPOCG1/G2`) are **owned by Step-3**. §4.E "the deposition flux per pool is precisely the reactivity-class input Step 3 consumes" holds: Step-4 = pool + settling velocity; Step-3 = F-split + diagenesis.
- Dissolved pools (`DON`/`DOP`/`RDOC`/`LDOC`) do not settle → no Step-3 deposition term; consistent.

**Flagged join item (NOT S4 scope — post-both integration):** Step-3 §4 computes the algal/CBOD/benthic-death sediment contribution itself from `Ap·vsap·rca` (a *settling* flux of live/dead biomass), while Step-4 §4.A routes algal *mortality* into `LPOC/RPOC`. Naïvely coupling both would **double-count** dead-algal carbon at the sediment. The deferred Step-3 "live deposition adapter + NSM2 coupled demo" must reconcile these (e.g., Step-3 drops its internal `Ap·vsap` term when the Step-4 multi-pool path supplies LPOC/RPOC, or vice versa). This is downstream of both workstreams; S4-0 records the contract so the adapter is unambiguous. Hand this section to whoever builds the join.

## 6. Risks & flagged findings

- **R-S4.1 — deposition double-count (above).** Mitigation: the join contract in §5 is explicit; the adapter, not S4, resolves it.
- **R-S4.2 — `multipool_om=false` drift.** Mitigation: verbatim lumped path + the §7 Tier-2 bit-identical parity vs `6c10f36` as the S4-1 merge gate (same discipline that held nal=1 across all of Step 1).
- **R-S4.3 — plan-doc inaccuracies still uncorrected on this branch.** Merged plan §4.E item 7 / the `303d285` risk row remain mis-scoped (`303d285` is a v2 TSM thermal-diffusivity change, not a nutrient-diagenesis draft; Step 3 is greenfield for nutrient diagenesis). S4 proceeds on the corrected understanding; the plan text should be reconciled with the `sediment-diagenesis` branch spec. Likewise §366/§249 "after Step 1 is **merged**" reads as "Step 1 **complete**" given §1.1 (Step 4 develops on this Step-1-descendant branch, still gated out of `streaming` until §6).
- **R-S4.4 — per-group repartition fractions.** `f_rpon/f_lpon/f_don` (+P/C) are new per-group params; default them so the seven-pool path with default fractions conserves the lumped totals (a check, not just `multipool_om=false`).

## 7. S4-1 readiness

Proceed to S4-1 (multi-pool OM implementation) with: the seven pools per §4.A; the `multipool_om` flag (default false = verbatim lumped, bit-identical); per-group mortality fan-out at the Step-1 seam (§3); the Step-3-aligned particulate pool/settling exposure (§5); Tier-1 N/P/C conservation + Tier-2 bit-identical parity as the gates.
