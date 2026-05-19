# Multi-Group Algae Refactor — Phase 0 Gap Analysis

**Status:** Phase 0 deliverable (multi-group spec §6 Phase 0)
**Branch:** `multigroup-algae` (off `streaming` @ `a6f3d30`)
**Date:** 2026-05-17
**Spec:** `clearwater_modules_v3_multigroup_algae_design_specification.md` (§3 component inventory, §6 phases); merged plan `clearwater_modules_v3_nsm2_features_implementation_plan.md` §1.1 (binding bit-identical / merge-gate rules), Section 3.

## Scope

Catalog every site that encodes a single-group / vertically-`(cell,)`-only assumption about floating or benthic algae. The refactor adds an `algae_group` dim to `algae_floating` and a `balgae_group` dim to `benthic_algae`; default `nal=nalb=1` must reproduce the terminal gold-standard baseline (`baseline_coupled_trajectory_6c10f36.nc`) **bit-identically with no re-baseline** (plan §1.1).

## Disposition legend

| Disposition | Meaning |
|---|---|
| `broadcast` | Gains the group dim; xarray broadcasts cell × group. Producer side (algae processes, their params, rate caches). |
| `sum("algae_group")` / `sum("balgae_group")` | Consumer collapses the group dim *before* applying its own kinetics; consumer state stays `(cell,)`. |
| `iterate` | Per-group construction at config/scaffold time (build a length-`nal` merged-param list). |
| `keep` | No change — already group-agnostic or not an algae consumer. |
| `squeeze@nal=1` | Cross-cutting: at `nal=1` the singleton group dim is squeezed at the registry boundary so the trajectory is bit-identical to pre-refactor (plan §1.1). |

---

## 1. `processes/floating_algae.py` — primary refactor target (Phase 2)

| Site | Line(s) | Single-group assumption | Disposition |
|---|---|---|---|
| `variables = ["floating_algae", …]` | 140 | state declared with no group dim | `broadcast` |
| class `DEFAULTS` (lazy-composed flat dict) | 152, 263–271 | flat scalar dict; one value per param | `broadcast` (consume `GROUP_DEFAULTS`, Phase 1) |
| merged-dict `setattr` loop | 281–283 | every param set as a scalar attr on the instance | `broadcast` (build per-group arrays len `nal`) |
| `_FDP_DEFAULTS` compose | 286–288 | `kdpo4`, `Solid`, `use_TIP`, `f_pocp` scalar | `broadcast` (per-group; `f_pocp` is per-group detritus lability) |
| `_LEGACY_TO_DEFAULTS` + legacy-kwarg sync | 190–201, 310–321 | **second scalar-param path** (legacy kwargs mirror onto DEFAULTS attrs) | `broadcast` — easy to miss; must also become per-group |
| `ratio_chla_{carbon,nitrogen,phosphorus}` kwargs | 221–223, 351–353 | scalar back-compat kwargs (docstring: NOT used by mortality routing) | `keep` (unused in kinetics; Phase 2 confirm, do not per-group unless wired) |
| step-scoped rate caches init `= 0.0` | 359–371 | scalar caches (`algal_growth_rate`, `algal_respiration_rate`, `algal_death_rate`, `algal_settling_rate`, `algal_nh4_uptake_fraction`, `algal_{orgn,orgp,poc,doc}_from_mortality_rate`, `algal_pom_from_settling_rate`) | `broadcast` (caches gain `algae_group`) |
| `run`: `get_at_time("algae_floating")` | 420 | reads `(cell,)` | `broadcast` + `squeeze@nal=1` |
| `run`: `REGISTRY_DIAGNOSTICS` setattr / opportunistic registry writes | 467–468, 486–488 | per-cell diagnostic writes | `broadcast` + `squeeze@nal=1` (registry-boundary squeeze point) |
| `run`: Forward-Euler `algae_new = algae + rate*dt_days`; `clip_negative_state`; `set_at_time` | 472, 478–480, 483 | `(cell,)` integrate/clip/persist | `broadcast` + `squeeze@nal=1` (the bit-identical contract point) |
| `_change_with_components` + `components` dict | 494–591 | builds `(cell,)` component dict | `broadcast` |
| `_cache_mortality_rates`: `rna/rpa/rca = AWn/AWa, AWp/AWa, AWc/AWa`; mortality + pom-settling caches | 592–634 (esp. 620–633) | scalar stoichiometry × `(cell,)` death | `broadcast` (per-group stoichiometry arrays) |
| `rate` / `rate_growth` / `rate_death` / `rate_respiration` / `rate_settling` | 636–757 | scalar params (`growth_rate_max`, `growth_rate_correction`, `growth_rate_option`, `death_rate`, `repiration_rate`, `settling_velocity`) × `(cell,)`; `result*algae` | `broadcast` |
| `limit_phosphorus` / `limit_nitrogen` / `limit_light` | 759–913 | scalar `KsP`, `KsN`, `KL`, `light_*_option`, `light_attenuation_coefficient` | `broadcast` |
| `_ap_uptake_fr_nh4` (`self.PN`) | 919–947 | scalar `PN` preference | `broadcast` (per-group `PN`) |
| `ammonium_respiration` / `ammonium_growth` (`rna=AWn/AWa`) | 949–967 | scalar stoichiometry × scalar cache | `broadcast` |
| `death_to_{orgn,orgp,poc,doc}` accessors | 973–987 | return the `(cell,)` caches | `broadcast` (return `(cell, algae_group)`; consumers sum) |

## 2. `processes/benthic_algae.py` — mirror refactor target (Phase 4)

| Site | Line(s) | Single-group assumption | Disposition |
|---|---|---|---|
| `variables = ["benthic_algae", …]` | 102 | state declared with no group dim | `broadcast` (`balgae_group`) |
| `DEFAULTS` import + merged compose | 192, 195–211 | flat `BALGAE_DEFAULTS`; scalar attrs (`BWn/BWp/BWc/BWd/BWa`, `KLb`, `KsNb`, `KsPb`, `Ksb`, `mub_max_*`, `krb_*`, `kdb_*`, `Fw`, `Fb`, `h2`) | `broadcast` (per-`nalb` arrays) |
| `get_at_time` / `set_at_time` `benthic_algae` | 313, 375 | `(cell,)` read/write | `broadcast` + `squeeze@nalb=1` |
| balgae rate caches init | 250–265 | scalar (`balgae_growth_rate`, `balgae_respiration_rate`, `balgae_death_rate`, `balgae_nh4_uptake_fraction`, `balgae_{orgn,orgp,poc,doc}_from_mortality_rate`, `balgae_pom_from_mortality_rate`) | `broadcast` |
| `rate` / `rate_growth` / `rate_respiration` / `limit_light` / `limit_density` | 427–784 | scalar params × `(cell,)` | `broadcast` |
| `_compute_balgae_mortality_components_from_death` (`BWn/BWp/BWc/BWd`, `Fw`, `Fb`, `f_pocb`) | 491–523 | scalar stoichiometry | `broadcast` |

## 3. Downstream consumers

| File | Line(s) | What it reads | Disposition |
|---|---|---|---|
| `processes/nitrogen.py` | 295–297 (handles); 498, 504, 620, 626 (`algal_growth_rate`/`balgae_growth_rate`); 585–600 (`ammonium_respiration/growth`); 833–834, 892–894 (`rna/rnb` stoich); 969–970, 981–982, 999–1001 (`algal/balgae_orgn_from_mortality_rate`); 261–265 (scalar `AWn/BWn/AWa`) | algal/balgae growth + mortality-N + respiration/growth-NH4 | `sum("algae_group")` / `sum("balgae_group")` at each read; per-group stoich derived in producer |
| `processes/phosphorus.py` | 289–291 (handles); 424–430, 512–515, 524–527, 540–543, 554–557 (`algal/balgae_growth_rate`, `_respiration_rate`); 567–571, 583–587 (`*_orgp_from_mortality_rate`); 486–503 (`_rpa`/`_rpb` stoich) | TIP uptake/release + OrgP from mortality | `sum(...)` at each read |
| `processes/carbon.py` | 360–362 (handles); 579–591, 705, 714, 758, 767 (`*_growth_rate`/`_respiration_rate`); 728–731, 745–748, 784–787, 802–805 (`*_{poc,doc}_from_mortality_rate`); 285–298, 497–498 (`rca=AWc/AWa`, `rcb=BWc/BWd`) | photosynthesis/respiration DIC + POC/DOC from mortality | `sum(...)` at each read |
| `processes/dox.py` | 452–455 (handles); 493–511, 523–529, 542–562, 573–579 (`*_growth_rate`, `*_nh4_uptake_fraction`, `*_respiration_rate`); 358–365, 505, 554 (`rca/rcb` stoich) | O₂ source/sink from algal growth/respiration | `sum(...)` at each read |
| `processes/pom.py` | 205–231 (handles/flags); 369–376 (`algal_pom_from_settling_rate`); 381–383 (`balgae_pom_from_mortality_rate`) | algal settling + balgae mortality → POM | `sum("algae_group")` / `sum("balgae_group")` at the two reads |
| `processes/alkalinity.py` | 228–243 (`AWc/AWa`, `BWc/BWd` compose); 265–268 (`alk_*_rate` caches); run/`_change` body consuming `algal_growth_rate`, `algal_respiration_rate`, `algal_nh4_uptake_fraction`, `balgae_growth_rate`, `balgae_respiration_rate`, `balgae_nh4_uptake_fraction` (carbon-routed `ApGrowth*rca`, `AbGrowth*rcb` terms; see module docstring lines 36–44) | algal/benthic alkalinity source/sink | `sum("algae_group")` / `sum("balgae_group")` at each read — **see Risk R2 (SCI-A1 site)** |
| `processes/cbod.py` | — | **no algae reads** (grep clean) | `keep` — **see Risk R1 (spec over-listed cbod)** |

## 4. Parameter & config plumbing (Phase 1)

| File | Line(s) | Assumption | Disposition |
|---|---|---|---|
| `parameters/algae.py` | flat `DEFAULTS` (≈15–66) | one scalar per param; no `nal`; no per-group template | `broadcast` — rename `DEFAULTS`→`GROUP_DEFAULTS`, add reserved Step-2/Step-4 hook keys, keep `DEFAULTS = GROUP_DEFAULTS` alias |
| `parameters/balgae.py` | flat `DEFAULTS` (≈25–52) | same | `broadcast` — same pattern, `nalb` |
| `parameters/global_parameters.py` | `DEFAULTS` feature flags (≈13–31) | no group-count | `iterate` — add `nal`, `nalb` (read at scaffold time, before processes instantiate) |
| `config/init.py` | process-spec validation + `_init_processes` (≈82–103, 149–150) | YAML `parameters` is a single flat dict per process | `iterate` — accept list-of-dicts, build per-group merged-param list, validate `len == nal`/`nalb` |
| `config/read.py` | `read_config` (≈1–9) | plain YAML→flat dict loader | `keep` — group expansion happens downstream in process `__init__` |
| `model.py` | constructor / `init_model` / `get_process` (≈138–241) | scaffolds processes group-agnostically | `iterate` — plumb `nal`/`nalb` from `global` config to processes at scaffold; orchestration loop otherwise unchanged |

---

## 5. Cross-cutting: the `nal=1` bit-identical contract (plan §1.1)

The registry boundary in `floating_algae.py` (`get_at_time` L420, `set_at_time` L483, the `REGISTRY_DIAGNOSTICS` write loop L467–468/486–488) and the benthic equivalents (`benthic_algae.py` L313/L375) are the **squeeze points**. At `nal=1`/`nalb=1` the singleton group dim must be squeezed back to the exact prior `(cell,)` shape *and* operand order in the rate methods preserved, so the coupled-demo trajectory is byte-identical to `6c10f36`. The parity harness (`tests/v3/nsm1/baseline/check_baseline_parity.py` and `test_coupled_demo_parity.py`'s 2-D `(n_substeps+1, n_cells)` buffer) must squeeze, never loosen tolerance. Re-baseline is **not** an option for this structural refactor (plan §1.1).

## 6. Flagged divergences & risks

- **R1 — spec over-lists `cbod.py`.** Multi-group spec §3.7 and the merged-plan consumer list include `cbod.py`, but CBOD reads no algal rates (grep clean). Disposition `keep`; the Phase-3 consumer set is **six** files (nitrogen, phosphorus, carbon, dox, pom, alkalinity), not seven. Spec §3.7 should be corrected or annotated.
- **R2 — `alkalinity.py` consumer site is also the NSM1-SCI-A1 reformulation site.** The carbon-routed `ApGrowth*rca` / `AbGrowth*rcb` alkalinity terms (docstring L36–44) are exactly what the NSM2 plan Phase S4-3 reformulates to the N-flux basis. Per multi-group spec §7 / Q2 (refactor first, fixes after) and plan §1.1, the Phase-3 work here must **only add the group-sum and not pre-empt or regress SCI-A1**; SCI-A1 lands later in NSM2. Flag for Phase 3.
- **R3 — second scalar-param path.** `FloatingAlgae._LEGACY_TO_DEFAULTS` (L190–201) syncs legacy kwargs onto DEFAULTS attrs (L310–321); BenthicAlgae has the analogue. Phase 2/4 must per-group **both** the merged-dict path *and* this legacy path, or default-instantiated multi-group runs silently fall back to scalar legacy values.
- **R4 — stoichiometry is derived in consumers, not only producers.** `nitrogen.py` (`rna/rnb`), `phosphorus.py` (`_rpa/_rpb`), `carbon.py`/`dox.py` (`rca/rcb`), `alkalinity.py` (`AWc/AWa`,`BWc/BWd`) each re-derive ratios from algae DEFAULTS locally. With per-group params these become per-group arrays; the cleanest contract is for the algae processes to expose per-group stoichiometry and consumers to `sum` the already-stoichiometry-applied rate caches rather than re-derive. Decide in Phase 3 (relates to Step-1 spec Q3: inline `.sum` vs. helper).
- **R5 — `model.py`/orchestration is group-agnostic and stays so.** Confirmed no per-state-variable special-casing in the model loop; only `nal`/`nalb` plumbing at scaffold is needed. Lowers risk for the ClearWater-Riverine coordination (Phase 5) — the dim is just-another-constituent-dim there too, to be confirmed with the riverine repo.

## 7. Phase-3 consumer set (corrected)

`nitrogen.py`, `phosphorus.py`, `carbon.py`, `dox.py`, `pom.py`, `alkalinity.py` → add group-sum. `cbod.py` → `keep`.
