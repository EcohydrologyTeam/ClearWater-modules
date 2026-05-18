# H2-0 — HAB Step-2 Hook Reconciliation & Locked Decision Log

**Phase:** H2-0 (first HAB phase — hook reconciliation, gap analysis,
decision lock). **Branch:** `hab/step2` (worktree
`/Users/todd/GitHub/ecohydrology/ClearWater-HAB`). **Date:** 2026-05-18.
**Parent spec:** `design/clearwater_hab_step2_design_specification.md`
(committed `0e3f656`). This document **locks** the spec §4 decisions
and is the authoritative input to H2-1…H2-6.

---

## 1. Locked decision log (author, 2026-05-18, AskUserQuestion)

| ID | Decision (LOCKED) | Consequence for implementation |
|---|---|---|
| **D-HAB-T** | **W2 4-coefficient Thornton–Lessem.** Per-group `t_response_option` (0 = legacy single-slope `f_T`, default, bit-identical; 1 = Thornton–Lessem). The reserved `t_opt/kt1/kt2` slots are **re-mapped** to `at1,at2,at3,at4` / `ak1,ak2,ak3,ak4`. | Hook-schema change in `algae.py`/`balgae.py` (§3). Tier-5 parity vs W2 `FR/FF`/`ATRM`. Mortality uses the double-limb `(ATRMR+1−ATRMF)·AM`. |
| **D-HAB-NFIX** | **Offer both, default off.** `n_fixation_option`: 0 = off (bit-identical); 1 = W2-faithful uptake-bypass (non-conservative, Tier-5 vs W2); 2 = mass-conservative (explicit N₂→algal-N flux via the NSM1 `N2` process). | Two code paths behind one selector; option 2 wires the existing N2-process seam; S4-5 harness checks option-2 N closure. |
| **D-HAB-TOX** | **Full W2 4-toxin now** (overrides the spec §4 "single-toxin" recommendation). Up to 4 toxins, each intracellular + extracellular, per-(toxin,group) production. | Toxin state/params carry a length-4 toxin dimension from the start (W2 `NUMATOXINS=4` structure: `CTP(t,g)`, `CTB(t,g)`, `CTREL(t)`, `CTD(t)`). |
| **D-HAB-LUXP** | **Full Droop behind option, default off.** `p_luxury_option`: 0 = off (bit-identical); 1 = Droop-P (per-group internal P quota); 2 = Droop-P + Droop-N. | Per-group transported internal-quota state only when enabled; literature (Droop 1968) + QUAL2K cross-check; P/N conservation via the S4-5 harness. |
| **D-HAB-BUOY** | **Resolved at Q1 (no change).** (a) river-admissible surface-light sub-model only, default off; (b) buoyancy-driven vertical migration **excluded**. | `surface_light_option` + `f_surf`, gated by the reserved `is_buoyant`; no transport, no new transported state. |

The universal contract is unchanged: **every mechanism is per-group and
default-off; the all-default trajectory is byte-for-byte the
Steps-1+3+4 base** (the inherited bit-identical structural gate, the
first test of every HAB increment).

---

## 2. Step-1 reserved-hook reconciliation

Step-1 reserved an inert per-group HAB block in `parameters/algae.py`
(floating) and `parameters/balgae.py` (benthic; same set **minus
`is_buoyant`** — benthic mats are attached). Reconciled against the
spec's per-mechanism needs:

| Spec mechanism | Step-1 reserved | Status | Action in H2-1+ |
|---|---|---|---|
| Bell-curve T (§2.1) | `t_opt`, `kt1`, `kt2` | **RE-MAP (D-HAB-T)** | Replace the 3 slots with `t_response_option`(0), `at1,at2,at3,at4`, `ak1,ak2,ak3,ak4`; defaults reduce to legacy `f_T` at option 0 |
| Photo-inhibition (§2.2) | `photoinhibit_option`(0/1Steele/2PJ) | **EXISTS; extend** | Add `i_sat` (≡W2 `ASAT`), Platt–Jassby `alpha_pi`,`beta_pi` (option-2 only). Selector slot already reserved |
| Low-DO mortality (§2.3) | — | **NEW** | Add `low_do_mort_option`(0), `o2lim`, `crit_t_low_do`, `am_low_do`; per-(group,cell) `low_do_clock` accumulator (non-transported, dry-reset) |
| N-fixation (§2.4) | `is_n_fixer`, `crit_tin` | **EXISTS; extend** | Add `n_fixation_option`(0) selector for the D-HAB-NFIX 1/2 paths; `crit_tin` ≡ W2 `CRIT_TIN`; `is_n_fixer` = enable gate |
| Toxin (§2.5) | `toxin_yield` | **EXISTS; extend (4-toxin)** | `toxin_yield` ≡ W2 `CTB`. Add per-(toxin,group) `toxin_prod_frac`(≡`CTP`), per-toxin `toxin_release`(≡`CTREL`), `toxin_decay`(≡`CTD`); toxin dimension length 4 (D-HAB-TOX). New transported `toxin_intra[t,g]`, `toxin_extra[t]` |
| Source-attribution (§2.6) | — | **NEW** | User-declared `attrib_tracer[k]` transported states + per-tracer `decay` (0 = conservative); W2 generic-constituent kinetic form |
| Floor + rewet seed (§2.7) | — | **NEW** | `biomass_floor`(0), `rewet_seed`(0) per group; reads driver wet/dry mask; diagnostic ledger for the injected mass |
| P-luxury/Droop (§2.8) | — | **NEW** | `p_luxury_option`(0); `qp_min,qp_max,vp_max` (+`qn_*` for option 2); transported `algae_qp[g]` (`algae_qn[g]`) |
| Surface-light (§2.9) | `is_buoyant` (gate) | **EXISTS (gate); extend** | Add `surface_light_option`(0), `f_surf`(1.0 ⇒ identical to full-depth). `is_buoyant` reused as the enable gate (floating only — benthic has no `is_buoyant`, correctly N/A) |
| (Step-4 hooks) | `si_limitation_option`,`KsSi`,`AWsi`/`BWsi`,`co2_limitation_option`,`KsCO2` | **Not HAB** | Owned by Step-4; untouched |

**Net hook-schema delta for H2-1+ (per-group, both `algae.py` and
`balgae.py` unless noted):**

- **Remove/replace:** `t_opt,kt1,kt2` → `t_response_option,at1,at2,at3,at4,ak1,ak2,ak3,ak4`.
- **Add (selectors, default 0 ⇒ inert):** `n_fixation_option`,
  `low_do_mort_option`, `p_luxury_option`, `surface_light_option`
  (floating only).
- **Add (parameters, default ⇒ inert):** `i_sat`, `alpha_pi`,
  `beta_pi`; `o2lim`, `crit_t_low_do`, `am_low_do`; `toxin_prod_frac`,
  `toxin_release`, `toxin_decay` (+ length-4 toxin dim);
  `biomass_floor`, `rewet_seed`; `qp_min,qp_max,vp_max,qn_min,qn_max,vn_max`;
  `f_surf` (floating only).
- **Keep as-is (already correct):** `photoinhibit_option`,
  `is_n_fixer`, `crit_tin`, `toxin_yield`, `is_buoyant`.
- **New transported state (only when its option is on):**
  `toxin_intra[t,g]`, `toxin_extra[t]`, `attrib_tracer[k]`,
  `algae_qp[g]`, `algae_qn[g]`.

Every added parameter's default is the inert value, and every selector
defaults to 0, so a default-instantiated multi-group config is
**bit-identical to the Steps-1+3+4 base** — the H2-0 → H2-1 structural
gate is preserved by construction (the same discipline proven through
S4-0…S4-6).

---

## 3. Bit-identical / back-compat verification plan

The HAB analogue of the S4 baseline-parity gate: a coupled multi-group
demo with **all HAB options at default** must be byte-for-byte the
Steps-1+3+4 base trajectory (`numpy.array_equal`, zero tolerance). This
is asserted at the end of H2-0 (schema-only changes, no kinetics) and
re-asserted at every subsequent HAB increment. The `t_opt/kt1/kt2` →
`at*/ak*` re-map (D-HAB-T) is **schema-only and inert at
`t_response_option=0`**, so even that re-map is bit-identical at
default — verified as the H2-0 exit criterion before any H2-1 kinetics.

---

## 4. H2-0 deliverable status & next

- **Done:** decision log locked (§1); Step-1 reserved-hook
  reconciliation + the exact H2-1+ schema delta (§2); the
  bit-identical verification plan (§3). This document is the
  authoritative driver for H2-1…H2-6.
- **Next (H2-1):** temperature + light — implement `t_response_option`
  (Thornton–Lessem, D-HAB-T re-map), the photo-inhibition extension,
  and the surface-light sub-model, each per-group default-off, with
  W2 Tier-5 parity and the bit-identical default gate. One commit per
  the gated discipline (explicit per-commit + per-push approval; no
  AI mention).
- **Carried constraints (unchanged):** the LimnoTech merge gate (no
  merge of `hab/step2`/`step4`/`sediment-diagenesis` into
  `streaming`/`main` before the review); the
  `clearwater_modules_v3 → clearwater.processes` cutover; the Step-3
  integration merge into `hab/step2` is still pending the author's
  hand (`git merge --no-ff sediment-diagenesis`) and is required
  before H2-1 implementation begins.
