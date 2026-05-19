# S4-5 — Integration, Reordering, Conservation & Regression (extraction + decision log)

**Phase:** S4-5 (Step-4 final integration). **Date:** 2026-05-18.
**Plan of record:** `clearwater_modules_v3_nsm2_features_implementation_plan.md`
§5 (Process Ordering) + §6 Phase S4-5 + §7 (validation tiers).
**Parent commit:** `bbc6c71` (S4-2.5b) on `nsm2-features/step4`.
Active gold-standard baseline: `baseline_coupled_trajectory_9e3d157.nc`
(zero-tolerance `numpy.array_equal`).

## 1. Section-5 order of record (verbatim, plan §5)

```
SedFlux (parameterized or Step-3)  →  Algae (multi-group, Step 1)  →  Benthic algae
  →  Multi-pool OM (4.A)  →  Nitrogen  →  Phosphorus  →  Silica (4.D)
  →  Carbon/DIC  →  Methane–Sulfide (4.C)  →  DOX  →  Alkalinity/pH solver (4.B, last)
```

Plan §5 rationale (verbatim intent): SedFlux first so bed fluxes are
available; Si after N/P (parallel nutrient); CH₄/H₂S between Carbon and
DOX so their O₂ demand and DIC source are correctly sequenced; the
carbonate/pH solver **last** so it sees the fully updated `Alk`/`DIC`.
`f_Si`/`f_CO2` enter algal growth-limitation as the previous sub-step's
values — an **intentional** Forward-Euler operator-split lag, not an
ordering defect.

### 1.1 v3 mapping notes (where Section-5 ≠ 1:1 with v3 processes)

- **"Multi-pool OM (4.A)"** is not a standalone v3 process. The S4-1
  ten-pool kinetics live *inside* `Carbon._run_multipool` /
  `Nitrogen._run_multipool` / `Phosphorus._run_multipool`. The v3
  `POM` process is the particulate-OM-from-algae-mortality source
  (consumed by Carbon). So "Multi-pool OM → Nitrogen → Phosphorus"
  maps to the *relative order of the OM-bearing processes*, not a
  separate OM process slot.
- **SedFlux** is parameterized (Step-3 deferred); no standalone process
  in the NSM1 demo. Bed-flux terms are constants/zeros at this stage.
- **CBOD, N2, Pathogen** are NSM1 v3 processes Section-5 does not list.
  Constraint: CBOD before DOX (produces `cbod_oxidation_rate`); N2
  after Nitrogen (consumes `denitrification_flux_rate`); Pathogen
  standalone.

## 2. Current assembled order vs Section-5 — divergence analysis

Current base list (`nsm1_demo_setup.py:565`, all S4 features OFF):

```
floating_algae, benthic_algae, nitrogen, pom, cbod, carbon,
phosphorus, n2, dox, pathogen, alkalinity
```

Gated inserts (already feature-gated, validated S4-1/2/4): Silica after
Phosphorus (`use_silica`); MethaneSulfide after Carbon (`use_CH4|HxS`).
All-features-ON assembled order today:

```
floating_algae, benthic_algae, nitrogen, pom, cbod, carbon,
methane_sulfide, phosphorus, silica, n2, dox, pathogen, alkalinity
```

**Section-5 hard (coupling-relevant) constraints — current status:**

| Constraint | Current order | Status |
|---|---|---|
| Algae → Benthic algae first | floating(1) → benthic(2) | ✅ |
| Nitrogen → Phosphorus → Silica | N(3) … P(8) … Si(9) | ✅ (order preserved) |
| Carbon → Methane–Sulfide → DOX | C(6) → MS(7) … DOX(11) | ✅ |
| Alkalinity/pH solver **last** | alkalinity(13), after pathogen (standalone) | ✅ |
| POM before Carbon (mortality source) | pom(4) before carbon(6) | ✅ |
| CBOD before DOX; N2 after Nitrogen | cbod(5)→dox(11); N(3)→n2(10) | ✅ |

**Only divergence:** Section-5 lists the **Phosphorus→Silica** block
*before* **Carbon→Methane–Sulfide**; the current order has
Carbon→MS *before* Phosphorus→Silica. Plan §5's stated rationale gives
**no coupling reason** for P/Si-before-Carbon (it justifies "Si after
N/P", "CH₄/H₂S between Carbon and DOX", "solver last" — all satisfied).
Coupling audit: `{Carbon, MethaneSulfide}` and `{Phosphorus, Silica}`
have **no same-step cross-coupling** (Carbon reads POM + algae rates +
lagged DOX/MS; Phosphorus/Silica read algae rates + lagged DSi; neither
reads the other's step cache). The P/Si-vs-Carbon block position is
therefore **coupling-neutral** — moving it changes no producer/consumer
same-step relationship. S4-5 still aligns the assembled feature-ON
order to the Section-5 literal sequence (order-of-record clarity) and
adds an explicit assertion test, *gated* so the features-OFF order is
the proven base list untouched (D-INT-2).

## 3. Carried-forward S4-1 open flags to reconcile/document here

(From the S4-1 commit `60a278c` open-flags list; S4-5 is the
integration phase earmarked to reconcile or formally document them.)

1. **D2 — RPOC→RDOC hydrolysis routing** (W2-consistent divergence
   from raw NSM2 RPOC→LDOC). *Resolution:* documented intended
   divergence (extraction-doc D4/D2; Tier-5 asserts it); **keep**, no
   change — record as a permanent documented deviation in §6.
2. **D4 — OM→DIC in mg-C/L, no /12000** (Phase-9.E conformance).
   *Resolution:* correct and validated (S4-1 Tier-1/Tier-5); record
   as closed.
3. **POM→LDOC carbon mapping** (v3 bookkeeping, not in the NSM2
   extraction; flagged "revisit S4-5"). *Resolution:* see §6 — confirm
   it is the conservative non-double-counting choice and document, or
   adjust if the conservation test exposes a leak.
4. **POM POC→sediment deposition deferred** (S4-0 §5; realized as
   `poc` omitted in multipool demo IC → POC→sediment source = 0).
   *Resolution:* remains the deferred Step-3↔Step-4 adapter; document
   as out-of-scope for S4-5 (Step-3 join), confirm conservation test
   does not depend on it.
5. **Nitrogen `denitrification_flux_rate` cross-read** (Carbon
   LDOC_Denit; demo Nitrogen-before-Carbon order). *Resolution:*
   the Section-5 order keeps Nitrogen before Carbon → contract holds;
   record as satisfied by the order of record.

## 4. Decision log — LOCKED 2026-05-18 (Todd, via AskUserQuestion)

- **D-INT-1 — Fortran NSM2→v3 regression = analytical
  equation-parity.** Independent oracle recomputes a representative
  multi-process reach (all S4 features ON) one substep from the NSM2
  Fortran equations; assert v3 matches to **rtol 1e-12**. No Fortran
  build. The S4-1 Tier-5 precedent.
- **D-INT-2 — Reorder applied feature-gated; parity preserved.**
  Section-5 order applies when the corresponding S4 features are ON.
  With **all S4 features OFF the order is exactly the proven base
  list** → bit-identical vs `9e3d157`, **NO re-baseline** (the
  README/D-SAL-4 re-baseline policy; reordering is the regression
  class the bit-identical contract exists to catch).
- **D-INT-3 — Conservation tested BOTH ways.** (a) strict
  closed-system invariant: atmospheric-exchange / degassing
  coefficients zeroed, each element (N, P, C, Si) conserved to
  **rtol 1e-12**; (b) open-system: atmospheric exchange active,
  cumulative boundary flux tracked, full budget closes.
- **D-INT-4 — MMS = single representative process.** One representative
  reactive process with a manufactured source term; verify the
  Forward-Euler integrator's observed temporal convergence order
  (≈ 1, first-order) under refinement. Closes the gold-standard MMS
  item for the NSM2 set.
- **D-INT-5 — Reorder fidelity: codify + assert, keep the validated
  order (no physical reorder).** The S4-1/2/4-validated insert-based
  feature-ON order already satisfies every coupling-relevant Section-5
  constraint (§2); the sole divergence (P/Si block vs Carbon/MS block)
  is coupling-neutral (no same-step cross-coupling). S4-5 therefore
  does **not** physically move any process. Instead it adds an
  explicit assertion (test + helper) that the assembled order (a)
  satisfies the Section-5 *hard-constraint relations* and (b) is
  exactly the proven base list when all S4 features are OFF
  (bit-identical vs `9e3d157`). The one block-position divergence from
  the literal printed sequence is recorded here as an **accepted,
  rationale-backed deviation** (coupling-neutral; preserves the
  extensively validated S4-1/2/4 couplings; D-INT-2 parity
  contract). Zero risk to validated couplings; no re-derivation of
  S4-1/2/4 Tier-1/Tier-5.

## 5. Gated increment plan (S4-1…S4-4 discipline)

1. **Order-of-record codification (D-INT-5; no physical reorder)** —
   add a `assert_section5_order(process_names)` helper (in a test
   util) that enforces the Section-5 hard-constraint relations
   (Algae→Benthic; Nitrogen→Phosphorus→Silica; Carbon→Methane–Sulfide
   →DOX; Alkalinity last; POM→Carbon; CBOD→DOX; Nitrogen→N2) and a
   features-OFF==base-list check. `nsm1_demo_setup.py` order assembly
   is **unchanged** (the insert-based order is retained and validated).
2. **Conservation tests (D-INT-3)** — `test_s4_5_conservation.py`:
   closed-system N/P/C/Si invariants (atm/degas zeroed, rtol 1e-12,
   all features ON) + open-system budget closure (boundary-flux
   tracked).
3. **MMS test (D-INT-4)** — `test_s4_5_mms.py`: manufactured source on
   a representative process; assert observed Forward-Euler convergence
   order under dt-refinement.
4. **Fortran equation-parity composite (D-INT-1)** —
   `test_s4_5_fortran_parity_tier5.py`: independent NSM2-equation
   oracle for a representative all-features-ON multi-process reach,
   one substep, rtol 1e-12.
5. **Gate:** (a) features-OFF bit-identical vs `9e3d157` (NO
   re-baseline); (b) S4-1/2/3/4/2.5b Tier-1/Tier-5 still green
   (reorder must not perturb validated feature-ON couplings — if it
   does, that is a real coupling dependency to surface, not silently
   absorb); (c) the three new S4-5 test groups green; (d) full v3
   suite. Then ONE S4-5 commit (explicit per-commit + per-push
   approval).

## 6. Notes / divergences to surface

- The single Section-5 divergence (P/Si block vs Carbon/MS block) is
  **coupling-neutral** (§2). S4-5 still aligns to the literal order of
  record for clarity + adds the assertion test; if aligning perturbs
  any S4-1/2/4 Tier-1/Tier-5 result, that contradicts the
  coupling-neutrality finding and **must be surfaced**, not absorbed.
- Open flag #3 (POM→LDOC) and #4 (POM POC→sediment) are
  bookkeeping/Step-3-join items; S4-5 documents them and confirms the
  closed-system conservation test neither depends on nor is broken by
  them. Any conservation leak traced to them is surfaced before the
  commit.
