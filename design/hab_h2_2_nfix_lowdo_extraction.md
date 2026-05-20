# H2-2 — N-fixation + Low-DO Mortality: Extraction, Wiring & Decision Log

**Phase:** H2-2 (HAB N-fixation + low-DO algal response). **Branch:**
`hab/step2` (H2-1 complete, `ce2356e`, full v3 suite 734 green).
**Date:** 2026-05-18. **Parent:** Step-2 spec (`0e3f656`), H2-0
locked decisions (`2a24910`). Documentation only; implementation
follows the locked decisions here.

Scope: (1) cyanobacterial N-fixation (D-HAB-NFIX, locked H2-0);
(2) low-DO algal response — the W2 elevated-mortality clock and the
W2 anoxic-respiration `DO3` gate that H2-1 explicitly deferred here.
Every mechanism per-group, default-off ⇒ the all-default trajectory
is byte-for-byte the integrated base (the inherited bit-identical
structural gate, run first).

---

## 1. W2 source grounding (verbatim, W2_v2026.02)

### 1.1 N-fixation — uptake-bypass, no N2 pool

`water-quality.f90:691-694`:
```
IF (AHSN(JA)/=0 .and. n_calc) ANLIM = (NH4+NO3)/(NH4+NO3+AHSN(JA)+NONZERO)
IF ((NH4+NO3) < CRIT_TIN(JA) .and. n_calc)
    ANLIM = (NH4+NO3)/(NH4+NO3 + 0.0 + NONZERO)        ! -> ~1, N non-limiting
```
`water-quality.f90:1505` (NH4) / `:1579` (NO3): the algal DIN uptake
is debited **only** when `CRIT_TIN(JA) < (NH4+NO3)` — i.e. below the
per-group critical TIN the group grows N-unlimited **and** does not
draw down NH4/NO3 (the "fixation" bypass). No explicit N2 state, no
fixation flux: W2's bypass is **not N-mass-conservative**. Default
`CRIT_TIN = 0` ⇒ off.

### 1.2 Low-DO elevated mortality — continuous-low-DO clock

`water-quality.f90:300-305`:
```
DO4 = (1 + SIGN(1, ALG_O2LIM - O2)) * 0.5             ! 1 when O2 < ALG_O2LIM
DELT_LOW_DO = (DELT_LOW_DO + DLT) * DO4               ! continuous low-DO seconds
```
`water-quality.f90:701-702`:
```
AMR = (ATRMR + 1 - ATRMF) * AM(JA)                    ! H2-1 double-limb
IF (DELT_LOW_DO > CRIT_T(JA)) AMR = AM_LOW_DO(JA)     ! switch to stress mortality
```
The accumulator resets to 0 the instant DO recovers (`DO4=0`); once
continuous low-DO exceeds the per-group `CRIT_T`, mortality switches
from the normal (H2-1 double-limb) rate to the elevated `AM_LOW_DO`.
Default `ALG_O2LIM = 0` ⇒ off.

### 1.3 Anoxic-respiration `DO3` gate (H2-1-deferred)

`water-quality.f90:298, 700`: `DO3 = (1+SIGN(1,O2-1e-10))*0.5`
(1 if O2>1e-10 else 0); `ARR = ATRM*AR*DO3` — dark/respiratory O2
consumption by algae is **zeroed under anoxia** (an O2-mass-balance
switch, always-on in W2). v3's base has no such gate, so making it
always-on would change the default trajectory — it must be **gated**
(decision **D-H22-DO3**, §4).

---

## 2. v3 wiring plan (gated; bit-identical at default)

### 2.1 N-fixation (D-HAB-NFIX: `n_fixation_option` 0/1/2)

Reserved per-group `is_n_fixer` (bool) + `crit_tin` (mg-N/L ≡ W2
`CRIT_TIN`) already exist; add per-group `n_fixation_option`
(0 = off, default, bit-identical; 1 = W2-faithful bypass
[non-conservative]; 2 = mass-conservative via the NSM1 `N2` pool).
"N-fix active" for a group/cell = `option != 0 and is_n_fixer and
TIN < crit_tin`.

- **Algae side (`floating_algae.py` + inherited `benthic_algae.py`):**
  in `limit_nitrogen`, when N-fix active set `f_N → 1` (W2's
  `ANLIM≈1`), gated; short-circuit when no group activates ⇒
  `limit_nitrogen` byte-unchanged ⇒ bit-identical. Cache the
  per-group **bypassed-N demand** `algal_n_fixation_rate`
  = `algal_growth_rate · rna` where N-fix is active (0 otherwise) —
  the N the group would have drawn from DIN.
- **Nitrogen side (`nitrogen.py`):** suppress the group's
  `nh4_algal_growth_rate` / `no3_algal_growth_rate` DIN uptake where
  N-fix is active (both options 1 and 2 — the bypass). Gated;
  byte-unchanged when no group activates.
- **N2 side (`n2.py`), option 2 only:** add an `n_fixation_sink` =
  Σ `algal_n_fixation_rate` (read from the algae handle, the existing
  lagged-cache / `denitrification_flux_rate` pattern). Option 2 ⇒ N
  leaves the `N2` pool exactly as it enters algal biomass ⇒ **total N
  closes** (S4-5 harness). Option 1 ⇒ no N2 sink ⇒ documented
  non-conservative (W2-faithful). The algae/Nitrogen behavior is
  identical for options 1 and 2; **only N2 differs** — the sole
  conservative N source in v3 is the N2 gas pool, so routing the
  fixation demand from N2 is the correct (and only) mass-conservative
  choice (stated, not a fork).

### 2.2 Low-DO response (`low_do_option`)

Per-group `low_do_option` (0 = off, default, bit-identical;
1 = W2 low-DO response). Params (per group, ≡ W2): `o2lim`
(≡ `ALG_O2LIM`, mg-O₂/L), `crit_t_low_do` (≡ `CRIT_T`, days),
`am_low_do` (≡ `AM_LOW_DO`, 1/d). State: a persisted per-(group,cell)
continuous-low-DO accumulator `_low_do_clock` (instance attribute
across `run()` calls — **not** a declared registry variable, so the
Model wet-mask does not auto-zero it). Each substep:
`clock = (clock + dt) * 1{DOX < o2lim}`; if `clock > crit_t_low_do`
the group's mortality rate is replaced by `am_low_do` (overriding the
H2-1 double-limb / arrhenius value). **Dry/rewet:** additionally zero
the accumulator where the cell is dry (depth ≤ a small threshold,
the v3 dry-cell signal) so a rewetting cell starts fresh — consistent
with the `test_dry_cell_robustness` contract (stated design, not a
fork; W2 has no dry handling, this is a v3-native correctness add).
Short-circuit when no group activates ⇒ no accumulator, mortality
byte-unchanged ⇒ bit-identical.

### 2.3 Anoxic-respiration `DO3` gate — pending D-H22-DO3 (§4)

---

## 3. Coupling / ordering

Algae fire before Nitrogen/N2 (existing §5 order), so the
`algal_n_fixation_rate` cache is produced before Nitrogen suppresses
DIN uptake and before N2 reads the fixation sink — same-step for
Nitrogen, the established lagged-handle pattern for N2 (mirrors
`denitrification_flux_rate`). No new ordering constraint.

---

## 4. Decision log

| ID | Decision | Status |
|---|---|---|
| D-HAB-NFIX | offer both N-fixation paths (`n_fixation_option` 0/1/2) | **LOCKED (H2-0)** |
| D-HAB-LOWDO | W2 low-DO elevated-mortality clock behind `low_do_option`, default off | **LOCKED (spec §2.3)** |
| **D-H22-DO3** | the W2 always-on anoxic-respiration `DO3` gate (H2-1-deferred) — how to gate it | **OPEN — surface to author** |
| D-H22-NFIXSRC | option-2 conservative source = the NSM1 N2 pool | resolved (only physical N-gas pool in v3); recorded, no action |
| D-H22-DRY | low-DO accumulator reset on dry cells via depth threshold | resolved (v3 dry-cell-contract-consistent); recorded, no action |

**D-H22-DO3 options:** (A) **Bundle into `low_do_option`** — one
per-group low-DO selector controls *both* the elevated-mortality clock
and the anoxic-respiration gate (they are the same "low-DO algal
response" set; W2 applies both); default off ⇒ bit-identical. (B)
**Separate `anoxic_respiration_option`** — independent per-group
toggle for the `DO3` respiration gate. (C) **Exclude DO3 from H2-2** —
keep only the mortality clock; document the respiration gate as a
later item. **Recommendation: (A)** — it is the W2-coherent low-DO
response bundle, one selector, fewest knobs, fully W2-grounded, and
default-off preserves bit-identical.

---

## 5. V&V plan

- **Bit-identical default gate:** all H2-2 options at default ⇒
  byte-for-byte the integrated base (structural gate, first).
- **Tier-5 W2 parity (rtol 1e-12):** N-fix bypass conditions
  (`f_N→1`, DIN-uptake suppression) vs `water-quality.f90:691-694,
  1505,1579`; low-DO clock + threshold + `am_low_do` switch and (if
  D-H22-DO3=A/B) the `DO3` respiration zeroing vs
  `water-quality.f90:298-305,700-702`.
- **Option-2 N-conservation:** closed-system total-N closes to
  rtol 1e-9 with N-fix active (the S4-5 harness, extended).
- **Dry/rewet:** a dry→wet transition test asserts the low-DO
  accumulator resets and a wet cell is unaffected (the
  `test_dry_cell_robustness` contract).
- Full v3 suite green on the integrated base.

One H2-2 commit after the gate (explicit per-commit + per-push
approval; no AI mention).
