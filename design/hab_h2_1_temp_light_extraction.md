# H2-1 — Temperature + Light: Extraction, Reconciliation & Decision Log

**Phase:** H2-1 (HAB temperature + light kinetics). **Branch:**
`hab/step2` (integrated Steps-1+3+4 base, `7670fdf`, full v3 suite
728 green). **Date:** 2026-05-18. **Parent:** the Step-2 spec
(`0e3f656`) + H2-0 locked decisions (`2a24910`). Documentation only;
implementation follows the locked decisions here.

Scope: (1) Thornton–Lessem temperature response (D-HAB-T); (2)
photo-inhibition; (3) buoyant-cyanobacteria surface-light sub-model
(Q1 (a)). Every mechanism per-group, default-off ⇒ the all-default
trajectory is byte-for-byte the integrated base (the inherited
bit-identical structural gate).

---

## 1. Current ClearWater algae kinetics (the wiring surface)

`processes/floating_algae.py` (and the benthic mirror): per-group
growth/death/respiration apply the temperature dependence by folding it
into the rate constant via `arrhenius_correction(T, k20, theta)` =
`k20·theta^(T−20)` (`rate_growth:919`, `rate_death:1011`,
`rate_respiration:1022`). Light limitation is a per-group option ladder
in `limit_light` (`:1095`): **1 = Half-Saturation (`_rr1`),
2 = Smith (`_rr2`), 3 = Steele (`_rr3`)**. Step-4 extra limiters
(`f_Si`, `f_CO2`) were folded via `_fold_extra_limiters` — a per-group
option, neutralized to 1.0 when off ⇒ bit-identical. **That gated,
neutral-when-off, per-group-`xr.where`-select pattern is the exact
template H2-1 follows.**

---

## 2. W2 source grounding (verbatim, from the W2_v2026.02 audit)

### 2.1 Thornton–Lessem temperature response

`w2modules.F90:375-384`:
```
FR(TT,TT1,TT2,SK1,SK2) = SK1*EXP(LOG(SK2*(1-SK1)/(SK1*(1-SK2)))/(TT2-TT1)*(TT-TT1))
FF(TT,TT3,TT4,SK3,SK4) = SK4*EXP(LOG(SK3*(1-SK4)/(SK4*(1-SK3)))/(TT4-TT3)*(TT4-TT))
```
`water-quality.f90:241-245`:
```
LAM1 = FR(T, AT1, AT2, AK1, AK2);  LAM2 = FF(T, AT3, AT4, AK3, AK4)
ATRMR = LAM1/(1+LAM1−AK1);  ATRMF = LAM2/(1+LAM2−AK4);  ATRM = ATRMR·ATRMF
```
Growth uses `ATRM·AG·LIMIT`; mortality uses the **double-limb**
`(ATRMR + 1 − ATRMF)·AM` (`water-quality.f90:701`, rises at both the
cold and lethal-hot ends); respiration `ATRM·AR·DO3` (the `DO3`
anoxia gate is **H2-2 scope**, not H2-1 — H2-1 respiration uses
`ATRM·krp_20`).

### 2.2 Steele photo-inhibiting light — **already implemented in v3**

W2 `water-quality.f90:676-689`:
`ALLIM = 2.718282·(e^{−LAM2} − e^{−LAM1})/(γ·H)`, `LAM1 = I_surf/ASAT`,
`LAM2 = LAM1·e^{−γH}`.

**Reconciliation finding (material):** v3 `limit_light` option 3
(`_rr3`, `floating_algae.py:1168-1184`) is
`(2.718/(λ·depth))·(e^{−(I_s/KL)·e^{−λ·depth}} − e^{−I_s/KL})` — this
**is W2's Steele `ALLIM`**, with `KL ≡ ASAT`, `λ ≡ γ`. So the
W2-grounded Steele photo-inhibiting light model the spec asked for is
**already shipped in Step-1 as `light_limitation_option=3`**, fully
per-group and validated. Two consequences:

- The reserved `photoinhibit_option` (0=off / 1=Steele / 2=Platt-Jassby)
  is **redundant in its "1=Steele" leg** with the existing
  `light_limitation_option=3`. Adding a parallel selector that
  re-derives Steele would give two ways to express the same model —
  confusing, redundant, and a maintenance hazard. (Surfaced as
  **D-H21-PI** below; not silently implemented.)
- The only genuine photo-inhibition **gap** is **Platt–Jassby**
  (reserved `photoinhibit_option=2`), which is not in the Half-Sat /
  Smith / Steele ladder. Platt & Jassby (1976) / Platt et al. (1980):
  `f_L = (1 − e^{−α I}) · e^{−β I}` (depth-integrate over the
  Beer–Lambert profile, consistent with the other ladder entries).

**Minor fidelity finding (flag, not an auto-change).** v3 Steele uses
the truncated constant `2.718`; W2 uses `2.718282` (= e). v3's Steele
is therefore ~0.01 % off W2 and off the mathematically exact `e`. This
is a **pre-existing** Step-1 value, not introduced here. Tightening it
to `np.e` would change the existing `light_limitation_option=3`
trajectory (NOT bit-identical) — so it is **flagged for author
decision (D-H21-E)**, not changed under the H2-1 default-off contract.

### 2.3 Surface-light sub-model (Q1 (a))

No W2 analogue for (a) (W2's vertical machinery is the *excluded* (b)
migration). Literature/analytical: a buoyant group occupying the top
fraction `f_surf` of the depth experiences the light factor integrated
over `[0, f_surf·H]` only. Every v3 light model (`_rr1/_rr2/_rr3`)
already integrates the Beer–Lambert profile over `[0, depth]`; the
sub-model substitutes `depth → f_surf·depth` **inside the chosen
light model** for groups with the option on. `f_surf = 1` ⇒ identical
to the full-depth factor (exact bit-identical reduction → the natural
default-off semantics).

---

## 3. v3 wiring plan (gated; bit-identical at default)

### 3.1 D-HAB-T — Thornton–Lessem (LOCKED H2-0)

Per-group `t_response_option`: **0 = legacy (default) → the existing
`arrhenius_correction` path is byte-unchanged → bit-identical**;
1 = Thornton–Lessem. Re-map the reserved `t_opt/kt1/kt2` slots to
`at1,at2,at3,at4` (°C) and `ak1,ak2,ak3,ak4` (0–1). New helper
`_t_response_factor(T)` returns `(ATRM, ATRMR, ATRMF)` via the verbatim
`FR/FF` (§2.1). In `rate_growth`/`rate_death`/`rate_respiration`,
select per group with `xr.where(t_response_option == 0, <existing
arrhenius path>, <Thornton–Lessem path>)` — the scalar-default branch
is the untouched existing code (the `_fold_extra_limiters` /
`growth_rate_option` per-group precedent). Growth: `ATRM·mu_max_20·…`;
death: `(ATRMR+1−ATRMF)·kdp_20·algae`; respiration: `ATRM·krp_20·algae`.
Both `floating_algae.py` and `benthic_algae.py`.

### 3.2 Photo-inhibition — pending D-H21-PI (§4)

### 3.3 Surface-light (Q1 (a)) — LOCKED

Per-group `surface_light_option` (0 default = off, bit-identical),
`f_surf` (0–1, default 1.0). Gated by the reserved `is_buoyant`
(floating only — `benthic_algae.py` has no `is_buoyant`; the sub-model
is N/A for attached mats and is **not** added there). When
(`is_buoyant` and `surface_light_option==1`) for a group, pass
`f_surf·depth` to that group's `limit_light` instead of `depth`.
`f_surf=1` or option 0 ⇒ identical to current ⇒ bit-identical.

---

## 4. Decision log

| ID | Decision | Status |
|---|---|---|
| D-HAB-T | Thornton–Lessem 4-coeff, `t_response_option`, re-map t_opt/kt1/kt2 → at1..4/ak1..4 | **LOCKED (H2-0)** |
| D-HAB-BUOY | Surface-light (a) only, default off; (b) excluded | **LOCKED (Q1)** |
| **D-H21-PI** | **Photo-inhibition, given Steele already exists as `light_limitation_option=3`** | **OPEN — surface to author** |
| **D-H21-E** | v3 Steele uses `2.718` vs W2/exact `e` (2.718282); ~0.01 % off, pre-existing, non-bit-identical to change | **OPEN — surface to author** |

**D-H21-PI options:** (A) **Do not add `photoinhibit_option`; add
Platt–Jassby as `light_limitation_option=4`** — extends the existing
ladder, no redundancy, the only real gap; the reserved
`photoinhibit_option` is documented as superseded by
`light_limitation_option` (Steele=3, Platt-Jassby=4). (B) Wire the
reserved `photoinhibit_option` as a separate selector that *delegates*
1→ the existing Steele path and adds 2 = Platt-Jassby (keeps the
reserved hook name; some redundancy/indirection). (C) Steele already
covers it — add nothing; mark Platt-Jassby out of scope.
**Recommendation: (A)** — non-redundant, extends the proven ladder,
keeps one light-model selector, delivers the only missing model.

**D-H21-E options:** (1) Leave `2.718` (pre-existing; H2-1 changes
nothing here; bit-identical preserved). (2) Tighten to `np.e` as a
documented, reviewed accuracy fix (a deliberate, non-bit-identical
trajectory change for `light_limitation_option=3` — its own
reviewed/re-baselined change, *not* folded silently into H2-1).
**Recommendation: (1)** for H2-1 (keep the default-off bit-identical
contract); (2) is a separate, optional, author-reviewed fidelity fix.

---

## 5. V&V plan

- **Bit-identical default gate:** all H2-1 options at default ⇒
  byte-for-byte the integrated base (the structural gate, run first).
- **Tier-5 W2 equation-parity (rtol 1e-12):** `_t_response_factor`
  vs the verbatim `FR/FF`/`ATRMR/ATRMF/ATRM` (§2.1); the
  double-limb mortality `(ATRMR+1−ATRMF)`. Steele (option 3) parity
  vs W2 `ALLIM` is **already covered** by the existing Step-1 light
  tests (note the `2.718` vs `2.718282` constant per D-H21-E).
  Platt–Jassby (if D-H21-PI=A): analytical vs the closed form.
- **Surface-light:** analytical — `f_surf=1` reduces exactly to the
  full-depth factor (assert byte-identical); `0<f_surf<1` vs the
  sub-layer-integrated closed form.
- Full v3 suite green on the integrated base.

One H2-1 commit after the gate (explicit per-commit + per-push
approval; no AI mention).
