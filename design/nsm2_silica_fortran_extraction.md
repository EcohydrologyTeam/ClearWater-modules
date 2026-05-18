# NSM2 Silica — authoritative Fortran extraction + decision log (S4-2)

Authoritative transcription of the NSM2 Fortran silica cycle for v3
Step-4 phase **S4-2 (Silica)**. Constants are verbatim from
`/Users/todd/GitHub/ecohydrology/HEC-RAS-WQ/NSMIISource files/`
(`modSilica.f90`, `modAlgae.f90`, `modGlobalParam.f90`). This is the
V&V baseline; nothing here is invented. Same role/discipline as
`nsm2_multipool_om_fortran_extraction.md` (S4-1).

## 1. State variables

| Fortran | v3 (plan §4.D) | Units | Meaning |
|---|---|---|---|
| `DSi` | `DSi` | mg-Si/L | dissolved available silica |
| `BSi` | `PBSi` | mg-Si/L | particulate biogenic silica (opal) |

`dDSidt`, `dBSidt` are the per-day rates (Forward Euler, like all v3
processes).

## 2. Constants (verbatim)

**`modSilica.f90` `InitializeSilica` (lines 46–62):**

| Const | Value | θ | Units | Source | Meaning |
|---|---|---|---|---|---|
| `kbsi` | rc20 = 0.03 | 1.07 | 1/d | modSilica:50 | BSi dissolution rate |
| `rsi` | rc20 = 0.0 | 1.074 | g-Si/m²/d | modSilica:55 | benthic Si release (zero default; `use_SedFlux`-gated, the de-facto gate — same pattern as `rnh4_20`/`rpo4_20`) |
| `Fbsi` | 0.9 | — | — | modSilica:60 | fraction of algal-mortality Si → BSi (1−Fbsi = 0.1 → DSi) |

**`modGlobalParam.f90` (defaults at lines 95/99/103):**

| Const | Value | Units | Source | Meaning |
|---|---|---|---|---|
| `vbsi` | 0.01 | m/d | modGlobalParam:95 | PBSi settling velocity |
| `KsSi` | 50000.0 | mg-Si/L | modGlobalParam:99 | half-saturation for **BSi dissolution** Monod `BSi/(KsSi+BSi)` |
| `Sis` | 40.0 | mg-Si/L | modGlobalParam:103 | saturated silica concentration (the `Sis−DSi` deficit driver) |

**`modAlgae.f90` (per-group, `nAp` floating groups):**

| Const | Value | Units | Source | Meaning |
|---|---|---|---|---|
| `rsia(i,r)` | `AWsi(i,r)/AWa(i,r)` (0 if AWa≤0 or `use_Si`=false); fallback 18/1000=0.018 | mg-Si/µg-Chla | modAlgae:200,255 | Si:Chl-a stoichiometry per group (mirrors `rca=AWc/AWa`) |
| `KsSip(i,r)` | 0.03 | mg-Si/L | modAlgae:208 | **algae Si-growth** half-saturation (Monod denominator in `FSi`) |
| `Si_limitation_option(i,r)` | 1 | — | modAlgae:213 | 1 = Si-unlimited (`FSi=1`); 2 = Monod |

## 3. Kinetics (verbatim, `modSilica.f90` `SilicaKinetics`)

Floating algae only (`do i = 1, nAp`; uses floating `AlgalDeath`,
`AlgalGrowth`, `AlgalRespiration`). **No benthic-algae Si in NSM2
Fortran.**

```
Algae_BSi   = Σ_i AlgalDeath(i)        · rsia(i,r) · Fbsi(r)
BSi_DSi     = (KsSi+BSi ≤ 0) ? 0 : kbsi_tc · BSi/(KsSi(r)+BSi) · (Sis(r) − DSi)   ! reversible
BSi_Settling= vbsi(r)/depth · BSi
dBSidt      = Algae_BSi − BSi_DSi − BSi_Settling

Algae_DSi   = Σ_i AlgalDeath(i)        · rsia(i,r) · (1 − Fbsi(r))
DSi_AlgalUptake      = Σ_i AlgalGrowth(i)      · rsia(i,r)
DSi_AlgalRespiration = Σ_i AlgalRespiration(i) · rsia(i,r)
DSifromBed  = use_SedFlux ? JDSi/depth : rsi_tc/depth
dDSidt      = Algae_DSi + BSi_DSi − DSi_AlgalUptake + DSi_AlgalRespiration + DSifromBed
```

`kbsi_tc = kbsi%rc20·kbsi%theta^(T−20)`; `rsi_tc` likewise. Note
`BSi_DSi` is **reversible**: when `DSi > Sis` the term is negative
(DSi re-precipitates to BSi). With `KsSi=50000` and typical
`BSi≪50000`, the Monod factor `BSi/(KsSi+BSi) ≈ BSi/50000` → the
dissolution is effectively `kbsi_tc·BSi²/50000·(Sis−DSi)`-ish (small,
quasi-second-order in BSi). Faithful replication; W2 `ASI`/`AHSSI` is
the Tier-6 cross-check.

## 4. Si growth limitation (`modAlgae.f90` `AlgaeNutrientLimitation`)

```
if (use_Si):
  Si_limitation_option(i,r)==1 → FSi(i)=1.0
  Si_limitation_option(i,r)==2 → FSi(i)= (DSi+KsSip ≤0)?0: DSi/(DSi+KsSip(i,r)); cap 1.0
Algal growth combination (modAlgae AlgaeKinetics):
  use_Si  → mu(i)=mu_max·FT·min(FN,FP,FSi)·FL          ! Liebig: Si in the min()
  ¬use_Si → mu(i)=mu_max·FT·min(FN,FP)·FL
```

NSM2 Fortran combines nutrient limiters by **Liebig `min()`** only.
v3 Step-1 `floating_algae.rate_growth` has three user-selectable
`growth_rate_option`s (1 multiplicative, 2 limiting-nutrient, 3
harmonic). How `FSi` enters each is **decision D-Si-1**.

## 5. v3 reserved Step-1 hooks (already shipped, inert)

`parameters/algae.py:81-83` / `parameters/balgae.py:66-68`
(GROUP_DEFAULTS, "Reserved per-group hooks"):

```
'si_limitation_option': 1,   # 1=unlimited (Step-4 enables 2=Monod)
'KsSi':                 0.03, # mg-Si/L; ignored when si_limitation_option=1
'AWsi':                 0.0,  # (algae) mg-Si per stoich unit; ignored when option=1
'BWsi':                 0.0,  # (balgae) "
```

**Naming reality:** the reserved per-group `KsSi`=0.03 matches Fortran
`KsSip` (algae Si-growth), **not** Fortran `modGlobalParam KsSi`=50000
(BSi dissolution). The two are different constants — **decision
D-Si-2**.

## 6. Backward-compat / bit-identical contract

Default per-group `si_limitation_option=1` → `FSi=1.0` → growth term
byte-unchanged. Default `AWsi=0.0` → `rsia=0` → all Algae↔Si couplings
zero. A global `use_silica` flag (mirroring `multipool_om`) default
False → no `Silica` process, no `DSi`/`PBSi` state. ⇒ with the
defaults the silica path is fully inert and the coupled demo stays
**bit-identical to 6c10f36** (the S4-1 `multipool_om=false` analog,
the Tier-2 structural gate). `si_limitation_option=1 reproduces Step-1
exactly` (plan §S4-2 deliverable).

## 7. Decision log — LOCKED 2026-05-17 (Todd)

Same discipline as S4-1 D1–D10.

- **D-Si-1 (growth-limitation composition) — LOCKED: symmetric with
  N/P.** When a group's `si_limitation_option=2`, `FSi` enters that
  group's *active* `growth_rate_option` formula exactly parallel to
  `FN`/`FP`: option 1 multiplicative → `×FSi`; option 2
  limiting-nutrient → `min(FN,FP,FSi)`; option 3 harmonic → 3-term
  `3/(1/FN+1/FP+1/FSi)`. When `si_limitation_option=1` the existing
  2-way formula runs **verbatim** (no `FSi`/`×1`/extra harmonic term)
  → bit-identical. The option-2 (`min`) branch is exactly
  Fortran-faithful (NSM2 only ever does `min`); options 1 & 3 with
  Si are **documented v3 generalizations** consistent with how v3
  already treats N/P across the three options.
- **D-Si-2 (`KsSi` naming) — LOCKED: new param `KsSi_diss`.**
  Per-group reserved `KsSi`(0.03) stays = algae Si-growth half-sat
  (≡ Fortran `KsSip`; Step-1 reserved-hook contract honored). New
  Silica-process scalar parameter **`KsSi_diss` = 50000.0**
  (≡ Fortran `modGlobalParam KsSi`) for the BSi-dissolution Monod
  denominator. No reserved-contract break.
- **D-Si-3 (benthic-algae Si) — LOCKED: include benthic Si now —
  documented v3 extension BEYOND NSM2 Fortran.** Benthic algae
  contribute to `Algae_BSi`/`Algae_DSi`/`DSi_AlgalUptake`/
  `DSi_AlgalRespiration` via `rsib = BWsi/BWd` and the benthic
  `Fb/depth` unit conversion (mirrors carbon/nitrogen benthic
  couplings); BenthicAlgae `rate_growth` gets the same `FSi`
  treatment (per-group balgae `si_limitation_option`/`KsSi` hooks).
  **Tier-5 Fortran-parity carve-out** (analogous to S4-1 D2): the
  Fortran-parity oracle is asserted with benthic algae **off** (or
  `BWsi=0`) where v3 == NSM2 exactly; the benthic-Si contribution is
  a separately-tested documented divergence. Inert at the defaults
  (`BWsi=0`, `si_limitation_option=1`, `use_silica=false`).
- **D-Si-4 (state name) — LOCKED `PBSi`** (Fortran `BSi` ↔ v3
  `PBSi`); `DSi` unchanged.
- **D-Si-5 (reversible dissolution, `KsSi_diss`=50000, `Sis`=40) —
  LOCKED: replicate-faithful** verbatim NSM2; W2 `ASI`/`AHSSI` is the
  Tier-6 cross-check; reversibility (`DSi>Sis` → re-precipitation)
  preserved.
- **D-Si-6 (gating) — LOCKED:** global **`use_silica`** flag in
  `global_parameters.py` default **False** (mirrors `multipool_om`),
  plus per-group `si_limitation_option`. Defaults
  (`use_silica=false`, `si_limitation_option=1`, `AWsi=BWsi=0`) →
  silica path fully inert → coupled demo **bit-identical to
  6c10f36** (Tier-2 structural gate; the S4-1 `multipool_om=false`
  analog).
