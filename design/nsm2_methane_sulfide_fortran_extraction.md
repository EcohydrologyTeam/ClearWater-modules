# NSM2 Methane & Sulfide — authoritative Fortran extraction + decision log (S4-4)

Authoritative transcription of NSM2 Fortran `modMethaneSulfide.f90`
(verbatim) for v3 Step-4 phase **S4-4 (Methane + Sulfide)**. Constants
from `/Users/todd/GitHub/ecohydrology/HEC-RAS-WQ/NSMIISource
files/modMethaneSulfide.f90`. Plan §4.C/§4.E/§5/§7. Same discipline as
the S4-1/S4-2/S4-2.5/S4-3 extraction docs.

## 1. State variables (NSM2)

| Fortran | Units | Meaning |
|---|---|---|
| `CH4` | mg-O2/L (O2-equivalent) | dissolved methane, transported |
| `HxS` | mg-O2/L (O2-equivalent) | **total** reduced sulfide, transported |
| `H2S` | mg-O2/L | **derived** diagnostic: `H2S = fh2s · HxS` |

`rch4`/`rh2s` benthic-release units are `g-O2/m2/d` (Fortran lines
17,21) ⇒ NSM2 carries CH4/HxS in **O2-equivalent units** (the v3
CBOD convention), NOT mg-C / mg-S. dCH4dt, dHxSdt.

## 2. Constants (verbatim, `InitializeMethaneSulfide`)

| Const | rc20 | θ | Units | Meaning |
|---|---|---|---|---|
| `kch4` | 0.1 | 1.079 | 1/d | CH4 oxidation rate |
| `KsOch4` | 1.0 | — | mg-O2/L | O2 half-sat, CH4 oxidation |
| `rch4` | 0.0 | 1.079 | g-O2/m²/d | benthic CH4 release (zero default; `use_SedFlux`-gated — the rnh4/rpo4/rsi pattern) |
| `khs` | 25.0 | 1.05 | (see §3) | HS oxidation rate |
| `KsOhs` | 0.5 | — | mg-O2/L | O2 half-sat, HS oxidation |
| `rh2s` | 0.0 | 1.079 | g-O2/m²/d | benthic H2S release (zero default; `use_SedFlux`-gated) |

## 3. Kinetics (verbatim, `CH4Kinetics` / `HxSKinetics`)

```
CH4_Atm_Rearation = ka_tc · 1.188 · CH4                    ! degassing (C_sat≡0)
CH4_Oxidation     = DOX/(KsOch4 + DOX) · kch4_tc · CH4     ! DO-Monod, 1st-order
CH4fromBed        = use_SedFlux ? JCH4/depth : rch4_tc/depth
dCH4dt            = − CH4_Atm_Rearation − CH4_Oxidation + CH4fromBed

fh2s  (ComputeFH2S):
  use_Alk:  pH<5 → 1.0
            pH<7 → (−8.3813 pH³ + 135.898 pH² − 742.31 pH + 1461.46)/100
            pH≤9 → (−8.25406 pH³ + 213.821 pH² − 1852.79 pH + 5374.11)/100
            else → 0.0
  ¬use_Alk: fh2s = 0.5
H2S_Atm_Rearation = ka_tc · 0.984 · HxS · fh2s             ! only the H2S fraction degasses
HS_Oxidation      = DOX/(KsOhs + DOX) · khs_tc · HxS · (1 − fh2s)  ! the HS⁻ fraction oxidizes
H2SfromBed        = use_SedFlux ? JH2S/depth : rh2s_tc/depth
dHxSdt            = − H2S_Atm_Rearation − HS_Oxidation + H2SfromBed
H2S (derived)     = fh2s · HxS
```

Notes: degassing is first-order in concentration with **C_sat ≡ 0**
(atmospheric CH4/H2S negligible); `1.188` (CH4) / `0.984` (H2S) are
the NSM2 gas-transfer factors on the shared `ka_tc` (bake the
CH4/H2S-vs-O2 Schmidt scaling into a constant). `khs` is declared
`L/mg-O2/d` but the formula is first-order in `HxS` with the DO-Monod
(`khs_tc·(1−fh2s)·HxS`); replicate the formula verbatim. O2 sink from
oxidation is already O2-equivalent (CH4/HxS in mg-O2/L) ⇒ routes to
DOX directly; CH4 oxidation C→DIC = `CH4_Oxidation · 12/64`
(mg-C per mg-O2; CH4+2O2→CO2). No SO4 state; no in-situ anaerobic
LDOC→CH4 term.

## 4. v3 integration (Explore-confirmed)

No CH4/H2S scaffolding exists. Mirror the Silica (S4-2) gated-process
template: new `parameters/methane_sulfide.py`, new
`processes/methane_sulfide.py` (`use_SedFlux` NotImplementedError
guard), global flag, `build_nsm1_demo` thread + gated ICs (feature-off
→ no new trajectory variable → bit-identical to **9e3d157**).
Process order (§5): **after Carbon, before DOX** (O2 demand + DIC
source correctly sequenced). DOX consumes a cached O2-sink rate (the
`doc_dic_oxidation_rate·roc` / `nitrification_flux_rate·ron` pattern);
Carbon DIC gains the CH4-oxidation C term. fh2s pH is the lagged
S4-3-solver `pH` (registry, when `use_pH_solver`), else 0.5
(NSM2-faithful `¬use_Alk` fallback) — the f_CO2/f_Si lagged pattern.
Parameterized bed flux = the §4.E Step-3 swap interface (no
water-column change when Di Toro lands).

## 5. Decision log — LOCKED 2026-05-18 (Todd)

- **D-MS-1 — LOCKED: HxS state + H2S diagnostic** (NSM2-faithful).
  Transport `HxS` (total reduced sulfide, O2-equivalent); expose
  `H2S = fh2s·HxS` as a derived diagnostic. Only `(1−fh2s)·HxS`
  oxidizes and only `fh2s·HxS` degasses (load-bearing kinetics).
- **D-MS-2 — LOCKED: O2-equivalent mg-O2/L** (NSM2-faithful;
  CBOD-consistent). Oxidation term IS the O2 sink → routes to DOX
  directly (no extra stoich); CH4-oxidation DIC source =
  `CH4_Oxidation · 12/64` (mg-C per mg-O2; CH4+2O2→CO2).
- **D-MS-3 — LOCKED: replicate-NSM2 degassing verbatim.**
  `CH4_Atm = ka_tc·1.188·CH4`; `H2S_Atm = ka_tc·0.984·HxS·fh2s`;
  `C_sat ≡ 0`; `1.188`/`0.984` are the NSM2 gas-transfer factors on
  the shared `ka_tc`. Tier-5 V&V baseline (the plan's
  `k_gas·(C−C_sat)`+explicit-Schmidt generalization is NOT used).
- **D-MS-4 — LOCKED: SEPARATE `use_CH4` / `use_HxS` global flags**
  (NSM2-faithful; Todd chose two flags over the single combined
  one). Independent: CH4-only / HxS-only / both / neither. Each
  default **False**; the corresponding state var + kinetics are
  absent when its flag is off → bit-identical to `9e3d157` at the
  default. The MethaneSulfide process gates each constituent
  internally (NSM2 `if (use_CH4) … if (use_HxS) …`).
- **D-MS-5 — LOCKED: NSM2-faithful, neither.** No SO4 state; no
  in-situ anaerobic LDOC→CH4/H2S mineralization. CH4/HxS arise only
  from the parameterized bed flux + the water-column kinetics
  (rivers sulfate-replete; plan in-situ default-off). Both deferred
  as documented future options (Tier-5 exact).
- **D-MS-6 — LOCKED: lagged solver-pH, else fh2s=0.5.** `fh2s` uses
  the lagged S4-3 solver `pH` (registry, when `use_pH_solver` on),
  else the NSM2 `¬use_Alk` fallback `fh2s = 0.5`; the piecewise-cubic
  pH→fh2s (modMethaneSulfide:197-205) replicated verbatim. The
  f_CO2/f_Si/_co2_star lagged-coupling pattern.
