# S4-2.5b — Weiss Henry's-Law Salinity (Salting-Out) Coefficients for N₂ and CO₂

**Status:** Research / sourced reference memo. Read-only; no source code modified.
**Date:** 2026-05-18.
**Scope:** Verified salinity-dependence (salting-out) coefficients for the
CO₂ and N₂ Henry's-law / solubility relations, plus how the canonical
models (CE-QUAL-W2, QUAL2Kw, WASP) treat gas Henry–salinity, and the
exact constants ClearWater should adopt for S4-2.5b so that the S=0
limit stays **bit-identical** to the terminal Phase-0 baseline.

**Bottom line up front.**

- The S=0 reduction is *already correct* in v3 (`carbon.py:henrys_k_co2`
  and `n2.py:khn2_tc` are pure-water/T-only; both stay byte-identical
  when the salting-out factor is forced to `Ks = 1` at S=0).
- **CO₂ — fully traceable.** Adopt Weiss (1974) salinity terms
  `B1 = 0.023517`, `B2 = -0.023656`, `B3 = 0.0047036`
  (with `T/100` scaling, T in K, S in PSU/‰). Multiplicative
  salting-out factor `Ks(T,S) = exp(S·[B1 + B2(T/100) + B3(T/100)²])`,
  exactly 1 at S=0. Multiple independent corroborations (PyCO2SYS /
  CO2SYS lineage; Zeebe & Wolf-Gladrow 2001; Garcia & Gordon 1992 for
  the functional form).
- **N₂ — equation form fully traceable; Weiss-1970's *own* numeric
  salinity coefficients are NOT cleanly extractable from any
  open-access reproduction.** Every modern code base
  (TEOS-10 GSW, `gas_toolbox`, `marelac`) has *superseded* Weiss (1970)
  with **Hamme & Emerson (2004)**, which is the current oceanographic
  best practice and is traceable to every digit with a published
  check value. **Recommendation: cite the Weiss (1970) functional
  form but adopt the Hamme & Emerson (2004) coefficients** as the
  authoritative, fully traceable N₂ salting-out source, and flag the
  substitution explicitly. (Details and the exact constants in §2 and §4.)
- **W2 and QUAL2Kw both use a pure-water (freshwater-only) CO₂ Henry
  constant with no salinity term.** Salinity in W2 enters only the
  *carbonate equilibrium constants* (K1/K2/Kw via ionic strength /
  TDS), never the CO₂ gas Henry constant. Neither model has an N₂
  gas-Henry path at all. So the salinity dependence here is a
  **documented canonical extension** beyond all three engineering
  models *and* beyond NSM2 (which also lacks it) — a Tier-6
  cross-check item, not an NSM2-faithful reproduction.

---

## 1. Weiss (1974) — CO₂ solubility

### 1.1 Primary citation

> Weiss, R.F., 1974. *Carbon dioxide in water and seawater: the
> solubility of a non-ideal gas.* Marine Chemistry **2**(3), 203–215.
> doi:10.1016/0304-4203(74)90015-2.

### 1.2 Published functional form

Weiss (1974) Eq. (12)/(13) fits the CO₂ solubility coefficient `K0`
(the Henry-type solubility, [CO₂*] = K0 · *f*CO₂) to an integrated
van't Hoff (temperature) form plus a Setschenow (salinity) term:

```
ln K0 = A1 + A2·(100/T) + A3·ln(T/100) + S·[ B1 + B2·(T/100) + B3·(T/100)² ]
```

- `T` = absolute temperature in **kelvin** (`T = t_°C + 273.15`).
- The temperature is scaled as `T/100` (and `100/T`) — i.e. the
  dimensionless group `τ = T/100 K`. **Every digit of every constant
  below is tied to that exact scaling**; do not substitute an
  un-scaled T.
- `S` = salinity in PSU (practical salinity ≈ ‰); the salinity term is
  *additive in `ln K0`*, hence *multiplicative in `K0`*.

### 1.3 Coefficients (verbatim)

For `K0` in **mol kg⁻¹(seawater) atm⁻¹** (the form distributed in the
CO2SYS / PyCO2SYS lineage, traceable to Weiss 1974 Table):

| Coef. | Value          | Role                  |
|-------|----------------|-----------------------|
| A1    | **−60.2409**   | constant (T)          |
| A2    | **+93.4517**   | × (100/T)             |
| A3    | **+23.3585**   | × ln(T/100)           |
| B1    | **+0.023517**  | × S                   |
| B2    | **−0.023656**  | × S·(T/100)           |
| B3    | **+0.0047036** | × S·(T/100)²          |

Source — verbatim function `kCO2_W74` in PyCO2SYS
(`PyCO2SYS/equilibria/p1atm.py`, the maintained CO2SYS-for-Python
implementation; in-code comment cites *"Weiss, R. F., Marine Chemistry
2:203-215, 1974. This is in mol/kg-SW/atm."*):

```python
TempK100 = TempK / 100
lnK0 = (-60.2409
        + 93.4517 / TempK100
        + 23.3585 * np.log(TempK100)
        + Sal * (0.023517 - 0.023656 * TempK100 + 0.0047036 * TempK100**2))
return np.exp(lnK0)
```

This is the same coefficient set quoted in the standard climate /
ocean-carbon literature, e.g. `ln K0 = −60.2409 + 93.4517·(100/T) +
23.3585·ln(T/100) + S·[0.023517 − 0.023656·(T/100) + 0.0047036·(T/100)²]`.

### 1.4 Corroborating sources (independent of CO2SYS)

- **Zeebe, R.E. & Wolf-Gladrow, D., 2001.** *CO₂ in Seawater:
  Equilibrium, Kinetics, Isotopes.* Elsevier Oceanography Series 65.
  Reproduces Weiss (1974) K0(T,S) with this exact A/B set; the
  Zeebe & Wolf-Gladrow *Encyclopedia of Paleoclimatology* article
  ("Carbon Dioxide, Dissolved (Ocean)") restates it identically.
- **Garcia, H.E. & Gordon, L.I., 1992.** *Oxygen solubility in
  seawater: better fitting equations.* Limnol. Oceanogr. 37(6),
  1307–1312. Confirms the **functional form** (Van't Hoff in T,
  Setschenow in S, the `100/T` / `ln(T/100)` / `(T/100)` / `S·(B1 +
  B2·T/100 + B3·(T/100)²)` template) is the Weiss (1970/1974) standard
  used across oceanographic gas-solubility work.
- **Dickson, A.G., Sabine, C.L., Christian, J.R. (Eds.), 2007.**
  *Guide to Best Practices for Ocean CO₂ Measurements*, PICES Special
  Publication 3 (SOP / best-practices guide). Uses the Weiss (1974) K0
  parameterization as the reference CO₂ solubility (mol kg⁻¹ atm⁻¹).

### 1.5 Variant parameterizations (and which one S4-2.5b needs)

- **Weiss (1974) K0 in mol kg⁻¹(SW) atm⁻¹** — the canonical form above.
- **Weiss (1974) K0 in mol L⁻¹ atm⁻¹** — same B-terms; the A1 constant
  differs by the seawater density factor (≈ `ln ρ_sw`). The
  **salinity-only ratio is identical** in either unit basis because
  the density conversion is (to the precision used) independent of the
  Setschenow term — see §1.6.
- **Weiss & Price (1980)** (Mar. Chem. 8, 347–359) gives a *fugacity*
  form `K0` (and the N₂O analogue). It is a refinement for the
  fugacity/activity treatment, **not** what S4-2.5b needs.
- v3's existing `carbon.py:henrys_k_co2` is the **v1 NSM1 empirical
  T-only** form `10^(2385.73/Tk + 0.0152642·Tk − 14.0184)` mol L⁻¹
  atm⁻¹ (Edmond & Gieskes 1970 / Harned-Davis pure-water lineage —
  *not* Weiss). It must be preserved exactly as the S=0 limit.

### 1.6 The S4-2.5b multiplicative salting-out factor (CO₂)

Because the salinity dependence is the *only* part that differs
between fresh and saline, and it enters `ln K0` linearly in S, the
salinity-only multiplicative factor is **unit-basis-independent and
exactly 1 at S=0**:

```
Ks_CO2(T,S) = K0(T,S) / K0(T,0)
            = exp( S · [ 0.023517 − 0.023656·(T/100) + 0.0047036·(T/100)² ] )
```

with `T` in K (`T/100` scaling). At S=0, `Ks_CO2 = exp(0) = 1`
**exactly** (IEEE-exact: `S·(…) == 0.0` ⇒ `exp(0.0) == 1.0`), so
multiplying v3's existing T-only `henrys_k_co2` by `Ks_CO2` is
**bit-identical** to the terminal Phase-0 baseline at the default
`salinity = 0`.

---

## 2. Weiss (1970) — N₂ solubility

### 2.1 Primary citation

> Weiss, R.F., 1970. *The solubility of nitrogen, oxygen and argon in
> water and seawater.* Deep-Sea Research **17**, 721–735.
> doi:10.1016/0011-7471(70)90037-9.

### 2.2 Published functional form

Weiss (1970) fits the gas solubility to the same integrated van't Hoff
+ Setschenow template (this is the *original* paper that established
the form Weiss 1974 reused for CO₂):

```
ln C* = A1 + A2·(100/T) + A3·ln(T/100) + A4·(T/100)
            + S·[ B1 + B2·(T/100) + B3·(T/100)² ]
```

- `T` in **kelvin**, `T/100` scaling; `S` in ‰/PSU.
- `C*` = equilibrium solubility (Weiss tabulates it in the Bunsen
  coefficient β, in mL(STP) L⁻¹, and in mL(STP) kg⁻¹; modern work uses
  µmol kg⁻¹).
- Note the **extra `A4·(T/100)` temperature term** relative to the CO₂
  (1974) form, and the **3-term Setschenow** salinity polynomial
  `B1 + B2·(T/100) + B3·(T/100)²`. The salinity term is additive in
  `ln C*`, hence multiplicative in `C*`.

The functional form is independently confirmed by:

- **IUPAC Solubility Data Series, Vol. 10** (*Nitrogen and Air*),
  critical evaluation by C.-T. A. Chen (1982): cites Weiss (1970)
  Deep-Sea Res. 17:721-35 and uses Eq. of the Weiss type
  `ln C = A' + B'/τ + C'·ln τ + D'·τ + E'·S + F'·S/τ`, τ = T/100 K
  (a *two-term* Setschenow refit of the Douglas + Murray data).
- **Battino, R., Rettich, T.R., Tominaga, T. (NIST JPCRD 13(2), 1984),
  "The Solubility of Nitrogen and Air in Liquids"**, Table 5:
  same Weiss-type Eq. (13) `ln C = A' + B'/τ + C'·ln τ + D'·τ + E'·S +
  F'·S/τ`. (Reproduces the Chen refit, not Weiss's own coefficients —
  see §2.4.)
- **Garcia & Gordon (1992)** — confirms the Weiss (1970) Van't
  Hoff/Setschenow template.

### 2.3 The traceability problem with Weiss (1970)'s *own* N₂ coefficients

Exhaustive search of open-access reproductions (PyCO2SYS, TEOS-10 GSW
`gsw_N2sol_SP_pt.m`, `dnicholson/gas_toolbox` `N2sol.m`, `marelac`,
`airsea`, IUPAC SDS-10, NIST JPCRD, Hamme & Emerson 2004) shows:

- **No open code base implements Weiss (1970)'s original N₂
  coefficients verbatim.** Every modern toolbox has *replaced* Weiss
  (1970) with **Hamme & Emerson (2004)** (a higher-precision refit in
  the Garcia & Gordon scaled-temperature form) — explicitly because
  Hamme & Emerson found Weiss (1970) was biased low by ≈ 0.9 % (fresh)
  to ≈ 1.1 % (seawater) for N₂.
- The IUPAC/NIST tables that *do* tabulate numbers are the **Chen
  (1982) two-term-Setschenow refit**, not Weiss (1970)'s own
  three-term `S·(B1 + B2·T/100 + B3·(T/100)²)` coefficients.
- The original Weiss (1970) Deep-Sea Research Table is paywalled
  (ScienceDirect / journal archive only) and not reproducible to every
  digit from any open source located. Citing un-verified digits would
  violate the project V&V discipline ("every digit must be traceable
  to a citation").

### 2.4 Authoritative, fully-traceable N₂ salting-out source — Hamme & Emerson (2004)

> Hamme, R.C. & Emerson, S.R., 2004. *The solubility of neon, nitrogen
> and argon in distilled water and seawater.* Deep-Sea Research I
> **51**(11), 1517–1528. doi:10.1016/j.dsr.2004.06.009.

This is the current oceanographic best practice for N₂ solubility (it
is what TEOS-10 GSW, `gas_toolbox`, and `marelac` actually use). Form
(García-Gordon scaled temperature):

```
ln C = A0 + A1·Ts + A2·Ts² + A3·Ts³ + S·( B0 + B1·Ts + B2·Ts² )
where  Ts = ln[ (298.15 − t_°C) / (273.15 + t_°C) ]
```

N₂ coefficients (C in **µmol kg⁻¹**), verbatim from Hamme & Emerson
(2004) Table 4 (cross-checked against TEOS-10 `gsw_N2sol_SP_pt.m` and
`gas_toolbox/N2sol.m`, which agree to every digit):

| Coef. | N₂ value (µmol kg⁻¹)     |
|-------|--------------------------|
| A0    | **6.42931**              |
| A1    | **2.92704**              |
| A2    | **4.32531**              |
| A3    | **4.69149**              |
| B0    | **−7.44129 × 10⁻³**      |
| B1    | **−8.02566 × 10⁻³**      |
| B2    | **−1.46775 × 10⁻²**      |

**Published check value (Hamme & Emerson 2004, Table 4):**
N₂ solubility = **500.885 µmol kg⁻¹** at **t = 10 °C, S = 35 (PSS)**
(air-saturated, total pressure 1 atm incl. water vapor). This is the
Tier-6 anchor for the N₂ path.

### 2.5 The S4-2.5b multiplicative salting-out factor (N₂)

The salinity-only multiplicative factor is the ratio at fixed T,
**exactly 1 at S=0** (Setschenow is linear in S inside the exponent):

```
Ks_N2(T,S) = C(T,S) / C(T,0)
           = exp( S · [ B0 + B1·Ts + B2·Ts² ] )       (Hamme & Emerson 2004 form)
where  Ts = ln[ (298.15 − t_°C) / (273.15 + t_°C) ]
       B0 = -7.44129e-3,  B1 = -8.02566e-3,  B2 = -1.46775e-2
```

At S=0, `Ks_N2 = exp(0) = 1` exactly. Multiplying v3's existing
`n2.py:khn2_tc` (Van't Hoff, T-only) by `Ks_N2` is **bit-identical**
to the terminal Phase-0 baseline at the default `salinity = 0`.
(Equivalent Weiss-1970-form expression — for documentation only —
would be `exp(S·[B1 + B2·(T/100) + B3·(T/100)²])`; the
Hamme & Emerson form is the one with fully traceable digits.)

Magnitude (corrected 2026-05-18, computed from the Hamme & Emerson
2004 constants above and cross-checked against the published check
value): the N₂ salting-out at seawater salinity is **≈ −23 % at
S=35** — `Ks_N2(S=35, t=10 °C) = 0.76681`. This is comparable to
O₂/CO₂, not small. The H&E04 formula gives freshwater N₂ = 653.2 µmol
kg⁻¹ and seawater N₂ = 500.885 µmol kg⁻¹ at 10 °C (ratio 500.885 /
653.2 = 0.76681, internally consistent with the Setschenow factor).
(An earlier draft of this memo stated "≈ 8 %, β_sw/β_fresh ≈ 0.92";
that conflated the H&E04-vs-Weiss-1970 *parameterization* difference
[≈ −1.1 %] with the *salinity* effect, and the implied 543.7 µmol
kg⁻¹ freshwater value is not H&E04-consistent. The corrected value
≈ −23 % is the one the implementation and Tier-6 test use.)

---

## 3. How the canonical models handle gas Henry–salinity

### 3.1 CE-QUAL-W2 (local source: `/Users/todd/GitHub/CE-QUAL-W2-ERDC/CE-QUAL-W2-ERDC-dev/src/W2_v2026.02`)

**CO₂ gas Henry constant — pure-water only, NO salinity term.**

`water-quality.f90:1987`:

```fortran
KHCO2 = 12000. * 10**(2385.73 / (T2(KT, I) + 273.15) - 14.0184 &
        + 0.0152642 * (T2(KT, I) + 273.15))   ! KH CO2 in mg/l/atm as C  SW 8/16/2020
```

`water-quality.f90:1991`:

```fortran
CO2REAER(KT, I) = CO2EX * (PCO2 * KHCO2 - CO2(KT, I))
```

This is the **Edmond & Gieskes / Harned-Davis pure-water** CO₂ Henry
constant (same `2385.73`, `0.0152642`, `14.0184` constants, only the
`12000` mol→mg-C/L conversion differs) — **temperature-only, no
salinity, no Weiss**. It is the identical lineage as v3's current
`carbon.py:henrys_k_co2`.

**Where W2 *does* use salinity:** only in the carbonate equilibrium
constants via ionic strength / TDS, *not* the CO₂ gas Henry constant.
`water-quality.f90` (≈ lines 2880–3010):

```fortran
IF (FRESH_WATER(JW)) S2 = 2.5E-05 * TDS(K, I)
IF (SALT_WATER(JW))  S2 = 1.47E-3 + 1.9885E-2 * TDS(K, I) + 3.8E-5 * TDS(K, I)**2   ! ionic strength
KW = 10.0**(-283.971 - 0.05069842*T1K + 13323.0/T1K + 102.24447*LOG10(T1K) - 1119669.0/(T1K*T1K)) / OH
K1 = 10.0**(-356.3094 - 0.06091964*T1K + 21834.37/T1K + 126.8339*LOG10(T1K) - 1684915/(T1K*T1K)) * H2CO3T/HCO3T
K2 = 10.0**(-107.8871 - 0.03252849*T1K + 5151.79/T1K + 38.92561*LOG10(T1K) - 563713.9/(T1K*T1K)) * HCO3T/CO3T
```

i.e. salinity → ionic strength → activity coefficients on K1/K2/Kw
(the S4-3 carbonate path), **never** the gas-phase CO₂ Henry constant.

**N₂:** W2 has no dissolved-N₂ gas-Henry path. The only `Henry`
symbols for CO₂/CH₄/H₂S/NH₃ are in the CEMA **sediment-diagenesis
bubble** module (`Diagenesis Bubbles Code 01.f90`,
`Diagenesis Input 02.f90:377-380`: `HenryConst_CO2 = 29.0` etc.) — a
single fixed constant per gas, **no temperature or salinity
dependence**, and unrelated to the water-column gas exchange S4-2.5b
touches.

→ **W2 verdict: freshwater-only CO₂ gas Henry; salinity affects only
carbonate constants; no Weiss, no Setschenow on the gas Henry; no N₂
path.**

### 3.2 QUAL2Kw (local source: `/Users/todd/GitHub/ecohydrology/qual2kw-ver6/beta08a07_ivf/f90`)

**CO₂ gas Henry constant — pure-water only, NO salinity term.**

`phsolve.f90:312`:

```fortran
Kh = 10.0_dp ** -(-2385.73_dp / Ta - 0.0152642_dp * Ta + 14.0184_dp)
```

`classIntegral.f90:554` (and :1205, :1602):

```fortran
CO2sat = Kh * Rates%pco2    !CO2 saturation (moles/L)
```

Identical pure-water Edmond & Gieskes / Harned-Davis constants
(`2385.73`, `0.0152642`, `14.0184`) as W2 and as v3's current
`henrys_k_co2`. `ChemRates`/`phsolve.f90` compute K1/K2/Kw with
**no salinity/ionic-strength** correction at all (QUAL2Kw is a
freshwater river model — even the carbonate constants are pure-water,
unlike W2). The only `Henry` reference elsewhere is the **NH₃**
volatilization constant (`classIntegral.f90:3582` `HeNH3 = 0.0000136785
* 1.052**(Te-20)` atm·m³/mol — temperature only, no salinity).

→ **QUAL2Kw verdict: freshwater-only CO₂ gas Henry; no salinity
anywhere in the carbonate or gas system; no Weiss, no Setschenow;
no N₂ path.**

### 3.3 WASP (no local source — EPA documentation)

WASP8 (Ambrose & Wool; *WASP8 Multiple Algae / Advanced Eutrophication
/ Water Quality Analysis Simulation Program* technical guidance and
WASP8 documentation, U.S. EPA) treats reaeration for **O₂ (and the
DO/CBOD/nutrient eutrophication kinetics)**. WASP's gas exchange is an
O₂-centric reaeration formulation; **WASP does not carry an N₂
dissolved-gas state variable and does not apply a Weiss-type
salting-out correction to a CO₂/CH₄/N₂ gas-phase Henry constant**.
Where WASP represents salinity effects, it is through the **DO
saturation** (the standard APHA/Benson-Krause type chloride/salinity
term on O₂ saturation, the same family as v3 `dox.py`), not a
gas-Henry Setschenow on CO₂ or N₂. The inorganic-carbon / pH module in
WASP (when used) follows the alkalinity/DIC carbonate-equilibrium
approach with temperature-dependent constants comparable to the
W2/QUAL2Kw pure-water Henry lineage; salinity, when invoked, enters
the carbonate ionic-strength activity correction, not the CO₂ gas
solubility.

→ **WASP verdict: O₂-reaeration / DO-saturation centric; no
Weiss-type CO₂/N₂ gas-Henry salting-out; no N₂ gas path.**

### 3.4 Convention summary

| Model    | CO₂ gas Henry           | Salinity on CO₂ gas Henry | N₂ gas path | Setschenow form used |
|----------|-------------------------|---------------------------|-------------|----------------------|
| CE-QUAL-W2 | Edmond-Gieskes (pure water) | **none** (salinity → K1/K2/Kw only) | none | — |
| QUAL2Kw  | Edmond-Gieskes (pure water) | **none** (no salinity at all) | none | — |
| WASP     | carbonate-eq (pure water-class) | **none** (salinity → O₂ DOsat only) | none | — |
| **Oceanographic standard** | **Weiss (1974)** | **Weiss (1974) Setschenow** | **Weiss (1970) → Hamme & Emerson (2004)** | 3-term `S·(B1+B2·T/100+B3·(T/100)²)` |

The "standard oceanographic convention is Weiss" — and **none of the
three engineering models (W2, QUAL2Kw, WASP) implement it for the gas
Henry constant**; all are freshwater-only on the CO₂ gas Henry, and
none has an N₂ gas-Henry path. NSM2 Fortran likewise has no N₂/CO₂
salinity term. **S4-2.5b is therefore a documented canonical extension
beyond NSM2 *and* beyond W2/QUAL2Kw/WASP — a Tier-6 cross-check, not an
NSM2-Fortran-faithful reproduction.**

---

## 4. Recommendation for S4-2.5b

### 4.1 CO₂ — adopt Weiss (1974), primary-source-traceable

Keep v3's existing T-only `carbon.py:henrys_k_co2` (Edmond-Gieskes,
v1-NSM1-faithful, S=0 limit) **unchanged**, and multiply by the
Weiss (1974) salting-out factor:

```
Ks_CO2(T,S) = exp( S · [ B1 + B2·(T/100) + B3·(T/100)² ] )
   B1 = 0.023517
   B2 = -0.023656
   B3 = 0.0047036
   T in kelvin (= t_°C + 273.15), τ = T/100;  S in PSU/‰
   henrys_k_co2_saline(T,S) = henrys_k_co2(T) * Ks_CO2(T,S)
```

- **Primary citation:** Weiss, R.F. (1974), Mar. Chem. 2:203-215.
- **Corroboration to cite:** PyCO2SYS/CO2SYS source (verbatim);
  Zeebe & Wolf-Gladrow (2001); Garcia & Gordon (1992) for form.
- **S=0-exact / bit-identical:** `S·(…) == 0.0` ⇒ `exp(0.0) == 1.0`,
  so `henrys_k_co2_saline(T,0) == henrys_k_co2(T)` to the bit.
- **NSM2 status:** canonical extension (NSM2 Fortran has no CO₂ Henry
  salinity term) — **flag in code + spec as Tier-6 cross-check**.

### 4.2 N₂ — adopt Hamme & Emerson (2004), primary-source-traceable

Weiss (1970)'s *own* N₂ Setschenow coefficients are **not** recoverable
to every digit from any open-access source, and the modern
oceanographic standard has superseded them. The project V&V discipline
requires every coefficient to be traceable to a primary citation, so
the Weiss (1970) N₂ form is not usable here. Adopt Hamme & Emerson
(2004) instead, which is (a) the current best practice, (b)
verbatim-traceable to the published paper, and (c) cross-checked
across TEOS-10 GSW / `gas_toolbox` / `marelac`:

```
Ks_N2(T,S) = exp( S · [ B0 + B1·Ts + B2·Ts² ] )
   Ts = ln[ (298.15 − t_°C) / (273.15 + t_°C) ]
   B0 = -7.44129e-3
   B1 = -8.02566e-3
   B2 = -1.46775e-2
   S in PSU/‰
   khn2_tc_saline(T,S) = khn2_tc(T) * Ks_N2(T,S)
```

- **Functional-form citation:** Weiss, R.F. (1970), Deep-Sea Res.
  17:721-735 (the originator of the Van't Hoff + Setschenow template).
- **Coefficient citation (authoritative, traceable):** Hamme, R.C. &
  Emerson, S.R. (2004), Deep-Sea Res. I 51:1517-1528, Table 4
  (N₂, µmol kg⁻¹). Cross-checked vs TEOS-10 `gsw_N2sol_SP_pt.m`.
- **S=0-exact / bit-identical:** `S·(…) == 0.0` ⇒ `exp(0.0) == 1.0`,
  so `khn2_tc_saline(T,0) == khn2_tc(T)` to the bit.
- **NSM2 status:** canonical extension (NSM2 Fortran has no N₂ Henry
  salinity term, and Weiss-1970-vs-Hamme&Emerson is a documented
  substitution) — **flag prominently in code + spec; Tier-6
  cross-check**. Document the substitution rationale (Weiss 1970
  original digits not open-traceable; H&E04 is the modern standard,
  ≈ 1 % more accurate, used by all canonical oceanographic toolboxes).

### 4.3 Tier-6 reference values to validate against

| Quantity | Conditions | Reference value | Source |
|----------|------------|-----------------|--------|
| CO₂ salting-out ratio | S=35, t=25 °C | `Ks_CO2 = 0.833559` (≈ −16.6 % vs fresh) | computed from Weiss (1974) B-terms `exp(35·[0.023517 − 0.023656·τ + 0.0047036·τ²])`, τ=(25+273.15)/100 |
| CO₂ salting-out ratio | S=35, t=10 °C | `Ks_CO2 = 0.817583` (≈ −18.2 % vs fresh) | Weiss (1974) B-terms, τ=(10+273.15)/100 |
| N₂ solubility (full H&E04) | S=35, t=10 °C | **500.885 µmol kg⁻¹** (published *Check* value; impl. reproduces 500.8852) | Hamme & Emerson (2004) Table 4 |
| N₂ solubility (full H&E04) | S=0, t=10 °C | **653.21 µmol kg⁻¹** | Hamme & Emerson (2004) full formula |
| N₂ salting-out ratio | S=35, t=10 °C | `Ks_N2 = 0.766807` (≈ −23.3 % vs fresh; = 500.885/653.21) | Hamme & Emerson (2004) B-terms `exp(35·[B0+B1·Ts+B2·Ts²])`, Ts = ln[(298.15−10)/(273.15+10)] |
| N₂ salting-out ratio | S=35, t=25 °C | `Ks_N2 = 0.786797` | Hamme & Emerson (2004) B-terms |

**Correction note (2026-05-18):** an earlier draft of this table gave
`CO₂ ≈ 0.840/0.851` (loose) and `N₂ ≈ 0.921`, plus an N₂ S=0 value of
543.7 µmol kg⁻¹. The N₂ entries were wrong: 500.885/543.7 = 0.921 was
back-computed from a non-H&E04-consistent freshwater value. The H&E04
formula with the Table-4 constants used in the implementation gives
N₂(S=0, 10 °C) = 653.21 and reproduces the *published* 500.885 µmol
kg⁻¹ check value at S=35 to the digit (impl. = 500.8852), so the true
N₂ salting-out is `Ks_N2 = 0.766807` (≈ −23 %), comparable to CO₂/O₂.
The values in this table are the verified ones the Tier-6 test asserts.

(The Tier-6 test reproduces these `Ks` factors independently from the
constants to rtol 1e-12, validates the B-constants by reproducing the
H&E04 published 500.885 µmol kg⁻¹ check value, and asserts
`Ks(...,S=0) == 1.0` bit-exact and `*_saline(...,S=0)` byte-identical
to the unmodified T-only constant.)

### 4.4 Implementation guardrails (for the S4-2.5b coder)

1. **Do not modify** the existing T-only `henrys_k_co2` / `khn2_tc`
   bodies — add a *separate* saline wrapper that multiplies by `Ks`.
2. `salinity` input **defaults to 0.0** (freshwater). The S=0 path
   must remain byte-unchanged vs the terminal Phase-0 baseline
   (`exp(0.0)·X == X`).
3. Use `T/100` (kelvin) scaling for CO₂ and the
   `Ts = ln[(298.15−t)/(273.15+t)]` scaled temperature for N₂ —
   **exactly** as the cited sources; do not refactor the scaling.
4. Cite the **primary** source in the docstring (Weiss 1974 for CO₂;
   Weiss 1970 form + Hamme & Emerson 2004 coefficients for N₂) and
   flag both as **canonical extensions beyond NSM2 (Tier-6
   cross-check)**, mirroring the existing `dox.py` S4-2.5 salinity
   comment style.
5. Add Tier-6 regression tests against §4.3 reference values
   (tolerance: match the cited literature digits; assert
   `Ks(...,S=0) == 1.0` exactly).

---

## Appendix A — Sources consulted

Primary / corroborating literature:
- [Weiss 1974, CO₂ in water and seawater — ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/0304420374900152)
- [Weiss 1970, Solubility of N₂/O₂/Ar — ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/0011747170900379)
- [Hamme & Emerson 2004, Solubility of Ne/N₂/Ar (UVic full text)](https://web.uvic.ca/~rhamme/Hamme_gas_solubility.pdf)
- [Garcia & Gordon 1992, O₂ solubility better-fitting eqns (CalCOFI mirror)](https://calcofi.org/downloads/underway/2024/2411/ctd/docs/Misc/O2Sol.pdf)
- [Zeebe & Wolf-Gladrow, Carbon Dioxide Dissolved (Ocean) — SOEST Hawaii](https://www.soest.hawaii.edu/oceanography/faculty/zeebe_files/Publications/ZeebeWolfEnclp07.pdf)
- [IUPAC Solubility Data Series Vol. 10, Nitrogen and Air](https://iupac.github.io/SolubilityDataSeries/volumes/SDS-10.pdf)
- [NIST JPCRD 13(2) 1984, Solubility of Nitrogen and Air in Liquids](https://srd.nist.gov/jpcrdreprint/1.555713.pdf)
- [KBS-LTER dissolved-gas headspace calc (Weiss form ref)](https://lter.kbs.msu.edu/docs/linx/linx2/linx2_dissolved_gas_headspace_equilibration_calcs.pdf)

Verbatim code reproductions (coefficient sources):
- PyCO2SYS `PyCO2SYS/equilibria/p1atm.py` → `kCO2_W74` (Weiss 1974 CO₂ B-terms, verbatim).
- TEOS-10 GSW-Matlab `Toolbox/gsw_N2sol_SP_pt.m` and
  `dnicholson/gas_toolbox` `N2sol.m` (Hamme & Emerson 2004 N₂ coeffs,
  cross-checked).
- `marelac` (CRAN, cran/marelac GitHub mirror) `R/gas_solubility.R` —
  Weiss-form `bet = A1 + A2·100/K + A3·log(K/100) + A4·(K/100)² +
  S·(B1 + B2·K/100 + B3·(K/100)²)`; man page attributes N₂/O₂/Ar to
  Weiss (1970).

Local engineering-model source inspected:
- CE-QUAL-W2 `…/W2_v2026.02/water-quality.f90:1987,1991` (CO₂ `KHCO2`,
  pure water) and `…:~2880-3010` (salinity→ionic strength→K1/K2/Kw
  only); `Diagenesis Input 02.f90:377-380` (CEMA bubble fixed Henry
  consts, unrelated).
- QUAL2Kw `…/f90/phsolve.f90:312` (CO₂ `Kh`, pure water);
  `classIntegral.f90:554,1205,1602` (`CO2sat = Kh·pco2`);
  `classIntegral.f90:3582` (NH₃ Henry, T-only).

ClearWater v3 code cross-checked (S=0 limit to preserve):
- `src/clearwater_modules_v3/processes/carbon.py:137-149` (`henrys_k_co2`, T-only).
- `src/clearwater_modules_v3/processes/n2.py:83-91` (`khn2_tc`, Van't Hoff T-only).
- `src/clearwater_modules_v3/processes/dox.py:226-233` (existing S4-2.5
  Benson & Krause salinity pattern to mirror).
- `design/nsm2_salinity_foundation_extraction.md:§1.2–1.3` (S4-2.5b spec intent).
