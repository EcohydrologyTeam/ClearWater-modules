# Salinity foundation (S4-2.5) — extraction + decision log

Dedicated salinity-readiness phase, sequenced **before** resuming S4-3
(Todd decision 2026-05-17). ClearWater is a first-class estuary tool
(Lake Pontchartrain live; ACTIONS project) — salinity is an **active
current** input, not the merged plan's "reserved future
reservoir-readiness hook." Salinity ≠ stratification: a scalar forcing
the per-cell kinetics consume for solubilities/equilibria; transport /
density / stratification remain the driver's job. Same
extraction+locked-decision discipline as S4-1/S4-2/S4-3.

## 1. Canonical formulas (verbatim / cited)

### 1.1 DOX O₂ saturation salinity term — **NSM2-Fortran-FAITHFUL**

`modDOX.f90:114-116` (verbatim):

```
correction = 0.017674 - (10.754 / TwaterK) + (2140.7 / (TwaterK**2))
O2sat      = O2sat * exp(-Salinity * correction)              ! TwaterK = TwaterC+273.15
```

Benson & Krause salinity term; identical form in CE-QUAL-W2 `SATO`
(`w2modules.F90`). v3 `dox.py:dox_sat_apha` currently **omits** this =
documented gold-standard deferral **NSM1-DOX-F1 / audit C6** (runtime
warns if salinity present). Retiring the deferral is **restoring NSM2
fidelity, NOT a divergence** — Tier-5 Fortran-parity becomes *exact*
once the term is added (the opposite of SCI-A1). `exp(-0·corr)=1`
exactly ⇒ **bit-identical at salinity=0**.

### 1.2 CO₂ Henry salinity term — **canonical extension (Weiss 1974)**

NSM2 Fortran `henrys_k_co2`-equivalent is T-only (no salinity); v3
`carbon.py:henrys_k_co2` likewise (v1 empirical, T-only). Weiss (1974)
solubility includes a salinity (salting-out) term. Adding it is a
**documented canonical extension beyond NSM2** (Tier-6 cross-check vs
Weiss / W2), **S=0-exact** to the current freshwater value (and to
NSM2, which has no salinity term here). Form: `ln K0 = … + S·(b1 +
b2·Tk/100 + b3·(Tk/100)²)` (Weiss 1974 Table; the v3 implementation
keeps the existing T-only `henrys_k_co2` as the S=0 limit and
multiplies the Weiss salting-out factor, =1 at S=0).

### 1.3 N₂ Henry salinity term — **canonical extension (Weiss 1970)**

v3 `n2.py:khn2_tc` is van't Hoff T-only. Weiss (1970) gives the N₂
salting-out. Same treatment as CO₂: canonical extension, S=0-exact,
Tier-6 cross-check. (Effect ~2–5% at estuarine S — smaller than O₂/CO₂
but real for TDG in brackish water.)

### 1.4 Salinity ↔ ionic strength (for S4-3 carbonate, D-A-3)

Standard relation `I = 19.92·S / (1000 − 1.005·S)` mol/L (S in PSU);
`I→0` as `S→0`. Provided as a utility now; consumed by the S4-3
carbonate apparent constants K1/K2/Kw(T,I) and CO₂ KH(T,I).

### 1.5 Specific conductance → practical salinity (input handling)

Canonical internal quantity = **practical salinity (PSU)**. If only
`specific_conductance` (µS/cm, 25 °C reference) is supplied, convert
via the USGS/Schemel (2001) practical-salinity relation (PSS-78 range;
freshwater→brackish polynomial below 0.1 PSU). PSU takes precedence
when both present.

## 2. v3 current state (audit 2026-05-17)

Strictly freshwater-only; no `salinity` input anywhere. Salinity-
sensitive: `dox.py:dox_sat_apha` (173-224; freshwater, warns 725-736),
`n2.py:khn2_tc` (83-91, T-only), `carbon.py:henrys_k_co2` (137-149,
T-only), `reaeration.py` (T-only Schmidt — **out of scope**, weak
effect, deferred). Not-yet-built consumers: S4-3 carbonate K1/K2/Kw +
NH₃ pKa (D-A-3 locked to activate I-correction), S4-4 CH₄/H₂S
solubility & degassing.

## 3. Decision log — LOCKED 2026-05-17 (Todd)

- **D-SAL-1 — sequencing: dedicated salinity-foundation phase
  (S4-2.5) FIRST**, before resuming S4-3. S4-3 then consumes the
  `salinity` input + the S→I utility; S4-4 builds on it.
- **D-SAL-2 — input form: both, configurable.** Canonical internal =
  practical salinity (PSU), a model-wide registry forcing like
  `water_temperature`/`depth`/`pressure_mb`. Accept
  `specific_conductance` (µS/cm) and convert when `salinity` absent;
  PSU precedence.
- **D-SAL-3 — faithfulness boundary:** DOX O₂sat salinity is
  NSM2-Fortran-faithful (verbatim §1.1; retires NSM1-DOX-F1/C6) —
  IMPLEMENTED. N₂ & CO₂ Henry-salinity (Weiss 1970/1974) are canonical
  extensions beyond the T-only NSM2/v3. The NSM2 Fortran carries no
  N₂/CO₂ salinity term, so the Weiss salting-out coefficients require
  an authoritative external reference; this sub-piece is **deferred to
  follow-up phase S4-2.5b** pending that source. The S=0 bit-identical
  gate and the DOX/foundation deliverables are unaffected (factor ≡ 1
  at S=0; N₂/CO₂ untouched until S4-2.5b).
- **D-SAL-4 — bit-identical contract:** every salinity correction is
  ×1 at S=0 (`exp(-0·…)=1`, salting-out factor 1). Default
  `salinity=0` ⇒ **bit-identical to 6c10f36** ⇒ **NO re-baseline**
  (contrast SCI-A1, which unconditionally re-baselines `alkalinity`).
  The S=0 path is the structural Tier-2 gate (same discipline as
  multipool_om=false / use_silica=false / I=0).
- **D-SAL-5 — scope fence:** reaeration Schmidt-number ionic-strength
  correction is OUT of S4-2.5 (weak; documented follow-up). No
  density / stratification logic (driver's job). Merged-plan §2.2
  framing revised here: salinity = active/current, not reserved.

## 4. Increment plan (gated; S4-1/S4-2 discipline)

1. **Foundation:** new global flag/param + `salinity` registry forcing
   in `default_initial_conditions`/`build_nsm1_demo` (default 0.0,
   both-configurable SC→PSU), + `utils` salinity→ionic-strength and
   SC→salinity helpers. Inert at S=0 → bit-identical.
2. **DOX O₂sat salinity** (NSM2-faithful §1.1): add the `exp(-S·corr)`
   factor to `dox_sat_apha`; remove the NSM1-DOX-F1/C6 deferral
   warning. S=0 byte-unchanged.
3. **N₂ & CO₂ Henry salinity** (Weiss 1970/1974, §1.2-1.3): multiply
   the existing T-only constants by the salting-out factor (=1 at
   S=0).
4. **Demo + tests:** S=0 bit-identical parity vs 6c10f36; Tier-5
   NSM2-Fortran parity for the DOX O₂sat salinity term (S>0, vs the
   verbatim modDOX formula); Tier-6 Weiss/W2 cross-check for N₂/CO₂;
   Tier-1 unaffected; both-configurable input test; coupled
   salinity>0 demo stability; full suite.
5. **Plan-doc §2.2 revision** (salinity active/current; salinity ≠
   stratification).

**Scope split (Todd 2026-05-17):** N₂/CO₂ Henry-salinity (incr-3) is
**deferred to follow-up phase S4-2.5b** (task #18), pending an
authoritative reference for the Weiss salting-out coefficients.
**S4-2.5 = foundation (incr-1) + NSM2-faithful DOX O₂sat salinity
(incr-2) + tests + this doc.**

**S4-2.5 gate (MET):** S=0 bit-identical vs `6c10f36` (ALL vars) +
Tier-5 DOX-O₂sat-salinity Fortran-parity (rtol 1e-12) + Tier-1
unaffected + brackish demo stable + full v3 suite (651 passed). ONE
S4-2.5 commit after the gate (explicit per-commit + per-push approval,
no Claude mention). Then S4-2.5b when an authoritative Weiss source is
available; resume S4-3 (D-A-3 consumes the S→I utility from incr-1).
