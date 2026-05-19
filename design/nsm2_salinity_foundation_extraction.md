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
NSM2, which has no salinity term here). The v3 implementation keeps the
existing T-only `henrys_k_co2` as the S=0 limit (unmodified) and
multiplies the Weiss (1974) multiplicative salting-out factor, =1 at
S=0:

```
Ks_CO2(T,S) = exp( S · [ 0.023517 − 0.023656·(Tk/100) + 0.0047036·(Tk/100)² ] )
   Tk = t_°C + 273.15;  S in PSU/‰;  Ks_CO2(T,0) == 1.0 (IEEE-exact)
   henrys_k_co2_saline(T,S) = henrys_k_co2(T) · Ks_CO2(T,S)
```

B-terms `0.023517 / −0.023656 / 0.0047036` are verbatim Weiss (1974),
primary-source-traceable (PyCO2SYS `kCO2_W74`; Zeebe & Wolf-Gladrow
2001; Garcia & Gordon 1992 for form). Full provenance + canonical-model
survey (W2/QUAL2Kw/WASP all freshwater-only on the gas Henry):
`design/s4_2_5b_weiss_salinity_research.md` §1, §3, §4.1.

### 1.3 N₂ Henry salinity term — **canonical extension (Hamme & Emerson 2004)**

v3 `n2.py:khn2_tc` is van't Hoff T-only. Weiss (1970) originated the
Van't Hoff + Setschenow form for N₂, but Weiss (1970)'s *own* N₂
Setschenow coefficients are **not** recoverable to every digit from any
open-access source (the original Deep-Sea Research table is paywalled;
every modern toolbox has superseded it). The project V&V discipline
requires every coefficient to trace to a primary citation, so the N₂
salting-out adopts **Hamme & Emerson (2004)** — the current
oceanographic standard (used by TEOS-10 GSW, `gas_toolbox`, `marelac`),
verbatim-traceable, and ≈1 % more accurate than Weiss (1970). Same
treatment as CO₂: keep the existing T-only `khn2_tc` as the S=0 limit
(unmodified) and multiply the Hamme & Emerson (2004) salting-out
factor, =1 at S=0:

```
Ks_N2(T,S) = exp( S · [ B0 + B1·Ts + B2·Ts² ] ),  Ts = ln[ (298.15 − t_°C)/(273.15 + t_°C) ]
   B0 = −7.44129e-3,  B1 = −8.02566e-3,  B2 = −1.46775e-2;  S in PSU/‰
   Ks_N2(T,0) == 1.0 (IEEE-exact);  khn2_tc_saline(T,S) = khn2_tc(T) · Ks_N2(T,S)
```

Documented canonical extension beyond NSM2 *and* W2/QUAL2Kw/WASP
(none has an N₂ gas-Henry path), Tier-6 cross-check; the Weiss-1970 →
Hamme & Emerson substitution is flagged in code + spec. Effect ≈ 8 %
at S=35 (≈ −1.1 % vs Weiss 1970) — smaller than O₂/CO₂ but real for
TDG in brackish water. Sources ratified 2026-05-18; full provenance,
the traceability problem with Weiss (1970), and the Tier-6 anchor
(500.885 µmol kg⁻¹ at t=10 °C / S=35, Hamme & Emerson 2004 Table 4):
`design/s4_2_5b_weiss_salinity_research.md` §2, §4.2, §4.3.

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
  IMPLEMENTED (S4-2.5). N₂ & CO₂ Henry-salinity are canonical
  extensions beyond the T-only NSM2/v3 (and beyond W2/QUAL2Kw/WASP,
  none of which apply a gas-Henry salting-out). **RESOLVED 2026-05-18
  (S4-2.5b):** CO₂ = Weiss (1974) B-terms (primary-source-traceable);
  N₂ = Hamme & Emerson (2004) (Weiss 1970's own digits not
  open-traceable → ratified substitution to the modern oceanographic
  standard). Authoritative reference + canonical-model survey:
  `design/s4_2_5b_weiss_salinity_research.md` (committed `e431e23`).
  Both implemented in S4-2.5b as separate saline wrappers multiplying
  the unmodified T-only constants; S=0 bit-identical gate and the
  DOX/foundation deliverables unaffected (factor ≡ 1 at S=0).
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

**S4-2.5b RESOLVED (2026-05-18):** authoritative reference found,
sourced, and ratified — `design/s4_2_5b_weiss_salinity_research.md`
(committed `e431e23`). CO₂ = Weiss (1974) B-terms; N₂ = Hamme &
Emerson (2004) (ratified substitution; Weiss 1970's own digits not
open-traceable). §1.2/§1.3 above carry the verbatim coefficients.
S4-2.5b implements both as separate saline wrappers (S=0-exact,
Tier-6 cross-check) — no longer "pending"; see the S4-2.5b status in
`memory/project_nsm2_step4_status.md`.

**S4-2.5 gate (MET):** S=0 bit-identical vs `6c10f36` (ALL vars) +
Tier-5 DOX-O₂sat-salinity Fortran-parity (rtol 1e-12) + Tier-1
unaffected + brackish demo stable + full v3 suite (651 passed). ONE
S4-2.5 commit after the gate (explicit per-commit + per-push approval,
no Claude mention). Then S4-2.5b when an authoritative Weiss source is
available; resume S4-3 (D-A-3 consumes the S→I utility from incr-1).
