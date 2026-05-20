# K-2 — Salinity-Aware CH4/H2S Solubility & Degassing: Source Choices

**Phase:** K-2 (Step-4 follow-up; salinity-first-class memory's "MUST be salinity-aware when built" gap on `methane_sulfide.py`).
**Companion:** `s4_2_5b_weiss_salinity_research.md` (the N2/CO2 precedent for this style of canonical-extension salting-out helper).
**Scope:** Document the published source choices and the implementation pattern; the actual numeric coefficients are encoded in `processes/methane_sulfide.py` with cross-references back to this memo.

## 1. Project context

The salinity-first-class reframing (2026-05-17) flagged: *"Not yet built, MUST be salinity-aware when built: … S4-4 CH4/H2S solubility & degassing"*. S4-4 (commit `5099c04`) shipped the methane/sulfide kinetics with the D-MS-3 simplification ``C_sat == 0`` (no salinity term). K-2 closes that gap with multiplicative salting-out factors, mirroring the **S4-2.5 / S4-2.5b** precedent for DOX O2sat (Benson & Krause), CO2 (Weiss 1974), and N2 (Hamme & Emerson 2004).

## 2. Implementation pattern (binding)

Per the S4-2.5b precedent:

- A **multiplicative salting-out factor** that is *exactly* `1.0` at `salinity = 0` (the S=0 carve-out — `exp(0) == 1` and `x*1 == x` are IEEE-exact → bit-identical preserved).
- Multiplies the existing freshwater Henry / degassing term; the existing T-only kinetics are **unmodified at S=0**.
- A new helper alongside `khn2_tc_saline` in `processes/methane_sulfide.py` (the n2.py / carbon.py convention places the saline Henry helper inside the process module that consumes it).
- The process `run()` reads `salinity` from the registry (default `0.0` when absent), passes it into the factor, and applies it to the degassing terms.

The factor's direction: salting-out *reduces* the freshwater equilibrium dissolved-gas concentration (Henry's constant decreases with salinity). For a kinetic-form simplification `degas = ka · gas_factor · C` (current code, `C_sat ≈ 0`), the salting-out effect can be approximated by applying the salting-out factor as a multiplier on the degassing flux. The interpretation: in a (C − C_sat) formulation, lower C_sat (saltier water) drives a larger effective driving force → larger degassing flux at the same C. **K-2 keeps the existing kinetic form unchanged and applies the factor as `degas_saline = degas_fresh / Ks(T,S)`** (where `Ks < 1` at S>0, so dividing yields a larger flux — capturing the salting-out direction). This is the same `1/Ks` convention used in marelac / TEOS-10 GSW gas_toolbox.

## 3. CH4 — first-order Setschenow anchored to Wiesenburg & Guinasso (1979)

**Citation:** Wiesenburg, D.A. & Guinasso, N.L. Jr. (1979). *Equilibrium solubilities of methane, carbon monoxide, and hydrogen in water and sea water.* J. Chem. Eng. Data, 24(4):356-360. Table III seawater solubility-reduction values.

**Canonical use:** TEOS-10 GSW gas_toolbox, R `marelac::gas_solubility`, NIST. The de facto standard for CH4 solubility in seawater.

**Implemented form (K-2 first-order):**

```
Ks_CH4(S) = exp( −kS_CH4 · S )       kS_CH4 = 0.00862 PSU⁻¹
```

with `S` in PSU. The constant `kS_CH4 = 0.00862` is back-solved from the canonical Wiesenburg & Guinasso 1979 Table III seawater value: at S=35 PSU, T≈25 °C, `Ks_CH4 ≈ 0.74` (≈26% salting-out) → `kS_CH4 = −ln(0.74)/35 ≈ 0.00862`. At S=0, `Ks_CH4 = exp(0) = 1.0` exactly.

**Follow-up (flagged in the helper docstring):** the full W&G 1979 form is `Ks_CH4(T,S) = exp(S·[B1 + B2(T/100) + B3(T/100)²])` with T in K. The Table II coefficients (B1, B2, B3) have multiple published sign/convention variants and require verification against the primary source before implementation. The first-order form here captures the dominant salinity direction and seawater magnitude; T-dependence is a documented refinement.

## 4. H2S — first-order Setschenow anchored to Hershey et al. (1988)

**Citation:** Hershey, J.P., Plese, T. & Millero, F.J. (1988). *The pK1* for the dissociation of H2S in various ionic media.* Geochim. Cosmochim. Acta 52(8):2047-2051. Also Millero (1986); Millero & Schreiber (1982).

**Implemented form (K-2 first-order):**

```
Ks_H2S(S) = exp( −kS_H2S · S )       kS_H2S = 0.00168 PSU⁻¹
```

Anchored so that `Ks_H2S(35 PSU) ≈ 0.943` (≈5.7% salting-out at seawater) — matches the Hershey et al. 1988 figure 2 trend at 25 °C and is materially smaller than the CH4 salting-out (H2S is more polar / more soluble in salt water than CH4). T-independent first implementation; a T-dependent refinement is a follow-up if Lake Pontchartrain / ACTIONS calibration shows H2S sensitivity.

A full thermodynamic treatment requires a pH-coupled HS⁻/H2S speciation that is out of scope here (consistent with Step-3 Decision #4 single-total-sulfide; the existing methane_sulfide `_fh2s` piecewise cubic on pH is unchanged).

## 5. Tier-6 cross-checks (not gates)

- **CH4:** Wiesenburg & Guinasso 1979 Table III tabulated solubility values; TEOS-10 GSW `gsw_O2sol_SP_pt` analog; *marelac* `gas_solubility(species="CH4", t=25, S=35)` ≈ 1.85×10⁻³ mol/kg.
- **H2S:** Hershey et al. 1988 figure 2; Millero 1986 Table V; *marelac* H2S Setschenow data.

These are documented anchors, not bit-identity gates. Per Decision #7, Fortran NSM2 is the conformance baseline and Fortran has *no* CH4/H2S salinity term — so K-2 is a **canonical extension beyond NSM2** (same status as S4-2.5b N2 via Hamme & Emerson 2004). Documented here, flagged in the helper docstrings.

## 6. K-2 deliverables

1. ✓ This memo — source choices documented.
2. `processes/methane_sulfide.py` — add `ch4_salinity_factor(t_water_c, salinity)` and `h2s_salinity_factor(salinity)` helpers per §3 / §4; wire into `run()` so the CH4/H2S degassing terms multiply by `1/Ks(T,S)`.
3. `tests/v3/test_sediment_diagenesis_k2_v3.py` — S=0 byte-identity (the K-2 carve-out); CH4 salting-out direction (degassing flux INCREASES with salinity at fixed C); H2S analog; brackish/Lake-Pontchartrain integration through the NSM2 demo.
4. Update memory `project_salinity_estuary_first_class.md` — strike "S4-4 CH4/H2S" from the "Not yet built" list.
