# NSM2 Sediment Diagenesis — Authoritative Fortran Extraction (S3-1)

**Purpose.** The anti-transcription reference (spec §7.4): every constant, stoichiometric ratio, temperature-correction form, and equation the Di Toro core implements is extracted here verbatim from the pinned authoritative source, with `file:line`. The implementation cites this document; no constant is transcribed from memory or a prior port.

**Pinned source (binding):** `/Users/todd/GitHub/ecohydrology/HEC-RAS-WQ/NSMIISource files/` — primarily `modSedFlux.f90` (1758 lines); `Arrhenius_TempCorrection` from `modDLL.f90`. Read in full for S3-1.

**Conformance:** Fortran NSM2 → v3 is the port-fidelity gate (Decision #7). Deliberate, spec-mandated deviations from the Fortran are enumerated in §9 and must be honored *over* bit-fidelity where they conflict (graceful failure).

---

## 1. Stoichiometric constants (`modSedFlux.f90:261-265`, exact Fortran expressions)

| Symbol | Fortran expression | Meaning / units |
|---|---|---|
| `rondn` | `32.0/12.0 * 10.0/8.0 * 12.0/14.0` | O₂ for denitrification (g-O₂/g-N) |
| `rcdn` | `5.0*12.0/(4.0*14.0)` | C for denitrification (g-C/g-N) |
| `roc` | `32.0/12.0` | O₂ for organic-C decay (g-O₂/g-C) |
| `ron` | `2.0*32.0/14.0` | O₂ for nitrification (g-O₂/g-N) |
| `roso4` | `2.0*32.0/98.0` | O₂ per SO₄ (g-O₂/g-SO₄) |
| `TempBen` | `10.0` | benthic-stress critical temperature (°C) (`:279`) |
| init SOD est. | `SOD = JC*32.0/12.0 + 1.714*JN` | `:1057` |

Compute these as the exact Fortran arithmetic expressions (not pre-evaluated decimals) to preserve float identity.

## 2. Parameter defaults (`InitializeSedFlux`, `modSedFlux.f90:297-538`)

`rc20`/`theta` pairs are `TempCorrectionStruct`; scalars are plain.

| Param | Default | Units | Line |
|---|---|---|---|
| `h2` | 0.1 | m active layer | 301 |
| `Dd` | rc20=0.0025, θ=1.08 | pore-water diffusion m²/d | 305 |
| `Dp` | rc20=0.00006, θ=1.117 | particle-mixing diffusion m²/d | 309 |
| `KsDp` | 4.0 | mg-O₂/L | 313 |
| `POCr` | 0.1 | mg-C/L (bioturbation ref) | 317 |
| `res` | 0.001 | SOD rel-error tol (%) | 321 |
| `maxit` | 500 | SOD max iterations | 325 |
| `kst` | 0.03 | benthic-stress decay 1/d | 329 |
| `SO4_fresh` | 2.0 | mg-O₂/L | 333 |
| `focm2` | 0.4 | C:OM ratio in bed | 337 |
| `delta_kpo41` | 20.0 | aerobic-P partition factor | 342 |
| `DOcr` | 2.0 | mg-O₂/L crit for P sorption | 346 |
| `KsOxch` | 0.1 | mg-O₂/L (CH₄ ox.) | 350 |
| `KSh2s` | 4.0 | mg-O₂/L (H₂S ox. norm.) | 354 |
| `vnh41` | rc20=0.1313, θ=1.123 | nitrif. velocity L1 m/d | 358 |
| `KsOxna1` | 0.37 | mg-O₂/L | 362 |
| `KsNh4` | 0.728 | mg-N/L | 366 |
| `vno31` | rc20=0.1, θ=1.08 | denit. velocity L1 m/d | 370 |
| `vch41` | rc20=0.7, θ=1.079 | CH₄ ox. velocity L1 m/d | 374 |
| `vh2sd` | rc20=0.2, θ=1.079 | diss-sulfide ox. velocity | 378 |
| `vh2sp` | rc20=0.4, θ=1.079 | part-sulfide ox. velocity | 382 |
| `Css1` | 0.5 | kg/L solids L1 | 386 |
| `FLPON1/FLPOP1/FLPOC1` | 0.8 | settled labile→G1 fraction | 391/395/399 |
| `FRPON1/FRPOP1/FRPOC1` | 0.15 | settled refractory→G1 | 403/411/419 |
| `FRPON2/FRPOP2/FRPOC2` | 0.35 | settled refractory→G2 | 407/415/423 |
| `FAP1` / `FAP2` | 0.6 / 0.2 | settled algae→G1 / G2 | 427/431 |
| `FCBOD1` / `FCBOD2` | 0.6 / 0.2 | CBOD sed.→G1 / G2 | 435/439 |
| `FAB1` / `FAB2` | 0.6 / 0.2 | benthic-algae death→G1/G2 | 511/515 |
| `KPONG1/KPOPG1/KPOCG1` | rc20=0.035, θ=1.1 | G1 diagenesis 1/d | 443/451/459 |
| `KPONG2/KPOPG2/KPOCG2` | rc20=0.0018, θ=1.15 | G2 diagenesis 1/d | 447/455/463 |
| `vno32` | rc20=0.25, θ=1.08 | denit. velocity L2 m/d | 467 |
| `kdnh42` | 1.0 | NH4 partition L2 L/kg | 471 |
| `kdh2s2` | 100.0 | sulfide partition L2 | 475 |
| `kdpo42` | 20.0 | inorg-P partition L2 | 479 |
| `KsSO4` | 1.08 | mg-O₂/L | 483 |
| `vb` | 0.0025 | **m/a** (per year) burial | 487 |
| `Css2` | 0.5 | kg/L solids L2 | 491 |
| `SedFlux_solution_option` | 1 | 1=steady, 2=unsteady | 496 |
| `methane_solution_option` | 1 | 1=analytical, 2=numerical | 500 |
| `CarbonDiagenesis_split_option` | 1 | 1=half-sat, 2=SO₄-depth | 504 |
| `KBSi2` | rc20=0.5, θ=1.1 | BSi diss. L2 1/d (Si) | 522 |
| `delta_kdsi1` | 20.0 | aerobic-Si partition factor | 526 |
| `kdsi2` | 100.0 | Si partition L2 | 530 |
| `BFORmax` | 0.0 | benthic-stress O₂ history | 536 |

**Unit caution:** `vb` default is **m/a** (m per year); all flux equations use `vb` directly with daily rates — confirm the unit handling at port time (the Fortran comment says m/a but the equations treat it as the burial velocity in the same time base as the daily kinetics; reproduce the Fortran arithmetic exactly and document the apparent unit). `res` is a *percentage* (convergence test multiplies by 100, `:1426`).

## 3. Temperature correction (`SedFluxTempCorrection`, `:909-934`; `Arrhenius_TempCorrection` modDLL)

- **Standard Arrhenius** (`modDLL`): `f = rc20 * theta**(T-20)`. Applied to `Dd, Dp, KPON/KPOP/KPOC G1&G2, vno32, KBSi2`.
- **Reaction-velocity sqrt-Arrhenius** (inline, `:911-915`): `v_tc = rc20 * theta**((TsedC-20.0)/2.0)` for `vnh41, vno31, vch41, vh2sd, vh2sp`. **The /2 in the exponent is load-bearing** — these enter the equations squared (`v*v`), so the half-exponent yields the full Arrhenius on the squared term.
- `KPON_tc(3)=KPOP_tc(3)=KPOC_tc(3)=0.0` — G3 inert (`:922,925,928`). `TsedC` is sediment temperature.

## 4. Deposition routing — JPOC/JPON/JPOP (`SedimentPOM`, `:944-990`) — resolves R6

```
JPOC(1) = vsl*FLPOC1*LPOC + vsr*FRPOC1*RPOC
JPOC(2) = vsl*(1-FLPOC1)*LPOC + vsr*FRPOC2*RPOC
JPOC(3) = vsr*(1-FRPOC1-FRPOC2)*RPOC          ! labile contributes nothing to G3
```
identical structure for JPON (FLPON1/FRPON1/FRPON2) and JPOP. Plus, additively:
- **CBOD** (`:956-960`): `JPOC(g) += ksbod_tc(i)*FCBOD{g}*CBOD(i)/roc` (O₂→C via `/roc`); G3 uses `(1-FCBOD1-FCBOD2)`.
- **Algae** (`:963-975`): `FAP3=1-FAP1-FAP2`; `JPOC(g)+=FAP{g}*rca(i,r)*Ap(i)*vsap(i,r)`; analogous JPON(`rna`), JPOP(`rpa`); `JBSi += rsia*Ap*vsap`.
- **Benthic-algae death** (`:978-990`): `JPOC(g)+=BenthicDeath*(1-Fw)*rcb*FAB{g}`; analogous N(`rnb`)/P(`rpb`).
- **Silica** (`:953`): `JBSi = vbsi*BSi` (+ algal term above).

**This is the exact R6 water-column→G1/G2/G3 mapping (S3-0 §5 / §10 item 2). No invention required.**

## 5. G-pool solution & diagenesis flux (`SedimentPOM`, `:993-1019`)

For `i=1..3`:
- **Steady** (opt 1): `POC2(i)=JPOC(i)/(KPOC_tc(i)*h2+vb)`; same form PON2/POP2.
- **Unsteady** (opt 2): `POC2(i)=(JPOC(i)+POC2(i)*h2/dt)/(h2/dt+KPOC_tc(i)*h2+vb)` (backward-Euler over `dt`).
- NaN→0; `max(·,0)`.
- `POC2_Diagenesis(i)=KPOC_tc(i)*h2*POC2(i)`; `POC2_Burial(i)=vb*POC2(i)`.
- `JC=POC2_Diagenesis(1)+POC2_Diagenesis(2)` (G3 excluded; KPOC_tc(3)=0). Same JN, JP (`:1017-1019`).

**Silica BSi2** (`:1022-1042`): steady = quadratic `a=vb; b=vb*KsSi-JBSi+h2*KBSi2_tc*(Sis-DSi2); c=-JBSi*KsSi`, `BSi2=(-b+√(b²-4ac))/2a`; unsteady = explicit Euler; `JSi=h2*KBSi2_tc*BSi2/(BSi2+KsSi)*(Sis-DSi2)`, clamped ≥0.

## 6. Iterative SOD solve (`ComputeSOD`, `:1047-1436`)

1. Init `SOD = JC*32/12 + 1.714*JN` (`:1057`).
2. `w12`: steady `Dp_tc/(0.5*h2)`; unsteady `Dp_tc/(0.5*h2)*POC2(1)/(1000*POCr*Css2)` (bioturbation) (`:1059-1063`).
3. **Benthic stress `ST`** (`:1067-1092`): steady `ST=0`; unsteady relaxation `ST=(ST+dt*B)/(1+kst*dt)` where `B=KsDp/(KsDp+DOX)` if `TsedC<TempBen` (and `BFORmax=0`) else `B=BFORmax=max(BFORmax,KsDp/(KsDp+DOX))`. (The fuller `ISWBEN` hysteresis is commented out `:1071-1083` — that is the reserved extension; the active simplified form is canonical and **must be ported** for NSM2-unsteady fidelity — see §9.)
4. `w12 = w12*(1-kst*ST)`, clamp ≥0 (`:1094`). `KL12=Dd_tc/(0.5*h2)`. `KL01=SOD/DOX`, guard `→1e-8` (`:1096-1099`).
5. Partition fractions: `fd1=1/(1+Css1*kdnh42)`, `fd2=1/(1+Css2*kdnh42)`, `fp=1-fd` (`:1103-1106`). Analogous `fds/fps` (sulfide, `kdh2s2`), `fdsi/fpsi` (silica), and P uses the oxic-trap `kdpo41` (§7).
6. SO₄: salinity>0.01 → `SO4=(20+27/190*607.445*Salinity)*roso4` else `SO4=SO4_fresh` (`:1136-1142`).
7. Iterate `i=1..maxit` (`:1213-1429`): solve TNH4 (with nitrification `FNH4=KsNh4/(KsNh4+fd1*TNH41)`, `FOxna=DOX/(KsOxna1*2+DOX)`, `con_nit=vnh41_tc²*FOxna*fd1`), NO3, the SO₄/H₂S system (split option 1 half-saturation or 2 SO₄-depth), CH₄ (analytical or numerical), then `NSOD=ron*con_nit*FNH4/KL01*TNH41`, `SOD=(CSOD_CH4+CSOD_H2S+NSOD+SOD)/2`, converge when `abs(SOD-SOD_old)/SOD*100 < res`, update `KL01=SOD/DOX` (`:1421-1428`).
8. **Hard stop (DEVIATE — §9): `:1432-1435` `if(i>maxit) stop`.**

**CH₄ analytical (`:1394-1401`):** `CSODmax=min(√(2*KL12*CH4s*JCc_CH4), JCc_CH4)`; if `vch41_tc/KL01<100`: `CSOD_CH4=CSODmax*(1-2/(exp(x)+exp(-x)))`, `x=vch41_tc/KL01`; else `CSOD_CH4=CSODmax`. `CH4s=100*(1+depth/10)*1.024**(20-TsedC)` (`:1196`). (NSM2 uses √ = the corrected `**0.5` form, confirming the corrected lineage.)

**Half-saturation split (opt 1, `:1240-1318`):** `HSO4=√(2*Dd_tc*SO4*h2/JCc)` clamped ≤h2; 4-equation SO4/H2S elimination → quadratic in `SO42`; `JCc_CH4=JCc*KsSO4/(SO42+KsSO4)`. **SO₄-depth split (opt 2, `:1320-1389`):** HSO4 quadratic; `JCc_CH4=JCc*(h2-HSO4)/h2`. `JCc=max(roc*JC-JC_dn,1e-10)`, `JC_dn=rondn*(vno31_tc²/KL01*NO31+vno32_tc*NO32)` (`:1234-1235`).

## 7. Flux assembly (`SedimentReaction`, `:1440-1614`)

All sediment-water fluxes: `J = KL01*(C1 - C_overlying)` (positive = sediment→water):
- `JNH4=KL01*(NH41-NH4)`, `NH41=fd1*TNH41` (`:1449,1452`).
- `JNO3=KL01*(NO31-NO3)` (`:1460`).
- `JSO4=KL01*(SO41-SO4)` (`:1471`).
- `JH2S=KL01*(H2S1-H2S)`, `H2S1=fds1*TH2S1` (`:1475,1478`) — **g-O₂/m²/d**.
- **CH₄ analytical** (`:1486-1496`): `CH41_Oxidation=CSOD_CH4`; `JCH4=CSODmax-CSOD_CH4` (escaping aqueous, **g-O₂/m²/d**); `JCH4g=JCc_CH4-CSODmax` (gas/ebullition). **This IS the Decision-#8 partition, native to NSM2.**
- `JDIC=KL01*(DIC1-DIC*12000.0)` (note ×12000 overlying-DIC unit conversion); DIC 2×2 with sources CH41-ox/2/roc, rcdn·NO31-denit, JCc_CH4/2/roc, JCc_SO4/roc, rcdn·NO32-denit (`:1508-1530`).
- **Oxic-P trap** (`:1533-1537`): `DOX≥DOcr → kdpo41=kdpo42*delta_kpo41`; else `kdpo41=kdpo42*delta_kpo41**(DOX/DOcr)`. `JDIP=KL01*(DIP1-fdp*TIP)`, `PIP02_Settling=TIP*(1-fdp)*vs` (`:1561-1562`).
- **Silica** (`:1568-1613`): analogous oxic-Si trap (`delta_kdsi1`); `JDSi=KL01*(DSi1-DSi)`; DSi2 over-saturation clamp to `Sis`.

**2×2 solver `MatrixSolution` (`:1618-1628`):** Cramer; `x1=(a22*b1-a12*b2)/det`, `x2=(a11*b2-a21*b1)/det`, `det=a11*a22-a12*a21`. **Hard stop on `det==0` (DEVIATE — §9): `:1621-1625`.**

## 8. Derived variables (`ComputeSedFluxDerivedVariables`, `:1730-1756`) — resolves Decision #1 carry-forward

- `TPOC2=ΣPOC2(i)`, `TPON2=ΣPON2(i)`, `TPOP2=ΣPOP2(i)` over i=1..3.
- **`POM2 = TPOC2 / focm2(r)`** (`:1741`) — the exact `POM2 ≡ (POC2_G1+POC2_G2+POC2_G3)/focm2` derived-diagnostic formula (focm2=0.4). This is the read-only `POM2` diagnostic in mechanistic mode (Decision #1 parallel).
- `H2S1=TH2S1/(1+Css1*kdh2s2)`, `H2S2=TH2S2/(1+Css2*kdh2s2)`; `DIP1/DIP2` via the oxic-trap kdpo41.

**Orchestration (`ComputeSedFluxKinetics`, `:1632-1642`):** `if not use_CH4: CH4=0`; `if not use_HxS: H2S=0`; `DOX=max(DOX,0.01)` (DO floor — guards `KL01=SOD/DOX`); then TempCorrection → SedimentPOM → ComputeSOD → SedimentReaction.

**NSM2 sediment state set (modMain `:206-236`):** 25 vars (+3 Si). Layer 1/2 pairs: NH41/2, NO31/2, CH41/2 (mg-O₂/L), SO41/2 (mg-O₂/L), TH2S1/2 (mg-O₂/L), DIC1/2 (mg-C/L), TIP1/2 (mg-P/L), [DSi1/2]; plus POC2/PON2/POP2 G1-G3, [BSi2]. All hotstart-bearing (spec §4.1/§6).

## 9. Deliberate, spec-mandated deviations from the Fortran (binding — flag at review)

These are intentional and override bit-fidelity where they conflict; the Fortran-regression gate (Decision #7) must use non-degenerate cases that never hit the Fortran `stop` so bit-comparison remains valid.

1. **No hard `stop` on SOD non-convergence** (`:1432-1435`). Replace with: retain last-converged `SOD`, emit a diagnostic, continue. Spec §4.4/§7.4.
2. **No hard `stop` on singular 2×2** (`MatrixSolution` `:1621-1625`). Replace with: bounded fallback (e.g. last value / pseudo-inverse guard) + diagnostic. Spec §4.4/§7.4.
3. **Benthic-stress `ST` scope (spec §1.5 vs source).** The active *simplified* `ST` (`:1084-1091`) is canonical NSM2-unsteady and **is ported** (not reserved). Only the commented `ISWBEN` fuller hysteresis (`:1071-1083`) is the reserved §1.5 extension. Spec §1.5 wording ("benthic-stress reserved, not built") is corrected to "fuller ISWBEN hysteresis reserved; simplified ST is core."
4. **`JCH4`/`JH2S` units.** NSM2 native = **g-O₂/m²/d (O₂-equivalents)**; S3-0 scaffolding documented g-C/g-S. Per Decision #7 adopt NSM2 O₂-equivalents in the provider; correct the `SedimentFluxes` dataclass docstring + spec §3.3 mapping. `JCH4g` (gas/ebullition) is a distinct NSM2 output — surfaced but not consumed by the aqueous-first core (Decision #6).
5. **§4.5 "either/or single sulfate threshold" wording.** NSM2 uses a smooth half-saturation split `JCc_CH4=JCc*KsSO4/(SO42+KsSO4)` (opt 1, default) or SO₄-depth (opt 2). Implement both; default opt 1. Spec §4.5 narrative is a simplification, not the implemented mechanism.

## 10. Author decision forks (from §9 — confirm before/with implementation)

- **D-F1 (units):** adopt NSM2 O₂-equivalent `JCH4`/`JH2S` (port-fidelity, Decision #7) and correct scaffolding/spec? *Proposed: yes.*
- **D-F2 (benthic stress):** port the active simplified `ST` into the core; reserve only the `ISWBEN` hysteresis? *Proposed: yes (required for NSM2-unsteady regression fidelity).*
- **D-F3 (default solution option):** v3 `DiToroProvider` default = steady (opt 1, matches NSM2 `InitializeSedFlux` default) with unsteady (opt 2) as the Decision-#2 operator-split transient mode? *Proposed: yes — steady default for the port-fidelity gate; unsteady is the transport-synchronized mode.*
- **D-F4 (silica/CBOD/benthic deposition coupling):** silica & CBOD & benthic-algae deposition terms are in the Fortran `SedimentPOM`; include in the core now (gated by `use_Si`/CBOD presence as Fortran does)? *Proposed: yes — they are part of the canonical deposition routing, not extensions.*
