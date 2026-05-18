# S3-4 — TR-16-11 Scientific-Credibility Anchor + QUAL2Kw Cross-Check

**Phase:** S3-4 (spec §7.1/§8). **Role (Decision #7):** the *scientific-credibility anchor* — peer-model agreement, **investigated, not auto-failed**. The merge-binding gate is the Fortran NSM2 → v3 port-fidelity gate, already green (S3-1/S3-2/S3-3). This document records the authoritative reference and the cross-check; it does not gate the merge.

## 1. Authoritative source — verified

**ERDC/EL TR-16-11**, Zhang, Z. & Johnson, B.E. (July 2016), *Testing and Validation Studies of the NSMII-Benthic Sediment Diagenesis Module*. Verified by the PDF's own metadata (Title = "ERDC/EL TR-16-11 …", Author = Zhonglong Zhang, 47 pp). Local copy: `/Users/todd/Zotero/storage/EHYP622G/Johnson and Zhang - 2016 - Testing and Validation Studies of the NSMII-Benthi.pdf`. (An earlier link — a ResearchGate "Cohesionless Sample Preparation" PDF, Taylor — was a different ERDC report and is **not** TR-16-11; rejected.)

The report documents the three-way intercomparison of **NSMII vs SedFlux (Chapra et al. 2008; the QUAL2K SedFlux subroutine) vs CE-QUAL-ICM (Di Toro & Fitzpatrick 1993; Cerco et al. 2004)** under the Chesapeake Bay 1991–2000 dataset. Setup (p.9): Css₁=Css₂=0.5 kg/L; active layer = 10 cm; sediment time step = water-quality step; 1000-day comparison; steady & unsteady modes.

## 2. TR-16-11 reference data (exact, transcribed from the report)

### Table 3 — initial conditions, sediment layer 2 (p.9-10)

| Var | Value | Var | Value | Var | Value |
|---|---|---|---|---|---|
| NH4₂ | 7.76 mg-N/L | POC_G1,2 | 56.23 mg-C/L | PON_G2,2 | 208.34 mg-N/L |
| NO3₂ | 0.07 mg-N/L | POC_G2,2 | 1072.33 | PON_G3,2 | 3114.92 |
| CH4₂ | 0.02 mg-O₂/L | POC_G3,2 | 24966.55 | POP_G1,2 | 0.83 mg-P/L |
| SO4₂ | 1031.67 mg-O₂/L | PON_G1,2 | 10.87 mg-N/L | POP_G2,2 | 9.25 |
| TH2S₂ | 3590.40 mg-O₂/L | TIP₂ | 112.47 mg-P/L | POP_G3,2 | 98.30 |
| ST | 22.55 d | | | | |

### Table 4 — intercomparison parameters/coefficients (p.13-14) vs the v3 kernel default (= NSM2 `InitializeSedFlux`, extraction §2) vs QUAL2Kw `SedCalcNumNew`

**This table is the must-flag finding (per the verify-and-surface discipline):** the TR-16-11 intercomparison set is the *Chesapeake-calibrated ICM application* parameterization; it differs from the generic NSM2 Fortran defaults the kernel ships (correct per anti-transcription). Both are legitimate; the S3-4 anchor configures the kernel with Table 4. QUAL2Kw `SedCalcNumNew` constants are listed as the independent cross-check.

| Coeff | TR-16-11 Table 4 | v3 kernel default (NSM2 `InitializeSedFlux`) | QUAL2Kw `SedCalcNumNew` | Note |
|---|---|---|---|---|
| DOc / DOcr | 2.0 | 2.0 | 2.0 (O2critPO4) | ✓ all agree |
| ΔkPO41 / delta_kpo41 | **300** | **20** | 20 (dKDPO41) | TR-16-11 calibrated ≠ default |
| KdPO42 / kdpo42 | **100** | **20** | 20 (KdPO42) | TR-16-11 calibrated ≠ default |
| vch4,1 / vch41 | **0.2**, θ1.079 | **0.7**, θ1.079 | 0.7, θ1.079 (KappaCH4) | TR-16-11 calibrated ≠ default; default = QUAL2Kw |
| vnh4,1 / vnh41 | **0.14**, θ**1.08** | **0.1313**, θ**1.123** | 0.131, θ1.123 (KappaNH3) | three values; default ≈ QUAL2Kw |
| vno3,1 / vno31 | **0.125**, θ1.08 | **0.1**, θ1.08 | 0.1, θ1.08 (KappaNO3_1) | TR-16-11 calibrated ≠ default; default = QUAL2Kw |
| vno3,2 / vno32 | 0.25, θ1.08 | 0.25, θ1.08 | 0.25, θ1.08 (KappaNO3_2) | ✓ all agree |
| KsOxch / KsOxch | **0.2** | **0.1** | — | TR-16-11 calibrated ≠ default |
| KsNh4 | 0.728 | 0.728 | 0.728 (KM_NH3) | ✓ all agree |
| KsOxna1 | 0.37 | 0.37 | 0.37 (KM_O2_NH3) | ✓ all agree |
| ksH2S | 4.0 | 4.0 | — | ✓ |
| vh2s,d / vh2s,p | 0.2 / 0.4, θ1.079 | 0.2 / 0.4, θ1.079 | — | ✓ |
| KPOCG1/G2 (PON,POP same) | 0.035 θ1.1 / 0.0018 θ1.15 | 0.035 θ1.1 / 0.0018 θ1.15 | 0.035 θ1.1 / 0.0018 θ1.15, G3 θ1.17 | ✓ **canonical Di Toro, all 3 agree** |
| kdnh42 / KdNH3 | 1.0 | 1.0 | 1.0 | ✓ |
| kdh2s2 | 100 | 100 | — | ✓ |
| kst | 0.03 | 0.03 | — | ✓ |
| KsSO4 | 1.08 | 1.08 | — | ✓ |
| Css1/Css2 | 0.5 / 0.5 | 0.5 / 0.5 | 0.5 / 0.5 (m1/m2) | ✓ |
| w2 (burial) | **4.93e-5 m/d** | **0.0025** ("m/a", units ambiguous — extraction §2 wart) | 5.0e-6 m/d | three values; all small |
| Dd | **0.0005** θ1.08 | **0.0025** θ1.08 | 0.001 θ1.08 | three diffusion defaults |
| Dp | **0.00003** θ1.117 | **0.00006** θ1.117 | 0.00012 θ1.117 | three particle-mixing defaults |
| KsDp | 4.0 | 4.0 | — | ✓ |
| POCr | 0.1 | 0.1 | — | ✓ |
| FAP1/FAP2 | 0.6 / 0.2 | 0.6 / 0.2 | — | ✓ |
| FRPOC1/FRPOC2 (N,P same) | 0.15 / 0.35 | 0.15 / 0.35 | (lumped split fpoc=0.65/0.2/0.15) | NSM2/TR-16-11 agree; QUAL2Kw uses a single lumped→G split, structurally different input mapping |

## 3. Documented qualitative intercomparison findings (the report's conclusions)

These are the report's actual results — the credibility evidence (no plot digitization; the report gives conclusions, not flux tables):

- **§3.1.2 (Fig 5):** total diagenesis fluxes JC/JN/JP — "SedFlux, ICM, and NSMII produced **identical** results as expected" (same deposition + same diagenesis rates → the shared Di Toro G-pool backbone).
- **§3.1.3 (Fig 6):** KL12 identical across all three; w12/KL01/ST ≈ same ICM vs NSMII; SedFlux differs (CSOD from either CH4 *or* H2S, not both → smaller SOD → smaller KL01; no θ on benthic stress).
- **§3.1.4 / §3.1.5 (Figs 7-9):** sediment NH4/NO3/TIP and sediment-water fluxes of NH4/NO3/DIP "approximately the same" across the three models; CH4/H2S differ for SedFlux (saltwater-sulfide vs freshwater-methane single-pathway) vs NSMII/ICM (both pathways). "The model validation was successful."
- **§3.2.1 (Fig 10):** NSMII vs SedFlux steady-state — "Concentrations of all sediment diagenesis state variables predicted by these two models are **identical except methane and sulfide**." SOD range ≈ 0.1–0.75 g-O₂/m²/d; NH4 flux ≈ 0–0.06 g-N/m²/d (these are the §3.2.1 magnitudes for an order-of-magnitude sanity bound).
- **§3.2.3 (Fig 12):** analytical vs numerical methane (POC ×100 to exceed saturation): "**CSOD computed from the numerical solution is lower than the analytical solution**, having a 2–3 g-O₂/m³ difference at the CSOD peak"; numerical CH4 gas loss higher; "If methane saturation is exceeded, the numerical solution is not appropriate since the CSOD … hits a ceiling (Chapra 1997)." → corroborates the S3-1 analytical-methane mechanism and its documented sign.
- **§3.2.4 (Fig 13):** POC/PON/POP **G1 reaches steady state within ~1000 d; G2 does NOT reach steady state by 1000 d; G3 inert** → "necessary to divide the sediment organic matter into multiple groups." Corroborates the S3-2 steady↔unsteady multi-G transient.

## 4. QUAL2Kw `SedCalcNumNew` cross-check (independent SedFlux implementation)

`/Users/todd/GitHub/ecohydrology/qual2kw-ver6/beta08a07_ivf/f90/classIntegral.f90:5843` `SedCalcNumNew`. TR-16-11 states its "SedFlux" model **is** this QUAL2K subroutine (Chapra et al. 2008). Structural identity with the NSM2 Fortran the v3 kernel ports:

- **G-pool steady state (`:5916`):** `POC2(i)=JPOC(i)/H2/(kdiaPOC(i)·Θ^(T-20)+w2/H2)` ≡ kernel's `JPOC/(K·h2+vb)` (extraction §5). **Identical.**
- **G-class rates (`:5903-5905`):** 0.035 θ1.1 / 0.0018 θ1.15 / 0 — **identical** to NSM2/kernel.
- **CSODmax (`:6026`):** `MIN(SQRT(2·KL12·CH4SAT·JC_O2equiv), JC_O2equiv)` — **identical** corrected sqrt form (confirms neither uses the older `**2` bug).
- **CH4SAT (`:5940`):** `100·(1+depth/10)·1.024^(20-Tw)` — **identical** to kernel.
- **Oxic-P trap (`:6074-6078`):** `O20>O2critPO4 → KdPO41=KdPO42·dKDPO41; else KdPO42·dKDPO41^(O20/O2critPO4)` — **identical** to kernel/extraction §7.
- **SOD iteration:** Newton-average `SOD=(SODold+CSOD+NSOD)/2`, `ea=|ΔSOD/SOD|·100`, maxit=500 — **identical structure**.
- **Graceful failure (corroborates deviation #1, spec §4.4/§7.4):** QUAL2Kw on `iter≥maxit` only `WRITE(*)`s a message — it does **not** hard-`stop` like NSM2 `modSedFlux.f90:1434`. Independent support that the no-hard-stop deviation is sound, not a fidelity loss.

**Documented cross-model differences (investigated, not auto-failed — Decision #7):** (a) QUAL2Kw `SODold = Jc + 1.714·Jn` treats `Jc` as already O₂-equivalent; NSM2/kernel use `JC·32/12 + 1.714·JN` (explicit C→O₂). (b) default `Dd`/`Dp`/`w2` differ (table §2). (c) QUAL2Kw maps a *single lumped* OM input via `fpoc=(0.65,0.2,0.15)` to G1/G2/G3; NSM2/kernel route *labile+refractory* particulate inputs via `FLPOC1`/`FRPOC1`/`FRPOC2` (extraction §4). These are model-design differences, not v3 port errors; the v3 kernel is faithful to its conformance baseline (NSM2 Fortran, Decision #7).

## 5. S3-4 conclusion

The v3 Di Toro kernel's core algorithm is **structurally identical** to both its conformance baseline (NSM2 Fortran) and the independent QUAL2K-lineage SedFlux (`SedCalcNumNew`) that TR-16-11 used: same G-class rates, steady-state pool formula, CSODmax, CH4SAT, oxic-P trap, and SOD iteration. The documented TR-16-11 qualitative findings (3-model agreement on JC/JN/JP and NH4/NO3/DIP; analytical>numerical CSOD at saturation; G1-fast/G2-slow multi-G transient) are all behaviors the v3 kernel reproduces (S3-1/S3-2 tests + the S3-4 suite). Per Decision #7 this is the scientific-credibility anchor: peer-model agreement is established and the cross-model differences are explained, not chased. The merge-binding port-fidelity gate remains the already-green Fortran→v3 chain.
