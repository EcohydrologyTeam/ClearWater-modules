# ClearWater Modules v3 — Sediment Diagenesis (Step 3) Design Specification

**Status:** Draft, awaiting approval
**Author:** Todd Steissberg (ERDC), with Claude
**Date:** 2026-05-17
**Roadmap placement:** Step 3 of the four-step HAB / NSM2 roadmap (multi-group algae → HAB capabilities → **sediment diagenesis** → remaining NSM2 features).
**Supersedes for Step-3 detail:** the Step-3 *directive* in `clearwater_modules_v3_nsm2_features_implementation_plan.md` §4.E and the phased sketch in §6 (author-approved 2026-05-16). This document is the worked specification that directive pointed forward to; §4.E remains the binding scope authority and this spec must not contradict it.

**Read this with three companions.** Umbrella conventions (env, package architecture, integrator contract) live in `clearwater_modules_v3_architecture_specification.md`. The Step‑3↔Step‑4 interface boundary and the author-approved Step‑3 directive live in `clearwater_modules_v3_nsm2_features_implementation_plan.md` §4.E/§6. The NSM2 sediment-diagenesis V&V record lives in `legacy_modules_validation_status.md` §2.2/§5.

---

## 0. Verification Record — Step 3 is Independent of Step 1

This specification opens with the dependency verification because the work is being prepared while Step 1 (multi-group algae) is implemented in a parallel session, and the independence claim is a binding scoping premise.

### 0.1 Claim under test

> Step 3 (the Di Toro multi-G sediment diagenesis process) does not depend on Step 1. It consumes a depositional particulate-organic-matter flux plus overlying-water concentrations and returns the bed fluxes (`JNH4/JNO3/JCH4/JSO4/JH2S/JDIC/JDIP/SOD`). It does not need Step 1's `algae_group` dimension internally, because it consumes the group-collapsed deposition total. Step 3's natural prerequisite (for mechanistic fidelity) is Step 4, not Step 1; against parameterized fluxes it is independent of all of them.

### 0.2 Finding: confirmed — by git topology and by code

**Git topology.** `streaming` HEAD is `a6f3d30`, which is the *exact merge-base* of `multigroup-algae` ↔ `streaming`. `multigroup-algae` = `streaming` + 5 Step-1 phase commits, 0 behind; `streaming` == `origin/streaming`. A Step-3 branch off `streaming` therefore shares Step-1's *identical common ancestor* and is a clean, independent sibling — not downstream of any Step-1 commit.

**Code.** The parameterized sediment-flux interface already exists on `streaming` in NSM1 v3 1.0:

| Flux | v3 1.0 symbol / site | Gate |
|---|---|---|
| SOD | `SOD_20`, `SOD_theta` → `utils/sediment.py:SOD_tc`, consumed in `dox.py` | always on (Arrhenius) |
| DIC | `JDIC` (from `dic_sed_release_rate`), consumed in `carbon.py` | `use_SedFlux` |
| DIP | `rpo4_20` / `DIPfromBed`, consumed in `phosphorus.py` | `use_TIP` (de facto: zero default) |
| NH4 | `rnh4_20` / `ammonium_from_bed`, consumed in `nitrogen.py` | zero default |
| (global) | `use_SedFlux: False` in `parameters/global_parameters.py` | — |

These are scalar-global or per-cell inputs — exactly the §4.E "parameterized now" interface. Step 3 replaces the *provider* of `JNH4/JNO3/JCH4/JSO4/JH2S/JDIC/JDIP/SOD`; it does not change any water-column state variable or kinetic. It consumes the **group-collapsed** depositional particulate-OM flux, overlying-water concentrations, and temperature. It never reads `algae_group`. Step 1's only bed-facing effect is that downstream consumers `.sum("algae_group")` *before* deposition (commit `3b3adb7`, "Phase 3: collapse algae group dim at downstream consumers"); Step 3 receives the same collapsed total whether or not Step 1 exists. **Step 3 is independent of Step 1.** Its meaningful coupling is to Step 4 §4.A's per-pool deposition split, and only for *mechanistic* (not parameterized) fidelity.

### 0.3 Scoping correction the directive must absorb

§4.E item 7 and the project memory state *"Step 3 must supersede, not patch, the existing draft (commit `303d285`)."* Commit `303d285` ("Draft sediment flux implementation", Paul Tomasula, 2025-07-28) is a `clearwater_modules_v2` **temperature-module** change; its `0.0061` error is the TSM sediment **thermal diffusivity** `alphas` (already corrected in v3 to `sediment_diffusivity=0.0432`; `clearwater_modules_v3_review_findings.md:94`). **There is no Di Toro / nutrient-diagenesis code anywhere in v3 or v2.** Step 3 is greenfield. The "supersede the draft" instruction is satisfied trivially (nothing to supersede); the implementer must not search for a nutrient-diagenesis draft that does not exist. The transcription-error *discipline* the directive intends — derive every constant from the authoritative Fortran NSM2, never from a memory or a prior port — is retained in full (§7.4).

### 0.4 Branch and session-isolation strategy (binding)

- **Base off `streaming`** (`a6f3d30`). Not off `multigroup-algae`: branching off the in-flight Step-1 branch would manufacture the Step-1 dependency this section disproves, inherit a mid-phase moving target (Step-1 Phases 5–7 pending), and violate the §1.1 merge gate. Off `streaming`, Step 3 shares Step-1's exact clean ancestor.
- **Use a separate git worktree.** The parallel Step-1 session occupies the primary working tree (`multigroup-algae` checked out, with a modified file). Step-3 work runs in its own worktree so the two sessions never contend for the working directory:
  ```bash
  git worktree add ../ClearWater-sed-diagenesis -b sediment-diagenesis streaming
  ```
  Build the streaming-repo pixi env once in that worktree (`pixi install -e dev`; architecture spec Appendix A).
- **Merge gate (inherits §1.1, binding).** Do not merge `sediment-diagenesis` into `streaming` or the integration target until after the §6 cutover step 3 (the `clearwater_processes_library_plan.md` §6 sequence: close v3 NSM1 CRITICALs → retire v1 → merge `streaming` upstream → rename to `clearwater.processes`). Two porting boundaries cross the cutover and apply to this branch identically to Step 1/4: v1 retirement converts parity to frozen reference values, and the package rename `clearwater_modules_v3` → `clearwater.processes` touches every Step-3 module. Step 3 is *off the critical path* and lands as a post-cutover v3.x feature.
- **Branch-name convention.** Descriptive kebab-case, no `feature/` prefix (house style; matches `multigroup-algae`).

---

## 1. Scope and Governing Model

### 1.1 What Step 3 delivers

A ClearWater-native **Di Toro / Cerco / SedFlux two-layer, three-reactivity-class (multi-G) sediment diagenesis Process**, delivered as a swappable provider behind the fixed flux interface (§3). It replaces the parameterized constant-flux provider with a mechanistic one that computes the eight bed fluxes from the depositing particulate-organic-matter flux split by reactivity class, the overlying-water concentrations, and temperature.

**Precise invariant (corrected — review finding R1).** The water-column **kinetic equations** in NSM1/NSM2 do not change when the provider is swapped; only the *provenance* of the flux values changes. This is **not** the same as "consumer code is untouched." The integration point is the existing `use_SedFlux` guard/gate plumbing, and it is asymmetric today: `carbon.py` already honors `use_SedFlux`/`JDIC`; `nitrogen.py` and `phosphorus.py` raise `NotImplementedError` when `use_SedFlux=True` (Phase 9.F.C guards) and gate the bed term via a de-facto zero default. Step 3 **must lift the `nitrogen.py`/`phosphorus.py` guards and wire `JNH4`/`JNO3`/`JDIP` through those consumers exactly as `carbon.py` wires `JDIC`.** That guard/gate edit is the deliberate, reviewable Step-3 integration seam — the kinetic forms are unchanged, the gating plumbing is.

This is the accepted standard and the correct level of detail for vertically-averaged rivers. It is **not** a port of NSM2 or W2, **not** a new formulation, and **not** a depth-resolved sediment column (the last is research scope, unnecessary for rivers).

### 1.2 Three-tier framing (the design context)

Sediment diagenesis across the ClearWater lineage is three tiers, not "NSM2 vs W2":

1. **NSM1 (v3 1.0 now):** prescribed constant bed fluxes. No diagenesis. Plus the one proto-diagenesis pool noted in §1.4.
2. **NSM2 (Step 3 target):** the canonical Di Toro / Cerco / SedFlux two-layer multi-G model. Intercompared against SedFlux and CE-QUAL-ICM under Chesapeake-Bay ICM forcing in ERDC/EL **TR-16-11** (Johnson & Zhang 2016), "good" agreement. TR-16-11 is the authoritative NSM2 sediment-diagenesis verification document — a code intercomparison, not a field validation of sediment state variables.
3. **CE-QUAL-W2 v2026.02:** the same Di Toro core **plus an additive envelope** — CH₄/H₂S/NH₃/CO₂ ebullition (`Diagenesis Bubbles Code 01.f90`), a fresh-deposit transient surface layer (`Diagenesis FFT Layer 01.f90`; "FFT" = fluff, not Fourier), bed consolidation/erosion, optional Fe/Mn, dynamic active-layer depth.

The limiting assumptions are **shared by both NSM2 and W2**: two-layer collapse; quasi-steady porewater (W2 relaxes over elapsed simulation time, not the coupling step); constant reactivity-class stoichiometry; linear instantaneous sorption; an either/or CH₄-vs-H₂S switch on a single sulfate threshold; constant burial velocity; an empirical oxygen-dependent phosphate trap standing in for iron-redox. Two capabilities are **missing from both**: benthic-stress / particle-mixing hysteresis (the dominant control on nutrient recycling after repeated low-oxygen events) and silica diagenesis. **Copying W2 does not avoid the design dead-end** — which is why Step 3 is built native, behind a stable interface, with named extension points.

### 1.3 River-first scope (binding, inherited from the merged plan)

ClearWater-Riverine and HEC-RAS-2D are depth-averaged. The Step-3 kinetics are specified for a vertically well-mixed overlying water column. The sediment model itself is intrinsically two-layer (aerobic/anaerobic) — that internal vertical structure is *the model*, not water-column stratification, and is in scope. Reservoir-stratification-only mechanisms in the *water column* (hypolimnetic accumulation, oxycline-gated build-up) are out of scope and are an emergent transport outcome, never encoded here. Step 3 is written so a future vertically-resolved transport driver reuses every state variable, parameter, and flux unchanged (the kernel is well-mixed because the transport grid is, not because the kinetics assume it).

### 1.4 The existing v3 bed pool Step 3 must reconcile (central integration seam)

NSM1 v3 1.0 already carries a **proto-diagenesis bed pool**. The `POM` Process (`src/clearwater_modules_v3/processes/pom.py`) state variable *is* the bed-sediment POM compartment — Fortran `POM2`, Di Toro's lower anaerobic "layer 2" — normalized by active-layer thickness `h2 = 0.1 m` (Di Toro 2001 / QUAL2K v2.11 §5.6 ≈10 cm), with first-order burial (`vb·POM/h2`) and dissolution (`kpom_tc·POM`) only. Its own docstring names the Step-3 successor explicitly: *"Implementing the full two-layer Di Toro diagenesis (separate H₁ aerobic layer, full nutrient flux model) is the future NSM2 sediment-diagenesis scope; v3 NSM1 1.0.0 carries only the H₂ layer with first-order burial/dissolution kinetics."*

**Step 3 must reconcile its multi-G PON/POP/POC reactivity-class bed pools with this existing single lumped `POM2` pool.** This is the bed-side analogue of the water-column OM seam Step 4 §4.A handles. It is the spec's most consequential integration decision (Open Question Q3‑1) — options: (a) Step 3 *subsumes* `POM2`, with `multipool_om=false`/parameterized-flux runs preserving the exact NSM1 `POM` trajectory as a backward-compat contract; (b) Step 3 layers a reactivity-class model *above* a retained `POM2` bookkeeping pool. The merged-plan Tier-2 non-regression contract (parameterized provider ⇒ bit-identical NSM1) constrains this choice.

### 1.5 In the v3 1.x core vs. reserved extension points

| In the v3 1.x Step-3 core (built) | Reserved extension point (schema slot only, not built) |
|---|---|
| Di Toro two-layer (aerobic H₁ / anaerobic H₂) multi-G (G1 labile / G2 refractory / G3 inert) for C, N, P | Biogenic-silica reactivity pool + JSi flux (designed *jointly* with Step-4 silica so Step 4 bakes in no dead-end) |
| The 8-flux interface: JNH4, JNO3, JCH4, JSO4/JH2S, JDIP, JDIC, SOD (§3) | Benthic-stress state + its effect on particle-mixing/diffusion (the largest eutrophic-reservoir gap) |
| Iterative SOD solve with graceful failure (§4.4) | CH₄ gas store + ebullition (fracture-mechanics release + turbulence feedback), Q8 |
| Transient integration of the slow G-pools over the operator-split sub-step; implicit fast porewater partition (§5) | Fresh-deposit transient surface ("fluff") layer + bed consolidation/erosion coupling |
| Empirical oxygen-dependent phosphate trap (W2's mainstay; sufficient for rivers), Q7 | Mechanistic Fe/Mn / pH-coupled phosphate path (matters for seasonally anoxic reservoirs), Q7 |
| Constant active-layer depth `H₂` (fixed, Di Toro standard) | Dynamic active-layer depth |

The discipline (the "don't paint into corners" directive): write the state schema and per-step solve so each reserved item is a **localized later addition, not a rewrite**.

---

## 2. References and Conformance

**Validation hierarchy (binding — Decision #7, two-level).** Two anchors with distinct, complementary roles; neither subsumes the other:

1. **Primary port-fidelity regression gate (merge-blocking):** the **Fortran NSM2** (HEC-RAS-WQ) sediment diagenesis source. It is the source-of-record for every rate constant, stoichiometric ratio, and temperature-correction coefficient, and the bit/float-level regression target. There is no v1 NSM2 and no Python prototype; the V&V chain is **Fortran NSM2 → v3** (mirrors NSM1 Fortran→v1→v3, minus the v1 leg). This gate catches port/transcription drift (the §7.4 failure class) and **blocks merge** on failure.
2. **Primary scientific-credibility anchor (investigated, not auto-failed):** the **TR-16-11 intercomparison** vs. SedFlux and CE-QUAL-ICM (§7.1). It establishes peer-model agreement — the strongest part of the public NSM2 sediment-diagenesis V&V record. Divergence is investigated and explained, not auto-failed.

§7.1 is the credibility anchor; the Fortran regression is specified as Tier in §7 / §8 S3-4. The earlier loose phrase "primary regression anchor" for TR-16-11 is replaced by "primary scientific-credibility anchor" to remove the §2↔§7.1 collision (review finding R4).

**Authoritative formulation references:** ERDC/EL **TR-16-1** (NSM II theory; full equation derivation, default coefficients, expert-reviewed) and **TR-16-11** (Johnson & Zhang 2016; the diagenesis testing/intercomparison program). Primary literature: **Di Toro (2001)** *Sediment Flux Modeling*; **Cerco & Cole** (CE-QUAL-ICM); **DiToro & Fitzpatrick** (SedFlux); **Chapra (1997)** Ch. 25.

**Cross-checks (idea source, not conformance target):** CE-QUAL-W2 v2026.02 diagenesis source (`Diagenesis Sediment Flux Model 05.f90` core + `Model 03.f90` bed + `Bubbles`/`FFT` + I/O), QUAL2Kw §5.6. Per project convention a capability present in a cross-check but absent in Fortran NSM2 is a *candidate*, not a deficiency; W2 is a cross-check, not the oracle. W2's documented deviations are explained, not chased (§7.3).

---

## 3. The Flux Interface — the Central Contract

The flux interface is the load-bearing design element. Any provider meeting it is interchangeable; water-column kinetics never change when the provider is swapped.

### 3.1 Provider abstraction

```
SedimentFluxProvider  (abstract)
  ├─ ParameterizedProvider   # exists today: scalar-global / per-cell constants (NSM1 v3 1.0 pattern)
  ├─ TimeSeriesProvider      # optional: time series or spatial maps (interface-free win)
  └─ DiToroProvider          # Step 3: mechanistic two-layer multi-G
```

`SedFlux` is a v3 `Process` (`processes/base.py:Process`) registered via `ProcessFactory.register("SedFlux")`, configured by YAML to select the provider. It runs **first** in the Section-5 process order so bed fluxes are available to all consumers within the timestep.

### 3.2 Interface inputs (consumed by every provider)

| Input | Units | Source |
|---|---|---|
| Depositional particulate-OM flux, by reactivity class (G1/G2/G3) for C, N, P — and biogenic Si when the Si extension is active | g·m⁻²·d⁻¹ | settling/deposition flux from the water-column OM process(es). **Parameterized provider ignores it.** Di Toro provider consumes it. **The water-column→sediment mapping is NOT 1:1 (review finding R6)** and must be specified in S3-0, not assumed: only *particulate* pools deposit (dissolved DON/DOP/DOC/RDOC/LDOC do not settle to the bed); with Step-4 multi-pool OM the mapping is `LPON/LPOP/LPOC → G1`, `RPON/RPOP/RPOC → G2`, and a defined inert split `→ G3` (a parameterized refractory-inert fraction); with NSM1 lumped OM a single labile/refractory(/inert) split is applied at the interface. |
| Overlying-water concentrations: DO, NH4, NO3, DIP, DIC, CH4, H2S, (DSi), SO4-proxy | mg·L⁻¹ | registry — **previous** sub-step's values (SedFlux runs first; operator-split lag, §6 / review finding R7) |
| Overlying-water temperature | °C | registry |
| Water depth, bed area / wetted area, active-layer thickness `H₂` | m, m², m | registry / parameters |

### 3.3 Interface outputs (the fixed flux set)

| Flux | Symbol | Units | Consumer (existing v3 site) |
|---|---|---|---|
| Sediment oxygen demand | `SOD` | g-O₂·m⁻²·d⁻¹ | `dox.py` (replaces `SOD_tc` Arrhenius primitive) |
| Ammonia flux | `JNH4` | g-N·m⁻²·d⁻¹ | `nitrogen.py` (replaces `ammonium_from_bed`/`rnh4_20`) |
| Nitrate flux | `JNO3` | g-N·m⁻²·d⁻¹ | `nitrogen.py` |
| Phosphate flux | `JDIP` | g-P·m⁻²·d⁻¹ | `phosphorus.py` (replaces `DIPfromBed`/`rpo4_20`) |
| Dissolved inorganic carbon flux | `JDIC` | g-C·m⁻²·d⁻¹ | `carbon.py` (replaces `JDIC` constant) |
| Methane flux (escaping, aqueous) | `JCH4` | **g-O₂·m⁻²·d⁻¹ (O₂-equiv)** — corrected per D-F1, see note | Step-4 `CH4` (re-oxidized by water-column kinetics) |
| Sulfide flux (escaping) | `JH2S` | **g-O₂·m⁻²·d⁻¹ (O₂-equiv)** — corrected per D-F1, see note | Step-4 `H2S` (re-oxidized by water-column kinetics) |

> **D-F1 units correction (S3-1, binding; `nsm2_sediment_diagenesis_fortran_extraction.md` §9.4).** The authoritative NSM2 Fortran emits `JCH4`/`JH2S` (and `JSO4`) in **g-O₂·m⁻²·d⁻¹ oxygen-equivalents**, with `JCH4 = CSODmax − CSOD_CH4` and a separate `JCH4g` gas/ebullition term — i.e., the Decision-#8 SOD-vs-escaping partition is NSM2's *own native structure*, not an imposed one. Per Decision #7 (Fortran is the port-fidelity baseline) the provider emits O₂-equivalents; Step-4 CH₄/H₂S consumers convert from O₂-equivalents as needed. The earlier "g-C/g-S" labelling in this table and the S3-0 `SedimentFluxes` dataclass was incorrect and is superseded here.
| Silica flux *(extension)* | `JSi` | g-Si·m⁻²·d⁻¹ | Step-4 `DSi` |

**Sign convention (corrected — review finding R2).** Solute fluxes (`JNH4`, `JNO3`, `JDIP`, `JDIC`, `JCH4`, `JH2S`, `JSi`) are positive = sediment → water column (a water-column source). **`SOD` is the exception: it is an oxygen *sink* on the water column** (oxygen consumed at/into the bed); the DO consumer subtracts it. Each consumer divides the areal flux by water depth to a volumetric rate (existing `JDIC / depth`, `SOD_tc / depth` pattern).

**Oxygen-demand partition (review finding R3 — see Decision #8, §9).** The CH₄/H₂S oxidized *within the sediment aerobic layer* is already counted in `SOD` (as CSOD). Only the *escaping* aqueous CH₄ and H₂S are delivered as `JCH4`/`JH2S` mass fluxes, and their oxygen demand is incurred by the **Step-4 water-column** CH₄/H₂S oxidation kinetics. The escaping fraction's demand **must be excluded from `SOD`** or oxygen is double-counted (merged-plan Risk row "CH₄/H₂S O₂-demand double-counts with SOD"). The exact partition policy is Decision #8.

### 3.4 Symbol mapping to the existing parameterized interface

The Di Toro provider must produce the *same symbols* the parameterized provider produces today, so consumers are untouched. Mapping (extends merged-plan Appendix A):

| v3 parameterized (now) | Di Toro provider (Step 3) | Consumer file |
|---|---|---|
| `SOD_20`·θ^(T−20) | iterative SOD solve | `dox.py` |
| `ammonium_from_bed` (`rnh4_20`) | `JNH4` from N diagenesis | `nitrogen.py` |
| (NO3 bed denit, NSM1 design line 79) | `JNO3` | `nitrogen.py` |
| `DIPfromBed` (`rpo4_20`) | `JDIP` w/ oxic-P trap | `phosphorus.py` |
| `JDIC` (`dic_sed_release_rate`) | `JDIC` from C diagenesis | `carbon.py` |
| `CH4_sed_release` (Step-4 new) | `JCH4` | Step-4 `CH4` |
| `H2S_sed_release` (Step-4 new) | `JH2S`/`JSO4` | Step-4 `H2S` |
| `Si_sed_release` (Step-4 new) | `JSi` *(extension)* | Step-4 `DSi` |

---

## 4. Governing Model (Di Toro Two-Layer Multi-G)

This section specifies model **structure**. Every numeric coefficient is taken from the authoritative Fortran NSM2 / TR-16-1 at implementation time and is **not transcribed into this spec** (the anti-transcription-error discipline, §0.3/§7.4). Where this spec gives a default it is flagged as illustrative and subordinate to the Fortran source.

### 4.1 State schema (persistent bed state — hotstart-bearing)

Per cell, the sediment carries persistent state that survives across timesteps and **must be hotstart-restorable** (`base.py` `init_process`/`from_hotstart` ordering contract — `init_process` sets fresh-start defaults, `from_hotstart` overrides from saved `attrs`):

- **Diagenesis pools (layer 2 / anaerobic H₂):** `POC2_{G1,G2,G3}`, `PON2_{G1,G2,G3}`, `POP2_{G1,G2,G3}` — particulate organic C/N/P by reactivity class (G1 labile, G2 refractory, G3 inert).
- **Porewater / sorbed solutes (layers 1 & 2):** NH4, NO3, PO4, H2S (or HS⁻ + H₂S speciation), CH4, DIC, (DSi). Dissolved + sorbed via linear partition `Kd`.
- **Reserved extension slots (declared, zeroed, not solved in core):** `benthic_stress`; `PSi`/biogenic-Si reactivity pool; `CH4_gas_store`; fresh-deposit/"fluff" layer mass; Fe/Mn/pH-P state.
- **Geometry/parameters:** `H₂` active-layer thickness (fixed in core; dynamic reserved), burial velocity `W₂`, particle-mixing `Dp`, porewater diffusion `Dd`, surface mass-transfer `s = Dd/H₁` (set by the SOD solve).

`H₁` (aerobic layer) is not an independent stored depth; in the Di Toro collapse it is represented through the surface mass-transfer coefficient `s` determined by the SOD iteration.

### 4.2 Diagenesis (production of reactive solutes)

Each particulate class mineralizes by first-order, temperature-corrected kinetics in layer 2:

```
J_diag,X = Σ_G  k_{X,G}·θ_{X,G}^(T−20) · POX2_G · H₂        (X ∈ {C,N,P})
```

Deposition adds to the G-pools (the interface input, §3.2); burial (`W₂`) and mineralization remove. G3 (inert) does not mineralize; it only buries. Reactivity-class stoichiometry is constant (a shared NSM2/W2 limiting assumption — recorded, not "fixed" here; the benthic-stress and dynamic-stoichiometry corrections are reserved extension points, not core).

### 4.3 Two-layer mass balance per solute

For each diagenetically produced solute, a two-layer (aerobic 1 / anaerobic 2) quasi-steady mass balance with: surface exchange to overlying water (`s·([·]₁ − [·]_overlying)`), inter-layer exchange (diffusion `KL12` + particle mixing `ω12`), reaction within each layer (nitrification in 1, denitrification in 2, methanogenesis/sulfate reduction in 2, etc.), linear sorption partition (`fd`, `fp`), and burial. The 2-layer collapse and quasi-steady porewater are shared NSM2/W2 limiting assumptions — Step 3 keeps them in the *core* but adds true transient integration of the slow G-pools (§5), which is the one limiting assumption neither legacy model fixes.

### 4.4 SOD as the coupling closure (iterative solve)

SOD = carbonaceous (CSOD, from CH₄/H₂S oxidation in layer 1) + nitrogenous (NSOD, from nitrification). The aerobic-layer depth enters through `s = Dd/H₁` and `SOD = s·(...)`; `s` and SOD are mutually dependent, solved iteratively (Di Toro's standard root-find on SOD). **Graceful failure (binding):** keep the iterative solve as Di Toro specifies but **do not copy W2's `Lin_Sys` hard `Stop` on a singular matrix** — on non-convergence, fall back (last-converged value or bounded bisection) and emit a diagnostic, never abort the simulation.

### 4.5 CH₄ vs H₂S, and the oxic-P trap (shared limiting assumptions — recorded)

> **S3-1 source-reconciliation note (binding; `nsm2_sediment_diagenesis_fortran_extraction.md` §9.3/§9.5).** Two narrative simplifications in this section are corrected against the authoritative Fortran:
> - **D-F5 (CH₄/H₂S split):** NSM2 does **not** use a literal "either/or on a single threshold." It uses a *smooth half-saturation* partition `JCc_CH4 = JCc·KsSO4/(SO42+KsSO4)` (`CarbonDiagenesis_split_option=1`, the default) **or** a sulfate-reduction-depth method (`=2`). Both are ported; default = 1. The "either/or" wording below is a simplification, not the implemented mechanism.
> - **D-F2 (benthic stress):** §1.5 lists benthic-stress as reserved/not-built. The authoritative NSM2 *unsteady* path (`SedFlux_solution_option=2`) carries an **active simplified benthic-stress `ST`** feeding the particle-mixing velocity `w12` (extraction §6.3). That simplified `ST` **is in the S3-1 core** (required for NSM2-unsteady regression fidelity, Decision #7); **only the fuller commented-out `ISWBEN` hysteresis is the reserved §1.5 extension.** §1.5's "benthic-stress … reserved, not built" is narrowed accordingly.

- **Either/or CH₄/H₂S** on a single sulfate threshold (marine → sulfate reduction → H₂S; freshwater → methanogenesis → CH₄). Never co-resolved. This is a shared NSM2/W2 assumption; the core implements it (via the half-saturation split, see the note above); co-resolution is out of scope. The aqueous CH₄ flux ships in the core; the **CH₄ gas store + ebullition is a reserved extension** (Q8) — the directive default is aqueous flux first.
- **Empirical oxygen-dependent phosphate trap:** oxic-layer P sorption enhancement (`Kdp1 = Kdp2·Δ^(O2/DOcr)`-type form, exact form from Fortran NSM2) standing in for Fe-redox. The core ships this (sufficient for rivers; W2's mainstay). The **mechanistic Fe/Mn/pH-coupled P path is a reserved extension** (Q7) — the directive default is the simple trap with the interface and slot reserved.

---

## 5. Transient Integration via the Operator Split (the defensibility differentiator)

**Corrected framing (review finding R5).** Standard Di Toro / SedFlux / CE-QUAL-ICM **already integrate the slow particulate G-pools (POC2/PON2/POP2) transiently as ODEs** — their multi-year time constants are precisely why they are time-integrated, not quasi-steady. The shared legacy limitation is the *porewater* quasi-steady assumption, and W2's *specific* implementation defect is relaxing the diagenesis update over **elapsed simulation time** (`SD_tc = JDAY − JDAY_INIT`, backward-Euler relaxation) rather than the actual coupling step — a numerical-integration defect, not a structural quasi-steady-vs-transient difference in the G-pools. The earlier draft's "advance the G-pools as ODEs where the legacy models are quasi-steady" mis-attributed the weakness and overclaimed; it is corrected here.

**The actual, narrower, still-valid differentiator.** ClearWater separates reaction from transport with a controlled operator-split sub-step. Step 3 integrates the slow G-pools on **that** sub-step — synchronized with transport and the rest of the kinetics — instead of W2's elapsed-time relaxation, while keeping the **fast porewater partition implicit/quasi-steady within the sub-step exactly as Di Toro does** (Forward Euler, or the per-substep Δ-state pattern — `base.py` pattern (b), which the v3 contract permits alongside Forward Euler, where stiffness warrants). This fixes W2's coupling-step inconsistency and yields a transport-synchronized transient advance; it does **not** claim to replace a quasi-steady G-pool treatment that the canonical models never had. That is the defensible "more than a re-port" claim — stated accurately.

**Sub-step relationship (Open Question Q3‑2):** the diagenesis transient sub-step vs. the model operator-split sub-step — equal, or a Step-3-internal sub-cycling factor for stiff G1 kinetics. Proposed default: advance on the model sub-step; reserve an internal integer sub-cycle parameter (`n_sed_substep`, default 1).

---

## 6. Process Integration

- **v3 `Process` subclass** `SedimentFlux` in `src/clearwater_modules_v3/processes/sediment_flux.py` (flat package layout; there is no `nsm1/`/`nsm2/` subpackage — `processes/*.py` + `utils/sediment.py`). Registered via `@ProcessFactory.register("SedFlux")`.
- **Process order (merged-plan §5, binding):** `SedFlux → Algae → Benthic algae → Multi-pool OM → Nitrogen → Phosphorus → Silica → Carbon/DIC → Methane–Sulfide → DOX → Alkalinity/pH`. SedFlux first so fluxes are available to all consumers. This is a YAML config change, not a code change (v3 declares process order in YAML).
- **Operator-split lag (review finding R7).** Because SedFlux runs first, it consumes the *previous* sub-step's overlying-water concentrations (DO, NH4, NO3, DIP, DIC, CH4, H2S) and the *previous* sub-step's depositional OM flux (produced by the OM/algae processes that run after it). This one-sub-step lag is the same accepted operator-split lag as the merged-plan §5 `f_Si`/`f_CO2` couplings — intentional, not an ordering defect — but it specifically lags the SOD↔DO feedback, which the SOD iterative solve (§4.4) must tolerate (it solves against last sub-step's overlying DO). Stated here so it is not discovered at validation.
- **Persistent state ⇒ hotstart contract:** `SedimentFlux` defines `output_variables` (the bed pools/fluxes it writes — so the wet-mask masks only outputs, not read-only forcings; C5 fix pattern), `init_process` (fresh-start bed initial conditions), and `from_hotstart` (restore every persistent bed pool from saved `attrs` — omitting any pool silently diverges fresh vs. resumed runs).
- **Backward compatibility:** with the parameterized provider (or `use_SedFlux=False`), the system reproduces the NSM1 v3 1.0 trajectory exactly — the merged-plan Tier-2 non-regression contract. The §1.4 `POM2` reconciliation decision (Q3‑1) is bound by this.

---

## 7. Validation Plan (three layers)

### 7.1 Primary scientific-credibility anchor — TR-16-11 intercomparison

*(Decision #7: this is the scientific-credibility anchor — peer-model agreement, investigated not auto-failed. The merge-blocking port-fidelity gate is the Fortran NSM2 → v3 regression, §2 / §7 Tier 5 / §8 S3-4.)*

Reproduce the TR-16-11 three-way intercomparison of NSM II vs. **SedFlux** and **CE-QUAL-ICM**, using the consistent kinetic coefficients, initial conditions, and water-column depositional fluxes drawn from the calibrated Chesapeake-Bay ICM application (1991–2000) documented there. This is `legacy_modules_validation_status.md` §5 item 5 (the legacy→v3 continuity check that surfaces port drift). It is a code intercomparison, **not a field validation of sediment state variables** — TR-16-11 explicitly scopes field validation out, and Step-3 communications must not overstate it.

### 7.2 Numerical-correctness tests (the published record's gap)

The published record has essentially one numerical-correctness check (the analytical sediment-methane-at-saturation case). Step 3 adds:
- **Analytical methane-at-saturation** — reproduce the known analytical-vs-numerical divergence at CH₄ saturation; re-check specifically (TR-16-11 flags it).
- **MMS** for the transient G-pool solver (method of manufactured solutions; closes the gold-standard MMS item for the sediment set).
- **Closed-system mass conservation** for C, N, P (and Si when the extension is active): inputs (deposition) = Σ(efflux to water column) + Δ(stored bed pools) + **burial loss** (+ gas escape when the ebullition extension is active). The system is closed *only with burial and gas as explicitly accounted sink terms* (review finding R8) — a naive "deposition → diagenesis → flux" balance is not closed because burial permanently removes mass. Zero leakage to float tolerance once those terms are included.
- **Steady-vs-unsteady consistency** for POC/PON/POP (the TR-16-11 internal consistency check).

### 7.3 Cross-check vs CE-QUAL-W2 v2026.02 (idea source, not gate)

Compare C/N/P/S fluxes against W2, *knowing W2's documented deviations* so differences are explained, not chased. Divergence is investigated and reported, not auto-failed. W2 is a cross-check, not the oracle.

### 7.4 Defects NOT to inherit (binding)

- W2 `SD_KappaH2Sp1` declared but never assigned → zeroes marine particulate-sulfide oxidation. Do not reproduce.
- W2 `Lin_Sys` hard-`Stop` on a singular matrix. Replace with graceful fallback (§4.4).
- Older-W2 `CSODmax` exponent error (`**2.0` vs corrected `**0.5`) — relevant only if reading older W2; current W2 is fixed.
- W2 Fe/Mn matrix divide-by-near-zero — treat the W2 Fe/Mn path as the least-mature reference; the core ships the simple oxic-P trap (Q7).
- The anti-transcription discipline: every constant is read from the authoritative Fortran NSM2 at implementation time; none is transcribed from this spec, from memory, or from a prior port. (The `0.0061`/`0.0432` `alphas` episode is the cautionary precedent — and is *unrelated* to nutrient diagenesis, §0.3.)

---

## 8. Phased Implementation Plan

Off the critical path; runs in its own worktree off `streaming`; lands post-cutover (§0.4). Estimates assume Claude codes, author reviews at phase boundaries. Expands the merged-plan §6 Step-3 sketch.

| Phase | Scope | Deliverable | Est. | Depends on |
|---|---|---|---|---|
| **S3-0** | Gap analysis + interface & schema lock. Catalog the §1.4 `POM2` reconciliation; lock the §3 flux interface; define the §4.1 state schema with all §1.5 extension slots reserved; resolve Q3‑1/Q3‑2. | `design/nsm2_sediment_diagenesis_gap_analysis.md`; provider abstraction + parameterized provider refactor (no behavior change — Tier-2 parity green). | 2–3 d | streaming only |
| **S3-1** | Di Toro core: two-layer multi-G C/N/P; diagenesis; two-layer balances; iterative SOD with graceful failure; CH₄/H₂S either-or; oxic-P trap. | `DiToroProvider`; analytical methane-at-saturation + closed-system conservation green. | 6–8 d | S3-0 |
| **S3-2** | Transient G-pool integration over the operator-split sub-step; implicit fast porewater. | Transient solver; MMS green; steady-vs-unsteady consistency green. | 2–3 d | S3-1 |
| **S3-3** | Provider swap; confirm zero water-column code change; full Section-5 reorder in YAML. | Di Toro provider live; NSM1/NSM2 water-column code byte-unchanged; integrated system green. | 1–2 d | S3-2; (Step-4 §4.A for *mechanistic* per-pool deposition — parameterized fallback otherwise) |

> **S3-3 closeout / author scoping decision (2026-05-17).** The S3-3 *provider-swap seam* is complete and verified: `SedFlux` registered; the `nitrogen.py`/`phosphorus.py` Phase-9.F.C `use_SedFlux` `NotImplementedError` guards retired and the `JNH4`/`JNO3`/`JDIP`/`SOD` consumers wired (gated inside the primitives, mirroring `carbon.py`); `use_SedFlux=False` **bit-identical** to the Tier-2 baseline `6c10f36` (Decision #1 "parallel"); 374 NSM1+sediment tests pass; the **Fortran-equivalence port-fidelity gate** (Decision #7) is green (deposition routing == `SedimentPOM` ext §4; steady-state G-pool closed-form == `:995`; exact stoichiometry). **The live `SedFlux.run()` deposition-routing adapter and the NSM2 coupled demo are deferred to Step-4 by author decision** — they require Step-4 §4.A multi-pool OM (`LPOC/RPOC/...`); the NSM1-lumped→reactivity-class split is a calibration-relevant approximation deliberately *not* baked here. This honors the spec's own S3-3 dependency note ("parameterized fallback otherwise"). Net: the §8 S3-3 deliverable "Di Toro provider live; water-column code byte-unchanged" is met (provider is selectable and wired; mechanistic *coupling* of the deposition input lands with Step-4); "integrated system green" (a full NSM2 coupled run) moves to the Step-4 join.
| **S3-4** | Validation: TR-16-11 intercomparison (SedFlux/ICM); W2 cross-check. | TR-16-11 regression anchor green; W2 deviations documented. | 3–4 d | S3-3 |
| **S3-5** | Extension points landed *as needed per application* (not in v3 1.x core): benthic-stress hysteresis & silica diagenesis are the priority pair (silica designed jointly with Step-4 §4.D); ebullition + fluff per Q8. | Per-extension deliverables. | scoped per application | S3-4; Step-4 silica for the Si extension |

**Core path (S3-0…S3-4): ~14–20 working days**, excluding extensions. (The merged-plan sketch said ~10–14 d for S3-0…S3-3; this spec widens it for the explicit `POM2` reconciliation, the MMS/conservation suite, and the TR-16-11 reproduction effort.)

**Step-4 relationship (not a Step-1 relationship):** S3-0…S3-2 need only `streaming` + the parameterized interface. S3-3's *mechanistic* fidelity wants Step-4 §4.A per-pool deposition as the reactivity-class input; against the NSM1 lumped/parameterized input it proceeds independently. Step 3 never waits on Step 1 or Step 2.

---

## 9. Open Questions (proposed defaults — confirm or override)

House style: proposed default + please confirm. **Eight decision points:** Q3‑1…Q3‑4 (new, Step-3-specific), Q7/Q8 (carried from merged-plan §9), and Decision #7/#8 (elevated to author decisions by review findings R4/R3). Each is recorded below with the author's resolution as it is decided in session.

1. **Q3‑1 — `POM2` reconciliation (§1.4).** How does Step 3 relate its multi-G layer-2 pools to the existing NSM1 `POM`/`POM2` bed pool? **Reframed by review finding R9:** the original "subsume" default is in tension with the Tier-2 bit-identical-when-parameterized contract. Options: **(a) subsume** — Di Toro pools replace `POM2`; parameterized/`use_SedFlux=False` runs must still reproduce the exact NSM1 `POM` trajectory (riskier: the Di Toro G-pool structure differs from NSM1's single first-order pool, so bit-identity must be engineered); **(b) parallel** — keep the NSM1 `POM` Process untouched on the parameterized path (bit-identity guaranteed by construction), engage Di Toro multi-G pools only in mechanistic mode, with `POM2` a derived diagnostic (`G1+G2+G3`) in that mode (safer for Tier-2; mild state redundancy in mechanistic mode only). *Revised proposed default: (b) parallel — protect the Tier-2 contract structurally rather than by engineering bit-identity through a different pool structure.* **[AUTHOR DECISION 2026-05-17: (b) PARALLEL.** The NSM1 `POM` Process is left untouched on the parameterized path (bit-identity by construction, no engineered proof needed); Di Toro multi-G pools are engaged only in mechanistic mode; `POM2` is a derived diagnostic (`G1+G2+G3`) in mechanistic mode only. S3-0 must catalog every `POM`/`h2` consumer and confirm the parameterized path never touches the Di Toro pools. The mild state redundancy in mechanistic mode is accepted.]**
2. **Q3‑2 — Diagenesis sub-step (§5).** Advance G-pools on the model operator-split sub-step; reserve an internal integer sub-cycle `n_sed_substep` (default 1) for stiff G1. *Proposed default: model sub-step, sub-cycle reserved off.* **[AUTHOR DECISION 2026-05-17: model operator-split sub-step; `n_sed_substep` parameter reserved, default 1 (off), to be enabled only if a stiff-G1 application appears.]**
3. **Q3‑3 — Active-layer depth.** Fixed `H₂` (Di Toro standard; ≈0.1 m, matching the existing v3 `h2`) in the core; dynamic active-layer depth is a reserved extension. *Proposed default: fixed `H₂`, reuse the existing v3 `h2` value/parameter for continuity.* **[AUTHOR DECISION 2026-05-17: fixed `H₂`, reuse the existing v3 `h2` parameter/value; H₁ implicit via the SOD surface mass-transfer coefficient; dynamic active-layer depth remains a reserved §1.5 extension.]**
4. **Q3‑4 — H₂S speciation.** Track total sulfide as a single state in the core (Di Toro standard) vs. explicit HS⁻/H₂S speciation. *Proposed default: total sulfide single state; pH-coupled speciation deferred with the Fe/pH-P extension (Q7).* **[AUTHOR DECISION 2026-05-17: single total-sulfide state with partition coefficient (Di Toro standard); pH-coupled HS⁻/H₂S speciation bundled into the reserved Fe/pH-coupled-P extension (Decision #5/Q7).]**
5. **Q7 — Fe/Mn/pH-coupled P scope (carried from §9.7).** Ship the simple oxygen-dependent phosphate trap (sufficient for rivers; W2's mainstay); reserve the interface + extension slot for the mechanistic iron path. *Proposed default: simple trap, slot reserved.* **[AUTHOR DECISION 2026-05-17: simple oxygen-dependent phosphate trap in the core; mechanistic Fe/Mn/pH-coupled-P path reserved as a §1.5 extension, and it carries the Q3‑4 pH-coupled sulfide speciation. W2 Fe/Mn code is treated as the least-mature reference (§7.4 defects).]**
6. **Q8 — Methane bubble-release ordering (carried from §9.8).** Ship aqueous methane flux first; CH₄ gas store + ebullition (fracture-mechanics + turbulence feedback) as a reserved extension, not in the first Step-3 delivery. *Proposed default: aqueous flux first, ebullition reserved.* Confirm whether ebullition must instead be in the first delivery for organic-rich shallow-sediment applications. **[AUTHOR DECISION 2026-05-17: aqueous CH₄ flux only in the first delivery; CH₄ gas store + fracture-mechanics ebullition + turbulence feedback reserved as a §1.5 extension (priority pair with benthic-stress/silica, §8 S3-5). Accepted limitation recorded: CH₄ export under-predicted / sediment C over-retained in organic-rich shallow depositional reaches until the extension lands — applications dominated by such reaches must prioritize the ebullition extension.]**
7. **Decision #7 — Validation hierarchy (elevated by review finding R4).** The spec/source docs disagree on the "primary" anchor: §2 / merged-plan §7 Tier 5 call **Fortran NSM2 → v3** the regression baseline; directive §4.E item 6 / §7.1 call the **TR-16-11 intercomparison** the primary regression anchor. These are different validation kinds. **[AUTHOR DECISION 2026-05-17: two-level hierarchy. Fortran NSM2 → v3 = the primary PORT-FIDELITY regression gate (bit/float-level, merge-blocking). TR-16-11 vs. SedFlux/CE-QUAL-ICM = the primary SCIENTIFIC-CREDIBILITY anchor (peer-model agreement; divergence investigated and explained, not auto-failed). §2 and §7.1 reconciled accordingly (below).]**
8. **Decision #8 — CH₄/H₂S flux ↔ SOD oxygen-demand partition (elevated by review finding R3).** To avoid double-counting O₂ between in-sediment CSOD and water-column CH₄/H₂S re-oxidation. **[AUTHOR DECISION 2026-05-17: SedFlux delivers (i) `SOD` including only the CH₄/H₂S oxidized within the sediment aerobic layer (CSOD — the natural output of the Di Toro two-layer solve) and (ii) `JCH4`/`JH2S` as the **escaping** aqueous mass fluxes (g-C, g-S); the escaping fraction's O₂ demand is incurred solely by the Step-4 water-column oxidation kinetics and is excluded from `SOD`. A Tier-1 O₂-budget test asserts the two paths are non-overlapping (merged-plan Risk row "CH₄/H₂S O₂-demand double-counts with SOD"). §3.3 already states this partition.]**

---

## 10. Risks and Mitigations

| Risk | Prob. | Impact | Mitigation |
|---|---|---|---|
| Step-3 branched off `multigroup-algae`, inheriting Step-1 churn and the §1.1 gate violation | Low (this spec) | High | §0.4: branch off `streaming` in a separate worktree; verified independent |
| `POM2` reconciliation breaks NSM1 Tier-2 parity | Medium | High | Q3‑1 default = subsume with bit-identical parameterized-run regression gate; S3-0 catalogs every `POM`/`h2` site before code |
| Built as a fixed simplified model, locking out reservoir capability | Medium | High | §1.5 extension-point table is a binding review checklist; schema slots reserved in S3-0; TR-16-11 anchor |
| Implementer hunts for a non-existent "draft to supersede" (§0.3) | Medium | Low | §0.3 correction; greenfield stated explicitly; memory + merged-plan §4.E item 7 to be annotated |
| SOD iteration non-convergence aborts the run (W2 `Lin_Sys` defect) | Medium | Medium | §4.4 graceful fallback is binding; never copy the hard `Stop` |
| Transcription error in a rate constant (the `alphas` precedent) | Medium | Medium | §7.4 discipline: constants read from Fortran NSM2 at implement time, never transcribed; closed-system + TR-16-11 catch drift |
| TR-16-11 forcing dataset/coefficients hard to reconstruct | Medium | Medium | S3-0 sources the ICM Chesapeake forcing early; if unreconstructable, document and fall back to SedFlux-vs-v3 with published coefficients, flag for author |
| Merged before the §6 cutover gate | Low | High | §0.4 merge gate inherits §1.1; off-critical-path, post-cutover v3.x |

---

## 11. Approval Criteria

Approved when the author has reviewed and accepted: (1) the §0.2 independence finding and §0.3 scoping correction; (2) the §0.4 branch/worktree/merge-gate strategy as binding; (3) the §1 scope, three-tier framing, and §1.5 core-vs-extension split; (4) the §3 flux interface as the central contract; (5) the §4 governing-model structure with Fortran NSM2 as the constant source-of-record; (6) the §5 transient-integration approach as the defensibility differentiator; (7) the §7 validation plan with TR-16-11 as the regression anchor and the §7.4 defects-not-to-inherit list; (8) the §8 phased plan and estimates; (9) resolutions to the §9 open questions.

Once approved, Step-3 implementation begins at Phase S3-0 in the `sediment-diagenesis` worktree off `streaming`.
