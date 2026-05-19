# NSM2 Multi-Pool Organic Matter — Authoritative Fortran Extraction (S4-1a)

**Status:** S4-1a deliverable — the authoritative reference for the S4-1 implementation. Every rate constant, θ, split fraction, and stoichiometric ratio below is verbatim from the NSM2 Fortran with `file:line`; **the v3 port reads constants only from this doc — nothing invented** (project V&V discipline; merged plan §7/§311).
**Source:** `/Users/todd/GitHub/ecohydrology/HEC-RAS-WQ/NSMIISource files/` (NSM2 Fortran, HEC-RAS-WQ — the regression baseline).
**Branch:** `nsm2-features/step4`. **Date:** 2026-05-17.
**Companion:** Step-3 join contract `nsm2_sediment_diagenesis_fortran_extraction.md §4` (branch `sediment-diagenesis`); S4-0 `nsm2_multipool_om_gap_analysis.md`.

File shorthand: `Carbon=modCarbon.f90`, `Nitrogen=modNitrogen.f90`, `Phosphorus=modPhosphorus.f90`, `Algae=modAlgae.f90`, `BAlgae=modBenthicAlgae.f90`, `GP=modGlobalParam.f90`, `Main=modMain.f90`, `DLL=modDLL.f90`.

## 1. Pool state set & units

Carbon has **four** organic C pools (refractory+labile, particulate+dissolved); N and P each have **three** (refractory+labile particulate + a single dissolved). Only carbon splits the dissolved pool.

| Pool | Units | Citation |
|---|---|---|
| `RPON`/`LPON`/`DON` | mg-N/L | `Main:66-68` |
| `RPOP`/`LPOP`/`DOP` | mg-P/L | `Main:70-72` |
| `RPOC`/`LPOC`/`RDOC`/`LDOC` | mg-C/L | `Main:74-77` |
| `DIC` | **mol/L** | `Main:73` |

Diagnostics (not integrated): `DOC=LDOC+RDOC`, `POC=RPOC+LPOC` (`Carbon:480-481`); `TON=DON+LPON+RPON+Σ Ap·rna` (`Nitrogen:497-500`); `TOP` analogous (`Phosphorus:375-378`).

**Naming reconciliation (author decision — see §8 D1):** NSM2 keeps **both** `RDOC` and `LDOC`. The merged plan §4.A wrote `RDOC/LDOC` too — consistent; confirm the v3 port keeps both dissolved-C pools (do not collapse to a single `DOC` state).

## 2. Hydrolysis (particulate → dissolved); `f = rc20·θ^(T−20)` (`DLL:616-622`)

| Pool | k (rc20, 1/d) | θ | → dest | rate expr | cite |
|---|---|---|---|---|---|
| RPOC | `krpoc` 0.0025 | 1.047 | **RDOC** (v3, D2 correction) · LDOC (Fortran) | `krpoc_tc·RPOC` | `Carbon:110,276` |
| LPOC | `klpoc` 0.075 | 1.047 | **LDOC** | `klpoc_tc·LPOC` | `Carbon:114,299` |
| RPON | `krpon` 0.001 | 1.02 | DON | `krpon_tc·RPON` | `Nitrogen:108,299` |
| LPON | `klpon` 0.08 | 1.02 | DON | `klpon_tc·LPON` | `Nitrogen:112,322` |
| RPOP | `krpop` 0.001 | 1.07 | DOP | `krpop_tc·RPOP` | `Phosphorus:88,227` |
| LPOP | `klpop` 0.1 | 1.07 | DOP | `klpop_tc·LPOP` | `Phosphorus:92,250` |

No DO limitation on hydrolysis. θ is **per-element** (C 1.047, N 1.02, P 1.07) — carry per-process, not shared. In the Fortran, **both RPOC and LPOC hydrolyze into LDOC** and `RDOC` receives no hydrolysis input. **D2 RESOLVED (deliberate divergence): v3 routes `RPOC → RDOC`** (reactivity-class-preserving, CE-QUAL-W2-consistent); `LPOC → LDOC` is kept (matches W2). See §8-D2.

## 3. Mineralization / oxidation (dissolved → inorganic), DO-Monod

| Pool | k (rc20, 1/d) | θ | Ks (mg-O/L) | dest | cite |
|---|---|---|---|---|---|
| DON | `kdon` 0.018 | 1.02 | `KsOxmn` 0.5 | NH4 | `Nitrogen:116,147,345-351,404` |
| DOP | `kdop` 0.22 | 1.08 | `KsOxmp` 1.0 | TIP | `Phosphorus:96,114,273-279,325` |
| RDOC | `krdoc` 0.0025 | 1.047 | `KsOxmc` 1.0 | DIC | `Carbon:118,146,328` |
| LDOC | `kldoc` 0.05 | 1.047 | `KsOxmc` 1.0 | DIC | `Carbon:122,351` |

Form: `min = FOx·k_tc·pool`, `FOx = DOX/(Ks+DOX)`; when `Ks+DOX≤0` → `min=0`. **`FOxmc` is computed once in RDOCKinetics (`Carbon:322-326`) and reused for LDOC (`Carbon:351`)** — replicate exactly or recompute identically (D3). N/P compute `FOxmn`/`FOxmp` locally in the else-branch only (D3 asymmetry).

**DIC production:** `dDICdt += RDOC_DIC_Min/12000 + LDOC_DIC_Min/12000` (`Carbon:422`); `12000` = mg-C per mol-C (DIC is mol/L). The gO2:gC = `roc=32/12` (`Carbon:100`) O₂ demand is applied in `modDOX` (out of scope here; S4-1 wires DOC-oxidation O₂ demand to the v3 DOX process). Define a named `MG_C_PER_MOL_C=12000.0` (D4).

**LDOC denitrification sink:** `LDOC_Denit = rcndn·NO3_Denitrification`, `rcndn = 5·12/4/14 ≈ 1.0714 gC/gN` hardcoded (`Carbon:343,353`). `NO3_Denitrification` is produced in `modNitrogen` (`Nitrogen:424`, `kdnit` 0.002, θ 1.045, `KsOxdn` 0.1). **Nitrogen must run before Carbon** (D5; §7).

## 4. Settling

Two distinct velocities (defaults equal but separately settable — keep independent, D7): `vsr` 0.01 m/d (refractory, `GP:79-81`), `vsl` 0.01 m/d (labile, `GP:83-85`). Form `vs/depth·pool` (mg/L/d). Refractory pools (RPOC/RPON/RPOP)→`vsr`; labile (LPOC/LPON/LPOP)→`vsl` (`Carbon:278,301`; `Nitrogen:301,324`; `Phosphorus:229,252`). Dissolved pools do not settle. No DO dependence.

## 5. Algal & benthic-algae **mortality** → OM routing (respiration → inorganic only)

Stoich (defaults): phyto `rca=40/1000`, `rna=7.2/1000`, `rpa=1/1000` mg-X/µg-Chla (`Algae:95-105`); benthic `rcb=40/100`, `rnb=7.2/100`, `rpb=1/100` mg-X/mg-Ab (`BAlgae:98-108`). `AlgalDeath(i)=kdp_tc(i)·Ap(i)` (`Algae:482`, `kdp` 0.15, θ 1.07); `BenthicDeath=kdb_tc·Ab` (`BAlgae:442`, `kdb` 0.3, θ 1.047). **Respiration routes to DIC/NH4/TIP directly, NOT to OM pools** — only death flows into OM (`Carbon:382,413`; `Nitrogen:369,395`; `Phosphorus:297,316`).

Phyto split (summed over `i=1..nAp`): `Algae_<pool> += F·r·AlgalDeath(i)`:

| Element | Frac defaults | residual → | cite |
|---|---|---|---|
| C | `Frpocp`0.8, `Flpocp`0.1, `Frdocp`0.05 | LDOC (=0.05) | `Carbon:126,130,134,273,296,319,348` |
| N | `Frponp`0.8, `Flponp`0.15 | DON (=0.05) | `Nitrogen:139,143,296,319,342` |
| P | `Frpopp`0.8, `Flpopp`0.15 | DOP (=0.05) | `Phosphorus:106,110,224,247,270` |

Benthic split: `BenthicAlgae_<pool> = Fb·Fw·F·r·BenthicDeath/depth` (gated `use_BAlgae`); `Fb`0.9 (`BAlgae:169`), `Fw`0.9 (`BAlgae:173`); `Frpocb`0.8/`Flpocb`0.1/`Frdocb`0.05 (`Carbon:281,304,331,356`); `Frponb`0.8/`Flponb`0.1 (`Nitrogen:304,327,354`); `Frpopb`0.8/`Flpopb`0.1 (`Phosphorus:232,255,282`). Residual → LDOC/DON/DOP.

dt assembly examples: `dRPOCdt = Algae_RPOC − RPOC_LDOC_Hyd − RPOC_Settling + BenthicAlgae_RPOC` (`Carbon:287`); `dLDOCdt = RPOC_LDOC_Hyd + LPOC_LDOC_Hyd + Algae_LDOC − LDOC_DIC_Min − LDOC_Denit + BenthicAlgae_LDOC` (`Carbon:362-363`); `dDONdt = RPON_DON_Hyd + LPON_DON_Hyd + Algae_DON − DON_NH4_Min + BenthicAlgae_DON` (`Nitrogen:360`); `dDOPdt` analogous (`Phosphorus:288`).

## 6. Consolidated default parameter table

(Every constant has a `Set*` user-override case; defaults are the hardcoded initializers. `rcndn`, `roc`, `12000` are hardcoded non-settable.)

`krpoc=0.0025`,`klpoc=0.075`,`krdoc=0.0025`,`kldoc=0.05` (θ all 1.047); `Frpocp=0.8`,`Flpocp=0.1`,`Frdocp=0.05`; `KsOxmc=1.0`. `krpon=0.001`,`klpon=0.08`,`kdon=0.018` (θ 1.02); `kdnit=0.002`(θ1.045); `Frponp=0.8`,`Flponp=0.15`; `KsOxmn=0.5`,`KsOxdn=0.1`. `krpop=0.001`,`klpop=0.1`,`kdop=0.22` (θ 1.07,1.07,1.08); `Frpopp=0.8`,`Flpopp=0.15`; `KsOxmp=1.0`. `vsr=0.01`,`vsl=0.01` m/d; `focm=0.4`. `kdp=0.15`(θ1.07), `kdb=0.3`(θ1.047); `rca=0.04`,`rna=0.0072`,`rpa=0.001`; `rcb=0.4`,`rnb=0.072`,`rpb=0.01`. `Fb=0.9`,`Fw=0.9`; benthic `Fr*b/Fl*b` as §5. `rcndn=5·12/4/14`, `roc=32/12`, `MG_C_PER_MOL_C=12000`. (Full file:line per §1–5.)

## 7. Process ordering (`Main:1421-1433`)

GlobalParams → **Algae → BenthicAlgae** → CBOD → SedFlux → **Nitrogen (produces `NO3_Denitrification`)** → Phosphorus → MethaneSulfide → **Carbon (consumes `NO3_Denitrification`; internal RPOC→LPOC→RDOC→LDOC→DIC)** → Silica → O2 → Pathogen/Alk. Forward-Euler explicit (integration external). v3 port must: algae/benthic before OM; **Nitrogen before Carbon**; within Carbon keep RPOC→LPOC→RDOC→LDOC→DIC and the shared `FOxmc`.

## 8. Author-decision forks — RESOLVED 2026-05-17

**Resolutions:** D2 → deliberate divergence, v3 corrects `RPOC→RDOC` (below). D6 → v3 adds a non-silent Σ≤1 validation/warning over the Fortran (below). **D1/D3/D4/D5/D7–D10 → replicate the Fortran faithfully**, with a standing instruction: if any replicated behavior is later found to contradict the canonical science (W2/QUAL2Kw/Chapra/etc.), **stop and follow up with the author — do not silently "fix"** (the D2 process is the template).

- **D1** Keep both `RDOC`+`LDOC` (matches §4.A). Replicate Fortran.
- **D2 — RESOLVED (deliberate divergence from NSM2 Fortran):** the Fortran routes both RPOC and LPOC → LDOC; `RDOC` gets no hydrolysis input. Canonical cross-check: **CE-QUAL-W2 v2026.02 preserves reactivity class** — `RPOM→RDOM` / `RPOC→RDOC` (`water-quality.f90:1690, 2623`), `LPOM→LDOM` (`:1677, 2612`), with *distinct* `RPOMHK`/`LPOMHK` rate constants; **QUAL2Kw** has no R/L dissolved split (`q2kmain.f90:14-30`) and its one analogous path never upgrades reactivity. NSM2's `RPOC→LDOC` inverts the reactivity ordering the R/L partition exists to represent and starves `RDOC` of any hydrolytic source — a reactivity-class defect. **v3 implements the corrected, W2-consistent `RPOC→RDOC`** (`LPOC→LDOC` kept — matches W2). Documented as an intentional upstream-NSM2-Fortran-defect correction (NSM1-CA-1/SCI-N1 pattern): recorded here, in the S4 closeout, and a `parameter_defaults_corrections`-style entry with the W2 evidence; **Tier-5 Fortran-parity carries a documented carve-out for the RPOC/RDOC/LDOC trajectory**. N/P unaffected (single DON/DOP — no R/L crossover possible). W2's same-phase labile→refractory aging (`LRDDK`/`LRPDK`), which NSM2 lacks, is flagged as a future-feature *candidate* (not a deficiency) and is out of D2 scope.
- **D3** Shared `FOxmc` (RDOC computes, LDOC reuses) and the N/P guard asymmetry — replicate exactly.
- **D4 — RESOLVED 2026-05-17 (v3 convention overrides Fortran):** the NSM2 Fortran stores `DIC` in mol/L and divides every DIC source by `12000`. **v3's `dic` state is already mg-C/L** — a documented Phase-9.E correction over Fortran/v1 (`processes/carbon.py:573-599`; `parameter_defaults_corrections.md §1.11`; the Fortran mol/L+/12000 was the 12000× DIC freeze Phase 9.E fixed). `dic` is a shared state used by both paths, so the multipool DOC→DIC term is **`dDIC += RDOC_min + LDOC_min` in mg-C/L/d, NO `/12000`** — exactly like the existing lumped `doc_oxidation` term (`carbon.py:647`). Applying the Fortran `/12000` here would reintroduce the Phase-9.E bug. The `MG_C_PER_MOL_C` parameter is therefore **not** used by the multipool mineralization term and is dropped from `parameters/carbon.py` (the lumped Henry/atmospheric term keeps its own local `MG_C_PER_MOL_C` for the mol/L→mg-C/L Henry-product conversion, unchanged). N/P have no analogous conflict (DON/DOP already mg-N/L, mg-P/L). Documented-divergence pattern, same as D2.
- **D5** Nitrogen-before-Carbon ordering for `LDOC_Denit`; decide if `rcndn` is exposed.
- **D6 — RESOLVED:** the Fortran leaves split fractions unconstrained (Σ>1 → negative residual-pool source). v3 **adds a non-silent Σ≤1 validation/warning** (per element, per algae group) — a deliberate robustness add over the Fortran, documented as such.
- **D7** Keep `vsr`/`vsl` independent though defaults equal.
- **D8** Per-element θ — carry per-process.
- **D9** Per-group sum over `nAp` for the algal routing — integrates with the Step-1 multi-group seam (`collapse_groups`): the v3 producer caches are already per-`algae_group`; S4-1 fans them into the pools per-group then collapses, exactly the S4-0 §3 plan.
- **D10** No NaN/negative guards in the Fortran OM routines; v3's existing `_sanitize_cache`/`clip_negative_state` robustness layer covers this — keep, document the deliberate add over Fortran.

## 9. Implementation contract for S4-1b

- `multipool_om=false` → **verbatim** existing lumped path (bit-identical to `6c10f36`; the Tier-2 gate — structural, same as Step-1 `nal=1`).
- `multipool_om=true` → the ten-pool kinetics above, **constants only from this doc**, faithful to the Fortran **except the two resolved deliberate divergences**: D2 `RPOC→RDOC` (W2-consistent reactivity-class correction; `LPOC→LDOC` unchanged) and D6 (Σ≤1 split-fraction validation/warning added). Both documented as intentional corrections over the upstream Fortran; Tier-5 Fortran-parity carries a documented carve-out for the D2-affected RPOC/RDOC/LDOC trajectory.
- Step-1 seam: the four `algal_*_from_mortality_rate` (+ benthic) producer caches fan into the §5 pools per `algae_group`/`balgae_group`, then the Phase-3 `collapse_groups` consumer boundary collapses — unchanged mechanism, fanned routing (S4-0 §3).
- Step-3 join: the particulate pools `LPOC/RPOC/LPON/RPON/LPOP/RPOP` + `vsl/vsr` are exactly the Step-3 `JPOC/JPON/JPOP` consumption surface (S4-0 §5); Step-3 owns the G1/G2/G3 split.
- Gate: full suite green; `multipool_om=false` bit-identical vs `6c10f36`; `multipool_om=true` Tier-1 N/P/C closed-system conservation; Fortran-parity smoke against these constants.
