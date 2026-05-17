# NSM2 Sediment Diagenesis — S3-0 Gap Analysis & Interface/Schema Lock

**Phase:** S3-0 (per `clearwater_modules_v3_sediment_diagenesis_design_specification.md` §8).
**Branch / worktree:** `sediment-diagenesis` at `a6f3d30` (= `streaming` base), worktree `/Users/todd/GitHub/ecohydrology/ClearWater-sed-diagenesis`.
**Authority:** the design spec is binding; this document is the line-referenced engineering catalog and the S3-0 lock decisions. It does not re-derive design rationale — see the spec §1–§9 and the eight resolved author decisions (spec §9).
**Code basis:** every reference below is in `src/clearwater_modules_v3/` **in this worktree** (the `streaming` base — *not* the `multigroup-algae` checkout, which carries Step-1 changes Step 3 does not build on).

---

## 1. S3-0 scope and what is already locked

S3-0 delivers: (1) this gap-analysis catalog; (2) the locked flux interface (§7); (3) the locked state schema with extension slots (§8); (4) inert provider scaffolding (`SedimentFluxProvider` ABC + `ParameterizedProvider` + `SedFlux` Process) that does **not** touch the active code path so Tier-2 parity is green by construction.

Locked author decisions consumed here (spec §9): **#1 parallel** (NSM1 `POM` untouched on the parameterized path; Di Toro G-pools mechanistic-mode only; `POM2`=`G1+G2+G3` a derived diagnostic in mechanistic mode); **#2** model operator-split sub-step, `n_sed_substep` reserved=1; **#3** fixed `H₂`, reuse v3 `h2`; **#4** single total-sulfide state; **#5** simple oxic-P trap, Fe/pH path reserved; **#6** aqueous CH₄ first, ebullition reserved; **#7** two-level validation hierarchy; **#8** SOD=in-sediment CSOD only + escaping `JCH4`/`JH2S` mass fluxes.

---

## 2. Catalog A — Parameterized bed-flux interface (the existing "now" provider)

The fixed flux set already exists as parameterized scalars/per-cell inputs consumed directly by the water-column processes. The Di Toro provider must reproduce these exact symbols (spec §3.4).

| Flux | Definition site | Default | Consumption site (the term) |
|---|---|---|---|
| `SOD` | `utils/sediment.py:16-31` `SOD_tc(SOD_20,SOD_theta,T)` Arrhenius primitive | `parameters/dox.py:20-21` `SOD_20=1.0`, `SOD_theta=1.060`; `KsSOD=1.0` (`dox.py:19`) | `processes/dox.py:644-670` `_sod_flux()`: `SOD_tc * DOX/(DOX+KsSOD) / depth` under `use_DOX` (Monod gate at line 669) |
| `JDIC` | composed in `processes/carbon.py:275,291` (`use_SedFlux` flag; `JDIC=0.0` default) | `0.0` | `carbon.py:596-599` `if self.use_SedFlux: dic_sed_release = self.JDIC/depth else 0.0`; cached `dic_sed_release_rate` (`carbon.py:648`) |
| `DIP` (`DIPfromBed`) | `parameters/phosphorus.py:13` `rpo4_20=0.0`; `:15` `rpo4_theta=1.074` | `0.0` | `phosphorus.py:417-420` `if self.use_TIP: dip_from_bed = rpo4_tc/depth else 0.0` |
| `NH4` (`ammonium_from_bed`) | `nitrogen.py:670-680` `arrhenius(T,rnh4_20,rnh4_theta)/depth`; `parameters/nitrogen.py:53` `rnh4_20=0.0` | `0.0` | `nitrogen.py:467` `nh4_from_bed = self.ammonium_from_bed(...)` |
| `NO3` bed denit | `nitrogen.py:779-795` `arrhenius(T,vno3_20,vno3_theta)*nitrate/depth`; `parameters/nitrogen.py:54` `vno3_20=0.0`, `:60` `vno3_theta=1.074` | `0.0` | `nitrogen.py:468` `no3_from_bed_denit = self.nitrate_bed_denitrification(...)` |
| (flags) | `parameters/global_parameters.py:19` `use_SedFlux=False`; `:18` `use_TIP=True` | — | — |

**Mapping consequence (spec §3.4 confirmed against code):** the Di Toro provider produces `SOD`, `JNH4`, `JNO3`, `JDIP`, `JDIC` for the same five consumption points. `JCH4`/`JH2S`/`JSi` are new (Step-4 consumers; parameterized `*_sed_release` scalars per spec §3.4). NSM1 applies Arrhenius θ to `SOD`/`NH4`/`NO3` bed terms but **not** to `rpo4_20` (`DIP`) — the Di Toro provider's own temperature dependence supersedes these θ corrections in mechanistic mode (a deliberate provenance change, not a kinetic change; spec §1.1).

---

## 3. Catalog B — The `use_SedFlux` guard/gate seam (review finding R1) — **binding sequencing**

The spec §1.1 correction: "consumers untouched" is false. The integration seam is asymmetric:

- **Carbon is ready:** `carbon.py:596-599` already honors `use_SedFlux` and consumes `JDIC/depth`. No guard.
- **Nitrogen blocks:** `nitrogen.py:136-144` — `if user_params.get("use_SedFlux", False): raise NotImplementedError("Nitrogen: use_SedFlux=True is not implemented in v3 1.0.0. … Set rnh4_20 / vno3_20 directly …")`.
- **Phosphorus blocks:** `phosphorus.py:217-225` — identical `NotImplementedError` pattern ("… Set rpo4_20 directly …").
- **N/P gate by zero-default / `use_TIP`, not by `use_SedFlux`:** `nitrogen.py:467` always adds `ammonium_from_bed` (zero unless `rnh4_20>0`); `phosphorus.py:417-420` gates on `use_TIP`.

**Binding sequencing decision (S3-0):** lifting the `nitrogen.py`/`phosphorus.py` guards and rewiring `JNH4`/`JNO3`/`JDIP` through the consumers (mirroring `carbon.py`'s `use_SedFlux`/`JDIC` pattern) is **deferred to S3-3 ("provider swap"), NOT done in S3-0.** Rationale: S3-0 scaffolding must be inert so the active path is byte-identical and Tier-2 parity is green by construction (spec §8 S3-0 deliverable; Decision #1 parallel). The guard-lift is the deliberate, reviewable S3-3 seam. S3-0 only *documents* it here so S3-1/S3-3 implement it as one coordinated change with its own non-shared-path regression.

---

## 4. Catalog C — NSM1 `POM`/`POM2`/`h2` (Decision #1 "parallel" — untouched on parameterized path)

`POM` *is* the Di Toro layer-2 anaerobic bed pool (Fortran `POM2`); `h2=0.1 m` is the active-layer thickness used to convert areal water-column fluxes to bed volumetric concentrations.

- State var `pom` (mg/L): `processes/pom.py:126`; registered `@ProcessFactory.register("pom")` (`pom.py:218`).
- Source/sink terms (`pom.py:12-24`): algal settling `vsap·Ap·rda/h2`, POC settling `vsoc·poc/h2/fcom` (`:360`), benthic-algae mortality `kdb_tc·Ab·Fb·(1-Fw)/h2`, dissolution→DOC, burial `vb·pom/h2` (`:355`).
- DOC coupling: `pom.py:351-352` caches `pom_doc_source_rate = fcom·k_diss·h2/depth` (mg-C/L_water/d); consumed by `carbon.py:28` via `getattr(pom_process,"pom_doc_source_rate",0)`.
- `_POM_GLOBAL_DEFAULTS` (`pom.py:103-110`): `vsoc=0.01`, `fcom=0.4`, `vb=6.85e-6`, `use_Algae/Balgae/POC=True`.
- `h2` definition: `parameters/pom.py:26` `h2=0.1 m`. Readers of `h2`: `pom.py` (`:350-352,355,360`), `floating_algae.py` (`algal_pom_from_settling_rate … /h2`), `benthic_algae.py` (`balgae_pom_from_mortality_rate … /h2`).

**Locked rule (Decision #1):** the parameterized path **never instantiates or touches the Di Toro pools**; the existing `POM` Process and all `/h2` consumers run byte-unchanged → Tier-2 bit-identity by construction. In mechanistic mode the Di Toro provider owns the bed organic pools and exposes `POM2 ≡ G1+G2+G3` (mass-equivalent) as a **read-only derived diagnostic** for continuity with existing `pom`-keyed outputs; the formula and whether the NSM1 `POM` Process is bypassed or co-exists-inert in mechanistic mode is an S3-1 design item (see §9).

---

## 5. Catalog D — Deposition/settling path (future Di Toro input; cataloged, not wired in S3-0)

Settling velocities, scattered across modules: `vsoc=0.01` (`global_vars.py:38`, POC), `vsap=0.15` (`parameters/algae.py:63`, algal), `vson=0.01` (`global_vars.py:37`, org-N), `vsop=0.1`/`vs=0.1` (`parameters/phosphorus.py:17-18`, orgP/TIP), `vb=6.85e-6` (`global_vars.py:42`, burial). **No silica settling (`vsi`) exists in v3 NSM1** (consistent with Si being Step-4/extension).

Inter-process flux caches that a Di Toro provider will consume as the depositional input: `algal_pom_from_settling_rate`, `balgae_pom_from_mortality_rate` (documented `pom.py:57-59`), `poc_hydrolysis_rate` (`carbon.py:316`).

**R6 carried to S3-1:** the water-column→sediment mapping is NOT 1:1. Dissolved pools do not deposit. With NSM1 lumped OM a single labile/refractory(/inert) split is applied at the interface; with Step-4 multi-pool OM `LPO* → G1`, `RPO* → G2`, defined inert fraction `→ G3`. Concretizing this split (and the parameterized refractory-inert fraction parameter) is an S3-1 deliverable, not S3-0.

---

## 6. Catalog E — Framework conventions for the new `SedFlux` Process

- `Process` ABC: `processes/base.py:80-127` (`run(time,registry)` abstract; `init_process`, `from_hotstart` ordering contract in the module docstring). `ProcessFactory.register(name)`: `base.py:130-151`.
- Registration/imports: `processes/__init__.py:15-28` imports the 11 NSM1 processes; each module self-registers via `@ProcessFactory.register("<lowercase>")` (`"pom"`, `"carbon"`, `"dox"`, `"nitrogen"`, `"phosphorus"`, …). **New string: `"sediment_flux"`** (proposed; YAML order key uses the registered name).
- Process order: **no explicit order key** — order is the sequence of `- <name>: {params}` blocks in `src/clearwater_modules_v3/config/nsm1_default.yml:46-89` (current order: FloatingAlgae, BenthicAlgae, Nitrogen, Phosphorus, Carbon, POM, CBOD, DOX, N2, Pathogen, Alkalinity). Spec §5/§6 require `SedFlux` **first**; that YAML edit is an S3-3 change (S3-0 keeps `SedFlux` out of the default YAML → inert).
- Model orchestration: `model.py:71-138` (processes tuple), run loop uses `registry.get_at_time`/`set_at_time`. Wet-mask C5 contract: a process declares `output_variables: list[str]`; `model.py:521-562` `__apply_wet_mask` masks only declared outputs (falls back to `process.variables`). `SedFlux` **must** declare `output_variables` (its flux/bed-pool outputs) so dry-cell masking does not corrupt read-only forcings.
- Hotstart: Di Toro G-pools have multi-year time constants → persistent state. `SedFlux` must implement `init_process` (fresh-start bed ICs) and `from_hotstart` (restore every persistent bed pool from saved `attrs`); omitting any pool silently diverges fresh vs. resumed runs (base.py contract).

---

## 7. Catalog F — Tier-2 parity harness & build/test mechanics

- Parity runner: `tests/v3/nsm1/baseline/check_baseline_parity.py` — re-runs the demo (`baseline.attrs`: 4,320 substeps, `rng_seed`, 5 cells) and asserts `np.array_equal` (zero tolerance) per variable vs. default baseline `baseline_coupled_trajectory_6c10f36.nc` (the terminal Phase-0 baseline; merged-plan §1.1). Invoke: `pixi run -e dev python tests/v3/nsm1/baseline/check_baseline_parity.py`. Exit 0 = bit-identical.
- Demo builder: `src/clearwater_modules_v3/examples/nsm1_demo_setup.py` (`build_nsm1_demo`, `N_CELLS_DEFAULT=5`).
- v3 test layout: `tests/v3/` (TSM/model tests) + `tests/v3/nsm1/` (per-process `*_v1_parity_v3.py`, `*_tier1.py`, `test_coupled_demo_parity.py`, `conftest.py`). New scaffolding tests land under `tests/v3/nsm1/` (or a new `tests/v3/sediment/`), exercised in isolation in S3-0.
- Build: `pyproject.toml:69-73` `dev` feature, `clearwater_modules = {path=".",editable=true}` + sibling editable `../ClearWater-data`, `../ClearWater-riverine`. **Worktree env built S3-0** (`pixi install -e dev` in the worktree); verified `import clearwater_modules_v3` → `/Users/todd/GitHub/ecohydrology/ClearWater-sed-diagenesis/src/clearwater_modules_v3` (correct branch).
- Latent harness note (out of S3-0 scope, flagged): `check_baseline_parity.py:29` `_REPO_ROOT = parents[3]` resolves to `…/tests`, so `_SRC=…/tests/src` fails `is_dir()` and the `sys.path` insert is skipped; import resolves via the pixi editable env (correct here). Harmless under `pixi run -e dev`; record for the S3-3/S4 harness pass.

---

## 8. Locked flux interface (S3-0 contract)

Per spec §3, fixed and provider-agnostic. **Inputs:** depositional particulate-OM flux by reactivity class (R6 mapping, S3-1) — parameterized provider ignores it; overlying-water concentrations (DO, NH4, NO3, DIP, DIC, CH4, H2S, [DSi], SO4-proxy) at the **previous** sub-step (operator-split lag, spec §6/R7); overlying-water T; depth, bed/wetted area, `H₂`. **Outputs (sign per spec §3.3, R2):** solute fluxes `JNH4, JNO3, JDIP, JDIC, JCH4, JH2S, [JSi]` positive = sediment→water; **`SOD` is a DO sink** (exception). **R3/Decision #8:** `SOD` carries only in-sediment CSOD; `JCH4` (g-C·m⁻²·d⁻¹) and `JH2S` (g-S·m⁻²·d⁻¹) are the escaping aqueous mass fluxes, re-oxidized by Step-4 water-column kinetics; escaping demand excluded from `SOD`; Tier-1 O₂-budget non-overlap test required.

Provider abstraction (S3-0 scaffolding): `SedimentFluxProvider` ABC → `ParameterizedProvider` (wraps the Catalog-A constants; the only provider exercised until S3-1) and `DiToroProvider` (S3-1, stub in S3-0). `SedFlux` Process selects the provider by config; **not registered in the default YAML in S3-0**.

---

## 9. Locked state schema (S3-0) with reserved extension slots

Per spec §4.1. Persistent, hotstart-bearing (§6). Diagenesis pools (layer-2/anaerobic H₂): `POC2_{G1,G2,G3}`, `PON2_{G1,G2,G3}`, `POP2_{G1,G2,G3}`. Porewater/sorbed solutes (layers 1&2): NH4, NO3, PO4, total-sulfide (Decision #4), CH4, DIC, [DSi]; dissolved+sorbed via linear `Kd`. Geometry: fixed `H₂` (= v3 `h2`, Decision #3), `W₂` burial, `Dp` particle mixing, `Dd` diffusion, surface `s=Dd/H₁` from the SOD solve (H₁ implicit). **Reserved (declared, zeroed, not solved in core):** `benthic_stress`; `PSi`/biogenic-Si pool + `JSi`; `CH4_gas_store` (ebullition, Decision #6); fresh-deposit/"fluff" layer; Fe/Mn/pH-P state (Decision #5, also carries Decision #4 pH-sulfide speciation). Derived diagnostic: `POM2 ≡ G1+G2+G3` (mechanistic mode only; formula S3-1).

---

## 10. S3-0 → S3-1 carry-forward (open items, not blockers)

1. **Fortran NSM2 source acquisition.** Every rate constant/stoichiometry/θ comes from the authoritative Fortran NSM2 at S3-1 implement time (spec §7.4 anti-transcription discipline) — locate and pin the HEC-RAS-WQ NSM2 diagenesis source before S3-1 coding.
2. **R6 deposition mapping.** Concretize the particulate-pool→G1/G2/G3 split + the parameterized refractory-inert fraction parameter (S3-1).
3. **`POM2` derived-diagnostic formula** and whether NSM1 `POM` Process is bypassed or co-exists-inert in mechanistic mode (S3-1; constrained by Decision #1).
4. **Guard-lift coordination (R1).** ~~one coordinated S3-3 change~~ **DONE in S3-3 (2026-05-17):** `nitrogen.py`/`phosphorus.py` `NotImplementedError` retired; `JNH4`/`JNO3`/`JDIP`/`SOD` wired gated-inside-primitive; `use_SedFlux=False` bit-identical to `6c10f36`; Fortran-equivalence gate green. **Live `SedFlux.run()` deposition-routing adapter + NSM2 coupled demo deferred to Step-4** (need §4.A multi-pool OM `LPOC/RPOC`; author decision — no lumped→class approximation baked).
5. **Harness `parents[3]` note** — fold into the S3-3/S4 test-harness pass.

## 11. S3-0 exit criteria

- [ ] This gap analysis committed (catalog + locked interface §8 + locked schema §9).
- [ ] Inert provider scaffolding present (`SedimentFluxProvider`/`ParameterizedProvider`/`SedFlux`), **not** in the default YAML, consumers/guards untouched.
- [ ] Isolated scaffolding unit tests green.
- [ ] Tier-2 baseline parity vs. `6c10f36` **bit-identical** (green by construction; verified pre- and post-scaffolding).
