# ClearWater HAB Capabilities — Step-2 Design Specification

**Workstream:** Step 2 (HAB) of the four-step HAB/NSM2 roadmap.
**Branch:** `hab/step2` (worktree `/Users/todd/GitHub/ecohydrology/ClearWater-HAB`),
off `nsm2-features/step4 @ eeb7591` (Steps 1+4), with Step-3
(`sediment-diagenesis`, S3-0…S3-4) integrated for the full Steps-1+3+4
base. **Date:** 2026-05-18. **Status:** design spec for author review;
no implementation yet.

> **Naming forward-reference (read once).** Examples use the current
> `clearwater_modules_v3` import path. The package/repo is expected to
> become **ClearWater-processes** (`from clearwater import processes`);
> every path maps 1:1, no other content change.

> **Binding river-first scope.** Per the NSM2 plan §2 (binding):
> depth-averaged, vertically well-mixed water column. Reservoir-
> stratification-only mechanisms are out of scope. Every HAB mechanism
> below is specified for a depth-averaged river/estuary cell and reuses
> the existing per-group algae framework unchanged.

---

## 1. Scope and base

**Author-locked scope (2026-05-18, AskUserQuestion):** all eight
plan-§1 HAB mechanisms **plus** the §2.3 buoyant-cyanobacteria
vertical-light sub-model, in one comprehensive spec. Open-question Q1
**resolved:** buoyancy (a) river-admissible vertical-light-position
sub-model **in** (default off); buoyancy-driven vertical *migration*
(b) **excluded** (transport; needs vertical resolution).

**V&V principle (author-locked):** per mechanism — **CE-QUAL-W2
v2026.02 source code** (`/Users/todd/GitHub/CE-QUAL-W2-ERDC/
CE-QUAL-W2-ERDC-dev/src/W2_v2026.02`) is the primary reference *where
the mechanism exists in W2*; literature/analytical otherwise. This spec
cites W2 `file:line` for every W2-grounded formulation.

**Integrated base (Steps 1+3+4):**

- **Step 1 — multi-group algae:** the per-group dimension and per-group
  parameter framework (`parameters/algae.py`, `parameters/balgae.py`,
  `processes/floating_algae.py`, `processes/benthic_algae.py`). Step 1
  **reserved inert per-group HAB hooks** (verified in source): `is_n_fixer`,
  `crit_tin`, `toxin_yield`, `t_opt`, `kt1`, `kt2`,
  `photoinhibit_option` (0=off/1=Steele/2=Platt-Jassby),
  `is_buoyant`; plus existing `light_limitation_option`
  (1=Half-Sat/2=Smith/3=Steele). `balgae.py` reserves the same set
  minus `is_buoyant` (benthic mats do not migrate).
- **Step 4 — NSM2 features:** multi-pool OM, silica (`f_Si`),
  alkalinity/pH solver + `f_CO2`/`KsCO2`, methane/sulfide, salinity +
  N₂/CO₂ Henry. HAB mechanisms slot into the existing per-group growth
  / respiration / mortality / excretion rate composition that already
  carries `f_T · min(f_N, f_P, f_Si, f_CO2, f_L)`-style limitation.
- **Step 3 — sediment diagenesis:** Di Toro two-layer multi-G bed
  fluxes (provider-swappable). HAB couples to it only through the
  existing nutrient/DO bed-flux interface (no new Step-3 code).

**Backward-compatibility contract (inherited, binding):** every HAB
mechanism is **per-group, default-off**. With all HAB hooks at their
reserved defaults the trajectory is byte-for-byte the Steps-1+3+4
base (the same bit-identical discipline enforced through Step-4). This
is the structural gate for every HAB increment.

---

## 2. Per-mechanism design

Each mechanism: **purpose · W2 source grounding (or literature) ·
formulation · state/parameters · per-group wiring · coupling · V&V
tier**. All rates compose into the existing per-group Forward-Euler
update; all parameters are per-group; all default to the inert value.

### 2.1 Bell-curve temperature response

- **Purpose.** Replace the single-slope/`f_T` algal temperature factor
  with a rising/falling-limb optimum curve (cold + lethal-hot
  suppression), the dominant control on cyanobacterial seasonal
  succession.
- **W2 source grounding.** W2 implements the **four-coefficient
  Thornton–Lessem double-logistic**: `w2modules.F90:375-384` functions
  `FR`/`FF`; applied at `water-quality.f90:241-245`:
  `ATRMR = LAM1/(1+LAM1−AK1)`, `ATRMF = LAM2/(1+LAM2−AK4)`,
  `ATRM = ATRMR·ATRMF`, with per-group `AT1..AT4`, `AK1..AK4`.
  Mortality uses `(ATRMR + 1 − ATRMF)·AM` (rises at both extremes,
  `water-quality.f90:701`).
- **Decision required — D-HAB-T (form).** Step-1 reserved a **3-param**
  hook (`t_opt`, `kt1`, `kt2`); W2's authoritative form is the
  **4-coefficient** (`AT1..AT4`, `AK1..AK4`) Thornton–Lessem. These are
  not equivalent. **Recommendation:** adopt the W2 4-coefficient
  Thornton–Lessem form (it is the W2-source-grounded reference the
  author selected; it subsumes the 3-param case and gives the lethal-
  hot limb cyanobacteria need), exposed via a per-group
  `t_response_option` (0 = legacy single-slope `f_T` [default,
  bit-identical]; 1 = Thornton–Lessem). Re-map the reserved
  `t_opt/kt1/kt2` slots to the four `at1..at4`/`ak1..ak4` per-group
  params (a documented hook-schema change, surfaced here per the
  spec/exemplar-divergence discipline). The mortality double-limb
  `(ATRMR+1−ATRMF)·AM` is included.
- **State/parameters (per group):** `t_response_option` (0);
  `at1,at2,at3,at4` (°C), `ak1,ak2,ak3,ak4` (0–1 rate fractions). All
  default so option 0 ⇒ existing `f_T` unchanged.
- **Coupling.** Multiplies the per-group gross-growth and respiration
  rate; supplies the double-limb mortality multiplier. No new state.
- **V&V.** Tier-5 analytical equation-parity vs the W2 `FR/FF`/`ATRM`
  expressions (rtol 1e-12); option-0 bit-identical to base.

### 2.2 Photo-inhibition

- **Purpose.** Surface-bloom species are inhibited at high irradiance;
  a saturating-only light factor over-predicts near-surface growth.
- **W2 source grounding.** W2 uses **Steele's depth-integrated
  photoinhibiting** light function, `water-quality.f90:676-689`:
  `ALLIM = e·(e^{−LAM2} − e^{−LAM1})/(γ·H)` with
  `LAM = (1−β)·SRON·SHADE/ASAT` attenuated over the layer — peaks at
  `I = ASAT`, declines above (true photoinhibition). Epiphyton
  identical with `ESAT` (`water-quality.f90:2306-2320`).
- **Formulation.** Wire the Step-1 reserved `photoinhibit_option`:
  0 = off (existing `light_limitation_option` path, default,
  bit-identical); 1 = Steele depth-integrated (the W2 form above,
  per-group `i_sat`≡ASAT); 2 = Platt–Jassby (`1 − e^{−α I}` with the
  `e^{−β I}` inhibition term; literature: Platt et al. 1980 — no W2
  analogue, literature-grounded).
- **State/parameters (per group):** `photoinhibit_option` (0);
  `i_sat` (W m⁻², ≡ W2 `ASAT`); Platt–Jassby `alpha_pi`, `beta_pi`
  (option 2 only). Reuses the existing extinction `γ` and layer depth.
- **Coupling.** Replaces the group's light-limitation factor `f_L` in
  the Liebig-min growth term; no new state.
- **V&V.** Option 1 Tier-5 vs W2 Steele `ALLIM` `file:line` (rtol
  1e-12); option 2 literature-analytical (Platt–Jassby closed form);
  option 0 bit-identical.

### 2.3 Low-DO mortality

- **Purpose.** Bloom collapse / anoxic die-off; a documented
  calibration proxy for stress mortality.
- **W2 source grounding.** Two W2 mechanisms: (a) **always-on anoxic
  respiration switch** `DO3 = step(O2>1e-10)` (`water-quality.f90:298,
  700`) zeroing dark respiration under anoxia; (b) **optional
  continuous-low-DO clock** (`water-quality.f90:300-305, 701-702`):
  `DELT_LOW_DO` accumulates time while `O2 < ALG_O2LIM`; once it
  exceeds per-group `CRIT_T`, mortality switches from `AM` to elevated
  `AM_LOW_DO`. OFF by default (`ALG_O2LIM=0`).
- **Formulation.** Per-group `low_do_mort_option` (0 default = off;
  1 = W2 continuous-clock). When on: maintain a per-group-per-cell
  low-DO duration accumulator; while `DOX < o2lim` for longer than
  `crit_t_low_do`, replace the group mortality rate with
  `am_low_do`. The anoxic-respiration switch (a) is adopted
  unconditionally only if it does not perturb the base (it would —
  base v3 has no such switch — so it is **gated** under the same
  option to preserve bit-identical default).
- **State/parameters (per group):** `low_do_mort_option` (0);
  `o2lim` (mg-O₂/L ≡ W2 `ALG_O2LIM`), `crit_t_low_do` (d ≡
  `CRIT_T`), `am_low_do` (1/d ≡ `AM_LOW_DO`); per-(group,cell)
  `low_do_clock` accumulator (step-scoped persistent, not transported).
- **Coupling.** Reads `oxygen_dissolved`; replaces the mortality term.
  Note the wet/dry-mask interaction: the accumulator must reset on a
  cell going dry (consistent with the v3 dry-cell-robustness contract).
- **V&V.** Tier-5 vs the W2 clock/threshold logic (`file:line`);
  option 0 bit-identical; a dedicated dry/rewet accumulator-reset test.

### 2.4 Nitrogen fixation

- **Purpose.** Diazotrophic cyanobacteria sustain growth when DIN is
  depleted — the classic bloom-perpetuation mechanism.
- **W2 source grounding.** W2 = **uptake-bypass, no N₂ pool**
  (`water-quality.f90:691-694, 1505, 1579`): when
  `(NH4+NO3) < CRIT_TIN(JA)` the N-limitation factor → ~1 *and* the
  group's NH4/NO3 uptake is not debited — the group grows N-unlimited
  without depleting DIN (implicitly "from N₂").
- **Decision required — D-HAB-NFIX (mass conservation).** W2's bypass
  is **not N-mass-conservative** (fixed N appears in biomass with no
  source debit; no N₂ flux). ClearWater carries an explicit `N2`
  process (NSM1). **Recommendation:** offer both via per-group
  `n_fixation_option`: 1 = **W2-faithful bypass** (default-capable,
  exact W2 reproduction, Tier-5-checkable, documented non-conservative
  — matches the author's W2-source-primary directive); 2 = **mass-
  conservative**: the fixed-N demand is drawn as an explicit flux from
  the `N2` pool (and credited to algal N), so total N closes (testable
  by the S4-5 conservation harness). Default `0 = off` (bit-identical).
  This divergence from W2 (option 2) is surfaced, not silently chosen.
- **State/parameters (per group):** `n_fixation_option` (0);
  `is_n_fixer` (bool, reserved), `crit_tin` (mg-N/L ≡ W2 `CRIT_TIN`,
  reserved). Option 2 adds no parameter (reuses the `N2` coupling).
- **Coupling.** Option 1: overrides `f_N`→~1 and suppresses the
  group's NH4/NO3 uptake (exact W2 conditions). Option 2: additionally
  posts an N₂→algal-N fixation flux through the existing N2-process
  coupling seam.
- **V&V.** Option 1 Tier-5 vs W2 conditions (`file:line`); option 2
  closed-system N conservation (S5 harness, rtol 1e-9); option 0
  bit-identical.

### 2.5 Toxin tracer

- **Purpose.** Intracellular + extracellular cyanotoxin (e.g.
  microcystin) production, mortality release, and decay.
- **W2 source grounding.** W2 has a full **4-toxin** module
  (`w2modules.F90:553-563`; kinetics `water-quality.f90:1780-1805`):
  intracellular `IN_TOXIN += CTP·CTB·ALG` (production ∝ biomass);
  extracellular `CTESS += CTP·CTB·AMR·ALG + CTREL·IN_TOXIN −
  CTD·EX_TOXIN` (mortality release + leakage − first-order decay).
  Per-group production fractions; transported constituents.
- **Formulation.** v3-native transported state per toxin:
  `toxin_intra[g]` and `toxin_extra` (extracellular pooled, or per
  toxin). Kinetics adopt the W2 form verbatim with the reserved
  per-group `toxin_yield` (≡ W2 `CTB`, intracellular toxin : biomass)
  plus `toxin_prod_frac` (≡ `CTP`), `toxin_release` (≡ `CTREL`),
  `toxin_decay` (≡ `CTD`). Default `toxin_yield=0` ⇒ inert.
- **State/parameters:** transported `toxin_intra` (per group),
  `toxin_extra`; per-group `toxin_yield` (reserved), `toxin_prod_frac`,
  `toxin_release` (1/d), `toxin_decay` (1/d). Multi-toxin (W2 allows 4)
  via an optional toxin dimension — **Decision D-HAB-TOX:** single
  toxin in v3.x (recommended; simplest, covers microcystin) vs the
  W2 4-toxin generality (deferred extension hook). Recommend single +
  reserved multi-toxin dimension.
- **Coupling.** Production reads per-group biomass + mortality rate
  (existing caches); extracellular toxin is a transported constituent
  (advection/dispersion via the driver, like any tracer).
- **V&V.** Tier-5 analytical vs the W2 `INTRACELLULAR_TOXIN` /
  `EXTRACELLULAR_TOXIN` expressions (rtol 1e-12); closed-system toxin
  mass balance (production = Δintra + Δextra + decay) Tier-1; inert at
  `toxin_yield=0`.

### 2.6 Source-attribution tracers

- **Purpose.** Attribute bloom biomass / nutrients to sources
  (tributary, load, boundary) for management.
- **W2 source grounding.** W2 has **no named CART/apportionment
  subsystem**; it provides **generic constituents**
  (`water-quality.f90:1019-1069`: zero/first-order/Arrhenius/light/
  settling/reaeration terms) and a **water-age** tracer
  (`water-quality.f90:1172-1178`, `AGE += 1/day`). These are the
  W2-grounded machinery for source attribution.
- **Formulation.** A configurable family of **passive/first-order
  attribution tracers** mirroring W2 generic-constituent kinetics:
  conservative (zero decay) for source-fraction tracking, or
  first-order for residence/age. ClearWater-native; literature basis =
  standard tracer transport (W2 generic-constituent form as the
  reference template). No algal coupling required (decoupled tracers);
  optional "biomass-tagged" variant that partitions a group's growth
  by an inflow source fraction.
- **State/parameters:** N user-defined `attrib_tracer[k]` transported
  states; per-tracer `decay` (1/d, 0 = conservative), optional source
  mask. Default: zero tracers declared ⇒ no state, bit-identical.
- **Coupling.** Independent transported constituents; the biomass-
  tagged variant reads the group growth rate and an inflow source
  fraction (driver-supplied).
- **V&V.** Conservative-tracer exact mass conservation (Tier-1);
  first-order vs analytical exponential (the S4-5 MMS pattern);
  W2 generic-constituent kinetic-form cross-check.

### 2.7 Biomass floor + rewet seeding

- **Purpose.** Prevent absolute extinction and reseed algae when a dry
  cell rewets (bloom recovery after drawdown/flood).
- **W2 source grounding.** W2 has a **single global floor** `ALG_MIN`
  applied every step (`update.F90:99-120`), default 0. W2 has **no**
  rewet/dry-cell reseed (a per-group min-crop was explicitly
  considered and rejected in W2 as duplicative,
  `w2modules.F90:321`). Rewet seeding is therefore a **v3-native
  extension** (ClearWater has explicit wet/dry masking — cf. the v3
  `test_dry_cell_robustness` contract).
- **Formulation.** Per-group `biomass_floor` (mg-Chla/L or g-D/m²):
  after the integrator + clip step, `biomass = max(biomass,
  biomass_floor)` when the cell is wet. **Rewet seeding:** on a
  cell transition dry→wet, set `biomass = max(biomass, rewet_seed)`
  for seeded groups. Default `biomass_floor = 0`, `rewet_seed = 0` ⇒
  bit-identical (and consistent with the existing clip-to-0 contract).
- **State/parameters (per group):** `biomass_floor`, `rewet_seed`
  (both 0 default). Reads the driver wet/dry mask (already consumed by
  v3 dry-cell logic).
- **Coupling.** Post-integration enforcement, after
  `clip_negative_state`; mass added by the floor/seed is logged as a
  diagnostic (it is a non-conservative source by construction — a
  documented calibration device, like W2's `ALG_MIN`).
- **V&V.** Floor: unit test that biomass never < floor on a wet cell,
  bit-identical at floor=0; rewet: a dry→wet transition test asserting
  reseed and that a wet cell is unaffected; the injected mass appears
  in the diagnostic ledger.

### 2.8 P-luxury / internal nutrient stores (Droop)

- **Purpose.** Cyanobacteria store P during replete periods and grow
  on internal reserves when external P is depleted — sustains blooms
  past the external-P drawdown a fixed-stoichiometry Monod model
  predicts to end.
- **W2 source grounding.** **None — W2 has no Droop/cell-quota
  anywhere** (`water-quality.f90:1425-1426` etc.: strictly fixed
  `AP/AN/AC/ASI` stoichiometry, external-Monod limitation). This is a
  **v3-native canonical extension**, literature-grounded: Droop (1968)
  cell-quota; cross-check QUAL2K (which *is* Droop variable-quota for
  phyto+benthic — the documented deepest NSM1↔QUAL2K divergence;
  serves as the canonical cross-model reference here).
- **Formulation.** Per-group optional internal P quota `Q_P`
  (mg-P / mg-Chla): uptake `V = V_max·f_ext(PO4)·(Q_max−Q)/(Q_max−Q_min)`;
  growth limitation `f_P = 1 − Q_min/Q` (Droop). Optional internal-N
  quota symmetric (`Q_N`) behind the same option. Replaces the group's
  external-Monod `f_P` only when enabled.
- **Decision required — D-HAB-LUXP (depth).** Full Droop cell-quota
  (adds transported internal-quota state per group — significant new
  state + the most complex HAB mechanism) vs a lighter "luxury-uptake
  surge" (uptake can exceed stoichiometric demand into a bounded
  non-growth-limiting store, no quota-feedback growth term).
  **Recommendation:** full Droop behind `p_luxury_option` (0 default
  off, bit-identical; 1 = Droop-P; 2 = Droop-P+N), default off — it is
  the literature-correct mechanism and the QUAL2K cross-check target;
  the surge variant is a documented fallback if state cost is
  unacceptable.
- **State/parameters (per group):** `p_luxury_option` (0);
  transported `algae_qp[g]` (and `algae_qn[g]` for option 2);
  `qp_min, qp_max, vp_max` (and N analogues). Default off ⇒ no new
  state, bit-identical.
- **Coupling.** Internal quota is a per-group transported state;
  uptake debits `tip`/`PO4` (mass-conservative — testable by S4-5
  conservation harness); growth uses the Droop `f_P`. Interacts with
  the multi-pool P (Step-4) via the existing P-uptake seam.
- **V&V.** Literature-analytical (Droop closed-form steady state);
  QUAL2K cross-check on a Droop test case; closed-system P
  conservation (S5 harness); option 0 bit-identical.

### 2.9 Buoyant-cyanobacteria vertical-light sub-model (Q1 (a) only)

- **Purpose.** Buoyant colonies concentrate near the surface and
  experience higher mean irradiance than a depth-uniform population —
  a *local light-weighting*, not transport.
- **Scope (Q1 resolved).** Only mechanism **(a)** the within-cell
  surface-light-weighting; mechanism **(b)** buoyancy-driven vertical
  *migration* is **excluded** (it is transport — requires vertical
  resolution; outside binding river scope).
- **W2 source grounding (reference only, the excluded (b)).** W2 has a
  4-model vertical-migration subsystem (`water-quality.f90:707-861`,
  incl. the Visser light-driven colony-density Model 4). It is cited
  here as the **excluded** (b) for forward-compat documentation; v3.x
  implements (a) only.
- **Formulation (a).** Per-group optional light sub-model: compute the
  group's effective light-limitation assuming it occupies the top
  fraction `f_surf` of the depth — integrate the Beer–Lambert/Steele
  profile over `[0, f_surf·H]` only, instead of the full depth. Touches
  **only the local light term**; introduces **no transported vertical
  dimension and no vertical nutrient gradient** (physically defensible:
  solutes mix vertically far faster than positively-buoyant cells
  re-stratify in a turbulent river).
- **State/parameters (per group):** `surface_light_option` (0 default
  off, bit-identical); `f_surf` (0–1 occupied surface fraction). Reuses
  `is_buoyant` (reserved) as the enable gate.
- **Coupling.** Modifies only the group's `f_L`; no new state, no
  transport change. Composable with the photoinhibition option (§2.2).
- **V&V.** Analytical: the sub-layer-integrated Beer–Lambert/Steele
  has a closed form; assert vs it (rtol 1e-12). `f_surf=1` ⇒ identical
  to the full-depth light factor (bit-identical reduction). Option 0
  bit-identical.

---

## 3. Cross-cutting design

- **Per-group, default-off, bit-identical.** Every mechanism is gated
  by a per-group option whose default reproduces the Steps-1+3+4 base
  byte-for-byte (the inherited structural gate; a HAB analogue of the
  S4 baseline-parity check is the first test of every increment).
- **Growth-rate composition.** ClearWater's per-group growth already
  composes `µ_max · f_T · g(f_N, f_P, f_Si, f_CO2, f_L)` (Step 1 +
  S4-2/S4-3). HAB mechanisms slot in as: `f_T`→Thornton–Lessem
  (§2.1); `f_L`→Steele/Platt-Jassby/surface-weighted (§2.2/§2.9);
  `f_N`→N-fix override (§2.4); `f_P`→Droop (§2.8); mortality→double-
  limb + low-DO (§2.1/§2.3). W2's combination is multiplicative-T ×
  Liebig-min(light,nutrients); ClearWater keeps its existing
  `growth_rate_option` combination (do **not** silently switch to W2's
  Liebig-min — that is a separate, already-decided ClearWater choice).
- **New transported state** (only when the owning option is on):
  `toxin_intra/extra` (§2.5), `attrib_tracer[k]` (§2.6),
  `algae_qp/qn[g]` (§2.8). All others are rate/parameter only.
- **Mass conservation.** N-fix option 2 and Droop uptake are mass-
  conservative and validated by the S4-5 closed-system harness. The
  biomass floor/rewet-seed and N-fix option 1 are **deliberately non-
  conservative calibration devices** (W2 `ALG_MIN`/bypass precedent) —
  the injected/created mass is logged to a diagnostic ledger and that
  is the contract, not closure.
- **Step-3 coupling.** HAB consumes Step-3 bed nutrient/DO fluxes only
  through the existing interface; no Step-3 code change (the §4.E
  provider seam holds).

---

## 4. Decision log — to resolve at review

| ID | Decision | Recommendation |
|---|---|---|
| D-HAB-T | T-response form: W2 4-coeff Thornton–Lessem vs Step-1 3-param `t_opt/kt1/kt2` | Adopt W2 4-coeff (`at1..at4`,`ak1..ak4`) via `t_response_option`; re-map the reserved 3-param slots (documented hook-schema change) |
| D-HAB-NFIX | N-fixation mass conservation: W2-faithful bypass vs explicit N₂-flux | Offer both (`n_fixation_option` 1=W2 bypass, 2=mass-conservative via the N2 process); default off |
| D-HAB-TOX | Toxin multiplicity: single vs W2's 4-toxin | Single toxin in v3.x + reserved multi-toxin dimension |
| D-HAB-LUXP | P-luxury depth: full Droop cell-quota vs luxury-uptake surge | Full Droop behind `p_luxury_option` (0 off/1 Droop-P/2 +N); surge as documented fallback |
| D-HAB-BUOY | Buoyancy (already Q1-resolved) | (a) surface-light sub-model only, default off; (b) migration excluded — recorded, no action |

These are surfaced (not silently chosen) per the project's
spec-divergence discipline; the spec is otherwise complete and
implementable on the recommended defaults.

---

## 5. Phased implementation plan (gated; the S4 discipline)

Each phase: extraction/decision doc → gated implementation (per-group
option default-off ⇒ bit-identical structural gate) → V&V per the
mechanism's tier → one commit (explicit per-commit + per-push
approval; no AI mention).

- **H2-0 — Hook reconciliation & gap doc (~0.5 d).** Reconcile the
  Step-1 reserved hooks vs this spec (the D-HAB-T re-map; the not-yet-
  reserved params: low-DO, floor/seed, Droop, attrib, `f_surf`,
  toxin); lock D-HAB-* at review. Deliverable: `hab_step2_gap_and_
  hooks.md` + locked decision log.
- **H2-1 — Temperature + light (Thornton–Lessem, photoinhibition,
  surface-light) (~2 d).** Pure growth-factor swaps; W2 Tier-5 parity;
  bit-identical at option 0.
- **H2-2 — N-fixation + low-DO mortality (~2 d).** Both behind options;
  W2 Tier-5 (bypass / clock); option-2 N-conservation; dry/rewet
  accumulator test.
- **H2-3 — Toxin tracer (~1.5 d).** Transported intra/extra; W2 Tier-5
  kinetics; toxin mass-balance Tier-1.
- **H2-4 — P-luxury / Droop (~2.5 d).** Per-group internal quota
  state; literature/QUAL2K cross-check; P-conservation; the most
  complex mechanism.
- **H2-5 — Source-attribution tracers + biomass floor/rewet seeding
  (~1.5 d).** Generic-tracer family; conservative-mass + MMS;
  dry/rewet seeding tests.
- **H2-6 — Integration, conservation, docs, review prep (~1.5 d).**
  All-HAB-on coupled stability; closed/open conservation (reuse the
  S4-5 harness extended for toxin/quota/N-fix-2); MMS; the HAB analogue
  of the order-of-record + parity gates; migration/reviewer docs.

Indicative wall-clock ≈ **11–13 working days**, sequenced after the
Steps-1+3+4 base merge. The merge-gate and the
`clearwater_modules_v3 → clearwater.processes` cutover constraints from
the NSM2 plan §1 carry forward unchanged.

---

## 6. V&V tier summary

| Mechanism | Primary V&V | Oracle |
|---|---|---|
| Bell-curve T (§2.1) | Tier-5 equation-parity rtol 1e-12 | W2 `FR/FF`/`ATRM` `w2modules.F90:375-384`, `water-quality.f90:241-245` |
| Photoinhibition (§2.2) | Tier-5 (Steele) / analytical (Platt-Jassby) | W2 `water-quality.f90:676-689` / Platt 1980 |
| Low-DO mortality (§2.3) | Tier-5 logic + dry/rewet test | W2 `water-quality.f90:300-305,701-702` |
| N-fixation (§2.4) | Tier-5 (opt 1) + N-conservation (opt 2) | W2 `water-quality.f90:691-694,1505,1579` |
| Toxin (§2.5) | Tier-5 + toxin mass-balance | W2 `water-quality.f90:1780-1805` |
| Source-attrib (§2.6) | conservation + MMS | W2 generic-const `water-quality.f90:1019-1069` (form) |
| Floor/rewet (§2.7) | unit + dry/rewet + diagnostic ledger | W2 `update.F90:99-120` (floor); rewet v3-native |
| P-luxury/Droop (§2.8) | literature + QUAL2K cross-check + P-conservation | Droop 1968; QUAL2K (no W2 oracle) |
| Surface-light (§2.9) | analytical (sub-layer Beer–Lambert/Steele) | closed form; W2 (b) excluded-ref only |

Tier-2 (bit-identical-at-default) is the universal structural gate;
NSM2-Fortran is **not** the HAB oracle (HAB is largely absent upstream)
— W2 source where it exists, else literature/analytical, exactly as
the author directed.

---

## 7. Review criteria

Approved when the author has accepted: (1) the locked scope + Q1
resolution (§1); (2) the per-mechanism formulations and their W2/
literature grounding (§2); (3) the D-HAB-* decisions (§4); (4) the
non-conservative-by-design contract for floor/seed and N-fix-1 (§3);
(5) the phased plan, estimates, and the inherited merge-gate/cutover
constraints (§5).
