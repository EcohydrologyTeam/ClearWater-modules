# S4-6 — NSM2 Step-4: Migration, Configuration & LimnoTech Review Guide

**Phase:** S4-6 (final Step-4 phase — documentation, migration, review
prep). **Date:** 2026-05-18. **Branch:** `nsm2-features/step4`
(parent chain off Step-1). **Status of Step-4 code:** S4-0…S4-5
(+ inserted S4-2.5 / S4-2.5b) complete, committed, pushed; full v3
suite **679 passed, 0 failed**; coupled-demo bit-identical vs the
gold-standard baseline `9e3d157` at all default (feature-off) settings.

> **Naming forward-reference (read once).** This document and all
> examples use the **current** import path `clearwater_modules_v3`
> (e.g. `from clearwater_modules_v3.examples.nsm1_demo_setup import
> build_nsm1_demo`). The repository/package is expected to be renamed
> to **ClearWater-processes** with the import becoming
> `from clearwater import processes`. When that rename lands, every
> `clearwater_modules_v3...` path in the docs maps 1:1 to the new
> namespace; no other content changes. This is the single place that
> note appears — assume it applies throughout.

> **Merge gate (binding).** `nsm2-features/step4` is **not** to be
> merged into `streaming` (or `main`) until the author has met with
> LimnoTech to review the `streaming`-branch code. The subsequent
> `streaming`→`main` merge and the probable repository rename are the
> author's out-of-band actions. S4-6 is documentation only and performs
> no merge.

---

## 1. What Step-4 added (feature inventory)

| Feature | Flag / input (default) | Key commit(s) | State added |
|---|---|---|---|
| Multi-pool organic matter | `multipool_om` (False) | `60a278c` (ext. `4692bde`, gap `87b9074`) | `RPOC/LPOC/RDOC/LDOC`, `RPON/LPON/DON`, `RPOP/LPOP/DOP` |
| Silica cycle | `use_silica` (False) | `6d0f6a0` | `DSi`, `PBSi` |
| Salinity foundation + NSM2-faithful DOX O₂sat salinity | `salinity` / `specific_conductance` (absent ⇒ 0) | `1b63e99` | `salinity` (registered only when ≠ 0) |
| Alkalinity/pH carbonate solver + NSM1-SCI-A1 | `use_pH_solver` (False); SCI-A1 unconditional | `9e3d157`, re-baseline `2046baa` | `pH`, `[CO2*]` diagnostics (solver on) |
| Methane & sulfide | `use_CH4` (False), `use_HxS` (False) | `5099c04` | `CH4`, `HxS` (O₂-equivalent); `H2S` diagnostic |
| N₂/CO₂ Henry-law salinity (salting-out) | driven by `salinity` (S=0 ⇒ inert) | memo `e431e23`, impl `bbc6c71` | none (modifies Henry constants) |
| Integration / order-of-record / conservation / MMS / Fortran-parity | — | `e8cdf29` | none (tests + docs) |

Authoritative per-feature extraction / decision logs (the reviewer
index, §7): `design/nsm2_multipool_om_{gap_analysis,fortran_extraction}.md`,
`design/nsm2_silica_fortran_extraction.md`,
`design/nsm2_salinity_foundation_extraction.md`,
`design/s4_2_5b_weiss_salinity_research.md`,
`design/nsm2_alkalinity_ph_fortran_extraction.md`,
`design/nsm2_methane_sulfide_fortran_extraction.md`,
`design/nsm2_s4_5_integration_extraction.md`.

---

## 2. Back-compatibility contract (the single most important guarantee)

**Every Step-4 feature is off by default, and the all-defaults coupled
trajectory is byte-for-byte identical to the v3 1.0 gold-standard
baseline `9e3d157`** (zero-tolerance `numpy.array_equal`, verified by
`tests/v3/nsm1/baseline/check_baseline_parity.py` on every Step-4
commit). Existing NSM1 applications that do not opt in see **no change**
— with one deliberate, documented exception:

- **NSM1-SCI-A1** (in `9e3d157`, re-baselined `2046baa`): the
  algal/benthic-algae alkalinity term was reformulated from its
  carbon-routed basis to the **nitrogen-flux basis** (CE-QUAL-W2
  `water-quality.f90` / Stumm & Morgan). This is an unconditional
  scientific correction (≈2 % off-Redfield basis error retired) and is
  the **only** non-opt-in trajectory change vs v3 1.0 — it perturbs the
  `alkalinity` variable only and triggered a documented `alkalinity`-
  only re-baseline (the NSM1-CA-1 / NSM1-SCI-N1 precedent). All other
  variables remain the strict non-regression contract.

Documented intended divergences from raw NSM2 Fortran (carried from
S4-1, re-confirmed in `nsm2_s4_5_integration_extraction.md §3`):

- **D2** — multi-pool `RPOC` hydrolysis routes to `RDOC` (CE-QUAL-W2-
  consistent), not to `LDOC` as in raw `modCarbon.f90`. Documented
  permanent deviation; asserted in the Tier-5 parity test.
- **D4** — multi-pool OM→DIC is `RDOC_min + LDOC_min` in **mg-C/L/d**
  (no `/12000`), conforming to v3 Phase-9.E / `parameter_defaults_
  corrections.md §1.11`.

---

## 3. Configuration / YAML schema for the Step-4 features

The canonical default config is
`src/clearwater_modules_v3/config/nsm1_default.yml` (11 NSM1 Processes,
v3 defaults). The headless Python builder
`clearwater_modules_v3.examples.build_nsm1_demo` mirrors it and is the
recommended entry point for NSM1/NSM2 runs without transport/I-O.

### 3.1 Builder (recommended)

```python
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

demo = build_nsm1_demo(
    multipool_om=True,     # 10-pool OM (RPOC/LPOC/RDOC/LDOC, RPON/LPON/DON,
                           #             RPOP/LPOP/DOP) replaces lumped
                           #             poc/doc/organic_nitrogen/organic_phosphorus
    use_silica=True,       # adds the Silica process + DSi/PBSi
    use_pH_solver=True,    # live carbonate/pH solver (see §5)
    use_CH4=True,          # adds MethaneSulfide CH4 kinetics
    use_HxS=True,          # adds MethaneSulfide total-sulfide kinetics
    salinity=15.0,         # PSU; OR specific_conductance=<µS/cm>
)
demo.run(start, n_steps=...)
```

Each flag defaults to `False` (and `salinity` to absent ⇒ 0.0), which
is the bit-identical back-compat path (§2). `salinity` and
`specific_conductance` are mutually exclusive inputs (PSU takes
precedence); `salinity` is registered as a trajectory variable **only
when non-zero** (the feature-off-no-new-variable discipline — a
freshwater run adds no `salinity` variable and stays byte-identical).

### 3.2 YAML

`multipool_om` is a Carbon/Nitrogen/Phosphorus process parameter;
`use_silica` / `use_pH_solver` / `use_CH4` / `use_HxS` are global
parameters consumed by the relevant processes; `salinity` /
`specific_conductance` are model-wide forcings. Schematically, extending
the `nsm1_default.yml` template:

```yaml
processes:
  - nitrogen:   { multipool_om: true }
  - phosphorus: { multipool_om: true }
  - carbon:     { multipool_om: true }
  # Silica / MethaneSulfide processes are added to the firing order
  # when use_silica / use_CH4|use_HxS are set (global parameters).
global_parameters:
  use_silica:    true
  use_pH_solver: true
  use_CH4:       true
  use_HxS:       true
# salinity (PSU) or specific_conductance (µS/cm) supplied as a forcing
# via data_sources/variable_map, exactly like water_temperature/depth.
```

The Python builder is the authoritative wiring reference; the
`init_from_file` YAML path requires every new state variable
(`RPOC`…`PBSi`, `CH4`, `HxS`) to be wired to a `data_sources` provider
via `variable_map`, identical in mechanism to the existing NSM1 state.

---

## 4. Migration: NSM1 lumped → NSM2 multi-pool

### 4.1 Do nothing → unchanged

Leaving every flag at its default keeps the lumped NSM1 state
(`poc/doc`, `organic_nitrogen`, `organic_phosphorus`) and the exact v3
1.0 behavior (§2). No migration is required to keep an existing
application running.

### 4.2 Opting into multi-pool OM

Setting `multipool_om=True` replaces the four lumped organics with the
ten NSM2 pools. Existing initial conditions for `organic_nitrogen`,
`organic_phosphorus`, `poc`, `doc` must be **partitioned** into the
refractory/labile/particulate/dissolved pools. Guidance:

- **Organic N:** `OrgN → RPON + LPON + DON`. In the absence of
  site-specific fractionation, a defensible default split mirrors the
  demo initial conditions (refractory : labile : dissolved). Confirm
  the totals are preserved: `RPON + LPON + DON ≈ OrgN`.
- **Organic P:** `OrgP → RPOP + LPOP + DOP` (same approach).
- **Carbon:** `POC → RPOC + LPOC`; `DOC → RDOC + LDOC`. The demo
  default ICs (`nsm1_demo_setup.default_initial_conditions`,
  `multipool_om=True` branch) are a worked, mass-preserving example
  (lumped totals 4.0/1.0/1.726/0.24 split across the ten pools) — copy
  and rescale to the application's measured totals.
- **Mass closure is testable:** the S4-5 closed-system conservation
  test (`tests/v3/nsm1/test_s4_5_conservation.py`) demonstrates the
  coupled multi-pool subsystem conserves N/P/C/Si to `rtol 1e-9`; the
  per-process S4-1/S4-2 Tier-1 tests assert the same per element.

### 4.3 Silica, methane/sulfide, pH solver, salinity

- **Silica** (`use_silica=True`): supply `DSi`/`PBSi` initial
  conditions; diatom growth limitation activates only for algae groups
  that set `si_limitation_option=2` (otherwise `f_Si≡1`, exactly the
  pre-silica behavior).
- **Methane/sulfide** (`use_CH4`/`use_HxS`): `CH4`/`HxS` are carried in
  **O₂-equivalent units** (mg-O₂/L, the v3 CBOD convention). The bed
  source is parameterized and zero by default (`rch4_20=rh2s_20=0`,
  `use_SedFlux` deferred to Step-3); CH₄ oxidation routes O₂ demand to
  DOX directly and `(12/64)·CH4_Ox` to DIC (mg-C).
- **pH solver:** see §5.
- **Salinity:** supply `salinity` (PSU) or `specific_conductance`
  (µS/cm). At `S=0` every salinity-dependent term (DOX O₂sat
  Benson-Krause; N₂/CO₂ Henry salting-out) reduces *exactly* to its
  freshwater value (`exp(0)=1`, IEEE-exact) — brackish/estuarine
  applications (e.g. Lake Pontchartrain) opt in by supplying the
  forcing, with no effect on freshwater runs.

---

## 5. Live carbonate/pH solver supersedes the post-hoc-pH stopgap

The v3 1.0 NSM1 design specification (Section 14, decision dated
2026-05-04) made `Alkalinity` a simple tracer and committed v3 1.0
documentation to a **worked example of post-hoc pH computation** from
`Alk`/`DIC`/`T`/salinity output trajectories, "pending LimnoTech
confirmation that no current applications require pH from day one."

**That stopgap is now superseded.** S4-3 (`9e3d157`) delivered a live
carbonate-equilibrium pH solver (`use_pH_solver`, default off):
`pH`, `[CO2*]`, carbonate speciation, `f_NH3`, and CO₂ atmospheric
exchange via the reaeration menu, with ionic-strength (salinity)
correction plumbed and the algal alkalinity term on the corrected
N-flux basis (NSM1-SCI-A1). pH is now a first-class in-simulation
quantity when the solver is enabled — no post-processing required. The
post-hoc worked example is retained only as a lightweight
output-trajectory convenience for users who run with the solver off;
it is no longer the recommended path for applications that need pH.

---

## 6. Appendix A — extended state-variable & parameter mapping

Extends plan §10 (and Step-1 Appendix A) with the **implemented** status
and the salinity/Henry rows.

| v3 (Step 4) | NSM2 (Fortran) | CE-QUAL-W2 | Status / notes |
|---|---|---|---|
| `RPON,LPON,DON` | RPON, LPON, DON | RPOM-N/LPOM-N/DOM-N | implemented (`60a278c`); replaces lumped `organic_nitrogen` |
| `RPOP,LPOP,DOP` | RPOP, LPOP, DOP | — | implemented; replaces lumped `organic_phosphorus` |
| `RPOC,LPOC,RDOC,LDOC` | RPOC, LPOC, RDOC, LDOC | LDOM/RDOM-C | implemented; replaces `poc`/`doc`. **D2:** RPOC→RDOC (W2-consistent, not raw-Fortran RPOC→LDOC) |
| `DSi,PBSi` | available Si, biogenic Si | `DSI`,`PSI` | implemented (`6d0f6a0`); wires Step-1 `AWsi`/`KsSi`/`si_limitation_option` |
| `CH4,HxS` | CH4, H2S | `CH4`,`H2S` | implemented (`5099c04`); O₂-equivalent units; `H2S=fh2s·HxS` diagnostic; parameterized bed source (Step-3 later) |
| `pH,[CO2*],f_NH3` | derived | W2 carbonate routine | implemented (`9e3d157`, `use_pH_solver`); diagnostic, not transported |
| `salinity` (PSU) / `specific_conductance` | (NSM2: DOX O₂sat salinity only) | W2 `SATO` / TDS→ionic strength | implemented (`1b63e99`); registered only when ≠0; S=0 bit-identical |
| CO₂ Henry salting-out (Weiss 1974) | (absent) | (absent — W2 freshwater-only on gas Henry) | implemented (`bbc6c71`); Tier-6 canonical extension; S=0 exact |
| N₂ Henry salting-out (Hamme & Emerson 2004) | (absent) | (absent) | implemented (`bbc6c71`); ratified substitution for non-traceable Weiss-1970 N₂ digits; Tier-6; S=0 exact |
| `multipool_om` (flag) | (implicit; always multi-pool) | (implicit) | back-compat switch, default false |
| `CH4/H2S/Si_sed_release` | Di Toro `JCH4/JH2S/JSi` | sediment compartment | parameterized (zero default) now; Step-3 mechanistic later |
| benthic-stress; biogenic-Si reactivity; CH₄ gas store | (absent in NSM2) | (W2 declared-unused / Bubbles) | **Step-3 extension points — reserved, not built in v3 1.x** |

---

## 7. LimnoTech reviewer's guide

**Branch:** `nsm2-features/step4` (off the merged Step-1 multi-group
algae work). **Commit chain** (oldest→newest):

```
87b9074 S4-0  multi-pool OM gap analysis & migration plan
4692bde S4-1a multi-pool OM Fortran extraction + locked decisions
60a278c S4-1  multi-pool organic matter
6d0f6a0 S4-2  silica cycle (DSi/PBSi) + diatom f_Si limitation
1b63e99 S4-2.5 salinity foundation + NSM2-faithful DOX O2sat salinity
9e3d157 S4-3  alkalinity/pH carbonate solver + NSM1-SCI-A1
2046baa       (alkalinity-only re-baseline for SCI-A1)
5099c04 S4-4  methane (CH4) + total sulfide (HxS)
e431e23 S4-2.5b research memo (Weiss-1974 CO2 / Hamme&Emerson-2004 N2)
bbc6c71 S4-2.5b N2/CO2 Henry salinity (salting-out)
e8cdf29 S4-5  integration, order-of-record, conservation, MMS, Fortran parity
```

**Decision logs (each phase has an authoritative extraction +
locked-decision doc — start here):** see §1 file list. Notable
author-locked decisions surfaced via explicit Q&A: S4-2 D-Si-1…6;
S4-3 SCI-A1-unconditional + solver-default-off + ionic-strength-now +
graceful-failure; S4-2.5 D-SAL-1…5 (salinity is a *current* first-class
requirement — Lake Pontchartrain / ACTIONS — not a future reservoir
hook); S4-2.5b CO₂=Weiss-1974, N₂=Hamme&Emerson-2004 (Weiss-1970 N₂
digits not open-traceable — ratified substitution; a numeric defect in
the research memo's draft N₂ Tier-6 values was found and corrected, see
`s4_2_5b_weiss_salinity_research.md` correction note); S4-4 D-MS-1…6
(separate CH4/HxS flags, O₂-equivalent units, NSM2-faithful);
S4-5 D-INT-1…5 (analytical equation-parity not Fortran build;
feature-gated reorder, no re-baseline; both conservation modes;
single-process MMS; **codify+assert the order of record rather than
physically reorder** — the validated order already satisfies every
coupling-relevant Section-5 constraint, the lone divergence being
coupling-neutral).

**Validation tiers and how to run them:**

- **Bit-identical parity** (the structural gate, every commit):
  `pixi run --environment dev python
  tests/v3/nsm1/baseline/check_baseline_parity.py` → "OK: bit-identical
  parity vs …9e3d157". Reordering/operand-shift is exactly the
  regression class this catches; re-baseline is reserved for reviewed
  kinetics changes (only SCI-A1 qualified, `alkalinity`-only).
- **Full suite:** `pixi run --environment dev python -m pytest -q
  tests/v3` → **679 passed**.
- **Per-feature rigor:** Tier-1 closed-system conservation
  (`test_*_multipool_tier1.py`, `test_silica_tier1.py`,
  `test_s4_5_conservation.py`); Tier-5 NSM2-Fortran analytical
  equation-parity rtol 1e-12 (`test_*_fortran_parity_tier5.py`,
  `test_methane_sulfide.py`, `test_s4_5_fortran_parity_tier5.py`);
  Tier-6 canonical cross-checks (`test_henry_salinity_tier6.py`);
  order-of-record (`test_s4_5_process_order.py`); MMS integrator order
  (`test_s4_5_mms.py`).

**Items warranting reviewer attention:**

1. **NSM1-SCI-A1** — the only non-opt-in trajectory change vs v3 1.0
   (`alkalinity`-only re-baseline). Confirm acceptance of the N-flux
   basis correction and the documented re-baseline.
2. **D2 / D4** — documented intended divergences from raw NSM2 Fortran
   (W2-consistent RPOC→RDOC; mg-C/L DIC). Confirm these are accepted as
   permanent.
3. **S4-2.5b substitution** — N₂ Henry salting-out uses Hamme & Emerson
   (2004) because Weiss-1970's own N₂ digits are not open-traceable.
   Confirm the substitution and the Tier-6 (not NSM2-faithful) status.
4. **Step-3 boundary** — sediment bed sources are parameterized (zero
   default); the Di Toro mechanistic provider and the reserved
   extension points (benthic-stress, biogenic-Si, CH₄ gas store) are
   explicitly out of v3 1.x scope (plan §4.E).
5. **Merge gate** — no merge to `streaming`/`main` precedes this
   review; the rename to **ClearWater-processes** is the anticipated
   post-review repackaging.

**Out of scope for this review:** Step-3 sediment diagenesis
(mechanistic Di Toro) and any harmful-algal-bloom capability — both are
separate future workstreams, not part of Step-4.

---

## 8. Step-4 completion statement

With S4-6 the Step-4 NSM2 feature set (multi-pool OM, silica,
alkalinity/pH carbonate solver + SCI-A1, methane/sulfide, salinity
foundation, N₂/CO₂ Henry salting-out, integration/order/conservation/
MMS/Fortran-parity) is **code-complete, validated, and documented**,
ready for the LimnoTech review and a subsequent v3.x release. The
branch awaits that review before any merge or repository rename.
