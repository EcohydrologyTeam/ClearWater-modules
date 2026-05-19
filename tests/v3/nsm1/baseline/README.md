# Phase 0 Baseline Artifacts — v3 NSM1 Pattern Alignment

Originally captured 2026-05-13 against commit `186b5c4` ("Add v3 NSM1 pattern alignment specification") on branch `streaming`.

**Active baseline: `9e3d157`** (re-baselined 2026-05-18 for **NSM1-SCI-A1**, the S4-3 carbon-routed → N-flux algal/benthic alkalinity correction — Todd-signed-off; an **`alkalinity`-only** trajectory change, every other state variable bit-identical to `6c10f36`; the NSM1-CA-1 / NSM1-SCI-N1 precedent; see "Re-baseline log" below). `6c10f36` (CA-1+SCI-N1+SCI-A3+SCI-A2), `3a8c188`, `b51df71`, `624ed7c` and `186b5c4` artifacts are retained in the tree for auditability and are no longer the active reference.

These artifacts are the **gold reference** for the zero-regression contract in `design/clearwater_modules_v3_nsm1_pattern_alignment_specification.md` §11. Every per-Process phase commit (Phase 1 through Phase 10) of the pattern-alignment work must reproduce them bit-identically when no `REGISTRY_DIAGNOSTICS` names are pre-registered.

## Files

| File | Purpose |
|---|---|
| `baseline_coupled_trajectory_9e3d157.nc` | **ACTIVE.** 4,320-substep coupled NSM1 demo trajectory at S4-3 (NSM1-SCI-A1 N-flux algal/benthic alkalinity). Differs from `6c10f36` in **`alkalinity` only** (every other state variable bit-identical); same shape/contract. **Load-bearing for §11.2.** |
| `baseline_coupled_trajectory_6c10f36.nc` | Superseded by `9e3d157` (NSM1-SCI-A1; `alkalinity`-only delta). Was the CA-1 + SCI-N1 + SCI-A3 + SCI-A2 terminal baseline. Retained for auditability. |
| `baseline_coupled_trajectory_3a8c188.nc` | Superseded (through SCI-A3; encodes the SCI-A2 0.5 mortality-C mis-routing). 4,320-substep coupled NSM1 demo trajectory. Retained for auditability. |
| `baseline_coupled_trajectory_b51df71.nc` | Superseded (CA-1+SCI-N1; encodes the SCI-A3 algae total-shortwave defect). 4,320-substep coupled NSM1 demo trajectory. Retained for auditability. |
| `baseline_coupled_trajectory_624ed7c.nc` | Superseded (CA-1 only; encodes the SCI-N1 4× denitrification-alkalinity defect). Retained for auditability. |
| `baseline_coupled_trajectory_186b5c4.nc` | Superseded (pre-CA-1; encodes the raw-weight alkalinity bug). 4,320-substep coupled NSM1 demo trajectory; 20 state/forcing variables × 5 cells × 4,321 substep indices (initial condition + 4,320 substeps). Bit-identical reproducibility verified across two consecutive captures. Retained for auditability. |
| `baseline_junit_full_6c10f36.xml` | **ACTIVE (terminal).** Full repo test suite JUnit XML at the CA-1 + SCI-N1 + SCI-A3 + SCI-A2 fixes (999 passed, 2 xfailed, 0 failed, 314.59 s wall; +2 vs `3a8c188` from the new SCI-A2 regression tests). |
| `baseline_tier1_junit_6c10f36.xml` | **ACTIVE (terminal).** Tier 1 conservation tests JUnit XML at the CA-1 + SCI-N1 + SCI-A3 + SCI-A2 fixes. |
| `baseline_junit_full_3a8c188.xml` | Superseded (through SCI-A3). Full repo test suite JUnit XML (997 passed, 2 xfailed, 0 failed, 319.51 s wall). |
| `baseline_tier1_junit_3a8c188.xml` | Superseded (through SCI-A3). Tier 1 conservation tests JUnit XML (40 passed). |
| `baseline_junit_full_b51df71.xml` | Superseded (CA-1+SCI-N1). Full repo test suite JUnit XML (995 passed, 2 xfailed, 0 failed, 319.15 s wall). |
| `baseline_tier1_junit_b51df71.xml` | Superseded (CA-1+SCI-N1). Tier 1 conservation tests JUnit XML (40 passed). |
| `baseline_junit_full_624ed7c.xml` | Superseded (CA-1 only). Full repo test suite JUnit XML (993 passed, 2 xfailed, 0 failed, 327.77 s wall). |
| `baseline_tier1_junit_624ed7c.xml` | Superseded (CA-1 only). Tier 1 conservation tests JUnit XML (40 passed). |
| `baseline_junit_full_186b5c4.xml` | Superseded (pre-CA-1). Full repo test suite JUnit XML (805 passed, 2 xfailed, 0 failed, 71.36 s wall). |
| `baseline_junit_186b5c4.xml` | `tests/v3` subset JUnit XML (392 passed, 0 xfailed, 11.89 s wall). |
| `baseline_pytest_full_186b5c4.txt` | Verbose pytest text output for the full suite. |
| `baseline_pytest_v3_186b5c4.txt` | Verbose pytest text output for `tests/v3` only. |
| `baseline_pytest_summary_186b5c4.json` | Extracted summary: counts, xfailed list, slow tests >1s, wall times. **Load-bearing for §11.4.** |
| `baseline_tier1_junit_186b5c4.xml` | Tier 1 conservation tests JUnit XML (40 passed, 8.69 s wall). |
| `baseline_tier1_summary_186b5c4.json` | Tier 1 summary: per-test status and timing; asserted contract `rtol=1e-12, clip_events == {}`. **Load-bearing for §11.4.** |
| `baseline_pixi_list_186b5c4.txt` | Full conda+pypi dependency pin (329 packages) via `pixi list`. Re-capture this if dependencies change; do not silently re-baseline. |
| `capture_baseline_trajectory.py` | Script that produced `baseline_coupled_trajectory_*.nc`. Run via `pixi run --environment dev python tests/v3/nsm1/baseline/capture_baseline_trajectory.py <commit>`. |
| `check_baseline_parity.py` | Bit-identical parity check used by every subsequent phase commit. Exit code 0 = match, 1 = mismatch (prints offending variables). Run via `pixi run --environment dev python tests/v3/nsm1/baseline/check_baseline_parity.py`. |

## Reproduction

The baseline was captured in the `dev` pixi environment (only `dev` has the editable installs of `clearwater_modules`, `clearwater_data`, and `clearwater_riverine`):

```sh
pixi run --environment dev python tests/v3/nsm1/baseline/capture_baseline_trajectory.py 186b5c4
pixi run --environment dev pytest tests/ --junitxml=tests/v3/nsm1/baseline/baseline_junit_full_<commit>.xml
pixi run --environment dev pytest tests/v3/nsm1 -k tier1 --junitxml=tests/v3/nsm1/baseline/baseline_tier1_junit_<commit>.xml
```

## What "bit-identical" means here

`check_baseline_parity.py` uses `numpy.array_equal` on the raw `float64` values — `rtol=0, atol=0`, no tolerance whatsoever. A single-bit difference in a single cell at a single substep fails the check. This is the strongest invariant the test suite carries and is the only one that catches the operand-reordering / broadcast-shift class of regressions that motivated the §11.6 refactor-discipline rules.

## When to re-baseline

Only when one of the following changes:

- A dependency version (numpy, xarray, netCDF4, or anything upstream that affects floating-point evaluation order).
- A deliberate kinetics change committed outside the pattern-alignment work.
- A change to the demo's default initial conditions or default parameters that is intentional and reviewed.

Re-baselining is a separate, signed-off commit with its own short hash in the filenames. The old baseline files are not overwritten — they remain in the tree so the history of references is auditable.

## Re-baseline log

### `9e3d157` — 2026-05-18 — NSM1-SCI-A1 (N-flux algal alkalinity; S4-3)

Trigger: a deliberate kinetics correction (gold-standard spec C5 /
NSM2 plan §4.B, Todd-signed-off 2026-05-18). Commit `9e3d157` (S4-3)
reformulated the algal/benthic alkalinity term from the carbon-routed
basis (shared by v1 **and** the NSM2 Fortran) to the nitrogen-flux
basis (CE-QUAL-W2 `water-quality.f90:3150-3171` + Stumm & Morgan 1996
Table 4.5), retiring the ~2% off-Redfield basis error deferred from
the v3 1.0 gate.

**`alkalinity`-only.** Parity of the post-`9e3d157` demo vs `6c10f36`:
exactly one state variable diverges — `alkalinity` (21,600 cells,
`max|diff| ≈ 0.349` mg-CaCO3/L over 4,320 substeps); every other
variable is bit-identical. The S4-3 carbonate solver, `f_CO2`, and
salinity paths are gated off by default and do not perturb the
trajectory (the `use_pH_solver=false` / `*_limitation_option=1` /
`salinity=0` defaults). This is the exact disposition of the
NSM1-CA-1 (`624ed7c`) and NSM1-SCI-N1 precedents — each a deliberate
alkalinity-only kinetics correction with a single-variable
re-baseline.

Two-commit workflow (the `624ed7c` → `d16a2ea` precedent): commit
`9e3d157` is the fix (`test_baseline_parity_bit_identical` is red
there, against the superseded `6c10f36`); this re-baseline commit
adds `baseline_coupled_trajectory_9e3d157.nc` and repoints
`check_baseline_parity.py` / `test_coupled_demo_parity.py`, turning
it green. JUnit/Tier-1 XML sidecars are not regenerated (not
load-bearing for §11.2; the trajectory `.nc` is the contract);
`6c10f36` sidecars retained for reference.

### `6c10f36` — 2026-05-16 — NSM1-SCI-A2 (terminal gold-standard baseline)

Trigger: a deliberate kinetics change (gold-standard spec Workstream C1; E1 author decision). Commit `6c10f36` fixed NSM1-SCI-A2 (MAJOR): the operative algal/benthic mortality-carbon routing fraction `f_pocp`/`f_pocb` was corrected `0.5 → 0.8` (CE-QUAL-W2 `APOM`; v1 used 0.9), routing dead algal carbon predominantly to POC rather than ~half to DOC.

Scope of change vs `3a8c188`: **broad** — the POC/DOC re-partition cascades through the carbon→DIC→DO network and onward. ~16 variables differ (`algae_floating, alkalinity, ammonium, benthic_algae, cbod, dic, doc, n2, nitrate, organic_nitrogen, organic_phosphorus, oxygen_dissolved, pathogen, poc, pom, tip`). Captured under `pixi --environment dev`; parity re-verified under the conda `clearwater` test env.

**Terminal baseline.** NSM1-CA-1, NSM1-SCI-N1, NSM1-SCI-A3 and NSM1-SCI-A2 are the trajectory-perturbing changes in the gold-standard gate set. The remaining gate items genuinely do not alter the coupled-demo trajectory (re-verified per item): **C2** CBOD settling is dormant at the shipped `ksbod_20=0`; **C3** DOX-F1 is a doc/guard with no freshwater numeric change; **C4** DOX-F2 is a warning + opt-in floor that is off by default; **C5** is documentation-only; **D** is documentation/tests. Absent a new deliberate kinetics change or dependency bump, `6c10f36` is the final gold-standard reference. References in `test_coupled_demo_parity.py` and `check_baseline_parity.py` now point at `6c10f36`; prior artifacts retained unmodified.

### `3a8c188` — 2026-05-16 — NSM1-SCI-A3

Trigger: a deliberate kinetics change (gold-standard spec Workstream B1). Commit `3a8c188` fixed NSM1-SCI-A3 (MAJOR): FloatingAlgae/BenthicAlgae now convert `solar_radiation` (total broadband shortwave) to PAR (`× Fr_PAR`, Fr_PAR=0.47) at the process boundary before light limitation, restoring the v1 convention v3 had dropped (a v1→v3 regression).

Scope of change vs `b51df71`: **broad** — unlike the alkalinity-only CA-1/SCI-N1 fixes, the algae light-limitation change cascades through the coupled network. ~16 variables differ (`algae_floating, alkalinity, ammonium, benthic_algae, cbod, dic, doc, n2, nitrate, organic_nitrogen, organic_phosphorus, oxygen_dissolved, pathogen, poc, pom, tip`). Captured under `pixi --environment dev`; parity re-verified under the conda `clearwater` test env.

Correction (logged in-record): this entry was originally written as the "terminal gold-standard baseline", asserting that **C1 carbon-routing** (along with C2–C5/D) does not perturb the trajectory. That was **wrong** — NSM1-SCI-A2 (C1, `f_pocp/f_pocb`) re-partitions mortality carbon and cascades broadly, so `3a8c188` was superseded by `6c10f36` on the same day. The over-claim is corrected here rather than rewritten away; C2–C5/D were re-verified individually as genuinely non-perturbing (see the `6c10f36` entry). References now point at `6c10f36`; `3a8c188`, `b51df71`, `624ed7c` and `186b5c4` artifacts retained unmodified.

### `b51df71` — 2026-05-16 — NSM1-SCI-N1

Trigger: a deliberate kinetics change (gold-standard spec Workstream A2). Commit `b51df71` fixed NSM1-SCI-N1 (MAJOR): the denitrification alkalinity coefficient `r_alkden` was corrected `4/14/1000` → `1/14/1000` eq/mg-N (1 eq alkalinity per mol NO₃-N reduced; CE-QUAL-W2 `water-quality.f90:3157`, Stumm & Morgan), a deliberate divergence from the upstream Fortran/v1 defect.

Scope of change vs `624ed7c`: **only `alkalinity` differs** (21,600/21,600 cell-substeps; the denitrification source term); all other 19 variables bit-identical. Captured under `pixi --environment dev`; parity re-verified under the conda `clearwater` test env.

Note: this entry was originally logged as the "terminal gold-standard baseline" on the assessment that A1/A2 were the only trajectory-perturbing gate changes. That assessment **omitted SCI-A3 (B1)**, whose Fr_PAR fix is a broad algae-driven cascade; `b51df71` was therefore superseded by `3a8c188` on the same day. Retained for auditability.

### `624ed7c` — 2026-05-16 — NSM1-CA-1 alkalinity kinetics fix

Trigger: a deliberate kinetics change committed outside the pattern-alignment work (gold-standard spec Workstream A1). Commit `624ed7c` fixed NSM1-CA-1 (CRITICAL): the alkalinity algal/benthic coupling now uses the intensive carbon ratios `rca = AWc/AWa`, `rcb = BWc/BWd` instead of the raw stoichiometric weights, correcting a 1000×/100× overstatement of the floating/benthic alkalinity flux.

Scope of change vs `186b5c4` baseline: **only `alkalinity` differs** (21,600/21,600 cell-substeps); all other 19 state/forcing variables are bit-identical. Verified bit-identical across two environments (captured under `pixi --environment dev`; parity re-verified under the conda `clearwater` test env). The `186b5c4` `.nc` and companion XML/JSON/txt artifacts are retained unmodified; references in `test_coupled_demo_parity.py` and `check_baseline_parity.py` now point at `624ed7c`.

## Pathogen warnings during capture

`Pathogen` prints two warnings on the first capture about optional registry variables `Solid` and `ap` not being present. These are the once-only `_get_optional` warn-latches; they are part of the baseline behavior and will be reproduced (silently after the first emission) on every parity run.
