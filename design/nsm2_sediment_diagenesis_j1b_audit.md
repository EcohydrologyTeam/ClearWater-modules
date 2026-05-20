# J-1b — Audit: Fortran SedimentPOM Direct-to-Bed Contributions vs Step-4's Parallel Architecture

**Phase:** J-1b (Step-3 ↔ Step-4 join). **Companion to** `nsm2_sediment_diagenesis_fortran_extraction.md` §4 and the J-1 commit `721ba39` (deferred this audit). **Resolution: document-and-close (no behavioral code change).** A structural-invariant test on the audit conclusion lands with this memo.

## 1. Scope and prior context

J-1 (`721ba39`) wired the canonical Fortran `SedimentPOM` particulate-OM block (extraction §4 lines 944-952) into `SedFlux._compute_deposition_from_registry`: Step-4 multi-pool OM pools `LPOC`/`RPOC`/`LPON`/`RPON`/`LPOP`/`LPOP` route through the `FLPO*`/`FRPO*` split-fraction interface into `JPOC`/`JPON`/`JPOP` G1/G2/G3 arrays the Di Toro kernel consumes. The Fortran `SedimentPOM` adds three more direct-to-bed contributions (modSedFlux.f90:956-990):

1. **CBOD sedimentation** (`:956-960`): `JPOC(g) += ksbod_tc·FCBOD{g}·CBOD/roc`.
2. **Algae settling** (`:963-975`): `JPOC(g) += FAP{g}·rca·Ap·vsap` (and analogous JPON, JPOP, JBSi).
3. **Benthic-algae death** (`:978-990`): `JPOC(g) += BenthicDeath·(1-Fw)·rcb·FAB{g}` (and analogous N, P).

J-1 deferred these three pending verification that they wouldn't double-count against Step-4's mortality routing into `RPOC`/`LPOC`. This memo records that audit.

## 2. Audit method

For each Fortran direct-to-bed term, trace the corresponding Step-4 mass flow in v3:

- Where does the analogous mass loss appear in the Step-4 water-column process?
- Does that mass route to `RPOC`/`LPOC`/etc. (caught by J-1's `vsl/vsr` settling routing into Di Toro), to the legacy `POM` Process's `pom` state, to some other bed sink, or to nowhere (mass leak)?

Code references below are at `step3-step4-join` HEAD (J-3 = `a3e6893`).

## 3. Findings

### 3.1 Algae settling — handled by legacy POM Process

Step-4's `floating_algae.py:374-712` caches `algal_pom_from_settling_rate = vsap·Ap·(AWd/AWa)/h2` for the v3 legacy POM Process to consume (the v1 NSM1 layer-2 POM bed-pool kinetics; `pom.py` reads this cache in `run()` and adds it to the `pom` state). The legacy POM Process is **active in the NSM2 mechanistic demo** (verified live: `build_nsm2_demo` includes `POM` in `process_order` and the `pom` state is registered):

```
processes: ['SedFlux', 'FloatingAlgae', 'BenthicAlgae', 'Nitrogen',
            'POM', 'CBOD', 'Carbon', 'MethaneSulfide', 'Phosphorus',
            'Silica', 'N2', 'DOX', 'Pathogen', 'Alkalinity']
```

So in v3 Step-4, algae settling mass goes into the legacy `pom` (Di Toro layer-2 lumped first-order pool). **Adding the Fortran's `vsap·Ap` direct term to the Di Toro routing would double-count** against the legacy POM Process. **Do not add.**

### 3.2 Benthic-algae death — handled by legacy POM Process

Same pattern: `benthic_algae.py` caches `balgae_pom_from_mortality_rate = BenthicDeath·(1-Fw)·rcb/h2` for the legacy POM Process. **Do not add to Di Toro.**

### 3.3 CBOD sedimentation — separate Step-4 mass leak; not a J-1b concern

`cbod.py:340` computes `rate = -oxidation_rate - settling_rate` and subtracts both from CBOD. The settled mass is **not routed to any destination** — neither RPOC/LPOC (multipool path) nor the legacy POM Process. It vanishes. This is a Step-4 mass leak independent of the J-1b deferral.

The Fortran `SedimentPOM` (`:956-960`) routes settled CBOD to JPOC via `ksbod_tc·FCBOD{g}·CBOD/roc`, but this Fortran formula has an ambiguous unit treatment: `ksbod_tc·CBOD` is mg-O₂/L/d (volumetric rate); `/roc` gives mg-C/L/d; JPOC's documented unit is g-C/m²/d (areal flux), requiring an additional `·depth` factor that the Fortran lines do not include explicitly. Closing the CBOD leak by adopting the Fortran term requires a Fortran-vs-Step-4 unit reconciliation that is **outside J-1b's deferral concern** (the original deferral was about double-counting with Step-4 mortality routing; CBOD leak is a different problem). Flagged for separate future work.

## 4. Architectural conclusion

In v3 Step-4's **"parallel" architecture (Decision #1)**:

- **Algal/benthic-algal mortality** → Step-4 multipool path: `algae_rpoc = Frpocp·algal_c_death`, `algae_lpoc = Flpocp·algal_c_death` → `RPOC`/`LPOC` water-column pools → settle at `vsl`/`vsr` → routed by J-1 into Di Toro `POC2` G-pools.
- **Algal settling** (living cells, `vsap·Ap`) and **benthic-algae death** (`BenthicDeath·(1-Fw)`) → legacy POM Process → `pom` state (Di Toro layer-2 lumped first-order pool, separate from the Di Toro provider's multi-G G1/G2/G3 pools).

These are **two distinct bed-OM accounting models running in parallel** in mechanistic mode. The Di Toro provider is authoritative for sediment-water fluxes (`SOD`/`JNH4`/`JNO3`/`JDIP`/`JDIC`/`JCH4`/`JH2S`/`JSi`); the legacy POM tracks an additional, independent pool with its own dissolution-to-DOC pathway (via `pom_doc_source_rate` consumed by Carbon).

The Fortran NSM2 collapses these flows into a single Di Toro accounting because Fortran NSM2 does **not** have a parallel legacy POM Process — it is purely Di Toro multi-G. v3's parallel architecture handles the same physical mass flows but routes them through two distinct bed-OM models, by deliberate design (Decision #1).

**Therefore the Fortran's three direct-to-bed terms (algae, CBOD, benthic-algae) are not needed in v3 mechanistic mode.** Adding them would double-count algae/benthic-algae against the legacy POM Process; CBOD would close a separate Step-4 leak but only after a Fortran-vs-Step-4 unit audit.

## 5. Action — J-1b closure

- ✅ Audit findings recorded here.
- ✅ Structural-invariant test (`tests/v3/test_sediment_diagenesis_j1b_v3.py`) — asserts the legacy POM Process is present in the NSM2 demo + Fortran direct-to-bed terms are intentionally absent from SedFlux's deposition routing.
- ✅ `SedFlux._compute_deposition_from_registry` docstring updated: the J-1 "deferred to J-1b" note is replaced with the audit conclusion (parallel-architecture handles algae/benthic; CBOD leak is separate Step-4 work).
- ✅ Project memory updated.

**Step-3 ↔ Step-4 join is complete on `step3-step4-join` (J-0…J-3 + J-1b closeout).** No further deferred work in this join. The next phase is the §6 cutover gate, at which point this branch is the integrated NSM2 contribution.

## 6. Carried forward as separate Step-4 work — **K-1 update**

- **CBOD sedimentation mass leak. CLOSED IN K-1 (2026-05-19).** Resolved via option (b) above (Fortran-NSM2-faithful per Decision #7): `SedFlux._compute_deposition_from_registry` now adds the Fortran direct-to-bed term `JPOC(g) += ksbod_tc·CBOD/roc · FCBOD{g} · depth` in mechanistic mode, with the explicit `* depth` factor restoring dimensional correctness against JPOC's documented g-C/m²/d unit. Cross-process binding to `CBOD` in `SedFlux.init_process` (mirrors POM's binding pattern). Legacy POM does not consume CBOD, so no double-counting. The parallel-architecture invariant for algae/benthic-algae (§3.1, §3.2) is UNCHANGED. In parameterized mode (`use_SedFlux=False`) the pre-existing leak persists (matches pre-K-1 behaviour) — Tier-2 9e3d157 byte-identical preserved.
