# H2-5 — Source-Attribution Tracers + Biomass Floor / Rewet Seeding: Extraction, Cross-check & Decision Log

**Phase:** H2-5 (HAB generic-tracer family + biomass floor / rewet
seed). **Branch:** `hab/step2` (H2-4 complete, `5ce70bc`, full v3
suite 755 green). **Date:** 2026-05-19. **Parent:** Step-2 spec
(`0e3f656` §2.6, §2.7), H2-0 locked decisions (`2a24910`).
Documentation only; implementation follows the locked decisions here.

Scope: (a) a configurable family of passive / first-order
**source-attribution tracers** + a **water-age** tracer, and (b)
per-group **biomass floor + rewet seeding**. Every mechanism is
per-group / per-tracer and **default-off ⇒ the all-default trajectory
is byte-for-byte the integrated base** (the inherited bit-identical
structural gate; tracers add NO state when disabled —
feature-off-no-new-variable, the CH4 / HxS / salinity / toxin / Droop
precedent).

## 1. Cross-check grounding — verified against the in-use W2 source

W2 tree actually in use: `/Users/todd/GitHub/ecohydrology/
W2_v45_ERDC25coding_2025-02-28` (the same tree the WQ-review memory
records as the canonical CE-QUAL-W2 source).

### 1.1 W2 generic constituents — `GENERIC_CONST` (verbatim)

`water-quality.f90:1003` `ENTRY GENERIC_CONST (JG)`; source/sink
assembled at `:1037-1041`:

```
IF (CGQ10(JG) /= 0.0) THEN
  CGSS = -CG0DK*CGQ10**(T1-20.0) - CG1DK*CGQ10**(T1-20.0)*CG
         - CGLDK*LIGHT*CG + XX
ELSE
  CGSS = -CG0DK - CG1DK*CG - CGLDK*LIGHT*CG + XX
ENDIF
IF (CGR  /= 0.0) CGSS = CGSS + CGR*SODD*DO2          ! :1043
IF (CGKLF/= 0.0) CGSS = CGSS + REAER*CGKLF*(CGCS-CG) ! :1047-1050
```

- `CG0DK` zero-order decay; `CG1DK` first-order decay; optional
  `CGQ10` Arrhenius (θ-style, base-20 °C) on **both** decay terms.
- `CGLDK` light-dependent decay, `XX` settling (`CGS`), `CGR·SODD·DO2`
  SOD-linked term, `CGKLF` reaeration toward `CGCS`.

**Faithful subset adopted (D2, locked):** the **zero-order +
first-order (+ optional Q10) decay** is the W2-grounded kinetic core
for source-fraction / residence tracers (the H2-0 row: "per-tracer
`decay` (0 = conservative); W2 generic-constituent kinetic form").
The light-decay / settling / SOD / reaeration terms are W2
generic-constituent **extras not required** for decoupled
source-attribution / age tracking and are **reserved hooks** (named,
inert, default 0) — same discipline as the H2-1 reserved Platt-Jassby
slots.

### 1.2 W2 water age — `WATER_AGE` (verbatim)

`water-quality.f90:1156` `ENTRY WATER_AGE`; `:1159`:

```
AGESS(K,I) = 1.0/DAY        ! age increases at one unit per day
```

A pure unit-rate clock, **no decay**. Adopted exactly: an `is_age`
per-tracer flag ⇒ `d/dt = +1.0` (units/day) instead of the decay
kinetics.

### 1.3 W2 biomass floor — `ALG_MIN` is NOT in the in-use W2 tree

The spec §2.7 / H2-0 ground the biomass floor on "W2 has a single
global floor `ALG_MIN` applied every step (`update.F90:99-120`)".
**Verified false against this W2 tree:** an exhaustive search
(`ALG_MIN` / `ALGMIN` / `MINCROP` / per-step algae `MAX(.,floor)`
clamp) finds **no such symbol or code anywhere** in `*.f90`/`*.F90`;
`update.F90:99-120` is unrelated macrophyte / `ULTIMATE` update code;
`w2modules.F90:321` (the cited "rejected per-group min-crop") is a
module variable-declaration block. (`MAX(.,0.0)` clamps exist only in
the Diagenesis sediment model, unrelated.)

**D1 (divergence flagged; Todd-resolved 2026-05-19):** implement the
biomass floor as a **v3-native non-conservative calibration device**
(bit-identical at the default `biomass_floor=0`; injected mass logged
to the diagnostic ledger). Cite W2 `ALG_MIN` as a **prior-W2-version
design precedent**, NOT a this-tree Tier-5 oracle. There is **no W2
parity test for the floor** (nothing to parity against in this tree);
its V&V is the unit + ledger test only. This changes only the oracle
attribution — the spec's own "non-conservative-by-design, no closure"
contract is unchanged. Rewet seeding remains a v3-native extension as
the spec already states (W2 has no dry/rewet reseed; v3 has explicit
wet/dry masking — the `test_dry_cell_robustness` contract).

## 2. v3 wiring plan (gated; bit-identical at default)

### 2.1 Source-attribution + water-age tracers (the H2-3 Toxin scaffold)

- New `parameters/attribution_tracer.py` + `processes/
  attribution_tracer.py` `class AttributionTracer(Process)`,
  mirroring the H2-3 `Toxin` scaffold (count-gated, group-free
  passive constituents).
- **State (registered ONLY when `n_attrib_tracers > 0`):**
  `attrib_tracer` dims `(cell, attrib_tracer)`
  (feature-off-no-new-variable ⇒ bit-identical; the CH4/HxS/salinity/
  toxin precedent).
- **Per-tracer coefficients** (scalar broadcast, or length-N list per
  the Toxin `_per_toxin` precedent): `attrib_decay` (1/d, 0 =
  conservative; W2 `CG1DK`), `attrib_cg0` (zero-order, W2 `CG0DK`,
  default 0), `attrib_q10` (W2 `CGQ10`, default 0 = no Arrhenius),
  `attrib_is_age` (0/1; 1 ⇒ the `AGESS = 1/day` clock, decay ignored).
- **One-substep kinetics (Forward Euler + `clip_negative_state`,
  the Toxin precedent):**

  ```
  is_age == 1 :  d/dt = +1.0                       (W2 AGESS=1/DAY)
  else        :  fT   = attrib_q10**(T-20)  if attrib_q10!=0 else 1
                 d/dt = -attrib_cg0*fT - attrib_decay*fT*C   (W2 GENERIC_CONST)
  ```

  `decay=0, cg0=0, is_age=0` ⇒ a strictly **conservative** tracer
  (exact mass conservation, Tier-1).
- **Decoupled** — no algal coupling (D2: the biomass-tagged variant is
  a documented **reserved** hook `attrib_biomass_tag` (default off),
  not implemented this phase: it needs driver-supplied inflow source
  fractions the headless demo cannot meaningfully exercise; mirrors
  D-H24-SCOPE — ship the fully-oracle-grounded subset).
- **Firing order:** inserted just before `Alkalinity` (the H2-3 Toxin
  slot; the carbonate/pH solver stays strictly §5-last). Reads/writes
  only its own state + `water_temperature` ⇒ order-independent.

### 2.2 Biomass floor + rewet seeding (FloatingAlgae + BenthicAlgae)

- **Per-group params** (added to `algae.py` + `balgae.py`
  `GROUP_DEFAULTS`, both **0.0** default): `biomass_floor`
  (mg-Chla/L floating, g-D/m² benthic), `rewet_seed` (same units).
- **Enforcement** (a shared `FloatingAlgae` helper inherited by
  `BenthicAlgae`), AFTER the Forward-Euler + `clip_negative_state`
  and BEFORE the registry persist, so the persisted state already
  carries the floor (spec §2.7 "after the integrator + clip step"):
  - `wet = depth > 1.0e-8` (the v3 dry-cell signal; the
    `_update_low_do_state` `is_dry = depth<=1e-8` precedent).
  - **Floor:** where `wet`, `biomass = max(biomass, biomass_floor)`.
  - **Rewet seed:** on a `dry→wet` transition (`~prev_wet & wet`),
    `biomass = max(biomass, rewet_seed)`. `prev_wet` is a persisted
    per-(cell[,group]) attribute (`self._prev_wet`), the
    `_low_do_clock` persisted-state precedent.
  - **Ledger:** the injected mass `max(0, biomass_after −
    biomass_before)` is summed into `Diagnostics.floor_seed_events`
    (per state) with rate-limited detail in `floor_seed_log` — a
    parallel ledger symmetric to `clip_events`/`clip_log` (back-compat
    `default_factory` fields; existing `Diagnostics()` callers
    unaffected).
- **Bit-identical:** a scalar gate `_floor_seed_any()` (the
  `_n_fix_any`/`_low_do_any` precedent) short-circuits — returns the
  `algae_new` object unchanged — when no group sets floor or seed ⇒
  byte-for-byte the integrated base (and `max(x,0)` is anyway a no-op
  on the already-clipped state).
- **Non-conservative by design (the contract, NOT a defect):** the
  floor/seed inject mass; that is the documented calibration-device
  behaviour (W2 `ALG_MIN` precedent, D1). The S4-5 closed-system
  conservation harness is **not** extended for floor/seed (there is
  no closure to prove); the contract is the **ledger**, asserted by
  the H2-5 unit tests.

## 3. Decision log

| ID | Decision | Status |
|---|---|---|
| D-HAB-ATTRIB (was unforked in spec §4) | generic-tracer family = W2 `GENERIC_CONST` zero/first-order(+Q10) decay + `WATER_AGE` clock; count-gated `(cell, attrib_tracer)` state, default `n_attrib_tracers=0` (bit-identical); the H2-3 Toxin scaffold | resolved (spec §2.6 + H2-0 row; recorded, no fork) |
| **D2 — attribution scope** | passive / first-order / water-age **now** (fully W2-`GENERIC_CONST`/`WATER_AGE`-grounded, decoupled, headless-testable); **biomass-tagged variant reserved** (documented hook `attrib_biomass_tag`, default off) — needs driver inflow fractions, no demo exercise path, no W2 oracle | **LOCKED (Todd, 2026-05-19; mirrors D-H24-SCOPE)** |
| **D1 — biomass-floor oracle** | W2 `ALG_MIN`/`update.F90:99-120` is **NOT in the in-use W2 tree** (verified). Floor = **v3-native non-conservative calibration device**, bit-identical at default 0, ledger-logged; W2 `ALG_MIN` cited as **prior-W2-version precedent**, no this-tree Tier-5 parity for the floor; rewet seed stays v3-native (as specced) | **LOCKED (Todd, 2026-05-19; spec/H2-0 citation correction)** |
| D-HAB-FLOOR-LEDGER | injected floor/seed mass logged to a `Diagnostics` ledger symmetric to the clip ledger; the S4-5 conservation harness is NOT extended (non-conservative by design — the ledger IS the contract) | resolved (spec §2.7 + §3; recorded, no fork) |

## 4. V&V plan

- **Bit-identical default gate** (structural, first): `n_attrib_
  tracers=0` ⇒ no tracer state; `biomass_floor=rewet_seed=0` ⇒
  `_floor_seed_any()` short-circuits ⇒ byte-for-byte the integrated
  base (demo-level + the algae trajectory).
- **Conservative-tracer exact mass conservation (Tier-1):** a
  closed-registry `attrib_decay=cg0=0` tracer — `Σ` invariant to
  machine epsilon over many substeps.
- **First-order vs analytical exponential (the S4-5 MMS pattern):**
  `attrib_decay=k` ⇒ `C(t) = C0·e^{-k t}` (and the Q10 variant
  `k·θ^{T-20}`); `rtol 1e-6` over the integration window.
- **Water-age analytical:** `is_age=1` ⇒ `AGE(t) = AGE0 + t`
  (linear, slope exactly 1/day; the W2 `AGESS=1/DAY` form) `rtol
  1e-12`.
- **W2 `GENERIC_CONST` kinetic-form parity (rtol 1e-12):** one
  substep of the implemented `d/dt` reproduced from the verbatim
  `-CG0DK·Q10^{T-20} − CG1DK·Q10^{T-20}·C` expression.
- **Floor:** biomass never `< biomass_floor` on a wet cell;
  bit-identical at `floor=0`; the injected mass appears in
  `Diagnostics.floor_seed_events`.
- **Rewet:** a `dry→wet` transition reseeds to `≥ rewet_seed`; a
  continuously-wet cell is unaffected; the seeded mass is ledgered;
  a never-rewet wet cell with `floor=0,seed>0` is unchanged.
- Full v3 suite green on the integrated base (expect 755 + the new
  H2-5 tests; the 755 baseline unchanged ⇒ bit-identical confirmed).

One H2-5 commit after the gate (explicit per-commit + per-push
approval; no AI mention).
