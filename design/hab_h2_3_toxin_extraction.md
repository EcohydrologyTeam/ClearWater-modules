# H2-3 — Cyanotoxin Tracer: Extraction, Wiring & Decision Log

**Phase:** H2-3 (HAB toxin tracer). **Branch:** `hab/step2` (H2-2
complete, `5e10979`, full v3 suite 742 green). **Date:** 2026-05-18.
**Parent:** Step-2 spec (`0e3f656`), H2-0 locked decisions (`2a24910`).
Documentation only; implementation follows the locked decisions here.

Scope: intracellular + extracellular cyanotoxin production, mortality
release, and first-order decay. **D-HAB-TOX (locked H2-0): full W2
4-toxin model** (not the spec §4 single-toxin recommendation). Every
mechanism per-group, default-off ⇒ the all-default trajectory is
byte-for-byte the integrated base (the inherited bit-identical
structural gate; toxins add NO state when disabled —
feature-off-no-new-variable, the CH4/HxS/salinity precedent).

---

## 1. W2 source grounding (verbatim, W2_v2026.02)

Module `ALGAE_TOXINS` (`w2modules.F90:553-563`):
```
INTEGER, PARAMETER :: NUMATOXINS = 4
INTEGER :: NATS, NATE                       ! constituent index range
REAL,  ALLOCATABLE :: CTP(:,:), CTB(:,:)    ! (NUMATOXINS, NAL)
REAL  :: CTREL(NUMATOXINS), CTD(NUMATOXINS)
REAL(R8) :: IN_TOXIN(:,:,:), EX_TOXIN(:,:,:), CTESS(:,:,:)
```
Kinetics (`water-quality.f90:1780-1805`):
```
ENTRY INTRACELLULAR_TOXIN(J):
  IN_TOXIN(K,I,J) += CTP(J,JA)*CTB(J,JA)*ALG(K,I,JA)            ! production ∝ biomass
ENTRY EXTRACELLULAR_TOXIN(J):
  CTESS(K,I,J)   += CTP(J,JA)*CTB(J,JA)*AMR(K,I,JA)*ALG(K,I,JA) ! release on mortality
  CTESS(K,I,J)   += CTREL(J)*IN_TOXIN(K,I,J) - CTD(J)*EX_TOXIN(K,I,J)  ! leak in - decay out
```
Per-(toxin `J`, algal group `JA`): `CTP` = fraction of group `JA`
biomass that is toxin-producing; `CTB` = intracellular toxin : OM
dry-weight ratio (≡ the v3 reserved per-group `toxin_yield`);
`CTREL` = per-toxin cell-leakage rate (1/d); `CTD` = per-toxin
extracellular first-order decay (1/d). `ATOX='ON'/'OFF'` master gate;
toxins are full transported constituents (`NATS..NATE`).

**Mass balance:** intracellular gains production; on mortality the
produced toxin moves to extracellular (`+CTP*CTB*AMR*ALG`);
extracellular additionally gains leakage from the intracellular pool
(`+CTREL*IN_TOXIN`) and loses first-order decay (`-CTD*EX_TOXIN`).
Closed except the deliberate `-CTD*EX_TOXIN` decay sink (toxin is a
non-conserved tracer by design — its Tier-1 invariant is
"production = Δintra + Δextra + cumulative decay").

---

## 2. v3 wiring plan (gated; bit-identical at default)

- **Hook re-map (mirrors D-HAB-T):** the reserved per-group scalar
  `toxin_yield` (≡ W2 `CTB`) generalizes to per-(toxin,group); add
  per-(toxin,group) `toxin_prod_frac` (≡ `CTP`) and per-toxin
  `toxin_release` (≡ `CTREL`, 1/d) and `toxin_decay` (≡ `CTD`, 1/d).
- **New transported state, registered ONLY when toxins are enabled**
  (feature-off-no-new-variable; the salinity/CH4/HxS precedent →
  default trajectory unchanged → bit-identical): `toxin_extra[toxin]`
  (dissolved, cell[,toxin]); intracellular per the §3 decision.
- **Kinetics, verbatim W2:** a `Toxin` process (or an algae-process
  cache + a transport-tracer process, per §3) computes, for each
  enabled toxin `t` and producing group `g`:
  `d(intra) = CTP*CTB*biomass_g − (release on death) − CTREL*intra`;
  `d(extra) = Σ_g[CTP*CTB*death_rate_g*biomass_g] + CTREL*Σ_g intra
   − CTD*extra`. `death_rate_g` reads the existing per-group
  `algal_death_rate`/`balgae_death_rate` caches (already carry the
  H2-1 double-limb + H2-2 low-DO `am_low_do`). Forward Euler +
  clip-negative, the standard v3 integrator contract.
- **Default-off:** no toxin declared (count 0) and/or `toxin_yield=0`
  ⇒ no toxin state registered, no process fires ⇒ byte-for-byte the
  integrated base.

---

## 3. Decision log

| ID | Decision | Status |
|---|---|---|
| D-HAB-TOX | full W2 4-toxin (intra + extra, per-(toxin,group) production, mortality release, decay) | **LOCKED (H2-0)** |
| D-HAB-TOX-RM | reserved scalar `toxin_yield` generalizes to per-(toxin,group) CTB + add CTP/CTREL/CTD (the D-HAB-T re-map precedent) | resolved (schema evolution; recorded, no action) |
| **D-H23-STATE** | intracellular-toxin state structure given v3 multi-group algae | **OPEN — surface to author** |
| **D-H23-COUNT** | toxin count: configurable (default 0 = off) vs hard-coded 4 | **OPEN — surface to author** |

**D-H23-STATE options:** (A) **W2-faithful full** — transported
`toxin_intra[cell,toxin,group]` + `toxin_extra[cell,toxin]` (two new
dims; max generality/fidelity; heaviest state & transport surface).
(B) **Group-aggregated intracellular** — `toxin_intra[cell,toxin]`
(sum the per-group production `Σ_g CTP_tg·CTB_tg·biomass_g` at
production time) + `toxin_extra[cell,toxin]`. One new dim; loses
per-(toxin,group) intracellular resolution, but the only place the
group split matters is the production source (captured exactly by the
sum) and the mortality release (also a Σ_g) → **physically
equivalent for the water-column toxin budget**; far simpler transport.
(C) Intracellular not transported (carried as an algae-process cache,
advects implicitly with biomass) + transported `toxin_extra[cell,
toxin]`. **Recommendation: (B)** — exact for the water-column toxin
mass balance, one extra dim, consistent with how v3 already collapses
per-group algal contributions for downstream consumers.

**D-H23-COUNT options:** (1) **Configurable `n_toxins` (0…4, default
0 = off)** — no toxin state when 0 (feature-off-no-new-variable →
bit-identical), 1–4 enabled as needed. (2) Hard-coded 4 always —
registers 4 toxin states even when inert (relies on `toxin_yield=0`
for inertness; adds variables to every run, against the
feature-off-no-new-variable discipline). **Recommendation: (1)** —
preserves the bit-identical default contract the way every prior HAB
mechanism does; "full 4-toxin" = the *capability* (n_toxins up to 4),
not 4 always-registered states.

---

## 4. V&V plan

- **Bit-identical default gate:** toxins off (n_toxins=0 /
  toxin_yield=0) ⇒ byte-for-byte the integrated base (structural
  gate, first).
- **Tier-5 W2 equation-parity (rtol 1e-12):** the
  intracellular/extracellular one-substep deltas vs the verbatim W2
  `INTRACELLULAR_TOXIN` / `EXTRACELLULAR_TOXIN` expressions
  (`water-quality.f90:1780-1805`), per-(toxin,group) production +
  mortality release + `CTREL`/`CTD` leak/decay.
- **Tier-1 toxin mass balance:** closed system (decay off) ⇒
  cumulative production == Δ(intra)+Δ(extra) to rtol 1e-9; with decay
  on, the budget closes once the cumulative `CTD·extra` decay sink is
  added (the documented non-conserved-tracer contract).
- Full v3 suite green on the integrated base.

One H2-3 commit after the gate (explicit per-commit + per-push
approval; no AI mention).
