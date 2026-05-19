# H2-4 — Benthic Droop / Variable Internal Quota (P-luxury): Extraction, Cross-check & Decision Log

**Phase:** H2-4 (HAB P-luxury / internal nutrient stores). **Branch:**
`hab/step2` (H2-3 complete, `c0723f8`, full v3 suite 746 green).
**Date:** 2026-05-19. **Parent:** Step-2 spec (`0e3f656`), H2-0
locked decisions (`2a24910`). Documentation only; implementation
follows the locked decisions here.

D-HAB-LUXP (locked H2-0): full Droop cell-quota behind a per-group
`p_luxury_option` (0 off / 1 Droop-P / 2 Droop-P+N). V&V principle
(locked): **no W2 oracle** (W2 algae are fixed-stoichiometry); the
cross-checks are the **QUAL2Kw source** + **WASP** + the **Droop
(1968/1974) / Rhee (1973)** primary literature.

## 1. Cross-check grounding — the benthic-only consensus

Both authoritative cross-checks implement Droop **for benthic algae
only**; suspended phytoplankton is fixed-stoichiometry external Monod
in QUAL2Kw-beta, WASP, CE-QUAL-W2, and NSM1 (the project-memory
"QUAL2K phyto+benthic Droop" claim was corrected against the actual
QUAL2Kw beta source — it has `INb/IPb` but **no** `INp/IPp`).

### 1.1 QUAL2Kw (verbatim source, `/Users/todd/GitHub/ecohydrology/qual2kw-ver6/beta08a07_ivf/f90`)

- **Quota state:** `INb`, `IPb` (`classIntegralData.f90:14,101-102`),
  total intracellular mgN / mgP (areal-integrated). Normalized cell
  quota recomputed each step (`classIntegral.f90:392-393`):
  `NINb = INb/c(i,nv,j)` (mgN/gD), `NIPb = IPb/c(i,nv,j)` (mgP/gD);
  falls back to Redfield `ana/ada`, `apa/ada` when biomass = 0.
- **Growth limitation = classic Droop** (`classIntegral.f90:4011-4070`):
  `FBnb = NINbmin/NINb` (clamped [0,1]); `phint = 1 − FBnb`
  (= `1 − q0_N/q_N`); `phip = 1 − NIPbmin/NIPb`; combined with C
  (always Liebig-min) and with N/P by the user `CNPlim_botalg`
  (Minimum / Multiplicative / Harmonic), then × light × `kgaFT`.
- **Uptake into quota** (`classIntegral.f90:4245-4282`):
  `BotAlgUptakeN = Asb · NLIM · biomass · NINbupmax ·
   (Fi·NH4+NO3)/(ksnF + Fi·NH4+NO3)`, with the internal
  down-regulation `NLIM = KqN/(KqN + (NINb − NINbmin))` clamped [0,1]
  (→1 when starved, →0 when the luxury store is full). P analogous
  with `NIPbupmax`, `kspF`, `KqP`. **No `qmax` parameter — the upper
  bound is implicit in `NLIM`.**
- **Quota dynamics** (`classIntegral.f90:4301-4302`):
  `dINb = BotAlgUptakeN − NINb·BotAlgDeath − NINb·BotAlgExc`
  (and `dIPb` analog). **Growth-dilution is EMERGENT** — no explicit
  `−µ·q` term; `q = Q/B` is recomputed each step as biomass grows.
  Respiration is **not** a quota sink.
- **Mass coupling** (`classIntegral.f90:4521-4522,4556,4610-4612`):
  the water-column debit is the **actual `BotAlgUptake*` flux** (not
  a stoichiometric multiple of growth), split NH4/NO3 by ammonium
  preference, scaled by the WC-uptake fraction. **Death routes the
  internal nutrient to OrgN/OrgP at the current quota** (`:4483,4577`);
  **excretion routes it to inorganic at the current quota** (`:4522,
  4612`). Mass closes by construction.
- Quota numeric defaults are NOT in the `.f90` (read per-reach;
  Redfield fallback `ana=7.2 mgN/mgA`, `apa=1.0 mgP/mgA`,
  `ada=100 mgD/mgA`, `classStoch.f90:361-364`).

### 1.2 WASP (EPA WASP8 Macro/Benthic Algae & Periphyton docs)

Independent corroboration of the **same forms**: periphyton/
macroalgae carry `qN,qP` state (Doc A Table 1 vars 19-20); growth
limitation **Eq. 23** `min[1 − q0N/qN, 1 − q0P/qP]` (Droop 1974);
uptake **Eq. 40** `U_max·[ext/(Ks+ext)]·[Kq/(Kq+(q−q0))]·a`
(Rhee 1973 — identical structure to QUAL2Kw's `NLIM`); internal
balance **Eq. 39** `(F_uptake − F_excretion − F_death)·A`. WASP
phytoplankton is fixed-stoich Monod (Eq. 8-10) — same split.

**Consensus the implementation adopts:** growth limitation
`f = 1 − q0/q`; uptake `ρmax·[ext/(Ks+ext)]·[Kq/(Kq+(q−q0))]·biomass`;
emergent dilution (recompute `q=Q/B`); death→organic, excretion→
inorganic, both at the current quota; respiration not a quota sink;
no `qmax`. Two independent oracles agree on all of this.

## 2. v3 wiring plan (benthic only; gated; bit-identical at default)

- **Per-group benthic internal-quota transported state**, registered
  ONLY when `p_luxury_option > 0` (feature-off-no-new-variable → the
  CH4/HxS/salinity/toxin precedent → default trajectory unchanged →
  bit-identical): `balgae_qp[cell,balgae_group]` (option 1 & 2) and
  `balgae_qn[cell,balgae_group]` (option 2). Units mg-P/g-D, mg-N/g-D
  (≡ QUAL2Kw `NIPb/NINb`); `q = Q/biomass` recomputed each substep,
  Redfield fallback at biomass=0.
- **Growth limitation:** in BenthicAlgae, when `p_luxury_option`
  active, replace the group's external-Monod P (and N for option 2)
  limitation with the Droop `1 − q0/q` (clamped [0,1]); combined with
  the existing limiters by the group's existing combination option
  (the `_fold_extra_limiters`/`growth_rate_option` precedent). Gated
  short-circuit when no benthic group activates → byte-unchanged →
  bit-identical.
- **Uptake → quota + water-column debit (conservation by
  construction, the H2-2 `*_din_growth_rate` precedent):** BenthicAlgae
  computes the Droop uptake flux `U = ρmax·[ext/(Ks+ext)]·
  [Kq/(Kq+(q−q0))]·biomass·Fb/depth` and caches it; the Phosphorus
  (and Nitrogen, option 2) process debits **exactly that cached flux**
  from `tip`/DIN instead of the fixed-stoich `rpb·balgae_growth`, so
  the debit and the quota gain are the same algebraic quantity. Quota
  update: `dQ = U − q·balgae_death − q·balgae_excretion` (QUAL2Kw
  `dINb` verbatim; emergent dilution via `q=Q/B`). Death routes
  `q·balgae_death` to OrgP/OrgN at the current quota; excretion to
  inorganic at the current quota; respiration not a quota sink.
- **Default off:** `p_luxury_option = 0` (default) → benthic keeps the
  existing external-Monod limitation + fixed-stoich `rpb` TIP
  coupling, no quota state → byte-for-byte the integrated base.

## 3. Decision log

| ID | Decision | Status |
|---|---|---|
| D-HAB-LUXP | full Droop behind `p_luxury_option` 0/1 Droop-P/2 Droop-P+N | **LOCKED (H2-0)** |
| **D-H24-SCOPE** | **Droop on BENTHIC algae only** (QUAL2Kw + WASP fully oracle-grounded; floating phyto stays fixed-stoich, the W2/QUAL2Kw-beta/WASP/NSM1 consensus) | **LOCKED (Todd, 2026-05-19)** |
| D-H24-FORM | growth `1 − q0/q`; uptake `ρmax·[ext/(Ks+ext)]·[Kq/(Kq+(q−q0))]·biomass`; emergent dilution (q=Q/B); death→organic & excretion→inorganic at current quota; respiration not a quota sink; no qmax | resolved — QUAL2Kw+WASP cross-check **consensus** (recorded, no fork) |
| D-H24-CONS | mass-conservative: Phosphorus/Nitrogen debit the cached Droop uptake (not rpb·growth); the H2-2 conservation-by-construction pattern; covered by the S4-5 conservation harness (extended for benthic-quota P/N closure) | resolved (recorded, no fork) |
| D-H24-MEM | project-memory "QUAL2K phyto+benthic Droop" corrected vs the actual QUAL2Kw beta source (benthic-only); recorded in `project_qualk-vs-nsm1-algae-findings` | resolved (memory fixed) |

## 4. V&V plan

- **Bit-identical default gate:** `p_luxury_option=0` ⇒ byte-for-byte
  the integrated base (structural gate, first).
- **Tier-5 QUAL2Kw source equation-parity (rtol 1e-12):** the benthic
  Droop growth factor `1 − NINbmin/NINb`, the uptake
  `ρmax·extMonod·KqN/(KqN+(q−q0))`, and `dINb/dIPb =
  U − q·death − q·exc` reproduced from the verbatim QUAL2Kw
  expressions (§1.1 file:line).
- **WASP cross-check:** the same `1−q0/q` (Eq. 23) and
  `[ext/(Ks+ext)]·[Kq/(Kq+(q−q0))]` (Eq. 40) — assert structural
  equivalence.
- **Droop (1968/1974) analytical:** steady-state quota / growth
  relation closed-form check.
- **Tier-1 P/N conservation:** uptake debits `tip`/DIN exactly (the
  cached-flux coupling); the S4-5 conservation harness extended with
  a benthic-quota closed-system P (and N, option 2) case — the H2-2
  flux-closure precedent.
- Full v3 suite green on the integrated base.

One H2-4 commit after the gate (explicit per-commit + per-push
approval; no AI mention).
