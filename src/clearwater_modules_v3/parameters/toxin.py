"""H2-3 cyanotoxin parameters.

Grounded verbatim in CE-QUAL-W2 v2026.02 ``ALGAE_TOXINS``
(``w2modules.F90:553-563``; kinetics ``water-quality.f90:1780-1805``).
The W2 toxin module is tied to the phytoplankton (``ALG``) array, so
this is the **floating-algae** four-toxin model (W2-faithful; benthic-
mat toxin is beyond W2's ALGAE_TOXINS -- a documented future v3
extension, not implemented here).

D-H23-COUNT: ``n_toxins`` gates the feature (0 = off, the default ->
no toxin state registered -> bit-identical, the CH4/HxS/salinity
feature-off-no-new-variable precedent). D-H23-STATE: group-aggregated
intracellular -- the per-group production is summed at production
time, so the transported state is ``toxin_intra[cell,toxin]`` +
``toxin_extra[cell,toxin]`` (one toxin dimension).

Per-toxin coefficients are scalars here (broadcast over the toxin
dimension -- the simple uniform-toxin default); a caller may pass a
length-``n_toxins`` list/array for any of them to parameterize each
toxin independently (W2 ``CTP(t)``/``CTB(t)``/``CTREL(t)``/``CTD(t)``).
"""

DEFAULTS: dict[str, float | int] = {
    # D-H23-COUNT: 0..4; 0 = OFF (default) -> Toxin process not wired,
    # no toxin state -> bit-identical to the integrated base.
    "n_toxins": 0,
    # W2 CTP: fraction of algal biomass that is toxin-producing.
    "toxin_prod_frac": 0.0,
    # W2 CTB: intracellular toxin : biomass (OM dry-weight) ratio
    # (== the reserved per-group ``toxin_yield`` hook, generalized
    # per D-HAB-TOX-RM; the algae-params ``toxin_yield`` slot is now
    # superseded by / owned here, the H2-1 photoinhibit_option
    # precedent).
    "toxin_yield": 0.0,
    # W2 CTREL (1/d): intracellular -> extracellular leakage rate.
    "toxin_release": 0.0,
    # W2 CTD (1/d): extracellular first-order decay rate.
    "toxin_decay": 0.0,
}
