"""v3 NSM2 silica parameter defaults (Step-4 phase S4-2).

Consumed by: the ``Silica`` Process (DSi / PBSi kinetics).
Source: NSM2 Fortran ``modSilica.f90`` + ``modGlobalParam.f90``,
transcribed verbatim in ``design/nsm2_silica_fortran_extraction.md``
(the V&V baseline). Nothing here is invented.

Inert until ``use_silica=true`` (no Process reads these otherwise) ->
bit-identical to 6c10f36 (the S4-1 reserved-hook discipline).

Naming note (decision D-Si-2): the per-group **algae** Si-growth
half-saturation is the Step-1 reserved per-group hook ``KsSi`` (=0.03,
in ``parameters/algae.py`` / ``parameters/balgae.py``; ≡ Fortran
``KsSip``). The constant below, ``KsSi_diss``, is the *different*
Fortran ``modGlobalParam KsSi`` used for the **BSi-dissolution** Monod
denominator — kept under a distinct name so the shipped Step-1
reserved-hook contract is not broken.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'kbsi_20': 0.03,        # 1/d; PBSi (BSi) dissolution rate at 20 C (modSilica:50)
    'kbsi_theta': 1.07,     # unitless; Arrhenius coefficient for BSi dissolution (modSilica:50)
    'rsi_20': 0.0,          # g-Si/m^2/d at 20 C; benthic sediment Si release. Zero default; use_SedFlux-gated (de-facto gate, same pattern as rnh4_20/rpo4_20). (modSilica:55)
    'rsi_theta': 1.074,     # unitless; Arrhenius coefficient for benthic Si release (modSilica:55)
    'Fbsi': 0.9,            # unitless; fraction of algal-mortality Si routed to PBSi (1-Fbsi=0.1 -> DSi) (modSilica:60)
    'vbsi': 0.01,           # m/d; PBSi settling velocity (modGlobalParam:95)
    'KsSi_diss': 50000.0,   # mg-Si/L; BSi-dissolution Monod half-saturation BSi/(KsSi_diss+BSi). D-Si-2: this is Fortran modGlobalParam KsSi, NOT the per-group algae-growth KsSi (=KsSip=0.03). (modGlobalParam:99)
    'Sis': 40.0,            # mg-Si/L; saturated silica concentration; the (Sis-DSi) deficit drives reversible BSi<->DSi. (modGlobalParam:103)
}
