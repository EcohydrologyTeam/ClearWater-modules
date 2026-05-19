"""v3 NSM2 methane & sulfide parameter defaults (Step-4 phase S4-4).

Consumed by: the ``MethaneSulfide`` Process (CH4 / HxS kinetics).
Source: NSM2 Fortran ``modMethaneSulfide.f90``, transcribed verbatim
in ``design/nsm2_methane_sulfide_fortran_extraction.md`` (the V&V
baseline). Nothing here is invented.

Inert until ``use_CH4`` / ``use_HxS`` is set (no Process reads these
otherwise) -> bit-identical to 9e3d157 (the S4-2 reserved-hook
discipline).

Units note (D-MS-2): CH4 and HxS are carried in **O2-equivalent**
mg-O2/L (the NSM2 convention; consistent with the v3 CBOD pool).
``rch4``/``rh2s`` benthic-release rates are g-O2/m^2/d
(modMethaneSulfide:17,21).
"""

DEFAULTS: dict[str, float | int | bool] = {
    # --- Methane (use_CH4) -------------------------------------------
    'kch4_20': 0.1,         # 1/d; CH4 oxidation rate at 20 C (modMethaneSulfide:55)
    'kch4_theta': 1.079,    # unitless; Arrhenius coefficient (modMethaneSulfide:55)
    'KsOch4': 1.0,          # mg-O2/L; O2 half-saturation for CH4 oxidation (modMethaneSulfide:59)
    'rch4_20': 0.0,         # g-O2/m^2/d at 20 C; benthic CH4 release. Zero default; use_SedFlux-gated (de-facto gate, rnh4_20/rsi_20 pattern). (modMethaneSulfide:64)
    'rch4_theta': 1.079,    # unitless; Arrhenius coefficient for benthic CH4 release (modMethaneSulfide:64)
    'ch4_gas_factor': 1.188,  # unitless; CH4 gas-transfer factor on the shared ka_tc (CH4-vs-O2 Schmidt scaling baked into the NSM2 constant; modMethaneSulfide:165). Degassing = ka_tc * ch4_gas_factor * CH4 (C_sat == 0, D-MS-3).

    # --- Sulfide (use_HxS) -------------------------------------------
    'khs_20': 25.0,         # 1/d; HS oxidation rate at 20 C (modMethaneSulfide:71)
    'khs_theta': 1.05,      # unitless; Arrhenius coefficient (modMethaneSulfide:71)
    'KsOhs': 0.5,           # mg-O2/L; O2 half-saturation for HS oxidation (modMethaneSulfide:75)
    'rh2s_20': 0.0,         # g-O2/m^2/d at 20 C; benthic H2S release. Zero default; use_SedFlux-gated. (modMethaneSulfide:80)
    'rh2s_theta': 1.079,    # unitless; Arrhenius coefficient for benthic H2S release (modMethaneSulfide:80)
    'h2s_gas_factor': 0.984,  # unitless; H2S gas-transfer factor on the shared ka_tc (modMethaneSulfide:182). Degassing = ka_tc * h2s_gas_factor * HxS * fh2s (C_sat == 0).
}
