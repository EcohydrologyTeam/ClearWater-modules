"""v3 NSM1 carbon parameter defaults.

Consumed by: ``Carbon`` Process (POC, DOC, DIC kinetics).
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``CarbonStaticVariables`` /
``DEFAULT_CARBON``.
Corrections applied: ``f_pocp`` and ``f_pocb`` changed from 0.9 to 0.8. See
``parameter_defaults_corrections.md`` Section 3.9.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'f_pocp': 0.8,          # unitless; fraction of algal death routed to POC (1-f_pocp -> DOC). CE-QUAL-W2 APOM ~0.8; v1 uses 0.9. Shared with FloatingAlgae, which computes the mortality rate that Carbon reads.
    'kdoc_20': 0.01,        # 1/d; DOC decomposition rate at 20 C
    'kdoc_theta': 1.047,    # unitless; Arrhenius coefficient for DOC decay
    'f_pocb': 0.8,          # unitless; fraction of benthic algae death routed to POC (1-f_pocb -> DOC). CE-QUAL-W2 APOM ~0.8; v1 uses 0.9. Shared with BenthicAlgae, which computes the mortality rate that Carbon reads.
    'kpoc_20': 0.005,       # 1/d; POC decomposition rate at 20 C
    'kpoc_theta': 1.047,    # unitless; Arrhenius coefficient for POC decay
    'KsOxmc': 1.0,          # mg-O2/L; oxygen half-saturation for organic-matter mineralization
    'pCO2': 383.0,          # ppm; atmospheric CO2 partial pressure (Fortran modCarbon.f90:94 default; set to the value for the simulated period)
    'FCO2': 0.2,            # unitless; fraction of DIC as aqueous CO2 (Fortran modCarbon.f90:90). Used as a constant only when set by the user or when alkalinity is not in the model; otherwise the fraction is computed from alkalinity and DIC
    'roc': 32.0 / 12.0,     # mg-O2/mg-C; respiration stoichiometry (O2 consumed per C oxidized)
}
