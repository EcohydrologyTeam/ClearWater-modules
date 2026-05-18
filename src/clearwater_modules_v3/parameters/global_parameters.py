"""v3 NSM1 global feature-flag parameter defaults.

Consumed by: most NSM1 Process classes (each consults the relevant ``use_*``
flag to gate constituent-specific kinetics).
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``GlobalParameters`` /
``DEFAULT_GLOBALPARAMETERS``, plus ``pressure_mb`` migrated from v1
``GlobalVars`` since it is a model-level environmental scalar consumed by
DOX (O2sat) and N2 (N2sat) processes.
Corrections applied: ``pressure_mb=1013.25`` (was 2026.5).
See ``parameter_defaults_corrections.md`` Section 1.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'use_NH4': True,            # bool; enable NH4 (ammonium) state variable
    'use_NO3': True,            # bool; enable NO3 (nitrate) state variable
    'use_OrgN': True,           # bool; enable organic-N state variable
    'use_OrgP': True,           # bool; enable organic-P state variable
    'use_TIP': True,            # bool; enable total inorganic phosphorus state variable
    'use_SedFlux': False,       # bool; enable sediment flux features (rnh4_20, vno3_20, rpo4_20 are zero unless overridden)
    'use_POC': True,            # bool; enable particulate organic carbon
    'use_DOC': True,            # bool; enable dissolved organic carbon
    'use_DOX': True,            # bool; enable dissolved oxygen
    'use_DIC': True,            # bool; enable dissolved inorganic carbon
    'use_Algae': True,          # bool; enable floating algae
    'use_Balgae': True,         # bool; enable benthic algae
    'use_N2': True,             # bool; enable dissolved nitrogen gas
    'use_Pathogen': True,       # bool; enable pathogen tracer
    'use_Alk': True,            # bool; enable alkalinity
    'use_POM': True,            # bool; enable particulate organic matter
    'nal': 1,                   # int; number of floating-algae functional groups (Step-1 multi-group). 1 = legacy single-group, bit-identical. Read at scaffold time; inert until Phase 2.
    'nalb': 1,                  # int; number of benthic-algae functional groups (Step-1 multi-group). 1 = legacy single-group, bit-identical. Read at scaffold time; inert until Phase 2.
    'multipool_om': False,      # bool; Step-4 NSM2 multi-pool organic matter. False = legacy lumped OrgN/OrgP/POC/DOC (verbatim path, bit-identical to 6c10f36); True = seven-pool RPON/LPON/DON, RPOP/LPOP/DOP, RPOC/LPOC/RDOC/LDOC. Read at scaffold time; inert until the S4-1 seven-pool path lands.
    'use_silica': False,        # bool; Step-4 NSM2 silica cycle (S4-2). False = no Silica process, no DSi/PBSi state, FSi=1 at the default per-group si_limitation_option=1 -> algal growth byte-unchanged, bit-identical to 6c10f36. True = Silica process (DSi/PBSi) + per-group FSi growth limitation for groups with si_limitation_option=2.
    'use_CH4': False,           # bool; Step-4 NSM2 methane (S4-4). False = no Methane/Sulfide CH4 path, no CH4 state -> bit-identical to 9e3d157. True = CH4 (O2-equivalent) oxidation (DO-Monod, O2 sink -> DOX, C -> DIC), parameterized sediment release, degassing. Independent of use_HxS (NSM2-faithful separate flags, D-MS-4).
    'use_HxS': False,           # bool; Step-4 NSM2 sulfide (S4-4). False = no HxS state -> bit-identical to 9e3d157. True = HxS (total reduced sulfide, O2-equivalent) with pH-dependent fh2s split: (1-fh2s) HS- oxidizes (O2 sink -> DOX), fh2s H2S degasses; H2S=fh2s*HxS diagnostic; parameterized sediment release. Independent of use_CH4.
    'use_pH_solver': False,     # bool; Step-4 NSM2 carbonate equilibrium solver (S4-3). False = no pH/[CO2*]/speciation solver, Carbon keeps the FCO2 placeholder, f_CO2=1 -> non-alkalinity state bit-identical to 6c10f36 (the `alkalinity` trajectory still changes unconditionally from SCI-A1, see D-A-1). True = pH/[CO2*]/[HCO3-]/[CO3 2-]/pCO2/f_NH3 diagnostics, salinity-aware apparent constants K1/K2/Kw(T,I), Carbon CO2-reaeration via real alpha0, and per-group f_CO2 growth limitation for groups with co2_limitation_option=2.
    'pressure_mb': 1013.25,     # hPa; standard sea-level pressure (was 2026.5 in v1, see corrections doc Section 1)
}
