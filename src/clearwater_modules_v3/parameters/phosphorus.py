"""v3 NSM1 phosphorus parameter defaults.

Consumed by: ``Phosphorus`` Process.
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``PhosphorusStaticVariables`` /
``DEFAULT_PHOSPHORUS``, plus ``vsop`` and ``vs`` migrated from v1 ``GlobalVars``
since they are phosphorus-specific settling velocities.
Corrections applied: ``vsop=0.1`` (was 999), ``vs=0.1`` (was 999).
See ``parameter_defaults_corrections.md`` Section 1.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'kop_20': 0.1,          # 1/d; OrgP decomposition rate at 20 C
    'rpo4_20': 0.0,         # g-P/m^2/d at 20 C; sediment P release rate. Held at zero by design: v3 Phosphorus.run() gates dip_from_bed by use_TIP only, NOT use_SedFlux, so the zero default is the de facto gate. Phase 9.F.C added a defensive NotImplementedError guard in Phosphorus.__init__ that fires if use_SedFlux=True is passed (sediment-flux feature requires NSM2 path). See corrections doc Section 2.1.
    'kop_theta': 1.047,     # unitless; Arrhenius coefficient for OrgP decay
    'rpo4_theta': 1.074,    # unitless; Arrhenius coefficient for sediment P release
    'kdpo4': 0.0,           # FIXME(phase1-audit): TIP partitioning feature disabled (NSM2 territory). L/kg.
    'vsop': 0.1,            # m/d; OrgP settling velocity (was 999 in v1, see corrections doc Section 1)
    'vs': 0.1,              # m/d; TIP settling velocity (was 999 in v1, see corrections doc Section 1)

    # --- Step-4 NSM2 multi-pool organic phosphorus (RPOP/LPOP/DOP) --------
    # Inert until ``multipool_om=true`` (Phase-1 reserved-hook pattern ->
    # bit-identical to 6c10f36). Verbatim from
    # design/nsm2_multipool_om_fortran_extraction.md (NSM2 Fortran
    # modPhosphorus.f90). P has a single dissolved pool DOP -> no R/L
    # crossover possible, so no D2-style defect for P.
    'multipool_om': False,  # global feature-flag mirror (canonical default in global_parameters.py). Inert at False -> Phosphorus.run() takes the verbatim lumped TIP/OrgP path -> bit-identical to 6c10f36. True -> Phosphorus._run_multipool (RPOP/LPOP/DOP).
    'krpop_20': 0.001,      # 1/d; RPOP hydrolysis -> DOP (modPhosphorus:88)
    'krpop_theta': 1.07,    # modPhosphorus:88
    'klpop_20': 0.1,        # 1/d; LPOP hydrolysis -> DOP (modPhosphorus:92)
    'klpop_theta': 1.07,    # modPhosphorus:92
    'kdop_20': 0.22,        # 1/d; DOP mineralization -> TIP (modPhosphorus:96)
    'kdop_theta': 1.08,     # modPhosphorus:96
    'KsOxmp': 1.0,          # mg-O2/L; DO half-saturation for DOP mineralization (modPhosphorus:114)
    'Frpopp': 0.8,          # phyto-death P -> RPOP fraction (modPhosphorus:106)
    'Flpopp': 0.15,         # phyto-death P -> LPOP fraction (modPhosphorus:110); residual -> DOP
    'Frpopb': 0.8,          # benthic-death P -> RPOP fraction (modBenthicAlgae:193)
    'Flpopb': 0.1,          # benthic-death P -> LPOP fraction (modBenthicAlgae:197); residual -> DOP
    'vsr': 0.01,            # m/d; refractory particulate OM settling (modGlobalParam:79-81)
    'vsl': 0.01,            # m/d; labile particulate OM settling (modGlobalParam:83-85)
}
