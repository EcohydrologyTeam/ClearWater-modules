"""v3 NSM1 carbon parameter defaults.

Consumed by: ``Carbon`` Process (POC, DOC, DIC kinetics).
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``CarbonStaticVariables`` /
``DEFAULT_CARBON``.
Corrections applied: none.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'f_pocp': 0.8,          # unitless; fraction of algal death routed to POC (1-f_pocp -> DOC). NSM1-SCI-A2 (spec C1): 0.9->0.8 to match the operative FloatingAlgae _FDP_DEFAULTS value (Carbon consumes the FloatingAlgae-cached mortality rate; this carbon-side copy is kept consistent, not an independent knob). CE-QUAL-W2 APOM ~0.8.
    'kdoc_20': 0.01,        # 1/d; DOC decomposition rate at 20 C
    'kdoc_theta': 1.047,    # unitless; Arrhenius coefficient for DOC decay
    'f_pocb': 0.8,          # unitless; fraction of benthic algae death routed to POC (1-f_pocb -> DOC). NSM1-SCI-A2 (spec C1): 0.9->0.8 to match the operative BenthicAlgae _BENTHIC_FDP_DEFAULTS value (Carbon consumes the BenthicAlgae-cached rate; kept consistent). CE-QUAL-W2 APOM ~0.8.
    'kpoc_20': 0.005,       # 1/d; POC decomposition rate at 20 C
    'kpoc_theta': 1.047,    # unitless; Arrhenius coefficient for POC decay
    'KsOxmc': 1.0,          # mg-O2/L; oxygen half-saturation for organic-matter mineralization
    'pCO2': 383.0,          # ppm; atmospheric CO2 partial pressure (~2024 value)
    'FCO2': 0.2,            # unitless; fraction of DIC as aqueous CO2 (placeholder; full carbonate speciation is NSM2 territory)
    'roc': 32.0 / 12.0,     # mg-O2/mg-C; respiration stoichiometry (O2 consumed per C oxidized)

    # --- Step-4 NSM2 multi-pool organic carbon (RPOC/LPOC/RDOC/LDOC) ------
    # Inert until ``multipool_om=true`` (no Process reads these on the
    # legacy lumped path -> bit-identical to 6c10f36; Phase-1 reserved-hook
    # pattern). Values verbatim from
    # design/nsm2_multipool_om_fortran_extraction.md (NSM2 Fortran
    # modCarbon.f90; the sole constant source). KsOxmc (=1.0) and roc above
    # are reused (not duplicated).
    'krpoc_20': 0.0025,     # 1/d; RPOC hydrolysis (modCarbon:110). D2: v3 routes RPOC->RDOC (W2-consistent), NOT ->LDOC (Fortran defect); see extraction §8-D2.
    'krpoc_theta': 1.047,   # modCarbon:110
    'klpoc_20': 0.075,      # 1/d; LPOC hydrolysis -> LDOC (modCarbon:114)
    'klpoc_theta': 1.047,   # modCarbon:114
    'krdoc_20': 0.0025,     # 1/d; RDOC mineralization -> DIC (modCarbon:118)
    'krdoc_theta': 1.047,   # modCarbon:118
    'kldoc_20': 0.05,       # 1/d; LDOC mineralization -> DIC (modCarbon:122)
    'kldoc_theta': 1.047,   # modCarbon:122
    'Frpocp': 0.8,          # phyto-death C -> RPOC fraction (modCarbon:126)
    'Flpocp': 0.1,          # phyto-death C -> LPOC fraction (modCarbon:130)
    'Frdocp': 0.05,         # phyto-death C -> RDOC fraction (modCarbon:134); residual -> LDOC
    'Frpocb': 0.8,          # benthic-death C -> RPOC fraction (modBenthicAlgae:201)
    'Flpocb': 0.1,          # benthic-death C -> LPOC fraction (modBenthicAlgae:205)
    'Frdocb': 0.05,         # benthic-death C -> RDOC fraction (modBenthicAlgae:209); residual -> LDOC
    'vsr': 0.01,            # m/d; refractory particulate OM settling (modGlobalParam:79-81)
    'vsl': 0.01,            # m/d; labile particulate OM settling (modGlobalParam:83-85)
    # D4 RESOLVED: v3 'dic' is mg-C/L (Phase 9.E; corrections §1.11), not the
    # Fortran mol/L -> the multipool DOC->DIC term is RDOC_min + LDOC_min in
    # mg-C/L/d with NO /12000 (like the lumped doc_oxidation). No
    # MG_C_PER_MOL_C parameter (the lumped Henry term keeps its own local).
    'rcndn': 5.0 * 12.0 / 4.0 / 14.0,  # g-C/g-N; LDOC denitrification C:N (modCarbon:343); LDOC_Denit = rcndn * NO3_Denitrification
}
