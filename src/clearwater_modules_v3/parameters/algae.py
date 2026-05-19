"""v3 NSM1 floating algae parameter defaults.

Consumed by: ``FloatingAlgae`` Process.

Defaults are drawn from published literature and from established
multi-site-validated water-quality models. Site-specific calibration
(e.g., for a particular river system, lake, or estuary) belongs in
the per-application YAML config, not here.

Source: v1 ``clearwater_modules/nsm1/constants.py`` ``AlgaeStaticVariables`` /
``DEFAULT_ALGAE``, with ``mu_max_20``, ``kdp_20``, ``krp_20`` updated to
the published consensus midpoint (see comment block below).
"""

GROUP_DEFAULTS: dict[str, float | int | bool] = {
    # AWd/AWc/AWn/AWp/AWa: raw stoichiometric weights "per stoichiometric
    # unit". Concentration ratios are the *quotients* rda = AWd/AWa,
    # rca = AWc/AWa, rna = AWn/AWa, rpa = AWp/AWa (mg-X per ug-Chla);
    # see ``floating_algae.py:459-461`` and the v3 nitrogen / carbon /
    # phosphorus consumers. With AWa = 1000 these give rda = 0.1
    # mg-D/ug-Chla, rca = 0.04 mg-C/ug-Chla, rna = 0.0072 mg-N/ug-Chla,
    # rpa = 0.001 mg-P/ug-Chla.
    'AWd': 100.0,                   # mg-D per stoichiometric unit (rda = AWd/AWa = 0.1 mg-D/ug-Chla)
    'AWc': 40.0,                    # mg-C per stoichiometric unit (rca = AWc/AWa = 0.04 mg-C/ug-Chla)
    'AWn': 7.2,                     # mg-N per stoichiometric unit (rna = AWn/AWa = 0.0072 mg-N/ug-Chla)
    'AWp': 1.0,                     # mg-P per stoichiometric unit (rpa = AWp/AWa = 0.001 mg-P/ug-Chla)
    'AWa': 1000.0,                  # ug-Chla per stoichiometric unit (matches benthic BWa; rda/rca/rna/rpa derived above)
    'KL': 10.0,                     # W/m^2 PAR; light limitation half-saturation (PAR-scale, Bowie/Chapra)
    'Fr_PAR': 0.47,                 # unitless; PAR fraction of total broadband shortwave. NSM1-SCI-A3 (spec B1): solar_radiation is total SW; algal photosynthesis responds to PAR only. Restores v1 PAR=q_solar*Fr_PAR (nsm1/constants.py:350); matches v3 pathogen Fr_PAR=0.47.
    'KsN': 0.04,                    # mg-N/L; nitrogen half-saturation for algal growth
    'KsP': 0.0012,                  # mg-P/L; phosphorus half-saturation for algal growth
    #
    # mu_max_20, kdp_20, krp_20 — moved from v1 NSM1 defaults toward the
    # published literature consensus for mesotrophic-river algal kinetics.
    # The original v1 values (mu=1.0/d, kdp=0.15/d, krp=0.2/d) sit below
    # the typical published range and predict net algal *death* at typical
    # mesotrophic-river conditions (T~17 C, depth~2 m, mid-range light and
    # nutrient limitation give a daily-averaged net rate of ~-0.18/d),
    # which is inconsistent with chlorophyll observations in real
    # mesotrophic systems. The values below are central within published
    # ranges from three independently validated sources:
    #
    #   * Bowie et al. (1985), "Rates, Constants, and Kinetics
    #     Formulations in Surface Water Quality Modeling," 2nd ed.,
    #     EPA/600/3-85/040, Tables 6-1 and 6-13 (compilation of multi-site
    #     literature ranges).
    #   * Chapra, Pelletier, & Tao (2008), QUAL2K User Manual v2.11
    #     (default values used in the U.S. EPA-supported QUAL2K model,
    #     extensively validated across U.S. river systems).
    #   * Cole & Wells, CE-QUAL-W2 v4.5 User Manual (default values used
    #     in the U.S. ACE-supported W2 reservoir/river model).
    #
    # Site-specific calibration values (e.g., from individual case studies
    # like the Willamette mainstem) belong in the per-application YAML
    # ``parameters:`` override block, not in these defaults.
    #
    'mu_max_20': 2.0,               # 1/d; max algal growth rate at 20 C (QUAL2E typical 1.5-3.0; midpoint ~2.0)
    'kdp_20': 0.05,                 # 1/d; algal death rate at 20 C (QUAL2K default; Bowie typical 0.01-0.1)
    'krp_20': 0.10,                 # 1/d; algal respiration rate at 20 C (Bowie typical 0.05-0.10)
    'mu_max_theta': 1.047,          # unitless; Arrhenius coefficient for growth
    'kdp_theta': 1.047,             # unitless; Arrhenius coefficient for death
    'krp_theta': 1.047,             # unitless; Arrhenius coefficient for respiration
    'vsap': 0.15,                   # m/d; algal settling velocity (v1/Bowie consensus; site-specific values via YAML override)
    'growth_rate_option': 1,        # selector: 1=Multiplicative, 2=Min, 3=Harmonic
    'light_limitation_option': 1,   # selector: 1=Half-Saturation, 2=Smith, 3=Steele

    # --- Reserved per-group hooks (Step 2 HAB / Step 4 NSM2) --------------
    # Inert in Step-1 Phase 1: no Process reads these yet, so a default-
    # instantiated run is bit-identical to pre-refactor (plan Section 1.1).
    # Step 2 wires the HAB hooks; Step 4 wires the silica hooks. The slots
    # are reserved now so multi-group configs can be authored without a
    # later YAML migration (multi-group spec Section 3.1, Appendix B).
    'is_n_fixer': False,            # Step 2: cyano N-fixation flag
    'crit_tin': 0.0,                # Step 2: mg-N/L; TIN threshold for N-fixation onset
    'toxin_yield': 0.0,             # Step 2: ug-toxin / ug-Chla; intracellular toxin
    't_opt': 20.0,                  # Step 2: deg C; optimal temperature (bell-curve T-response)
    'kt1': 0.0,                     # Step 2: 1/deg C^2; below-optimum slope
    'kt2': 0.0,                     # Step 2: 1/deg C^2; above-optimum slope
    'photoinhibit_option': 0,       # Step 2: 0=off, 1=Steele-style, 2=Platt-Jassby
    'is_buoyant': False,            # Step 2 (reservoir/3D only): buoyancy/migration flag
    'si_limitation_option': 1,      # Step 4: 1=unlimited (Step 4 enables 2=Monod)
    'KsSi': 0.03,                   # Step 4: mg-Si/L; ignored when si_limitation_option=1
    'AWsi': 0.0,                    # Step 4: mg-Si per stoichiometric unit; ignored when si_limitation_option=1
    'co2_limitation_option': 1,     # S4-3: 1=unlimited (f_CO2=1, bit-identical); 2=Monod f_CO2=[CO2*]/(KsCO2+[CO2*]). Requires use_pH_solver=True (needs [CO2*]).
    'KsCO2': 0.0,                   # S4-3: mg-C/L; CO2 half-saturation for f_CO2. Default 0.0 -> f_CO2=1 even at option=2 (inert until a calibrated value is set). FIXME(s4-3-review): source a literature default before enabling option=2.
}

# Optional per-group display labels (purely cosmetic; no kinetic effect).
GROUP_LABEL_DEFAULTS: dict[int, str] = {
    0: "phytoplankton",            # used when nal=1
}

# Back-compat alias. ``FloatingAlgae`` and the Nitrogen/Carbon/DOX/
# Alkalinity consumers still import ``DEFAULTS``; keep it pointing at the
# per-group template so Step-1 Phase 1 is a pure rename + additive
# reserved slots with zero behavioral change at nal=1.
DEFAULTS = GROUP_DEFAULTS
