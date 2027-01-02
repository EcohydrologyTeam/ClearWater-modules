"""v3 NSM1 floating algae parameter defaults.

Consumed by: ``FloatingAlgae`` Process.

Site-specific calibration (e.g., for a particular river system, lake, or
estuary) belongs in the per-application YAML config, not here.

The values are those of the NSM report (Zhang and Johnson 2016, ERDC/EL
TR-16-1, Table 6), except ``mu_max_20``, ``kdp_20`` and ``krp_20``, whose
sources are given in the comment block below.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # AWd/AWc/AWn/AWp/AWa: raw stoichiometric weights "per stoichiometric
    # unit". Concentration ratios are the *quotients* rda = AWd/AWa,
    # rca = AWc/AWa, rna = AWn/AWa, rpa = AWp/AWa (mg-X per ug-Chla);
    # see ``FloatingAlgae._cache_mortality_rates`` and the v3 nitrogen / carbon /
    # phosphorus consumers. With AWa = 1000 these give rda = 0.1
    # mg-D/ug-Chla, rca = 0.04 mg-C/ug-Chla, rna = 0.0072 mg-N/ug-Chla,
    # rpa = 0.001 mg-P/ug-Chla.
    'AWd': 100.0,                   # mg-D per stoichiometric unit (rda = AWd/AWa = 0.1 mg-D/ug-Chla)
    'AWc': 40.0,                    # mg-C per stoichiometric unit (rca = AWc/AWa = 0.04 mg-C/ug-Chla)
    'AWn': 7.2,                     # mg-N per stoichiometric unit (rna = AWn/AWa = 0.0072 mg-N/ug-Chla)
    'AWp': 1.0,                     # mg-P per stoichiometric unit (rpa = AWp/AWa = 0.001 mg-P/ug-Chla)
    'AWa': 1000.0,                  # ug-Chla per stoichiometric unit (matches benthic BWa; rda/rca/rna/rpa derived above)
    'KL': 10.0,                     # W/m^2 PAR; light limitation half-saturation (NSM report Table 6; QUAL2E Table III-3 range 0.02-0.10 Btu/ft^2/min = 3.8-19 W/m^2)
    'Fr_PAR': 0.47,                 # unitless; PAR fraction of total broadband shortwave. solar_radiation is total shortwave; algal photosynthesis responds to PAR only. v1 PAR=q_solar*Fr_PAR (nsm1/constants.py:350); same value as v3 pathogen Fr_PAR.
    'KsN': 0.04,                    # mg-N/L; nitrogen half-saturation for algal growth
    'KsP': 0.0012,                  # mg-P/L; phosphorus half-saturation for algal growth
    #
    # mu_max_20, kdp_20, krp_20: the values of the NSM report, Fortran and v1
    # (1.0, 0.15 and 0.2 1/d) leave little net growth: 0.65 1/d at 20 C before
    # any limit on light and nutrients, against 1.85 1/d here. Sources:
    #
    #   * QUAL2E: Brown and Barnwell (1987), EPA/600/3-87/007, Table III-3
    #     (p. 54). Growth 1.0-3.0, respiration 0.05-0.5.
    #   * QUAL2K example workbooks v2.07, v2.11b8, v2.12b1 and v3b2, "Rates"
    #     sheet. Growth 2.5, 2.5, 3.8, 2.5; respiration 0.2, 0.1, 0.15, 0.1;
    #     death 0.2, 0, 0.1, 0. QUAL2K has no built-in default rates.
    #   * CE-QUAL-W2 v4.2.2 User Manual, ALGAL RATE card. Growth 2.0,
    #     respiration 0.04, mortality 0.1 (range 0.03-0.3).
    #   * EPA rates manual: Bowie et al. (1985), "Rates, Constants, and
    #     Kinetics Formulations in Surface Water Quality Modeling," 2nd ed.,
    #     EPA/600/3-85/040, Tables 6-5 (growth, p. 291), 6-18 (respiration,
    #     p. 346) and 6-20 (nonpredatory mortality, p. 358).
    #
    # Site-specific calibration values belong in the per-application YAML
    # ``parameters:`` override block, not in these defaults.
    #
    'mu_max_20': 2.0,               # 1/d; max algal growth rate at 20 C (CE-QUAL-W2 default; middle of the QUAL2E range 1.0-3.0)
    'kdp_20': 0.05,                 # 1/d; algal death rate at 20 C (inside Bowie et al. 1985 Table 6-20, 0.003-0.17 for total phytoplankton, and the CE-QUAL-W2 range 0.03-0.3)
    'krp_20': 0.10,                 # 1/d; algal respiration rate at 20 C (QUAL2K workbooks v2.11b8 and v3b2; inside the QUAL2E range 0.05-0.5)
    'mu_max_theta': 1.047,          # unitless; Arrhenius coefficient for growth
    'kdp_theta': 1.047,             # unitless; Arrhenius coefficient for death
    'krp_theta': 1.047,             # unitless; Arrhenius coefficient for respiration
    'vsap': 0.15,                   # m/d; algal settling velocity (NSM report Table 6; QUAL2K workbooks v2.11b8 and v3b2; CE-QUAL-W2 default 0.1)
    'growth_rate_option': 1,        # selector: 1=Multiplicative, 2=Min, 3=Harmonic
    'light_limitation_option': 1,   # selector: 1=Half-Saturation, 2=Smith, 3=Steele
}
