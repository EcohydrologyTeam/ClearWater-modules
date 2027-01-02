"""v3 NSM1 benthic algae parameter defaults.

Consumed by: ``BenthicAlgae`` Process.
The values are those of the NSM report (Zhang and Johnson 2016, ERDC/EL
TR-16-1, Table 6), except:

* ``mub_max_20``, ``krb_20`` and ``kdb_20`` are 1.0, 0.1 and 0.1 1/d. The
  values of the NSM report (growth 0.4, respiration 0.2 and death 0.3, which
  is 0.5 in total losses) gave a net decline even with unlimited light,
  nutrients and space. With the present values the biomass increases at 20 C
  when the product of the light, nutrient and space limits is above 0.2.
  Sources:

  - Growth: EPA rates manual (Bowie et al. 1985, EPA/600/3-85/040, Table 6-5,
    p. 293), benthic algae 0.5-1.5, 1.08 and 1.5. CE-QUAL-W2 uses 2.0 (v4.2.2
    User Manual, EPI RATE card).
  - Respiration: WASP7 (Ambrose, Martin and Wool 2006, EPA 600/R-06/106,
    p. 13 and Table 1) 0.1, range 0.05-0.2; QUAL2K example workbooks v2.07 and
    v2.12b1 ("Rates" sheet) 0.1 and 0.2; CE-QUAL-W2 0.04. Higher values are
    also in use: 0.44 (Bowie et al. 1985, Table 6-18, p. 347), and 1.0 and 0.5
    in the QUAL2K example workbooks v2.11b8 and v3b2.
  - Death: QUAL2K example workbooks v2.07 and v2.12b1 0.1, v2.11b8 0.09 and
    v3b2 0.25; CE-QUAL-W2 0.1; WASP7 0.05, range 0.01-0.5.

  See ``parameter_defaults_corrections.md`` Section 1.18.

* ``BWa`` is ``1000.0`` ug-Chla per stoichiometric unit (v1 ``3500``,
  Fortran ``5000``). With ``BWd = 100`` this gives ``rab = BWa / BWd`` = 10
  mg-Chla/g-DW, the WASP7 ratio (WASP7 Benthic Algae User's Guide Table 1:
  Chla:C = 0.025 mg-Chla/mg-C, DW:C = 2.5 mg-DW/mg-C -> Chla:DW = 0.01 mg/mg).
  It equals the floating-algae ratio ``AWa/AWd = 1000/100``. ``BenthicAlgae``
  uses it for ``balgae_chlorophyll`` (mg-Chla/m^2). See
  ``parameter_defaults_corrections.md`` Section 1.13.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # BWd/BWc/BWn/BWp: raw stoichiometric weights "per stoichiometric
    # unit". Mass-fraction ratios are the *quotients* rdb = BWd/BWd = 1,
    # rcb = BWc/BWd, rnb = BWn/BWd, rpb = BWp/BWd (mg-X per mg-D);
    # see ``BenthicAlgae._compute_balgae_mortality_components_from_death``
    # and the Carbon process. With BWd = 100
    # these give rcb = 0.4 mg-C/mg-D = 40% C, rnb = 0.072 mg-N/mg-D =
    # 7.2% N, rpb = 0.01 mg-P/mg-D = 1% P (typical algal mass fractions).
    'BWd': 100.0,                       # mg-D per stoichiometric unit (denominator for rcb/rnb/rpb; produces 100% dry-weight mass fraction by definition)
    'BWc': 40.0,                        # mg-C per stoichiometric unit (rcb = BWc/BWd = 0.4 mg-C/mg-D)
    'BWn': 7.2,                         # mg-N per stoichiometric unit (rnb = BWn/BWd = 0.072 mg-N/mg-D)
    'BWp': 1.0,                         # mg-P per stoichiometric unit (rpb = BWp/BWd = 0.01 mg-P/mg-D)
    'BWa': 1000.0,                      # ug-Chla per stoichiometric unit; gives rab = BWa/BWd = 10 mg-Chla/g-DW (WASP7 ratio, and NSM1 floating-algae AWa/AWd). v1 uses 3500, Fortran 5000.
    'KLb': 10.0,                        # W/m^2 PAR; benthic light limitation half-saturation (PAR-scale)
    'Fr_PAR': 0.47,                     # unitless; PAR fraction of total broadband shortwave. v1 PAR=q_solar*Fr_PAR; same value as floating-algae and pathogen Fr_PAR.
    'KsNb': 0.25,                       # mg-N/L; nitrogen half-saturation for benthic algae
    'KsPb': 0.125,                      # mg-P/L; phosphorus half-saturation for benthic algae
    'Ksb': 10.0,                        # g-D/m^2; benthic biomass half-saturation (FSb space limitation)
    'mub_max_20': 1.0,                  # 1/d; max benthic algae growth rate at 20 C (Bowie et al. 1985 Table 6-5: 0.5-1.5)
    'krb_20': 0.1,                      # 1/d; benthic algae respiration rate at 20 C (WASP7 0.1; QUAL2K workbooks 0.1-1.0; CE-QUAL-W2 0.04)
    'kdb_20': 0.1,                      # 1/d; benthic algae death rate at 20 C (QUAL2K workbooks 0.09-0.25; CE-QUAL-W2 0.1; WASP7 0.05)
    'mub_max_theta': 1.047,             # unitless; Arrhenius coefficient for growth
    'krb_theta': 1.06,                  # unitless; Arrhenius coefficient for respiration (NSM report Table 6)
    'kdb_theta': 1.047,                 # unitless; Arrhenius coefficient for death
    'b_growth_rate_option': 1,          # selector: 1=Multiplicative, 2=Min
    'b_light_limitation_option': 1,     # selector: 1=Half-Saturation, 2=Smith, 3=Steele
    'Fw': 0.9,                          # unitless; fraction of benthic algae mortality released to the water column (1-Fw goes to bed POM)
    'Fb': 0.9,                          # unitless; fraction of the bottom area available to benthic algae
}
