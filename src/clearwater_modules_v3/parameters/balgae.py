"""v3 NSM1 benthic algae parameter defaults.

Consumed by: ``BenthicAlgae`` Process.
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``BalgaeStaticVariables`` /
``DEFAULT_BALGAE``.

Corrections applied:

* ``BWa`` corrected from ``3500.0`` to ``1000.0`` ug-Chla per stoichiometric
  unit (Phase 9.E follow-up). Pre-9.E v3 inherited v1's ``3500`` (Fortran
  uses ``5000``); the derived ``rab = BWa / BWd`` Chla:DW ratio for v1/v3
  was 35 mg-Chla/g-DW (3.5x WASP7 canonical) and Fortran's was 50 mg/g
  (5x WASP7). Phase 9.E harmonized v3 to WASP7's documented canonical
  benthic Chla:DW = 10 mg-Chla/g-DW (computed from WASP7 Benthic Algae
  User's Guide Table 1: Chla:C = 0.025 mg-Chla/mg-C, DW:C = 2.5 mg-DW/mg-C
  -> Chla:DW = 0.01 mg/mg = 10 mg/g). With ``BWd = 100``, this requires
  ``BWa = 1000``, giving ``rab = 10`` mg-Chla/g-DW. The corrected value
  also matches NSM1's own floating-algae ratio (``AWa/AWd = 1000/100 =
  10``), bringing benthic and floating algae onto the same Chla:DW
  basis -- consistent with the WASP7 convention where benthic and
  floating algae share the same stoichiometry. See
  ``parameter_defaults_corrections.md`` Section 1.13.
"""

GROUP_DEFAULTS: dict[str, float | int | bool] = {
    # BWd/BWc/BWn/BWp: raw stoichiometric weights "per stoichiometric
    # unit". Mass-fraction ratios are the *quotients* rdb = BWd/BWd = 1,
    # rcb = BWc/BWd, rnb = BWn/BWd, rpb = BWp/BWd (mg-X per mg-D);
    # see ``benthic_algae.py:336`` and ``carbon.py:403``. With BWd = 100
    # these give rcb = 0.4 mg-C/mg-D = 40% C, rnb = 0.072 mg-N/mg-D =
    # 7.2% N, rpb = 0.01 mg-P/mg-D = 1% P (typical algal mass fractions).
    'BWd': 100.0,                       # mg-D per stoichiometric unit (denominator for rcb/rnb/rpb; produces 100% dry-weight mass fraction by definition)
    'BWc': 40.0,                        # mg-C per stoichiometric unit (rcb = BWc/BWd = 0.4 mg-C/mg-D)
    'BWn': 7.2,                         # mg-N per stoichiometric unit (rnb = BWn/BWd = 0.072 mg-N/mg-D)
    'BWp': 1.0,                         # mg-P per stoichiometric unit (rpb = BWp/BWd = 0.01 mg-P/mg-D)
    'BWa': 1000.0,                      # ug-Chla per stoichiometric unit; gives rab = BWa/BWd = 10 mg-Chla/g-DW (matches WASP7 canonical and NSM1 floating-algae AWa/AWd; was 3500 in v1/v3 pre-Phase-9.E and 5000 in Fortran, both above canonical)
    'KLb': 10.0,                        # W/m^2 PAR; benthic light limitation half-saturation (PAR-scale)
    'Fr_PAR': 0.47,                     # unitless; PAR fraction of total broadband shortwave. NSM1-SCI-A3 (spec B1): restores v1 PAR=q_solar*Fr_PAR for benthic algae; matches floating-algae + pathogen Fr_PAR=0.47.
    'KsNb': 0.25,                       # mg-N/L; nitrogen half-saturation for benthic algae
    'KsPb': 0.125,                      # mg-P/L; phosphorus half-saturation for benthic algae
    'Ksb': 10.0,                        # g-D/m^2; benthic biomass half-saturation (FSb space limitation)
    'mub_max_20': 0.4,                  # 1/d; max benthic algae growth rate at 20 C
    'krb_20': 0.2,                      # 1/d; benthic algae respiration rate at 20 C
    'kdb_20': 0.3,                      # 1/d; benthic algae death rate at 20 C
    'mub_max_theta': 1.047,             # unitless; Arrhenius coefficient for growth
    'krb_theta': 1.06,                  # unitless; Arrhenius coefficient for respiration (note: 1.06 differs from typical 1.047)
    'kdb_theta': 1.047,                 # unitless; Arrhenius coefficient for death
    'b_growth_rate_option': 1,          # selector: 1=Multiplicative, 2=Min, 3=Harmonic
    'b_light_limitation_option': 1,     # selector: 1=Half-Saturation, 2=Smith, 3=Steele (W2 ALLIM, photo-inhibiting), 4=Platt-Jassby (H2-1; photo-inhibiting)
    'Fw': 0.9,                          # unitless; fraction of benthic photosynthesis released as CO2 (1-Fw routed to DOC)
    'Fb': 0.9,                          # unitless; fraction of benthic biomass released in death (1-Fb routed to DOC)

    # --- Reserved per-group hooks (Step 2 HAB / Step 4 NSM2) --------------
    # Inert in Step-1 Phase 1 (no Process reads these yet -> bit-identical
    # at nalb=1, plan Section 1.1). Benthic mats map to functional types:
    # diatom biofilm (Si-limited, Step 4), green mats, cyano mats
    # (N-fixing, Step 2). ``is_buoyant`` is intentionally omitted -- benthic
    # algae are attached. Multi-group spec Section 3.4 / Appendix B.
    'is_n_fixer': False,                # Step 2: cyano-mat N-fixation flag
    'crit_tin': 0.0,                    # Step 2: mg-N/L; TIN threshold for N-fixation onset
    # H2-2 D-HAB-NFIX (cyano-mat N-fixation): 0=off (default,
    # bit-identical), 1=W2 uptake-bypass (non-conservative),
    # 2=mass-conservative via the NSM1 N2 pool. Active when
    # option!=0 & is_n_fixer & TIN<crit_tin.
    'n_fixation_option': 0,             # H2-2: 0=off, 1=W2 bypass, 2=N2-conservative
    # H2-2 D-HAB-LOWDO + D-H22-DO3 (bundled): 0=off (default,
    # bit-identical), 1=W2 low-DO response (elevated-mortality clock +
    # anoxic-respiration DO3 gate). Params = W2 ALG_O2LIM/CRIT_T/
    # AM_LOW_DO; consulted only when low_do_option == 1.
    'low_do_option': 0,                 # H2-2: 0=off, 1=W2 low-DO response
    'o2lim': 0.0,                       # H2-2: mg-O2/L; low-DO threshold (W2 ALG_O2LIM)
    'crit_t_low_do': 1.0,               # H2-2: d; continuous-low-DO duration before stress mortality (W2 CRIT_T)
    'am_low_do': 0.0,                   # H2-2: 1/d; elevated stress mortality (W2 AM_LOW_DO)
    # H2-4 D-HAB-LUXP / D-H24-SCOPE: Droop variable-internal-quota
    # (luxury uptake) -- BENTHIC ALGAE ONLY (QUAL2Kw beta + WASP both
    # Droop benthic-only; suspended phyto stays fixed-stoich -- the
    # W2/QUAL2Kw/WASP/NSM1 consensus). Forms = QUAL2Kw+WASP consensus
    # (D-H24-FORM): growth limit 1-q0/q; uptake rho_max*[ext/(Ks+ext)]*
    # [Kq/(Kq+(q-q0))]; emergent dilution (q=Q/biomass recomputed);
    # death->organic & excretion->inorganic at the current quota;
    # respiration NOT a quota sink; no qmax. p_luxury_option: 0=off
    # (DEFAULT -> external-Monod path unchanged, no quota state ->
    # bit-identical), 1=Droop-P, 2=Droop-P + Droop-N. q0/Kq/Ks are
    # well-defined PLACEHOLDERS (calibrate per benthic group; consulted
    # only when p_luxury_option != 0).
    'p_luxury_option': 0,               # H2-4: 0=off, 1=Droop-P, 2=Droop-P+N
    'q0_p': 0.5,                        # H2-4: mg-P/g-D subsistence min P quota (QUAL2Kw NIPbmin)
    'q0_n': 4.0,                        # H2-4: mg-N/g-D subsistence min N quota (QUAL2Kw NINbmin; option 2)
    'qup_max_p': 1.0,                   # H2-4: mg-P/g-D/d max P uptake rate (QUAL2Kw NIPbupmax; rho_max)
    'qup_max_n': 8.0,                   # H2-4: mg-N/g-D/d max N uptake rate (QUAL2Kw NINbupmax; rho_max)
    'kq_p': 0.5,                        # H2-4: mg-P/g-D internal-P half-sat down-regulation (QUAL2Kw KqP)
    'kq_n': 4.0,                        # H2-4: mg-N/g-D internal-N half-sat (QUAL2Kw KqN; option 2)
    'ks_p_droop': 0.025,               # H2-4: mg-P/L external SRP half-sat for the Droop uptake Monod (QUAL2Kw kspF)
    'ks_n_droop': 0.015,               # H2-4: mg-N/L external DIN half-sat for the Droop uptake Monod (QUAL2Kw ksnF; option 2)
    'toxin_yield': 0.0,                 # Step 2: ug-toxin / ug-Chla
    # H2-1 D-HAB-T: 4-coefficient Thornton-Lessem temperature response
    # (W2 w2modules.F90:375-384). Replaces the Step-1 reserved
    # t_opt/kt1/kt2 (locked H2-0). t_response_option: 0 = legacy
    # arrhenius f_T (DEFAULT; existing path byte-unchanged ->
    # bit-identical), 1 = Thornton-Lessem. at1<at2<=at3<at4 (deg C),
    # 0<ak*<1 are valid PLACEHOLDERS (calibrate per benthic group);
    # consulted only when t_response_option == 1.
    't_response_option': 0,             # H2-1: 0=legacy arrhenius f_T (default), 1=Thornton-Lessem
    'at1': 10.0,                        # H2-1: deg C; rising-limb foot (W2 AT1)
    'at2': 20.0,                        # H2-1: deg C; rising-limb near-max (W2 AT2)
    'at3': 28.0,                        # H2-1: deg C; falling-limb plateau end (W2 AT3)
    'at4': 35.0,                        # H2-1: deg C; falling-limb foot/lethal (W2 AT4)
    'ak1': 0.1,                         # H2-1: rate fraction at at1 (0,1) (W2 AK1)
    'ak2': 0.99,                        # H2-1: rate fraction at at2 (0,1) (W2 AK2)
    'ak3': 0.99,                        # H2-1: rate fraction at at3 (0,1) (W2 AK3)
    'ak4': 0.1,                         # H2-1: rate fraction at at4 (0,1) (W2 AK4)
    # H2-1 D-H21-PI: Platt-Jassby is b_light_limitation_option=4
    # (Steele=3 already = W2 ALLIM). Coefficients consulted only when
    # b_light_limitation_option == 4.
    'alpha_pi': 0.0,                    # H2-1: 1/(W/m^2); Platt-Jassby initial slope (0 -> inert)
    'beta_pi': 0.0,                     # H2-1: 1/(W/m^2); Platt-Jassby photo-inhibition slope (0 -> no inhibition)
    # SUPERSEDED (D-H21-PI, H2-1): retained inert no-op for config
    # back-compat; photo-inhibition is via b_light_limitation_option
    # (3=Steele, 4=Platt-Jassby); no Process reads photoinhibit_option.
    'photoinhibit_option': 0,           # SUPERSEDED by b_light_limitation_option (3/4); inert no-op
    'si_limitation_option': 1,          # Step 4: 1=unlimited (Step 4 enables 2=Monod)
    'KsSi': 0.03,                       # Step 4: mg-Si/L; ignored when si_limitation_option=1
    'BWsi': 0.0,                        # Step 4: mg-Si per stoichiometric unit; ignored when si_limitation_option=1
    'co2_limitation_option': 1,         # S4-3: 1=unlimited (f_CO2=1, bit-identical); 2=Monod f_CO2=[CO2*]/(KsCO2+[CO2*]). Requires use_pH_solver=True.
    'KsCO2': 0.0,                       # S4-3: mg-C/L; CO2 half-saturation for f_CO2. Default 0.0 -> f_CO2=1 even at option=2 (inert until calibrated). FIXME(s4-3-review): source a literature default before enabling option=2.
    # H2-5 D1 (Todd-locked 2026-05-19): benthic biomass floor + rewet
    # seeding. NON-CONSERVATIVE-BY-DESIGN calibration device (the
    # contract is the diagnostic ledger, NOT closure). v3-native:
    # W2's ALG_MIN is NOT in the in-use W2 tree (verified) -> a
    # prior-W2-version precedent, no this-tree Tier-5 oracle; rewet
    # seed is v3-native. Both 0.0 default -> the floor/seed helper
    # short-circuits -> bit-identical.
    'biomass_floor': 0.0,               # H2-5: g-D/m^2; min wet-cell benthic biomass enforced after the integrator+clip (W2 ALG_MIN precedent)
    'rewet_seed': 0.0,                  # H2-5: g-D/m^2; benthic biomass reseeded on a dry->wet transition (v3-native)
}

# Optional per-group display labels (purely cosmetic; no kinetic effect).
GROUP_LABEL_DEFAULTS: dict[int, str] = {
    0: "epiphyton",                     # used when nalb=1
}

# Back-compat alias. ``BenthicAlgae`` and consumers still import
# ``DEFAULTS``; keep it pointing at the per-group template so Step-1
# Phase 1 is a pure rename + additive reserved slots with zero behavioral
# change at nalb=1.
DEFAULTS = GROUP_DEFAULTS
