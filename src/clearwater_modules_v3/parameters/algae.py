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
    'light_limitation_option': 1,   # selector: 1=Half-Saturation, 2=Smith, 3=Steele (W2 ALLIM, photo-inhibiting), 4=Platt-Jassby (H2-1; photo-inhibiting)

    # --- Reserved per-group hooks (Step 2 HAB / Step 4 NSM2) --------------
    # Inert in Step-1 Phase 1: no Process reads these yet, so a default-
    # instantiated run is bit-identical to pre-refactor (plan Section 1.1).
    # Step 2 wires the HAB hooks; Step 4 wires the silica hooks. The slots
    # are reserved now so multi-group configs can be authored without a
    # later YAML migration (multi-group spec Section 3.1, Appendix B).
    'is_n_fixer': False,            # Step 2: cyano N-fixation flag
    'crit_tin': 0.0,                # Step 2: mg-N/L; TIN threshold for N-fixation onset
    # H2-2 D-HAB-NFIX: 0=off (default; bit-identical), 1=W2-faithful
    # uptake-bypass (non-conservative; w2 wq.f90:691-694,1505,1579),
    # 2=mass-conservative (the bypassed-N demand drawn from the NSM1 N2
    # pool). Active for a group/cell when option!=0 & is_n_fixer &
    # TIN<crit_tin.
    'n_fixation_option': 0,         # H2-2: 0=off, 1=W2 bypass, 2=N2-conservative
    # H2-2 D-HAB-LOWDO + D-H22-DO3 (bundled): 0=off (default;
    # bit-identical), 1=W2 low-DO algal response = elevated-mortality
    # continuous-low-DO clock (wq.f90:300-305,701-702) AND the
    # always-on anoxic-respiration DO3 gate (wq.f90:298,700). Params
    # below are W2 ALG_O2LIM / CRIT_T / AM_LOW_DO; consulted only when
    # low_do_option == 1.
    'low_do_option': 0,             # H2-2: 0=off, 1=W2 low-DO response (mortality clock + DO3 resp gate)
    'o2lim': 0.0,                   # H2-2: mg-O2/L; low-DO threshold (W2 ALG_O2LIM)
    'crit_t_low_do': 1.0,           # H2-2: d; continuous-low-DO duration before stress mortality (W2 CRIT_T)
    'am_low_do': 0.0,               # H2-2: 1/d; elevated stress mortality once the clock exceeds crit_t_low_do (W2 AM_LOW_DO)
    'toxin_yield': 0.0,             # Step 2: ug-toxin / ug-Chla; intracellular toxin
    # H2-1 D-HAB-T: 4-coefficient Thornton-Lessem temperature response
    # (W2 w2modules.F90:375-384 / water-quality.f90:241-245). Replaces
    # the Step-1 reserved t_opt/kt1/kt2 3-param hook (locked H2-0).
    # t_response_option: 0 = legacy single-slope arrhenius f_T
    # (DEFAULT; the existing path is byte-unchanged -> bit-identical);
    # 1 = Thornton-Lessem. at1<at2<=at3<at4 (deg C), 0<ak*<1; these are
    # well-defined PLACEHOLDERS so FR/FF is valid when a group enables
    # option 1 -- they MUST be calibrated per group. Only consulted
    # when t_response_option == 1 (short-circuited otherwise).
    't_response_option': 0,         # H2-1: 0=legacy arrhenius f_T (default), 1=Thornton-Lessem
    'at1': 10.0,                    # H2-1: deg C; rising-limb foot temperature (W2 AT1)
    'at2': 20.0,                    # H2-1: deg C; rising-limb near-max onset (W2 AT2)
    'at3': 28.0,                    # H2-1: deg C; falling-limb plateau end (W2 AT3)
    'at4': 35.0,                    # H2-1: deg C; falling-limb foot / lethal (W2 AT4)
    'ak1': 0.1,                     # H2-1: rate fraction at at1 (0,1) (W2 AK1)
    'ak2': 0.99,                    # H2-1: rate fraction at at2 (0,1) (W2 AK2)
    'ak3': 0.99,                    # H2-1: rate fraction at at3 (0,1) (W2 AK3)
    'ak4': 0.1,                     # H2-1: rate fraction at at4 (0,1) (W2 AK4)
    # H2-1 D-H21-PI: Platt-Jassby photo-inhibition is delivered as
    # light_limitation_option=4 (Steele=3 already = W2 ALLIM, so a
    # separate photoinhibit_option=Steele would be redundant). These
    # are the Platt-Jassby coefficients, consulted only when a group
    # sets light_limitation_option == 4.
    'alpha_pi': 0.0,                # H2-1: 1/(W/m^2); Platt-Jassby initial slope (0 -> inert; calibrate before option 4)
    'beta_pi': 0.0,                 # H2-1: 1/(W/m^2); Platt-Jassby photo-inhibition slope (0 -> no inhibition)
    # SUPERSEDED (D-H21-PI, H2-1): the Step-1 reserved
    # photoinhibit_option is retained as an inert no-op slot for
    # config back-compat only. Photo-inhibition is now expressed via
    # light_limitation_option (3=Steele, 4=Platt-Jassby); no Process
    # reads photoinhibit_option.
    'photoinhibit_option': 0,       # SUPERSEDED by light_limitation_option (3/4); inert no-op
    'is_buoyant': False,            # Step 2: enable gate for the surface-light sub-model (Q1 (a))
    # H2-1 D-HAB-BUOY (Q1 (a)): river-admissible buoyant-cyanobacteria
    # surface-light sub-model. When (is_buoyant and
    # surface_light_option==1) the group's light factor is integrated
    # over the top f_surf fraction of the depth only. f_surf=1.0 or
    # option 0 -> identical to the full-depth factor (bit-identical).
    # Vertical migration (Q1 (b)) is excluded (transport).
    'surface_light_option': 0,      # H2-1: 0=off (default, bit-identical), 1=top-f_surf light weighting
    'f_surf': 1.0,                  # H2-1: occupied surface fraction of depth (0,1]; 1.0 = full depth (inert)
    'si_limitation_option': 1,      # Step 4: 1=unlimited (Step 4 enables 2=Monod)
    'KsSi': 0.03,                   # Step 4: mg-Si/L; ignored when si_limitation_option=1
    'AWsi': 0.0,                    # Step 4: mg-Si per stoichiometric unit; ignored when si_limitation_option=1
    'co2_limitation_option': 1,     # S4-3: 1=unlimited (f_CO2=1, bit-identical); 2=Monod f_CO2=[CO2*]/(KsCO2+[CO2*]). Requires use_pH_solver=True (needs [CO2*]).
    'KsCO2': 0.0,                   # S4-3: mg-C/L; CO2 half-saturation for f_CO2. Default 0.0 -> f_CO2=1 even at option=2 (inert until a calibrated value is set). FIXME(s4-3-review): source a literature default before enabling option=2.
    # H2-5 D1 (Todd-locked 2026-05-19): biomass floor + rewet seeding.
    # NON-CONSERVATIVE-BY-DESIGN calibration device (the contract is
    # the diagnostic ledger, NOT closure). v3-native: W2's ALG_MIN is
    # NOT in the in-use W2 tree (verified) -> cited as a prior-W2-
    # version precedent, no this-tree Tier-5 oracle; rewet seed is a
    # v3-native extension (W2 has no dry/rewet reseed). Both 0.0
    # default -> the floor/seed helper short-circuits -> bit-identical.
    'biomass_floor': 0.0,           # H2-5: ug-Chla/L (the algae_floating state units); min wet-cell biomass enforced after the integrator+clip (W2 ALG_MIN precedent). Spec §2.7's "mg-Chla/L" is a unit slip; the param MUST match the state.
    'rewet_seed': 0.0,              # H2-5: ug-Chla/L (algae_floating units); biomass reseeded on a dry->wet transition (v3-native)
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
