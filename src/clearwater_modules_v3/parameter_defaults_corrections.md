# v3 NSM1 parameter defaults and differences from v1 and Fortran

This document lists the default values in `parameters/` that differ from v1 (`src/clearwater_modules/nsm1/constants.py`) or from the Fortran NSM1, with their sources, and the places where the v3 calculations differ from either one. Comments in the code refer to the section numbers. Fortran line numbers refer to the NSM1 source in HEC-RAS-WQ (`RAS-1D-WQ/Kinetics Libraries/NSMI/Source Files`).

## Defaults that are zero

With these defaults the process term is zero. Set a nonzero value to use it.

| Default | Term that is zero | Section |
|---|---|---|
| `kdpo4` (phosphorus) | Partitioning of TIP to solids, and settling of particulate P (`fdp = 1`) | 2.2 |
| `ksbod_20` (CBOD) | CBOD settling | 2.3 |
| `rpo4_20` (phosphorus) | Release of inorganic P from the bed | 2.1 |
| `rnh4_20` (nitrogen) | Release of NH4 from the bed | 2.1 |
| `vno3_20` (nitrogen) | Denitrification of NO3 in the bed | 2.1 |

## Section 1: Default values that differ

In v1, 999 marks a value that the user must set.

| Section | Parameter | Units | v1 | Fortran | v3 |
|---|---|---|---|---|---|
| 1.1 | `vsop` | m/d | 999 | 0.01 | 0.1 |
| 1.2 | `vs` | m/d | 999 | 0.1 | 0.1 |
| 1.3 | `SOD_20` | g-O2/m2/d | 999 | 0.2 | 1.0 |
| 1.4 | `SOD_theta` | unitless | 999 | 1.06 | 1.060 |
| 1.5 | `kaw_20_user` | m/d | 999 | 0.0 | 0.0 |
| 1.6 | `kah_20_user` | 1/d | 999 | 1.0 | 0.0 |
| 1.6 | `hydraulic_reaeration_option` | selector | 1 | 1 | 10 |
| 1.7 | `pressure_mb` | hPa | 2026.5 | uses atm | 1013.25 |
| 1.8 | `vson_20` | m/d | 0.01 | 0.01 | 0.01 |
| 1.9 | `lambdam` | L/(mg*m) | 0.0174 | 0.174 | 0.174 |
| 1.10 | `kon_theta` | unitless | 1.074 | 1.047 | 1.047 |
| 1.10 | `rnh4_theta` | unitless | 1.047 | 1.074 | 1.074 |
| 1.10 | `kdnit_theta` | unitless | 1.08 | 1.045 | 1.045 |
| 1.10 | `vno3_theta` | unitless | 1.045 | 1.08 | 1.08 |
| 1.13 | `BWa` | ug-Chla per stoichiometric unit | 3500 | 5000 | 1000 |
| 1.14 | `vb` | m/d | 0.01 | 6.85e-6 (0.0025 m/yr) | 6.85e-6 |
| 1.15 | `apx` | (W/m2)^-1 d^-1 | 1.0 | 1.0 | 0.086 |
| 1.16 | `vx` | m/d | 1.0 | 1.0 | 1.0 |
| 1.17 | `mu_max_20` | 1/d | 1.0 | 1.0 | 2.0 |
| 1.17 | `kdp_20` | 1/d | 0.15 | 0.15 | 0.05 |
| 1.17 | `krp_20` | 1/d | 0.2 | 0.2 | 0.10 |
| 1.18 | `mub_max_20` | 1/d | 0.4 | 0.4 | 1.0 |
| 1.18 | `krb_20` | 1/d | 0.2 | 0.2 | 0.1 |
| 1.18 | `kdb_20` | 1/d | 0.3 | 0.3 | 0.1 |
| 1.19 | `lambda0` | 1/m | 0.02 | 0.02 | 0.2 |
| 1.21 | `kdnit_20` | 1/d | 0.002 | 0.002 | 0.05 |
| 2.3 | `ksbod_theta` | unitless | 1.047 | 1.024 | 1.024 |
| 3.9 | `f_pocp`, `f_pocb` | unitless | 0.9 | 0.9 | 0.8 |
| 3.16 | `r_alkden` | eq/mg-N | 4/14/1000 | 4/14/1000 | 1/14/1000 |

### 1.1 `vsop`: settling velocity of organic P

Fortran: `modGlobalParam.f90:98`, and the NSM report (ERDC/EL TR-16-1, Table 6), 0.01 m/d. v3 uses 0.1 m/d, the default settling velocity of particulate organic matter in CE-QUAL-W2 (POMS, v4.2.2 manual, POM card). Published values for organic P run from 0.001 to 2 m/d in the QUAL2K example workbooks, and the NSM report lists ranges of 0 to 2.0 and 0 to 0.1. Use a lower value where most organic P is dissolved.


### 1.2 `vs`: settling velocity of particulate inorganic P

Fortran: `modGlobalParam.f90:87`. The NSM report gives 0.1 m/d for the settling velocity of solids (Table 6).


### 1.3 `SOD_20`: sediment oxygen demand at 20 C

Fortran: `modGlobalParam.f90:122`. Values for moderate organic loading are 0.5 to 3.0 g-O2/m2/d (Chapra 1997, Table 25.2). v3 uses 1.0; the Fortran 0.2 is near the low end. SOD depends strongly on the site, so use measured values where they exist.

### 1.4 `SOD_theta`: temperature coefficient for SOD

Fortran: `modGlobalParam.f90:122`. Chapra (1997) recommends 1.060.

### 1.5 `kaw_20_user`: user value of wind reaeration at 20 C

Fortran: `modGlobalParam.f90:117`. Used only with `wind_reaeration_option = 1`. With the default 0.0 there is no wind reaeration.

### 1.6 `kah_20_user` and `hydraulic_reaeration_option`

v3 computes hydraulic reaeration from velocity and depth by default (option 10). This is the "Internal" option of QUAL2K, which is the QUAL2K default (QUAL2K manual v2.11, December 2008, p. 56), from Covar (1976):

- depth < 0.61 m: Owens-Gibbs, `5.32 v^0.67 / d^1.85`
- otherwise, depth > 3.45 v^2.5: O'Connor-Dobbins, `3.93 v^0.5 / d^1.5`
- otherwise: Churchill, `5.026 v / d^1.67`

Option 5 is the legacy NSM method. It selects by depth only, as Fortran option 5 does (`modGlobalParam.f90`):

- depth < 0.61 m: Owens-Gibbs
- depth > 0.61 m: O'Connor-Dobbins
- depth = 0.61 m: Churchill

The two options agree for depths below 0.61 m, and for greater depths when the velocity is below `(d / 3.45)^0.4`, which is 0.61 m/s at 1 m and 0.80 m/s at 2 m. Above that velocity option 5 gives the lower value: 0.78 of option 10 at 1 m/s and 1 m, and 0.54 at 3 m/s and 3 m.

v1 and Fortran use option 1, a constant that the user supplies. To reproduce the Fortran default, set `hydraulic_reaeration_option = 1` and `kah_20_user = 1.0`. `kah_20_user` is used only with option 1.

DOX, N2 and Carbon share the reaeration settings (`REAERATION_PARAMETERS` in `parameters/shared.py`): both options, the user coefficients and their temperature coefficients, the lower limits, the wind measurement height, and the default velocity, flow, top width, slope, shear velocity and wind speed. Set a value on one of the three processes. Different values on two of them raise an error, unless the process that must differ has `reaeration_override: True`; it then uses only its own values and the defaults. The coefficient of N2 is 1.034 times that of oxygen, and the coefficient of CO2 is 0.923 times it. Both follow `(32 / M)^0.25`, where M is the molecular weight (QUAL2K manual v2.11, equation 198).

### 1.7 `pressure_mb`: atmospheric pressure

Standard sea-level pressure is 1013.25 hPa (ISO 2533). The value affects the saturation of oxygen and N2.

### 1.8 `vson_20`: settling velocity of organic N

Fortran: `modGlobalParam.f90:92`. v1 holds this parameter as `vson` in `GlobalVars`. No temperature correction is applied; see Section 1.12.

### 1.9 `lambdam`: light extinction by particulate organic matter

Fortran: `modGlobalParam.f90:68`. QUAL2K Table 6 gives the same value. The v1 tests also set 0.174. `processes/pathogen.py` holds the same value in `_LIGHT_DEFAULTS`.

### 1.10 Temperature coefficients for nitrogen

Fortran: `modNitrogen.f90:82, 89, 95, 100`. In v1 the values of `kon_theta` and `rnh4_theta` are exchanged, and so are those of `kdnit_theta` and `vno3_theta`. The matching phosphorus parameters have the Fortran pattern in all versions: `kop_theta = 1.047` for hydrolysis and `rpo4_theta = 1.074` for release from the bed. QUAL2E (Table A-1) has 1.047 for decay of organic N and P and 1.074 for release of ammonia and dissolved P from the bed. Four of the studies in Bowie et al. (1985, Table 5-4) have 1.045 for denitrification, and so does WASP6 (Table 9-5). The value 1.08 for denitrification in the bed is from the NSM report.

### 1.11 Units of the DIC rate

Module: `processes/carbon.py`. Fortran (`modCarbon.f90:268`) and v1 divide the DIC terms by 12000, which gives mol-C/L/d, and add the result to DIC in mg-C/L (`modMain.f90:301`). v3 computes every DIC term in mg-C/L/d. The Henry's law term is converted from mol-C/L to mg-C/L with 12 g/mol * 1000 mg/g = 12000. The DIC rates in v3 are therefore 12000 times those in v1.

### 1.12 No temperature correction for settling of organic N

v1 (`processes.py:1333`) and Fortran (`modNitrogen.f90:233`) use `vson / depth * OrgN` without a temperature coefficient, and so does v3. In the Fortran, rate constants have a temperature coefficient and settling velocities do not. Settling velocity depends on the viscosity of water, which corresponds to a coefficient of about 1.009.

### 1.13 `BWa`: chlorophyll of benthic algae

Fortran: `modBenthicAlgae.f90:87`. `BWa / BWd` is the ratio of chlorophyll to dry weight.

| Source | `BWa / BWd` (mg-Chla/g-DW) |
|---|---|
| WASP7 Benthic Algae User's Guide, Table 1 (0.025 mg-Chla/mg-C divided by 2.5 mg-DW/mg-C) | 10 |
| Periphyton literature (Bothwell 1989; Stevenson et al. 1996) | 1 to 15 |
| NSM1 floating algae, `AWa / AWd` | 10 |
| Fortran NSM1 benthic algae | 50 |
| v1 NSM1 benthic algae | 35 |
| v3 NSM1 benthic algae | 10 |

`BWa` sets the diagnostic `balgae_chlorophyll` (mg-Chla/m2), which is `BWa / BWd * Ab`. For the same biomass, benthic chlorophyll is 3.5 times lower than in v1. To reproduce v1 set `BWa = 3500`; for Fortran set `BWa = 5000`.

### 1.14 `vb`: burial velocity

Fortran: `modGlobalParam.f90:138`, 0.0025 m/yr divided by 365. WASP7 and WASP8 (Appendix A) give 6.85e-6 m/d, and Di Toro (2001) about 0.25 cm/yr. The v1 value is 1460 times higher; v1 does not divide by 365 (`processes.py:2293`). With `h2 = 0.1` m the v3 value removes bed POM with a time scale of about 40 years (`h2 / vb`), and the v1 value with one of 10 days. To reproduce v1 set `vb = 0.01`. `processes/pom.py` holds the same default.

### 1.15 `apx`: pathogen loss by sunlight

Chapra (1997, Eq. 27.4, p. 507) gives the loss by light as `k = alpha * I`, with `k` in 1/d, `I` the depth-averaged light in ly/h and `alpha` approximately 1 for total coliform, from Gameson and Gould (1974) through Thomann and Mueller (1987, Eq. 5.7 and 5.8, p. 236), who define the light as the surface solar radiation in cal/cm2/h. One ly is 1 cal/cm2 = 41840 J/m2, so 1 ly/h = 41840 / 3600 = 11.62 W/m2, and `apx = 1 / 11.62 = 0.086` (W/m2)^-1 d^-1. With the average over depth this is Chapra Eq. 27.9 and QUAL2K v2.11 Eq. 175. In QUAL2K the light is in cal/cm2/d divided by 24, and the light efficiency factor is 1.0 in its example workbooks, which is the same rate. Chapra does not name the light band. It is taken as total solar radiation at the water surface because Example 27.1 (p. 509) uses the mean daily solar radiation; see Section 3.4. The rate for fecal coliform can be lower: a value of 0.017 is attributed to Auer & Niehaus (1993, *Wat. Res.* 27(4):693-701). See `docs/clearwater_modules_v3_nsm1_research_2_4_pathogen.md`.

### 1.16 `vx`: settling velocity of pathogens

1.0 m/d is the value in the QUAL2K example workbooks (v2.07 Sugar River, v2.11b8 and v3b2r1 Boulder Creek, v2.12b1 Fox River; "Rates" sheet), v1, Fortran and the NSM report. Other values: 1.38 m/d, attributed to Auer & Niehaus (1993), 1.0 to 1.6 m/d (Steets & Holden 2003), and 1.17 and 2.40 m/d for small and large particles (Garcia-Armisen & Servais 2009).

### 1.17 `mu_max_20`, `kdp_20`, `krp_20`: floating algae rates at 20 C

Fortran: `modAlgae.f90:106`, `:123`, `:128`. The v1 and Fortran values are those of the NSM report (ERDC/EL TR-16-1, Table 6). Growth of 2.0 is the CE-QUAL-W2 default and the middle of the QUAL2E range (1.0 to 3.0, Table III-3). Death of 0.05 is inside the ranges of Bowie et al. (1985, Table 6-20, 0.003 to 0.17) and CE-QUAL-W2 (0.03 to 0.3). Respiration of 0.10 is in two of the QUAL2K example workbooks (v2.11b8 and v3b2) and inside the QUAL2E range (0.05 to 0.5). QUAL2K has no built-in default rates; its workbooks hold the rates of worked examples. To reproduce v1 or Fortran, set the values from the table.

### 1.18 `mub_max_20`, `krb_20`, `kdb_20`: benthic algae rates at 20 C

The NSM report, Fortran and v1 have growth of 0.4 and losses of 0.5 1/d (respiration 0.2 and death 0.3), so benthic algae decline even with unlimited light, nutrients and space.

| Source | Growth (1/d) | Respiration (1/d) | Death (1/d) |
|---|---|---|---|
| Bowie et al. (1985), Tables 6-5, 6-18 and 6-20, benthic algae | 0.5 to 1.5, 1.08, 1.5 | 0.02 to 0.1, 0.1, 0.44 | 0 to 0.8 |
| WASP7 benthic algae guide (EPA 600/R-06/106), p. 13 and Table 1 | 30 g/m2/d | 0.1 (0.05 to 0.2) | 0.05 (0.01 to 0.5) |
| QUAL2K example workbooks v2.07 and v2.12b1 | 50 and 200 mg-Chla/m2/d | 0.1 and 0.2 | 0.1 and 0.1 |
| QUAL2K example workbooks v2.11b8 and v3b2 (first column) | per area | 1.0 and 0.5 | 0.09 and 0.25 |
| CE-QUAL-W2 v4.2.2 manual, EPI RATE card | 2.0 | 0.04 | 0.1 |
| v3 | 1.0 | 0.1 | 0.1 |

WASP7 and the QUAL2K workbooks use growth per area that does not depend on biomass, so their growth values cannot be compared with `mub_max_20`. The temperature coefficients are those of the NSM report. To reproduce v1 or Fortran, set the values from the first table.

### 1.19 `lambda0`: background light extinction

`lambda0` is the extinction by water and color. The QUAL2K example workbooks v2.07, v2.11b8 and v2.12b1 use 0.2 1/m. CE-QUAL-W2 uses 0.25, or 0.45 when only temperature is simulated (v4.2.2 manual, EX COEF card). The NSM report, Fortran and v1 use 0.02, the lowest value of the report's range (0.02 to 6.59). `FloatingAlgae`, `BenthicAlgae` and `Pathogen` share the value. To reproduce v1 or Fortran set `lambda0 = 0.02`.

### 1.20 `f_nh4_mortality`, `f_tip_mortality`: nutrients released directly by dead algae

These are the fractions of the N and P of dead floating and benthic algae that go directly to NH4 and to TIP. The rest goes to organic N and organic P. The default is 0, as in v1, Fortran (HEC-RAS copy) and the NSM report.

| Source | N released directly | P released directly |
|---|---|---|
| QUAL2E (1987), Sections 3.3.1 and 3.4.1 | 0 | 0 |
| QUAL2K v2.11, Eqs. 130-131 and 144-145, at the fixed cell ratio | 0 | 0 |
| CE-QUAL-W2, algal mortality to organic matter | 0 | 0 |
| CE-QUAL-ICM (Cerco & Cole 1995), predation, Table 5-15 and p. 7-55 | 0 | 0.2 |
| WASP6, Tables 9-4 and 9-5, from Di Toro & Matystik (1980), respiration and death | 0.5 | 0.5 |

The WASP6 input constants FON and FOP, the fractions that go to the organic pools, have a default of 1 (p. 9-42). The NH4 released directly is part of `orgn_hydrolysis_rate`, which `Alkalinity` reads, and the P is part of `orgp_hydrolysis_rate`. With `use_OrgN=False` or `use_OrgP=False` all N or P of dead algae goes to the inorganic pool, whatever the fraction.

Reference test: `tests/v3/test_algal_mortality_release.py`.

### 1.21 `kdnit_20`: denitrification in the water column

Fortran: `modNitrogen.f90`, 0.002 1/d. The rate is first-order in nitrate, in 1/d at 20 C, and is multiplied by `KsOxdn / (KsOxdn + DOX)` with `KsOxdn = 0.1` mg-O2/L, so it applies in full only without oxygen. At 8 mg-O2/L the factor is 0.0123 and the rate in effect is 0.0006 1/d.

| Source | Rate at 20 C (1/d) | Oxygen factor K/(K + O2), K = 0.1 mg-O2/L |
|---|---|---|
| CE-QUAL-W2 v4.2.2 manual, NITRATE card, earlier studies (NO3DK) | 0.05 to 0.15 | Only under anoxic conditions |
| CE-QUAL-W2, default; example input | 0.03; 0.05 | Only under anoxic conditions |
| Bowie et al. (1985, Table 5-4), four WASP studies | 0.09 to 0.1 | Yes for three; not marked for one, which also applies to the sediment |
| Bowie, Jorgensen et al. (1978) | 0.02 to 0.03 | Not marked |
| Bowie, Jorgensen (1976) | 0.002 | Not marked |
| Bowie, Baca & Arnett (1976), model documentation | 0 to 1.0 | Not marked |

Bowie (p. 261) notes that the WASP rate equals that of Jorgensen (1976) at 5 mg-O2/L: 0.1 * 0.1 / 5.1 = 0.002. The value 0.002 is therefore comparable with a rate after the oxygen reduction, and `kdnit_20` is the rate before it. Loss of nitrate to the bed is a separate term, `vno3_20` (Section 2.1).

Reference test: `tests/v3/test_denitrification_and_pathogen_default_rates.py`.

## Section 2: Notes on single parameters

### 2.1 `rnh4_20`, `vno3_20`, `rpo4_20`: exchange with the bed

Nitrogen applies `rnh4_20` and `vno3_20`, and Phosphorus applies `rpo4_20` (when `use_TIP` is on), whatever the value of `use_SedFlux`. Set them to use constant exchange rates. `use_SedFlux=True` asks for a sediment diagenesis model, which is outside the scope of NSM1, so Nitrogen and Phosphorus raise `NotImplementedError`. In Carbon, `use_SedFlux=True` applies the user value `JDIC`, and `False` returns DIC with SOD (Section 3.14).

### 2.2 `kdpo4`: partitioning of inorganic P

With `kdpo4 = 0` L/kg all TIP is dissolved and does not settle, as in v1 and Fortran. With `kdpo4 > 0` the dissolved fraction is computed from `Solid`, one class of suspended solids, in `utils/partitioning.py`.

### 2.3 `ksbod_20` and `ksbod_theta`: CBOD settling

`ksbod_20` is zero in v1, Fortran and the NSM report. QUAL2E (Brown & Barnwell 1987, EPA/600/3-87/007, Table III-3) gives a range of -0.36 to 0.36 1/d. QUAL2K v2.11 has no settling of CBOD. CE-QUAL-W2 has a settling velocity, CBODS, with a default of 0, and WASP6 settles the particulate fraction of CBOD. EPA TMDL Technical Guidance Book II (Sample Calc B-3) assumes zero for treated effluent. A QUAL2E application to the Yamuna River (Parmar & Keshari, citing Kazmi & Agrawal 2005) used 0.9 1/d in a heavily polluted reach.

The parameter is a first-order rate in 1/d and is not divided by depth; see Section 3.5. The coefficient `ksbod_theta = 1.024` is the Fortran value (`modCBOD.f90:36`) and the settling value in Bowie (1985) and QUAL2E. The v1 value 1.047 is the oxidation coefficient. See `docs/clearwater_modules_v3_nsm1_research_2_3_ksbod.md`.

### 2.4 `apx` and `vx`

See Sections 1.15 and 1.16.

### 2.5 `h2`: active sediment layer thickness

The POM state is organic matter in the bed (Fortran `POM2`), and `h2` is the thickness of the layer that holds it (v1 `static_variables.py:921`; Fortran `modGlobalParam.f90:38`). The value 0.1 m matches the lower anaerobic layer `H_2` of Di Toro (2001) and QUAL2K v2.11 Section 5.6, Eq. 214. Dividing by `h2` converts areal fluxes (m * mg/L/d) into concentration changes in the layer (mg/L/d). See `docs/clearwater_modules_v3_nsm1_research_2_5_pom_h2.md`.

### 2.6 `vb`

See Section 1.14.

### 2.7 `q_solar`: units

`q_solar` is in W/m2. The v1 docstring gives 1/d, but the value 500 and the Beer-Lambert calculation are in W/m2.

### 2.8 `lambdas`: light extinction by suspended solids

The term `lambdas * Solid` is part of the light extinction sum in `utils/light.py`, as in v1 (`shared/processes.py:232`) and Fortran (`modGlobalParam.f90`, `LightExtCoefficient`). The value 0.052 L/(mg*m) matches v1, Fortran and QUAL2K Table 6. v3 has one class of solids; the Fortran sums over several.

## Section 3: Calculations

### 3.1 Carbon POC hydrolysis: no oxygen limit, as in v1 and Fortran

- **Module:** `processes/carbon.py`.
- **Form in v1, Fortran (`modCarbon.f90:170`) and v3:** `kpoc_tc * POC`. The rate does not depend on dissolved oxygen.
- **Oxygen limit on DOC:** the Monod factor `DOX / (KsOxmc + DOX)` applies to DOC oxidation only, in all three versions.

### 3.2 Oxygen limit on SOD

`utils.sediment.SOD_tc` applies only the temperature correction. The factor `DOX / (DOX + KsSOD)` is applied in `processes/dox.py`. v1 and Fortran (`modGlobalParam.f90:254`) apply it inside `SOD_tc`. The resulting sink is the same.

### 3.3 Oxygen dependence of the alkalinity terms

v1 applies the oxygen dependence of nitrification and denitrification again inside the alkalinity functions. v3 reads `nitrification_flux_rate` and `denitrification_flux_rate` from Nitrogen, which already include it, and multiplies by `r_alkn` or `r_alkden` and 50000 mg-CaCO3/eq.

### 3.4 Pathogen light decay uses total radiation

`processes/pathogen.py` uses `q_solar`, not PAR, as in v1. Loss of pathogens is largely caused by UVA and UVB, and Auer & Niehaus (1993), Chapra (1997) and QUAL2K use total broadband radiation.

### 3.5 CBOD settling is not divided by depth

`processes/cbod.py` uses `ksbod_tc * CBOD`, as in Fortran (`modCBOD.f90:114`) and QUAL2E. With the default `ksbod_20 = 0` the term is zero.

### 3.6 Celsius to Kelvin

v3 uses `T_K = T_C + 273.15`. The Fortran, the v1 temperature module and v2 use 273.16, which is the triple point of water; v1 NSM1 uses 273.15.

### 3.7 Pressure in atmospheres

v3 uses `1.0 / 1013.25` to convert from hPa. v1 uses `0.000986923`. The two agree to about seven digits.

### 3.8 Light limitation of algae uses PAR

`processes/floating_algae.py` and `processes/benthic_algae.py` use `PAR = solar_radiation * Fr_PAR` with `Fr_PAR = 0.47`, as in v1 (`nsm1/constants.py:350`, `processes.py:287`). `KL` and `KLb` (10 W/m2) are half-saturation values for PAR. The `solar_radiation` variable is total shortwave radiation and is not changed.

### 3.9 `f_pocp` and `f_pocb`: carbon from dead algae

These are the fractions of dead algal carbon that become POC; the rest becomes DOC. v3 uses 0.8, the CE-QUAL-W2 value of `APOM` and `EPOM`; v1 and Fortran (`modAlgae.f90:155`, `modBenthicAlgae.f90:160`) use 0.9, as in the NSM report. The algae processes compute the rates and Carbon reads them.

### 3.10 Lower limit on reaeration

With `hydraulic_reaeration_option = 1`, `kah_20_user = 0.0` and no wind reaeration, oxygen has no exchange with the air. `DOX`, `N2` and `Carbon` each log one warning when a wet cell has no reaeration. `min_reaeration_ka` (1/d, default 0.0, which is off) sets a lower limit, `max(ka_tc, min_reaeration_ka)`, like `MINKL` in CE-QUAL-W2 (`gas-transfer.f90`).

### 3.11 Alkalinity change by algae

`processes/alkalinity.py` scales the change by the algal carbon flux (`rca`, `rcb`) and the split between NH4 and NO3 uptake, as in v1 and Fortran. CE-QUAL-W2 (`water-quality.f90`) and Stumm & Morgan (*Aquatic Chemistry*, 3rd ed.) use the algal nitrogen flux. The two agree at the Redfield N:C ratio. The NSM1 ratio `AWn / AWc` differs from it by about 2 percent, and so does this term.

### 3.12 Free CO2 fraction in the DIC gas exchange term

- **Module:** `processes/carbon.py` (`_free_co2_fraction`), `parameters/carbon.py` (`FCO2`).
- **v1 and Fortran form:** the exchange term uses a constant fraction, `FCO2 = 0.2` (`modCarbon.f90:90`). That is the fraction at about pH 7.
- **v3 form:** the fraction is computed each step from alkalinity, DIC and temperature with the pH equation and constants in `utils/carbonate.py`, which are the Fortran `modAlkalinity.f90` ones. At 20 C, alkalinity 100 mg-CaCO3/L and 383 ppm CO2, water in balance with the air has DIC 23.85 mg-C/L, pH 8.49 and a free CO2 fraction of 0.0076. A constant 0.2 puts the balance point at 0.90 mg-C/L for any alkalinity.
- **To use a constant:** set `FCO2` in the `Carbon` parameters. Without an `alkalinity` variable the default constant is used and a warning is logged.
- **Zero limit:** algal uptake (Section 3.18) and CO2 loss to the air use no more than the DIC present. If another term, such as a negative `JDIC`, removes more, DIC is set to zero, a warning is logged, and the carbon added is stored in `Carbon.dic_clip_source_rate` (mg-C/L/d).
- **Reference tests:** `tests/v3/nsm1/test_carbon_dic_sources.py`, `tests/v3/nsm1/test_element_budgets.py`.

### 3.13 Bed POM decay, `kpom_20`, and the prescribed SOD

- **Module:** `processes/pom.py`, `parameters/pom.py` (`pom_dissolution_to_doc`, `kpom_20`).
- **Default:** decayed bed POM leaves the POM state and is not added to a water-column state, as in v1 and in Fortran, where `modPOM.f90` dissolves POM2 to DOM2 inside the bed. The prescribed SOD stands for the oxygen this decay uses, and returns the matching DIC (Section 3.14).
- **Option:** `pom_dissolution_to_doc=True` adds the decayed carbon to water-column DOC. Its oxidation then uses oxygen in addition to SOD, so `SOD_20` should be lowered to the demand from other sources. The option requires the algal carbon fractions `AWc / AWd` and `BWc / BWd` to equal `fcom`.
- **`kpom_20`:** 0.1 1/d in v1 and v3; 0.01 1/d in Fortran (`modPOM.f90:37`) and 0.005 in the NSM report. The value 0.1 is for labile material: CE-QUAL-W2 has 0.08 (LPOMDK), ICM 0.075 (Cerco & Cole 1995, Table 5-16) and Chapra (1997, Table 35.4) 0.1. For refractory material CE-QUAL-W2 has 0.001 and ICM 0.005; use about 0.01 or less. With the default setting the rate affects only the POM state.

### 3.14 DIC released with SOD

- **Module:** `processes/carbon.py`.
- **Form in v1, Fortran (`modCarbon.f90:240-244`) and v3:** with `use_SedFlux` off, the bed returns `SOD_tc / roc / depth` of DIC, using the same SOD flux that `DOX` removes from oxygen. With `use_SedFlux` on, `JDIC / depth` is used. Fortran and v1 divide by 12000 because they write the rate in mol-C/L/d (Section 1.11).
- **Reference test:** `tests/v3/nsm1/test_carbon_dic_sources.py::test_sod_returns_dic_in_the_oxygen_ratio`.

### 3.15 Parameters held by more than one process

v1 and Fortran hold algal ratios, `Fb`, `vsoc`, `h2`, `fcom`, `roc`, `PN` and similar values once. In v3 each process keeps a copy so that it can run alone. `parameters/shared.py` lists these parameters. When a model starts, a value set on one process is copied to the others. Different values set on two processes raise an error.

### 3.16 `r_alkden`: alkalinity from denitrification

Denitrification produces 1 eq of alkalinity per mole of N (CE-QUAL-W2 `water-quality.f90:3157`; Stumm & Morgan, Ch. 4). v1 and Fortran (`modAlkalinity.f90:54`) use 4. See `design/clearwater_modules_v3_nsm1_upstream_fortran_defects.md`.

### 3.17 `r_alkorgn` and `use_OrgN_alkalinity`: alkalinity from hydrolysis of organic N

Hydrolysis of organic N to ammonium (`R-NH2 + H2O + H+ -> R-OH + NH4+`) produces 1 eq of alkalinity per mole of N, which is 3.57 mg-CaCO3/L per mg-N/L. v1 and Fortran (`modAlkalinity.f90`) omit the term. v3 includes it by default; `use_OrgN_alkalinity=False` omits it. NH4 from algal respiration is part of `r_alkaa` and `r_alkba`. NH4 released from the bed (`rnh4_20`) is a prescribed flux and adds no alkalinity. Reference tests: `tests/v3/nsm1/test_alkalinity_organic_nitrogen.py`.

### 3.18 Inorganic carbon limit on algal growth

Growth of floating and benthic algae together uses no more than the DIC present at the start of each step. If demand is larger, both growth rates are multiplied by supply / demand, and the N, P, oxygen, DIC and alkalinity terms use the limited rates. v1 and Fortran have no such limit. The limit applies when `Carbon` is in the model. Reference tests: `tests/v3/nsm1/test_element_budgets.py`.
