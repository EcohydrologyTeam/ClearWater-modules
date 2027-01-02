"""v3 NSM1 nitrogen parameter defaults.

Consumed by: ``Nitrogen`` Process. The comment above each entry names the
source of the value.

* ``vson_20`` has no Arrhenius coefficient: Fortran (``modNitrogen.f90:233``)
  and v1 use ``vson`` without temperature correction. Settling velocity depends
  on water viscosity, which varies only weakly with temperature (theta approx
  1.009).
* v1 ``clearwater_modules/nsm1/constants.py`` has the values of ``kon_theta``
  and ``rnh4_theta`` exchanged, and those of ``kdnit_theta`` and
  ``vno3_theta``.
* ``f_nh4_mortality`` is the fraction of the nitrogen of dead floating and
  benthic algae that is released directly as NH4. The rest goes to organic N.
  QUAL2E, CE-QUAL-W2 and the NSM report send all of it to organic matter, and
  so does QUAL2K at the fixed cell ratio that NSM1 uses. ICM also releases none
  directly (Table 5-15, p. 5-15). WASP6 lists 0.5 for Great Lakes models, from
  Di Toro and Matystik (1980) (Table 9-5, p. 9-23; p. 9-24), for respiration
  and death together.

See ``parameter_defaults_corrections.md`` Sections 1.8, 1.10 and 1.20.

Sources:

* NSM report: Zhang and Johnson (2016), ERDC/EL TR-16-1, Table 6.
* QUAL2E: Brown and Barnwell (1987), EPA/600/3-87/007.
* WASP6: Wool and others, WASP Version 6.0 User's Manual, US EPA.
* Bowie: Bowie and others (1985), EPA/600/3-85/040.
* ICM: Cerco and Cole (1995), CE-QUAL-ICM, Technical Report EL-95-15.
* Chapra: Chapra (1997), *Surface Water-Quality Modeling*.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # QUAL2E Eq. III-21 (pp. 37-38), which matches QUAL-TX; Chapra Eq. 23.18 (p. 427)
    'KNR': 0.6,             # L/mg-O2; oxygen inhibition coefficient of nitrification, 1 - exp(-KNR*DOX)
    # NSM report (p. 64); Chapra Table 35.4 (p. 639)
    'knit_20': 0.1,         # 1/d; nitrification rate at 20 C
    # NSM report (p. 65); QUAL2E range 0.02-0.4 (Table III-3, p. 56)
    'kon_20': 0.1,          # 1/d; organic-N hydrolysis (ammonification) rate at 20 C
    # CE-QUAL-W2 v4.2.2 manual, NITRATE card: earlier studies used 0.05-0.15 1/d for
    # NO3DK, and the example input has 0.05. Bowie Table 5-4 (p. 262) lists 0.02-0.03
    # and 0.09-0.1 for first-order loss of nitrate, and 0.002 (Jorgensen, 1976; also
    # in the NSM report, p. 65). The 0.09-0.1 rates are multiplied by the oxygen factor
    # K/(K + O2) with K = 0.1 mg-O2/L, as this rate is with KsOxdn.
    'kdnit_20': 0.05,       # 1/d; water-column denitrification rate at 20 C without oxygen
    # NSM report (p. 65)
    'rnh4_20': 0.0,         # g-N/m2/d at 20 C; sediment NH4 release flux (divided by depth in the NH4 budget). A nonzero value is applied whatever use_SedFlux is. See corrections doc Section 2.1.
    # NSM report (p. 65)
    'vno3_20': 0.0,         # m/d at 20 C; sediment denitrification transfer velocity (divided by depth in the NO3 budget). A nonzero value is applied whatever use_SedFlux is. See corrections doc Section 2.1.
    # NSM report (p. 65)
    'vson_20': 0.01,        # m/d; OrgN settling velocity, used without temperature correction. See corrections doc Section 1.8.
    # QUAL2E Table A-1 (p. 102), ammonia decay
    'knit_theta': 1.083,    # unitless; Arrhenius coefficient for nitrification
    # QUAL2E Table A-1 (p. 102), organic N decay
    'kon_theta': 1.047,     # unitless; Arrhenius coefficient for OrgN hydrolysis. See corrections doc Section 1.10.
    # Di Toro and Connolly (1980) in Bowie Table 5-4 (p. 262); WASP6 Table 9-5 (p. 9-23)
    'kdnit_theta': 1.045,   # unitless; Arrhenius coefficient for denitrification. See corrections doc Section 1.10.
    # QUAL2E Table A-1 (p. 102), ammonia source
    'rnh4_theta': 1.074,    # unitless; Arrhenius coefficient for sediment NH4 release. See corrections doc Section 1.10.
    # NSM report (p. 65)
    'vno3_theta': 1.08,     # unitless; Arrhenius coefficient for sediment denitrification. See corrections doc Section 1.10.
    # WASP6 Table 9-5 (p. 9-23); Bowie Table 5-4 (p. 262)
    'KsOxdn': 0.1,          # mg-O2/L; oxygen half-saturation for denitrification inhibition
    # NSM report (p. 64); middle of the QUAL2E range 0-1 (Table III-3, p. 55)
    'PN': 0.5,              # unitless; algal preference fraction for NH4 over NO3 (shared with FloatingAlgae)
    # NSM report (p. 64)
    'PNb': 0.5,             # unitless; benthic algal preference fraction for NH4 over NO3 (shared with BenthicAlgae)
    # QUAL2E Section 3.3.1 (p. 35); ICM Table 5-15 (p. 5-15). WASP6 lists 0.5 (p. 9-24)
    'f_nh4_mortality': 0.0, # unitless, 0 to 1; fraction of dead algae N released directly as NH4
    'use_OrgN': True,       # bool; False leaves organic N unchanged and sends the N of dead algae to NH4
}
