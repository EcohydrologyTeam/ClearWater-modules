"""v3 NSM1 phosphorus parameter defaults.

Consumed by: ``Phosphorus`` Process. The comment above each entry names the
source of the value. v1 has 999 for ``vsop`` and ``vs``; see
``parameter_defaults_corrections.md`` Sections 1.1 and 1.2.

* ``vsop`` follows the settling velocity of particulate organic matter in
  CE-QUAL-W2. Published values for organic P run from 0.001 to 2 m/d (QUAL2K
  example workbooks), and the NSM report has 0.01 m/d. NSM1 organic P includes
  dissolved organic P, which does not settle.
* ``f_tip_mortality`` is the fraction of the phosphorus of dead floating and
  benthic algae that is released directly to TIP. The rest goes to organic P.
  QUAL2E, CE-QUAL-W2 and the NSM report send all of it to organic matter, and
  so does QUAL2K at the fixed cell ratio that NSM1 uses. WASP6 lists 0.5 for
  Great Lakes models, from Di Toro and Matystik (1980) (Table 9-4, p. 9-17), for
  respiration and death together. ICM releases 0.2 of the phosphorus lost to
  predation (example control file, p. 7-55). See Section 1.20.

Sources:

* NSM report: Zhang and Johnson (2016), ERDC/EL TR-16-1, Table 6.
* QUAL2E: Brown and Barnwell (1987), EPA/600/3-87/007.
* WASP6: Wool and others, WASP Version 6.0 User's Manual, US EPA.
* ICM: Cerco and Cole (1995), CE-QUAL-ICM, Technical Report EL-95-15.
* CE-QUAL-W2: User Manual, Version 4.2.2, Part 3.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # NSM report (p. 65); ICM dissolved organic P (Table 5-16, p. 5-16)
    'kop_20': 0.1,          # 1/d; OrgP decomposition rate at 20 C
    # NSM report (p. 65)
    'rpo4_20': 0.0,         # g-P/m^2/d at 20 C; sediment P release rate. A nonzero value is applied when use_TIP is on, whatever use_SedFlux is. See corrections doc Section 2.1.
    # QUAL2E Table A-1 (p. 102), organic P decay
    'kop_theta': 1.047,     # unitless; Arrhenius coefficient for OrgP decay
    # QUAL2E Table A-1 (p. 102), dissolved P source
    'rpo4_theta': 1.074,    # unitless; Arrhenius coefficient for sediment P release
    # NSM report (p. 63); CE-QUAL-W2 PARTP (PHOSPHOR card)
    'kdpo4': 0.0,           # L/kg; partition coefficient of TIP to solids. 0 = all TIP is dissolved.
    # CE-QUAL-W2 particulate organic matter settling, POMS (POM card)
    'vsop': 0.1,            # m/d; OrgP settling velocity. See corrections doc Section 1.1.
    # NSM report (p. 65), settling velocity of solids
    'vs': 0.1,              # m/d; TIP settling velocity. See corrections doc Section 1.2.
    # QUAL2E Section 3.4.1 (p. 38). WASP6 lists 0.5 (p. 9-17) and ICM 0.2 (p. 7-55)
    'f_tip_mortality': 0.0, # unitless, 0 to 1; fraction of dead algae P released directly to TIP
}
