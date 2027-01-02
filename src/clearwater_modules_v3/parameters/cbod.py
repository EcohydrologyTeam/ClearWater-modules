"""v3 NSM1 CBOD parameter defaults.

Consumed by: ``CBOD`` Process. The comment above each entry names the source of
the value.

``ksbod_20`` is a first-order rate (1/d at 20 deg C), applied as
``ksbod_tc * cbod`` with no depth division, as in QUAL2E (``K_3``) and Fortran
``modCBOD.f90:114``. The default is 0: NSM1 carries settling organic matter in
the POC and POM states. Use another value where CBOD data include particles
that settle. QUAL2E gives a range of -0.36 to 0.36 1/d (Table III-3, p. 55).
QUAL2K has no settling of CBOD. CE-QUAL-W2 has a settling velocity (CBODS, 0 by
default), and WASP6 settles the particulate fraction of CBOD. v1 uses 1.047,
the oxidation coefficient, for ``ksbod_theta``.

See ``parameter_defaults_corrections.md`` Section 2.3 and
``docs/clearwater_modules_v3_nsm1_research_2_3_ksbod.md``.

Sources:

* NSM report: Zhang and Johnson (2016), ERDC/EL TR-16-1, Table 6.
* QUAL2E: Brown and Barnwell (1987), EPA/600/3-87/007.
* WASP6: Wool and others, WASP Version 6.0 User's Manual, US EPA.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # WASP6 Table 8-1 (p. 8-4)
    'KsOxbod': 0.5,         # mg-O2/L; oxygen half-saturation for CBOD oxidation
    # NSM report (p. 65); QUAL2E range 0.02-3.4 (Table III-3, p. 55)
    'kbod_20': 0.12,        # 1/d; CBOD oxidation rate at 20 C
    # NSM report (p. 66)
    'ksbod_20': 0.0,        # 1/d at 20 C; CBOD settling first-order rate constant (not a velocity). Applied as ksbod_tc*cbod with no depth division. See corrections doc Section 2.3.
    # QUAL2E Table A-1 (p. 102), BOD decay
    'kbod_theta': 1.047,    # unitless; Arrhenius coefficient for CBOD decay
    # QUAL2E Table A-1 (p. 102), BOD settling
    'ksbod_theta': 1.024,   # unitless; Arrhenius coefficient for CBOD settling. See corrections doc Section 2.3.
    'use_DOX': True,        # bool; False removes the oxygen limit on CBOD oxidation
}
