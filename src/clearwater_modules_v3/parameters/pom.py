"""v3 NSM1 particulate organic matter (POM) parameter defaults.

Consumed by: ``POM`` Process. The comment above each entry names the source of
the value.

``kpom_20`` is a value for labile material, such as fresh algal detritus.
Refractory material decays at about 0.01 1/d or less: 0.001 in CE-QUAL-W2 and
0.005 in ICM for refractory particles, and 0.005 in the NSM report.

``h2`` is the active sediment layer thickness (m), as in v1
``static_variables.py:921`` and Fortran ``modGlobalParam.f90:38``. ``h2 = 0.1``
matches the thickness ``H_2`` of the lower anaerobic sediment layer in QUAL2K
(10 cm; v2.11 Section 5.6, p. 68, and Eq. 214, p. 70). The NSM report has 0.01.
The POM state is the organic matter in that layer (Fortran ``POM2``), and
dividing by ``h2`` converts areal water-column fluxes (m * mg/L/d) into
concentration changes there (mg/L/d). See
``parameter_defaults_corrections.md`` Sections 2.5 and 3.13.

Sources:

* NSM report: Zhang and Johnson (2016), ERDC/EL TR-16-1, Table 6.
* ICM: Cerco and Cole (1995), CE-QUAL-ICM, Technical Report EL-95-15.
* CE-QUAL-W2: User Manual, Version 4.2.2, Part 3.
* Chapra: Chapra (1997), *Surface Water-Quality Modeling*.
* QUAL2K: Chapra, Pelletier and Tao (2008), Version 2.11. It has no built-in
  rates; its workbooks hold the rates of worked examples.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # Labile material: CE-QUAL-W2 0.08, LPOMDK (POM card); ICM 0.075 (Table 5-16, p. 5-16);
    # Chapra 0.1 (Table 35.4, p. 639)
    'kpom_20': 0.1,         # 1/d; POM dissolution rate at 20 C. See corrections doc Section 3.13.
    # QUAL2K Section 5.6 (p. 68), anaerobic layer
    'h2': 0.1,              # m; active sediment layer thickness (QUAL2K H_2). Divides areal water-column fluxes (m * mg/L/d) into bed volumetric concentrations (mg/L/d). See corrections doc Section 2.5.
    # NSM report (p. 65)
    'kpom_theta': 1.047,    # unitless; Arrhenius coefficient for POM dissolution
    'pom_dissolution_to_doc': False,# bool; True adds dissolved bed POM carbon to water-column DOC. False leaves its oxygen use to the prescribed SOD (SOD_20), so bed decay is charged to oxygen once.
}
