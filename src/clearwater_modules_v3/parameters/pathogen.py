"""v3 NSM1 pathogen parameter defaults.

Consumed by: ``Pathogen`` Process. The comment above each entry names the
source of the value.

* ``apx`` is in (W/m^2)^-1 d^-1: ``[1/d] = apx * q_solar * (dimensionless
  optical factor)`` with ``q_solar`` in W/m^2. Chapra (Eq. 27.4, p. 507) has
  ``k = alpha * I`` with ``k`` in 1/d, ``I`` the depth-averaged light in ly/h,
  and ``alpha`` approximately 1 for total coliform. One ly is 1 cal/cm^2 =
  41840 J/m^2, so 1 ly/h = 41840 / 3600 = 11.62 W/m^2 and
  ``apx = 1 / 11.62 = 0.086``. The light is taken as total solar radiation at
  the water surface, not PAR: Thomann and Mueller (1987, Eq. 5.7 and 5.8,
  p. 236) define ``I`` as the surface solar radiation in cal/cm^2/h with a
  constant of about one, from the data of Gameson and Gould (1974), and
  Chapra's Example 27.1 (p. 509) uses the mean daily solar radiation. The equation with depth is
  that of Chapra (Eq. 27.9, p. 508) and QUAL2K (Eq. 175, p. 59). See
  ``parameter_defaults_corrections.md`` Section 1.15.
* ``vx``: see Section 1.16.

Sources:

* NSM report: Zhang and Johnson (2016), ERDC/EL TR-16-1, Table 6.
* Chapra: Chapra (1997), *Surface Water-Quality Modeling*.
* QUAL2K: Chapra, Pelletier and Tao (2008), Version 2.11. It has no built-in
  rates; its workbooks hold the rates of worked examples.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # Chapra Eq. 27.2 (p. 506), total coliform in fresh water, from Mancini (1978)
    'kdx_20': 0.8,          # 1/d; pathogen decay (inactivation) rate at 20 C
    # Chapra Eq. 27.2 (p. 506)
    'kdx_theta': 1.07,      # unitless; Arrhenius coefficient for pathogen decay
    # Chapra Eq. 27.4 (p. 507), alpha = 1 1/d per ly/h, total coliform; 1 ly/h = 11.62 W/m^2
    'apx': 0.086,           # (W/m^2)^-1 d^-1; pathogen loss rate per unit of total (not PAR) solar radiation. See corrections doc Section 1.15.
    # QUAL2K example workbooks v2.07 (Sugar River), v2.11b8 and v3b2r1 (Boulder Creek) and
    # v2.12b1 (Fox River), "Rates" sheet; NSM report
    'vx': 1.0,              # m/d; pathogen net settling velocity. See corrections doc Section 1.16.
}
