"""v3 NSM1 global runtime/environmental defaults.

Consumed by: most NSM1 Process classes that need shared environmental scalars
(temperature, depth, velocity, light extinction parameters, settling velocities
for organic matter not routed to a specific constituent, etc.).
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``GlobalVars`` /
``DEFAULT_GLOBALVARS``, except for these entries, which are in other groups:

* ``vsop``, ``vs`` -> ``phosphorus``
* ``SOD_20``, ``SOD_theta``, ``kaw_20_user``, ``kah_20_user``, ``kaw_theta``,
  ``kah_theta``, ``hydraulic_reaeration_option``, ``wind_reaeration_option``
  -> ``dox``
* ``pressure_mb`` -> ``global_parameters``

Differences from v1:

* ``lambdam`` is ``0.174`` L/(mg*m), as in Fortran ``modGlobalParam.f90:68``
  and QUAL2K Table 6. v1 has ``0.0174``. See
  ``parameter_defaults_corrections.md`` Section 1.9.
* ``vb`` is ``6.85e-6`` m/d. v1 has ``0.01``. See Section 1.14.

Many runtime scalars (``dt``, ``depth``, ``TwaterC``, ``velocity``, ``flow``,
``topwidth``, ``slope``, ``shear_velocity``, ``wind_speed``, ``Solid``) are
example values, and ``slope`` and ``shear_velocity`` are far above those of a
river. A simulation supplies them per cell and time. ``Riverine`` supplies the
depth and velocity, and the others are data sources.
"""

DEFAULTS: dict[str, float | int | bool] = {
    # Settling velocities for organic-matter constituents not specific to a single nutrient
    'vson': 0.01,                       # m/d; organic-N settling velocity
    'vsoc': 0.01,                       # m/d; POC settling velocity
    # Generic thermal Arrhenius coefficient
    'theta': 1.047,                     # unitless; default Arrhenius coefficient for processes lacking an explicit theta
    # Burial / sediment composition
    'vb': 6.85e-6,                      # m/d; sediment burial velocity (= 0.0025 m/yr = 0.25 cm/yr). WASP7/WASP8 Appendix A, Fortran modGlobalParam.f90:138 (0.0025 m/yr / 365), and the Di Toro 2001 sediment-flux model. v1 has 0.01 m/d. See corrections doc Section 1.14.
    'fcom': 0.4,                        # unitless; fraction of sediment as combustible organic matter
    # Simulation control (example values; overridden at runtime)
    'dt': 1.0,                          # d; not used; the time step comes from the model
    'depth': 1.5,                       # m; default water depth (example; overridden per cell)
    'TwaterC': 20.0,                    # C; reference water temperature (typically overridden per cell/time)
    'velocity': 1.0,                    # m/s; example velocity (overridden per cell)
    'flow': 2.0,                        # m^3/s; example flow (overridden per cell)
    'topwidth': 1.0,                    # m; example top width (overridden per cell)
    'slope': 2.0,                       # unitless; example slope (overridden per cell)
    'shear_velocity': 4.0,              # m/s; example shear velocity (overridden per cell)
    'wind_speed': 4.0,                  # m/s; example wind speed (overridden per cell/time)
    'q_solar': 500.0,                   # W/m^2; total incident solar radiation at the water surface. The v1 docstring gives 1/d, but the value and its use (utils/light.py:PAR and processes/pathogen.py:_rate_light_decay) are in W/m^2. See corrections doc Section 2.7.
    'Solid': 1,                         # mg/L; suspended solids concentration (example; overridden per cell)
    # Light attenuation (Beer-Lambert composite extinction coefficient)
    'lambda0': 0.2,                     # 1/m; background light extinction by water and color. QUAL2K example workbooks v2.07, v2.11b8 and v2.12b1, "Light and Heat" sheet: 0.2. CE-QUAL-W2 v4.2.2 manual, EX COEF card: 0.25, or 0.45 when only temperature is simulated. NSM report and Fortran: 0.02. See corrections doc Section 1.19.
    'lambda1': 0.0088,                  # (1/m)/(ug-Chla/L); linear self-shading by chlorophyll
    'lambda2': 0.054,                   # 1/m per (ug-Chla/L)^(2/3); non-linear chlorophyll extinction coefficient
    'lambdas': 0.052,                   # L/(mg*m); ISS (suspended-solids) extinction parameter, applied in utils/light.py (as in v1 shared/processes.py:232 and Fortran modGlobalParam.f90 LightExtCoefficient). One solids class. See corrections doc Section 2.8.
    'lambdam': 0.174,                   # L/(mg*m); POM extinction coefficient (Fortran modGlobalParam.f90:68 and QUAL2K Table 6; v1 has 0.0174). See corrections doc Section 1.9.
    'lambdad': 0.0,                     # L/(mg*m); DOC extinction coefficient; 0 leaves the term out. See utils/light.py for a value and its source.
    'Fr_PAR': 0.47,                     # unitless; PAR fraction of total solar radiation
}
