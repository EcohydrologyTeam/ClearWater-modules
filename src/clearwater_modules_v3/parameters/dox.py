"""v3 NSM1 dissolved oxygen (DOX) parameter defaults.

Consumed by: ``DOX`` Process.
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``DOXStaticVariables`` /
``DEFAULT_DOX``, plus SOD and reaeration parameters (``SOD_20``, ``SOD_theta``,
``kaw_20_user``, ``kah_20_user``, ``kaw_theta``, ``kah_theta``,
``hydraulic_reaeration_option``, ``wind_reaeration_option``), which v1 holds in
``GlobalVars``.
Differences from v1: ``SOD_20=1.0``, ``SOD_theta=1.060``, ``kaw_20_user=0.0``
and ``kah_20_user=0.0`` (v1 has 999, which marks an unset value), and
``hydraulic_reaeration_option=10`` (v1 has 1, the user-supplied value). Option 10
is the QUAL2K "Internal" rule of Covar (1976), which selects one of three formulas by
depth and velocity. Option 5 is the legacy NSM method, which tests the depth only.
``salinity`` and ``wind_input_height`` are not parameters in v1.
The reaeration settings apply to oxygen, N2 and CO2; see
``parameters/shared.py``.
See ``parameter_defaults_corrections.md`` Section 1.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'ron': 2.0 * 32.0 / 14.0,           # mg-O2/mg-N; stoichiometry of O2 consumed per N nitrified
    'KsSOD': 1.0,                       # mg-O2/L; oxygen half-saturation for SOD
    'SOD_20': 1.0,                      # g-O2/m^2/d; SOD at 20 C (was 999 in v1, see corrections doc Section 1)
    'SOD_theta': 1.060,                 # unitless; Arrhenius coefficient for SOD (was 999 in v1, see corrections doc Section 1)
    'kaw_20_user': 0.0,                 # m/d; user-override wind reaeration at 20 C, only consulted when wind_reaeration_option == 1 (was 999 in v1, see corrections doc Section 1)
    'kah_20_user': 0.0,                 # 1/d; user-override hydraulic reaeration at 20 C, only consulted when hydraulic_reaeration_option == 1 (was 999 in v1, see corrections doc Section 1)
    'kaw_theta': 1.024,                 # unitless; Arrhenius coefficient for wind reaeration
    'kah_theta': 1.024,                 # unitless; Arrhenius coefficient for hydraulic reaeration
    'min_reaeration_ka': 0.0,           # 1/d; lower limit on ka_tc, the exchange coefficient of oxygen: ka_tc = max(ka_tc, min_reaeration_ka), like MINKL in CE-QUAL-W2. N2 and CO2 use the same limit before their own factor is applied. 0.0 = off, as in v1 and Fortran. Use it when hydraulic_reaeration_option==1 with kah_20_user==0 would give no reaeration.
    'min_reaeration_depth': 0.0,        # m; lower limit on the depth used in the reaeration formulas: depth = max(depth, min_reaeration_depth). 0.0 = no limit.
    'reaeration_override': False,       # bool; True = this process uses its own reaeration settings instead of those shared by DOX, N2 and Carbon
    'salinity': 0.0,                    # ppt; lowers the oxygen saturation. Used when 'salinity' is not in the registry (Fortran modDOX.f90:97-99)
    'wind_input_height': 2.0,           # m; height at which wind_speed was measured. When it is not given, the value of the Temperature process is used if that process is in the model

    'hydraulic_reaeration_option': 10,  # selector: 1-10 hydraulic reaeration formula, see utils/reaeration.py. Default 10 = QUAL2K "Internal" rule (Covar 1976; QUAL2K manual v2.11 p. 56): Owens-Gibbs for depth < 0.61 m, otherwise O'Connor-Dobbins when depth > 3.45 * velocity**2.5, otherwise Churchill. Option 5 = legacy NSM method, which selects by depth only. v1 uses 1 (user-supplied). See corrections doc Section 1.6.
    'wind_reaeration_option': 1,        # selector: 1-13 wind reaeration formula. Default 1 (user-supplied with kaw_20_user=0.0) corresponds to QUAL2K wind option 1 "omitted" (manual p57), for streams and rivers where hydraulic reaeration dominates. For lakes and reservoirs use option 4 (Banks-Herrera) or 5 (Wanninkhof).
}
