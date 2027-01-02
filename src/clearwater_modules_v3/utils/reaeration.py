"""v3 NSM1 oxygen reaeration utilities.

Stateless reaeration primitives ported from v1 NSM1's shared library
(``clearwater_modules/shared/processes.py``). Provides hydraulic and
wind-driven reaeration rate selectors at 20 deg C and the combined
temperature-corrected effective reaeration coefficient. These functions
operate on ``xarray.DataArray`` inputs and return ``xarray.DataArray``.

Three further functions are shared by the processes that exchange gas with
the air (``DOX``, ``N2`` and ``Carbon``):

* ``mean_exchange_rate`` solves the exchange together with the other sources
  and sinks of the gas, exactly over a time step.
* ``warn_missing_reaeration_inputs`` names the inputs that the selected
  formula needs and nobody supplied.
* ``warn_no_reaeration`` reports wet cells that do not exchange gas.
"""

import logging

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.utils.conversions import arrhenius_correction


logger = logging.getLogger(__name__)


# Inputs that each hydraulic option needs besides depth.
HYDRAULIC_REAERATION_INPUTS: dict[int, tuple[str, ...]] = {
    1: (),
    2: ("velocity",),
    3: ("velocity",),
    4: ("velocity",),
    5: ("velocity",),
    6: ("velocity", "slope", "flow"),
    7: ("velocity", "slope", "flow", "topwidth"),
    8: ("velocity", "slope", "flow"),
    9: ("velocity", "shear_velocity"),
    10: ("velocity",),
}

# Inputs that each wind option needs.
WIND_REAERATION_INPUTS: dict[int, tuple[str, ...]] = {
    1: (),
    **{option: ("wind_speed",) for option in range(2, 14)},
}

_INPUT_UNITS: dict[str, str] = {
    "velocity": "m/s",
    "slope": "m/m",
    "flow": "m3/s",
    "topwidth": "m",
    "shear_velocity": "m/s",
    "wind_speed": "m/s",
}

# Exchange coefficient of a gas divided by that of oxygen (unitless). Both are
# ``(32 / M) ** 0.25`` with M the molecular weight of the gas in g/mol.
#
# CO2, M = 44: QUAL2K manual v2.11 (December 2008), p. 62, equation 198;
# QUAL2Kw ``classStoch.f90:1154``; NSM report ERDC/EL TR-16-1, equation 3.47;
# CE-QUAL-W2 4.5 ``water-quality.f90:1971``.
CO2_TO_O2_EXCHANGE: float = 0.923
# N2, M = 28: CE-QUAL-W2 4.5 ``water-quality.f90:1237`` and the Fortran NSM1
# ``modN2.f90`` use 1.034 without a formula; ``(32 / 28) ** 0.25`` is 1.034.
N2_TO_O2_EXCHANGE: float = 1.034


def validate_reaeration_options(
    process_name: str,
    hydraulic_reaeration_option=1,
    wind_reaeration_option=1,
) -> None:
    """Raise ``ValueError`` when a reaeration option number does not exist.

    Args:
        process_name: Name used in the message.
        hydraulic_reaeration_option | int | 1-10, see ``kah_20``.
        wind_reaeration_option | int | 1-13, see ``kaw_20``.
    """
    for name, value, allowed in (
        (
            "hydraulic_reaeration_option",
            hydraulic_reaeration_option,
            HYDRAULIC_REAERATION_INPUTS,
        ),
        (
            "wind_reaeration_option",
            wind_reaeration_option,
            WIND_REAERATION_INPUTS,
        ),
    ):
        if not np.all(np.isin(np.asarray(value), list(allowed))):
            raise ValueError(
                f"{process_name}: {name} is {value!r}. It must be a whole "
                f"number from {min(allowed)} to {max(allowed)}."
            )


def _first_dataarray(*args) -> xr.DataArray | None:
    """Return the first ``xr.DataArray`` argument, or ``None`` if all are
    scalars/ndarrays. Used to recover dim/coord metadata after a
    ``np.select`` call, which strips xarray attributes from its inputs."""
    for arg in args:
        if isinstance(arg, xr.DataArray):
            return arg
    return None


def kah_20(
    kah_20_user: xr.DataArray,
    hydraulic_reaeration_option: xr.DataArray,
    velocity: xr.DataArray,
    depth: xr.DataArray,
    flow: xr.DataArray,
    topwidth: xr.DataArray,
    slope: xr.DataArray,
    shear_velocity: xr.DataArray,
    min_depth: float = 0.0,
) -> xr.DataArray:
    """Hydraulic oxygen reaeration coefficient at 20 deg C.

    Args:
        kah_20_user | 1/d | user-defined hydraulic reaeration rate at 20 deg C
            (used when ``hydraulic_reaeration_option == 1``).
        hydraulic_reaeration_option | int | selector for the empirical formula,
            1-10 (see Notes). Another number raises ``ValueError``.
        velocity | m/s | average water velocity in cell. The sign gives the
            direction of flow and is not used.
        depth | m | average water depth in cell.
        flow | m^3/s | average flow rate in cell. The sign is not used.
        topwidth | m | average top width of cell.
        slope | dimensionless | average bottom slope. The sign is not used.
        shear_velocity | m/s | average bottom shear velocity. The sign is not
            used.
        min_depth | m | lower limit on ``depth`` in the formulas:
            ``depth = max(depth, min_depth)``. The default ``0.0`` means no
            limit. The formulas were fitted to depths above about 0.1 m and
            grow as ``depth**-1.5`` to ``depth**-1.85``, so a cell that has
            just become wet can get a very large coefficient.

    Returns:
        1/d | hydraulic reaeration coefficient at 20 deg C.

    Notes:
        Selector options (author attributions match Fortran
        ``modGlobalParam.f90:268-339`` inline comments):
            1. User-defined (``kah_20_user``).
            2. O'Connor and Dobbins (1958): for depths 0.3-9.1 m and velocities
               0.15-0.49 m/s.
            3. Owens et al. (1964): for depths 0.12-0.73 m and velocities
               0.03-0.55 m/s.
            4. Churchill et al. (1962): for depths 0.61-3.36 m and velocities
               0.55-1.5 m/s.
            5. Legacy NSM: selection by depth only, as in the Fortran NSM1. Owens
               (option 3) for depth < 0.61 m, O'Connor and Dobbins (option 2)
               for depth > 0.61 m, and Churchill (option 4) at a depth of
               exactly 0.61 m. The velocity is not tested; see option 10.
            6. Melching and Flores (1999) - pool-and-riffle streams:
               flow-piecewise.
            7. Melching and Flores (1999) - channel-controlled streams:
               flow-piecewise.
            8. Tsivoglou and Neal (1976): flow-piecewise on velocity * slope.
            9. Thackston and Dawson (2001): Froude-corrected shear-velocity
               form.
            10. Covar (1976), the default. This is the "Internal" option of
               QUAL2K (QUAL2K manual v2.11, December 2008, p. 56; QUAL2Kw
               ``classHydraulics.f90:880-890``): Owens (option 3) for
               depth < 0.61 m; otherwise O'Connor and Dobbins (option 2) when
               depth > 3.45 * velocity**2.5; otherwise Churchill (option 4).

        Still water has no hydraulic reaeration with options 2 to 10. Options
        6 and 7 contain negative powers of flow or top width and are set to
        zero where the flow is zero.
    """
    validate_reaeration_options(
        "kah_20", hydraulic_reaeration_option=hydraulic_reaeration_option
    )
    if min_depth > 0.0:
        depth = np.maximum(depth, min_depth)
    velocity = abs(velocity)
    flow = abs(flow)
    slope = abs(slope)
    shear_velocity = abs(shear_velocity)
    Uw_x_S = velocity * slope
    sqrt_g_h = (9.81 * depth) ** 0.5
    # Every formula is evaluated, including those not selected, so divisions
    # by a zero depth, flow or width are expected here.
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        owens = (5.32 * velocity ** 0.67) / (depth ** 1.85)
        oconnor = (3.93 * velocity ** 0.5) / (depth ** 1.5)
        churchill = (5.026 * velocity) / (depth ** 1.67)
        pool_riffle_low = 517 * Uw_x_S ** 0.524 * np.power(flow, -0.242)
        pool_riffle_high = 596 * Uw_x_S ** 0.528 * np.power(flow, -0.136)
        channel_low = 88 * Uw_x_S ** 0.313 * depth ** -0.353
        channel_high = (
            142 * Uw_x_S ** 0.333 * depth ** -0.66
            * np.power(topwidth, -0.243)
        )
        thackston = (
            2.16 * (1 + 9 * (velocity / sqrt_g_h) ** 0.25)
            * shear_velocity / depth
        )
    # ``np.select`` returns a bare ndarray whose dim labels are lost when
    # wrapped via ``xr.DataArray(arr)`` (xarray invents anonymous ``dim_0``).
    # Reattach the per-cell dims/coords from ``depth`` so downstream
    # broadcasting against ``oxygen_dissolved`` etc. operates per cell
    # rather than producing a spurious ``cell x dim_0`` result.
    result = np.select(
        condlist=[
            hydraulic_reaeration_option == 1,
            hydraulic_reaeration_option == 2,
            hydraulic_reaeration_option == 3,
            hydraulic_reaeration_option == 4,
            (hydraulic_reaeration_option == 5) & (depth < 0.61),
            (hydraulic_reaeration_option == 5) & (depth > 0.61),
            (hydraulic_reaeration_option == 5) & (depth == 0.61),
            np.isin(hydraulic_reaeration_option, (6, 7)) & (flow == 0.0),
            (hydraulic_reaeration_option == 6) & (flow < 0.556),
            (hydraulic_reaeration_option == 6) & (flow >= 0.556),
            (hydraulic_reaeration_option == 7) & (flow < 0.556),
            (hydraulic_reaeration_option == 7) & (flow >= 0.556),
            (hydraulic_reaeration_option == 8) & (flow < 0.425),
            (hydraulic_reaeration_option == 8) & (flow >= 0.425),
            hydraulic_reaeration_option == 9,
            (hydraulic_reaeration_option == 10) & (depth < 0.61),
            (hydraulic_reaeration_option == 10)
            & (depth > 3.45 * velocity ** 2.5),
            (hydraulic_reaeration_option == 10)
            & (depth <= 3.45 * velocity ** 2.5),
        ],
        choicelist=[
            kah_20_user,
            oconnor,
            owens,
            churchill,
            owens,
            oconnor,
            churchill,
            0.0,
            pool_riffle_low,
            pool_riffle_high,
            channel_low,
            channel_high,
            31183 * velocity * slope,
            15308 * velocity * slope,
            thackston,
            owens,
            oconnor,
            churchill,
        ],
        # Reached only when an input that the option compares is NaN.
        default=np.nan,
    )
    template = _first_dataarray(
        depth,
        velocity,
        flow,
        topwidth,
        slope,
        shear_velocity,
        kah_20_user,
        hydraulic_reaeration_option,
    )
    if template is None:
        return xr.DataArray(result)
    return xr.DataArray(result, coords=template.coords, dims=template.dims)


def kaw_20(
    kaw_20_user: xr.DataArray,
    wind_speed: xr.DataArray,
    wind_reaeration_option: xr.DataArray,
    wind_input_height: float = 2.0,
    wind_shelter: "xr.DataArray | float" = 1.0,
) -> xr.DataArray:
    """Wind-driven oxygen reaeration velocity at 20 deg C.

    Args:
        kaw_20_user | m/d | user-defined wind reaeration velocity at 20 deg C
            (used when ``wind_reaeration_option == 1``).
        wind_speed | m/s | observed wind speed at ``wind_input_height``
            above the water surface. The empirical formulas below are
            calibrated against the 10 m reference height (Uw10); this
            function converts the input to Uw10 via the standard
            ``(10 / wind_input_height) ** 0.143`` power law.
        wind_reaeration_option | int | selector for the empirical formula,
            1-13 (see Notes). Another number raises ``ValueError``.
        wind_input_height | m | height (m) above the water surface at
            which ``wind_speed`` was observed. Default 2.0 m is that of v1 and the
            Fortran NSM1.
            For NOAA ASOS / METAR / GridMET / NLDAS records (standard
            anemometer at 10 m), pass ``wind_input_height=10.0`` so the
            internal Uw10 calculation does not double-count the height
            correction. ``Temperature.wind_input_height`` is the same
            setting for the heat budget.
        wind_shelter | dimensionless | per-cell wind-shelter coefficient
            (``wind_shelter_coefficient``), the same forcing the TSM wind
            function consumes. Applied to the raw wind BEFORE the height
            rescale, mirroring ``Temperature._compute_effective_wind``
            (``raw * shelter * height_factor``) and CE-QUAL-W2
            ``w2_4_unix.f90:480``. Default ``1.0`` is no shelter. Accepts
            a scalar or an ``xr.DataArray`` aligned with ``wind_speed``.

    Returns:
        m/d | wind-driven reaeration velocity at 20 deg C.

    Notes:
        Selector options (author attributions match Fortran
        ``modGlobalParam.f90:341-414`` inline comments):
            1.  User-defined (``kaw_20_user``).
            2.  Broecker et al. (1978).
            3.  Gelda et al. (1996): piecewise at ``Uw10 = 3.5 m/s``.
            4.  Banks and Herrera (1977).
            5.  Wanninkhof (1991).
            6.  Cole and Buchak (1993).
            7.  Banks (1975): piecewise at ``Uw10 = 5.5 m/s``.
            8.  Smith (1978).
            9.  Liss (1973): piecewise at ``Uw10 = 4.1 m/s``.
            10. Downing and Truesdale (1955).
            11. Kanwisher (1963).
            12. Yu et al. (1977).
            13. Weiler (1974): piecewise at ``Uw10 = 1.6 m/s``.
    """
    validate_reaeration_options(
        "kaw_20", wind_reaeration_option=wind_reaeration_option
    )
    # The formulas take the wind at 10 m, so a wind measured at 10 m is used
    # as it is.
    # Wind shelter (wind_shelter_coefficient) is applied to the raw wind
    # BEFORE the height rescale, matching the composition order in
    # Temperature._compute_effective_wind (raw * shelter * height_factor)
    # and CE-QUAL-W2 w2_4_unix.f90:480. Default wind_shelter=1.0 is a no-op.
    sheltered_wind = wind_speed * wind_shelter
    if abs(wind_input_height - 10.0) < 1e-12:
        Uw10 = sheltered_wind
    else:
        Uw10 = sheltered_wind * (10.0 / wind_input_height) ** 0.143
    # See ``kah_20`` for the same ``np.select`` dim-stripping fix; reattach
    # ``wind_speed`` dims/coords to the result.
    result = np.select(
        condlist=[
            wind_reaeration_option == 1,
            wind_reaeration_option == 2,
            (wind_reaeration_option == 3) & (Uw10 <= 3.5),
            (wind_reaeration_option == 3) & (Uw10 > 3.5),
            wind_reaeration_option == 4,
            wind_reaeration_option == 5,
            wind_reaeration_option == 6,
            (wind_reaeration_option == 7) & (Uw10 <= 5.5),
            (wind_reaeration_option == 7) & (Uw10 > 5.5),
            wind_reaeration_option == 8,
            (wind_reaeration_option == 9) & (Uw10 <= 4.1),
            (wind_reaeration_option == 9) & (Uw10 > 4.1),
            wind_reaeration_option == 10,
            wind_reaeration_option == 11,
            wind_reaeration_option == 12,
            (wind_reaeration_option == 13) & (Uw10 < 1.6),
            (wind_reaeration_option == 13) & (Uw10 >= 1.6),
        ],
        choicelist=[
            kaw_20_user,
            0.864 * Uw10,
            0.2 * Uw10,
            0.057 * Uw10 ** 2,
            0.728 * Uw10 ** 0.5 - 0.317 * Uw10 + 0.0372 * Uw10 ** 2,
            0.0986 * Uw10 ** 1.64,
            0.5 + 0.05 * Uw10 ** 2,
            0.362 * Uw10 ** 0.5,
            0.0277 * Uw10 ** 2,
            0.64 + 0.128 * Uw10 ** 2,
            0.156 * Uw10 ** 0.63,
            0.0269 * Uw10 ** 1.9,
            0.0276 * Uw10 ** 2,
            0.0432 * Uw10 ** 2,
            0.319 * Uw10,
            0.398,
            0.155 * Uw10 ** 2,
        ],
        # Reached only when the wind speed is NaN.
        default=np.nan,
    )
    template = _first_dataarray(wind_speed, kaw_20_user, wind_reaeration_option)
    if template is None:
        return xr.DataArray(result)
    return xr.DataArray(result, coords=template.coords, dims=template.dims)


def ka_tc(
    kah_20: xr.DataArray,
    kaw_20: xr.DataArray,
    kah_theta: xr.DataArray,
    kaw_theta: xr.DataArray,
    T_water_C: xr.DataArray,
    depth: xr.DataArray,
    min_depth: float = 0.0,
) -> xr.DataArray:
    """Effective oxygen reaeration coefficient, temperature-corrected.

    Combines the temperature-corrected hydraulic rate (1/d) and the
    temperature-corrected wind-driven velocity (m/d, divided by depth to
    yield 1/d) into a single overall reaeration coefficient. Both
    components are corrected via the van't Hoff form of the Arrhenius
    equation against their respective ``theta`` factors.

    Args:
        kah_20 | 1/d | hydraulic reaeration rate at 20 deg C.
        kaw_20 | m/d | wind reaeration velocity at 20 deg C.
        kah_theta | dimensionless | Arrhenius theta for ``kah``.
        kaw_theta | dimensionless | Arrhenius theta for ``kaw``.
        T_water_C | deg C | water temperature.
        depth | m | average water depth in cell.
        min_depth | m | lower limit on ``depth`` in ``kaw_tc / depth``. The
            default ``0.0`` means no limit. Pass the same value to ``kah_20``,
            because a limit here does not change a ``kah_20`` that is already
            computed.

    Returns:
        1/d | overall temperature-corrected reaeration coefficient.
    """
    if min_depth > 0.0:
        depth = np.maximum(depth, min_depth)
    kah_tc = arrhenius_correction(T_water_C, kah_20, kah_theta)
    kaw_tc = arrhenius_correction(T_water_C, kaw_20, kaw_theta)
    return kaw_tc / depth + kah_tc


def mean_exchange_rate(
    k: ArrayLike,
    c_sat: ArrayLike,
    c: ArrayLike,
    source: ArrayLike,
    dt_days: float,
    dissolved_fraction: ArrayLike = 1.0,
) -> ArrayLike:
    """Mean rate of gas exchange with the air over one time step (mg/L/d).

    Over the step the gas follows ``dc/dt = k * (c_sat - f * c) + S``, where
    ``S`` is the sum of all other sources and sinks, constant over the step,
    and ``f`` is ``dissolved_fraction``. The solution is

    ``c_new = c_eq + (c - c_eq) * exp(-k * f * dt)``,
    ``c_eq = (c_sat + S / k) / f``.

    The exchange is the part of the change that ``S`` does not supply, so
    ``c + (exchange + S) * dt`` is ``c_new``. With ``x = k * f * dt`` and
    ``p = (1 - exp(-x)) / x``, this function returns

    ``exchange = p * k * (c_sat - f * c) - (1 - p) * S``.

    This form has no division by ``k``. For ``k = 0`` it gives 0, and the
    change is ``S * dt``. The steady concentration is ``c_eq`` for any step.

    The rate is at most ``k * c_sat``, its value at ``c = 0``. This limit acts
    only when ``S`` is a sink that would take ``c_new`` below 0.

    Args:
        k | 1/d | gas exchange coefficient. A value that is not finite (a cell
            without water) gives a rate that is not finite.
        c_sat | mg/L | concentration in equilibrium with the air.
        c | mg/L | concentration at the start of the step.
        source | mg/L/d | sum of the other sources and sinks.
        dt_days | d | time step.
        dissolved_fraction | unitless | part of ``c`` that exchanges with the
            air. It is 1 except for DIC, of which only free CO2 exchanges.

    Returns:
        mg/L/d | positive into the water.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        x = k * dissolved_fraction * dt_days
        # Both parts are computed directly, because 1 - p loses digits when x
        # is small and p = 1 - (1 - p) loses them when x is large.
        p = xr.where(x > 0.0, -np.expm1(-x) / x, 1.0)
        one_minus_p = xr.where(x > 0.0, (x + np.expm1(-x)) / x, 0.0)
        exchange = (
            p * k * (c_sat - dissolved_fraction * c)
            - one_minus_p * source
        )
        return np.minimum(exchange, k * c_sat)


def warn_missing_reaeration_inputs(process, registry) -> None:
    """Warn once about inputs of the selected formulas that nobody supplied.

    An input counts as supplied when it is in ``registry``, was given in the
    ``parameters`` of the process, or came from another process through
    ``parameters.shared.share_parameters``. Otherwise the process uses the
    default in ``parameters/global_vars.py``, which is an example value.

    Args:
        process: ``DOX``, ``N2`` or ``Carbon``.
        registry: Object that supports ``name in registry``.
    """
    if getattr(process, "_reaeration_inputs_checked", False):
        return
    process._reaeration_inputs_checked = True
    given = set(getattr(process, "user_parameters", {})) | set(
        getattr(process, "shared_user_parameters", ())
    )
    for option_name, table in (
        ("hydraulic_reaeration_option", HYDRAULIC_REAERATION_INPUTS),
        ("wind_reaeration_option", WIND_REAERATION_INPUTS),
    ):
        option = getattr(process, option_name)
        needed: list[str] = []
        for number in np.unique(np.asarray(option)):
            needed += [n for n in table[int(number)] if n not in needed]
        missing = [n for n in needed if n not in registry and n not in given]
        if missing:
            logger.warning(
                "%s: %s = %s needs %s, which the model does not supply. The "
                "default is used in every cell: %s. Supply the variable or "
                "set it in the parameters of %s.",
                process.process_name(),
                option_name,
                option,
                " and ".join(missing),
                ", ".join(
                    f"{n} = {getattr(process, n)} {_INPUT_UNITS[n]}"
                    for n in missing
                ),
                process.process_name(),
            )


def warn_unused_pressure(process, pressure_mb) -> None:
    """Warn once when ``pressure_mb`` was set but another pressure is used.

    ``atmospheric_pressure`` in the registry takes precedence over the
    parameter ``pressure_mb``.

    Args:
        process: ``DOX`` or ``N2``.
        pressure_mb | mb | ``atmospheric_pressure`` from the registry.
    """
    if getattr(process, "_pressure_checked", False):
        return
    process._pressure_checked = True
    given = getattr(process, "user_parameters", {}).get("pressure_mb")
    if given is not None and not np.allclose(
        np.asarray(pressure_mb, dtype=float), given, equal_nan=True
    ):
        logger.warning(
            "%s: the parameter pressure_mb = %s is not used, because the "
            "variable 'atmospheric_pressure' is supplied and takes "
            "precedence. Remove that variable to use the parameter.",
            process.process_name(),
            given,
        )


def warn_no_reaeration(process, ka, depth) -> None:
    """Warn once when a wet cell has no exchange of gas with the air.

    Args:
        process: ``DOX``, ``N2`` or ``Carbon``.
        ka | 1/d | total reaeration coefficient.
        depth | m | water depth. Cells with depth above 0 are wet.
    """
    if getattr(process, "_no_reaeration_warned", False):
        return
    ka_values, depth_values = np.broadcast_arrays(
        np.asarray(ka, dtype=float), np.asarray(depth, dtype=float)
    )
    without = (depth_values > 0.0) & ~(ka_values > 0.0)
    if not without.any():
        return
    process._no_reaeration_warned = True
    cause = (
        "hydraulic_reaeration_option == 1 with kah_20_user == 0.0 gives no "
        "hydraulic reaeration"
        if (
            np.all(np.asarray(process.hydraulic_reaeration_option) == 1)
            and np.all(np.asarray(process.kah_20_user) == 0.0)
        )
        else "the hydraulic formula gives zero in still water, and a missing "
        "input gives no value"
    )
    logger.warning(
        "%s: the reaeration coefficient is zero or missing in %d of %d wet "
        "cells (first: cell %d), so no gas is exchanged with the air there; "
        "%s. hydraulic_reaeration_option is %s and wind_reaeration_option is "
        "%s. For still water select a wind option from 2 to 13 and supply "
        "wind_speed. This message is given once.",
        process.process_name(),
        int(without.sum()),
        int((depth_values > 0.0).sum()),
        int(np.flatnonzero(without.ravel())[0]),
        cause,
        process.hydraulic_reaeration_option,
        process.wind_reaeration_option,
    )
