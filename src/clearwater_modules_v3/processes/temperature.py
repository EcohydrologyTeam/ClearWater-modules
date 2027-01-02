"""v3 Temperature process (Temperature Simulation Module).

Energy-balance water temperature with the ``Process`` framework,
``ProcessFactory`` registration, a per-process ``time_step`` and
YAML-driven configuration. The heat budget is linearized and solved exactly
over each step, so the step is stable at any depth and time step.

Four settings limit the temperature change:

- ``minimum_water_temperature`` (default 0.0 deg C): the water does not
  become colder. ``None`` disables it.
- ``dTdt_max_per_hour`` (default infinity, disabled): cap on the rate of
  temperature change in deg C/hour. This is an optional stability measure
  with no published source.
- ``q_net_depth_ramp_ref`` (default 0.0 m, disabled): the net flux is scaled
  by ``min(1, depth / q_net_depth_ramp_ref)``. This is an optional stability
  measure with no published source.
- ``q_net_depth_skip_threshold`` (default 0.0 m, disabled): no heat
  exchange in cells thinner than the threshold.

A cell with no water keeps its water and sediment temperatures.

References:
    Zhang, Z. and B.E. Johnson (2016), *Aquatic Nutrient Simulation Modules
    (NSMs) Developed for Hydrologic and Hydraulic Models*, ERDC/EL TR-16-1.
    https://erdc-library.erdc.dren.mil/server/api/core/bitstreams/81b728f8-87a7-4ef8-e053-411ac80adeb3/content
"""

from datetime import datetime, timedelta
from typing import TYPE_CHECKING, NamedTuple
import warnings

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import (
    DataArrayVariable,
    FloatVariable,
    VariableRegistry,
)

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils import constants, conversions

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


class _HeatStep(NamedTuple):
    """One step of the heat budget, one value per cell.

    Attributes:
        change: Change of water temperature (deg C), after the depth ramp,
            the thin-water skip and the rate cap.
        ramp: Factor of the depth ramp, 0 in skipped cells (unitless).
        clip_ratio: Change after the rate cap divided by the change before
            it, in [0, 1] (unitless).
        components: Fluxes of :py:meth:`Temperature.flux_components`, as means
            over the step (W/m2), before the ramp, the skip and the cap.
        slopes: Change of each flux with water temperature (W/m2/deg C).
        mean_change: Mean over the step of the water temperature minus its
            value at the start (deg C), before the cap.
    """

    change: ArrayLike
    ramp: ArrayLike
    clip_ratio: ArrayLike
    components: dict
    slopes: dict
    mean_change: ArrayLike


class Temperature(Process):
    """Energy-balance water temperature kinetics.

    Implements the full energy balance of Zhang and Johnson (2016), *Aquatic
    Nutrient Simulation Modules (NSMs) Developed for Hydrologic and Hydraulic
    Models*, ERDC/EL TR-16-1, section 2.1. The energy budget sums atmospheric longwave,
    upwelling longwave, latent heat, sensible heat, sediment heat exchange
    and solar radiation.

    ``solar_radiation`` (W/m2) is the net shortwave flux that enters the
    water. No reflection at the water surface is applied here, so measured
    or modeled incident radiation must be reduced by the surface albedo
    before it is supplied.

    Ice is outside the scope of this module: no ice forms, and there is no
    latent heat of freezing or melting. In freezing weather the water stays at
    ``minimum_water_temperature``. The heat that this limit withholds from the
    cooling is added up in ``minimum_temperature_heat`` (J in each cell, zero
    at the start of a run and of a restart), and is saved when a variable of
    that name is registered. It is counted after the limit on the rate of
    change, so cooling that ``dTdt_max_per_hour`` removes is not in it. The
    sediment keeps its own heat exchange with the water, calculated before
    the lowest temperature is applied.

    **Time step.** The net flux is linearized about the water temperature
    ``T`` at the start of the step, ``q_net(T + s) = q_net(T) - K s``, with
    the surface heat exchange coefficient ``K = -d(q_net)/dT`` (W/m2/deg C)
    from the derivative of every term, including the sediment
    (:py:meth:`_flux_slopes`). This is the linearization of the equilibrium
    temperature method, ``dT/dt = K (Te - T) / (rho_w cp h)`` (equation 2.17
    of ERDC/EL TR-16-1), with the weather and the sediment temperature
    constant over the step, and ``Te = T + q_net / K``. Its solution is::

        x = K dt / (rho_w cp h)
        T(t + dt) = T + q_net dt / (rho_w cp h) * (1 - exp(-x)) / x

    with the depth ``h`` (m), the density ``rho_w`` (kg/m3) and the specific
    heat ``cp`` (J/kg/deg C). As ``x`` goes to 0 this is the explicit step
    ``T + q_net dt / (rho_w cp h)``. For a large ``x`` the water reaches the
    equilibrium temperature within the step, which is what shallow water
    does. The result is stable for any ``x``, so no warning is given for a
    long step. Changes of the weather within a step are not resolved.

    The losses grow faster than linearly with temperature, so the tangent at
    ``T`` can take warming water past the temperature where ``q_net`` is
    zero. Where the net flux changes sign over the step, the step is repeated
    with the mean slope between the start and the end
    (:py:meth:`_solve_heat_budget`), which ends before that temperature.

    ``K`` can be zero or negative only with the stability function
    (``use_richardson_stability``), where warming water makes the air less
    stable and increases the heat that it receives from the air. There is no
    equilibrium temperature on the tangent then, and the step is explicit.
    The same test of the sign keeps it from passing the equilibrium.

    **Saved fluxes** are means over the step. ``q_net * area * dt`` is the
    heat that the water gained, and the sediment gains exactly the heat that
    the mean ``q_sediment`` takes from the water.

    The sources of the linearization are:

    * Thomann, R.V., and J.A. Mueller (1987), *Principles of Surface Water
      Quality Modeling and Control*, section 9.4: equations 9.8 and 9.9 give
      the heat balance with the exchange coefficient ``K`` and the equilibrium
      temperature, after Edinger, Brady and Geyer (1974), and equation 9.21
      gives the exponential solution of that linear balance.
    * Edinger, J.E. (2002), *Waterbody Hydrodynamic and Water Quality
      Modeling*, ASCE Press, chapter 11: equation 11.9 gives the net surface
      heat exchange as ``-CSHE (Tw - Teq)``, with the coefficient of surface
      heat exchange and the equilibrium temperature of Edinger, Brady and
      Geyer (1974).
    * ERDC/EL TR-16-1, section 2.2, which cites Edinger, Brady and Geyer
      (1974) and Thomann and Mueller (1987).
    * Ryan, P.J., and D.R.F. Harleman (1973), *An Analytical and Experimental
      Study of Transient Cooling Pond Behavior*, Report 161, R.M. Parsons
      Laboratory, MIT, section 2.9, which cites Edinger and Geyer (1965).
    * Bowie, G.L., and others (1985), *Rates, Constants, and Kinetics
      Formulations in Surface Water Quality Modeling*, 2nd ed.,
      EPA/600/3-85/040, section 2.4.7. ``K`` "varies with the surface
      temperature and thus should be recalculated as the water temperature
      changes".
    * CE-QUAL-W2 manual (version 4.5, Part 2, eq. 4-32), where it is an
      alternative to the sum of the separate terms.

    Differences from the Fortran ``modTemperature.f90`` of HEC-RAS:

    * The latent heat of vaporization, ``2499999 - 2385.74 * T``, uses the
      temperature in deg C. The Fortran applies it to K, which gives 1.80
      instead of 2.45 MJ/kg at 20 deg C.
    * 0 deg C is 273.15 K; the Fortran adds 273.16.
    * The stability function is off by default (``Richardson_option`` is
      ``.true.`` in the Fortran). For stable air both use
      ``(1 + 34 Ri)^-0.80``; equation 2.14d of the report prints a minus
      sign, which has no real value for ``Ri > 1/34``.
    * The wind coefficients have the defaults of Brady, Graves and Geyer
      (4.59, 0.2295, 2) instead of 1, 1 and 1, and the wind is converted to
      the height they apply to (7 m) and can be reduced for shelter here.
    * The lowest water temperature (``minimum_water_temperature``) is not in
      the Fortran or the report. It is on by default. The limit on the rate
      of change (``dTdt_max_per_hour``) and the flux reduction in shallow
      water (``q_net_depth_ramp_ref``) are not in them either, and are off.
    * Where the iteration for the equilibrium temperature does not converge,
      it is finished by bisection.
    """

    # Brutsaert (1982) saturation-vapor-pressure polynomial coefficients.
    # See "Evaporation into the Atmosphere", p42.
    __A0 = 6984.505294
    __A1 = -188.903931
    __A2 = 2.133357675
    __A3 = -1.288580973e-2
    __A4 = 4.393587233e-5
    __A5 = -8.023923082e-8
    __A6 = 6.136820929e-11

    # Largest number of repetitions of a step that passes the equilibrium
    # temperature (:py:meth:`_solve_heat_budget`). One is enough without the
    # stability function.
    _MAX_REPETITIONS = 20

    variables = [
        "water_temperature",
        "wetted_surface_area",
        "volume",
        "cloudiness",
        "air_temperature",
        "solar_radiation",
        "wind_speed",
        "atmospheric_pressure",
        "atmospheric_vapor_pressure",
        "sediment_temperature",
        "sediment_thickness",
    ]
    optional_variables = (
        "wind_shelter_coefficient",
    )

    # Limits for ``run``: (lowest, highest, unit). They are wider than any
    # value in nature, and are there to find inputs in the wrong unit, such as
    # a pressure in atm, a temperature in K or a cloud cover in percent.
    __INPUT_LIMITS = {
        "water_temperature": (-60.0, 100.0, "deg C"),
        "cloudiness": (0.0, 1.0 + 1e-6, "(a fraction)"),
        "air_temperature": (-100.0, 70.0, "deg C"),
        "solar_radiation": (-50.0, 2000.0, "W/m2"),
        "wind_speed": (0.0, 120.0, "m/s"),
        "atmospheric_pressure": (300.0, 1100.0, "mb"),
        "atmospheric_vapor_pressure": (0.0, 100.0, "mb"),
        "sediment_temperature": (-60.0, 100.0, "deg C"),
    }

    # State this process writes. The wet mask in ``Model`` applies to these
    # names only, so the forcing inputs stay valid in dry cells.
    output_variables = [
        "water_temperature",
        "sediment_temperature",
    ]

    def __init__(
        self,
        wind_a: float = 4.59,
        wind_b: float = 0.2295,
        wind_c: float = 2.0,
        sediment_density: ArrayLike = 1600.0,
        sediment_specific_heat: float = 1673.0,
        air_diffusivity_ratio: float = 1.0,
        sediment_diffusivity: float = 0.0432,
        time_step: timedelta = timedelta(minutes=5),
        use_sediment_temperature: bool = True,
        *,
        wind_input_height: float = 2.0,
        wind_function_height: float = 7.0,
        surface_z0: float = 0.001,
        wind_shelter: float = 1.0,
        evolve_sediment_temperature: bool = True,
        q_net_depth_ramp_ref: float = 0.0,
        q_net_depth_skip_threshold: float = 0.0,
        dTdt_max_per_hour: float = float("inf"),
        use_richardson_stability: bool = False,
        minimum_water_temperature: float | None = 0.0,
    ) -> None:
        """Initialize the temperature process.

        The arguments after ``use_sediment_temperature`` are keyword-only.

        Args:
            wind_a, wind_b, wind_c: Coefficients of the wind function
                ``f(W) = (a + b * W^c) / 1e6``, with W and f in m/s and
                W at ``wind_function_height``. :py:meth:`wind_function`
                multiplies it by the stability function.

                The defaults are the function of Brady, Graves and Geyer
                (1969), ``9.2 + 0.46 W^2`` in W/m2/mmHg, in the units used
                here. CE-QUAL-W2 has the same defaults, ``AFW = 9.2``,
                ``BFW = 0.46`` and ``CFW = 2``, and computes
                ``q_latent = (AFW + BFW * W^CFW) * (e_s - e_a)`` with the
                vapor pressures in mmHg (``heat-exchange.f90``, entry
                ``SURFACE_TERMS``). This module computes
                ``q_latent = 0.622 / P * Lv * rho_w * (a + b * W^c) / 1e6
                * (e_s - e_a)`` with P and the vapor pressures in mb.
                Setting the two equal gives::

                    a = AFW / 1.33322 * 1e6 * P / (0.622 * Lv * rho_w)
                      = 9.2 / 1.33322 * 1e6 * 1013.25
                        / (0.622 * 2.45228e6 * 998.207)
                      = 4.59
                    b = a * BFW / AFW = 4.59 * 0.05 = 0.2295

                with 1.33322 mb per mmHg, the standard sea-level pressure
                P = 1013.25 mb, and at 20 deg C the latent heat
                Lv = 2.45228e6 J/kg (:py:meth:`latent_heat_vaporization`)
                and water density rho_w = 998.207 kg/m3
                (:py:meth:`water_density`). Between 0 and 30 deg C the
                converted ``a`` ranges from 4.50 to 4.65. The CE-QUAL-W2
                form has no pressure term, so at 800 mb these defaults give
                1.27 times its latent heat.

                CE-QUAL-W2 has no stability function, and by default none is
                applied here. With ``use_richardson_stability=True`` the
                coefficients are multiplied by up to 12.3 in light wind over water warmer
                than the air, or when the air is dry. For 20 deg C water
                and air and a vapor pressure of 10 mb, the latent heat at
                0.5 m/s is 575 W/m2 with the stability function and
                94 W/m2 without it.

                ``wind_a`` and ``wind_b`` belong to one exponent and one wind
                height. When ``wind_c`` is changed, set all three, and set
                ``wind_function_height`` to the height they were fitted for.
                ``wind_c`` must be in (0, 3]; values other than 1 and 2 give
                a warning.
            sediment_density: Sediment bulk density (kg/m3).
            sediment_specific_heat: Sediment specific heat (J/kg/C).
            air_diffusivity_ratio: Sensible-heat diffusivity ratio
                (unitless).
            sediment_diffusivity: Sediment thermal diffusivity (m2/day).
                The default 0.0432 is the ``alphas`` default of the Fortran
                ``modTemperature.f90`` and of v1
                ``clearwater_modules.tsm.constants``.
            time_step: Substep length.
            use_sediment_temperature: If False, there is no sediment heat
                exchange and sediment temperature does not change.
            evolve_sediment_temperature: If True, sediment temperature is a
                state: it starts from the supplied ``sediment_temperature``
                at the start time (one value, one value per cell, or a time
                series) and changes each substep by
                ``dTsed/dt = alphas / (0.5 * h2^2) * (T_water - T_sed)``,
                so the water and the sediment exchange equal amounts of
                heat. If False, the supplied values are used at every step,
                which is the way to prescribe a measured time series.
            wind_input_height: Height above the water (m) at which
                ``wind_speed`` was measured. Use 10.0 for standard 10 m
                weather-station wind.
            wind_function_height: Height above the water (m) of the wind in
                the wind function. The supplied wind is converted to it with
                the log law, ``U_f / U_z = ln(f / z0) / ln(z / z0)``. A 2 m
                wind is multiplied by 1.165 to give the 7 m wind. Martin and
                McCutcheon (1999, eq. 92, p. 379) give the same law, after
                Adams and others (1975).

                The sources of the default coefficients differ on the height:

                * 7 m, the default here: Thomann and Mueller (1987, eq. 9.6
                  and 9.12),
                  Chapra (1997, eq. 30.22) and the QUAL2K documentation
                  (Chapra, Pelletier and Tao, 2008).
                  Equation 2.19 of ERDC/EL TR-16-1, for the
                  equilibrium temperature, uses the same coefficients at 7 m.
                * 2 m: the CE-QUAL-W2 manual (version 4.5, Part 2, eq. 4-28)
                  and code. Set 2.0 to follow CE-QUAL-W2.
                * Not specified: Ryan and Harleman (1973, pp. 60-61), who
                  report that Brady, Graves and Geyer measured the wind at
                  5, 18 and 22 ft (1.5, 5.5 and 6.7 m) and did not convert it
                  to one height.

                References:

                * Brady, D.K., W.L. Graves, and J.C. Geyer (1969),
                  *Surface heat exchange at power plant cooling
                  lakes*, Cooling Water Discharge Research Project
                  Report 5, Edison Electric Institute, New York. Cited from
                  the sources below.
                * Chapra, S.C. (1997), *Surface Water-Quality Modeling*,
                  McGraw-Hill, New York.
                * Chapra, S.C., G.J. Pelletier, and H. Tao (2008), *QUAL2K:
                  A Modeling Framework for Simulating River and Stream Water
                  Quality, Version 2.11: Documentation and Users Manual*.
                * Ryan, P.J., and D.R.F. Harleman (1973), *An Analytical and
                  Experimental Study of Transient Cooling Pond Behavior*,
                  Report 161, R.M. Parsons Laboratory, MIT.
                * Thomann, R.V., and J.A. Mueller (1987), *Principles of
                  Surface Water Quality Modeling and Control*,
                  HarperCollins, New York.
                * Martin, J.L., and S.C. McCutcheon (1999), *Hydrodynamics
                  and Transport for Water Quality Modeling*, CRC Press,
                  Boca Raton.
            surface_z0: Roughness length of the water surface (m) in that
                conversion.
            wind_shelter: Factor applied to ``wind_speed`` for canopy or
                topographic shelter (unitless); 1.0 is no shelter. A
                registered ``wind_shelter_coefficient`` variable replaces
                it, for example to give one value per cell.
            q_net_depth_ramp_ref: Reference depth (m) of the thin-water
                flux ramp: water shallower than this heats and cools as if it
                had this depth. It is an optional stability measure with no
                published source. ``0.0``, the default, disables it.
            q_net_depth_skip_threshold: Depth (m) below which there is no
                heat exchange with the air or the sediment. ``0.0``
                disables it.
            dTdt_max_per_hour: Largest rate of change of water temperature
                (deg C/hour). It is an optional stability measure with no
                published source. ``float("inf")``, the default, disables it.
            use_richardson_stability: Multiply the latent and sensible heat
                by the stability function of the bulk Richardson number
                (True) or by 1 (False, the default). CE-QUAL-W2, which has
                the same wind coefficients, has no stability function. The
                option is ``Richardson_option`` of the Fortran
                ``modTemperature.f90``, whose default is ``.true.``.
                See :py:meth:`_stability_function`.
            minimum_water_temperature: Lowest water temperature (deg C). The
                default 0.0 is the freezing point of fresh water; saline
                water needs a lower value. Colder water, from the heat budget
                or from transport, is set to this value. ``None`` disables
                the limit.
        """
        self.wind_a = wind_a
        self.wind_b = wind_b
        self.wind_c = wind_c
        self.wind_input_height = wind_input_height
        self.wind_function_height = wind_function_height
        self.surface_z0 = surface_z0
        self.wind_shelter = wind_shelter
        # Set by ``run`` when ``wind_shelter_coefficient`` is registered;
        # None selects the scalar ``self.wind_shelter``.
        self._cached_shelter: ArrayLike | None = None
        self.sediment_density = sediment_density
        self.sediment_specific_heat = sediment_specific_heat
        self.air_diffusivity_ratio = air_diffusivity_ratio
        self.sediment_diffusivity = sediment_diffusivity
        self.use_sediment_temperature = use_sediment_temperature
        self.evolve_sediment_temperature = evolve_sediment_temperature
        self.q_net_depth_ramp_ref = q_net_depth_ramp_ref
        self.q_net_depth_skip_threshold = q_net_depth_skip_threshold
        self.dTdt_max_per_hour = dTdt_max_per_hour
        self.use_richardson_stability = bool(use_richardson_stability)
        self.minimum_water_temperature = minimum_water_temperature
        # Heat (J in each cell) that the limit has withheld since the start of
        # the run; 0.0 until it acts.
        self.minimum_temperature_heat: ArrayLike = 0.0
        self._minimum_temperature_warned = False

        if minimum_water_temperature is not None and not np.isfinite(
            minimum_water_temperature
        ):
            raise ValueError(
                f"minimum_water_temperature must be finite (deg C), or None to "
                f"disable it; got {minimum_water_temperature!r}"
            )

        if not (np.isfinite(q_net_depth_ramp_ref) and q_net_depth_ramp_ref >= 0.0):
            raise ValueError(
                f"q_net_depth_ramp_ref must be >= 0.0 and finite (set 0.0 to disable); "
                f"got {q_net_depth_ramp_ref!r}"
            )
        if not (np.isfinite(q_net_depth_skip_threshold) and q_net_depth_skip_threshold >= 0.0):
            raise ValueError(
                f"q_net_depth_skip_threshold must be >= 0.0 and finite (set 0.0 to disable); "
                f"got {q_net_depth_skip_threshold!r}"
            )
        # ``> 0.0`` accepts +inf, which disables the cap, and rejects NaN.
        if not (dTdt_max_per_hour > 0.0):
            raise ValueError(
                f"dTdt_max_per_hour must be > 0.0 (set float('inf') to disable); "
                f"got {dTdt_max_per_hour!r}"
            )

        if not (0.0 < wind_c <= 3.0):
            raise ValueError(
                f"wind_c must be in (0.0, 3.0]; got {wind_c!r}"
            )
        if wind_c not in (1.0, 2.0):
            warnings.warn(
                f"wind_c = {wind_c} is outside the values supported by "
                f"the Edinger family of wind-function parameterisations. "
                f"CE-QUAL-W2 explicitly defaults to CFW = 2.0 and "
                f"supports CFW = 1.0; the v3 default is c = 2.0. "
                f"QUAL2K's Brady-Graves-Geyer default is also c = 2.0. "
                f"Other values are flagged as 'CFW not determined' "
                f"(W2 heat-exchange.f90:78). Coefficient `b` is "
                f"unit-coupled to `c`; using a non-standard exponent "
                f"without re-calibrating `b` will produce unphysical "
                f"heat fluxes.",
                UserWarning,
                stacklevel=2,
            )

        # The log-law factor ``log(function_height / z0) /
        # log(input_height / z0)`` is finite and positive only for z0 below
        # both heights.
        if not (np.isfinite(wind_input_height) and wind_input_height > 0.0):
            raise ValueError(
                f"wind_input_height must be > 0.0 and finite (m); "
                f"got {wind_input_height!r}"
            )
        if not (np.isfinite(wind_function_height) and wind_function_height > 0.0):
            raise ValueError(
                f"wind_function_height must be > 0.0 and finite (m); "
                f"got {wind_function_height!r}"
            )
        if not (np.isfinite(surface_z0) and surface_z0 > 0.0):
            raise ValueError(
                f"surface_z0 must be > 0.0 and finite (m); "
                f"got {surface_z0!r}"
            )
        if surface_z0 >= wind_input_height:
            raise ValueError(
                f"surface_z0 must be strictly less than wind_input_height; "
                f"got z0 = {surface_z0!r}, input_height = "
                f"{wind_input_height!r}. The log-law correction "
                f"log(function_height/z0) / log(input_height/z0) requires "
                f"z0 < input_height for both logarithms to be finite and "
                f"positive."
            )
        if surface_z0 >= wind_function_height:
            raise ValueError(
                f"surface_z0 must be strictly less than wind_function_height; "
                f"got z0 = {surface_z0!r}, wind_function_height = "
                f"{wind_function_height!r}."
            )

        if not (np.isfinite(wind_shelter) and wind_shelter > 0.0):
            raise ValueError(
                f"wind_shelter must be > 0.0 and finite (set 1.0 for "
                f"no sheltering); got {wind_shelter!r}"
            )
        if wind_shelter > 1.0:
            warnings.warn(
                f"wind_shelter = {wind_shelter} is greater than 1.0. "
                f"CE-QUAL-W2 manual typical range is 0.3-1.0 "
                f"(0.3 heavy shelter, 1.0 no shelter). Values above "
                f"1.0 correspond to wind acceleration (e.g., funneled "
                f"flow) and are physically unusual; verify this is "
                f"intended.",
                UserWarning,
                stacklevel=2,
            )

        # The state at the start time is the initial condition, so the first
        # call to ``run`` changes nothing. ``Riverine`` does the same, which
        # keeps heat exchange and transport on the same time levels.
        self.__skip_first_time_step = True

        Process.__init__(self, time_step)

    @ProcessFactory.register("temperature")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "Temperature":
        return Temperature(**config)

    # ---------- initialization ----------

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Set up sediment temperature as a state with one value per cell.

        The supplied ``sediment_temperature`` can be a constant, a time
        series or an array on the mesh. None of these can carry a state that
        changes in every cell, so the value at the start time is copied into
        a new array that ``run`` updates. The supplied data are not changed.

        With ``evolve_sediment_temperature=False`` or
        ``use_sediment_temperature=False`` the supplied variable is left as
        it is.

        A host model can run this process with a registry that holds plain
        arrays and has no ``get_variable``, and with a ``model`` that has no
        ``start_time``. ``run`` then replaces the array of the registry at
        each step, which already keeps one value per cell, so nothing is set
        up here.
        """
        self.minimum_temperature_heat = 0.0
        self._minimum_temperature_warned = False

        if not (self.use_sediment_temperature and self.evolve_sediment_temperature):
            return
        needed = ("sediment_temperature", "sediment_thickness", "water_temperature")
        if any(name not in registry for name in needed):
            # ``Model`` reports inputs that have no provider.
            return

        start_time = getattr(model, "start_time", None)
        try:
            variable = registry.get_variable("sediment_temperature")
        except (AttributeError, KeyError):
            variable = None
        if start_time is None or variable is None:
            return

        supplied = variable.get_data()
        initial = registry.get_at_time("sediment_temperature", start_time)
        water_temperature = registry.get_at_time("water_temperature", start_time)

        time_dimension = variable.time_dimension
        if time_dimension in getattr(supplied, "dims", ()):
            changes = supplied != supplied.isel({time_dimension: 0})
            if bool((changes & supplied.notnull()).any()):
                warnings.warn(
                    "sediment_temperature varies in time, but with "
                    "evolve_sediment_temperature=True only its value at the "
                    "start time is used, as the initial condition. Set "
                    "evolve_sediment_temperature=False to prescribe the "
                    "series.",
                    UserWarning,
                    stacklevel=2,
                )

        self._check_sediment_time_step(
            registry.get_at_time("sediment_thickness", start_time)
        )

        if np.ndim(water_temperature) == 0:
            state = FloatVariable(float(initial))
        else:
            values = np.broadcast_to(
                np.asarray(initial, dtype=float), water_temperature.shape
            ).copy()
            state = DataArrayVariable(
                xr.DataArray(
                    values, dims=water_temperature.dims, name="sediment_temperature"
                ),
                time_dimension=None,
                space_dimension=list(water_temperature.dims),
            )
        registry.register("sediment_temperature", state, overwrite=True)

    def _check_sediment_time_step(self, sediment_thickness: ArrayLike) -> None:
        """Raise if the time step is too long for the sediment layer.

        The explicit update of sediment temperature has the time scale
        ``tau = 0.5 * h2^2 / alphas``. For a step longer than ``tau`` the
        sediment passes the water temperature it is relaxing toward, and for
        a step longer than ``2 * tau`` the error grows without limit.
        """
        dt_days = self.time_step_seconds / 86400.0
        thinnest_allowed = np.sqrt(2.0 * self.sediment_diffusivity * dt_days)
        thickness = np.asarray(sediment_thickness, dtype=float)
        too_thin = (thickness > 0.0) & (thickness < thinnest_allowed)
        if np.any(too_thin):
            thinnest = float(thickness[too_thin].min())
            tau = 0.5 * thinnest**2 / self.sediment_diffusivity * 86400.0
            raise ValueError(
                f"sediment_thickness = {thinnest:.4g} m is too thin for the "
                f"temperature time step of {self.time_step_seconds:g} s: the "
                f"sediment temperature update is stable only up to "
                f"0.5 * thickness^2 / sediment_diffusivity = {tau:.4g} s. Use "
                f"a time step of at most {tau:.4g} s, a sediment_thickness of "
                f"at least {thinnest_allowed:.4g} m, or "
                f"evolve_sediment_temperature=False."
            )

    def inputs_to_check(self) -> tuple[str, ...]:
        """None, because ``run`` checks the values of its inputs itself."""
        return ()

    def _check_inputs(
        self, time: datetime, has_water: ArrayLike, inputs: dict[str, ArrayLike]
    ) -> None:
        """Raise if an input is missing or out of range in a cell with water.

        A missing value would make the water temperature NaN for the rest of
        the run, and ``Riverine`` would carry the NaN to other cells.
        """
        for name, value in inputs.items():
            low, high, unit = self.__INPUT_LIMITS.get(
                name, (-np.inf, np.inf, "")
            )
            valid = (value >= low) & (value <= high)  # False for NaN
            if np.all(valid):
                continue
            bad = np.asarray(has_water & np.logical_not(valid))
            if not bad.any():
                continue

            first = tuple(int(i) for i in np.argwhere(bad)[0])
            values = np.asarray((xr.zeros_like(has_water, dtype=float) + value)
                                if isinstance(has_water, xr.DataArray)
                                else np.broadcast_to(value, bad.shape))
            where = f" in {int(bad.sum())} of {int(np.sum(has_water))} cells with water"
            if first:
                where += f", first at index {first if len(first) > 1 else first[0]}"
            if np.isnan(values[first]):
                raise ValueError(
                    f"Temperature: {name} is missing (NaN) at {time}{where}."
                )
            raise ValueError(
                f"Temperature: {name} is {values[first]:g} at {time}{where}. "
                f"It must be from {low:g} to {high:g} {unit}. Check the unit "
                f"of the input."
            )

    # ---------- hotstart hooks ----------

    def to_hotstart(self) -> dict:
        """Snapshot process-internal state for a hotstart save.

        Returns the keys this process owns inside the hotstart dataset's
        ``attrs`` mapping. All other state is in the registry.
        """
        return {
            "temperature.skip_first_time_step": bool(self.__skip_first_time_step),
        }

    def from_hotstart(self, state: dict) -> None:
        """Restore process-internal state from a hotstart save.

        ``Model`` does not run any process at the start time of a restart, so
        the first call to ``run`` is a full step. A value saved in ``state``
        is used when present; the default is to not skip.
        """
        self.__skip_first_time_step = bool(
            state.get("temperature.skip_first_time_step", False)
        )

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run one TSM substep at ``time``, updating ``water_temperature``.

        Raises:
            ValueError: If an input is missing or outside its possible range
                in a cell with water.
        """

        if self.__skip_first_time_step:
            self.__skip_first_time_step = False
            return

        water_temperature = registry.get_at_time("water_temperature", time)
        surface_area = registry.get_at_time("wetted_surface_area", time)
        volume = registry.get_at_time("volume", time)

        cloudiness = registry.get_at_time("cloudiness", time)
        air_temperature = registry.get_at_time("air_temperature", time)
        solar_flux = registry.get_at_time("solar_radiation", time)
        wind_speed = registry.get_at_time("wind_speed", time)
        # Cached so that every wind-dependent term of this substep uses the
        # same shelter value.
        if "wind_shelter_coefficient" in registry:
            self._cached_shelter = registry.get_at_time(
                "wind_shelter_coefficient", time
            )
        else:
            self._cached_shelter = None
        atmospheric_pressure = registry.get_at_time("atmospheric_pressure", time)
        atmospheric_vapor_pressure = registry.get_at_time(
            "atmospheric_vapor_pressure", time
        )

        sediment_temperature = registry.get_at_time("sediment_temperature", time)
        sediment_thickness = registry.get_at_time("sediment_thickness", time)

        # A cell with no water or no surface has no temperature change; the
        # formula divides by zero there. ``Riverine`` shares the array, and one
        # NaN in it can reach every cell through the transport solution. The
        # boundary cells of the Riverine mesh have no surface area (NaN) and
        # keep their boundary values.
        has_water = (volume > 0.0) & (surface_area > 0.0)

        inputs = {
            "water_temperature": water_temperature,
            "cloudiness": cloudiness,
            "air_temperature": air_temperature,
            "solar_radiation": solar_flux,
            "wind_speed": wind_speed,
            "atmospheric_pressure": atmospheric_pressure,
            "atmospheric_vapor_pressure": atmospheric_vapor_pressure,
        }
        if self._cached_shelter is not None:
            inputs["wind_shelter_coefficient"] = self._cached_shelter
        if self.use_sediment_temperature:
            inputs["sediment_temperature"] = sediment_temperature
            inputs["sediment_thickness"] = sediment_thickness
        self._check_inputs(time, has_water, inputs)

        step = self._temperature_change_with_factors(
            water_temperature=water_temperature,
            surface_area=surface_area,
            volume=volume,
            cloudiness=cloudiness,
            air_temperature=air_temperature,
            solar_flux=solar_flux,
            wind_speed=wind_speed,
            sediment_temperature=sediment_temperature,
            sediment_thickness=sediment_thickness,
            atmospheric_pressure=atmospheric_pressure,
            atmospheric_vapor_pressure=atmospheric_vapor_pressure,
        )
        new_temperature, step, withheld_flux = self._apply_minimum_temperature(
            time,
            step,
            water_temperature=water_temperature,
            has_water=has_water,
            volume=volume,
            surface_area=surface_area,
        )
        registry.set_at_time("water_temperature", time, new_temperature)

        # The sediment exchanges heat with the mean water temperature of the
        # step, and its change has the same factors as that of the water, so
        # the heat one side loses is the heat the other side gains.
        if self.use_sediment_temperature and self.evolve_sediment_temperature:
            self._check_sediment_time_step(sediment_thickness)
            delta_sediment_temperature = (
                self.sediment_temperature_change(
                    water_temperature=water_temperature + step.mean_change,
                    sediment_temperature=sediment_temperature,
                    sediment_thickness=sediment_thickness,
                )
                * step.ramp
                * step.clip_ratio
            )
            registry.set_at_time(
                "sediment_temperature",
                time,
                sediment_temperature
                + xr.where(has_water, delta_sediment_temperature, 0.0),
            )

        # Flux diagnostics (W/m2), means over the step: kept on the process
        # for other processes, and written to the registry for the names the
        # user has registered. ``q_net`` is the flux that changed the water
        # temperature, after the depth ramp, the thin-water skip, the rate cap
        # and the lowest temperature. The components are the values before
        # them.
        components = dict(step.components)
        components["q_net"] = withheld_flux + xr.where(
            has_water, components["q_net"] * step.ramp * step.clip_ratio, 0.0
        )
        self.q_sensible = components["q_sensible"]
        self.q_latent = components["q_latent"]
        self.q_longwave_up = components["q_longwave_up"]
        self.q_longwave_down = components["q_longwave_down"]
        self.q_solar = components["q_solar"]
        self.q_sediment = components["q_sediment"]
        self.q_net = components["q_net"]
        for diagnostic_name in (
            "q_sensible",
            "q_latent",
            "q_longwave_up",
            "q_longwave_down",
            "q_solar",
            "q_sediment",
            "q_net",
        ):
            if diagnostic_name in registry:
                registry.set_at_time(
                    diagnostic_name, time, components[diagnostic_name]
                )

        if "minimum_temperature_heat" in registry:
            registry.set_at_time(
                "minimum_temperature_heat",
                time,
                xr.zeros_like(new_temperature) + self.minimum_temperature_heat
                if isinstance(new_temperature, xr.DataArray)
                else self.minimum_temperature_heat,
            )

        # Computed only when registered, because the iteration costs several
        # flux evaluations.
        if "equilibrium_temperature" in registry:
            self.equilibrium_temperature_c = self.equilibrium_temperature(
                cloudiness=cloudiness,
                air_temperature=air_temperature,
                solar_flux=solar_flux,
                wind_speed=wind_speed,
                atmospheric_pressure=atmospheric_pressure,
                atmospheric_vapor_pressure=atmospheric_vapor_pressure,
                sediment_temperature=sediment_temperature,
                sediment_thickness=sediment_thickness,
            )
            registry.set_at_time(
                "equilibrium_temperature", time, self.equilibrium_temperature_c
            )

    def _apply_minimum_temperature(
        self,
        time: datetime,
        step: _HeatStep,
        water_temperature: ArrayLike,
        has_water: ArrayLike,
        volume: ArrayLike,
        surface_area: ArrayLike,
    ) -> tuple[ArrayLike, _HeatStep, ArrayLike]:
        """Apply ``step``, and set water that it leaves colder than
        ``minimum_water_temperature`` to that value.

        The mean water temperature of the step is then not below the limit
        either, so the fluxes, and the sediment, are those of water at the
        limit and not of water that cooled past it. The heat that holds the
        water at the limit is added to ``minimum_temperature_heat`` (J in each
        cell). The first time the limit acts in a run, a warning is given.

        Returns:
            The water temperature (deg C), the step with the fluxes for that
            temperature, and the heat as a flux over the step (W/m2).
        """
        new_temperature = water_temperature + xr.where(has_water, step.change, 0.0)
        lowest = self.minimum_water_temperature
        if lowest is None:
            return new_temperature, step, 0.0
        too_cold = has_water & (new_temperature < lowest)
        if not np.any(too_cold):
            return new_temperature, step, 0.0

        mean_change = xr.where(
            too_cold & (step.slopes["q_net"] < 0.0),
            np.maximum(step.mean_change, lowest - water_temperature),
            step.mean_change,
        )
        extra = mean_change - step.mean_change
        step = step._replace(
            components={
                name: flux + step.slopes.get(name, 0.0) * extra
                for name, flux in step.components.items()
            },
            mean_change=mean_change,
        )

        # Flux that takes the water to the limit, less the flux of the budget.
        needed = (
            (lowest - water_temperature)
            * volume
            * self.water_density(water_temperature)
            * self.water_specific_heat(water_temperature)
            / xr.where(too_cold, surface_area, 1.0)
            / self.time_step_seconds
        )
        flux = xr.where(
            too_cold,
            needed - step.components["q_net"] * step.ramp * step.clip_ratio,
            0.0,
        )
        heat = xr.where(
            too_cold, flux * surface_area * self.time_step_seconds, 0.0
        )
        self.minimum_temperature_heat = self.minimum_temperature_heat + heat
        if not self._minimum_temperature_warned:
            self._minimum_temperature_warned = True
            warnings.warn(
                f"Temperature: the water reached minimum_water_temperature "
                f"({lowest:g} deg C) at {time} in {int(np.sum(too_cold))} "
                f"cell(s) and is held there. Ice is not simulated. The heat "
                f"withheld is in minimum_temperature_heat (J). This warning is "
                f"given once per run.",
                UserWarning,
                stacklevel=2,
            )
        return xr.where(too_cold, lowest, new_temperature), step, flux

    # ---------- Energy-balance fluxes ----------
    #
    # Sign convention, as in v1 ``tsm/processes.py:q_net`` and the Fortran
    # ``modTemperature.f90``: the flux methods return magnitudes, or values
    # signed by the temperature difference for ``flux_sensible`` and
    # ``flux_sediment``. The signs are applied when the terms are added::
    #
    #     q_net = (
    #           q_sensible            # sign of (T_air - T_water)
    #         + q_solar
    #         + q_sediment            # sign of (T_sed - T_water)
    #         + q_atmospheric_LW
    #         - q_upwelling_LW
    #         - q_latent              # positive for evaporation
    #     )

    def flux_upwelling_longwave(self, water_temperature: ArrayLike) -> xr.DataArray:
        """Upwelling longwave flux **magnitude** (W/m^2).

        Returns a positive value (Stefan-Boltzmann black-body emission
        from the water surface). Subtract in ``flux_net``: this energy
        leaves the water column.
        """
        return (
            constants.EMISSIVITY_WATER
            * constants.STEFAN_BOLTZMANN
            * conversions.celsius_to_kelvin(water_temperature) ** 4
        )

    def flux_atmospheric_longwave(
        self,
        air_temperature: ArrayLike,
        cloudiness: ArrayLike,
    ) -> ArrayLike:
        """Downwelling atmospheric longwave flux (W/m^2).

        Swinbank (1963) air-emissivity polynomial in absolute air
        temperature combined with a Bolz (1949) cloud-cover correction
        and the Stefan-Boltzmann radiation law. The temperature
        dependence of emissivity is already captured by the polynomial
        in ``T_K``.
        """
        air_temperature_kelvin = conversions.celsius_to_kelvin(air_temperature)
        # Swinbank (1963) air-emissivity polynomial:
        # epsilon_a = 9.37e-6 * T_K^2; Bolz (1949) cloud-cover
        # correction (1 + 0.17 * C^2).
        emissivity_air = 9.37e-6 * air_temperature_kelvin**2
        return (
            emissivity_air
            * (1.0 + 0.17 * cloudiness**2)
            * constants.STEFAN_BOLTZMANN
            * air_temperature_kelvin**4
        )

    def flux_latent_heat(
        self,
        atmospheric_pressure: ArrayLike,
        water_temperature: ArrayLike,
        wind_speed: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
        richardson_function: ArrayLike,
    ) -> xr.DataArray:
        """Latent heat flux **magnitude** (W/m^2).

        Returns a positive value when ``e_sat > e_air`` (the typical
        evaporative regime: water evaporates and the latent heat
        leaves with it). Subtract in ``flux_net``. May be negative if
        ``e_sat < e_air`` (condensation onto the surface, an energy
        gain), in which case subtracting a negative still yields the
        correct sign.
        """
        return (
            0.622
            / atmospheric_pressure
            * self.latent_heat_vaporization(water_temperature)
            * self.water_density(water_temperature)
            * self.wind_function(wind_speed, richardson_function)
            * (
                self.saturation_vapor_pressure(water_temperature)
                - atmospheric_vapor_pressure
            )
        )

    def flux_sensible(
        self,
        water_temperature: ArrayLike,
        air_temperature: ArrayLike,
        wind_speed: ArrayLike,
        richardson_function: ArrayLike,
    ) -> ArrayLike:
        """Sensible heat flux (W/m^2): molecular and turbulent transfer
        between air and water surface."""
        water_temperature_kelvin = conversions.celsius_to_kelvin(water_temperature)
        air_temperature_kelvin = conversions.celsius_to_kelvin(air_temperature)
        return (
            self.air_diffusivity_ratio
            * constants.AIR_SPECIFIC_HEAT
            * self.water_density(water_temperature)
            * self.wind_function(wind_speed, richardson_function)
            * (air_temperature_kelvin - water_temperature_kelvin)
        )

    def flux_sediment(
        self,
        water_temperature: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> ArrayLike:
        """Sediment heat flux (W/m^2) under the active-layer model.

        The factor ``/ 0.5`` represents the sediment active-layer
        half-thickness convention: heat is exchanged across the upper
        half of ``sediment_thickness``. Matches v1
        ``tsm/processes.py:q_sediment``. The ``/ 86400`` converts
        ``sediment_diffusivity`` from m2/day to m2/s.
        """
        if not self.use_sediment_temperature:
            # An array of zeros, not the scalar 0.0, keeps the shape and
            # dtype of the net flux the same as with sediment exchange on.
            if isinstance(water_temperature, xr.DataArray):
                return xr.zeros_like(water_temperature)
            return np.zeros_like(water_temperature)
        # No exchange where there is no sediment layer (thickness <= 0).
        safe_thickness = xr.where(
            sediment_thickness > 0.0, sediment_thickness, 1.0
        )
        flux = (
            self.sediment_density
            * self.sediment_specific_heat
            * self.sediment_diffusivity
            / 0.5
            / safe_thickness
            * (sediment_temperature - water_temperature)
            / 86400.0
        )
        return xr.where(sediment_thickness > 0.0, flux, 0.0)

    def flux_components(
        self,
        water_temperature: ArrayLike,
        cloudiness: ArrayLike,
        air_temperature: ArrayLike,
        solar_flux: ArrayLike,
        wind_speed: ArrayLike,
        atmospheric_pressure: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> dict:
        """Return all per-component fluxes plus the net (W/m^2).

        Returns a dict with the ``q_*`` terms of the Fortran
        ``modTemperature.f90``:

        * ``q_sensible``: sensible heat flux, signed by
          ``T_air - T_water`` (positive = air heats water).
        * ``q_latent``: latent heat flux, positive for evaporation
          (``e_sat > e_air``) and negative for condensation. It is
          subtracted in ``q_net`` in both cases; do not take its absolute
          value.
        * ``q_longwave_up``: upwelling longwave **magnitude**.
          Subtracted in ``q_net``.
        * ``q_longwave_down``: downwelling atmospheric longwave
          **magnitude**. Added in ``q_net``.
        * ``q_solar``: solar input (passthrough of the registry
          forcing).
        * ``q_sediment``: sediment heat flux, signed by
          ``T_sed - T_water`` (positive = sediment heats water).
        * ``q_net``: composition
          ``q_sensible + q_solar + q_sediment + q_longwave_down -
          q_longwave_up - q_latent``.

        Useful for calibration and validation diagnostics. The values
        are also cached on the process instance after each
        ``Temperature.run`` substep (``self.q_sensible``,
        ``self.q_latent``, etc.) and are written to the registry by
        ``run`` for any of these names that the user has pre-registered.
        This method returns the fluxes at ``water_temperature``. ``run`` saves
        their means over the step. It saves ``q_net`` after the depth ramp, the
        thin-water skip, the rate cap and the lowest temperature, so
        ``q_net * area * dt`` is the heat that the water gained. It is the sum
        of the components only where none of the four acted.
        """
        mixing_ratio_air = self.mixing_ratio_air(
            atmospheric_vapor_pressure, atmospheric_pressure
        )
        density_air = self.density_air(
            atmospheric_pressure, air_temperature, mixing_ratio_air
        )
        density_air_sat = self.density_air_sat(water_temperature, atmospheric_pressure)

        richardson_function = self._stability_function(
            wind_speed,
            density_air_sat=density_air_sat,
            density_air=density_air,
        )
        sensible = self.flux_sensible(
            water_temperature, air_temperature, wind_speed, richardson_function
        )
        latent = self.flux_latent_heat(
            water_temperature=water_temperature,
            atmospheric_pressure=atmospheric_pressure,
            wind_speed=wind_speed,
            atmospheric_vapor_pressure=atmospheric_vapor_pressure,
            richardson_function=richardson_function,
        )
        sediment = self.flux_sediment(
            water_temperature, sediment_temperature, sediment_thickness
        )
        longwave_down = self.flux_atmospheric_longwave(air_temperature, cloudiness)
        longwave_up = self.flux_upwelling_longwave(water_temperature)
        net = (
            sensible + solar_flux + sediment + longwave_down - longwave_up - latent
        )
        return {
            "q_sensible": sensible,
            "q_latent": latent,
            "q_longwave_up": longwave_up,
            "q_longwave_down": longwave_down,
            "q_solar": solar_flux,
            "q_sediment": sediment,
            "q_net": net,
        }

    def flux_net(
        self,
        water_temperature: ArrayLike,
        cloudiness: ArrayLike,
        air_temperature: ArrayLike,
        solar_flux: ArrayLike,
        wind_speed: ArrayLike,
        atmospheric_pressure: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> ArrayLike:
        """Net heat flux (W/m^2).

        Returns the ``q_net`` value of :py:meth:`flux_components`.
        """
        components = self.flux_components(
            water_temperature=water_temperature,
            cloudiness=cloudiness,
            air_temperature=air_temperature,
            solar_flux=solar_flux,
            wind_speed=wind_speed,
            atmospheric_pressure=atmospheric_pressure,
            atmospheric_vapor_pressure=atmospheric_vapor_pressure,
            sediment_temperature=sediment_temperature,
            sediment_thickness=sediment_thickness,
        )
        return components["q_net"]

    def _net_flux_slope(
        self,
        water_temperature: ArrayLike,
        wind_function: ArrayLike,
        atmospheric_pressure: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> ArrayLike:
        """Derivative of the net heat flux with respect to the water
        temperature (W/m2/deg C), for the iteration of
        :py:meth:`equilibrium_temperature`; negative.

        :py:meth:`_flux_slopes` has the complete derivative. Here, as in the
        Fortran ``modTemperature.f90``, the latent heat of vaporization, the
        water density and the wind function are treated as constant.
        """
        kelvin = conversions.celsius_to_kelvin(water_temperature)
        density_water = self.water_density(water_temperature)
        d_upwelling_dT = (
            4.0
            * constants.EMISSIVITY_WATER
            * constants.STEFAN_BOLTZMANN
            * kelvin**3
        )
        d_sensible_dT = (
            -self.air_diffusivity_ratio
            * constants.AIR_SPECIFIC_HEAT
            * density_water
            * wind_function
        )
        d_esat_dT = self._saturation_vapor_pressure_slope(water_temperature)
        d_latent_dT = (
            (0.622 / atmospheric_pressure)
            * self.latent_heat_vaporization(water_temperature)
            * density_water
            * wind_function
            * d_esat_dT
        )
        d_sediment_dT = self._sediment_flux_slope(sediment_thickness)
        return -d_upwelling_dT - d_latent_dT + d_sensible_dT + d_sediment_dT

    def _sediment_flux_slope(self, sediment_thickness: ArrayLike) -> ArrayLike:
        """Derivative of ``flux_sediment`` with respect to the water
        temperature (W/m2/deg C); zero or negative."""
        if not self.use_sediment_temperature:
            return 0.0
        safe_thickness = xr.where(
            sediment_thickness > 0.0, sediment_thickness, 1.0
        )
        return xr.where(
            sediment_thickness > 0.0,
            -(
                self.sediment_density
                * self.sediment_specific_heat
                * self.sediment_diffusivity
                / 0.5
                / safe_thickness
                / 86400.0
            ),
            0.0,
        )

    def _flux_slopes(
        self,
        water_temperature: ArrayLike,
        air_temperature: ArrayLike,
        wind_speed: ArrayLike,
        atmospheric_pressure: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> dict:
        """Derivatives of the fluxes of :py:meth:`flux_components` with
        respect to the water temperature (W/m2/deg C), by name.

        These are the analytic derivatives of the formulas of this class. They
        include the change of the vapor pressure, the latent heat of
        vaporization, the water density and, with
        ``use_richardson_stability``, the stability function. Solar radiation
        and the longwave radiation of the atmosphere do not depend on the
        water temperature and are not listed. ``-slopes["q_net"]`` is the heat
        exchange coefficient ``K`` of the class docstring.
        """
        density_air = self.density_air(
            atmospheric_pressure,
            air_temperature,
            self.mixing_ratio_air(atmospheric_vapor_pressure, atmospheric_pressure),
        )
        stability, stability_slope = self._stability_function_and_slope(
            wind_speed, water_temperature, atmospheric_pressure, density_air
        )
        # The wind function is proportional to the stability function.
        wind = self.wind_function(wind_speed, stability)
        wind_slope = self.wind_function(wind_speed, stability_slope)

        density = self.water_density(water_temperature)
        density_slope = self._water_density_slope(water_temperature)
        vaporization = self.latent_heat_vaporization(water_temperature)

        longwave_up = (
            4.0
            * constants.EMISSIVITY_WATER
            * constants.STEFAN_BOLTZMANN
            * conversions.celsius_to_kelvin(water_temperature) ** 3
        )
        # Product rule for density * wind function * temperature difference.
        sensible = (
            self.air_diffusivity_ratio
            * constants.AIR_SPECIFIC_HEAT
            * (
                (density_slope * wind + density * wind_slope)
                * (air_temperature - water_temperature)
                - density * wind
            )
        )
        # Product rule for latent heat of vaporization * density * wind
        # function * vapor pressure difference.
        latent = (
            0.622
            / atmospheric_pressure
            * (
                (
                    self._LATENT_HEAT_SLOPE * density * wind
                    + vaporization * density_slope * wind
                    + vaporization * density * wind_slope
                )
                * (
                    self.saturation_vapor_pressure(water_temperature)
                    - atmospheric_vapor_pressure
                )
                + vaporization
                * density
                * wind
                * self._saturation_vapor_pressure_slope(water_temperature)
            )
        )
        sediment = self._sediment_flux_slope(sediment_thickness)
        return {
            "q_sensible": sensible,
            "q_latent": latent,
            "q_longwave_up": longwave_up,
            "q_sediment": sediment,
            "q_net": sensible - latent - longwave_up + sediment,
        }

    # ---------- Equilibrium temperature (diagnostic) ----------

    def equilibrium_temperature(
        self,
        cloudiness: ArrayLike,
        air_temperature: ArrayLike,
        solar_flux: ArrayLike,
        wind_speed: ArrayLike,
        atmospheric_pressure: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
        max_iterations: int = 10,
        tolerance_kelvin: float = 0.01,
    ) -> ArrayLike:
        """Equilibrium water temperature (deg C) for the current met
        conditions.

        Newton-Raphson root-finding for ``q_net(T_eq) = 0``: the
        water temperature at which the surface net heat flux vanishes
        under the current meteorological forcing and sediment state.
        Diagnostic only; it does not affect the model state.

        Follows the Fortran ``modTemperature.f90``: starts from
        ``T_eq = T_air`` and iterates ``T_eq_next = T_eq - q_net /
        (dq_net/dT)`` for up to ``max_iterations`` iterations, or until
        every cell changes by less than ``tolerance_kelvin``.

        The iteration does not always converge. The derivative leaves out
        the change of the stability function with temperature, and that
        function has a step at a Richardson number of +/-0.01, so the
        iterates can alternate. Cells that have not converged are finished
        by bisection between -50 and 100 deg C.

        Args:
            cloudiness, air_temperature, solar_flux, wind_speed,
            atmospheric_pressure, atmospheric_vapor_pressure,
            sediment_temperature, sediment_thickness:
                Same forcing variables consumed by
                :py:meth:`flux_components`. ``solar_flux`` enters as
                a constant in the equilibrium balance (independent of
                ``T_eq``).
            max_iterations: Newton-Raphson iteration cap. Default 10
                matches the Fortran.
            tolerance_kelvin: Per-cell convergence threshold on the
                iterate change. Default 0.01 K matches the Fortran.

        Returns:
            Equilibrium temperature in deg C, same shape as the
            forcing inputs. NaN where the net flux does not change sign
            between -50 and 100 deg C, with a ``RuntimeWarning``.
        """
        # Initial guess: T_eq = T_air. Copied so the registry array is not
        # changed.
        if isinstance(air_temperature, xr.DataArray):
            teq_c = air_temperature.copy()
        elif isinstance(air_temperature, np.ndarray):
            teq_c = air_temperature.astype(float, copy=True)
        else:
            teq_c = float(air_temperature)

        # Air-side quantities do not depend on T_eq.
        mixing_ratio_air = self.mixing_ratio_air(
            atmospheric_vapor_pressure, atmospheric_pressure
        )
        density_air = self.density_air(
            atmospheric_pressure, air_temperature, mixing_ratio_air
        )
        atmospheric_lw = self.flux_atmospheric_longwave(
            air_temperature, cloudiness
        )

        change = np.inf
        for _ in range(max_iterations):
            teq_k = conversions.celsius_to_kelvin(teq_c)
            density_water = self.water_density(teq_c)
            esat = self.saturation_vapor_pressure(teq_c)

            # Sat-air density and Richardson are recomputed each
            # iteration because they depend on teq_c.
            density_air_sat = self.density_air_sat(teq_c, atmospheric_pressure)
            ri_function = self._stability_function(
                wind_speed,
                density_air_sat=density_air_sat,
                density_air=density_air,
            )
            wind_fn = self.wind_function(wind_speed, ri_function)

            # Flux components at the current iterate.
            upwelling_lw = (
                constants.EMISSIVITY_WATER * constants.STEFAN_BOLTZMANN * teq_k**4
            )
            sensible = (
                self.air_diffusivity_ratio
                * constants.AIR_SPECIFIC_HEAT
                * density_water
                * wind_fn
                * (
                    conversions.celsius_to_kelvin(air_temperature) - teq_k
                )
            )
            lv = self.latent_heat_vaporization(teq_c)
            latent = (
                0.622
                / atmospheric_pressure
                * lv
                * density_water
                * wind_fn
                * (esat - atmospheric_vapor_pressure)
            )
            sediment = self.flux_sediment(teq_c, sediment_temperature, sediment_thickness)

            qnet = (
                sensible
                + solar_flux
                + sediment
                + atmospheric_lw
                - upwelling_lw
                - latent
            )

            d_qnet_dT = self._net_flux_slope(
                teq_c, wind_fn, atmospheric_pressure, sediment_thickness
            )

            teq_next = teq_c - qnet / d_qnet_dT
            # NaN cells (dry cells, missing meteorology) compare False and
            # do not hold up the exit.
            change = np.abs(np.asarray(teq_next) - np.asarray(teq_c))
            teq_c = teq_next
            if not np.any(change >= tolerance_kelvin):
                break

        not_converged = change >= tolerance_kelvin
        if np.any(not_converged):
            bisected = self._bisect_equilibrium_temperature(
                tolerance_kelvin,
                cloudiness=cloudiness,
                air_temperature=air_temperature,
                solar_flux=solar_flux,
                wind_speed=wind_speed,
                atmospheric_pressure=atmospheric_pressure,
                atmospheric_vapor_pressure=atmospheric_vapor_pressure,
                sediment_temperature=sediment_temperature,
                sediment_thickness=sediment_thickness,
            )
            teq_c = xr.where(not_converged, bisected, teq_c)
            no_root = int(np.sum(not_converged & np.isnan(np.asarray(bisected))))
            if no_root:
                warnings.warn(
                    f"No equilibrium temperature between -50 and 100 deg C in "
                    f"{no_root} cell(s); NaN is returned there.",
                    RuntimeWarning,
                    stacklevel=2,
                )

        return teq_c

    def _bisect_equilibrium_temperature(
        self, tolerance_kelvin: float, **forcing: ArrayLike
    ) -> ArrayLike:
        """Water temperature (deg C) at which ``flux_net`` changes sign.

        The net flux is positive in cold water and negative in warm water, so
        the temperature between them is found also where the net flux jumps
        over zero.
        """
        low = 0.0 * forcing["air_temperature"] - 50.0
        high = low + 150.0
        has_root = (self.flux_net(water_temperature=low, **forcing) > 0.0) & (
            self.flux_net(water_temperature=high, **forcing) < 0.0
        )
        for _ in range(int(np.ceil(np.log2(150.0 / tolerance_kelvin)))):
            middle = 0.5 * (low + high)
            too_cold = self.flux_net(water_temperature=middle, **forcing) > 0.0
            low = xr.where(too_cold, middle, low)
            high = xr.where(too_cold, high, middle)
        return xr.where(has_root, 0.5 * (low + high), np.nan)

    # ---------- Thermodynamic state functions ----------

    def water_specific_heat(self, temperature: ArrayLike) -> ArrayLike:
        """Specific heat of water (J/kg/K) as a function of T (Celsius).

        NaN temperatures give NaN. ``np.select`` alone would return its
        default for them.
        """
        result = np.select(
            condlist=[
                temperature <= 0.0,
                temperature <= 5.0,
                temperature <= 10.0,
                temperature <= 15.0,
                temperature <= 20.0,
                temperature <= 25.0,
            ],
            choicelist=[
                4218.0,
                4202.0,
                4192.0,
                4186.0,
                4182.0,
                4180.0,
            ],
            default=4178.0,
        )
        return xr.where(np.isnan(temperature), np.nan, result)

    def temperature_change(
        self,
        water_temperature: ArrayLike,
        surface_area: ArrayLike,
        volume: ArrayLike,
        cloudiness: ArrayLike,
        air_temperature: ArrayLike,
        solar_flux: ArrayLike,
        wind_speed: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
        atmospheric_pressure: ArrayLike,
        atmospheric_vapor_pressure: ArrayLike,
    ) -> ArrayLike:
        """Per-substep change in water temperature (Celsius).

        The change is ``q_net * dt / (depth * rho * cp) * (1 - exp(-x)) / x``,
        with ``x`` of the class docstring. Two guards, both off by default,
        can act on it:

        1. **Depth ramp** on the fluxes:
           ``ramp = min(1, depth / q_net_depth_ramp_ref)``.
        2. **Rate cap** on the per-substep delta T:
           ``|dT| <= dTdt_max_per_hour * dt_hours``.

        Returns the per-substep delta T (Celsius), before the limit
        ``minimum_water_temperature``. It is 0 in cells without water or
        without surface.
        """
        return self._temperature_change_with_factors(
            water_temperature=water_temperature,
            surface_area=surface_area,
            volume=volume,
            cloudiness=cloudiness,
            air_temperature=air_temperature,
            solar_flux=solar_flux,
            wind_speed=wind_speed,
            sediment_temperature=sediment_temperature,
            sediment_thickness=sediment_thickness,
            atmospheric_pressure=atmospheric_pressure,
            atmospheric_vapor_pressure=atmospheric_vapor_pressure,
        ).change

    def _temperature_change_with_factors(
        self,
        water_temperature: ArrayLike,
        surface_area: ArrayLike,
        volume: ArrayLike,
        **forcing: ArrayLike,
    ) -> _HeatStep:
        """Water temperature change with the guard factors and the mean
        fluxes, as a :py:class:`_HeatStep`.

        ``forcing`` holds the other arguments of :py:meth:`flux_components`.

        ``Temperature.run`` multiplies the sediment change by ``ramp`` and
        ``clip_ratio``, so the heat lost by the water equals the heat gained
        by the sediment when a guard is active.
        """
        has_water = (volume > 0.0) & (surface_area > 0.0)
        depth = xr.where(
            has_water, volume / xr.where(has_water, surface_area, 1.0), 0.0
        )

        # Depth ramp, and thin-water skip as a ramp of zero.
        if self.q_net_depth_ramp_ref > 0.0:
            ramp = np.minimum(1.0, depth / self.q_net_depth_ramp_ref)
        else:
            ramp = 1.0
        if self.q_net_depth_skip_threshold > 0.0:
            ramp = xr.where(depth < self.q_net_depth_skip_threshold, 0.0, ramp)

        # Change of temperature in one step per unit of constant flux
        # (deg C per W/m2); 0 in cells without water.
        change_per_flux = xr.where(
            has_water,
            ramp
            * self.time_step_seconds
            / (
                xr.where(has_water, depth, 1.0)
                * self.water_density(water_temperature)
                * self.water_specific_heat(water_temperature)
            ),
            0.0,
        )
        change, components, slopes, mean_change = self._solve_heat_budget(
            water_temperature, change_per_flux, has_water, forcing
        )

        # Rate cap; ``dTdt_max_per_hour = +inf`` leaves the change as it is.
        cap = self.dTdt_max_per_hour * self.time_step_seconds / 3600.0
        magnitude = np.abs(change)
        # Ratio of capped to uncapped change: 1.0 where the cap did not act.
        # The inner ``xr.where`` avoids 0/0 where the change is zero.
        clip_ratio = xr.where(
            magnitude > cap,
            cap / xr.where(magnitude > 0.0, magnitude, 1.0),
            1.0,
        )
        return _HeatStep(
            change=np.maximum(-cap, np.minimum(cap, change)),
            ramp=ramp,
            clip_ratio=clip_ratio,
            components=components,
            slopes=slopes,
            mean_change=mean_change,
        )

    def _solve_heat_budget(
        self,
        water_temperature: ArrayLike,
        change_per_flux: ArrayLike,
        has_water: ArrayLike,
        forcing: dict[str, ArrayLike],
    ) -> tuple[ArrayLike, dict, dict, ArrayLike]:
        """Solve the linearized heat budget of the class docstring over one
        step.

        Where the net flux at the end has the opposite sign of the flux at the
        start, the water has passed the temperature where the flux is zero.
        The slopes are then replaced by the mean slopes between the start and
        that end, and the step is solved again. Without the stability
        function ``q_net`` is a concave function of temperature, and one
        repetition is enough. The stability function has steps, where it may
        not be, so further repetitions double the mean slopes, which shortens
        the change by half or more each time.

        The test needs the fluxes a second time, so it is made only where the
        water can pass: for ``x > 0.5``, a change of more than 10 deg C or
        ``K <= 0``, and with the stability function. In other cells the mean
        slope over the step would have to be more than
        ``1 / (1 - exp(-0.5)) = 2.5`` times the slope at the start, within a
        change of 10 deg C.

        Args:
            water_temperature: Water temperature at the start (deg C).
            change_per_flux: ``dt / (rho_w cp h)``, with the depth ramp
                (deg C per W/m2).
            has_water: True in cells with water and surface.
            forcing: The other arguments of :py:meth:`flux_components`.

        Returns:
            ``(change, components, slopes, mean_change)`` as in
            :py:class:`_HeatStep`, before the rate cap.
        """
        start = self.flux_components(water_temperature=water_temperature, **forcing)
        slopes = self._flux_slopes(
            water_temperature,
            **{
                name: forcing[name]
                for name in (
                    "air_temperature",
                    "wind_speed",
                    "atmospheric_pressure",
                    "atmospheric_vapor_pressure",
                    "sediment_thickness",
                )
            },
        )
        net = start["q_net"]

        def solve(slope: ArrayLike) -> tuple[ArrayLike, ArrayLike, ArrayLike]:
            """``x``, the mean net flux over the step divided by the flux at
            the start, and the mean change of temperature (deg C)."""
            x = -slope * change_per_flux
            relaxes = x > 0.0
            # ``expm1`` keeps its digits when x is small.
            fraction = xr.where(
                relaxes, -np.expm1(-x) / xr.where(relaxes, x, 1.0), 1.0
            )
            mean_change = xr.where(
                relaxes,
                net * (1.0 - fraction) / xr.where(relaxes, -slope, 1.0),
                0.0,
            )
            return x, fraction, mean_change

        x, fraction, mean_change = solve(slopes["q_net"])
        change = net * fraction * change_per_flux

        can_pass = has_water & (
            (x > 0.5)
            | (np.abs(change) > 10.0)
            | (slopes["q_net"] >= 0.0)
            | self.use_richardson_stability
        )
        low, high, _ = self.__INPUT_LIMITS["water_temperature"]
        for repetition in range(self._MAX_REPETITIONS):
            if not np.any(can_pass):
                break
            # The fluxes are evaluated only at temperatures that the formulas
            # cover. At those limits the net flux has the sign of a cell that
            # has passed the equilibrium temperature.
            difference = (
                np.minimum(high, np.maximum(low, water_temperature + change))
                - water_temperature
            )
            end = self.flux_components(
                water_temperature=water_temperature + difference, **forcing
            )
            # An end at the equilibrium temperature, to rounding error, has
            # not passed it.
            passed = (
                can_pass
                & (end["q_net"] * net < 0.0)
                & (np.abs(end["q_net"]) > 1e-6 * np.abs(net))
            )
            if not np.any(passed):
                break
            divisor = xr.where(passed, difference, 1.0)
            if repetition > 0:
                divisor = 0.5 * divisor
            slopes = {
                name: xr.where(passed, (end[name] - start[name]) / divisor, slope)
                for name, slope in slopes.items()
            }
            x, fraction, mean_change = solve(slopes["q_net"])
            change = net * fraction * change_per_flux
            can_pass = passed

        components = {
            name: flux + slopes[name] * mean_change if name in slopes else flux
            for name, flux in start.items()
        }
        # Equal to the sum of the mean components, without the rounding error
        # of a difference.
        components["q_net"] = net * fraction
        return change, components, slopes, mean_change

    def sediment_temperature_change(
        self,
        water_temperature: ArrayLike,
        sediment_temperature: ArrayLike,
        sediment_thickness: ArrayLike,
    ) -> ArrayLike:
        """Per-substep change in sediment temperature (Celsius).

        Equations 2.15 and 2.16 of ERDC/EL TR-16-1, as in the Fortran
        ``modTemperature.f90``::

            if (use_SedTemp) dTsedCdt = alphas(r) / (0.5 * h2(r) * h2(r)) * (TwaterC - TsedC)

        where ``alphas`` is in m^2/day. The relaxation time constant is
        ``tau = 0.5 * h2^2 / alphas``; with the default
        ``alphas = 0.0432 m^2/day`` and ``h2 = 0.1 m``, ``tau ~ 2.78 hours``.

        The water-side flux ``flux_sediment`` and this sediment-side
        update are paired so that the heat exchanged per unit area per
        substep is equal and opposite (energy conservation between the
        water and sediment heat reservoirs).
        """
        # No change where there is no sediment layer (thickness <= 0).
        safe_thickness = xr.where(
            sediment_thickness > 0.0, sediment_thickness, 1.0
        )
        delta = (
            self.sediment_diffusivity                       # m^2/day
            / (0.5 * safe_thickness**2)                     # 1/m^2
            * (water_temperature - sediment_temperature)    # Celsius
            * self.time_step_seconds                        # seconds
            / 86400.0                                       # seconds -> days
        )                                                   # = Celsius
        return xr.where(sediment_thickness > 0.0, delta, 0.0)

    def water_density(self, temperature: ArrayLike) -> ArrayLike:
        """Fresh-water density (kg/m^3) as a function of T (Celsius).

        No salinity correction is applied.
        """
        return 999.973 * (
            1.0
            - (
                ((temperature - 3.9863) ** 2 * (temperature + 288.9414))
                / (508929.2 * (temperature + 68.12963))
            )
        )

    def _water_density_slope(self, temperature: ArrayLike) -> ArrayLike:
        """Derivative of ``water_density`` (kg/m3/deg C)."""
        difference = temperature - 3.9863
        numerator = difference**2 * (temperature + 288.9414)
        denominator = 508929.2 * (temperature + 68.12963)
        numerator_slope = (
            2.0 * difference * (temperature + 288.9414) + difference**2
        )
        return (
            -999.973
            * (numerator_slope - numerator * 508929.2 / denominator)
            / denominator
        )

    # Derivative of ``latent_heat_vaporization`` (J/kg/deg C).
    _LATENT_HEAT_SLOPE = -2385.74

    def latent_heat_vaporization(self, water_temperature: ArrayLike) -> ArrayLike:
        """Latent heat of vaporization (J/kg).

        The polynomial coefficients (2.499999e6 J/kg intercept, -2385.74
        J/kg/K slope) are calibrated for **water temperature in Celsius**
        (Lv ~ 2.50 MJ/kg at 0 C, 2.45 MJ/kg at 20 C).
        """
        return 2499999.0 + self._LATENT_HEAT_SLOPE * water_temperature

    def saturation_vapor_pressure(self, water_temperature: ArrayLike) -> ArrayLike:
        """Saturation vapor pressure (mb) at water temperature (Celsius).

        Brutsaert (1982) sixth-order polynomial in Kelvin.
        """
        water_temperature_kelvin = conversions.celsius_to_kelvin(water_temperature)
        return self.__A0 + water_temperature_kelvin * (
            self.__A1
            + water_temperature_kelvin
            * (
                self.__A2
                + water_temperature_kelvin
                * (
                    self.__A3
                    + water_temperature_kelvin
                    * (
                        self.__A4
                        + water_temperature_kelvin
                        * (self.__A5 + water_temperature_kelvin * self.__A6)
                    )
                )
            )
        )

    def _saturation_vapor_pressure_slope(
        self, water_temperature: ArrayLike
    ) -> ArrayLike:
        """Derivative of ``saturation_vapor_pressure`` (mb/deg C)."""
        kelvin = conversions.celsius_to_kelvin(water_temperature)
        return (
            self.__A1
            + 2.0 * self.__A2 * kelvin
            + 3.0 * self.__A3 * kelvin**2
            + 4.0 * self.__A4 * kelvin**3
            + 5.0 * self.__A5 * kelvin**4
            + 6.0 * self.__A6 * kelvin**5
        )

    def _compute_effective_wind(
        self, wind_speed: ArrayLike, height: float | None = None
    ) -> ArrayLike:
        """Wind at ``height`` (m), or at ``wind_function_height`` if None.

        Returns ``wind_speed * shelter * log(height / surface_z0)
        / log(wind_input_height / surface_z0)``. This is the conversion of
        CE-QUAL-W2, whose height is 2 m (``w2_4_win.f90:438``):
        ``WIND2(I) = WIND(JW) * WSC(I) * log(2/Z0) / log(WINDH/Z0)``.
        Equation 2.12 of ERDC/EL TR-16-1 prints the ratio of the logarithms
        inverted, which would make the wind stronger closer to the water.

        ``shelter`` is ``self._cached_shelter`` (per-cell registry forcing)
        when set by :py:meth:`run`, else ``self.wind_shelter``.
        """
        if self._cached_shelter is not None:
            shelter = self._cached_shelter
        else:
            shelter = self.wind_shelter

        if height is None:
            height = self.wind_function_height
        # Exactly 1.0 when the two heights are equal.
        height_factor = (
            np.log(height / self.surface_z0)
            / np.log(self.wind_input_height / self.surface_z0)
        )

        return wind_speed * shelter * height_factor

    def wind_function(
        self, wind_speed: ArrayLike, richardson_function: ArrayLike
    ) -> ArrayLike:
        """Wind function: stability-corrected coefficient relating wind
        speed to bulk transfer coefficients in the latent and sensible
        heat parameterizations.

        The form is ``f(W) = Ri_function * (a + b * W^c) / 1e6``, equation
        2.11 of ERDC/EL TR-16-1. ``a, b, c`` are ``self.wind_a, self.wind_b,
        self.wind_c`` (see :py:meth:`__init__` for the defaults and their
        sources).

        ``wind_speed`` is the wind as supplied, at ``wind_input_height``.
        :py:meth:`_compute_effective_wind` converts it to W at
        ``wind_function_height`` and applies the shelter coefficient.
        """
        effective_wind = self._compute_effective_wind(wind_speed)
        return richardson_function * (
            (self.wind_a / 1_000_000)
            + (self.wind_b / 1_000_000) * (effective_wind**self.wind_c)
        )

    def mixing_ratio_air(
        self, atmospheric_vapor_pressure: ArrayLike, atmospheric_pressure: ArrayLike
    ) -> ArrayLike:
        """Air mixing ratio (unitless).

        Args:
            atmospheric_vapor_pressure: Atmospheric vapor pressure (mb)
            atmospheric_pressure: Atmospheric pressure (mb)

        Edge guard: when ``atmospheric_pressure <= atmospheric_vapor_pressure``
        the denominator is zero or negative, from mis-scaled forcing or a
        data-entry error, and 0.0 is returned for those cells. A negative
        mixing ratio would give a wrong sign or a singularity in
        ``density_air`` and in every flux that uses it.
        """
        denominator = atmospheric_pressure - atmospheric_vapor_pressure
        denominator_safe = xr.where(denominator > 0.0, denominator, 1.0)
        return xr.where(
            denominator > 0.0,
            0.622 * atmospheric_vapor_pressure / denominator_safe,
            0.0,
        )

    def density_air(
        self,
        atmospheric_pressure: ArrayLike,
        air_temperature: ArrayLike,
        mixing_ratio_air: ArrayLike,
    ) -> ArrayLike:
        """Air density (kg/m^3) from ideal-gas law with humidity correction.

        Args:
            atmospheric_pressure: Atmospheric pressure (mb)
            air_temperature: Air temperature (Celsius)
            mixing_ratio_air: Air mixing ratio (unitless)
        """
        air_temperature_kelvin = conversions.celsius_to_kelvin(air_temperature)
        return (
            0.348
            * (atmospheric_pressure / air_temperature_kelvin)
            * (1.0 + mixing_ratio_air)
            / (1.0 + 1.61 * mixing_ratio_air)
        )

    def density_air_sat(
        self, water_temperature: ArrayLike, atmospheric_pressure: ArrayLike
    ) -> ArrayLike:
        """Saturated-air density (kg/m^3) at the water-surface temperature.

        When ``atmospheric_pressure <= saturation_vapor_pressure``, at
        extreme water temperatures or with mis-scaled pressure, the
        saturation mixing ratio is taken as 0.0, as in
        :py:meth:`mixing_ratio_air`. The result is then the density of dry
        air at the same pressure and temperature.
        """
        water_temperature_kelvin = conversions.celsius_to_kelvin(water_temperature)
        saturation_vapor_pressure = self.saturation_vapor_pressure(water_temperature)
        denominator = atmospheric_pressure - saturation_vapor_pressure
        denominator_safe = xr.where(denominator > 0.0, denominator, 1.0)
        mixing_ratio_sat = xr.where(
            denominator > 0.0,
            0.622 * saturation_vapor_pressure / denominator_safe,
            0.0,
        )
        return (
            0.348
            * (atmospheric_pressure / water_temperature_kelvin)
            * (1.0 + mixing_ratio_sat)
            / (1.0 + 1.61 * mixing_ratio_sat)
        )

    def _stability_function(
        self, wind_speed: ArrayLike, density_air_sat: ArrayLike, density_air: ArrayLike
    ) -> ArrayLike:
        """Stability multiplier on the latent and sensible heat terms.

        The bulk Richardson number uses the wind at 2 m: ``wind_speed`` with
        the shelter coefficient and the log-law conversion to 2 m applied
        (:py:meth:`_compute_effective_wind`), whatever the height of the wind
        function is. The height in :py:meth:`richardson_number` is that same
        2 m. HEC-RAS also uses the wind at 2 m (HEC-RAS 4.1 User's
        Manual, ch. 19, Anemometer Height), and the source of the
        formulation takes the wind and the air density at 2 m (Orlob, 1983,
        *Mathematical Modeling of Water Quality*, eq. A5.9, from Tennessee
        Valley Authority, 1972, Report 14).

        Returns 1 where the wind is zero or negative, where the Richardson
        number is not defined, as the Fortran ``modTemperature.f90`` does
        (``wind_speed > 0``). The function is therefore not continuous at
        zero wind: with unstable air it is 12.3 in the lightest wind and 1
        in no wind.

        Returns 1 everywhere when ``use_richardson_stability`` is False, which
        is the default. A NaN wind gives NaN in both cases.

        Args:
            wind_speed: Wind speed as registered (m/s), at
                ``wind_input_height``.
            density_air_sat: Density of saturated air at the water
                temperature (kg/m3).
            density_air: Density of the overlying moist air (kg/m3).

        Returns:
            The stability function (unitless).
        """
        effective_wind = self._compute_effective_wind(wind_speed, height=2.0)
        if not self.use_richardson_stability:
            return xr.where(np.isnan(effective_wind), np.nan, 1.0)
        _, richardson_function = self.richardson_number(
            effective_wind,
            density_air_sat=density_air_sat,
            density_air=density_air,
        )
        return xr.where(effective_wind <= 0.0, 1.0, richardson_function)

    def _stability_function_and_slope(
        self,
        wind_speed: ArrayLike,
        water_temperature: ArrayLike,
        atmospheric_pressure: ArrayLike,
        density_air: ArrayLike,
    ) -> tuple[ArrayLike, ArrayLike]:
        """``_stability_function`` (unitless) and its derivative with respect
        to the water temperature (1/deg C).

        The water temperature acts through the density of the saturated air at
        the surface. The derivative is 0 where the function is constant: in
        neutral air, at the limits of the Richardson number, without wind and
        with ``use_richardson_stability=False``. The steps of the function at
        a Richardson number of +/-0.01 have no derivative.
        """
        density_air_sat = self.density_air_sat(
            water_temperature, atmospheric_pressure
        )
        function = self._stability_function(
            wind_speed, density_air_sat=density_air_sat, density_air=density_air
        )
        if not self.use_richardson_stability:
            return function, 0.0

        # Saturated air density = 0.348 * P / T_K * g, with
        # g = (1 + w) / (1 + 1.61 w) and the mixing ratio w = 0.622 e / (P - e).
        kelvin = conversions.celsius_to_kelvin(water_temperature)
        vapor_pressure = self.saturation_vapor_pressure(water_temperature)
        dry = atmospheric_pressure - vapor_pressure
        safe_dry = xr.where(dry > 0.0, dry, 1.0)
        ratio = xr.where(dry > 0.0, 0.622 * vapor_pressure / safe_dry, 0.0)
        ratio_slope = xr.where(
            dry > 0.0,
            0.622
            * atmospheric_pressure
            / safe_dry**2
            * self._saturation_vapor_pressure_slope(water_temperature),
            0.0,
        )
        density_slope = (
            -density_air_sat / kelvin
            - 0.348
            * atmospheric_pressure
            / kelvin
            * 0.61
            * ratio_slope
            / (1.0 + 1.61 * ratio) ** 2
        )

        wind = self._compute_effective_wind(wind_speed, height=2.0)
        has_wind = wind > 0.0
        # Ri per unit of (density_air - density_air_sat), as in
        # ``richardson_number``, with the height of 2 m.
        number_per_density = (
            constants.GRAVITY
            * 2.0
            / (density_air * xr.where(has_wind, wind, 1.0) ** 2)
        )
        number = number_per_density * (density_air - density_air_sat)
        number_slope = -number_per_density * density_slope
        unstable = has_wind & (number > -1.0) & (number < -0.01)
        stable = has_wind & (number > 0.01) & (number < 2.0)
        slope = xr.where(
            unstable,
            0.80
            * (1.0 - 22.0 * xr.where(unstable, number, 0.0)) ** -0.20
            * -22.0
            * number_slope,
            0.0,
        ) + xr.where(
            stable,
            -0.80
            * (1.0 + 34.0 * xr.where(stable, number, 0.0)) ** -1.80
            * 34.0
            * number_slope,
            0.0,
        )
        return function, slope

    def richardson_number(
        self, wind_speed: ArrayLike, density_air_sat: ArrayLike, density_air: ArrayLike
    ) -> tuple[ArrayLike, ArrayLike]:
        """Richardson number and its associated stability function.

        The bulk Richardson number characterizes atmospheric stability
        from the buoyancy-to-shear ratio. Bounds are imposed at
        ``[-1, 2]`` so the piecewise stability function evaluates within
        its calibrated range.

        Regimes:
            -0.01 <= rn < 0.01   -> neutral (function = 1.0)
            rn < -0.01           -> unstable: (1 - 22*rn)^0.80
            rn > 0.01            -> stable:   (1 + 34*rn)^-0.80

        Returns:
            (richardson_number, richardson_function)

        ``wind_speed`` is the wind at 2 m (m/s). NaN inputs give NaN outputs,
        so missing meteorology is visible in the result.
        """
        # ``constants.GRAVITY`` is negative (-9.806 m/s2), as in v1
        # ``tsm/processes.py``, so the minus sign of the formula
        # Ri = -g * (rho_air - rho_sat) * z / (rho_air * U^2) is in the
        # constant. At zero wind the result is +/-inf, or NaN for 0/0, and
        # the limits below apply.
        with np.errstate(divide="ignore", invalid="ignore"):
            richardson_number: ArrayLike = (
                constants.GRAVITY
                * (density_air - density_air_sat)
                * 2.0
                / (density_air * (wind_speed**2.0))
            )

        richardson_number = np.minimum(
            2.0, np.maximum(-1.0, richardson_number)
        )

        richardson_function: ArrayLike = 1.0
        # Neutral, rn < 0.
        richardson_function = xr.where(
            (richardson_number < 0.0) & (richardson_number >= -0.01),
            1.0,
            richardson_function,
        )
        # Unstable.
        richardson_function = xr.where(
            (richardson_number < 0.0) & (richardson_number < -0.01),
            (1.0 - 22.0 * richardson_number) ** 0.80,
            richardson_function,
        )
        # Neutral, rn > 0.
        richardson_function = xr.where(
            (richardson_number >= 0.0) & (richardson_number <= 0.01),
            1.0,
            richardson_function,
        )
        # Stable.
        richardson_function = xr.where(
            (richardson_number >= 0.0) & (richardson_number > 0.01),
            (1.0 + 34.0 * richardson_number) ** (-0.80),
            richardson_function,
        )

        # The comparisons above are all False for NaN.
        richardson_function = xr.where(
            np.isnan(richardson_number),
            np.nan,
            richardson_function,
        )
        return (richardson_number, richardson_function)
