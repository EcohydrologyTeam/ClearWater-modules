Temperature Simulation Module (TSM)
===================================

TSM, formerly TEMP, calculates water temperature from a heat budget of the water column. It is available in three packages:

- ``clearwater_modules_v3.processes.Temperature``, for new work.
- ``clearwater_modules_v2.processes.Temperature``.
- ``clearwater_modules.tsm.EnergyBudget`` (v1).

Heat budget
-----------

- Solar radiation that enters the water, supplied as input
- Longwave radiation from the atmosphere and from the water
- Latent heat of evaporation and condensation
- Sensible heat exchange with the air
- Heat exchange with the sediment

Input
-----

.. list-table::
   :header-rows: 1

   * - Input
     - Registry name in v3
     - Units
   * - Air temperature
     - ``air_temperature``
     - deg C
   * - Wind speed
     - ``wind_speed``
     - m/s
   * - Vapor pressure of the air
     - ``atmospheric_vapor_pressure``
     - mb
   * - Atmospheric pressure
     - ``atmospheric_pressure``
     - mb
   * - Cloud cover
     - ``cloudiness``
     - fraction
   * - Net solar radiation
     - ``solar_radiation``
     - W/m2
   * - Water volume and surface area
     - ``volume``, ``wetted_surface_area``
     - m3, m2
   * - Sediment temperature and thickness
     - ``sediment_temperature``, ``sediment_thickness``
     - deg C, m

Example with version 1
----------------------

.. code-block:: python

   from clearwater_modules.tsm import EnergyBudget

   model = EnergyBudget(
       time_steps=24,
       initial_state_values={
           "water_temp_c": 20.0,    # deg C
           "surface_area": 1000.0,  # m2
           "volume": 2000.0,        # m3
       },
       meteo_parameters={
           "air_temp_c": 25.0,      # deg C
           "q_solar": 400.0,        # W/m2
           "wind_speed": 3.0,       # m/s
       },
       temp_parameters={"dt": 1.0 / 24.0},  # days
   )
   for _ in range(24):
       model.increment_timestep()

   model.dataset["water_temp_c"]
