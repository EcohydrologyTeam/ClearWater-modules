Examples
========

Coupled temperature model from a configuration file
---------------------------------------------------

This runs water temperature with HEC-RAS-2D transport for Sumwere Creek, with the data in the repository. The paths in the configuration file are relative to the ``examples`` folder, so run it there:

.. code-block:: python

   from clearwater_modules_v3 import init_from_file

   model = init_from_file("data/sumwere_creek_coarse/modules.yml")
   model.run()

The results are written to ``model_outputs.zarr`` in the ``simulation_directory`` of the configuration file.

Water temperature of one cell with version 1
--------------------------------------------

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

Notebooks
---------

- ``examples/03_Example_Coupled_TSM_and _Riverine.ipynb``: the coupled temperature model above, with plots.
- ``examples/V3/04_Example_NSM1.ipynb``: the NSM1 processes in one water body.
