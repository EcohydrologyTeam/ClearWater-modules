# Heat flux diagnostics and equilibrium temperature

The v3 `Temperature` process can save each component of the heat budget and the equilibrium temperature. They are written only when you register a variable with the name before the run.

## Heat fluxes

All values are in W/m2 and are means over the time step.

| Name | Meaning | Sign | In the net flux |
|---|---|---|---|
| `q_sensible` | Sensible heat | Positive when the air is warmer than the water | `+ q_sensible` |
| `q_latent` | Latent heat of evaporation | Positive when water evaporates | `- q_latent` |
| `q_longwave_up` | Longwave radiation emitted by the water | Always positive | `- q_longwave_up` |
| `q_longwave_down` | Longwave radiation from the atmosphere | Always positive | `+ q_longwave_down` |
| `q_solar` | Solar radiation, as supplied in `solar_radiation` | Always positive | `+ q_solar` |
| `q_sediment` | Heat from the sediment | Positive when the sediment is warmer than the water | `+ q_sediment` |
| `q_net` | Net heat flux that changed the water temperature | Positive when the water warms | |

`q_latent` and `q_longwave_up` are losses stored as positive numbers. Each mean is the flux at the start of the step plus its change with the water temperature during the step, taken as linear, with the weather constant. In shallow water with a long step it can differ much from the flux at the start of the step. The components are the values before the limits for shallow water and for the minimum temperature, and `q_net` is the value after them. `q_net` times the surface area and the time step is therefore the heat that the water gained. In a cell where no limit acted, `q_net` equals the sum of the components with the signs in the last column. See `design/clearwater_modules_v3_thin_water_skip.md`.

`minimum_temperature_heat` (J in each cell) is the heat withheld during the run to keep the water at or above `minimum_water_temperature`. It is saved in the same way.

## Saving the diagnostics

Register a variable with the same shape as `water_temperature` for each diagnostic, before the model is created:

```python
import xarray as xr
from clearwater_data.variables import DataArrayVariable

template = registry.get_variable("water_temperature").get_data()

for name in ("q_net", "q_latent", "q_sensible", "equilibrium_temperature"):
    registry.register(name, DataArrayVariable(xr.zeros_like(template)))
```

Add the names to the output variables of the model to write them to the output store.

## Reading the latest values in code

After each step the seven fluxes are also attributes of the process. They are set whether or not the names are registered:

```python
temperature = model.get_process("Temperature")
temperature.q_net
temperature.q_latent
```

## Equilibrium temperature

`equilibrium_temperature` (deg C) is the water temperature at which `q_net` is zero for the current weather and sediment temperature. `Temperature` finds it by Newton-Raphson iteration, with at most 10 iterations and a tolerance of 0.01 K. Cells that do not converge are finished by bisection between -50 and 100 deg C. A cell without a solution in that range is NaN, with a warning. It is computed only when `equilibrium_temperature` is registered, because each iteration evaluates all fluxes.

To calculate it for one set of conditions, without a model:

```python
from clearwater_modules_v3.processes.temperature import Temperature

Temperature().equilibrium_temperature(
    cloudiness=0.3,                    # fraction
    air_temperature=20.0,              # deg C
    solar_flux=400.0,                  # W/m2
    wind_speed=3.0,                    # m/s
    atmospheric_pressure=1013.0,       # mb
    atmospheric_vapor_pressure=15.0,   # mb
    sediment_temperature=20.0,         # deg C
    sediment_thickness=0.1,            # m
)
```
