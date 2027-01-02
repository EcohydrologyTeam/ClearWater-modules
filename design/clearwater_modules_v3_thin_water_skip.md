# Shallow and dry cells in the Temperature process

The temperature change of a cell is the net heat flux divided by the heat capacity of its water column. Shallow water therefore comes to its equilibrium temperature, where the net flux is zero, quickly. `Temperature` solves the heat budget over each time step in a form that is stable at any depth and time step, and with the defaults it applies the whole flux at every depth. The depth is `volume / surface_area`.

## Time step

The net flux is linearized about the water temperature `T` at the start of the step, and the linear equation is solved exactly over the step, with the weather and the sediment temperature constant:

```
K = -d(q_net)/dT
x = K * dt / (rho * cp * depth)
T(t + dt) = T + q_net * dt / (rho * cp * depth) * (1 - exp(-x)) / x
```

`K` (W/m2/deg C) is the heat exchange coefficient. It is the analytic derivative of back radiation, evaporation, sensible heat and sediment exchange. `rho` is the water density (kg/m3) and `cp` the specific heat (J/kg/deg C). For a small `x` the result is `T + q_net * dt / (rho * cp * depth)`. For a large `x` the water reaches equilibrium within the step.

**Second solution with the mean slope.** Heat losses grow faster than linearly with temperature, so the linear equation can take warming water past equilibrium. Where the net flux has changed sign at the end of the step, the step is solved again with the mean slope of the flux between the start and that end. With the stability function on, this can be repeated. The sign is tested only where the water can pass equilibrium: where `x` is more than 0.5, the change is more than 10 deg C or `K` is not positive, and in all cells when the stability function is on.

**Where `K` is zero or negative**, the step is explicit: `T + q_net * dt / (rho * cp * depth)`. This can occur only with `use_richardson_stability: true`, when vapor condenses on the water. The sign test applies there too.

A long step is stable, but changes of the weather within it are not resolved.

## Optional limits

Three settings reduce the heat exchange or the temperature change. All are off by default. They have no published source, and the time step does not need them for stability.

| Argument | Default | Effect | Turn off with |
|---|---|---|---|
| `q_net_depth_ramp_ref` | 0.0 m (off) | Multiplies the net flux by `min(1, depth / q_net_depth_ramp_ref)` | `0.0` |
| `dTdt_max_per_hour` | infinity (off) | Limits the rate of temperature change, warming or cooling | `float("inf")` |
| `q_net_depth_skip_threshold` | 0.0 m (off) | No heat exchange with the air or the sediment where the depth is less than the threshold | `0.0` |

The ramp and the skip act on the flux before the step is solved, and the limit acts on the resulting change. A cell exactly at the skip threshold is not skipped.

The factors that reduce the change of water temperature are also applied to the change of sediment temperature, so the heat lost by the water equals the heat gained by the sediment. In a skipped cell both changes are zero.

A cell with no water keeps its water and sediment temperatures, whatever the settings.

## Minimum temperature

`minimum_water_temperature` (default 0.0 deg C) is the lowest temperature that the process calculates. `None` turns it off. The fluxes of a cell held there are those of water at this temperature. The heat withheld to hold it is accumulated for each cell in `minimum_temperature_heat` (J). Ice is outside the scope of the process.

## Saved fluxes

All fluxes are means over the time step.

- `q_net` is the flux after the ramp, the limit, the skip and the minimum temperature. `q_net * surface_area * dt` is the heat that the water gained.
- The components are the values before these adjustments. They add up to `q_net` where none of them acted. Each component is linearized like the net flux, so in very shallow water with a long step the division among the components is approximate, while their sum is exact.
- The sediment exchanges heat with the mean water temperature of the step, so it gains exactly the heat that `q_sediment` takes from the water, with the same reduction factors.
