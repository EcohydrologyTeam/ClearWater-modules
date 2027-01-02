# Riverine process: data exchange and depth

## Order of processes

List `riverine` first in the configuration. Transport runs first in each step, and the other processes then work on the transported concentrations. `Riverine` skips its first call, because its mesh already holds the starting state.

## Refresh after each step

In a run with `chunk_size`, ClearWater-riverine loads the hydrodynamics in parts and creates new arrays for each part. `Riverine` therefore registers the constituents and the depth again after every transport step. The names are listed in `clearwater_modules_v3_riverine_full_state_bridge.md`.

## Depth

The registry variable `depth` (m) is the mean depth of the water column in each cell. ClearWater-riverine supplies it as `coupling_depth`, from the first of these that is available:

1. The HEC-RAS output `Cell Hydraulic Depth`.
2. Volume divided by wetted surface area.
3. Water surface elevation minus the minimum bed elevation, with a warning. This is the maximum depth of the cell, not the mean.

`Riverine.init_process` calls `enable_coupling_depth()` on the ClearWater-riverine model to turn this calculation on. The error "Riverine coupling requires 'coupling_depth'" means that none of the three sources was available. Add `Cell Hydraulic Depth` to the HEC-RAS output variables, or supply the wetted surface area.

## Velocity and units

When the selected reaeration formula uses `velocity` and no data source supplies it, `Riverine` calls `enable_coupling_velocity()` and registers the velocity of each cell (m/s). `flow`, `topwidth`, `slope` and `shear_velocity` are data sources.

The processes get `depth`, `velocity`, `volume` and `wetted_surface_area` in SI units. Values from a HEC-RAS file in US customary units are converted.

## Check for missing variables

After initialization, `Model` checks that every variable that the processes declare is in the registry. A missing variable stops the run with a `KeyError` that names the variable and the processes that need it.
