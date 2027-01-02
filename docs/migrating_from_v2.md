# Moving from `clearwater_modules_v2` to `clearwater_modules_v3`

Release 0.5.0 adds `clearwater_modules_v3`, the package to use for new work. `clearwater_modules_v2` is still installed and is unchanged, so an application can move when it is ready. The classes and the YAML configuration have the same structure, so most code needs only new import names. Some variable names, arguments and defaults changed, and v3 gives different results.

## Requirements

`clearwater_modules_v3` needs [ClearWater-data](https://github.com/EcohydrologyTeam/ClearWater-data) 0.2.0 or later. Runs coupled to HEC-RAS-2D transport also need [ClearWater-riverine](https://github.com/EcohydrologyTeam/ClearWater-riverine) 0.9.0 or later. Update both repositories when you update this one.

## Imports

Replace `clearwater_modules_v2` with `clearwater_modules_v3` in every import. These names are in the same place in both packages:

| Module | Names |
|---|---|
| `clearwater_modules_v3.config` | `init_from_file`, `read_config`, `export_example` |
| `clearwater_modules_v3.model` | `Model`, `set_logging_config` |
| `clearwater_modules_v3.processes` | `Riverine`, `Temperature`, `FloatingAlgae`, `BenthicAlgae`, `Nitrogen` |
| `clearwater_modules_v3.processes.base` | `Process`, `ProcessFactory` |
| `clearwater_modules_v3.utils` | `constants`, `conversions` |

The classes and `init_from_file` can also be imported from `clearwater_modules_v3` directly. `processes.RUN_ORDER` is not in v3; processes run in the order of the configuration file.

`export_example()`, or `python -m clearwater_modules_v3.config`, writes a commented example configuration to the current folder. Complete examples in the repository: `examples/data/sumwere_creek_coarse/modules.yml` for temperature and `src/clearwater_modules_v3/config/nsm1_default.yml` for nutrients.

## Configuration files

The v2 keys are still accepted. `chunk_time_step` gives a deprecation warning; use `chunk_size`. Two new top-level blocks are optional: `hotstart` starts a run from a saved state, and `wet_mask` marks dry cells. A key that v3 does not read stops the run, and the message names the closest valid key.

Change these entries:

| Process | v2 | v3 |
|---|---|---|
| `temperature` | `wind_a`, `wind_b`, `wind_c` required | Optional, with defaults 4.59, 0.2295 and 2. Remove the old values, or keep all three together and set `wind_function_height` to the height of the wind that they were fitted to, for example 2.0 |
| `floating_algae` | Reads the variable `floating_algae` | Reads the variable `algae_floating` |
| `nitrogen` | | Also needs the variable `organic_nitrogen` |

With Riverine, `depth`, `velocity` and the transported constituents come from the transport model, so they do not need an entry in `variable_map`. Benthic algae and organic matter in the bed are not transported and need a data source. List `riverine` first and give it the same `time_step` as the model; otherwise the run stops with an error.

## Python arguments

Use keyword arguments when you create a process.

| Class | Change |
|---|---|
| `Temperature` | The v2 arguments keep their order. New arguments are keyword-only |
| `Nitrogen`, `FloatingAlgae`, `BenthicAlgae` | The first argument is now `parameters`, a dictionary of NSM1 parameters. In v2 it was `time_step`, so `Nitrogen(timedelta(seconds=30))` must become `Nitrogen(time_step=timedelta(seconds=30))` |
| `Nitrogen`, `FloatingAlgae`, `BenthicAlgae` | Rates that are not given come from the NSM1 parameter tables in `clearwater_modules_v3.parameters`. The v2 defaults were 0 or 1 for most rates |
| `Nitrogen` | `ammonium_decay_rate` and `ammonium_decay_theta` are not accepted. Ammonium is lost by nitrification: set `nitrification_rate` and `nitrification_theta` |
| `Nitrogen` | `settling_velocity` is not accepted. Set `vson_20` in `parameters` for organic nitrogen |
| `Nitrogen` | `death_rate` is not accepted. Set the death rate of `FloatingAlgae` |
| `Nitrogen` | `float_algea_faction_uptake_from_nitrate` is not accepted. The fraction is calculated at each step; `PN` in `parameters` sets the preference for ammonium |
| `FloatingAlgae`, `BenthicAlgae` | `ratio_chla_carbon`, `ratio_chla_nitrogen` and `ratio_chla_phosphorus` are not accepted. Set the weights of carbon, nitrogen, phosphorus and chlorophyll in algae in `parameters` |

## Differences in results

A v2 configuration does not give the same numbers in v3.

| Change | Effect |
|---|---|
| Latent heat of vaporization uses the water temperature in deg C; v2 used kelvin | Latent heat about 36 percent larger at 20 deg C, so more evaporative cooling |
| The wind function uses the wind at 7 m. The supplied wind is taken as measured at 2 m and multiplied by 1.165 | More evaporation and sensible heat in wind. `wind_function_height: 2.0` uses the wind as supplied |
| Default wind coefficients | Only for runs that do not set the three wind coefficients |
| Richardson number stability function is off by default; v2 always used it | Different evaporation and sensible heat, most of all in light wind. With `use_richardson_stability: true` it uses the wind at 2 m and is 1 at zero wind |
| The heat budget is linearized and solved exactly over each step; v2 takes an explicit step | Nearly none in deep water. In shallow water with a long step, v3 comes to the equilibrium temperature where v2 can oscillate |
| Water does not become colder than 0 deg C | Only in freezing weather. `minimum_water_temperature: null` turns it off |
| Sediment thermal diffusivity 0.0432 m2/day (v2: 0.0061) and specific heat 1673 J/kg/C (v2: 1000) | More heat exchange with the sediment |
| Sediment temperature changes during the run | Set `evolve_sediment_temperature: false` to prescribe it, as in v2 |
| Coupled `depth` is the mean water depth in m; v2 passed the wetted surface area | All processes that use depth |
| No process runs at the start time, where the state is the initial condition | One step less than in v2 for the same period |
| A data source for a variable that a process calculates gives only its initial condition | Leave out the process to prescribe the variable |
| NSM1: algal growth uses no more than the dissolved inorganic carbon present; v1 and Fortran have no such limit | Less growth in water with very little inorganic carbon. No change where inorganic carbon is sufficient |
| NSM1: hydrolysis of organic nitrogen adds alkalinity; v1 and Fortran omit this | Higher alkalinity, by 3.57 mg-CaCO3/L per mg-N/L hydrolyzed. Set `use_OrgN_alkalinity: false` in `alkalinity` to omit it |

To reproduce the v2 settings for stability, wind height, minimum temperature and sediment, use:

```yaml
- temperature:
    use_richardson_stability: true
    wind_function_height: 2.0
    minimum_water_temperature: null
    sediment_diffusivity: 0.0061
    sediment_specific_heat: 1000.0
    evolve_sediment_temperature: false
```
