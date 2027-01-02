[![Tests Status](https://github.com/EcohydrologyTeam/ClearWater-modules/actions/workflows/ci.yml/badge.svg)](https://github.com/EcohydrologyTeam/ClearWater-modules/actions/workflows/ci.yml)
[![Coverage](https://codecov.io/gh/EcohydrologyTeam/ClearWater-modules/graph/badge.svg)](https://codecov.io/gh/EcohydrologyTeam/ClearWater-modules)

# ClearWater Modules in Python

The [ClearWater-modules](https://github.com/EcohydrologyTeam/ClearWater-modules) package is a collection of water quality and vegetation process simulation modules written in modern Python and designed to flexibly couple with a variety of water transport models, such as HEC-RAS-2D, GSSHA, CE-QUAL-W2, [AdH](https://www.erdc.usace.army.mil/Locations/CHL/AdH/), and others. The U.S. Army Engineer Research and Development Center (ERDC), Environmental Laboratory (EL) develops these modules.

- TSM: Temperature Simulation Module (formerly TEMP), in [`clearwater_modules_v3`](src/clearwater_modules_v3) and [`clearwater_modules`](src/clearwater_modules/tsm)
- NSM1: Nutrient Simulation Module I, in [`clearwater_modules_v3`](src/clearwater_modules_v3) and [`clearwater_modules`](src/clearwater_modules/nsm1)
- GSM: General Constituent Simulation Module, in [`clearwater_modules`](src/clearwater_modules/gsm)
- CSM and MSM: Contaminant and Mercury Simulation Modules, prototypes in [`clearwater_modules`](src/clearwater_modules)
- SSM: Solids Simulation Module (Fortran only)
- RVSM: Riparian Vegetation Simulation Module (Fortran only)

These water quality modules form the central capabilities of the [ClearWater (Corps Library for Environmental Analysis and Restoration of Watersheds)](https://ui.adsabs.harvard.edu/abs/2023EGUGA..2512470S/abstract) software system. The overall goal of the ClearWater system is to couple these water quality simulation capabilities to state-of-the-art hydrologic and hydraulic modeling tools, such as HEC-RAS-2D, CE-QUAL-W2, and GSSHA, allowing users to leverage existing river, reservoir, and watershed models for water quality studies. The Temperature Simulation Module (TSM) and Nutrient Simulation Module (NSM) have been successfully coupled to HEC-RAS-2D models via the [ClearWater-riverine](https://github.com/EcohydrologyTeam/ClearWater-riverine) package.

A secondary goal is to develop a suite of modern Python tools that build on community-developed scientific workflows, standards, and libraries to automate model setup, prepare input datasets, store output data, and visualize results using Python-based user interfaces such as Jupyter Notebooks.

This Python library is a port and modernization of the algorithms and structures originally written in Fortran 95, released as version 1.0 in 2021, and described in:

- Zhang, Zhonglong and Billy E. Johnson. 2016. Aquatic nutrient simulation modules (NSMs) developed for hydrologic and hydraulic models. Vicksburg, MS: Environmental Laboratory, U. S. Army Engineer Research and Development Center (ERDC). Ecosystem Management and Restoration Research Program (EMRRP). ERDC/EL Technical Report 16-1. https://hdl.handle.net/11681/10112
- Zhang, Zhonglong and Billy E. Johnson. 2016. Aquatic contaminant and mercury simulation modules developed for hydrologic and hydraulic models. Vicksburg, MS: Environmental Laboratory, U. S. Army Engineer Research and Development Center (ERDC). Environmental Quality Technology Research Program (EQTRP). ERDC/EL Technical Report 16-8. https://hdl.handle.net/11681/20249
- Johnson, Billy E. and Zhonglong Zhang. 2016. Testing and Validation Studies of the NSMII-Benthic Sediment Diagenesis Module. Vicksburg, MS: Environmental Laboratory, U. S. Army Engineer Research and Development Center (ERDC). Ecosystem Management and Restoration Research Program (EMRRP). ERDC/EL Technical Report 16-11. https://hdl.handle.net/11681/20343

## The packages in this repository

Installing this repository installs three Python packages:

- **`clearwater_modules_v3`**, the Aquatic Processes Library (APL), is the package to use for new work. It has water temperature (TSM) and the full set of NSM1 processes: floating and benthic algae, nitrogen, phosphorus, carbon, dissolved oxygen, CBOD, particulate organic matter, dissolved nitrogen gas, pathogens and alkalinity. Models are set up from a YAML file and can run by themselves or coupled to HEC-RAS-2D transport with ClearWater-riverine.
- **`clearwater_modules_v2`** has water temperature, algae and nitrogen, with the same structure of processes and configuration file as the APL. It is the package of release 0.4.0 and stays available for existing applications. [Moving from v2 to v3](docs/migrating_from_v2.md) describes how to run a v2 configuration with the APL.
- **`clearwater_modules`** (v1) is the first Python port of TSM and NSM1. It stays available for existing applications.

## Using `clearwater_modules_v3`

```python
from clearwater_modules_v3 import init_from_file

model = init_from_file("modules.yml")
model.run()
```

The configuration file names the time period, the processes, the data sources and the output variables. [`examples/data/sumwere_creek_coarse`](examples/data/sumwere_creek_coarse) has a complete coupled example, and [`nsm1_default.yml`](src/clearwater_modules_v3/config/nsm1_default.yml) lists the nutrient processes. The parameters and their defaults are in [`parameters`](src/clearwater_modules_v3/parameters). A key that is not read, a misspelled variable name, or a missing input in a cell with water stops the run with a message that names it.

**Inputs in a coupled run.** ClearWater-riverine supplies `depth`, `velocity`, `volume`, `wetted_surface_area` and the transported constituents, in SI units also for HEC-RAS files in US customary units. Weather, `flow`, `topwidth`, `slope` and `shear_velocity` are data sources. Benthic algae and organic matter in the bed are not transported, so their initial conditions are also data sources.

**Initial conditions.** A data source for a variable that a process calculates, such as `water_temperature` with the `temperature` process, gives the value at the start time. To prescribe a time series of that variable, leave out the process that calculates it.

**Reaeration.** Dissolved oxygen, N2 and CO2 share one set of reaeration settings. Set them on one of `dox`, `n2` and `carbon`. By default the formula follows the QUAL2K rule of Covar (1976), which selects it by depth and velocity (`hydraulic_reaeration_option` 10). Option 5 is the legacy NSM method, which selects by depth only. `reaeration_override: True` on a process lets it use its own settings. Without a velocity from Riverine, a data source or a parameter, the default of 1.0 m/s is used, with a warning.

**Water temperature settings.** These settings of `temperature` control the wind function and the limits on the temperature change:

| Setting | Units | Default | Description |
|---|---|---|---|
| `wind_input_height` | m | 2.0 | Height at which the supplied wind was measured |
| `wind_function_height` | m | 7.0 | Height of the wind in the wind function, as in QUAL2K. The supplied wind is converted to it. 2.0 follows CE-QUAL-W2 |
| `minimum_water_temperature` | deg C | 0.0 | Lowest water temperature. `null` turns it off. The heat withheld is saved as `minimum_temperature_heat` when that variable is registered |
| `q_net_depth_ramp_ref` | m | 0.0 (off) | Optional stability measure with no published source: the net heat flux is multiplied by `min(1, depth / q_net_depth_ramp_ref)` |
| `dTdt_max_per_hour` | deg C/hour | infinity (off) | Optional stability measure with no published source: largest rate of temperature change |

The heat budget is linearized at the start of each time step and solved exactly over the step. It is stable at any depth and time step, and shallow water comes to its equilibrium temperature without passing it. A shorter time step still follows changes in the weather more closely: for 0.05 m of water through a summer day, the largest error is 0.2 deg C at 300 s and 2.7 deg C at 3600 s.

More about the equations, defaults and outputs:

- [Heat flux diagnostics and equilibrium temperature](docs/TSM/tsm_v3_diagnostics_guide.md)
- [Wind function](design/clearwater_modules_v3_tsm_wind_function_specification.md)
- [Shallow and dry cells](design/clearwater_modules_v3_thin_water_skip.md)
- [Light extinction](design/clearwater_modules_v3_light_extinction.md)
- [Suspended solids input and phosphorus partitioning](design/clearwater_modules_v3_solid_input_source.md)
- [Coupling with Riverine](design/clearwater_modules_v3_riverine_process_meshview_compat.md) and the [shared constituents](design/clearwater_modules_v3_riverine_full_state_bridge.md)
- [Rate diagnostics of the NSM1 processes](design/clearwater_modules_v3_nsm1_appendix_a_diff.md)
- [Parameter defaults and their sources](src/clearwater_modules_v3/parameter_defaults_corrections.md)

## Using `clearwater_modules` (v1)

The model classes are `EnergyBudget` in `clearwater_modules.tsm.model` and `NutrientBudget` in `clearwater_modules.nsm1.model`. Call `increment_timestep` to advance one step.

**Coupling with a transport model.** `increment_timestep` accepts `update_state_values`, a dictionary of state variables that replace the values of the previous step.

```python
model.increment_timestep(
    update_state_values={"water_temp_c": transported_temp},
)
```

**Adding a process.** Write a function whose argument names are registered variable names. Then register a variable for the result with `@register_variable(models=...)` and the function as its `process`. The order of calculation follows from the arguments. A variable is `static` (a constant), `state` (integrated over time) or `dynamic` (calculated at each step).

## Tests

From the repository root, in the `dev` environment:

```shell
pytest
```

This runs the tests of `clearwater_modules_v3` in `tests/v3`. The tests of the older packages are run with `pytest tests --ignore=tests/v3`.

Tests of coupled runs are skipped when ClearWater-riverine is not installed. Every pull request runs `tests/v3` on Windows, Linux and macOS.

## Repository Directories

**[`src`](src)** contains the source code: `clearwater_modules` (v1), `clearwater_modules_v2` and `clearwater_modules_v3` (the Aquatic Processes Library).

**[`examples`](examples)** contains tutorials and useful Jupyter Notebooks.

**[`docs`](docs)** contains relevant reference documentation.

**[`tests`](tests)** contains the test suites; the v3 suite lives in [`tests/v3`](tests/v3).

**[`design`](design)** contains descriptions of the equations and data exchange in v3.

## Getting Started

### Installation

Follow these steps to install the ClearWater Modeling System and its dependencies in a custom Python environment.

We recommend using [pixi](https://pixi.prefix.dev/latest/), the next-generation reproducible package management tool built on [conda](https://docs.conda.io/projects/conda/en/stable/) tooling.

If you are new to pixi but familiar with conda, this [Switching from Conda](https://pixi.prefix.dev/latest/switching_from/conda/) documentation succinctly compares similarities and differences.

Alternately, use a conda environment with the same dependencies.

#### 1. Install Pixi

Follow [Pixi Installation](https://pixi.prefix.dev/latest/installation/) instructions for your platform. Version 0.68.0 or later is needed to read the lock file.

#### 2. Clone or Download the ClearWater family of repositories

There are three repositories which house the dependencies for this project. Navigate to each of the repositories listed below and follow the instructions to clone them to your local machine.

- [ClearWater-riverine](https://github.com/EcohydrologyTeam/ClearWater-riverine) transport process simulator
- [ClearWater-data](https://github.com/EcohydrologyTeam/ClearWater-data) data access and storage protocols
- [ClearWater-modules](https://github.com/EcohydrologyTeam/ClearWater-modules) water quality reaction process simulator

From these Github sites, click on the green "Code" dropdown button near the upper right. Select to either "Open in GitHub Desktop" (i.e. git clone) or "Download ZIP". 

We recommend using GitHub Desktop, to most easily manage git workflows by providing excellent visuals for staging commits, exploring commit histories, comparing branches, and resolving merge conflicts in tight integration with Visual Studio Code.

Place your copy of these repos in any convenient location on your computer. Make sure that all are stored in the same directory OR you will need to update the `pyproject.toml` so that the `[pixi.tool.feature.dev.pypi-dependencies]` point to the correct location of your local clones.

#### 3. Create Clearwater Workspace and Python Environments

Create a project-specific Pixi workspace and Python environment(s) from the `pyproject.toml` manifest file.

##### Without local clones

To use the packages without changing them, install from GitHub with pip in any Python 3.11 or later environment. The `pip-fallback` group adds ClearWater-data and ClearWater-riverine, which are not on PyPI:

```shell
pip install "clearwater_modules[pip-fallback] @ git+https://github.com/EcohydrologyTeam/ClearWater-modules.git"
```

##### Developers

Developer instructions install all ClearWater repos in "editable" mode in a second `dev` environment.

From your terminal or console, navigate to the directory of your `Clearwater-modules` clone and execute the following command to create a `dev` environment:

```shell
pixi install -e dev
```

To activate this environment in your shell, run the following:

```shell
pixi shell -e dev
```

You should now be able to run the examples and create your own Jupyter Notebooks!

### Examples

Try running our [03_Example_Coupled_TSM_and _Riverine.ipynb](<examples/03_Example_Coupled_TSM_and _Riverine.ipynb>) Jupyter Notebook.


## Contributing

We welcome your pull request.

## Acknowledgements

This library is developed by ERDC-EL through funding from the ECOMOD project.

Dr. Todd E. Steissberg (ERDC-EL) developed the vision for modernizing TSM, NSM, and related modules into this library, including coding the initial port from Fortran to Python.

The algorithms and structure of this program were adapted from the Fortran 95 version 1.0 of these modules, originally developed by:

- Dr. Billy E. Johnson (ERDC-EL, LimnoTech)
- Dr. Zhonglong Zhang (Portland State University, LimnoTech)
- Mr. Mark Jensen (USACE HEC)
