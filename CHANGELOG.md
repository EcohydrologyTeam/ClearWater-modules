# Changelog

All notable changes to ClearWater-Modules are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/).

---

## [v0.5.0]

This release adds `clearwater_modules_v3`, the Aquatic Processes Library (APL): water temperature (TSM) and the complete set of NSM1 processes, run from a YAML file, alone or coupled to ClearWater-riverine. Use it for new work. `clearwater_modules` (v1) and `clearwater_modules_v2` are unchanged and stay available.

The APL needs ClearWater-data 0.2.0 or later. Coupled runs need ClearWater-riverine 0.9.0 or later.

### Added: processes

- `FloatingAlgae`, `BenthicAlgae`, `Nitrogen`, `Phosphorus`, `Carbon`, `DOX`, `CBOD`, `POM`, `N2`, `Pathogen` and `Alkalinity` (with pH), in addition to `Temperature` and `Riverine`. Each process can run alone or with the others.
- Heat flux and kinetic rate diagnostics, and the equilibrium water temperature. They are saved when a variable of that name is registered. `balgae_chlorophyll` is the chlorophyll in benthic algae (mg-Chla/m2), and `total_dissolved_gas` is in percent of saturation and includes N2 and oxygen.
- Exchange of oxygen, N2 and CO2 with the air is solved exactly over each time step, together with the other sources and sinks of the gas. It is stable in shallow cells at any time step, and steady concentrations do not depend on the time step.
- Pathogen loss by death, light and settling is solved exactly over each time step. The concentration does not become negative, and a longer time step gives the same result while temperature, light and depth are constant. The three reported rates are means over the step.
- One set of reaeration settings for oxygen, N2 and CO2. Set them on `dox`, `n2` or `carbon`. Different values on two of them raise an error, unless the process has `reaeration_override: True`.
- `hydraulic_reaeration_option` 10, the default, is the complete QUAL2K rule of Covar (1976), which selects the formula by depth and velocity. Option 5 is the legacy NSM method, which selects by depth only and gives lower values in fast water deeper than 0.61 m: at 1 m and 1 m/s, option 10 is 28 percent higher.
- `salinity` (ppt), as a variable or a parameter of `dox` and `n2`, lowers the gas saturation.
- `lambdad` adds light extinction by dissolved organic carbon. It is 0 by default.
- `f_nh4_mortality` and `f_tip_mortality`, the fractions of the N and P of dead algae released directly to ammonium and inorganic phosphorus. Both are 0 by default.
- `minimum_water_temperature`, 0 deg C by default. The heat that the limit withholds is kept in `minimum_temperature_heat` (J in each cell). Ice is outside the scope of the module.
- Water temperature is solved over each time step from the heat budget linearized at the start of the step. It is stable at any depth and time step, and does not pass the equilibrium temperature. For short steps in deep water it equals the explicit step of v2. The saved heat fluxes are means over the step.
- Optional stability measures for very shallow water, off by default: `q_net_depth_ramp_ref` reduces the heat flux, and `dTdt_max_per_hour` limits the rate of temperature change.
- `dic_clip_source_rate` on `Carbon` and `dox_clip_source_rate` on `DOX`, the carbon and oxygen added when a sink would take the concentration below zero.

### Added: configuration and coupling

- Two-way exchange of 14 NSM1 constituents and water temperature with ClearWater-riverine, in runs with and without chunks. Benthic algae and organic matter in the bed are not transported. Give their initial conditions as data sources.
- Depth and velocity of each cell from ClearWater-riverine. HEC-RAS files in US customary units are converted to SI units for the processes.
- Values for each cell from a CSV file, with `spatial_field` and `value_field`.
- Start from a saved state (`hotstart`) and marking of dry cells (`wet_mask`) in the configuration file.
- Cells without water keep their state.
- These stop the run with an error that names the cause: an unknown configuration key; a variable name that is nearly that of an input; a missing input in a cell with water; weather or a temperature outside its possible range; an option number that does not exist; `riverine` not listed first, or with a time step that differs from that of the model; a process listed twice, or before one whose rates it uses; different time steps for two processes that exchange mass; different values of a shared parameter; a sediment layer too thin for the time step; and `use_SedFlux` on `carbon` without `JDIC`.

### Differences from `clearwater_modules_v2`

[Moving from v2 to v3](docs/migrating_from_v2.md) lists each change and the settings that restore v2 behavior.

- `FloatingAlgae` reads the variable `algae_floating` instead of `floating_algae`, and `Nitrogen` also needs `organic_nitrogen`.
- The first argument of `Nitrogen`, `FloatingAlgae` and `BenthicAlgae` is `parameters` instead of `time_step`. Use keyword arguments. Some arguments that have no term in the NSM1 equations are not accepted.
- The same configuration gives different temperatures:
  - The latent heat of vaporization uses the water temperature in deg C, so evaporation is about 36 percent larger at 20 deg C.
  - The wind coefficients have defaults (4.59, 0.2295 and 2, from Brady, Graves and Geyer, 1969) and apply to wind at 7 m. The supplied wind is converted from `wind_input_height`, 2 m by default. `wind_function_height: 2.0` follows CE-QUAL-W2.
  - The Richardson number stability function is off by default. Set `use_richardson_stability: true` to use it.
  - `sediment_diffusivity` is 0.0432 m2/day (v2: 0.0061) and `sediment_specific_heat` is 1673 J/kg/C (v2: 1000), and the sediment temperature changes during the run.
  - Water does not become colder than 0 deg C.
- Coupled runs use the mean water depth.

### Differences from v1 and the NSM1 Fortran

[Parameter defaults and their sources](src/clearwater_modules_v3/parameter_defaults_corrections.md) lists each difference.

- Benthic algae rates at 20 deg C are 1.0 (maximum growth), 0.1 (respiration) and 0.1 (death) 1/day, instead of 0.4, 0.2 and 0.3.
- The background light extinction `lambda0` is 0.2 1/m instead of 0.02, for floating algae, benthic algae and pathogens.
- The denitrification rate `kdnit_20` is 0.05 1/day (CE-QUAL-W2) instead of 0.002, and the pathogen loss by light `apx` is 0.086 1/day per W/m2 (Chapra, 1997) instead of 1.0.
- `Carbon` calculates the fraction of dissolved inorganic carbon that is free CO2 from alkalinity, inorganic carbon and temperature, instead of the constant 0.2. Set `FCO2` to use a constant.
- Growth of floating and benthic algae together uses no more than the dissolved inorganic carbon present at the start of each step. `algal_carbon_limitation` and `balgae_carbon_limitation` report the limit.
- Hydrolysis of organic nitrogen to ammonium adds 1 equivalent of alkalinity per mole of nitrogen. Set `use_OrgN_alkalinity: false` in `alkalinity` to omit it. Denitrification adds 1 equivalent per mole instead of 4.
- `use_OrgN=False` and `use_OrgP=False` send the N and P of dead algae to ammonium and inorganic phosphorus.

### Packaging and tests

- The wheel contains `clearwater_modules`, `clearwater_modules_v2` and `clearwater_modules_v3`. The distribution version is that of `clearwater_modules_v3`.
- `pip install "clearwater_modules[pip-fallback]"` also installs ClearWater-data and ClearWater-riverine from GitHub.
- xarray 2025.9.1 or later is needed.
- The file `example_config.yml` in the root folder is removed. `python -m clearwater_modules_v3.config` writes an example configuration.
- `pytest` runs `tests/v3` by default, and so does the workflow for pull requests, on Windows, Linux and macOS. Run the tests of the older packages with `pytest tests --ignore=tests/v3`.
- `pixi.lock` uses format 7, which needs pixi 0.68.0 or later.

---

## [v0.4.0] — 2026-05-22

> 104 commits to `main` by @ptomasula, @jrutyna, @aufdenkampe, and @sjordan29
> spanning 2025-05-14 through 2026-05-05

This release is a ground-up architectural refactor with a custom variable-registry framework, YAML-driven configuration, protocol-decoupled I/O, chunked Zarr output, and tightly coupled integration with [ClearWater-Riverine](https://github.com/EcohydrologyTeam/ClearWater-riverine). A key enabler is the new **[ClearWater-data](https://github.com/EcohydrologyTeam/ClearWater-data)** package that serves as a purpose-built shared data layer (Xarray + Dask + Zarr) that provides zero-copy data exchange across all ClearWater components, such as  ClearWater-Riverine. The refactor is presently introduced with a new package namespace  `clearwater_modules_v2`, which will temporily sit alongside the legacy `clearwater_modules` package for backwards compatibility and testing. In a future release, the legacy code will be fully replaced by the refactored code under a single `clearwater_modules` namespace.

 and ClearWater-data v0.1.0 was released alongside the spring 2026 refactors of both repositories.

---

### ⚠️ Breaking Changes

- **New package namespace: `clearwater_modules_v2`** — the v2 refactor lives in an entirely
  new top-level package. Users of `clearwater_modules` are not affected immediately, but
  migration to `clearwater_modules_v2` is the intended path forward.
- **Process initialization changed to factory pattern** — the previous conditional loop for
  building process instances is replaced by a factory; any code that directly instantiated
  process classes will need to be updated.
- **`time_step` renamed to `time` in process signatures** — process `__call__` signatures
  now use `time` for the timestep argument.
- **YAML config is now the primary entry point** — the model is initialized from a `.yml`
  config file rather than direct constructor arguments.

---

### 🚀 Major New Features

#### `clearwater_modules_v2`: New Architecture
- A **custom variable-registry framework** inspired by xarray-simlab but without the
  variable-intent system; all state is accessed through a shared `VariableRegistry`.
- **Single shared registry instance** between ClearWater-Modules and ClearWater-Riverine,
  enabling tight coupling without data copying.
- **Space dimension support** propagated to all `DataArrayVariable` objects, aligned with
  the riverine mesh.
- New top-level `model.py` orchestrates process execution, chunking, and output.

#### YAML Configuration System
- Full model setup from a `.yml` config file (`d3ed447`, `c679601`).
- `config/` subpackage: `read.py`, `init.py`, `example.py`, and `example_config.yml`.
- CSV data provider reads boundary/forcing data and writes intermediate input files.
- `__main__.py` entry point for running the model from the command line.

#### Protocol-Decoupled I/O via ClearWater-data

- I/O layer refactored around Python `Protocol` classes, decoupling data sources from
  the model (`a3f6b55`).
- Integrated with the new **[ClearWater-data](https://github.com/EcohydrologyTeam/ClearWater-data)**
  package (`e392bc8`) — created specifically to provide **zero-copy data exchange** between
  ClearWater-Modules, ClearWater-Riverine, and future ClearWater components. It combines
  Xarray (array data model), Dask (lazy/parallel computation), and Zarr (cloud-native chunked
  storage) to scale simulations to millions of grid cells and time steps. ClearWater-data was
  first integrated into ClearWater-Riverine, with ClearWater-Modules adopting the same
  protocols as part of this refactor.
- Output loop with **lazy Zarr writes** (`fef304da`, `931e809`), building on the
  ClearWater-data Zarr storage layer.
- `read zarr` added to getting-started example notebook.

#### Chunked Execution
- **Chunked simulation mode** wired up to match ClearWater-Riverine's chunk architecture
  (`d712c59`).
- Chunk config naming convention aligned with riverine (`3f11bf0`).
- Model uses variable space-dimension information for chunk handling (`4de7c01`).
- Logic added to skip the first TSM step to align process timesteps with riverine
  (`4b1a5f9`).
- Iterative script for running coupled models across different chunk sizes and run
  lengths as part of scalability profiling (#98, `b86c16a`).

#### New and Refactored Processes

**Temperature Simulation Module (TSM) v2**
- Fully rewritten `temperature.py` in `clearwater_modules_v2/processes/`.
- **Richardson number** rework: switched from scalar `if` logic to `xarray.where`
  calls to support array inputs (`d12bb09`).
- **Flipped temperature flux equations fixed**: atmospheric and upwelling longwave flux
  equations were swapped; corrected (`5d8321a`).
- **Optional sediment temperature flag** added (`--use_sediment_temperature`); new pytest
  case implemented for this path (`85f24cf`, `c49a108`).
- Fixed `xarray.where` usage in temperature to work with non-Dataset array-like types
  (`60d08b7`).
- **TSM v2 validated against TSM v1**: first 14 pytest cases from v1 now pass in v2
  (`26ab3ba`, `634246d`).

**Floating Algae**
- New `floating_algae.py` process class added to `clearwater_modules_v2/processes/`
  (`2fa8067`).

**Other Processes**
- `nitrogen.py`, `benthic_algae.py`, `nutrients/` subpackage, and `riverine.py` process
  stubs added to the v2 processes directory.
- `base.py` defines the shared `Process` base class.

#### Configurable Timestep Frequency
- Processes can now run on **decoupled timesteps** — a frequency setting controls how
  often each process fires relative to the model's global timestep (`bd0c522`).

#### Coupled Riverine + TSM Simulation
- Full **linked Riverine/TSM v2 simulation** demonstrated end-to-end (`125dc7b`).
- Fine-mesh coupled simulation working (`91b8e5b`, `d1f900d`).
- Riverine **dynamic plot** integrated with linked simulation output (`21a48b9`).
- Logic to skip first TSM step ensures time alignment between the two models (`209b67f`).

---

### ✨ Improvements

#### Relative Pathing & Configuration
- All file paths resolved **relative to the notebook working directory**, fixing coupling
  bugs when `modules.yml` is called from within riverine runs (related to riverine #133).
- `project_path` scoped to the model, not the repo root (`0d51a18`).
- Example data moved into `examples/data/` subtree; configs aligned accordingly
  (related to ClearWater-data #7, `ffdbfe6`).
- `sumwere_creek_coarse` dataset and associated config YAMLs added to `examples/data/`
  for self-contained demos.

#### Riverine Integration
- `Update Riverine class for format dates` — date formatting aligned between modules
  and riverine (`5ac4400`).
- Riverine set to skip for TS to align process timesteps (`4b1a5f9`).

#### Examples & Documentation
- New **V2 example notebooks**: `01_Getting_Started.ipynb`, `02_Configuration_Files.ipynb`,
  `03_Example_TSM.ipynb` in `examples/V2/`.
- Linked Riverine/TSM v2 example notebook (coarse mesh and fine mesh variants) added to
  `examples/dev_sandbox/`.
- Older notebooks moved to `examples/archive/`.
- `README.md` updated.
- Documentation stubs added to v2 source code (`c6d5098`).

#### Profiling Infrastructure
- New `profiling/modules_runtime/` directory with `coupled.py` and `shared.py` scripts
  for measuring runtime performance of the coupled model.

---

### 🧪 Testing & Validation

| Date | Description |
|------|-------------|
| 2026-01-16 | Initial pytest setup for v2 (`ca19a33`) |
| 2026-01-28 | v2 reproduces v1 default pytest case temperature value (`634246d`) |
| 2026-01-29 | pytest v2 running for first 2 TSM v1 cases (`f8ae787`) |
| 2026-01-29 | First 14 TSM v1 pytest cases passing in v2 (`26ab3ba`) |
| 2026-02-03 | `use_sediment_temperature` pytest case implemented (`c49a108`) |
| 2026-02-03 | Runtime warnings reviewed for two pytest cases (issue #97, `326d45c`) |
| 2026-02-04 | `pytest-cov` working; fixed bug in `mixing_ratio_air` (`dbe0ec7`) |
| — | New `tests/unit/temperature/test_richardson.py` for Richardson number unit tests |

---

### 🐛 Bug Fixes

| Date | Description |
|------|-------------|
| 2025-08-04 | Fixed missed argument update to variable registry (`27bdafb`) |
| 2025-11-12 | Fixed indentation in example config file (`e6f99c9`) |
| 2026-01-16 | Fixed `xarray.where` call to work with non-Dataset array types in temperature (`60d08b7`) |
| 2026-01-22 | Fixed flipped atmospheric / upwelling longwave flux equations in temperature (`5d8321a`) |
| 2026-01-29 | Fixed Richardson number to use `xarray.where` arrays instead of scalar `if` logic (`d12bb09`) |
| 2026-01-29 | Added missing lines in temperature process (`c97388f`) |
| 2026-02-04 | Fixed bug in `mixing_ratio_air` calculation (`dbe0ec7`) |
| 2026-02-20 | Toggled off leftover print statements in model (`f7b0967`) |
| 2026-03-27 | Removed print statements that prevented v1 riverine from running (`c5fcacb`) |
| 2026-04-13 | Fixed relative-pathing bug when modules invoked from riverine context (`0d51a18`) |

---

### 🔧 Dependencies & Tooling

- **`pyyaml` added** as an explicit dependency for YAML config parsing (`53b558`).
- Python environment updated (`pyproject.toml`, `environment.yml`, `2df827c`).
- Pixi lock updated; macOS compatibility fixes applied (`7be3a83`).
- `.vscode/` added to `.gitignore` (`46e5c7c`).
- `conda develop` path updated in examples (`8f90081`).
- `pyproject.toml` version set to `0.4.0-alpha`; version is now dynamic, sourced from
  `src/clearwater_modules_v2/__init__.py`.

---

### 👥 Contributors

| Contributor | Role |
|-------------|------|
| **Paul Tomasula** (@ptomasula) | Lead v2 architect — framework, config, I/O, chunking, temperature processes |
| **Jason M Rutyna** (@jrutyna) | TSM v2 validation, pytest updates, coupled examples |
| **Anthony Aufdenkampe** (@aufdenkampe) | xarray/simlab exploration, pathing, release management |
| **Sarah Jordan** (@sjordan29) | Zarr examples, iterative coupled-run profiling script |

---

## [v0.3.1] — 2026-05-05

**Add profiling pre-refactor** — Baseline profiling of the v1 model added before the v2
architectural refactor began. (PR #102, @aufdenkampe)

---

## [v0.3.0] — 2023-09-25

**Nutrient Simulation Module (NSM)** — Introduced the refactored NSM (originally Fortran 95
by Zhang & Johnson); added phosphorus and pathogen modules, improved xarray pre-initialization,
and comprehensive algae/nitrogen test suites. See [GitHub Release](https://github.com/EcohydrologyTeam/ClearWater-modules/releases/tag/v0.3.0).

---

## [v0.2.0] — 2023-12-04

**OOP Refactor — TSM Fully Functional** — Major architectural modernization to
object-oriented design; TSM fully validated with pytest; ~20–35% performance improvements
via Numba. See [GitHub Release](https://github.com/EcohydrologyTeam/ClearWater-modules/releases/tag/v0.2.0).

---

## [v0.1.0] — 2022-10-12

**Initial Release** — Python ports of TSM, NSM-I, and GSM Fortran modules.
See [GitHub Release](https://github.com/EcohydrologyTeam/ClearWater-modules/releases/tag/v0.1.0).
