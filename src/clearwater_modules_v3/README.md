# clearwater_modules_v3

The Aquatic Processes Library calculates water temperature (TSM) and nutrient cycling (NSM1) in Python. Each group of constituents is a process class. A model runs any set of processes from a YAML file, by itself or coupled to HEC-RAS-2D transport with ClearWater-riverine.

## Processes

| Name in the configuration file and class | Calculates |
|---|---|
| `riverine`, `Riverine` | Transport, by ClearWater-riverine |
| `temperature`, `Temperature` | Water and sediment temperature |
| `floating_algae`, `FloatingAlgae` | Phytoplankton |
| `benthic_algae`, `BenthicAlgae` | Algae on the bottom |
| `nitrogen`, `Nitrogen` | Ammonium, nitrate, organic nitrogen |
| `phosphorus`, `Phosphorus` | Total inorganic and organic phosphorus |
| `carbon`, `Carbon` | Particulate, dissolved organic and dissolved inorganic carbon |
| `dox`, `DOX` | Dissolved oxygen |
| `cbod`, `CBOD` | Carbonaceous biochemical oxygen demand |
| `pom`, `POM` | Particulate organic matter in the sediment bed |
| `n2`, `N2` | Dissolved nitrogen gas and total dissolved gas |
| `pathogen`, `Pathogen` | Pathogen indicator |
| `alkalinity`, `Alkalinity` | Alkalinity and pH |

## Running a model

```python
from clearwater_modules_v3 import init_from_file

model = init_from_file("modules.yml")
model.run()
```

`python -m clearwater_modules_v3.config` writes an example configuration file with comments. Processes run in the order of the file. List `riverine` first, and list a process before the processes that use its rates.

The wind function of `temperature` has the coefficients of Brady, Graves and Geyer (1969) and uses the wind at 7 m, as in QUAL2K. Set `wind_function_height: 2.0` to follow CE-QUAL-W2. Set `use_richardson_stability: true` to also multiply evaporation and sensible heat by the stability function of the Richardson number.

Two sections of the file are optional:

```yaml
hotstart:                           # start from a saved state
  dataset_path: hotstart.nc
  timestep: '2022-05-13 12:00:00'

wet_mask:                           # treat cells as dry
  variable: wetted_surface_area
  threshold: 1.0                    # cells with a larger value are wet
```

To continue a saved run, set `model.start_datetime` to the saved time. Without `timestep`, the saved state at the start time is used.

## More information

- [Moving from `clearwater_modules_v2`](../../docs/migrating_from_v2.md)
- [Parameter defaults and their sources](parameter_defaults_corrections.md)
- [Heat flux diagnostics](../../docs/TSM/tsm_v3_diagnostics_guide.md)
- [Rate diagnostics of the NSM1 processes](../../design/clearwater_modules_v3_nsm1_appendix_a_diff.md)
- [Coupling with Riverine](../../design/clearwater_modules_v3_riverine_process_meshview_compat.md)

The tests are in `tests/v3`.
