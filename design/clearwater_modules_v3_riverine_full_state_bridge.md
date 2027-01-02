# Constituents shared between Riverine and the water quality processes

At initialization and after every transport step, the `Riverine` process registers each constituent of the ClearWater-riverine mesh under the name that the other processes read. A constituent that is not in the mesh is skipped.

| Riverine name | Registry name | Riverine name | Registry name |
|---|---|---|---|
| `Ap` | `algae_floating` | `POC` | `poc` |
| `NH4` | `ammonium` | `DOC` | `doc` |
| `NO3` | `nitrate` | `DIC` | `dic` |
| `OrgN` | `organic_nitrogen` | `CBOD` | `cbod` |
| `N2` | `n2` | `DOX` | `oxygen_dissolved` |
| `TIP` | `tip` | `Alk` | `alkalinity` |
| `OrgP` | `organic_phosphorus` | `PX` | `pathogen` |

`water_temperature` has the same name on both sides.

Benthic algae (`benthic_algae`) and organic matter in the sediment bed (`pom`) stay in their cell and are not transported. Give their initial conditions as data sources. A Riverine constituent named `Ab` or `POM` supplies only the initial condition, with a warning.

By default the coupling is two-way: the registry holds the mesh array itself, so a change made by a water quality process is transported in the next step. With `two_way_coupling: false` for a constituent in the Riverine configuration, the processes get a copy at each step. They react to the transported value, and their changes do not return to the transport solution.
