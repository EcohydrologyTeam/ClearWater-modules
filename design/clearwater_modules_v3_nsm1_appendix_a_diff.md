# Rate diagnostics of the NSM1 processes

## 1. Requesting a diagnostic

Each NSM1 process computes intermediate rates, such as the algal growth rate or the nitrification rate. A process writes a rate to the registry only when a variable with that name was registered before the run. Register an array of the same shape as the state variables, and list the name in the output variables to save it. Rates that are not registered are not written.

## 2. Use by other processes

A process also keeps its latest rates as attributes of the same name, and other processes read them there. For example, `DOX` reads `nitrification_flux_rate` from `Nitrogen`. These attributes are always set, whether or not the diagnostic is registered.

## 3. Names

Each name belongs to one process. Units are given where the rate is computed in the module of the process. The names are the `REGISTRY_DIAGNOSTICS` tuple of each class.

| Process | Diagnostics |
|---|---|
| `FloatingAlgae` | `algal_growth_rate`, `algal_respiration_rate`, `algal_death_rate`, `algal_settling_rate`, `algal_orgn_from_mortality_rate`, `algal_orgp_from_mortality_rate`, `algal_poc_from_mortality_rate`, `algal_doc_from_mortality_rate`, `algal_pom_from_settling_rate`, `algal_nh4_uptake_fraction`, `algal_light_limitation`, `algal_nutrient_limitation_n`, `algal_nutrient_limitation_p`, `algal_carbon_limitation` |
| `BenthicAlgae` | `balgae_growth_rate`, `balgae_respiration_rate`, `balgae_death_rate`, `balgae_orgn_from_mortality_rate`, `balgae_orgp_from_mortality_rate`, `balgae_poc_from_mortality_rate`, `balgae_doc_from_mortality_rate`, `balgae_nh4_uptake_fraction`, `balgae_light_limitation`, `balgae_nutrient_limitation_n`, `balgae_nutrient_limitation_p`, `balgae_carbon_limitation`, `balgae_chlorophyll` |
| `Nitrogen` | `nitrification_flux_rate`, `denitrification_flux_rate`, `nh4_from_bed`, `no3_from_bed_denit`, `orgn_hydrolysis_rate`, `orgn_settling_rate`, `nh4_algal_growth_rate`, `no3_algal_growth_rate`, `nh4_algal_resp_rate`, `nh4_balgae_resp_rate` |
| `Phosphorus` | `orgp_hydrolysis_rate`, `orgp_settling_rate`, `tip_settling_rate`, `dip_from_bed`, `orgp_algal_mortality_rate`, `tip_algal_growth_rate`, `tip_balgae_growth_rate` |
| `Carbon` | `poc_hydrolysis_rate`, `doc_dic_oxidation_rate`, `dic_atm_exchange_rate`, `dic_sed_release_rate`, `carbon_algal_resp_rate`, `carbon_balgae_resp_rate`, `carbon_algal_photo_rate`, `carbon_balgae_photo_rate`, `carbon_cbod_oxidation_rate` |
| `DOX` | `dox_sat`, `atm_reaeration_rate`, `dox_nitrification_rate`, `dox_sod_rate`, `sod_rate`, `dox_doc_oxidation_rate`, `dox_cbod_oxidation_rate`, `dox_algal_photo_rate`, `dox_algal_resp_rate`, `dox_balgae_photo_rate`, `dox_balgae_resp_rate` |
| `POM` | `pom_hydrolysis_rate`, `pom_settling_rate`, `pom_algal_mortality_rate`, `pom_balgae_mortality_rate` |
| `CBOD` | `cbod_oxidation_rate`, `cbod_settling_rate` |
| `N2` | `n2_atm_exchange_rate`, `n2_sat`, `total_dissolved_gas`, `n2_denit_source_rate` |
| `Pathogen` | `pathogen_natural_death_rate`, `pathogen_light_death_rate`, `pathogen_settling_rate` |
| `Alkalinity` | `alk_nitrification_sink_rate`, `alk_denitrification_source_rate`, `alk_algal_growth_rate`, `alk_algal_respiration_rate`, `alk_balgae_growth_rate`, `alk_balgae_respiration_rate`, `alk_orgn_hydrolysis_rate` |

`Temperature` has its own list: `q_net`, `q_sensible`, `q_latent`, `q_longwave_up`, `q_longwave_down`, `q_solar`, `q_sediment`, `equilibrium_temperature` and `minimum_temperature_heat`. See `docs/TSM/tsm_v3_diagnostics_guide.md`.
