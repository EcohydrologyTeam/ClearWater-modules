# Light extinction in the algae and pathogen processes

`FloatingAlgae`, `BenthicAlgae` and `Pathogen` compute the light extinction coefficient of the water in every cell and at every step with `utils.light.L`:

```
lambda = lambda0 + lambdas * Solid + lambdam * POC / fcom + lambdad * DOC + lambda1 * Ap + lambda2 * Ap^0.66667
```

`lambda` is in 1/m, `Solid` is suspended solids (mg/L), `POC` is particulate organic carbon (mg-C/L), `DOC` is dissolved organic carbon (mg-C/L) and `Ap` is floating algae (ug-Chla/L).

| Parameter | Default | Units | Meaning |
|---|---|---|---|
| `lambda0` | 0.2 | 1/m | Background extinction by water and color |
| `lambda1` | 0.0088 | 1/m per ug-Chla/L | Algal self-shading, linear term |
| `lambda2` | 0.054 | 1/m per (ug-Chla/L)^(2/3) | Algal self-shading, nonlinear term |
| `lambdas` | 0.052 | L/mg/m | Suspended solids |
| `lambdam` | 0.174 | L/mg/m | Particulate organic matter |
| `lambdad` | 0 | L/mg/m | Dissolved organic carbon; 0 leaves the term out |
| `fcom` | 0.4 | mg-C/mg-D | Carbon fraction of organic matter |

The form and the coefficients `lambda1`, `lambda2`, `lambdas` and `lambdam` are those of QUAL2K (v2.11 manual, Eq. 84 and Table 6). The QUAL2K example workbooks use a background of 0.2 1/m, and CE-QUAL-W2 uses 0.25, or 0.45 when only temperature is simulated.

QUAL2K and CE-QUAL-W2 include color in the background value, so `lambdad` is 0 by default. WASP8 (*The Light Module*, draft of March 30, 2017, Section 4) and the CE-QUAL-ICM manual for Lake Washington have a separate DOC term. WASP8 Table 3 gives the DOC coefficient for each part of visible light: blue 0.514, green 0.289, yellow-orange 0.115 and red 0 L/mg/m. Weighted with the radiation in each band (WASP8 Table 2, 30 to 50 degrees north), the average is 0.18 L/mg/m. WASP8 does not print this average. A user who wants the term can set `lambdad` to 0.18 on one of the three processes and lower `lambda0`, so that color is not counted twice. The model must then supply `doc`.

POC, DOC and floating algae that are not in the model add nothing to the extinction. Suspended solids that are not in the model are taken as the parameter `Solid` (1 mg/L). Benthic algae grow on the bottom and do not shade the water, so `Ap` in `BenthicAlgae` is the floating algae.

`FloatingAlgae` and `BenthicAlgae` use a constant value instead when `use_computed_light_extinction=False`. The constant is `light_attenuation_coefficient` (default 1.0 1/m).
