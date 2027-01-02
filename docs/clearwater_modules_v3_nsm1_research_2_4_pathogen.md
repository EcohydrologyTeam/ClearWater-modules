# Defaults of `apx` and `vx` in the Pathogen process

`Pathogen` applies

```
dPX/dt = - kdx_tc * PX                                           natural death
         - apx * q_solar * (1 - exp(-lambda * H)) / (lambda * H) * PX    death by sunlight
         - vx / H * PX                                           settling
```

where `q_solar` is total solar radiation at the water surface (W/m2), `lambda` is the light extinction coefficient (1/m) and `H` is the depth (m). The middle term is the average over the depth of light that decreases exponentially, as in QUAL2K (section 5.5.20.1) and Chapra (1997, Eq. 27.9).

| Parameter | Default | Units | Source |
|---|---|---|---|
| `apx` | 0.086 | 1/day per W/m2 | Chapra (1997, Eq. 27.4) |
| `vx` | 1.0 | m/day | QUAL2K example workbooks |

Loss rates depend on the organism and the site. Calibrate both values.

## `apx`: rate of death per unit of sunlight

Chapra (1997, Eq. 27.4) gives the loss by light as `k = alpha * I`, with `k` in 1/day, `I` the light averaged over depth in ly/hour, and `alpha` approximately 1 for total coliform. One ly/hour is 11.62 W/m2, so the value is 1 / 11.62 = 0.086 1/day per W/m2.

The value applies to total solar radiation. `Pathogen` therefore uses `q_solar` and not the photosynthetically active part of it.

The rate for fecal coliform can be lower. A value of 0.017 1/day per W/m2 is attributed to Auer and Niehaus (1993).

## `vx`: settling velocity

The QUAL2K example workbooks use 1.0 m/day. The value applies to coliform attached to particles. A value of 1.38 m/day is attributed to Auer and Niehaus (1993).

## References

- [Auer, M.T., and S.L. Niehaus (1993). Modeling fecal coliform bacteria I: Field and laboratory determination of loss kinetics. *Water Research* 27(4):693-701.](https://www.sciencedirect.com/science/article/abs/pii/004313549390179L)
- Chapra, S.C. (1997). *Surface Water-Quality Modeling.* McGraw-Hill.
- [Chapra, S.C., G.J. Pelletier, and H. Tao (2008). *QUAL2K: A Modeling Framework for Simulating River and Stream Water Quality, Version 2.11.*](https://csdms.colorado.edu/csdms_wiki/images/Q2KDocv2_11b8.pdf)
