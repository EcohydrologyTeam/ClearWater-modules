# Wind function of the Temperature process

The latent and sensible heat fluxes of `Temperature` use the wind function

```
f(W) = S(Ri) * (a + b * W^c) / 1e6        W and f in m/s, W at wind_function_height above the water
```

where `a`, `b` and `c` are the constructor arguments `wind_a`, `wind_b` and `wind_c`, and `S(Ri)` is the stability function of the bulk Richardson number. The latent heat flux in W/m2, with the pressure `P` and the vapor pressures in mb, is

```
q_latent = 0.622 / P * Lv * rho_w * f(W) * (e_s - e_a)
```

## Default coefficients

| Argument | Default | CE-QUAL-W2 counterpart |
|---|---|---|
| `wind_a` | 4.59 | `AFW = 9.2 W/m2/mmHg` |
| `wind_b` | 0.2295 | `BFW = 0.46 W/m2/mmHg/(m/s)^2` |
| `wind_c` | 2.0 | `CFW = 2` |

The coefficients are those of Brady, Graves and Geyer (1969), in the units of this module. QUAL2K and CE-QUAL-W2 use the same coefficients. CE-QUAL-W2 computes `q_latent = (AFW + BFW * W^CFW) * (e_s - e_a)` with the vapor pressures in mmHg. Setting the two expressions equal gives

```
a = AFW / 1.33322 * 1e6 * P / (0.622 * Lv * rho_w)
  = 9.2 / 1.33322 * 1e6 * 1013.25 / (0.622 * 2.45228e6 * 998.207) = 4.59
b = a * BFW / AFW = 0.2295
```

with 1.33322 mb per mmHg, P = 1013.25 mb, and at 20 deg C a latent heat of 2.45228e6 J/kg and a water density of 998.207 kg/m3. CE-QUAL-W2 has no pressure term and no stability function, so the two models give the same latent heat only near sea-level pressure with `wind_function_height=2.0`, and with `use_richardson_stability=False`, which is the default.

The three coefficients belong together: `wind_b` has units that depend on `wind_c`. When one is changed, set all three. `wind_c` must be greater than 0 and not greater than 3. Values other than 1 and 2 give a warning, because published coefficient sets use a linear or a quadratic wind term.

## Height of the wind

The registered `wind_speed` is converted before it is used:

```
W = wind_speed * shelter * ln(zf / z0) / ln(z / z0)
```

`zf` is `wind_function_height` (default 7.0 m), the height that the coefficients apply to. It is 7 m in Thomann and Mueller (1987), Chapra (1997, Eq. 30.22) and QUAL2K, and 2 m in CE-QUAL-W2. Set 2.0 to follow CE-QUAL-W2. With your own coefficients, set the height of the wind that they were fitted to. `z` is `wind_input_height` (default 2.0 m; use 10.0 for a standard weather station) and `z0` is `surface_z0` (default 0.001 m). `shelter` is the registered variable `wind_shelter_coefficient` when there is one, for example one value per cell, and the constructor argument `wind_shelter` (default 1.0) otherwise. With the default values, wind measured at 2 m is multiplied by 1.165.

## Stability function

The Richardson number uses the wind at 2 m and is limited to the range -1 to 2.

| Condition | S(Ri) |
|---|---|
| `Ri < -0.01` (unstable) | `(1 - 22 * Ri)^0.80` |
| `-0.01 <= Ri < 0.01` (neutral) | 1 |
| `Ri > 0.01` (stable) | `(1 + 34 * Ri)^-0.80` |

The largest value is 12.3, reached in light wind over water warmer than the air. The function is off by default (`use_richardson_stability=False`), which sets it to 1. Set the option to `True` to use it.

## References

- Brady, D.K., W.L. Graves, and J.C. Geyer (1969). *Surface Heat Exchange at Power Plant Cooling Lakes.* Cooling Water Discharge Research Project Report 5, Edison Electric Institute, New York.
- Chapra, S.C. (1997). *Surface Water-Quality Modeling.* McGraw-Hill.
- Thomann, R.V., and J.A. Mueller (1987). *Principles of Surface Water Quality Modeling and Control.* Harper & Row.
