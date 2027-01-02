# Wind shelter in wind-driven gas exchange

`DOX`, `N2` and `Carbon` compute the wind-driven gas transfer velocity at 20 deg C with `utils.reaeration.kaw_20`. The published formulas use the wind at 10 m, so the registered wind is converted first:

```
U10 = wind_speed * wind_shelter * (10 / wind_input_height)^0.143
```

`wind_shelter` is the registered variable `wind_shelter_coefficient` when there is one and 1.0 otherwise. `Temperature` reads the same variable, so one shelter field applies to heat exchange and to gas exchange. The shelter factor is applied to the wind before the formula is chosen, because several of the formulas change form at a wind speed limit.
