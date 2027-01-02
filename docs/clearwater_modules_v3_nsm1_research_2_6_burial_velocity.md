# Default of `vb`, the burial velocity

`vb` is the velocity at which material leaves the active sediment layer by burial, in m/day. The `POM` process uses it in `vb * POM / h2`. The default is 6.85e-6 m/day, which is 2.5 mm/year.

| Source | Value | In m/day |
|---|---|---|
| WASP sediment diagenesis, burial velocity for layer 2 | 6.85e-6 m/day | 6.85e-6 |
| NSM1 Fortran (`modGlobalParam.f90`, line 138; divided by 365 where it is used) | 0.0025 m/year | 6.85e-6 |
| `clearwater_modules` v1 | 0.01 m/day | 0.01 |

With the default and `h2 = 0.1` m, burial removes 6.85e-5 of the POM per day, a time scale of about 40 years. Dissolution (`kpom_20 = 0.1` 1/day) is about 1500 times faster.

The v1 value is 3.65 m/year. Set `vb` to 0.01 to compare with a v1 run. For a site with a measured sediment accumulation rate, convert it with `m/day = (cm/year) / 36500`.

## References

- [USEPA (2017). *WASP Sediment Diagenesis Routines: Model Theory and User's Guide.*](https://www.epa.gov/sites/default/files/2018-05/documents/wasp8_sod_module_v1.pdf) Appendix A.
- Di Toro, D.M. (2001). *Sediment Flux Modeling.* Wiley-Interscience.
