# Meaning and default of `h2` in the POM process

`h2` is the thickness of the active sediment layer, in m. The default is 0.1 m.

The state variable `POM` is particulate organic matter in the sediment bed, not in the water. It is `POM2` in the NSM1 Fortran. Material that settles out of the water arrives as a mass per bed area, and dividing by `h2` gives the change of concentration in the layer:

| Term | Expression | Units |
|---|---|---|
| Settling of POC | `vsoc * POC / h2 / fcom` | mg/L/day |
| Settling of floating algae | `vsap * Ap * rda / h2` | mg/L/day |
| Death of benthic algae | `Ab * kdb_tc * Fb * (1 - Fw) / h2` | mg/L/day |
| Burial | `vb * POM / h2` | mg/L/day |

The default of 0.1 m is the thickness of the anaerobic layer in the sediment flux model of Di Toro (2001). QUAL2K uses the same model with a 10 cm lower layer (section 5.6, equation 214, symbol `H2`).

## References

- [Chapra, S.C., G.J. Pelletier, and H. Tao (2008). *QUAL2K: A Modeling Framework for Simulating River and Stream Water Quality, Version 2.11.*](https://csdms.colorado.edu/csdms_wiki/images/Q2KDocv2_11b8.pdf) Section 5.6.
- Di Toro, D.M. (2001). *Sediment Flux Modeling.* Wiley-Interscience.
