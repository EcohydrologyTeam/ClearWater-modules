# Default of `ksbod_20`, the CBOD settling rate

`CBOD` applies

```
dCBOD/dt = - kbod_tc * DOX / (DOX + KsOxbod) * CBOD    oxidation
           - ksbod_tc * CBOD                           settling
```

`ksbod_20` is a first-order rate in 1/day at 20 deg C, not a settling velocity, so it is not divided by depth. This is the `K3` rate of QUAL2E and the form of the NSM1 Fortran (`modCBOD.f90`, line 114).

| Parameter | Default | Units | Basis |
|---|---|---|---|
| `ksbod_20` | 0.0 | 1/day at 20 deg C | CBOD is dissolved |
| `ksbod_theta` | 1.024 | unitless | Temperature coefficient for settling in QUAL2E and the NSM1 Fortran |

## Why the default is zero

- QUAL2K has no settling of CBOD and carries detritus separately with its own settling velocity. CE-QUAL-W2 has a CBOD settling velocity (CBODS) with a default of 0. NSM1 also has separate particulate pools (POC and POM).
- The NSM1 Fortran default is zero.
- EPA guidance assumes a settling rate of zero for secondary effluent (USEPA 1997, sample calculation B-3).

## When to use another value

Use a nonzero value when the CBOD data include particulate matter that settles, for example downstream of untreated discharges. The rate is the total CBOD removal rate minus the oxidation rate. A QUAL2E application to the Yamuna River in Delhi used 0.9 1/day, in a reach where settling dominated the CBOD removal (Parmar and Keshari). Do not also route the same particulate matter to POC or POM, because it would then settle twice.

## References

- Bowie, G.L., et al. (1985). *Rates, Constants, and Kinetics Formulations in Surface Water Quality Modeling*, 2nd edition. EPA/600/3-85/040.
- Brown, L.C., and T.O. Barnwell (1987). *The Enhanced Stream Water Quality Models QUAL2E and QUAL2E-UNCAS: Documentation and User Manual.* EPA/600/3-87/007.
- [Chapra, S.C., G.J. Pelletier, and H. Tao (2008). *QUAL2K: A Modeling Framework for Simulating River and Stream Water Quality, Version 2.11.*](https://csdms.colorado.edu/csdms_wiki/images/Q2KDocv2_11b8.pdf) Sections 5.5.8 to 5.5.10.
- [Parmar, D.L., and A.K. Keshari. *Calibration and Validation of QUAL2E model on the Delhi stretch of the Yamuna River.*](https://swat.tamu.edu/media/56955/h1-3-parmar.pdf)
- [USEPA (1997). *Technical Guidance Manual for Performing Wasteload Allocations, Book II: Streams and Rivers, Part 1.*](https://19january2021snapshot.epa.gov/sites/static/files/2019-12/documents/technical-guidance-tmdl-book2.pdf)
