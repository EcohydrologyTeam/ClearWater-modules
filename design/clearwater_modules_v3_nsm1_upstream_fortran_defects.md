# Differences from the Fortran in published coefficients

## Alkalinity from denitrification

The default of `r_alkden` in `Alkalinity` is `1/14/1000` eq/mg-N. The NSM1 Fortran (`modAlkalinity.f90`, line 54) and `clearwater_modules` v1 use `4/14/1000`.

Reducing nitrate to nitrogen gas produces one equivalent of alkalinity per mole of nitrogen (Stumm and Morgan, *Aquatic Chemistry*, 3rd edition, chapter 4). CE-QUAL-W2 uses the same value (`water-quality.f90`, line 3157). The nitrification coefficient `r_alkn = 2/14/1000` eq/mg-N, two equivalents per mole, is the same in all three codes.

A v3 run with denitrification therefore gains one quarter of the alkalinity from denitrification that a Fortran or v1 run gains. To compare with those codes, set `r_alkden` to `4/14/1000`.

## Latent heat of vaporization

The temperature Fortran (`modTemperature.f90`, line 396) calculates the latent heat of vaporization in J/kg as `2499999 - 2385.74 * T` with `T` in kelvin, and so do `clearwater_modules` v1 and `clearwater_modules_v2`. `clearwater_modules_v3` uses `T` in deg C. At 20 deg C this gives 2.452 MJ/kg, and the published value is 2.4535 MJ/kg. The latent heat flux at 20 deg C is therefore 36 percent larger than in the other codes.
