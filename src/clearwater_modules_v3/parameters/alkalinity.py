"""v3 NSM1 alkalinity parameter defaults.

Consumed by: ``Alkalinity`` Process.
Source: v1 ``clearwater_modules/nsm1/constants.py`` ``AlkalinityStaticVariables`` /
``DEFAULT_ALKALINITY``.

Differences from v1 and Fortran:

* ``r_alkden`` is ``1/14/1000`` eq/mg-N. Denitrification produces 1 eq of
  alkalinity per mole of NO3-N reduced (NO3- -> 1/2 N2), per CE-QUAL-W2
  ``water-quality.f90:3157`` and Stumm & Morgan, *Aquatic Chemistry* 3rd ed.
  (Ch. 4, alkalinity changes from N redox). v1 and Fortran
  (``modAlkalinity.f90:54``) use ``4/14/1000``; see
  ``design/clearwater_modules_v3_nsm1_upstream_fortran_defects.md``.
  On the same basis ``r_alkn = 2/14/1000``, because nitrification consumes
  2 eq/mol-N.
* ``r_alkorgn`` and ``use_OrgN_alkalinity``: hydrolysis of organic N to
  ammonium (R-NH2 + H2O + H+ -> R-OH + NH4+) produces 1 eq/mol-N. v1 and
  Fortran (``modAlkalinity.f90``) omit this term.

``r_*`` entries are stoichiometric ratios for alkalinity sources/sinks:
algal photosynthesis, algal N uptake, nitrification, denitrification,
hydrolysis of organic N, and the benthic algae terms.
"""

DEFAULTS: dict[str, float | int | bool] = {
    'r_alkaa': 14.0 / 106.0 / 12.0 / 1000.0,    # eq/mg-C; alk stoich for algal photosynthesis (Alk source)
    'r_alkan': 18.0 / 106.0 / 12.0 / 1000.0,    # eq/mg-C; alk stoich for algal N uptake (Alk sink)
    'r_alkn': 2.0 / 14.0 / 1000.0,              # eq/mg-N; alk stoich for nitrification (Alk sink)
    'r_alkden': 1.0 / 14.0 / 1000.0,            # eq/mg-N; alk stoich for denitrification (Alk source). 1 eq/mol-N (NO3- -> 1/2 N2); CE-QUAL-W2 water-quality.f90:3157 + Stumm & Morgan. v1 and Fortran modAlkalinity.f90:54 use 4/14/1000.
    'r_alkorgn': 1.0 / 14.0 / 1000.0,           # eq/mg-N; alk stoich for hydrolysis of organic N to NH4 (Alk source). 1 eq/mol-N
    'use_OrgN_alkalinity': True,                # bool; include the organic N hydrolysis term. False omits it, as v1 and Fortran do
    'r_alkba': 14.0 / 106.0 / 12.0 / 1000.0,    # eq/mg-C; alk stoich for benthic algae photosynthesis
    'r_alkbn': 18.0 / 106.0 / 12.0 / 1000.0,    # eq/mg-C; alk stoich for benthic algae N uptake
}
