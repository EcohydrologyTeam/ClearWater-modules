"""Salinity conversion utilities (S4-2.5 salinity foundation).

ClearWater is a first-class estuary tool (Lake Pontchartrain; ACTIONS
project). Salinity is a model-wide per-cell forcing (practical salinity,
PSU). These pure helpers convert it to the quantities the
salinity-sensitive kinetics need:

* :func:`ionic_strength_from_salinity` — for the S4-3 carbonate
  apparent constants K1/K2/Kw(T,I) and CO2 KH(T,I) (D-A-3).
* :func:`practical_salinity_from_specific_conductance` — the
  "both-configurable" input adapter (D-SAL-2): callers may supply
  ``specific_conductance`` instead of ``salinity``.

**S=0 contract:** every consumer multiplies a salting-out / activity
factor that is exactly ``1`` at ``salinity = 0`` and
``ionic_strength_from_salinity(0) == 0.0`` exactly, so the default
(freshwater) path is bit-identical to 6c10f36 (the S4-2.5 structural
gate; no re-baseline).

**Constant provenance (V&V):**
* The ionic-strength relation is the standard Millero form — safe to
  state.
* The specific-conductance→PSU polynomial uses the USGS / Schemel
  (2001) estuary coefficients (the Lake-Pontchartrain-appropriate
  standard). Coefficients are cited; **verify against Schemel (2001),
  USGS, at the S4-2.5 review/gate** (the Tier-6 cross-check is the
  numeric validation). Marked FIXME(s4-2.5-review).
"""

from __future__ import annotations

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike


def ionic_strength_from_salinity(salinity: ArrayLike) -> ArrayLike:
    """Ionic strength I (mol/L) from practical salinity S (PSU).

    Standard relation (Millero, 1982; widely used in aquatic carbonate
    chemistry):

        I = 19.92 * S / (1000 - 1.005 * S)

    ``I(0) == 0.0`` exactly (freshwater limit -> the S=0 bit-identical
    contract for the S4-3 carbonate constants).
    """
    return 19.92 * salinity / (1000.0 - 1.005 * salinity)


def practical_salinity_from_specific_conductance(
    specific_conductance: ArrayLike,
) -> ArrayLike:
    """Practical salinity S (PSU) from specific conductance at 25 C
    (uS/cm). USGS / Schemel (2001) estuary polynomial.

        R = SC / 53087
        S = a0 + a1*R^0.5 + a2*R + a3*R^1.5 + a4*R^2 + a5*R^2.5

    Assumes ``specific_conductance`` is already temperature-normalized
    to 25 C (the USGS reporting convention). ``SC=0 -> S=a0`` (≈0).

    FIXME(s4-2.5-review): verify a0..a5 + the 53087 reference against
    Schemel (2001), USGS Water-Resources Investigations, before the
    S4-2.5 gate sign-off; the Tier-6 cross-check pins the magnitude.
    """
    a0, a1, a2 = 0.0120, -0.2174, 25.3283
    a3, a4, a5 = 13.7714, -6.4788, 2.5842
    r = specific_conductance / 53087.0
    # Guard the fractional powers against tiny negatives from noise.
    if isinstance(r, xr.DataArray):
        r = xr.where(r < 0.0, 0.0, r)
    else:
        r = np.where(np.asarray(r) < 0.0, 0.0, r)
    rs = r ** 0.5
    s = (
        a0
        + a1 * rs
        + a2 * r
        + a3 * r * rs
        + a4 * r * r
        + a5 * r * r * rs
    )
    if isinstance(s, xr.DataArray):
        return xr.where(s < 0.0, 0.0, s)
    return np.where(np.asarray(s) < 0.0, 0.0, s)


def resolve_salinity(
    salinity: ArrayLike | None,
    specific_conductance: ArrayLike | None,
) -> ArrayLike:
    """Both-configurable resolver (D-SAL-2): practical salinity takes
    precedence; fall back to converting specific conductance; else 0.0
    (freshwater -> bit-identical).
    """
    if salinity is not None:
        return salinity
    if specific_conductance is not None:
        return practical_salinity_from_specific_conductance(
            specific_conductance
        )
    return 0.0
