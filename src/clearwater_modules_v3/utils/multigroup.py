"""Step-1 multi-group helpers.

The algae processes (``FloatingAlgae`` / ``BenthicAlgae``) expose
per-group rate caches that carry an ``algae_group`` / ``balgae_group``
dimension when ``nal`` / ``nalb`` > 1. Downstream consumers (Nitrogen,
Phosphorus, Carbon, DOX, POM, Alkalinity) fold those caches into their
own per-cell ``(cell,)`` kinetics and must therefore collapse the group
dimension at the read boundary.

``collapse_groups`` sums over the group dimension **iff it is present**.
At ``nal == nalb == 1`` the algae processes take the exact pre-refactor
scalar path (Step-1 Phase 2), so the caches have no group dimension and
this helper is an identity -- which is what keeps the single-group
trajectory bit-identical to the terminal gold-standard baseline
(plan Section 1.1).

Resolves multi-group spec Q3 toward a shared helper rather than scattered
inline ``.sum("algae_group")``: a single audited collapse point makes the
nal=1 no-op guarantee structural and avoids per-site reduction errors
across the six consumers (gap analysis R4).
"""

from __future__ import annotations

import xarray as xr

_GROUP_DIMS = ("algae_group", "balgae_group")


def collapse_groups(value):
    """Sum ``value`` over the algae / benthic-algae group dim if present.

    No-op for scalars, plain arrays, or ``DataArray`` values without a
    group dim (the ``nal == nalb == 1`` path). Bit-identical-safe by
    construction: at single-group the producer emits no group dim, so
    this returns ``value`` unchanged.
    """
    if isinstance(value, xr.DataArray):
        dims = [d for d in _GROUP_DIMS if d in value.dims]
        if dims:
            return value.sum(dims)
    return value
