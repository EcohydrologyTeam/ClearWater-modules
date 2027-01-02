"""Rates in cells without water.

``Process`` gives a cell without water its state back after ``run``. The rates
that a process stores for other processes and for output are set to 0 there
with ``zero_in_dry_cells``.
"""

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike


def zero_in_dry_cells(rate: ArrayLike, depth: ArrayLike) -> ArrayLike:
    """Return ``rate`` with 0 in the cells whose depth is not above 0.

    This also replaces the NaN and infinite values that division by a depth
    of 0 gives. A rate is returned unchanged when every cell is wet.

    Args:
        rate | any | rate of change.
        depth | m | water depth.
    """
    wet = depth > 0.0
    if np.all(np.asarray(wet)):
        return rate
    if isinstance(rate, xr.DataArray) or isinstance(wet, xr.DataArray):
        return xr.where(wet, rate, 0.0)
    if np.ndim(rate) or np.ndim(wet):
        return np.where(wet, rate, 0.0)
    return 0.0


__all__ = ["zero_in_dry_cells"]
