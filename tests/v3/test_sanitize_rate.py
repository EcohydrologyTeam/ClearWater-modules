"""The shared ``sanitize_rate`` helper.

``utils.numerics.sanitize_rate`` replaces NaN and inf by 0 before the Forward
Euler update:

1. Division by zero (``x / depth`` at ``depth == 0``) gives ``inf``, which
   ``clip_negative_state`` does not remove, because it clips only ``< 0``.
2. DataArrays, NumPy arrays and Python scalars are all handled.
3. DOX, N2, Carbon and Alkalinity import it.
"""
from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.utils.numerics import sanitize_rate


# ---------------------------------------------------------------------------
# Container-type coverage
# ---------------------------------------------------------------------------

def test_sanitize_rate_dataarray_replaces_nan_and_inf_with_zero():
    rate = xr.DataArray(np.array([1.0, np.nan, np.inf, -np.inf, 2.0]))
    out = sanitize_rate(rate)
    np.testing.assert_array_equal(
        out.values, np.array([1.0, 0.0, 0.0, 0.0, 2.0])
    )
    # Container type preserved.
    assert isinstance(out, xr.DataArray)


def test_sanitize_rate_ndarray_replaces_nan_and_inf_with_zero():
    rate = np.array([1.0, np.nan, np.inf, -np.inf, 2.0])
    out = sanitize_rate(rate)
    np.testing.assert_array_equal(out, np.array([1.0, 0.0, 0.0, 0.0, 2.0]))
    assert isinstance(out, np.ndarray)


def test_sanitize_rate_scalar_float_handles_nan_inf_and_finite():
    """Python scalars are handled like arrays."""
    assert sanitize_rate(float("nan")) == 0.0
    assert sanitize_rate(float("inf")) == 0.0
    assert sanitize_rate(float("-inf")) == 0.0
    assert sanitize_rate(1.5) == 1.5
    assert sanitize_rate(0.0) == 0.0


def test_sanitize_rate_dataarray_preserves_coords_and_dims():
    rate = xr.DataArray(
        np.array([1.0, np.inf, 2.0]),
        coords={"x": [10.0, 20.0, 30.0]},
        dims=["x"],
    )
    out = sanitize_rate(rate)
    assert out.dims == rate.dims
    np.testing.assert_array_equal(out.x.values, np.array([10.0, 20.0, 30.0]))


# ---------------------------------------------------------------------------
# inf from x/depth at depth == 0 is sanitized
# ---------------------------------------------------------------------------

def test_sanitize_rate_catches_division_by_zero_depth():
    """``x / depth`` at ``depth == 0`` is ``inf``, which a check for NaN
    alone does not find."""
    x = xr.DataArray(np.array([1.0, 2.0, 3.0]))
    depth = xr.DataArray(np.array([1.0, 0.0, 1.0]))
    with np.errstate(divide="ignore"):
        rate = x / depth
    # Confirm the unsanitized rate is indeed inf at the dry cell.
    assert np.isinf(rate.values[1])
    out = sanitize_rate(rate)
    np.testing.assert_array_equal(out.values, np.array([1.0, 0.0, 3.0]))


# ---------------------------------------------------------------------------
# Process modules that import the shared helper
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("module_name", [
    "clearwater_modules_v3.processes.dox",
    "clearwater_modules_v3.processes.n2",
    "clearwater_modules_v3.processes.carbon",
    "clearwater_modules_v3.processes.alkalinity",
])
def test_process_module_imports_sanitize_rate(module_name):
    """The module uses the shared ``sanitize_rate`` helper."""
    import importlib
    module = importlib.import_module(module_name)
    assert hasattr(module, "sanitize_rate"), (
        f"{module_name} should import sanitize_rate from utils.numerics"
    )
