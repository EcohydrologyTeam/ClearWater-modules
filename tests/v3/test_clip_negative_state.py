"""Step index and diagnostics handling of ``clip_negative_state``.

The step index comes from ``diagnostics.current_step`` or the ``step``
argument. Values are clipped, but not counted, when ``diagnostics`` is None.
Arrays and scalars are handled like DataArrays.
"""

from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.utils.numerics import Diagnostics, clip_negative_state


# ---------------------------------------------------------------------------
# Clipping without diagnostics, and for arrays and scalars
# ---------------------------------------------------------------------------


def test_dataarray_input_with_none_diagnostics_clips_without_counting():
    state = xr.DataArray(np.array([1.0, -0.5, 0.0, -2.0]), dims="cell")
    clipped = clip_negative_state(state, "test", diagnostics=None)
    np.testing.assert_array_equal(clipped.values, np.array([1.0, 0.0, 0.0, 0.0]))
    assert isinstance(clipped, xr.DataArray)


def test_ndarray_input_with_diagnostics_clips_and_counts():
    state = np.array([1.0, -0.5, 0.0, -2.0])
    diagnostics = Diagnostics()
    clipped = clip_negative_state(state, "test", diagnostics)
    np.testing.assert_array_equal(clipped, np.array([1.0, 0.0, 0.0, 0.0]))
    assert isinstance(clipped, np.ndarray)
    assert diagnostics.clip_events == {"test": 2}


def test_ndarray_input_with_none_diagnostics_clips_without_counting():
    state = np.array([1.0, -0.5, 0.0, -2.0])
    clipped = clip_negative_state(state, "test", diagnostics=None)
    np.testing.assert_array_equal(clipped, np.array([1.0, 0.0, 0.0, 0.0]))
    assert isinstance(clipped, np.ndarray)


def test_scalar_input_with_diagnostics_clips_and_counts():
    diagnostics = Diagnostics()
    clipped = clip_negative_state(-1.5, "scalar", diagnostics)
    assert clipped == 0.0
    assert diagnostics.clip_events == {"scalar": 1}


def test_scalar_input_with_none_diagnostics_clips_silently():
    clipped = clip_negative_state(-1.5, "scalar", diagnostics=None)
    assert clipped == 0.0


def test_scalar_positive_input_unchanged():
    assert clip_negative_state(1.5, "scalar", Diagnostics()) == 1.5
    assert clip_negative_state(1.5, "scalar", None) == 1.5


def test_dataarray_all_nonnegative_unchanged_with_none_diagnostics():
    state = xr.DataArray(np.array([1.0, 2.0, 3.0]), dims="cell")
    clipped = clip_negative_state(state, "test", diagnostics=None)
    # No clipping needed; identity preserved.
    np.testing.assert_array_equal(clipped.values, state.values)


def test_dataarray_preserves_coords_and_attrs():
    state = xr.DataArray(
        np.array([1.0, -0.5, 0.0]),
        dims="cell",
        coords={"cell": [0, 1, 2]},
        attrs={"units": "mg/L"},
        name="ammonium",
    )
    clipped = clip_negative_state(state, "ammonium", diagnostics=None)
    assert clipped.dims == state.dims
    np.testing.assert_array_equal(clipped.coords["cell"].values, state.coords["cell"].values)
    assert clipped.attrs == state.attrs
    assert clipped.name == state.name


# ---------------------------------------------------------------------------
# Step index taken from diagnostics.current_step
# ---------------------------------------------------------------------------


def test_default_current_step_minus_one_logs_as_none():
    """A fresh Diagnostics() has current_step=-1; clip log records use
    step=None."""
    diagnostics = Diagnostics()
    assert diagnostics.current_step == -1
    state = xr.DataArray(np.array([-1.0]), dims="cell")
    clip_negative_state(state, "test", diagnostics)
    assert len(diagnostics.clip_log) == 1
    assert diagnostics.clip_log[0]["step"] is None


def test_current_step_set_by_caller_propagates_to_log():
    diagnostics = Diagnostics()
    diagnostics.current_step = 42
    state = xr.DataArray(np.array([-1.0, -2.0]), dims="cell")
    clip_negative_state(state, "test", diagnostics)
    for record in diagnostics.clip_log:
        assert record["step"] == 42


def test_explicit_step_kwarg_overrides_current_step():
    """Callers can pass ``step`` explicitly."""
    diagnostics = Diagnostics()
    diagnostics.current_step = 42
    state = xr.DataArray(np.array([-1.0]), dims="cell")
    clip_negative_state(state, "test", diagnostics, step=99)
    assert diagnostics.clip_log[0]["step"] == 99


def test_scalar_clip_propagates_current_step():
    diagnostics = Diagnostics()
    diagnostics.current_step = 7
    clip_negative_state(-0.5, "scalar", diagnostics)
    assert diagnostics.clip_log[0]["step"] == 7


# ---------------------------------------------------------------------------
# Calls that pass diagnostics and step by position or keyword
# ---------------------------------------------------------------------------


def test_back_compat_dataarray_with_diagnostics_no_step_kwarg():
    """Callers may pass diagnostics and no step kwarg. The default is then: clip + count + log
    with step=None when current_step is unset."""
    state = xr.DataArray(np.array([5.0, -1.0, 3.0, -2.0, 0.0]), dims="cell")
    diagnostics = Diagnostics()
    clipped = clip_negative_state(state, "ammonium", diagnostics)

    np.testing.assert_array_equal(clipped.values, [5.0, 0.0, 3.0, 0.0, 0.0])
    assert diagnostics.clip_events == {"ammonium": 2}
    assert len(diagnostics.clip_log) == 2


def test_back_compat_detail_limit_truncation():
    """A clip event larger than detail_limit_per_call still emits one
    aggregate record after the per-cell records."""
    diagnostics = Diagnostics(detail_limit_per_call=3)
    state = xr.DataArray(-np.ones(10), dims="cell")
    clip_negative_state(state, "test", diagnostics)
    assert diagnostics.clip_events == {"test": 10}
    # 3 per-cell records + 1 aggregate
    assert len(diagnostics.clip_log) == 4
    assert diagnostics.clip_log[-1]["cell_index"] == "clipped_aggregate"
    assert diagnostics.clip_log[-1]["n_suppressed"] == 7
