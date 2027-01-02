"""Hotstart hooks of ``Temperature`` and ``Model``.

- ``Model`` writes the saved state into the ``VariableRegistry`` before
  ``init_process`` runs.
- A process can keep internal state by defining ``to_hotstart()`` and
  ``from_hotstart(state)``. Both are optional.
- ``Temperature`` saves ``__skip_first_time_step``. After a hotstart it is
  ``False`` unless the saved attrs give a value.

The tests call the private ``Model`` methods directly. Full restarts are in
``test_model_end_to_end_v3.py``.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_data.variables import DataArrayVariable, VariableRegistry

from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes.base import Process


# ---------------------------------------------------------------------------
# Test 1: Temperature to_hotstart / from_hotstart round-trip
# ---------------------------------------------------------------------------


def test_temperature_to_hotstart_default_state():
    """A fresh Temperature has __skip_first_time_step = True."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    snapshot = t.to_hotstart()
    assert snapshot == {"temperature.skip_first_time_step": True}


def test_temperature_from_hotstart_default_value_is_false():
    """from_hotstart with empty state defaults to skip=False (don't skip)."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    t.from_hotstart({})
    assert t.to_hotstart() == {"temperature.skip_first_time_step": False}


def test_temperature_from_hotstart_honors_explicit_true():
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    t.from_hotstart({"temperature.skip_first_time_step": True})
    assert t.to_hotstart() == {"temperature.skip_first_time_step": True}


def test_temperature_from_hotstart_honors_explicit_false():
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    # Set to True first via the raw attr, then restore False via hotstart.
    t.from_hotstart({"temperature.skip_first_time_step": True})
    assert t.to_hotstart()["temperature.skip_first_time_step"] is True
    t.from_hotstart({"temperature.skip_first_time_step": False})
    assert t.to_hotstart()["temperature.skip_first_time_step"] is False


def test_temperature_to_from_hotstart_roundtrip():
    """Snapshot a Temperature, mutate the source, restore from snapshot -
    final state should match the snapshotted one."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    saved = t.to_hotstart()  # {skip: True}
    # Mutate via from_hotstart to a different value.
    t.from_hotstart({"temperature.skip_first_time_step": False})
    assert t.to_hotstart()["temperature.skip_first_time_step"] is False
    # Restore from the original snapshot.
    t.from_hotstart(saved)
    assert t.to_hotstart() == saved


# ---------------------------------------------------------------------------
# Helpers for Model-level tests: stub registry + stub processes
# ---------------------------------------------------------------------------


def _values(registry: VariableRegistry, name: str) -> np.ndarray:
    return np.asarray(registry.get_variable(name).get_data())


def _static(values, dim: str = "nface") -> DataArrayVariable:
    """A per-cell variable without a time axis."""
    return DataArrayVariable(
        xr.DataArray(np.asarray(values, dtype=float), dims=[dim]),
        time_dimension=None,
        space_dimension=dim,
    )


class _StubProcessNoHotstart(Process):
    """Process that does NOT implement to_hotstart / from_hotstart."""

    variables = []

    def __init__(self, name: str = "stub_no_hotstart") -> None:
        super().__init__(timedelta(minutes=5))
        self._name = name

    def run(self, time, registry) -> None:
        pass

    def process_name(self) -> str:
        return self._name


class _StubProcessWithHotstart(Process):
    """Process that does implement to_hotstart / from_hotstart."""

    variables = []

    def __init__(self, name: str = "stub_with_hotstart") -> None:
        super().__init__(timedelta(minutes=5))
        self._name = name
        self._counter = 0

    def run(self, time, registry) -> None:
        self._counter += 1

    def process_name(self) -> str:
        return self._name

    def to_hotstart(self) -> dict:
        return {f"{self._name}.counter": int(self._counter)}

    def from_hotstart(self, state: dict) -> None:
        key = f"{self._name}.counter"
        if key in state:
            self._counter = int(state[key])
        else:
            self._counter = 0


def _build_minimal_model(
    processes,
    hotstart_dataset: xr.Dataset | None = None,
    hotstart_timestep=None,
) -> Model:
    """Construct a Model with minimal valid kwargs. ``__init_model`` is
    not called (we exercise its private helpers directly)."""
    return Model(
        processes=tuple(processes),
        variable_registry=VariableRegistry(),
        variable_data_sources={},
        start_time=datetime(2026, 1, 1, 0, 0, 0),
        end_time=datetime(2026, 1, 1, 0, 5, 0),
        time_step=timedelta(minutes=1),
        output_variables=[],
        hotstart_dataset=hotstart_dataset,
        hotstart_timestep=hotstart_timestep,
    )


# ---------------------------------------------------------------------------
# Test 2: Model.to_hotstart collects per-process state
# ---------------------------------------------------------------------------


def test_model_to_hotstart_collects_state_from_each_process():
    p_with = _StubProcessWithHotstart(name="p_with")
    p_with._counter = 7
    p_no = _StubProcessNoHotstart(name="p_no")
    model = _build_minimal_model([p_with, p_no])
    snapshot = model.to_hotstart()
    # p_with declared its counter; p_no didn't implement to_hotstart.
    assert snapshot == {"p_with": {"p_with.counter": 7}}


def test_model_to_hotstart_includes_temperature_state():
    """Temperature should appear in Model.to_hotstart() when present."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    model = _build_minimal_model([t])
    snapshot = model.to_hotstart()
    # The snapshot uses process_name() which returns "Temperature".
    assert "Temperature" in snapshot
    assert snapshot["Temperature"] == {"temperature.skip_first_time_step": True}


# ---------------------------------------------------------------------------
# Test 3: Model __seed_from_hotstart overwrites registry contents
# ---------------------------------------------------------------------------


def test_model_seed_from_hotstart_overwrites_registry():
    """Saved-dataset variables replace what's in the registry. Variables
    only in the saved dataset are added; variables only in the registry
    are left alone."""
    saved = xr.Dataset(
        data_vars={
            "water_temperature": ("time", np.array([18.0, 19.0, 20.0])),
            "salinity": ("time", np.array([0.1, 0.2, 0.3])),
        },
        coords={"time": [0, 1, 2]},
    )
    model = _build_minimal_model(
        processes=[],
        hotstart_dataset=saved,
        hotstart_timestep=None,  # default to last slice
    )
    # Register a value that should be overwritten.
    registry = model._Model__registry
    registry.register("water_temperature", _static([99.0]))
    registry.register("alkalinity", _static([50.0]))  # only in registry

    # Invoke the private seeder directly.
    model._Model__seed_from_hotstart()

    # ``water_temperature`` was overwritten with the last slice (= 20.0).
    np.testing.assert_array_equal(
        _values(registry, "water_temperature"), np.array(20.0)
    )
    # ``salinity`` comes from the saved dataset (last slice = 0.3).
    np.testing.assert_array_equal(
        _values(registry, "salinity"), np.array(0.3)
    )
    # ``alkalinity`` was left untouched.
    np.testing.assert_array_equal(
        _values(registry, "alkalinity"), np.array([50.0])
    )


def test_model_seed_from_hotstart_with_explicit_integer_index():
    saved = xr.Dataset(
        data_vars={
            "water_temperature": ("time", np.array([18.0, 19.0, 20.0])),
        },
        coords={"time": [0, 1, 2]},
    )
    model = _build_minimal_model(
        processes=[],
        hotstart_dataset=saved,
        hotstart_timestep=1,  # middle slice
    )
    model._Model__seed_from_hotstart()
    registry = model._Model__registry
    np.testing.assert_array_equal(
        _values(registry, "water_temperature"), np.array(19.0)
    )


# ---------------------------------------------------------------------------
# Test 4: Model __restore_process_hotstart calls from_hotstart on opt-in
# processes only
# ---------------------------------------------------------------------------


def test_model_restore_process_hotstart_invokes_opt_in_processes():
    """from_hotstart should be called on processes that implement it,
    skipped on those that don't, and the dataset's attrs should be the
    state argument."""
    p_with = _StubProcessWithHotstart(name="p_with")
    p_no = _StubProcessNoHotstart(name="p_no")
    saved = xr.Dataset(
        data_vars={"x": ("t", np.zeros(2))},
        coords={"t": [0, 1]},
        attrs={"p_with.counter": 42},
    )
    model = _build_minimal_model(
        processes=[p_with, p_no],
        hotstart_dataset=saved,
    )
    # The counter starts at 0.
    assert p_with._counter == 0
    # Invoke restoration.
    model._Model__restore_process_hotstart()
    # p_with restored from attrs.
    assert p_with._counter == 42
    # p_no has no from_hotstart: no error, no state change.


def test_model_restore_process_hotstart_with_empty_attrs():
    """When the saved dataset has no relevant attrs, opt-in processes
    fall back to their from_hotstart default behavior (which for our
    stub is counter=0)."""
    p_with = _StubProcessWithHotstart(name="p_with")
    p_with._counter = 99
    saved = xr.Dataset(
        data_vars={"x": ("t", np.zeros(2))},
        coords={"t": [0, 1]},
        # No attrs at all.
    )
    model = _build_minimal_model(
        processes=[p_with],
        hotstart_dataset=saved,
    )
    model._Model__restore_process_hotstart()
    # Stub falls back to counter=0 when its key isn't in attrs.
    assert p_with._counter == 0


def test_model_restore_temperature_hotstart_resets_skip_flag():
    """After a hotstart, ``skip_first_time_step`` is False unless it is set
    in the attrs."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0)
    # Confirm the initial state is "skip=True".
    assert t.to_hotstart()["temperature.skip_first_time_step"] is True

    saved = xr.Dataset(
        data_vars={"x": ("t", np.zeros(2))},
        coords={"t": [0, 1]},
        # Empty attrs -> from_hotstart should default to skip=False.
    )
    model = _build_minimal_model(
        processes=[t],
        hotstart_dataset=saved,
    )
    model._Model__restore_process_hotstart()
    assert t.to_hotstart()["temperature.skip_first_time_step"] is False
