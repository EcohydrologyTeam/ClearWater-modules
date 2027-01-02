"""Input windows, hotstart dimensions, repeated runs and wet-mask names of
``Model``.

- Without ``chunk_size`` a ``ChunkedDataSource`` is read for the whole
  period ``[start_time, end_time]``.
- A hotstart dataset without a time dimension is used as it is, and raises
  ``ValueError`` if ``hotstart_timestep`` is given. A spatial dimension such
  as ``nface`` must not be taken for time.
- A second ``run()`` of the same ``Model`` raises ``RuntimeError``, because
  the registry already holds the final state.
- An unknown ``wet_mask_variable`` raises ``KeyError`` in ``init_model``.
"""

from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
import xarray as xr

from clearwater_data.variables import DataArrayVariable, VariableRegistry

from clearwater_data.io.base import ChunkedDataSource

from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes.base import Process


# ---------------------------------------------------------------------------
# Stubs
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


class _StubProcess(Process):
    """Process with no finalize_process / no run-side effects."""

    variables: list[str] = []

    def __init__(self, name: str = "stub", time_step: timedelta = timedelta(minutes=5)) -> None:
        super().__init__(time_step)
        self._name = name

    def run(self, time, registry) -> None:
        pass

    def process_name(self) -> str:
        return self._name


class _RecordingChunkedDataSource(ChunkedDataSource):
    """Returns ``payload`` and records the requested name and time window."""

    def __init__(self, payload) -> None:
        self.names: list[str] = []
        self.calls: list[tuple[datetime, datetime]] = []
        self._payload = payload

    def read_chunk(self, parameter_name, start_time, end_time):
        self.names.append(parameter_name)
        self.calls.append((start_time, end_time))
        return self._payload


def _build_model(
    processes,
    *,
    chunk_size: timedelta | None = None,
    end_time: datetime = datetime(2026, 1, 1, 0, 30, 0),
    time_step: timedelta = timedelta(minutes=5),
    variable_data_sources=None,
    hotstart_dataset=None,
    hotstart_timestep=None,
    wet_mask_variable=None,
    wet_mask_threshold: float = 0.0,
) -> Model:
    return Model(
        processes=tuple(processes),
        variable_registry=VariableRegistry(),
        variable_data_sources=variable_data_sources or {},
        start_time=datetime(2026, 1, 1, 0, 0, 0),
        end_time=end_time,
        time_step=time_step,
        output_variables=[],
        simulation_directory=None,
        chunk_size=chunk_size,
        wet_mask_variable=wet_mask_variable,
        wet_mask_threshold=wet_mask_threshold,
        hotstart_dataset=hotstart_dataset,
        hotstart_timestep=hotstart_timestep,
    )


# ---------------------------------------------------------------------------
# A chunked source without chunk_size is read for the whole period
# ---------------------------------------------------------------------------


def test_non_chunked_with_chunked_source_reads_full_window():
    """Without ``chunk_size``, ``__init_model`` must read
    ``[start_time, end_time]`` from a ChunkedDataSource."""
    payload = _static(np.zeros(10))
    cds = _RecordingChunkedDataSource(payload)
    model = _build_model(
        processes=[],
        chunk_size=None,  # non-chunked simulation
        end_time=datetime(2026, 1, 1, 1, 0, 0),  # one hour
        time_step=timedelta(minutes=5),
        variable_data_sources={"forcing": cds},
    )
    model._Model__init_model()
    assert cds.names == ["forcing"]
    assert len(cds.calls) == 1
    start, end = cds.calls[0]
    # The recorded window must span the entire simulation, not just
    # one substep.
    assert start == datetime(2026, 1, 1, 0, 0, 0)
    assert end == datetime(2026, 1, 1, 1, 0, 0)
    # Not one substep only.
    assert end != start + timedelta(minutes=5)


def test_chunked_simulation_uses_chunk_window():
    """With ``chunk_size``, the first read is
    ``[start_time, start_time + chunk_size]``."""
    payload = _static(np.zeros(10))
    cds = _RecordingChunkedDataSource(payload)
    model = _build_model(
        processes=[],
        chunk_size=timedelta(minutes=10),
        end_time=datetime(2026, 1, 1, 1, 0, 0),
        time_step=timedelta(minutes=5),
        variable_data_sources={"forcing": cds},
    )
    # Stub the output store init so we don't try to build a real Zarr.
    with patch.object(Model, "_Model__init_output_source", lambda self: None):
        model._Model__init_model()
    assert cds.names == ["forcing"]
    assert len(cds.calls) == 1
    start, end = cds.calls[0]
    assert start == datetime(2026, 1, 1, 0, 0, 0)
    # 10-minute chunk window, not the full hour.
    assert end == datetime(2026, 1, 1, 0, 10, 0)


# ---------------------------------------------------------------------------
# Hotstart dataset without a time dimension
# ---------------------------------------------------------------------------


def test_no_time_dim_with_explicit_timestep_raises_value_error():
    """A saved dataset with only a spatial dim (e.g. ``nface``) plus an
    explicit ``hotstart_timestep`` must raise ``ValueError`` rather
    than silently slicing space-as-time."""
    saved = xr.Dataset(
        data_vars={
            "water_temperature": ("nface", np.array([18.0, 19.0, 20.0])),
        },
        coords={"nface": [0, 1, 2]},
    )
    model = _build_model(
        processes=[],
        hotstart_dataset=saved,
        hotstart_timestep=0,  # explicit -> must raise
    )
    with pytest.raises(ValueError, match="no recognizable time dimension"):
        model._Model__seed_from_hotstart()


def test_no_time_dim_with_none_timestep_uses_dataset_as_is():
    """A saved dataset with only a spatial dim and ``hotstart_timestep=None``
    is treated as a single-snapshot dataset and used as-is."""
    saved = xr.Dataset(
        data_vars={
            "water_temperature": ("nface", np.array([18.0, 19.0, 20.0])),
        },
        coords={"nface": [0, 1, 2]},
    )
    model = _build_model(
        processes=[],
        hotstart_dataset=saved,
        hotstart_timestep=None,
    )
    model._Model__seed_from_hotstart()
    registry = model._Model__registry
    np.testing.assert_array_equal(
        _values(registry, "water_temperature"),
        np.array([18.0, 19.0, 20.0]),
    )


# ---------------------------------------------------------------------------
# A second run() raises RuntimeError
# ---------------------------------------------------------------------------


def test_run_twice_raises_runtime_error():
    """The second call to ``run()`` must raise ``RuntimeError``. The
    first call still completes successfully and advances the registry."""
    p = _StubProcess("p")
    model = _build_model(processes=[p])
    # Stub out the output-store init / save so the first run completes
    # without touching real I/O.
    with patch.object(Model, "_Model__init_output_source", lambda self: None), \
         patch.object(Model, "_Model__save_output_model", lambda self, start_time, end_time: None):
        # The first run must succeed.
        model.run()
        # The second run must raise.
        with pytest.raises(RuntimeError, match="already completed"):
            model.run()


def test_first_run_completes_successfully():
    """The first ``run()`` goes through the substep loop and sets the
    completion flag."""
    p = _StubProcess("p")
    model = _build_model(processes=[p])
    with patch.object(Model, "_Model__init_output_source", lambda self: None), \
         patch.object(Model, "_Model__save_output_model", lambda self, start_time, end_time: None):
        # Before the run the flag is False.
        assert model._Model__run_complete is False
        model.run()
        # After the run it is True.
        assert model._Model__run_complete is True


# ---------------------------------------------------------------------------
# wet_mask_variable is checked in init_model
# ---------------------------------------------------------------------------


def test_unknown_wet_mask_variable_raises_key_error_at_init():
    """A typo in ``wet_mask_variable`` (here, ``wetted_surface_aera``)
    must raise ``KeyError`` at ``init_model`` time, not at the first
    substep deep inside ``__compute_wet_mask``."""
    p = _StubProcess("p")
    model = _build_model(
        processes=[p],
        wet_mask_variable="wetted_surface_aera",  # typo on purpose
    )
    with pytest.raises(KeyError, match="wetted_surface_aera"):
        model.init_model()


def test_known_wet_mask_variable_passes_validation():
    """A correctly-spelled ``wet_mask_variable`` that *is* in the
    registry passes validation and ``init_model`` completes."""
    p = _StubProcess("p")
    model = _build_model(
        processes=[p],
        wet_mask_variable="wetted_surface_area",
    )
    # Register the variable, so that the check finds it.
    model._Model__registry.register(
        "wetted_surface_area",
        _static([100.0, 200.0, 300.0]),
    )
    # Skip the data-source load (variable_data_sources is empty) and the
    # output-store init (no output_variables). The wet-mask validation
    # is the last step before the substep loop is entered.
    model.init_model()
    # Sanity: the model is now init-complete.
    assert model._Model__init_complete is True
