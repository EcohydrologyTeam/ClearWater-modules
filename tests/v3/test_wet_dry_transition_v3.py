"""Water temperature in cells that dry and rewet.

A cell with no water has no heat balance, so ``Temperature`` leaves its state
unchanged. The state is then finite when water returns. With a wet mask the
model does the same for every process, and the output file has NaN where the
mask is dry.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from clearwater_data.variables import (
    DataArrayVariable,
    FloatVariable,
    VariableRegistry,
)
from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.model import Model

START = datetime(2026, 1, 1)
STEP = timedelta(minutes=5)
INITIAL = np.array([20.0, 18.0, 22.0])


def _run(volume: np.ndarray, directory, *, mask: str | None, threshold=0.0,
         evolve=True) -> tuple[VariableRegistry, xr.Dataset]:
    """Run ``Temperature`` with ``volume`` (step, cell) in m3 on 100 m2 cells.

    Step 0 is the initial condition. Returns the registry and the output.
    """
    volume = np.asarray(volume, dtype=float)
    n_steps, n_cells = volume.shape
    registry = VariableRegistry()

    def static(values):
        return DataArrayVariable(
            xr.DataArray(np.array(values, dtype=float), dims=["nface"]),
            time_dimension=None, space_dimension="nface")

    registry.register("water_temperature", static(INITIAL[:n_cells]))
    registry.register("volume", DataArrayVariable(
        xr.DataArray(volume, dims=["time", "nface"],
                     coords={"time": pd.date_range(START, periods=n_steps, freq=STEP)}),
        space_dimension="nface"))
    registry.register("wetted_surface_area", static(np.full(n_cells, 100.0)))
    for name, value in {
        "cloudiness": 0.0, "air_temperature": 25.0, "solar_radiation": 800.0,
        "wind_speed": 3.0, "atmospheric_pressure": 1013.0,
        "atmospheric_vapor_pressure": 20.0, "sediment_temperature": 15.0,
        "sediment_thickness": 0.1,
    }.items():
        registry.register(name, FloatVariable(value))
    Model(
        processes=(Temperature(time_step=STEP, evolve_sediment_temperature=evolve),),
        variable_registry=registry, variable_data_sources={},
        start_time=START, end_time=START + n_steps * STEP, time_step=STEP,
        output_variables=["water_temperature", "sediment_temperature"]
        if evolve else ["water_temperature"],
        simulation_directory=directory, wet_mask_variable=mask,
        wet_mask_threshold=threshold,
    ).run()
    output = xr.open_zarr(directory / "model_outputs.zarr").load()
    return registry, output.isel(time=slice(0, n_steps))


@pytest.mark.parametrize("mask", [None, "volume"])
def test_dry_cell_keeps_its_temperature_and_wet_cells_are_unaffected(tmp_path, mask):
    dry, _ = _run([[100.0, 0.0, 100.0]] * 3, tmp_path / "dry", mask=mask)
    wet, _ = _run([[100.0, 100.0, 100.0]] * 3, tmp_path / "wet", mask=mask)
    for name, start in (("water_temperature", 18.0), ("sediment_temperature", 15.0)):
        result = dry.get_variable(name).get_data().values
        reference = wet.get_variable(name).get_data().values
        assert result[1] == start
        assert result[0] == reference[0] != start
        assert result[2] == reference[2] != start


@pytest.mark.parametrize("mask", [None, "volume"])
def test_dry_interval_only_pauses_the_cell(tmp_path, mask):
    """Under constant forcing, wet-dry-dry-wet gives the temperatures of the
    same number of wet steps without the pause."""
    paused, output = _run(
        [[100.0], [100.0], [0.0], [0.0], [100.0]], tmp_path / "a", mask=mask)
    steady, _ = _run([[100.0], [100.0], [100.0]], tmp_path / "b", mask=mask)
    for name in ("water_temperature", "sediment_temperature"):
        assert (paused.get_variable(name).get_data().values
                == steady.get_variable(name).get_data().values)
        dry = np.isnan(output[name].values[:, 0])
        expected = [False, False, True, True, False] if mask else [False] * 5
        np.testing.assert_array_equal(dry, expected)


def test_mask_threshold_holds_a_cell_that_still_has_water(tmp_path):
    """Below the threshold a cell keeps its state although its volume is
    not zero, and is NaN in the output only."""
    registry, output = _run(
        [[100.0, 0.5, 100.0]] * 3, tmp_path, mask="volume", threshold=1.0)
    values = registry.get_variable("water_temperature").get_data().values
    assert values[1] == 18.0
    assert np.isfinite(values).all()
    assert np.isnan(output["water_temperature"].values[1:, 1]).all()
    assert np.isfinite(output["water_temperature"].values[:, [0, 2]]).all()


def test_all_dry_mesh_with_mask(tmp_path):
    registry, output = _run([[0.0]] * 3, tmp_path, mask="volume")
    assert registry.get_variable("water_temperature").get_data().values[0] == 20.0
    assert np.isnan(output["water_temperature"].values).all()
