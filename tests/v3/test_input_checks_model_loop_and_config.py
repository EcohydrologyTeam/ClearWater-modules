"""Checks around every process, the model loop, and the configuration file.

No transport model is needed. The expected values are hand calculations that
each test states.
"""

from __future__ import annotations

import logging
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr
import yaml

from clearwater_data.variables import DataArrayVariable, VariableRegistry
from clearwater_modules_v3 import CBOD, DOX, BenthicAlgae, FloatingAlgae, Nitrogen
from clearwater_modules_v3.config.init import init_from_file
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.parameters.shared import share_parameters
from clearwater_modules_v3.processes.base import Process
from clearwater_modules_v3.utils.numerics import Diagnostics, clip_negative_state

START = datetime(2026, 6, 1)
STEP = timedelta(hours=1)


class _DirectRegistry(dict):
    """The registry interface that ``processes/base.py`` asks for, no more."""

    def get_at_time(self, name, time):
        return self[name]

    def set_at_time(self, name, time, value):
        self[name] = value


class _DirectModel:
    """The model interface that ``processes/base.py`` asks for, no more."""

    def __init__(self, *processes):
        self._processes = {p.process_name(): p for p in processes}
        self.diagnostics = Diagnostics()

    def has_process(self, name):
        return name in self._processes

    def get_process(self, name):
        return self._processes[name]


def _run_directly(process, **values):
    registry = _DirectRegistry(
        {name: np.array(value, dtype=float) for name, value in values.items()}
    )
    model = _DirectModel(process)
    process.init_process(model, registry)
    if hasattr(process, "from_hotstart"):
        process.from_hotstart({})
    process.run(START, registry)
    return registry, model


_CBOD_INPUTS = dict(
    cbod=[5.0, 5.0, 5.0], water_temperature=[20.0, 20.0, 20.0], depth=[1.0, 1.0, 0.0],
)


# --- A missing input in a cell with water, and cells without water -----------


@pytest.mark.parametrize("value", [np.nan, np.inf])
@pytest.mark.parametrize(
    "process, inputs, name",
    [
        (CBOD, _CBOD_INPUTS, "water_temperature"),
        (CBOD, _CBOD_INPUTS, "cbod"),
        (CBOD, _CBOD_INPUTS, "depth"),
        (
            Nitrogen,
            dict(
                _CBOD_INPUTS, ammonium=[0.1] * 3, nitrate=[1.0] * 3,
                organic_nitrogen=[1.0] * 3, oxygen_dissolved=[8.0] * 3,
            ),
            "ammonium",
        ),
    ],
)
def test_missing_input_in_a_wet_cell_stops_the_run(process, inputs, name, value):
    inputs = {key: list(values) for key, values in inputs.items()}
    inputs[name][1] = value
    with pytest.raises(ValueError) as error:
        _run_directly(process(time_step=STEP), **inputs)
    message = str(error.value)
    for part in (process.__name__, name, "cell 1", str(START)):
        assert part in message


def test_missing_input_in_a_dry_cell_is_not_an_error():
    """The dry cell keeps 5 mg/L; the wet cells lose some CBOD."""
    registry, _ = _run_directly(
        CBOD(time_step=STEP), **{**_CBOD_INPUTS, "water_temperature": [20, 20, np.nan]}
    )
    assert registry["cbod"][2] == 5.0
    assert np.all(registry["cbod"][:2] < 5.0)


def test_a_cell_outside_the_wet_mask_keeps_its_state():
    process = CBOD(time_step=STEP)
    process.wet_mask = np.array([True, False, True])
    registry, _ = _run_directly(
        process, **{**_CBOD_INPUTS, "depth": [1, 1, 1], "water_temperature": [20, np.nan, 20]}
    )
    assert registry["cbod"][1] == 5.0
    assert registry["cbod"][0] < 5.0
    assert registry["cbod"][0] == registry["cbod"][2]


class _SetNegative(Process):
    """Gives every cell -1, which is set to zero and counted."""

    variables = ["state", "depth"]
    output_variables = ["state"]

    def init_process(self, model, registry):
        self.diagnostics = model.diagnostics

    def run(self, time, registry):
        state = clip_negative_state(
            registry.get_at_time("state", time) * 0.0 - 1.0, "state", self.diagnostics
        )
        registry.set_at_time("state", time, state)

    def process_name(self):
        return "SetNegative"


def test_clipping_is_not_counted_in_cells_without_water():
    registry, model = _run_directly(
        _SetNegative(STEP), state=[3.0, 3.0, 3.0], depth=[1.0, 0.0, 1.0]
    )
    assert registry["state"].tolist() == [0.0, 3.0, 0.0]
    assert model.diagnostics.clip_events == {"state": 2}


@pytest.mark.parametrize("option, stops", [(1, False), (2, True)])
def test_velocity_must_have_values_only_if_the_formula_uses_it(option, stops):
    """Reaeration option 1 is a constant, option 2 (O'Connor and Dobbins) uses
    the velocity."""
    process = DOX(
        parameters={"hydraulic_reaeration_option": option}, time_step=STEP
    )
    inputs = dict(
        oxygen_dissolved=[8.0] * 2, water_temperature=[20.0] * 2, depth=[1.0] * 2,
        atmospheric_pressure=[1013.25] * 2, velocity=[0.5, np.nan],
    )
    if stops:
        with pytest.raises(ValueError, match="DOX: velocity .* cell 1"):
            _run_directly(process, **inputs)
    else:
        registry, _ = _run_directly(process, **inputs)
        assert np.all(np.isfinite(registry["oxygen_dissolved"]))


# --- The model loop ----------------------------------------------------------


class _AddOne(Process):
    """Adds 1 to ``state`` at each call."""

    variables = ["state"]
    output_variables = ["state"]
    upstream_processes = ()

    def __init__(self, name="AddOne", step=STEP, upstream=()):
        super().__init__(step)
        self._name = name
        self.upstream_processes = upstream
        self.times = []

    def run(self, time, registry):
        self.times.append(time)
        registry.set_at_time("state", time, registry.get_at_time("state", time) + 1.0)

    def process_name(self):
        return self._name


class _Source:
    def __init__(self, data, time_dimension=None, space_dimension=None):
        self._args = (data, time_dimension, space_dimension)

    def read(self, name):
        data, time_dimension, space_dimension = self._args
        return DataArrayVariable(
            data, time_dimension=time_dimension, space_dimension=space_dimension
        )


def _model(processes, sources=None, steps=5, registry=None, **kwargs):
    return Model(
        processes=tuple(processes),
        variable_registry=registry or VariableRegistry(),
        variable_data_sources=dict(sources or {}),
        start_time=START, end_time=START + steps * STEP, time_step=STEP,
        output_variables=[], **kwargs,
    )


def _state(model, name="state"):
    return model._Model__registry.get_variable(name).get_data()


def _per_cell(values, name="nface"):
    return _Source(
        xr.DataArray(
            np.array(values, dtype=float), dims=[name],
            coords={name: np.arange(len(values))},
        ),
        space_dimension=name,
    )


def test_no_process_runs_at_the_start_time():
    """Times 0 to 4 h: the state at 0 h is the initial condition, so four
    steps of 1 h are left, the number of steps that transport takes."""
    process = _AddOne()
    model = _model([process], {"state": _per_cell([0.0, 10.0])})
    model.run()
    assert process.times == [START + i * STEP for i in range(1, 5)]
    assert _state(model).values.tolist() == [4.0, 14.0]


def test_time_series_of_a_computed_state_gives_the_initial_value(caplog):
    """The series is 7, 100, 100, ... The state must be 7 + 4 steps = 11.
    Reading the series again at each step would give 100 + 1 = 101."""
    times = pd.date_range(START, periods=6, freq=STEP)
    series = xr.DataArray(
        [7.0] + [100.0] * 5, dims=["time"], coords={"time": times}
    )
    with caplog.at_level(logging.WARNING):
        model = _model([_AddOne()], {"state": _Source(series, "time")})
        model.run()
    assert float(_state(model)) == 11.0
    assert "'state' varies in time" in caplog.text


@pytest.mark.parametrize("upstream, refused", [(("A",), True), ((), False)])
def test_processes_that_exchange_mass_need_the_same_time_step(upstream, refused):
    first = _AddOne("A", step=STEP)
    second = _AddOne("B", step=2 * STEP, upstream=upstream)
    model = _model([first, second], {"state": _per_cell([0.0])})
    if refused:
        with pytest.raises(ValueError, match="B has a time step of 7200 s and A"):
            model.init_model()
    else:
        model.init_model()


def test_a_process_can_be_in_the_model_once():
    model = _model([_AddOne(), _AddOne()], {"state": _per_cell([0.0])})
    with pytest.raises(ValueError, match="more than once"):
        model.init_model()


def test_end_before_start_is_refused():
    model = _model([_AddOne()], {"state": _per_cell([0.0])}, steps=-1)
    with pytest.raises(ValueError, match="before the end"):
        model.run()


# --- The configuration file --------------------------------------------------


def _config(tmp_path: Path) -> dict:
    return {
        "model": {
            "start_datetime": str(START),
            "end_datetime": str(START + 4 * STEP),
            "time_step": "1h",
            "simulation_directory": str(tmp_path),
            "output_variables": [],
        },
        "processes": [{"cbod": {"parameters": {"kbod_20": 0.24}}}],
        "data_sources": {
            name: {"provider": "float", "data": {"value": value}}
            for name, value in (("cbod", 5.0), ("water_temperature", 20.0),
                                ("depth", 1.0), ("oxygen_dissolved", 8.0))
        },
        "variable_map": {n: n for n in ("cbod", "water_temperature", "depth", "oxygen_dissolved")},
    }


def _load(tmp_path: Path, config: dict) -> Model:
    path = tmp_path / "model.yml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    return init_from_file(path)


def test_the_configuration_used_below_is_valid(tmp_path):
    _load(tmp_path, _config(tmp_path)).run()


@pytest.mark.parametrize(
    "location, wrong, right",
    [
        ((), "wet_msk", "wet_mask"),
        (("model",), "chunksize", "chunk_size"),
        (("processes", 0, "cbod"), "timestep", "time_step"),
        (("processes", 0, "cbod", "parameters"), "kbod20", "kbod_20"),
        (("data_sources", "depth"), "dta", "data"),
        (("data_sources", "depth", "data"), "valeu", "value"),
    ],
)
def test_a_misspelled_key_is_an_error_with_the_closest_key(
    tmp_path, location, wrong, right
):
    config = _config(tmp_path)
    block = config
    for key in location:
        block = block[key]
    block[wrong] = "1h"
    with pytest.raises(ValueError) as error:
        _load(tmp_path, config)
    assert repr(wrong) in str(error.value)
    assert f"did you mean {right!r}" in str(error.value)


def test_a_misspelled_process_or_variable_is_an_error(tmp_path):
    config = _config(tmp_path)
    config["processes"] = [{"cbodd": None}]
    with pytest.raises(ValueError, match="Did you mean 'cbod'"):
        _load(tmp_path, config)
    config = _config(tmp_path)
    config["variable_map"]["water_temprature"] = "water_temperature"
    with pytest.raises(ValueError, match="Did you mean 'water_temperature'"):
        _load(tmp_path, config)


def test_initial_condition_per_cell_from_a_csv_file(tmp_path):
    """First-order decay without settling or oxygen limit, Forward Euler, 3 steps of 1/24 d at
    0.24 1/d and 20 deg C: each step multiplies by 1 - 0.01."""
    pd.DataFrame({"cell": [0, 1, 2], "value": [1.0, 2.0, 4.0]}).to_csv(
        tmp_path / "cbod.csv", index=False
    )
    config = _config(tmp_path)
    config["processes"][0]["cbod"]["parameters"].update(ksbod_20=0.0, KsOxbod=0.0)
    config["data_sources"]["cbod"] = {
        "provider": "csv",
        "data": {"file_path": "cbod.csv", "spatial_field": "cell", "value_field": "value"},
    }
    config["variable_map"]["cbod"] = "cbod|value"
    model = _load(tmp_path, config)
    model.run()
    np.testing.assert_allclose(
        _state(model, "cbod"), np.array([1.0, 2.0, 4.0]) * 0.99**3, rtol=1e-12
    )


@pytest.mark.parametrize("chunk", [None, "2h"])
def test_initial_condition_from_a_time_series_in_chunks(tmp_path, chunk):
    """The series is 5, 50, 50, ... mg/L; times 0 to 5 h give 5 steps:
    5 x 0.99^5. The later values of the series must not come back with the next
    chunk."""
    times = pd.date_range(START, periods=8, freq="1h")
    pd.DataFrame({"Datetime": times, "cbod": [5.0] + [50.0] * 7}).to_csv(
        tmp_path / "series.csv", index=False
    )
    config = _config(tmp_path)
    config["model"]["end_datetime"] = str(START + 6 * STEP)
    if chunk:
        config["model"]["chunk_size"] = chunk
    config["processes"][0]["cbod"]["parameters"].update(ksbod_20=0.0, KsOxbod=0.0)
    config["data_sources"]["cbod"] = {
        "provider": "csv", "data": {"file_path": "series.csv", "time_field": "Datetime"},
    }
    config["variable_map"]["cbod"] = "cbod|cbod"
    model = _load(tmp_path, config)
    model.run()
    assert float(_state(model, "cbod")) == pytest.approx(5.0 * 0.99**5, rel=1e-12)


def test_algae_share_the_fraction_of_usable_light():
    floating = FloatingAlgae(parameters={"Fr_PAR": 0.43}, time_step=STEP)
    benthic = BenthicAlgae(time_step=STEP)
    share_parameters(_DirectModel(floating, benthic))
    assert benthic.Fr_PAR == 0.43
