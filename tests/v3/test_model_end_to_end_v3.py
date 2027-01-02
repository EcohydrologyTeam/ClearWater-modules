"""``Model`` runs built with ``init_from_file`` and the real registry.

The standalone cases run ``Temperature`` on one well-mixed water body with
forcing from a CSV file. The coupled cases run it with ``Riverine`` on the
two-by-one-cell plan of the ClearWater-Riverine tests, and are skipped without
that package.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr
import yaml

import clearwater_modules_v3.processes  # noqa: F401  (registers the factories)
from clearwater_modules_v3.config import init_from_file

FORCING = {
    "cloudiness": 0.1,
    "atmospheric_pressure": 1013.0,
    "atmospheric_vapor_pressure": 10.0,
    "sediment_temperature": 12.0,
    "sediment_thickness": 0.1,
}


def _weather(directory: Path, times: pd.DatetimeIndex) -> None:
    hours = (times - times[0]).total_seconds().to_numpy() / 3600.0
    pd.DataFrame(
        {
            "Datetime": times,
            "air": 20.0 + 5.0 * np.sin(hours),
            "solar": 300.0 + 200.0 * np.cos(hours),
            "wind": 2.0 + np.sin(2.0 * hours),
        }
    ).to_csv(directory / "weather.csv", index=False)


def _config(directory: Path, start, end, step: str, *, processes, floats, outputs,
            **sections) -> Path:
    model = {
        "start_datetime": str(start), "end_datetime": str(end), "time_step": step,
        "simulation_directory": str(directory), "output_variables": outputs,
        **sections.pop("model", {}),
    }
    sources = {
        "weather": {"provider": "csv", "data": {
            "file_path": "weather.csv", "time_field": "Datetime"}},
        **{f"{name}_constant": {"provider": "float", "data": {"value": value}}
           for name, value in floats.items()},
    }
    variable_map = {
        "air_temperature": "weather|air", "solar_radiation": "weather|solar",
        "wind_speed": "weather|wind",
        **{name: f"{name}_constant" for name in floats},
    }
    path = directory / "model.yml"
    path.write_text(yaml.safe_dump({
        "model": model, "processes": processes, "data_sources": sources,
        "variable_map": variable_map, **sections}, sort_keys=False))
    return path


# ---------------------------------------------------------------------------
# One well-mixed water body
# ---------------------------------------------------------------------------

START = pd.Timestamp("2024-06-01 00:00")
END = pd.Timestamp("2024-06-01 04:00")
STATES = ["water_temperature", "sediment_temperature"]


def _pond(directory: Path, *, start=START, end=END, step="5min",
          temperature=None, weather_step="5min", **sections) -> xr.Dataset:
    directory.mkdir(exist_ok=True)
    _weather(directory, pd.date_range(START, END, freq=weather_step))
    path = _config(
        directory, start, end, step,
        processes=[{"temperature": temperature}],
        floats={**FORCING, "water_temperature": 15.0, "volume": 1000.0,
                "wetted_surface_area": 1000.0},
        outputs=STATES, **sections)
    init_from_file(path).run()
    with xr.open_zarr(directory / "model_outputs.zarr", consolidated=False) as output:
        return output.load()


def test_float_sources_reach_the_mapped_variables_and_outputs_are_written(tmp_path):
    """Source names differ from variable names, and both states are written at
    every computed step."""
    output = _pond(tmp_path)
    for name, start in (("water_temperature", 15.0), ("sediment_temperature", 12.0)):
        series = output[name].sel(time=slice(START, END - pd.Timedelta("5min")))
        assert series.sizes == {"time": 48}
        assert np.isfinite(series).all()
        assert float(series[0]) == start
        assert float(series[-1]) != start


def test_sediment_follows_its_equation(tmp_path):
    """dTsed/dt = alphas / (0.5 h2^2) (T_water - T_sed), with the sediment
    temperature at the start of the step and the mean water temperature of the
    step. In 1 m of water that mean is the average of start and end to within
    1e-5 deg C."""
    output = _pond(tmp_path).isel(time=slice(0, 48))
    water = output["water_temperature"].values
    sediment = output["sediment_temperature"].values
    factor = (300.0 / 86400.0) * 0.0432 / (0.5 * 0.1**2)
    np.testing.assert_allclose(
        np.diff(sediment)[1:],
        factor * (0.5 * (water[1:-1] + water[2:]) - sediment[1:-1]), rtol=1e-5)


def test_input_and_output_chunks_do_not_change_the_result(tmp_path):
    whole = _pond(tmp_path / "whole")
    chunked = _pond(tmp_path / "chunked", model={"chunk_size": "1h"})
    for name in STATES:
        np.testing.assert_array_equal(
            chunked[name].values[:48], whole[name].values[:48])


@pytest.mark.parametrize("suffix", ["zarr", "nc"])
def test_restart_equals_the_unbroken_run(tmp_path, suffix):
    whole = _pond(tmp_path / "whole")
    saved = tmp_path / f"saved.{suffix}"
    if suffix == "zarr":
        whole.to_zarr(saved, consolidated=False)
    else:
        pytest.importorskip("netCDF4")
        whole.drop_encoding().to_netcdf(saved)
    middle = START + pd.Timedelta("2h")
    restarted = _pond(tmp_path / "restarted", start=middle,
                      hotstart={"dataset_path": str(saved)})
    for name in STATES:
        np.testing.assert_array_equal(
            restarted[name].sel(time=slice(middle, None)).values[:24],
            whole[name].sel(time=slice(middle, None)).values[:24])


def test_restart_between_forcing_samples_equals_the_unbroken_run(tmp_path):
    """Hourly forcing, 5 min steps, restart at 02:05."""
    whole = _pond(tmp_path / "whole", weather_step="1h")
    whole.to_zarr(tmp_path / "saved.zarr", consolidated=False)
    middle = START + pd.Timedelta("2h5min")
    restarted = _pond(tmp_path / "restarted", start=middle, weather_step="1h",
                      hotstart={"dataset_path": str(tmp_path / "saved.zarr")})
    window = slice(middle, END - pd.Timedelta("5min"))
    for name in STATES:
        expected = whole[name].sel(time=window).values
        assert expected.shape == (23,) and np.isfinite(expected).all()
        np.testing.assert_allclose(
            restarted[name].sel(time=window).values, expected, rtol=1e-12)


@pytest.mark.parametrize(
    "start, end, step",
    [
        ("00:30", "03:30", "1h"),
        ("00:30", "03:10", "20min"),
        ("01:05", "02:20", "5min"),
        ("01:00", "03:00", "5min"),
    ],
    ids=["off-grid", "off-grid-finer", "between-samples", "aligned"],
)
def test_forcing_is_interpolated_at_the_model_times(tmp_path, start, end, step):
    """Hourly samples give the linear interpolation at every model time,
    including the start and end times."""
    samples = pd.date_range(START, END, freq="1h")
    _weather(tmp_path, samples)
    path = _config(
        tmp_path, f"2024-06-01 {start}", f"2024-06-01 {end}", step,
        processes=[{"temperature": {"time_step": step,
                                    "evolve_sediment_temperature": False}}],
        floats={**FORCING, "water_temperature": 15.0, "volume": 1000.0,
                "wetted_surface_area": 1000.0},
        outputs=[])
    model = init_from_file(path)
    model.init_model()
    result = model._Model__registry.get_variable("air_temperature").get_data()
    times = pd.date_range(f"2024-06-01 {start}", f"2024-06-01 {end}", freq=step)
    np.testing.assert_array_equal(result["time"].values, times.values)
    hours = (times - START).total_seconds().to_numpy() / 3600.0
    np.testing.assert_allclose(
        result.values,
        np.interp(hours, np.arange(5.0), 20.0 + 5.0 * np.sin(np.arange(5.0))),
        rtol=1e-12)


def test_restart_at_another_time_warns(tmp_path, caplog):
    whole = _pond(tmp_path / "whole")
    whole.to_zarr(tmp_path / "saved.zarr", consolidated=False)
    with caplog.at_level("WARNING", logger="clearwater_modules_v3"):
        _pond(tmp_path / "late", start=START + pd.Timedelta("2h"), hotstart={
            "dataset_path": str(tmp_path / "saved.zarr"),
            "timestep": "2024-06-01 01:00"})
    assert "used as the state at the start time" in caplog.text


def test_restart_from_the_uncomputed_end_time_raises(tmp_path):
    whole = _pond(tmp_path / "whole")
    whole.to_zarr(tmp_path / "saved.zarr", consolidated=False)
    with pytest.raises(ValueError, match="has no value for"):
        _pond(tmp_path / "late", hotstart={
            "dataset_path": str(tmp_path / "saved.zarr"), "timestep": str(END)})


# ---------------------------------------------------------------------------
# Example configuration
# ---------------------------------------------------------------------------


def test_example_configuration(tmp_path):
    """The packaged example names every input of ``Temperature`` and lists the
    default wind settings."""
    from clearwater_modules_v3 import Temperature
    from clearwater_modules_v3.config import export_example

    target = export_example(tmp_path)
    assert target == tmp_path / "example_config.yml"
    assert export_example(tmp_path / "other.yml").exists()
    with pytest.raises(ValueError, match="existing directory"):
        export_example(tmp_path / "missing")

    config = yaml.safe_load(target.read_text())
    assert [next(iter(p)) for p in config["processes"]] == ["riverine", "temperature"]
    settings = config["processes"][1]["temperature"]
    default = Temperature()
    for name in ("wind_a", "wind_b", "wind_c", "wind_input_height",
                 "use_richardson_stability"):
        assert settings[name] == getattr(default, name)
    from_mesh = {"water_temperature", "volume", "wetted_surface_area"}
    assert set(config["variable_map"]) == set(Temperature.variables) - from_mesh
    for entry in config["variable_map"].values():
        assert entry.split("|")[0] in config["data_sources"]


# ---------------------------------------------------------------------------
# Coupled with Riverine
# ---------------------------------------------------------------------------

_HDF_TIMES = ("Results/Unsteady/Output/Output Blocks/Base Output/"
              "Unsteady Time Series/Time Date Stamp")


@pytest.fixture(scope="module")
def plan():
    """Path, start, end and output interval of the hydrodynamic file."""
    h5py = pytest.importorskip("h5py")
    cwr = pytest.importorskip("clearwater_riverine")
    path = (Path(cwr.__file__).resolve().parents[2]
            / "tests/data/simple_test_cases/plan02_2x1/clearWaterTestCases.p02.hdf")
    if not path.exists():
        pytest.skip(f"no hydrodynamic file at {path}")
    with h5py.File(path, "r") as file:
        times = pd.to_datetime(
            pd.Series(file[_HDF_TIMES][()]).str.decode("utf8"),
            format="%d%b%Y %H:%M:%S")
    return path, times.iloc[0], times.iloc[-1], times.iloc[1] - times.iloc[0]


def _river(directory: Path, plan, *, start=None, step=None, processes=None,
           constituent=None, outputs=("water_temperature", "sediment_temperature"),
           extra=None, run=True, **sections) -> xr.Dataset | None:
    path, first, last, interval = plan
    start = first if start is None else start
    step = f"{int(interval.total_seconds())}s" if step is None else step
    directory.mkdir(exist_ok=True)
    _weather(directory, pd.date_range(first, last, freq=interval))

    def constant(value):
        return {"provider": "float", "data": {"value": value}}

    (directory / "riverine.yml").write_text(yaml.safe_dump({
        "model": {
            "simulation_directory": str(directory),
            "hydrodynamic_input": str(path),
            "start_datetime": str(start), "end_datetime": str(last),
            "diffusion_coefficient": 0.01, "output_variables": [],
            "mass_flux_calculation": False},
        "constituents": {
            "water_temperature": {
                "initial_conditions": constant(15.0),
                "boundary_conditions": constant(18.0), **(constituent or {})},
            **(extra or {})},
    }, sort_keys=False))
    config = _config(
        directory, start, last, step,
        processes=processes or [
            {"riverine": {"configuration_path": "riverine.yml"}},
            {"temperature": None}],
        floats=FORCING, outputs=list(outputs), **sections)
    model = init_from_file(config)
    if not run:
        return model
    model.run()
    with xr.open_zarr(directory / "model_outputs.zarr", consolidated=False) as output:
        return output.load()


def test_coupled_restart_equals_the_unbroken_run(tmp_path, plan):
    _, first, last, interval = plan
    whole = _river(tmp_path / "whole", plan)
    whole.to_zarr(tmp_path / "saved.zarr", consolidated=False)
    middle = first + 5 * interval
    restarted = _river(tmp_path / "restarted", plan, start=middle,
                       hotstart={"dataset_path": str(tmp_path / "saved.zarr")})
    # Cells 0 and 1 are the mesh; the others hold boundary values.
    window = dict(time=slice(middle, last - interval), nface=slice(0, 1))
    for name in STATES:
        expected = whole[name].sel(window).values
        assert np.isfinite(expected).all()
        np.testing.assert_allclose(
            restarted[name].sel(window).values, expected, rtol=1e-12)


def test_canonical_name_in_a_hotstart_reaches_the_transported_array(tmp_path, plan):
    """``ammonium`` in the saved file is the initial state of ``NH4``."""
    nh4 = {"NH4": {
        "initial_conditions": {"provider": "float", "data": {"value": 1.0}},
        "boundary_conditions": {"provider": "float", "data": {"value": 1.0}}}}
    whole = _river(tmp_path / "a", plan, extra=nh4, outputs=["ammonium"])
    saved = whole.isel(time=[0]).copy(deep=True)
    saved["ammonium"][:] = 7.0
    saved.to_zarr(tmp_path / "saved.zarr", consolidated=False)
    result = _river(tmp_path / "b", plan, extra=nh4, outputs=["ammonium"],
                    hotstart={"dataset_path": str(tmp_path / "saved.zarr")})
    assert float(result["ammonium"].isel(time=0).max()) == 7.0
    assert float(result["ammonium"].isel(time=1).max()) > 1.5


def test_fully_masked_mesh_is_transport_alone(tmp_path, plan):
    """With every cell masked the temperature process changes nothing, so
    ``water_temperature`` equals a constituent with the same initial and
    boundary values that no process acts on."""
    same = {"water_temperature_transport": {
        "initial_conditions": {"provider": "float", "data": {"value": 15.0}},
        "boundary_conditions": {"provider": "float", "data": {"value": 18.0}}}}
    model = _river(tmp_path, plan, run=False, outputs=[], extra=same,
                   wet_mask={"variable": "volume", "threshold": 1e12})
    model.run()
    registry = model._Model__registry
    masked, transported = (
        registry.get_variable(name).get_data()
        .isel(nface=slice(0, 2), time=slice(0, -1)).values
        for name in ("water_temperature", "water_temperature_transport"))
    assert np.isfinite(masked).all()
    assert masked.min() >= 14.999
    np.testing.assert_array_equal(masked, transported)


def test_riverine_must_be_first(tmp_path, plan):
    model = _river(tmp_path, plan, run=False, processes=[
        {"temperature": None},
        {"riverine": {"configuration_path": "riverine.yml"}}])
    with pytest.raises(ValueError, match="riverine process must be listed first"):
        model.run()


def test_riverine_step_must_equal_the_model_step(tmp_path, plan):
    model = _river(tmp_path, plan, run=False, processes=[
        {"riverine": {"configuration_path": "riverine.yml", "time_step": "600s"}},
        {"temperature": None}])
    with pytest.raises(ValueError, match="riverine time step"):
        model.run()


def test_model_step_must_equal_the_hydrodynamic_interval(tmp_path, plan):
    interval = plan[3]
    model = _river(tmp_path, plan, run=False,
                   step=f"{int(2 * interval.total_seconds())}s")
    with pytest.raises(ValueError, match="must equal the output interval"):
        model.run()


def test_one_way_water_temperature_with_heat_exchange_raises(tmp_path, plan):
    model = _river(tmp_path, plan, run=False,
                   constituent={"two_way_coupling": False})
    with pytest.raises(ValueError, match="two_way_coupling: false cannot"):
        model.run()


def test_old_riverine_gives_a_clear_error():
    from types import SimpleNamespace

    from clearwater_data.variables import VariableRegistry
    from clearwater_modules_v3.processes.riverine import Riverine

    process = Riverine(SimpleNamespace(), time_step=pd.Timedelta("30s"))
    with pytest.raises(RuntimeError, match="newer version of ClearWater-Riverine"):
        process.init_process(None, VariableRegistry())


def test_set_logging_config_is_available():
    from clearwater_modules_v3.model import set_logging_config

    assert callable(set_logging_config)
