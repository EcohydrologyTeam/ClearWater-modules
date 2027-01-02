"""Hydraulics and states that ``Riverine`` gives to the other processes.

The runs use the HEC-RAS file of two cells and 25 output times in the
ClearWater-Riverine repository. Each cell is 1 m deep and 5 m wide across the
flow. The flow is 0.41667 m3/s at the output time used here, so the velocity is
0.41667 / (1 x 5) = 0.0833 m/s.
"""

from __future__ import annotations

import logging
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr
import yaml

h5py = pytest.importorskip("h5py")
cwr = pytest.importorskip("clearwater_riverine")

from clearwater_modules_v3.config.init import init_from_file

HDF = (
    Path(cwr.__file__).resolve().parents[2]
    / "tests/data/simple_test_cases/plan02_2x1/clearWaterTestCases.p02.hdf"
)
pytestmark = pytest.mark.skipif(not HDF.exists(), reason=f"{HDF} not found")

FEET = 1.0 / 0.3048
_GEOMETRY = "Geometry/2D Flow Areas/TestArea/"
_RESULTS = (
    "Results/Unsteady/Output/Output Blocks/Base Output/Unsteady Time Series/"
    "2D Flow Areas/TestArea/"
)
# Dataset -> power of the length in its unit, for all columns or by column.
_LENGTH_POWER = {
    _GEOMETRY + "FacePoints Coordinate": 1,
    _GEOMETRY + "Cells Center Coordinate": 1,
    _GEOMETRY + "Cells Minimum Elevation": 1,
    _GEOMETRY + "Faces Minimum Elevation": 1,
    _GEOMETRY + "Cells Surface Area": 2,
    _GEOMETRY + "Cells Volume Elevation Values": (1, 3),
    _GEOMETRY + "Faces Area Elevation Values": (1, 2, 1, 0),
    _GEOMETRY + "Faces NormalUnitVector and Length": (0, 0, 1),
    _RESULTS + "Water Surface": 1,
    _RESULTS + "Face Velocity": 1,
    _RESULTS + "Face Flow": 3,
    _RESULTS + "Cell Volume": 3,
}


def _times():
    with h5py.File(HDF) as f:
        raw = f[
            "Results/Unsteady/Output/Output Blocks/Base Output/"
            "Unsteady Time Series/Time Date Stamp"
        ][()]
    return pd.to_datetime(pd.Series(raw).str.decode("utf8"), format="%d%b%Y %H:%M:%S")


def _in_feet(path: Path) -> Path:
    """A copy of the file with every length in feet and the unit name to match."""
    shutil.copy(HDF, path)
    with h5py.File(path, "r+") as f:
        f.attrs["Units System"] = np.bytes_("US Customary")
        for name, power in _LENGTH_POWER.items():
            f[name][...] = f[name][()] * FEET ** np.asarray(power, dtype=float)
        # Boundary conditions: stage and flow of each boundary line.
        group = f[_RESULTS + "Boundary Conditions"]
        for name, item in group.items():
            if "Flow per Face" in name:
                item[...] = item[()] * FEET**3
            elif "Stage per Face" in name:
                item[...] = item[()] * FEET
            else:
                item[...] = item[()] * FEET ** np.array([1.0, 3.0])
    return path


def _float(value):
    return {"provider": "float", "data": {"value": value}}


def _build(
    folder: Path, constituents: dict, processes: list, sources: dict, *,
    hdf: Path = HDF, start=0, chunk=None, **top,
):
    """``constituents``: name -> (initial, boundary); ``sources``: a number, or
    a data source with the column of the values."""
    folder.mkdir(parents=True, exist_ok=True)
    times = _times()
    step = f"{int((times[1] - times[0]).total_seconds())}s"
    period = {"start_datetime": str(times[start]), "end_datetime": str(times.iloc[-1])}
    chunks = {"chunk_size": chunk} if chunk else {}
    (folder / "riverine.yml").write_text(yaml.safe_dump({
        "model": {
            **period, **chunks, "simulation_directory": str(folder),
            "hydrodynamic_input": str(hdf), "diffusion_coefficient": 0.0,
            "output_variables": [], "mass_flux_calculation": False,
        },
        "constituents": {
            name: {"initial_conditions": _float(a), "boundary_conditions": _float(b)}
            for name, (a, b) in constituents.items()
        },
    }))
    data_sources, variable_map = {}, {}
    for name, source in sources.items():
        column = None
        if isinstance(source, tuple):
            source, column = source
        else:
            source = _float(source)
        data_sources[name] = source
        variable_map[name] = f"{name}|{column}" if column else name
    (folder / "model.yml").write_text(yaml.safe_dump({
        "model": {
            **period, **chunks, "time_step": step, "simulation_directory": str(folder),
            "output_variables": ["benthic_algae", "pom", "oxygen_dissolved"]
            if "benthic_algae" in sources else ["oxygen_dissolved"],
        },
        "processes": [{"riverine": {"configuration_path": "riverine.yml"}}, *processes],
        "data_sources": data_sources, "variable_map": variable_map, **top,
    }, sort_keys=False))
    return init_from_file(folder / "model.yml")


def _values(model, name):
    """What the processes other than transport read."""
    registry = getattr(model, "_Model__si_registry", model._Model__registry)
    return registry.get_variable(name).get_data()


_WEATHER = {
    "water_temperature": 20.0, "atmospheric_pressure": 1013.25,
}
# No oxygen demand of the bed, so that oxygen changes by reaeration only.
_DOX = [{"dox": {"parameters": {"hydraulic_reaeration_option": 2, "SOD_20": 0.0}}}]


def test_velocity_from_riverine_reaches_the_reaeration_formula(tmp_path, caplog):
    """O'Connor and Dobbins: ka = 3.93 U^0.5 / H^1.5 = 3.93 x 0.0833^0.5 =
    1.134 1/d at 20 deg C and 1 m, against 3.93 with the default of 1 m/s. In the
    first step the gain of oxygen is therefore U^0.5 times that at 1 m/s."""
    with caplog.at_level(logging.WARNING):
        model = _build(tmp_path, {"DOX": (0.0, 0.0)}, _DOX, _WEATHER)
        model.run()
    velocity = _values(model, "velocity")
    np.testing.assert_allclose(velocity[10, :2], 0.41667 / 5.0, rtol=1e-3)
    assert "needs velocity" not in caplog.text

    given = _build(
        tmp_path / "given", {"DOX": (0.0, 0.0)}, _DOX, {**_WEATHER, "velocity": 1.0}
    )
    given.run()
    # A value of the user is kept.
    assert float(_values(given, "velocity")) == 1.0
    # No oxygen in the water, so transport does not change it.
    gain = _values(model, "oxygen_dissolved")[1, :2]
    gain_given = _values(given, "oxygen_dissolved")[1, :2]
    expected = np.sqrt(_values(model, "velocity")[1, :2])
    np.testing.assert_allclose(gain / gain_given, expected, rtol=0.01)


def test_velocity_is_not_computed_when_no_formula_uses_it(tmp_path):
    model = _build(
        tmp_path, {"DOX": (2.0, 2.0)},
        [{"dox": {"parameters": {"hydraulic_reaeration_option": 1}}}], _WEATHER,
    )
    model.init_model()
    assert "velocity" not in model._Model__registry


def test_time_series_of_velocity_is_used(tmp_path):
    times = _times()
    pd.DataFrame({"Datetime": times, "U": 0.25}).to_csv(tmp_path / "u.csv", index=False)
    source = {"provider": "csv", "data": {"file_path": "u.csv", "time_field": "Datetime"}}
    model = _build(
        tmp_path, {"DOX": (2.0, 2.0)}, _DOX, {**_WEATHER, "velocity": (source, "U")}
    )
    model.run()
    assert np.all(_values(model, "velocity").values == 0.25)


def test_file_in_feet_gives_the_result_of_the_file_in_meters(tmp_path):
    """The same channel with all lengths in feet. The file stores 4-byte
    numbers, so the results can differ by about 1e-6 relative."""
    constituents = {"DOX": (2.0, 8.0), "CBOD": (5.0, 5.0)}
    processes = [{"cbod": {"parameters": {"ksbod_20": 0.5}}}, *_DOX]
    meters = _build(tmp_path / "m", constituents, processes, _WEATHER)
    meters.run()
    feet = _build(
        tmp_path / "ft", constituents, processes, _WEATHER,
        hdf=_in_feet(tmp_path / "feet.hdf"),
    )
    feet.run()
    for name in ("depth", "volume", "velocity", "cbod", "oxygen_dissolved"):
        np.testing.assert_allclose(
            _values(feet, name)[:-1, :2], _values(meters, name)[:-1, :2],
            rtol=2e-5, err_msg=name,
        )
    # Riverine keeps its own units.
    ratio = feet._Model__registry.get_variable("volume").get_data()[5, :2] / _values(
        feet, "volume"
    )[5, :2]
    np.testing.assert_allclose(ratio, FEET**3, rtol=1e-9)


def test_warning_for_a_state_that_is_not_transported(tmp_path):
    model = _build(tmp_path, {"CBOD": (5.0, 5.0)}, _DOX, {**_WEATHER, "oxygen_dissolved": 8.0})
    with pytest.warns(UserWarning, match="'oxygen_dissolved' changes .* not transported"):
        model.init_model()


def test_warning_when_a_source_repeats_a_riverine_constituent(tmp_path):
    model = _build(tmp_path, {"DOX": (2.0, 2.0)}, _DOX, {**_WEATHER, "oxygen_dissolved": 8.0})
    with pytest.warns(UserWarning, match="conditions of Riverine are used"):
        model.run()
    assert np.all(_values(model, "oxygen_dissolved")[:-1, :2] < 3.0)


# --- States on and in the bed ------------------------------------------------

_BED = [{"benthic_algae": {}}, {"pom": {}}, *_DOX]
_BED_TRANSPORTED = {
    "DOX": (8.0, 8.0), "NH4": (0.05, 0.05), "NO3": (5.0, 5.0), "TIP": (0.07, 0.07),
    "POC": (4.0, 4.0),
}


def _bed_sources(folder: Path):
    """Initial conditions of 20 and 60 g/m2, and 10 and 30 mg/L, by cell."""
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {"cell": [0, 1], "Ab": [20.0, 60.0], "POM": [10.0, 30.0]}
    ).to_csv(folder / "bed.csv", index=False)
    result = {**_WEATHER, "solar_radiation": 250.0, "sediment_temperature": 20.0}
    for name, column in (("benthic_algae", "Ab"), ("pom", "POM")):
        result[name] = (
            {
                "provider": "csv",
                "data": {
                    "file_path": "bed.csv", "spatial_field": "cell", "value_field": column,
                },
            },
            column,
        )
    return result


def _output(folder: Path) -> xr.Dataset:
    with xr.open_zarr(folder / "model_outputs.zarr", consolidated=False) as data:
        return data.load()


def test_bed_states_stay_in_their_cell(tmp_path):
    """With all rates of the bed states at zero they must keep their initial
    values. Water crosses a cell in 1 x 25 / 0.41667 = 60 s, so a transported
    constituent would take the value of the inflow. ``pom`` loses only what is
    buried, 6.85e-6 m/d from a layer of 0.1 m in 23 steps of 300 s."""
    still = [
        {"benthic_algae": {"parameters": {
            "mub_max_20": 0.0, "krb_20": 0.0, "kdb_20": 0.0,
        }}},
        {"pom": {"parameters": {"kpom_20": 0.0}}},
    ]
    sources = _bed_sources(tmp_path)
    constituents = {k: v for k, v in _BED_TRANSPORTED.items() if k != "POC"}
    model = _build(tmp_path, constituents, still, sources)
    model.run()
    np.testing.assert_allclose(_values(model, "benthic_algae")[:2], [20.0, 60.0], rtol=1e-12)
    left = (1.0 - 6.85e-6 / 0.1 * 300.0 / 86400.0) ** 23
    np.testing.assert_allclose(
        _values(model, "pom")[:2], [10.0 * left, 30.0 * left], rtol=1e-12
    )


def test_bed_constituent_of_riverine_gives_the_initial_condition(tmp_path):
    """24 in the bed and 0 in the inflow: the bed state must not become 0."""
    sources = {k: v for k, v in _bed_sources(tmp_path).items() if k not in ("pom", "benthic_algae")}
    with pytest.warns(UserWarning, match="'Ab' is attached to the bed"):
        model = _build(
            tmp_path, {**_BED_TRANSPORTED, "Ab": (24.0, 0.0)},
            [{"benthic_algae": {}}], sources,
        )
        model.run()
    state = _values(model, "benthic_algae")
    assert state.dims == ("nface",)
    assert np.all(np.abs(state[:2] - 24.0) < 2.0)


def test_bed_states_in_chunks_and_after_a_restart(tmp_path):
    whole = _build(tmp_path / "whole", _BED_TRANSPORTED, _BED, _bed_sources(tmp_path / "whole"))
    whole.run()
    expected = _output(tmp_path / "whole")
    assert abs(float(expected["benthic_algae"][-2, 0]) - 20.0) > 1e-6

    _build(
        tmp_path / "chunks", _BED_TRANSPORTED, _BED, _bed_sources(tmp_path / "chunks"),
        chunk="30min",
    ).run()
    chunks = _output(tmp_path / "chunks")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _build(
            tmp_path / "restart", _BED_TRANSPORTED, _BED, _bed_sources(tmp_path / "restart"),
            start=10,
            hotstart={"dataset_path": str(tmp_path / "whole/model_outputs.zarr")},
        ).run()
    restart = _output(tmp_path / "restart")
    for name in ("benthic_algae", "pom"):
        reference = expected[name][:-1, :2]
        np.testing.assert_allclose(chunks[name][:-1, :2], reference, rtol=1e-10)
        np.testing.assert_allclose(restart[name][:-1, :2], reference[10:], rtol=1e-10)
