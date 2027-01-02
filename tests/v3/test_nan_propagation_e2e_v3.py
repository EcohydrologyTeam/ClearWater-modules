"""A missing forcing value in a cell with water stops ``Temperature.run``.

A NaN that reached ``water_temperature`` would stay there for the rest of the
run. Each test runs one cell with a stub registry and sets one input to NaN. A
case with finite forcing checks that the setup itself gives no error.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3 import Temperature


# ---------------------------------------------------------------------------
# Stubs
# ---------------------------------------------------------------------------


class _StubRegistry:
    def __init__(self) -> None:
        self._data: dict[str, xr.DataArray] = {}

    def register(self, name: str, value) -> None:
        self._data[name] = value

    def get(self, name: str):
        return self._data[name]

    def get_at_time(self, name: str, time):
        if name not in self._data:
            raise KeyError(name)
        return self._data[name]

    def set_at_time(self, name: str, time, value) -> None:
        self._data[name] = value

    def get_variable(self, name: str):
        raise KeyError(name)

    def __contains__(self, name: str) -> bool:
        return name in self._data


def _make_temperature() -> Temperature:
    """Construct a Temperature whose ``__skip_first_time_step`` is False so
    the first ``run`` call actually exercises the kinetics path."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=3.0,
                    use_richardson_stability=True)
    t.from_hotstart({})  # flips __skip_first_time_step to False
    return t


def _seed_single_cell_finite(registry: _StubRegistry) -> None:
    """Fill a one-cell registry with finite, ordinary forcing."""
    registry.register(
        "water_temperature", xr.DataArray(np.array([20.0]))
    )
    registry.register(
        "wetted_surface_area", xr.DataArray(np.array([100.0]))
    )
    registry.register("volume", xr.DataArray(np.array([1000.0])))
    registry.register("cloudiness", xr.DataArray(np.array([0.0])))
    registry.register("air_temperature", xr.DataArray(np.array([25.0])))
    registry.register("solar_radiation", xr.DataArray(np.array([800.0])))
    registry.register("wind_speed", xr.DataArray(np.array([3.0])))
    registry.register(
        "atmospheric_pressure", xr.DataArray(np.array([1013.0]))
    )
    registry.register(
        "atmospheric_vapor_pressure", xr.DataArray(np.array([20.0]))
    )
    registry.register(
        "sediment_temperature", xr.DataArray(np.array([15.0]))
    )
    registry.register(
        "sediment_thickness", xr.DataArray(np.array([0.1]))
    )


def _run_one_substep(registry: _StubRegistry) -> float:
    t = _make_temperature()
    t.run(datetime(2026, 1, 1, 0, 0, 0), registry)
    return float(registry.get("water_temperature").values[0])


# ---------------------------------------------------------------------------
# Sanity baseline: all-finite forcings produce a finite output
# ---------------------------------------------------------------------------


def test_all_finite_forcings_produce_finite_output():
    """With finite forcing the ``water_temperature`` after the substep is
    finite. The value itself is tested in test_5_tsm_calculations_v3.py."""
    registry = _StubRegistry()
    _seed_single_cell_finite(registry)
    result = _run_one_substep(registry)
    assert np.isfinite(result), (
        f"Finite-baseline substep produced non-finite water_temperature "
        f"({result!r}); the harness or upstream kinetics is broken "
        f"independently of the NaN-propagation contract under test."
    )


# ---------------------------------------------------------------------------
# NaN forcing stops the run
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name",
    ["wind_speed", "air_temperature", "solar_radiation", "cloudiness",
     "atmospheric_pressure", "atmospheric_vapor_pressure",
     "sediment_temperature", "sediment_thickness", "water_temperature"],
)
def test_nan_forcing_in_a_wet_cell_raises(name):
    """The error names the variable and the time, and the water temperature
    of the registry is left as it was."""
    registry = _StubRegistry()
    _seed_single_cell_finite(registry)
    registry.register(name, xr.DataArray(np.array([np.nan])))
    with pytest.raises(ValueError, match=f"{name} is missing .*2026-01-01"):
        _run_one_substep(registry)
    if name != "water_temperature":
        assert float(registry.get("water_temperature")[0]) == 20.0


@pytest.mark.parametrize("name, value", [("volume", 0.0),
                                         ("wetted_surface_area", np.nan)])
def test_nan_forcing_in_a_cell_without_water_or_surface_is_accepted(name, value):
    """Riverine boundary cells have a volume and a NaN surface area."""
    registry = _StubRegistry()
    _seed_single_cell_finite(registry)
    registry.register(name, xr.DataArray(np.array([value])))
    registry.register("air_temperature", xr.DataArray(np.array([np.nan])))
    assert _run_one_substep(registry) == 20.0
