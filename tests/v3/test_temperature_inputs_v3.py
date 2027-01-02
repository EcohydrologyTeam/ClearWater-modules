"""Inputs, defaults and iteration of ``Temperature``."""

from __future__ import annotations

import warnings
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
from clearwater_modules_v3.processes.base import Process

START = datetime(2026, 1, 1)
STEP = timedelta(minutes=5)
N_STEPS = 13
TIMES = pd.date_range(START, periods=N_STEPS, freq=STEP)


def _run(sediment_temperature, temperature: Temperature | None = None,
         thickness: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    """One hour on two cells; returns water and sediment temperature (deg C)."""
    registry = VariableRegistry()
    for name, values in (("water_temperature", [20.0, 10.0]),
                         ("volume", [100.0, 200.0]),
                         ("wetted_surface_area", [100.0, 100.0])):
        registry.register(name, DataArrayVariable(
            xr.DataArray(np.array(values), dims=["nface"]),
            time_dimension=None, space_dimension="nface"))
    for name, value in {
        "cloudiness": 0.1, "air_temperature": 15.0, "solar_radiation": 300.0,
        "wind_speed": 2.0, "atmospheric_pressure": 1013.0,
        "atmospheric_vapor_pressure": 10.0, "sediment_thickness": thickness,
    }.items():
        registry.register(name, FloatVariable(value))
    registry.register("sediment_temperature", sediment_temperature)
    Model(
        processes=(temperature or Temperature(time_step=STEP),),
        variable_registry=registry, variable_data_sources={}, start_time=START,
        end_time=START + N_STEPS * STEP, time_step=STEP, output_variables=[],
    ).run()
    return tuple(np.array(registry.get_variable(name).get_data())
                 for name in ("water_temperature", "sediment_temperature"))


def _series(values) -> DataArrayVariable:
    return DataArrayVariable(xr.DataArray(
        np.array(values, dtype=float), dims=["time"], coords={"time": TIMES}))


def test_sediment_temperature_forms_agree():
    """A constant, a value per cell and a time series that all hold 12 deg C
    give the same run, and the supplied series is not changed."""
    series = _series(np.full(N_STEPS, 12.0))
    results = [
        _run(FloatVariable(12.0)),
        _run(DataArrayVariable(xr.DataArray(np.full(2, 12.0), dims=["nface"]),
                               time_dimension=None, space_dimension="nface")),
        _run(DataArrayVariable(
            xr.DataArray(np.full((N_STEPS, 2), 12.0), dims=["time", "nface"],
                         coords={"time": TIMES}), space_dimension="nface")),
        _run(series),
    ]
    for water, sediment in results[1:]:
        np.testing.assert_array_equal(water, results[0][0])
        np.testing.assert_array_equal(sediment, results[0][1])
    assert results[0][1].shape == (2,)
    assert (results[0][1] != 12.0).all()
    assert (series.get_data() == 12.0).all()


def test_varying_series_is_an_initial_condition_only_when_evolving():
    varying = np.linspace(12.0, 30.0, N_STEPS)
    with pytest.warns(UserWarning, match="only its value at the start time"):
        evolved = _run(_series(varying))
    np.testing.assert_array_equal(evolved[1], _run(FloatVariable(12.0))[1])

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _, prescribed = _run(_series(varying), Temperature(
            time_step=STEP, evolve_sediment_temperature=False))
    np.testing.assert_array_equal(prescribed, varying)


def test_thin_sediment_layer_raises_at_the_stability_limit():
    """The explicit update needs dt <= 0.5 h2^2 / alphas."""
    limit = np.sqrt(2.0 * 0.0432 * 300.0 / 86400.0)
    with pytest.raises(ValueError, match="too thin for the temperature time step"):
        _run(FloatVariable(12.0), thickness=0.99 * limit)
    _, sediment = _run(FloatVariable(12.0), thickness=1.01 * limit)
    assert (sediment > 10.0 - 1.0).all() and (sediment < 21.0).all()


def test_positional_arguments_keep_their_order():
    t = Temperature(0.3, 1.5, 2.0, 1500.0, 1000.0, 0.9, 0.0061,
                    timedelta(minutes=1), False)
    assert (t.wind_a, t.wind_b, t.wind_c) == (0.3, 1.5, 2.0)
    assert t.sediment_density == 1500.0
    assert t.sediment_specific_heat == 1000.0
    assert t.air_diffusivity_ratio == 0.9
    assert t.sediment_diffusivity == 0.0061
    assert t.time_step_seconds == 60.0
    assert t.use_sediment_temperature is False
    with pytest.raises(TypeError):
        Temperature(0.3, 1.5, 2.0, 1500.0, 1000.0, 0.9, 0.0061,
                    timedelta(minutes=1), False, 10.0)


@pytest.mark.parametrize("wind", [0.0, 3.0, 8.0])
def test_wind_function_at_2_m_is_that_of_ce_qual_w2(wind):
    """Latent heat equals (9.2 + 0.46 W^2) W/m2/mmHg times the vapor pressure
    difference, at 20 deg C and 1013.25 mb, with W at 2 m."""
    t = Temperature(wind_function_height=2.0)
    air_vapor_pressure = 10.0
    latent = t.flux_components(
        water_temperature=20.0, cloudiness=0.0, air_temperature=20.0,
        solar_flux=0.0, wind_speed=wind, atmospheric_pressure=1013.25,
        atmospheric_vapor_pressure=air_vapor_pressure,
        sediment_temperature=20.0, sediment_thickness=0.1)["q_latent"]
    difference = float(t.saturation_vapor_pressure(20.0)) - air_vapor_pressure
    expected = (9.2 + 0.46 * wind**2) * difference / 1.33322
    assert abs(float(latent)) == pytest.approx(expected, rel=1e-3)


@pytest.mark.parametrize("stability", [False, True])
def test_equilibrium_temperature_is_found_where_newton_does_not_converge(stability):
    """Ordinary weather: the net flux changes sign at the returned value."""
    rng = np.random.default_rng(1)
    n = 500
    forcing = {name: xr.DataArray(rng.uniform(low, high, n), dims=["c"])
               for name, (low, high) in {
                   "cloudiness": (0.0, 1.0), "air_temperature": (0.0, 35.0),
                   "solar_flux": (0.0, 900.0), "wind_speed": (0.5, 8.0),
                   "atmospheric_vapor_pressure": (4.0, 20.0),
                   "sediment_temperature": (5.0, 25.0)}.items()}
    forcing["atmospheric_pressure"] = xr.full_like(forcing["cloudiness"], 1013.0)
    forcing["sediment_thickness"] = xr.full_like(forcing["cloudiness"], 0.1)
    t = Temperature(use_richardson_stability=stability)
    teq = t.equilibrium_temperature(**forcing)
    assert np.isfinite(teq).all()
    assert (t.flux_net(water_temperature=teq - 0.02, **forcing) > 0.0).all()
    assert (t.flux_net(water_temperature=teq + 0.02, **forcing) < 0.0).all()


class _Named(Process):
    variables: list[str] = []

    def __init__(self, name: str, upstream: tuple[str, ...] = ()) -> None:
        super().__init__(STEP)
        self._name = name
        self.upstream_processes = upstream

    def run(self, time, registry) -> None:
        pass

    def process_name(self) -> str:
        return self._name


def _init(*processes) -> None:
    Model(
        processes=processes, variable_registry=VariableRegistry(),
        variable_data_sources={}, start_time=START, end_time=START + STEP,
        time_step=STEP, output_variables=[],
    ).init_model()


def test_upstream_process_may_be_absent_but_not_late():
    reader = _Named("Reader", ("Source", "Other"))
    _init(reader)
    _init(_Named("Source"), reader)
    with pytest.raises(ValueError, match="must be listed before it"):
        _init(reader, _Named("Source"))
