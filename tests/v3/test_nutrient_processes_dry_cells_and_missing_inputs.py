"""Nitrogen, Phosphorus, POM, CBOD and Pathogen in dry cells and with missing
inputs. No wet mask is used."""

from datetime import datetime

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry
from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.pathogen import Pathogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.pom import POM

TIME = datetime(2026, 7, 1)

INPUTS = {
    "ammonium": 0.5,
    "nitrate": 2.0,
    "organic_nitrogen": 1.5,
    "tip": 0.1,
    "organic_phosphorus": 0.2,
    "pom": 10.0,
    "poc": 2.0,
    "cbod": 5.0,
    "pathogen": 100.0,
    "oxygen_dissolved": 8.0,
    "water_temperature": 20.0,
    "solar_radiation": 400.0,
    "Solid": 10.0,
    "algae_floating": 20.0,
}

# Bed release and bed loss are on, so that every term with a depth is used.
PROCESSES = {
    "Nitrogen": (
        lambda: Nitrogen(parameters={"rnh4_20": 0.1, "vno3_20": 0.1}),
        ("ammonium", "nitrate", "organic_nitrogen"),
        ("water_temperature", "oxygen_dissolved", "ammonium"),
    ),
    "Phosphorus": (
        lambda: Phosphorus(parameters={"rpo4_20": 0.1, "kdpo4": 1.0e5}),
        ("tip", "organic_phosphorus"),
        ("water_temperature", "Solid", "tip"),
    ),
    "POM": (POM, ("pom",), ("water_temperature", "poc", "pom")),
    "CBOD": (
        CBOD, ("cbod",), ("water_temperature", "oxygen_dissolved", "cbod"),
    ),
    "Pathogen": (
        Pathogen,
        ("pathogen",),
        ("water_temperature", "solar_radiation", "poc"),
    ),
}


def _process(name):
    process = PROCESSES[name][0]()
    process.use_floating_algae = False
    process.use_benthic_algae = False
    return process


def _registry(depth, **changes):
    registry = InMemoryRegistry()
    for name, value in {**INPUTS, **changes}.items():
        values = np.broadcast_to(np.asarray(value, float), (len(depth),))
        registry.register(name, xr.DataArray(values.copy(), dims="cell"))
    registry.register("depth", xr.DataArray(np.array(depth, float), dims="cell"))
    return registry


@pytest.mark.parametrize("name", PROCESSES)
def test_dry_cell_keeps_its_state_and_reacts_again_when_wet(name):
    """The dry cell keeps its state, and then follows a cell that stays wet."""
    states = PROCESSES[name][1]
    process = _process(name)
    registry = _registry([0.0, 1.5])
    wet_only = _registry([1.5, 1.5])

    process.run(TIME, registry)
    for state in states:
        values = registry.get(state).values
        assert values[0] == INPUTS[state]
        assert values[1] != INPUTS[state]
    for rate in process.REGISTRY_DIAGNOSTICS:
        assert np.broadcast_to(getattr(process, rate), (2,))[0] == 0.0
    assert process.diagnostics.clip_events == {}

    registry.register("depth", wet_only.get("depth"))
    process.run(TIME, registry)
    _process(name).run(TIME, wet_only)
    for state in states:
        assert registry.get(state).values[0] == wet_only.get(state).values[0]


@pytest.mark.parametrize(
    "name, missing",
    [(name, v) for name, case in PROCESSES.items() for v in case[2]],
)
def test_missing_input_in_a_wet_cell_raises(name, missing):
    registry = _registry([1.5, 1.5, 1.5], **{missing: [1.0, np.nan, 1.0]})
    before = {s: registry.get(s).values.copy() for s in PROCESSES[name][1]}

    with pytest.raises(ValueError, match=f"{name}: {missing} is missing .* cell 1"):
        _process(name).run(TIME, registry)
    for state, values in before.items():
        np.testing.assert_array_equal(registry.get(state).values, values)


@pytest.mark.parametrize("name", PROCESSES)
def test_missing_input_in_a_dry_cell_is_allowed(name):
    registry = _registry([0.0, 1.5], water_temperature=[np.nan, 20.0])
    _process(name).run(TIME, registry)
    for state in PROCESSES[name][1]:
        assert registry.get(state).values[0] == INPUTS[state]
        assert np.isfinite(registry.get(state).values[1])


@pytest.mark.parametrize("name", PROCESSES)
def test_missing_depth_raises(name):
    with pytest.raises(ValueError, match=f"{name}: depth is missing .* cell 1"):
        _process(name).run(TIME, _registry([1.5, np.nan]))
