"""FloatingAlgae and BenthicAlgae run without a Model.

``__init__`` sets ``use_nitrate``, ``use_ammonium`` and ``use_phosphate`` to
``True``, so a process that is built directly can run. With a Model,
``init_process`` sets them.
"""
from __future__ import annotations

from datetime import datetime

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae


N = 5
START = datetime(2026, 1, 1, 0, 0, 0)


def _da(value) -> xr.DataArray:
    return xr.DataArray(np.full(N, value, dtype=float), dims=["cell"])


def _registry(state_name, state_value) -> InMemoryRegistry:
    reg = InMemoryRegistry()
    reg.register(state_name, _da(state_value))
    reg.register("ammonium", _da(0.10))
    reg.register("nitrate", _da(0.20))
    reg.register("tip", _da(0.10))
    reg.register("depth", _da(1.0))
    reg.register("water_temperature", _da(20.0))
    reg.register("solar_radiation", _da(300.0))
    return reg


# (class, primary-state name, initial value)
CASES = [
    (FloatingAlgae, "algae_floating", 40.0),
    (BenthicAlgae, "benthic_algae", 5.0),
]


@pytest.mark.parametrize("cls, state_name, state_value", CASES)
def test_bare_construction_sets_nutrient_flags(cls, state_name, state_value):
    """The three flags are present (True) immediately after __init__,
    before any init_process call."""
    proc = cls()
    assert proc.use_nitrate is True
    assert proc.use_ammonium is True
    assert proc.use_phosphate is True


@pytest.mark.parametrize("cls, state_name, state_value", CASES)
def test_bare_construction_runs_one_substep(cls, state_name, state_value):
    """A bare-constructed process runs one substep without AttributeError
    and updates its primary state to a finite value."""
    proc = cls()
    reg = _registry(state_name, state_value)
    proc.run(START, reg)  # needs use_phosphate from __init__
    out = np.asarray(reg.get(state_name).values)
    assert out.shape == (N,)
    assert np.isfinite(out).all()
