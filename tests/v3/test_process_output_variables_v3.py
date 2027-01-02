"""Every NSM1 process declares the states it writes as ``output_variables``.

With a wet mask, ``Model`` holds the variables a process writes at their
value in dry cells and writes NaN for them to the output file. For a process
without ``output_variables`` it does this for every name in ``variables``,
including scalar forcing. Each process must therefore list exactly the
per-cell states it writes with ``registry.set_at_time`` in ``run()``.
"""
from __future__ import annotations

import pytest

from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.processes.pom import POM
from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.processes.pathogen import Pathogen
from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae


# (process class, expected output_variables) -- the per-cell states each
# process persists via registry.set_at_time in run(). Order-independent.
EXPECTED = [
    (Nitrogen, {"ammonium", "nitrate", "organic_nitrogen"}),
    (Carbon, {"poc", "doc", "dic"}),
    (DOX, {"oxygen_dissolved"}),
    (Phosphorus, {"tip", "organic_phosphorus"}),
    (CBOD, {"cbod"}),
    (POM, {"pom"}),
    (Alkalinity, {"alkalinity"}),
    (Pathogen, {"pathogen"}),
    (N2, {"n2"}),
    (FloatingAlgae, {"algae_floating"}),
    (BenthicAlgae, {"benthic_algae"}),
]


@pytest.mark.parametrize("cls,expected", EXPECTED, ids=[c.__name__ for c, _ in EXPECTED])
def test_process_declares_output_variables(cls, expected):
    declared = getattr(cls, "output_variables", None)
    assert declared is not None, (
        f"{cls.__name__} must declare class-level output_variables so "
        f"Model.__apply_wet_mask masks only outputs, not input forcings."
    )
    assert set(declared) == expected, (
        f"{cls.__name__}.output_variables={list(declared)} != expected {sorted(expected)}"
    )


@pytest.mark.parametrize("cls,expected", EXPECTED, ids=[c.__name__ for c, _ in EXPECTED])
def test_output_variables_exclude_common_forcings(cls, expected):
    """A process must not list input forcing as output, because the wet mask
    would then apply to the forcing."""
    forcings = {
        "depth", "water_temperature", "wind_speed", "solar_radiation",
        "air_temperature", "pressure_mb", "velocity", "flow", "wetted_surface_area",
    }
    declared = set(getattr(cls, "output_variables", []) or [])
    leaked = declared & forcings
    assert not leaked, f"{cls.__name__}.output_variables holds input forcings: {leaked}"
