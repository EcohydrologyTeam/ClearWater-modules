"""Which variables the wet mask applies to.

The mask acts on the variables a process writes, its ``output_variables``. The
forcing it reads, such as wind speed, is left alone. A process without
``output_variables`` is taken to write everything in ``variables``.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_data.variables import DataArrayVariable, VariableRegistry
from clearwater_modules_v3 import Temperature
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes.base import Process

START = datetime(2026, 1, 1)
STEP = timedelta(minutes=5)


def test_temperature_declares_output_variables():
    """v3 Temperature class must expose an ``output_variables`` list
    so the orchestrator knows what to mask."""
    assert hasattr(Temperature, "output_variables")
    assert Temperature.output_variables == [
        "water_temperature",
        "sediment_temperature",
    ]


def test_temperature_output_variables_is_subset_of_variables():
    """Sanity: every declared output must also be in the full variables
    list, otherwise the registry I/O paths are inconsistent."""
    for name in Temperature.output_variables:
        assert name in Temperature.variables


def test_temperature_output_variables_excludes_forcings():
    """The forcings that Temperature *reads* must NOT be in
    output_variables."""
    forcings = {
        "wind_speed",
        "air_temperature",
        "solar_radiation",
        "cloudiness",
        "atmospheric_pressure",
        "atmospheric_vapor_pressure",
        "wetted_surface_area",
        "volume",
        "sediment_thickness",
    }
    for name in forcings:
        assert name not in Temperature.output_variables, (
            f"{name!r} is a forcing input and should not be in "
            f"Temperature.output_variables"
        )


class _AddOne(Process):
    """Adds 1 to ``state`` and to ``other`` in every cell."""

    variables = ["state", "other"]

    def __init__(self, output_variables=None) -> None:
        super().__init__(STEP)
        if output_variables is not None:
            self.output_variables = output_variables

    def run(self, time, registry) -> None:
        for name in self.variables:
            registry.set_at_time(name, time, registry.get_at_time(name, time) + 1.0)

    def process_name(self) -> str:
        return "AddOne"


def _run_add_one(process, *, mask: bool) -> dict[str, list[float]]:
    registry = VariableRegistry()
    for name, values in (("state", [1.0, 2.0, 3.0]), ("other", [4.0, 5.0, 6.0]),
                         ("volume", [1.0, 0.0, 1.0])):
        registry.register(name, DataArrayVariable(
            xr.DataArray(np.array(values), dims=["nface"]),
            time_dimension=None, space_dimension="nface"))
    Model(
        processes=(process,), variable_registry=registry,
        variable_data_sources={}, start_time=START, end_time=START + 2 * STEP,
        time_step=STEP, output_variables=[],
        wet_mask_variable="volume" if mask else None,
    ).run()
    return {name: registry.get_variable(name).get_data().values.tolist()
            for name in ("state", "other", "volume")}


@pytest.mark.parametrize(
    "output_variables, mask, state, other",
    [
        (["state"], True, [2.0, 2.0, 4.0], [5.0, 6.0, 7.0]),
        (None, True, [2.0, 2.0, 4.0], [5.0, 5.0, 7.0]),
        # The second cell has no volume, so it has no water without a mask too.
        (["state"], False, [2.0, 2.0, 4.0], [5.0, 6.0, 7.0]),
    ],
    ids=["declared", "undeclared", "no-mask"],
)
def test_mask_holds_dry_cells_of_written_variables(
    output_variables, mask, state, other
):
    result = _run_add_one(_AddOne(output_variables), mask=mask)
    assert result == {"state": state, "other": other, "volume": [1.0, 0.0, 1.0]}
