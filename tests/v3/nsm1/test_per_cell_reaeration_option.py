"""A reaeration option given per cell selects the formula cell by cell."""

from datetime import datetime

import numpy as np
import xarray as xr

from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

START = datetime(2024, 7, 1)


def _n2_after_one_step(wind_option):
    demo = build_nsm1_demo(process_parameters={
        "DOX": {
            "wind_reaeration_option": wind_option,
            "wind_speed": 5.0,
            "wind_input_height": 10.0,
        },
    })
    demo.run(START, 1)
    return demo.registry.get("n2").values


def test_per_cell_wind_option_matches_uniform_runs():
    """Cells with option 4 match a run with option 4 in every cell, and cells
    with option 1 (user rate of zero) match a run with option 1 in every cell."""
    per_cell = xr.DataArray([1, 4, 1, 4, 1], dims="cell")
    mixed = _n2_after_one_step(per_cell)
    none = _n2_after_one_step(1)
    banks_herrera = _n2_after_one_step(4)

    assert not np.allclose(none, banks_herrera, rtol=0, atol=1e-12)
    np.testing.assert_allclose(mixed[[0, 2, 4]], none[[0, 2, 4]], rtol=1e-13)
    np.testing.assert_allclose(mixed[[1, 3]], banks_herrera[[1, 3]], rtol=1e-13)
