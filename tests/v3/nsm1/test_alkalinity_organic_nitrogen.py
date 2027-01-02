"""Alkalinity from hydrolysis of organic N to ammonium.

Each mole of NH4 produced from organic N adds 1 eq of alkalinity, which is
50 mg-CaCO3 per 14 mg-N. v1 and Fortran omit the term;
``use_OrgN_alkalinity=False`` omits it here. The expected values use constants
written in this file.
"""
from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    build_nsm1_demo,
    default_initial_conditions,
)

START = datetime(2026, 1, 1)
# Benthic algae rates and background light extinction of the stored values.
STORED_ALGAE = {
    "mub_max_20": 0.4, "krb_20": 0.2, "kdb_20": 0.3, "lambda0": 0.02,
}
# Denitrification rate (1/d) of the stored values.
STORED_NITROGEN = {"kdnit_20": 0.002}
OFF = {
    "Alkalinity": {"use_OrgN_alkalinity": False},
    "BenthicAlgae": STORED_ALGAE,
    "Nitrogen": STORED_NITROGEN,
    # The stored values belong to a run without exchange with the air.
    "DOX": {"hydraulic_reaeration_option": 1, "kah_20_user": 0.0},
}

# Alkalinity (mg-CaCO3/L) and DIC (mg-C/L) after 288 steps of 5 minutes of the
# run in ``_run`` without the term and without exchange with the air. They were
# calculated with this package and are not an independent check.
ALKALINITY_WITHOUT_TERM = [
    21.922385972984024,
    51.92238597298403,
    101.92238597298402,
    151.92238597298396,
    201.92238597298396,
]
DIC_WITHOUT_TERM = [
    4.3394035641948365,
    11.339403564194841,
    23.339403564194836,
    35.339403564194946,
    46.339403564194946,
]


def _cells(values) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def _run(parameters=None):
    ic = default_initial_conditions()
    ic["alkalinity"] = _cells([20.0, 50.0, 100.0, 150.0, 200.0])
    ic["dic"] = _cells([5.0, 12.0, 24.0, 36.0, 47.0])
    demo = build_nsm1_demo(
        initial_conditions=ic, process_parameters=parameters or {}
    )
    demo.run(START, 288)
    return demo


def _hydrolysis_only(organic_n, temperature, **nitrogen):
    """One-cell demo without algae, with a time step of 1 hour.

    The only nitrogen rate that is not zero is hydrolysis of organic N
    (0.1 1/d at 20 C), unless ``nitrogen`` sets another one.
    """
    ic = default_initial_conditions(n_cells=1)
    ic["organic_nitrogen"] = _cells([organic_n])
    ic["alkalinity"] = _cells([100.0])
    ic["water_temperature"] = _cells([temperature])
    ic["algae_floating"] = _cells([0.0])
    ic["benthic_algae"] = _cells([0.0])
    rates = {
        "kon_20": 0.1, "kon_theta": 1.047, "knit_20": 0.0, "kdnit_20": 0.0,
        "vson_20": 0.0, "rnh4_20": 0.0, "vno3_20": 0.0,
    }
    return build_nsm1_demo(
        time_step=timedelta(hours=1),
        initial_conditions=ic,
        process_parameters={"Nitrogen": {**rates, **nitrogen}},
    )


def test_one_step_matches_hand_calculation():
    """2 mg-N/L at 20 C and 0.1 1/d for 1 hour.

    Hydrolysis = 0.1 * 2 / 24 = 0.0083333 mg-N/L, and the alkalinity is that
    times 50 / 14 = 0.0297619 mg-CaCO3/L.
    """
    demo = _hydrolysis_only(2.0, 20.0)
    demo.step(START)
    process = demo.model.get_process("Alkalinity")
    np.testing.assert_allclose(
        demo.registry.get("alkalinity").values - 100.0, 0.1 * 2.0 / 24.0 * 50.0 / 14.0,
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        process.alk_orgn_hydrolysis_rate, 0.2 * 50.0 / 14.0, rtol=1e-12
    )


def test_source_follows_the_organic_nitrogen_lost():
    """Over 10 days at 25 C, 1 eq is added per mole of N hydrolyzed."""
    demo = _hydrolysis_only(2.0, 25.0)
    demo.run(START, 240)
    lost = 2.0 - demo.registry.get("organic_nitrogen").values
    assert lost[0] > 1.0
    np.testing.assert_allclose(
        demo.registry.get("alkalinity").values - 100.0, lost * 50.0 / 14.0, rtol=1e-10
    )


def test_bed_release_of_ammonium_adds_no_alkalinity():
    demo = _hydrolysis_only(0.0, 20.0, rnh4_20=0.5)
    before = demo.registry.get("ammonium").values.copy()
    demo.step(START)
    assert np.all(demo.registry.get("ammonium").values > before)
    np.testing.assert_array_equal(demo.registry.get("alkalinity").values, 100.0)


@pytest.mark.parametrize(
    "name, expected",
    [("alkalinity", ALKALINITY_WITHOUT_TERM), ("dic", DIC_WITHOUT_TERM)],
)
def test_option_off_reproduces_the_results_without_the_term(name, expected):
    demo = _run(OFF)
    np.testing.assert_array_equal(demo.registry.get(name).values, expected)


def test_option_is_on_by_default():
    with_term = _run(
        {"BenthicAlgae": STORED_ALGAE, "Nitrogen": STORED_NITROGEN}
    ).registry.get("alkalinity").values
    assert np.all(with_term > np.array(ALKALINITY_WITHOUT_TERM))
