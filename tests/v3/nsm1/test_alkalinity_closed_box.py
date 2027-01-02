"""Alkalinity balance of a closed box with algae and denitrification.

The algae terms (``rca = AWc/AWa``) and the denitrification term
(``r_alkden = 1/14/1000``) are active together, so an error in either ratio or
in the way they are added is found. ``test_alkalinity_carbon_ratio.py`` and
``test_alkalinity_denitrification_ratio.py`` test them one at a time.

The expected values use constants written in this file, not values read from
the process or the parameter defaults.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


# --- Independently hardcoded reference constants (no shared symbol). ---
R_ALKAA = 14.0 / 106.0 / 12.0 / 1000.0   # eq/mg-C, NH4 photosynthesis
R_ALKAN = 18.0 / 106.0 / 12.0 / 1000.0   # eq/mg-C, NO3 photosynthesis
RCA_INTENSIVE = 40.0 / 1000.0            # AWc/AWa = 0.04 mg-C/ug-Chla
R_ALKDEN = 1.0 / 14.0 / 1000.0           # 1 eq alkalinity / mol NO3-N
EQ_TO_MG_CACO3 = 50000.0
DT = timedelta(minutes=5)
DT_DAYS = DT.total_seconds() / 86400.0


@dataclass
class _MockNitrogen:
    nitrification_flux_rate: xr.DataArray
    denitrification_flux_rate: xr.DataArray


@dataclass
class _MockFloatingAlgae:
    algal_growth_rate: xr.DataArray
    algal_respiration_rate: xr.DataArray
    algal_nh4_uptake_fraction: xr.DataArray | float


def test_closed_box_alkalinity_balance():
    """The net change over one substep is the sum of the terms for
    denitrification, algal growth and algal respiration, each computed here
    with ``rca = AWc/AWa`` and 1 eq per mole of N.
    """
    denit_flux = 0.5      # mg-N/L/d (water-column NO3 denitrification)
    ap_growth = 8.0       # ug-Chla/L/d
    ap_resp = 3.0         # ug-Chla/L/d
    fnh4 = 1.0            # all-NH4 uptake (growth is a net Alk sink)

    # --- Independent (v1-mirror) expectation, hardcoded literals ---
    # dAlk/dt = denit_source - algal_growth_sink + algal_resp_source
    denit_source = R_ALKDEN * denit_flux * EQ_TO_MG_CACO3
    algal_growth_sink = (
        (R_ALKAA * fnh4 - R_ALKAN * (1.0 - fnh4))
        * ap_growth * RCA_INTENSIVE * EQ_TO_MG_CACO3
    )
    algal_resp_source = ap_resp * R_ALKAA * RCA_INTENSIVE * EQ_TO_MG_CACO3
    expected_rate = denit_source - algal_growth_sink + algal_resp_source
    expected_delta = expected_rate * DT_DAYS

    # Values that must not match: the weight alone (rca=40, 1000 times
    # larger) and 4 eq per mole of N (r_alkden=4/14/1000).
    raw_growth_sink = algal_growth_sink * 1000.0
    raw_resp_source = algal_resp_source * 1000.0
    fourx_denit = denit_source * 4.0
    rate_with_wrong_factors = fourx_denit - raw_growth_sink + raw_resp_source

    alk = Alkalinity(time_step=DT)
    alk.diagnostics = Diagnostics()
    alk.use_nitrogen = True
    alk.use_floating_algae = True
    alk.nitrogen_process = _MockNitrogen(
        nitrification_flux_rate=xr.DataArray(np.array([0.0]), dims="cell"),
        denitrification_flux_rate=xr.DataArray(
            np.array([denit_flux]), dims="cell"
        ),
    )
    alk.floating_algae_process = _MockFloatingAlgae(
        algal_growth_rate=xr.DataArray(np.array([ap_growth]), dims="cell"),
        algal_respiration_rate=xr.DataArray(np.array([ap_resp]), dims="cell"),
        algal_nh4_uptake_fraction=xr.DataArray(np.array([fnh4]), dims="cell"),
    )

    reg = InMemoryRegistry()
    one = lambda v: xr.DataArray(np.array([v]), dims="cell")
    reg.register("alkalinity", one(120.0))
    reg.register("water_temperature", one(20.0))
    reg.register("depth", one(1.0))

    t = datetime(2026, 5, 16)
    alk.run(t, reg)

    # Net rate (cached) matches the independently composed expectation.
    np.testing.assert_allclose(
        np.asarray(alk.alk_rate), expected_rate, rtol=1e-12
    )
    # State delta over the substep matches.
    alk_final = np.asarray(reg.get_at_time("alkalinity", t))
    np.testing.assert_allclose(
        alk_final - 120.0, expected_delta, rtol=1e-12
    )
    # The result must differ from the one with both of those values.
    assert np.all(np.abs(np.asarray(alk.alk_rate) - rate_with_wrong_factors) > 1.0)

    # Per-term cross-checks (each independently hardcoded).
    np.testing.assert_allclose(
        np.asarray(alk.alk_denitrification_rate), denit_source, rtol=1e-12
    )
    np.testing.assert_allclose(
        np.asarray(alk.alk_algal_growth_rate), algal_growth_sink, rtol=1e-12
    )
    np.testing.assert_allclose(
        np.asarray(alk.alk_algal_respiration_rate),
        algal_resp_source, rtol=1e-12,
    )
    assert alk.diagnostics.clip_events == {}, (
        "the closed box logged a clip event"
    )
