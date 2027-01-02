"""Alkalinity terms for algae use the carbon ratios ``rca`` and ``rcb``.

The ratios are ``rca = AWc/AWa`` and ``rcb = BWc/BWd``. Using the weights
``AWc`` and ``BWc`` alone would make the terms 1000 and 100 times too large.

The expected values use constants written in this file, not the process
attributes or the parameter defaults, so a wrong value in the code cannot also
be in the reference. For the bloom below the floating algae term is about
9.172e-4 mg-CaCO3/L per 5-minute step.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


# --- Independently hardcoded reference constants (the "v1-mirror" side).
# These literals are NOT imported from the v3 parameter library; they
# reproduce the v1 / Fortran / CE-QUAL-W2 convention by hand. ---
R_ALKAA = 14.0 / 106.0 / 12.0 / 1000.0   # eq/mg-C, NH4 photosynthesis path
R_ALKAN = 18.0 / 106.0 / 12.0 / 1000.0   # eq/mg-C, NO3 photosynthesis path
R_ALKBA = 14.0 / 106.0 / 12.0 / 1000.0   # eq/mg-C, benthic NH4 path
AWC_RAW = 40.0      # mg-C per stoichiometric unit
AWA_RAW = 1000.0    # ug-Chla per stoichiometric unit
BWC_RAW = 40.0      # mg-C per stoichiometric unit
BWD_RAW = 100.0     # mg-D per stoichiometric unit
RCA_INTENSIVE = AWC_RAW / AWA_RAW   # 0.04 mg-C/ug-Chla  (correct)
RCB_INTENSIVE = BWC_RAW / BWD_RAW   # 0.40 mg-C/mg-D     (correct)
EQ_TO_MG_CACO3 = 50000.0

DT = timedelta(minutes=5)
DT_DAYS = DT.total_seconds() / 86400.0


@dataclass
class _MockFloatingAlgae:
    algal_growth_rate: xr.DataArray
    algal_respiration_rate: xr.DataArray
    algal_nh4_uptake_fraction: xr.DataArray | float


@dataclass
class _MockBenthicAlgae:
    balgae_growth_rate: xr.DataArray
    balgae_respiration_rate: xr.DataArray
    balgae_nh4_uptake_fraction: xr.DataArray | float


def _registry(alk0: float) -> InMemoryRegistry:
    reg = InMemoryRegistry()
    reg.register("alkalinity", xr.DataArray(np.array([alk0]), dims="cell"))
    reg.register(
        "water_temperature", xr.DataArray(np.array([20.0]), dims="cell")
    )
    reg.register("depth", xr.DataArray(np.array([1.0]), dims="cell"))
    return reg


def test_floating_growth_uses_intensive_ratio_not_raw_weight():
    """Growth of 12 ug-Chla/L/d with all uptake as NH4.

    The change is about 9.172e-4 mg-CaCO3/L per 5-minute step. With the
    weight alone it would be 1000 times larger.
    """
    ap_growth = 12.0
    fnh4 = 1.0

    # Independently computed expectation (v1-mirror, hardcoded literals).
    expected_rate = (
        (R_ALKAA * fnh4 - R_ALKAN * (1.0 - fnh4))
        * ap_growth
        * RCA_INTENSIVE
        * EQ_TO_MG_CACO3
    )
    raw_weight_rate = (
        (R_ALKAA * fnh4 - R_ALKAN * (1.0 - fnh4))
        * ap_growth
        * AWC_RAW            # weight alone, not AWc/AWa
        * EQ_TO_MG_CACO3
    )
    # Order of magnitude; the exact check is the rtol=1e-12 assert below.
    np.testing.assert_allclose(
        abs(expected_rate * DT_DAYS), 9.172e-4, rtol=1e-3
    )
    np.testing.assert_allclose(raw_weight_rate, 1000.0 * expected_rate,
                               rtol=1e-12)

    alk = Alkalinity(time_step=DT)
    alk.diagnostics = Diagnostics()
    alk.use_floating_algae = True
    alk.floating_algae_process = _MockFloatingAlgae(
        algal_growth_rate=xr.DataArray(np.array([ap_growth]), dims="cell"),
        algal_respiration_rate=xr.DataArray(np.array([0.0]), dims="cell"),
        algal_nh4_uptake_fraction=xr.DataArray(np.array([fnh4]), dims="cell"),
    )

    reg = _registry(100.0)
    alk.run(datetime(2026, 5, 16), reg)

    flux = np.asarray(alk.alk_algal_growth_rate)
    np.testing.assert_allclose(flux, expected_rate, rtol=1e-12)
    # It must not be the value from the weight alone (1000 times larger).
    assert np.all(np.abs(flux - raw_weight_rate) > 1.0)

    # Growth is a net sink under all-NH4 uptake: alk drops by ~9.172e-4
    # over one 5-min step, NOT ~9.172e-1.
    alk_final = np.asarray(reg.get_at_time("alkalinity", datetime(2026, 5, 16)))
    delta = alk_final - 100.0
    np.testing.assert_allclose(delta, -expected_rate * DT_DAYS, rtol=1e-12)
    assert np.all(np.abs(delta) < 1.0e-2)  # about 0.92 with the weight alone


def test_benthic_growth_uses_intensive_ratio_not_raw_weight():
    """The benthic term uses rcb = BWc/BWd; the weight alone is 100 times larger."""
    ab_growth = 5.0  # g-D/m^2/d
    fnh4 = 1.0
    fb = 0.9
    depth = 1.0

    expected_rate = (
        (1.0 / depth)
        * (R_ALKBA * fnh4 - R_ALKAN * (1.0 - fnh4))
        * ab_growth
        * fb
        * RCB_INTENSIVE
        * EQ_TO_MG_CACO3
    )
    raw_weight_rate = (
        (1.0 / depth)
        * (R_ALKBA * fnh4 - R_ALKAN * (1.0 - fnh4))
        * ab_growth
        * fb
        * BWC_RAW            # weight alone
        * EQ_TO_MG_CACO3
    )
    np.testing.assert_allclose(raw_weight_rate, 100.0 * expected_rate,
                               rtol=1e-12)

    alk = Alkalinity(time_step=DT)
    alk.diagnostics = Diagnostics()
    alk.use_benthic_algae = True
    alk.benthic_algae_process = _MockBenthicAlgae(
        balgae_growth_rate=xr.DataArray(np.array([ab_growth]), dims="cell"),
        balgae_respiration_rate=xr.DataArray(np.array([0.0]), dims="cell"),
        balgae_nh4_uptake_fraction=xr.DataArray(np.array([fnh4]), dims="cell"),
    )

    reg = _registry(100.0)
    alk.run(datetime(2026, 5, 16), reg)

    flux = np.asarray(alk.alk_benthic_algae_growth_rate)
    np.testing.assert_allclose(flux, expected_rate, rtol=1e-12)
    assert np.all(np.abs(flux - raw_weight_rate) > 1.0)


def test_synthetic_bloom_is_not_clipped():
    """A bloom that lasts one day does not drive alkalinity negative.

    The growth and respiration terms are about 0.1 per day, so a pool of 100
    mg-CaCO3/L changes by about 1 and no clip event occurs. With the weight
    alone (1000 times larger) alkalinity would reach zero within a few
    substeps.
    """
    ap_growth = 10.0
    ap_resp = 8.0
    fnh4 = 0.6

    alk = Alkalinity(time_step=DT)
    diagnostics = Diagnostics()
    alk.diagnostics = diagnostics
    alk.use_floating_algae = True
    alk.floating_algae_process = _MockFloatingAlgae(
        algal_growth_rate=xr.DataArray(np.array([ap_growth]), dims="cell"),
        algal_respiration_rate=xr.DataArray(np.array([ap_resp]), dims="cell"),
        algal_nh4_uptake_fraction=xr.DataArray(np.array([fnh4]), dims="cell"),
    )

    reg = _registry(100.0)
    start = datetime(2026, 5, 16)
    end = start + timedelta(days=1)
    t = start
    while t < end:
        alk.run(t, reg)
        t += DT

    alk_final = np.asarray(reg.get_at_time("alkalinity", t))
    # Alkalinity never reaches zero, so nothing is clipped.
    assert diagnostics.clip_events == {}, (
        f"Synthetic bloom fired clip events "
        f"(expected none): "
        f"{diagnostics.clip_events!r}"
    )
    # The change is of the order of 1 mg-CaCO3/L.
    assert np.all(alk_final > 90.0)
    assert np.all(alk_final < 110.0)
    assert np.all(np.isfinite(alk_final))
