"""Closed-system mass conservation tests for v3 NSM1.

With no boundaries and no settling, and with every source balanced by a sink,
the totals stay constant to round-off and ``diagnostics.clip_events`` stays
empty. This module tests total nitrogen with Nitrogen, CBOD with its losses
off, and the 1:1 use of oxygen by CBOD oxidation. The other processes have
their own ``test_<process>_closed_system.py`` files.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.utils.numerics import Diagnostics, clip_negative_state

# These helpers live in ``conftest.py`` and are auto-discovered as
# fixtures, but they are also imported directly so the test module can
# call them as plain functions.
from .conftest import (
    InMemoryRegistry,
    total_n,
    total_p,
    total_c,
    total_o2_equivalents,
    total_alkalinity,
)


# ---------------------------------------------------------------------------
# Total nitrogen
# ---------------------------------------------------------------------------


def test_total_n_conservation_closed_system_nitrogen_only(
    in_memory_registry: InMemoryRegistry,
    closed_system_config,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """Total nitrogen is conserved across 100 substeps of v3 Nitrogen.

    Setup:
    * 5-cell mesh, ``initial_state_5cell`` initial conditions
    * No algae processes, so ``use_floating_algae`` and ``use_benthic_algae``
      give zero. The remaining terms are nitrification (NH4 to NO3) and OrgN
      hydrolysis (OrgN to NH4), which keep nitrogen in the pool, and the
      sediment fluxes, which are zero in the closed-system settings.
    * ``vson_20=0`` turns off OrgN settling.

    Expected:
    * ``total_n(state_final) == total_n(state_initial)`` (rtol=1e-12)
    * ``diagnostics.clip_events == {}``
    """
    start, end, time_step = closed_system_time_window

    # Build a v3 Nitrogen with v1-aligned defaults plus closed-system
    # overrides. ``parameters`` overrides drive the v3 NITROGEN_DEFAULTS
    # entries; ``vson_20=0`` makes the OrgN reservoir closed (no settling
    # to bed). ``kon_20`` is left at its default so the OrgN -> NH4
    # hydrolysis pathway exercises end-to-end, but it is mass-conserving
    # within the total-N pool, so total N is still constant.
    nitrogen = Nitrogen(
        parameters={
            "vson_20": 0.0,        # OrgN settling disabled (closed system)
            "rnh4_20": closed_system_config.rnh4_20,
            "vno3_20": closed_system_config.vno3_20,
        },
        time_step=time_step,
        # Nitrification is on because it keeps nitrogen in the pool.
        # Denitrification is off because it moves nitrogen to N2, which
        # this test does not include.
        nitrification_rate=0.1,
        nitrification_theta=1.083,
        denitrification_rate=0.0,
        denitrification_theta=1.045,
        # Sediment exchange disabled by closed-system config
        sediment_ammonium_release_rate=closed_system_config.rnh4_20,
        sediment_ammonium_release_theta=1.0,
        sediment_denitrification_rate=closed_system_config.vno3_20,
        sediment_denitrification_theta=1.0,
        nitrification_oxygen_inhibition_factor=0.6,
        floating_algae_preference_factor=0.5,
    )
    # The v2 Nitrogen.run() depends on these flags being set; normally
    # they are populated by ``init_process(model, registry)`` when a
    # Model is connected. For the harness we set them directly so we can
    # exercise ``run`` in a Model-free unit-test mode.
    nitrogen.use_nitrate = True
    nitrogen.use_ammonium = True
    nitrogen.use_floating_algae = False
    nitrogen.use_benthic_algae = False

    # Snapshot the closed-system initial total-N pool.
    n_initial = float(total_n(in_memory_registry).values)

    # Run 100 substeps. Nitrogen.run changes the registry in place.
    diagnostics = Diagnostics()
    current_time = start
    step_index = 0
    while current_time < end:
        nitrogen.run(current_time, in_memory_registry)
        # Record any negative NH4 or NO3 in ``diagnostics``, which this
        # test owns.
        for state_name in ("ammonium", "nitrate"):
            current = in_memory_registry.get_at_time(state_name, current_time)
            clipped = clip_negative_state(
                current, state_name, diagnostics, step=step_index
            )
            in_memory_registry.set_at_time(state_name, current_time, clipped)
        current_time += time_step
        step_index += 1

    # Check 1: total-N constant to roundoff.
    n_final = float(total_n(in_memory_registry).values)
    np.testing.assert_allclose(
        n_final,
        n_initial,
        rtol=1e-12,
        err_msg=(
            "Closed-system total-N mass conservation failed. "
            f"initial={n_initial!r}, final={n_final!r}, "
            f"absolute drift={(n_final - n_initial)!r}"
        ),
    )

    # A clip event here would mean that the parameters or the initial
    # conditions are not physically reasonable.
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under closed-system conditions: "
        f"{diagnostics.clip_events!r}. The clip log is "
        f"{diagnostics.clip_log!r}."
    )


# ---------------------------------------------------------------------------
# Checks of the helper functions
# ---------------------------------------------------------------------------
# These compare the totals from the conftest helpers with values computed by
# hand from a known state.


def test_total_n_helper_returns_finite_positive(in_memory_registry: InMemoryRegistry) -> None:
    """``total_n`` over the 5-cell initial state returns a finite positive 0-d DataArray."""
    result = total_n(in_memory_registry)
    assert result.ndim == 0
    assert np.isfinite(float(result.values))
    assert float(result.values) > 0.0


def test_total_p_helper_returns_finite_positive(in_memory_registry: InMemoryRegistry) -> None:
    result = total_p(in_memory_registry)
    assert result.ndim == 0
    assert np.isfinite(float(result.values))
    assert float(result.values) > 0.0


def test_total_c_helper_returns_finite_positive(in_memory_registry: InMemoryRegistry) -> None:
    result = total_c(in_memory_registry)
    assert result.ndim == 0
    assert np.isfinite(float(result.values))
    assert float(result.values) > 0.0


def test_total_o2_equivalents_helper_returns_finite_positive(
    in_memory_registry: InMemoryRegistry,
) -> None:
    result = total_o2_equivalents(in_memory_registry)
    assert result.ndim == 0
    assert np.isfinite(float(result.values))
    assert float(result.values) > 0.0


def test_total_alkalinity_helper_returns_finite_positive(
    in_memory_registry: InMemoryRegistry,
) -> None:
    result = total_alkalinity(in_memory_registry)
    assert result.ndim == 0
    assert np.isfinite(float(result.values))
    assert float(result.values) > 0.0


def test_helpers_skip_missing_pools() -> None:
    """A registry with only NH4 should still produce a finite total-N
    (algal contribution drops out, but the NH4 pool sums correctly)."""
    registry = InMemoryRegistry()
    registry.register("ammonium", xr.DataArray(np.array([1.0, 2.0, 3.0]), dims="cell"))
    result = total_n(registry)
    np.testing.assert_allclose(float(result.values), 6.0, rtol=1e-12)


def test_diagnostics_import_smoke() -> None:
    """Smoke: ``Diagnostics`` constructs and starts empty.

    The check ``diagnostics.clip_events == {}`` depends on
    a freshly-constructed ``Diagnostics`` defaulting to an empty
    ``clip_events`` dict; this test checks that.
    """
    diag = Diagnostics()
    assert diag.clip_events == {}
    assert diag.clip_log == []
    assert diag.detail_limit_per_call == 10


# ---------------------------------------------------------------------------
# CBOD
# ---------------------------------------------------------------------------


def test_cbod_conservation_closed_system_loss_disabled(
    in_memory_registry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """CBOD does not change when oxidation and settling are turned off.

    Setup:
    * 5-cell mesh, ``initial_state_5cell`` initial conditions (CBOD
      = [2.0, 2.5, 3.0, 3.5, 4.0] mg/L).
    * ``kbod_20=0`` turns off oxidation and ``ksbod_20=0`` turns off
      settling, so the Forward Euler update leaves CBOD unchanged.
    * DOX is read from the registry (``oxygen_dissolved``). Its value has no
      effect when ``kbod_tc == 0``.

    Expected:
    * CBOD in each cell is constant (rtol=1e-12)
    * ``diagnostics.clip_events == {}``
    * ``cbod_oxidation_rate`` is stored on the process, because DOX reads it.
    """
    from clearwater_modules_v3.processes.cbod import CBOD

    start, end, time_step = closed_system_time_window

    cbod = CBOD(
        parameters={
            "kbod_20": 0.0,    # disable oxidation
            "ksbod_20": 0.0,   # disable settling (already 0 by default)
        },
        time_step=time_step,
    )
    # Wire the run-level diagnostics so clip events are routed to a
    # known container (mirrors the v3 Model's init_process pattern).
    diagnostics = Diagnostics()
    cbod.diagnostics = diagnostics

    # Snapshot the per-cell initial CBOD pool.
    cbod_initial = in_memory_registry.get_at_time("cbod", start).copy()

    # Run 100 substeps. CBOD.run mutates the registry in place via
    # ``set_at_time``.
    current_time = start
    while current_time < end:
        cbod.run(current_time, in_memory_registry)
        current_time += time_step

    # Check 1: per-cell CBOD constant to roundoff.
    cbod_final = in_memory_registry.get_at_time("cbod", end)
    np.testing.assert_allclose(
        cbod_final.values,
        cbod_initial.values,
        rtol=1e-12,
        err_msg=(
            "Closed-system CBOD conservation failed with oxidation and "
            "settling disabled. "
            f"initial={cbod_initial.values!r}, final={cbod_final.values!r}, "
            f"absolute drift={(cbod_final.values - cbod_initial.values)!r}"
        ),
    )

    # Check 2: no clip events under closed-system, physically
    # reasonable initial conditions.
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under closed-system CBOD conditions: "
        f"{diagnostics.clip_events!r}. The clip log is "
        f"{diagnostics.clip_log!r}."
    )

    # DOX reads ``cbod_oxidation_rate`` from the process as a sink. With
    # ``kbod_20=0`` the rate is zero, but the attribute must exist.
    assert hasattr(cbod, "cbod_oxidation_rate"), (
        "CBOD.run must cache 'cbod_oxidation_rate' as an instance "
        "attribute that DOX reads."
    )
    # With kbod_20=0 the cached rate is zero on every cell.
    cached_rate = cbod.cbod_oxidation_rate
    if isinstance(cached_rate, xr.DataArray):
        np.testing.assert_allclose(
            cached_rate.values,
            np.zeros_like(cached_rate.values),
            atol=0.0,
            rtol=0.0,
        )
    else:
        assert cached_rate == 0.0


def test_cbod_dox_coupled_stoichiometry(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """CBOD oxidation uses the same mass of CBOD and oxygen over 100 substeps.

    CBOD is in units of oxygen demand, so oxidizing 1 mg/L of CBOD uses
    1 mg-O2/L. Neither pool is conserved, but in each cell

        Delta(CBOD) == Delta(DOX)

    DOX reads the sink from ``cbod_oxidation_rate`` of the CBOD process
    (``processes/dox.py:_cbod_oxidation_flux``).

    Setup:
    * 5-cell mesh, ``initial_state_5cell`` initial conditions (CBOD =
      2.0-4.0 mg-O2/L, DOX = 8.0-10.0 mg-O2/L).
    * CBOD with the default ``kbod_20 = 0.12 1/d`` and ``ksbod_20 = 0``.
    * DOX without reaeration (``kah_20_user = kaw_20_user = 0``) and without
      SOD (``SOD_20 = 0``). ``use_floating_algae``, ``use_benthic_algae``,
      ``use_nitrogen`` and ``use_carbon`` are ``False``, so those fluxes are
      zero.
    * ``dox.use_cbod = True`` and ``dox.cbod_process = cbod`` are set by hand.

    Expected:
    * ``Delta(CBOD)[i] == Delta(DOX)[i]`` in every cell (rtol=1e-12), and the
      total change is not zero.
    * No clip events for CBOD or DOX.
    """
    start, end, time_step = closed_system_time_window

    cbod = CBOD(
        parameters={
            "kbod_20": 0.12,    # 1/d; default oxidation rate (drives mass transfer)
            "ksbod_20": 0.0,    # no settling (closed system)
        },
        time_step=time_step,
    )

    dox = DOX(
        parameters={
            # Disable atmospheric reaeration (closed system)
            "kah_20_user": 0.0,
            "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            # Disable sediment oxygen demand (closed system)
            "SOD_20": 0.0,
        },
        time_step=time_step,
    )
    # Connect the two processes by hand, because there is no Model here.
    dox.use_cbod = True
    dox.cbod_process = cbod

    cbod_initial = in_memory_registry.get("cbod").copy()
    dox_initial = in_memory_registry.get("oxygen_dissolved").copy()

    cbod_diagnostics = Diagnostics()
    dox_diagnostics = Diagnostics()
    cbod.diagnostics = cbod_diagnostics
    dox.diagnostics = dox_diagnostics

    current_time = start
    while current_time < end:
        # CBOD must run before DOX so cbod_oxidation_rate is populated
        # for DOX to consume in the same substep.
        cbod.run(current_time, in_memory_registry)
        dox.run(current_time, in_memory_registry)
        current_time += time_step

    cbod_final = in_memory_registry.get("cbod")
    dox_final = in_memory_registry.get("oxygen_dissolved")

    delta_cbod = (cbod_final - cbod_initial).values
    delta_dox = (dox_final - dox_initial).values

    # Check: 1:1 oxidation stoichiometry, cell-wise.
    np.testing.assert_allclose(
        delta_cbod,
        delta_dox,
        rtol=1e-12,
        atol=1e-15,
        err_msg=(
            "Closed-system CBOD+DOX 1:1 stoichiometry failed. "
            f"delta_cbod={delta_cbod!r}, delta_dox={delta_dox!r}"
        ),
    )

    # Sanity check: oxidation actually happened (otherwise the test
    # passes trivially against identically-zero rates).
    assert (delta_cbod < 0).all(), (
        "CBOD did not oxidize over 100 substeps; test is meaningless. "
        f"delta_cbod={delta_cbod!r}"
    )

    # No clip events fired on either state.
    assert cbod_diagnostics.clip_events == {}, (
        f"CBOD clip events fired: {cbod_diagnostics.clip_events!r}"
    )
    assert dox_diagnostics.clip_events == {}, (
        f"DOX clip events fired: {dox_diagnostics.clip_events!r}"
    )
