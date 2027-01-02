"""Closed-system conservation tests for v3 N2.

N2 keeps its initial value in every cell (rtol=1e-12), and
``diagnostics.clip_events`` stays empty, when both terms are off:

* Gas exchange: ``kah_20_user=0`` and ``kaw_20_user=0`` with the options that
  use them (``hydraulic_reaeration_option=1``, ``wind_reaeration_option=1``),
  so ``ka_tc == 0``.
* Denitrification: no Nitrogen process is connected
  (``self.use_nitrogen == False``).

Total dissolved gas is a ratio computed from the state, not a conserved mass,
so the conservation test does not check it.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


def test_n2_conservation_closed_system_loss_disabled(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """Closed-system N2 conservation when atmospheric exchange and
    denitrification source are both disabled. N2 should be invariant.

    Setup:
    * 5-cell mesh; ``initial_state_5cell`` initial conditions
      (``n2`` initialized to ``[10.0, 10.5, 11.0, 11.5, 12.0]`` mg-N/L).
    * ``kah_20_user=0``, ``kaw_20_user=0`` AND
      ``hydraulic_reaeration_option=1``, ``wind_reaeration_option=1``
      together force the reaeration menu to pick zero ->
      ``ka_tc == 0`` -> atmospheric exchange flux == 0.
    * No Nitrogen process is registered with the model, so
      ``self.use_nitrogen`` is False after ``__init__`` and the
      denitrification source is identically zero.

    Expected:
    * ``n2_final == n2_initial`` per cell (rtol=1e-12).
    * ``diagnostics.clip_events == {}``.
    """
    start, end, time_step = closed_system_time_window

    n2 = N2(
        parameters={
            # Disable atmospheric exchange: zero user-defined rates AND
            # select the user-defined menu options so ka_tc == 0.
            "kah_20_user": 0.0,
            "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            # Standard sea-level pressure (the v3 default).
            "pressure_mb": 1013.25,
        },
        time_step=time_step,
    )
    # Make the test own the diagnostics reference (replaces the
    # locally-instantiated one in __init__).
    diagnostics = Diagnostics()
    n2.diagnostics = diagnostics

    # No Nitrogen process is connected; verify
    # that ``self.use_nitrogen`` defaults to False so the denit source
    # is identically zero in ``run``.
    assert n2.use_nitrogen is False
    assert n2.nitrogen_process is None

    # Snapshot the initial N2 state for the per-cell equality check.
    n2_initial = in_memory_registry.get_at_time("n2", start).copy()

    # Run 100 substeps. ``N2.run`` mutates the registry in place.
    current_time = start
    while current_time < end:
        n2.run(current_time, in_memory_registry)
        current_time += time_step

    # Check 1: N2 state per-cell invariance under
    # zeroed-flux closed-system conditions.
    n2_final = in_memory_registry.get_at_time("n2", end)
    np.testing.assert_allclose(
        n2_final.values,
        n2_initial.values,
        rtol=1e-12,
        err_msg=(
            "Closed-system N2 invariance failed under "
            "kah_20_user=kaw_20_user=0 and no Nitrogen denit source. "
            f"initial={n2_initial.values!r}, "
            f"final={n2_final.values!r}, "
            f"absolute drift={(n2_final.values - n2_initial.values)!r}"
        ),
    )

    # Check 2: no clipping under closed-system conditions.
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under closed-system N2 "
        f"conditions: {diagnostics.clip_events!r}. The clip log is "
        f"{diagnostics.clip_log!r}."
    )


# ---------------------------------------------------------------------------
# N2 instantiation smoke tests
# ---------------------------------------------------------------------------


def test_n2_instantiates_with_defaults() -> None:
    """``N2()`` needs no arguments. Its defaults come from
    global_parameters, dox and global_vars, because ``parameters.n2`` has
    none of its own.
    """
    n2 = N2()
    # Pulled from global_parameters
    assert n2.pressure_mb == 1013.25
    # Pulled from dox (reaeration menu defaults)
    assert n2.kah_20_user == 0.0
    assert n2.kaw_20_user == 0.0
    assert n2.kah_theta == 1.024
    assert n2.kaw_theta == 1.024
    # Option 10 computes reaeration from velocity and depth (Covar 1976). See
    # parameter_defaults_corrections.md Section 1.6.
    assert n2.hydraulic_reaeration_option == 10
    assert n2.wind_reaeration_option == 1
    # Pulled from global_vars (toy hydraulic forcings)
    assert n2.velocity == 1.0
    assert n2.flow == 2.0
    # Coupling defaults to disconnected
    assert n2.use_nitrogen is False
    assert n2.nitrogen_process is None
    # Step-scoped caches start zeroed.
    assert n2.n2_sat == 0.0
    assert n2.n2_atm_exchange_rate == 0.0
    assert n2.tdg == 0.0


def test_n2_accepts_parameter_override() -> None:
    """``N2(parameters={...})`` overrides composed defaults and warns on
    unknown keys (no exception raised)."""
    n2 = N2(
        parameters={
            "kah_20_user": 0.5,
            "pressure_mb": 1000.0,
        },
    )
    assert n2.kah_20_user == 0.5
    assert n2.pressure_mb == 1000.0
    # Composed defaults
    assert n2.kaw_20_user == 0.0
    assert n2.kah_theta == 1.024


def test_n2_run_computes_tdg_diagnostic(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """``run`` computes the TDG diagnostic and exposes it on ``self.tdg``.

    Under closed-system zero-exchange settings the N2 state is invariant
    and TDG = N2 / N2sat is a finite, positive ratio.
    """
    start, _end, time_step = closed_system_time_window

    n2 = N2(
        parameters={
            "kah_20_user": 0.0,
            "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
        },
        time_step=time_step,
    )
    n2.run(start, in_memory_registry)
    # TDG is an attribute of the process.
    assert hasattr(n2, "tdg")
    assert isinstance(n2.tdg, xr.DataArray)
    assert np.all(np.isfinite(n2.tdg.values))
    # N2sat at 20 deg C and 1013.25 mb is ~14-16 mg-N/L; with N2 around
    # 10-12 mg-N/L total dissolved gas is between 50 and 110 percent.
    assert np.all(n2.tdg.values > 50.0)
    assert np.all(n2.tdg.values < 110.0)
    # n2_sat cached too
    assert hasattr(n2, "n2_sat")
    assert np.all(np.isfinite(n2.n2_sat.values))


def test_n2_with_nitrogen_zeroed_kinetics(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """Closed-system N2 invariance with Nitrogen connected but kinetics zeroed.

    Verifies that when Nitrogen is connected to N2
    (so N2 reads ``nitrogen_process.denitrification_flux_rate``) but
    every Nitrogen kinetic-rate constant is zero, the cached
    denitrification flux is identically zero and N2 remains invariant.

    In a Model the processes rely on this: the
    denitrification source is the *step-scoped* flux (mg-N/L/d),
    not the kinetic-rate constant (1/d). With zeroed rate constants,
    the flux is zero too, and N2 conservation must hold to floating-
    point roundoff.

    Setup:
    * 5-cell mesh, ``initial_state_5cell`` initial conditions.
    * Atmospheric exchange disabled (zeroed user reaeration menu).
    * Nitrogen instance with all kinetic-rate constants set to 0.0.
    * Manually wire ``n2.use_nitrogen = True`` and
      ``n2.nitrogen_process = nitrogen`` (no Model harness).
    * Run order per substep: Nitrogen.run -> N2.run.

    Expected:
    * ``n2_final == n2_initial`` per cell (rtol=1e-12).
    * ``nitrogen.denitrification_flux_rate`` is zero everywhere after
      ``run`` (sanity check on the stored attribute).
    * N2 ``diagnostics.clip_events == {}``.
    """
    start, end, time_step = closed_system_time_window

    # Build a Nitrogen with all kinetic-rate constants zeroed so the
    # cached fluxes are identically zero.
    nitrogen = Nitrogen(
        parameters={
            "vson_20": 0.0,
            "rnh4_20": 0.0,
            "vno3_20": 0.0,
            "knit_20": 0.0,
            "kdnit_20": 0.0,
            "kon_20": 0.0,
        },
        time_step=time_step,
        nitrification_rate=0.0,
        denitrification_rate=0.0,
        sediment_ammonium_release_rate=0.0,
        sediment_denitrification_rate=0.0,
    )
    # ``init_process`` would set these; for the harness we pin them.
    nitrogen.use_nitrate = True
    nitrogen.use_ammonium = True
    nitrogen.use_floating_algae = False
    nitrogen.use_benthic_algae = False

    n2 = N2(
        parameters={
            "kah_20_user": 0.0,
            "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            "pressure_mb": 1013.25,
        },
        time_step=time_step,
    )
    diagnostics = Diagnostics()
    n2.diagnostics = diagnostics

    # Manually wire Nitrogen onto N2 (what ``init_process`` would do
    # under a v3 Model).
    n2.use_nitrogen = True
    n2.nitrogen_process = nitrogen
    assert n2.use_nitrogen is True
    assert n2.nitrogen_process is nitrogen

    # Snapshot the initial N2 state.
    n2_initial = in_memory_registry.get_at_time("n2", start).copy()

    current_time = start
    while current_time < end:
        nitrogen.run(current_time, in_memory_registry)
        # Sanity-check the stored flux: with zeroed kinetic-rate
        # constants, the denitrification flux must be zero everywhere.
        denit_flux = nitrogen.denitrification_flux_rate
        if hasattr(denit_flux, "values"):
            np.testing.assert_allclose(
                denit_flux.values,
                np.zeros_like(denit_flux.values),
                atol=0.0,
            )
        else:
            assert denit_flux == 0.0
        n2.run(current_time, in_memory_registry)
        current_time += time_step

    # Check: N2 invariant under zero-flux closed system.
    n2_final = in_memory_registry.get_at_time("n2", end)
    np.testing.assert_allclose(
        n2_final.values,
        n2_initial.values,
        rtol=1e-12,
        err_msg=(
            "Closed-system N2 invariance failed with Nitrogen connected and "
            "zeroed kinetics. "
            f"initial={n2_initial.values!r}, "
            f"final={n2_final.values!r}, "
            f"absolute drift={(n2_final.values - n2_initial.values)!r}"
        ),
    )

    # No clipping under closed-system conditions.
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under closed-system N2-with-Nitrogen "
        f"conditions: {diagnostics.clip_events!r}. The clip log is "
        f"{diagnostics.clip_log!r}."
    )
