"""Tier 1 closed-system conservation test for the Step-4 multi-pool
organic-phosphorus path of the v3 NSM1 ``Phosphorus`` Process
(``multipool_om=true`` -> ``Phosphorus._run_multipool``).

Active-kinetics closure (not a zeroed no-op): hydrolysis and DO-limited
mineralization are left ON; total phosphorus ``TIP + RPOP + LPOP + DOP``
is invariant to roundoff because every active flux is P-conserving
within the pool set:

    RPOP --rpop_hyd--> DOP
    LPOP --lpop_hyd--> DOP
    DOP  --dop_min---> TIP   (DO-Monod; replaces the single-pool
                              OrgP->TIP hydrolysis)

External / P-removing pathways are disabled so the system is closed:

* particulate OM settling off (``vsr = vsl = 0``)
* TIP settling off            (``kdpo4`` default 0 -> fdp = 1 ->
  ``(1 - fdp) * TIP = 0``)
* sediment P release off       (``rpo4_20`` default 0)
* no FloatingAlgae / BenthicAlgae wired up, so algal/benthic TIP
  uptake/release and P-death fan-out all drop to zero.

DOX is read from the registry (``oxygen_dissolved`` = 8-10 mg/L in the
5-cell fixture) so the DO-Monod ``f_oxmp`` > 0 and DOP mineralization is
genuinely exercised.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


def _da(values: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def test_tier1_multipool_phosphorus_closure_active_kinetics(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    start, end, time_step = closed_system_time_window

    in_memory_registry.register("RPOP", _da([0.05, 0.06, 0.07, 0.08, 0.09]))
    in_memory_registry.register("LPOP", _da([0.04, 0.05, 0.06, 0.07, 0.08]))
    in_memory_registry.register("DOP", _da([0.03, 0.04, 0.05, 0.06, 0.07]))

    tip_0 = in_memory_registry.get("tip").copy()
    rpop_0 = in_memory_registry.get("RPOP").copy()
    lpop_0 = in_memory_registry.get("LPOP").copy()
    dop_0 = in_memory_registry.get("DOP").copy()
    total_p_0 = (
        tip_0.sum() + rpop_0.sum() + lpop_0.sum() + dop_0.sum()
    )

    phosphorus = Phosphorus(
        parameters={
            "multipool_om": True,
            "vsr": 0.0,
            "vsl": 0.0,
            "rpo4_20": 0.0,   # sediment P release off (default 0)
            "kdpo4": 0.0,     # fdp = 1 -> TIP settling = 0 (default 0)
        },
        time_step=time_step,
    )
    # Phosphorus.__init__ already defaults the algae coupling off
    # (use_floating_algae / use_benthic_algae = False, processes None,
    # local Diagnostics). Own the diagnostics reference for the assert.
    diagnostics = Diagnostics()
    phosphorus.diagnostics = diagnostics

    current_time = start
    while current_time < end:
        phosphorus.run(current_time, in_memory_registry)
        current_time += time_step

    tip_f = in_memory_registry.get("tip")
    rpop_f = in_memory_registry.get("RPOP")
    lpop_f = in_memory_registry.get("LPOP")
    dop_f = in_memory_registry.get("DOP")

    # --- Closure: total P invariant to roundoff ---
    total_p_f = (
        tip_f.sum() + rpop_f.sum() + lpop_f.sum() + dop_f.sum()
    )
    np.testing.assert_allclose(
        float(total_p_f),
        float(total_p_0),
        rtol=1e-12,
        err_msg=(
            "Multi-pool closed-system total-P closure failed. "
            f"initial={float(total_p_0)!r}, final={float(total_p_f)!r}, "
            f"drift={float(total_p_f - total_p_0)!r}"
        ),
    )

    # --- Kinetics genuinely active (guard against a no-op pass) ---
    assert np.all(rpop_f.values < rpop_0.values), (
        f"RPOP did not hydrolyze: {rpop_0.values!r} -> {rpop_f.values!r}"
    )
    assert np.all(lpop_f.values < lpop_0.values), (
        f"LPOP did not hydrolyze: {lpop_0.values!r} -> {lpop_f.values!r}"
    )
    assert np.all(tip_f.values > tip_0.values), (
        f"TIP did not gain from DOP mineralization: "
        f"{tip_0.values!r} -> {tip_f.values!r}"
    )

    assert diagnostics.clip_events == {}, (
        f"Clip events fired under multi-pool Tier 1 P conditions: "
        f"{diagnostics.clip_events!r}; log={diagnostics.clip_log!r}."
    )


def test_phosphorus_multipool_guard_off_uses_lumped_path(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """With ``multipool_om`` false, ``run`` takes the legacy lumped
    TIP/OrgP path and never touches RPOP/LPOP/DOP -- the structural
    basis of the bit-identical 6c10f36 gate.
    """
    start, _end, time_step = closed_system_time_window
    in_memory_registry.register("RPOP", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("LPOP", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("DOP", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    rpop_0 = in_memory_registry.get("RPOP").copy()

    phosphorus = Phosphorus(time_step=time_step)  # multipool_om False
    phosphorus.diagnostics = Diagnostics()

    phosphorus.run(start, in_memory_registry)

    np.testing.assert_array_equal(
        in_memory_registry.get("RPOP").values, rpop_0.values
    )
