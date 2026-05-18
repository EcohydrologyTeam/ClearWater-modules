"""Tier 1 closed-system conservation test for the Step-4 multi-pool
organic-nitrogen path of the v3 NSM1 ``Nitrogen`` Process
(``multipool_om=true`` -> ``Nitrogen._run_multipool``).

Active-kinetics closure (not a zeroed no-op): hydrolysis,
mineralization, and nitrification are all left ON; the test asserts
that total nitrogen ``NH4 + NO3 + RPON + LPON + DON`` is invariant to
roundoff because every active flux is N-conserving within the pool set:

    RPON --rpon_hyd--> DON
    LPON --lpon_hyd--> DON
    DON  --don_min---> NH4   (ammonification analogue; replaces the
                              single-pool OrgN->NH4 hydrolysis)
    NH4  --nitrify---> NO3   (NH4 sink == NO3 source: conserves N)

N-removing / external pathways are disabled so the system is closed:

* denitrification off       (``kdnit_20 = 0``; ``vno3_20`` default 0 ->
  no NO3 -> N2 loss)
* sediment NH4 release off   (``rnh4_20`` default 0)
* particulate settling off   (``vsr = vsl = 0``)
* no FloatingAlgae / BenthicAlgae wired up, so algal/benthic uptake,
  respiration, and N-death fan-out all drop to zero.

Nitrification stays ON (``knit_20`` default 0.1) so the NH4<->NO3
coupling is genuinely exercised, and DOX is read from the registry
(``oxygen_dissolved`` = 8-10 mg/L in the 5-cell fixture) so the DO-Monod
``f_oxmn`` > 0 and DON mineralization is real. This is a closure test of
the active multi-pool kinetics.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


def _da(values: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def test_tier1_multipool_nitrogen_closure_active_kinetics(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    start, end, time_step = closed_system_time_window

    in_memory_registry.register("RPON", _da([0.20, 0.24, 0.28, 0.32, 0.36]))
    in_memory_registry.register("LPON", _da([0.15, 0.17, 0.19, 0.21, 0.23]))
    in_memory_registry.register("DON", _da([0.10, 0.12, 0.14, 0.16, 0.18]))

    nh4_0 = in_memory_registry.get("ammonium").copy()
    no3_0 = in_memory_registry.get("nitrate").copy()
    rpon_0 = in_memory_registry.get("RPON").copy()
    lpon_0 = in_memory_registry.get("LPON").copy()
    don_0 = in_memory_registry.get("DON").copy()
    total_n_0 = (
        nh4_0.sum() + no3_0.sum() + rpon_0.sum()
        + lpon_0.sum() + don_0.sum()
    )

    nitrogen = Nitrogen(
        parameters={
            "multipool_om": True,
            # Denitrification (NO3 -> N2 loss) disabled; nitrification
            # left at the default 0.1/d so NH4<->NO3 is exercised.
            "kdnit_20": 0.0,
            "kdnit_theta": 1.0,
            # Particulate OM settling disabled.
            "vsr": 0.0,
            "vsl": 0.0,
            # Sediment release explicitly off (defaults already 0).
            "rnh4_20": 0.0,
            "vno3_20": 0.0,
        },
        time_step=time_step,
    )
    nitrogen.use_nitrate = True
    nitrogen.use_ammonium = True
    nitrogen.use_floating_algae = False
    nitrogen.use_benthic_algae = False
    nitrogen.floating_algae_process = None
    nitrogen.benthic_algae_process = None
    diagnostics = Diagnostics()
    nitrogen.diagnostics = diagnostics

    current_time = start
    while current_time < end:
        nitrogen.run(current_time, in_memory_registry)
        current_time += time_step

    nh4_f = in_memory_registry.get("ammonium")
    no3_f = in_memory_registry.get("nitrate")
    rpon_f = in_memory_registry.get("RPON")
    lpon_f = in_memory_registry.get("LPON")
    don_f = in_memory_registry.get("DON")

    # --- Closure: total N invariant to roundoff ---
    total_n_f = (
        nh4_f.sum() + no3_f.sum() + rpon_f.sum()
        + lpon_f.sum() + don_f.sum()
    )
    np.testing.assert_allclose(
        float(total_n_f),
        float(total_n_0),
        rtol=1e-12,
        err_msg=(
            "Multi-pool closed-system total-N closure failed. "
            f"initial={float(total_n_0)!r}, final={float(total_n_f)!r}, "
            f"drift={float(total_n_f - total_n_0)!r}"
        ),
    )

    # --- Kinetics genuinely active (guard against a no-op pass) ---
    assert np.all(rpon_f.values < rpon_0.values), (
        f"RPON did not hydrolyze: {rpon_0.values!r} -> {rpon_f.values!r}"
    )
    assert np.all(lpon_f.values < lpon_0.values), (
        f"LPON did not hydrolyze: {lpon_0.values!r} -> {lpon_f.values!r}"
    )
    # Organic N is mineralized into the inorganic pool (DON->NH4, then
    # NH4->NO3): total inorganic N strictly increases.
    assert float((nh4_f + no3_f).sum()) > float((nh4_0 + no3_0).sum()), (
        "Inorganic N (NH4+NO3) did not gain from organic-N "
        f"mineralization: {float((nh4_0 + no3_0).sum())!r} -> "
        f"{float((nh4_f + no3_f).sum())!r}"
    )

    assert diagnostics.clip_events == {}, (
        f"Clip events fired under multi-pool Tier 1 N conditions: "
        f"{diagnostics.clip_events!r}; log={diagnostics.clip_log!r}."
    )


def test_nitrogen_multipool_guard_off_uses_lumped_path(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """With ``multipool_om`` false, ``run`` takes the legacy lumped
    NH4/NO3/OrgN path and never touches RPON/LPON/DON -- the structural
    basis of the bit-identical 6c10f36 gate.
    """
    start, _end, time_step = closed_system_time_window
    in_memory_registry.register("RPON", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("LPON", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("DON", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    rpon_0 = in_memory_registry.get("RPON").copy()

    nitrogen = Nitrogen(time_step=time_step)  # multipool_om defaults False
    nitrogen.use_nitrate = True
    nitrogen.use_ammonium = True
    nitrogen.use_floating_algae = False
    nitrogen.use_benthic_algae = False
    nitrogen.floating_algae_process = None
    nitrogen.benthic_algae_process = None
    nitrogen.diagnostics = Diagnostics()

    nitrogen.run(start, in_memory_registry)

    np.testing.assert_array_equal(
        in_memory_registry.get("RPON").values, rpon_0.values
    )
