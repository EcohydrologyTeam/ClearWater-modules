"""Tier 1 closed-system conservation test for the Step-4 multi-pool
organic-carbon path of the v3 NSM1 ``Carbon`` Process
(``multipool_om=true`` -> ``Carbon._run_multipool``).

Unlike the lumped ``test_carbon_tier1.py`` (which zeroes every kinetic
rate and asserts the pools are *unchanged*), this test leaves hydrolysis
and mineralization **active** and asserts that the internal C
redistribution closes exactly:

    RPOC --rpoc_hyd--> RDOC      (D2: refractory particulate -> refractory
                                  dissolved, CE-QUAL-W2-consistent)
    LPOC --lpoc_hyd--> LDOC
    RDOC --rdoc_min--> DIC       (DO-Monod, mg-C/L/d, NO /12000 -- D4)
    LDOC --ldoc_min--> DIC

Every flux is a sink in one pool and an equal source in another, so
total carbon ``RPOC + LPOC + RDOC + LDOC + DIC`` is invariant to
floating-point roundoff while the individual pools demonstrably move
(RPOC/LPOC down, DIC up). External pathways are disabled:

* settling off          (``vsr = vsl = 0``)
* CO2 reaeration off    (``kah_20_user = kaw_20_user = 0`` + user menu)
* sediment release off  (``use_SedFlux = False``)
* no FloatingAlgae / BenthicAlgae / POM / DOX / CBOD / Nitrogen Process
  wired up, so algal/benthic-death fan-out, POM->LDOC, LDOC
  denitrification and CBOD->DIC all drop to zero.

DOX is read from the registry (``oxygen_dissolved`` is in the 5-cell
fixture at 8-10 mg/L), so the DO-Monod ``f_oxmc`` is > 0 and
mineralization is genuinely exercised -- this is a closure test of the
active kinetics, not a no-op test.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


def _da(values: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def test_tier1_multipool_carbon_closure_active_kinetics(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    start, end, time_step = closed_system_time_window

    # Register the four Step-4 carbon pools (not in the lumped fixture).
    # ``dic``, ``water_temperature``, ``depth`` come from the fixture.
    in_memory_registry.register("RPOC", _da([1.0, 1.2, 1.4, 1.6, 1.8]))
    in_memory_registry.register("LPOC", _da([0.8, 0.9, 1.0, 1.1, 1.2]))
    in_memory_registry.register("RDOC", _da([0.5, 0.6, 0.7, 0.8, 0.9]))
    in_memory_registry.register("LDOC", _da([1.5, 1.6, 1.7, 1.8, 1.9]))

    rpoc_0 = in_memory_registry.get("RPOC").copy()
    lpoc_0 = in_memory_registry.get("LPOC").copy()
    rdoc_0 = in_memory_registry.get("RDOC").copy()
    ldoc_0 = in_memory_registry.get("LDOC").copy()
    dic_0 = in_memory_registry.get("dic").copy()
    total_c_0 = (
        rpoc_0.sum() + lpoc_0.sum() + rdoc_0.sum()
        + ldoc_0.sum() + dic_0.sum()
    )

    carbon_process = Carbon(
        parameters={
            "multipool_om": True,
            # Particulate OM settling disabled.
            "vsr": 0.0,
            "vsl": 0.0,
            # CO2 atmospheric reaeration disabled (zero rates + the
            # user-defined menu options so ka_tc == 0).
            "kah_20_user": 0.0,
            "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            # Sediment release disabled.
            "JDIC": 0.0,
            "use_SedFlux": False,
            # Algal / POM coupling off.
            "use_Algae": False,
            "use_Balgae": False,
            "use_POM": False,
        },
        time_step=time_step,
    )
    # No Model wired up: force every optional coupling off so the
    # mortality helpers return zeros and the cross-process reads are 0.
    carbon_process.use_floating_algae = False
    carbon_process.use_benthic_algae = False
    carbon_process.use_pom = False
    carbon_process.use_dox = False
    carbon_process.use_cbod = False
    carbon_process.use_nitrogen = False
    carbon_process.nitrogen_process = None

    diagnostics = Diagnostics()
    carbon_process.diagnostics = diagnostics

    current_time = start
    while current_time < end:
        carbon_process.run(current_time, in_memory_registry)
        current_time += time_step

    rpoc_f = in_memory_registry.get("RPOC")
    lpoc_f = in_memory_registry.get("LPOC")
    rdoc_f = in_memory_registry.get("RDOC")
    ldoc_f = in_memory_registry.get("LDOC")
    dic_f = in_memory_registry.get("dic")

    # --- Closure: total C invariant to roundoff ---
    total_c_f = (
        rpoc_f.sum() + lpoc_f.sum() + rdoc_f.sum()
        + ldoc_f.sum() + dic_f.sum()
    )
    np.testing.assert_allclose(
        float(total_c_f),
        float(total_c_0),
        rtol=1e-12,
        err_msg=(
            "Multi-pool closed-system total-C closure failed. "
            f"initial={float(total_c_0)!r}, final={float(total_c_f)!r}, "
            f"drift={float(total_c_f - total_c_0)!r}"
        ),
    )

    # --- Kinetics are genuinely active (guard against a no-op pass) ---
    # Hydrolysis drains the particulate pools; mineralization fills DIC.
    assert np.all(rpoc_f.values < rpoc_0.values), (
        f"RPOC did not hydrolyze: {rpoc_0.values!r} -> {rpoc_f.values!r}"
    )
    assert np.all(lpoc_f.values < lpoc_0.values), (
        f"LPOC did not hydrolyze: {lpoc_0.values!r} -> {lpoc_f.values!r}"
    )
    assert np.all(dic_f.values > dic_0.values), (
        f"DIC did not gain from mineralization: "
        f"{dic_0.values!r} -> {dic_f.values!r}"
    )

    # --- No clipping under physically reasonable closed-system ICs ---
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under multi-pool Tier 1 conditions: "
        f"{diagnostics.clip_events!r}; log={diagnostics.clip_log!r}."
    )


def test_multipool_guard_off_uses_lumped_path(
    in_memory_registry: InMemoryRegistry,
    closed_system_time_window: tuple[datetime, datetime, timedelta],
) -> None:
    """Sanity: with ``multipool_om`` absent/false, ``run`` takes the
    legacy lumped path and never touches RPOC/LPOC/RDOC/LDOC. This is
    the structural basis of the bit-identical 6c10f36 gate.
    """
    start, _end, time_step = closed_system_time_window
    in_memory_registry.register("RPOC", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("LPOC", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("RDOC", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    in_memory_registry.register("LDOC", _da([1.0, 1.0, 1.0, 1.0, 1.0]))
    rpoc_0 = in_memory_registry.get("RPOC").copy()

    carbon_process = Carbon(time_step=time_step)  # multipool_om defaults False
    carbon_process.use_floating_algae = False
    carbon_process.use_benthic_algae = False
    carbon_process.use_pom = False
    carbon_process.use_dox = False
    carbon_process.diagnostics = Diagnostics()

    carbon_process.run(start, in_memory_registry)

    # Lumped path advanced poc/doc/dic; the Step-4 pools are untouched.
    np.testing.assert_array_equal(
        in_memory_registry.get("RPOC").values, rpoc_0.values
    )
