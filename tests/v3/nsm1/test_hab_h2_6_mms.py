"""H2-6 MMS / transient-solver order verification on the Toxin
intracellular kinetics (the S4-5 MMS Pathogen precedent, the HAB
analogue).

Picks a HAB kinetic with a closed-form analytical solution that the
prior H2 phases did NOT exercise as a convergence-order test:

The Toxin intracellular substep (W2 ALGAE_TOXINS,
`water-quality.f90:1780-1805`) at FIXED biomass `B` and algal death
rate `D` reduces to a linear ODE:

    d(intra)/dt = CTP*CTB*B - CTP*CTB*D - CTREL*intra
                = S - k_rel * intra,        S = CTP*CTB*(B - D)

with closed-form solution

    intra(t) = intra_inf + (intra0 - intra_inf) * exp(-k_rel * t),
    intra_inf = S / k_rel.

Forward Euler is globally **first-order** in dt, so the error at a
fixed horizon T must satisfy `e(dt) ~ C * dt` and the observed order
`p = log2(e_i / e_{i+1})` must converge to 1 under refinement. The
test exercises the actual v3 Toxin process (the integrator itself is
the unit under test), the Pathogen MMS precedent.
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.toxin import Toxin
from clearwater_modules_v3.examples.nsm1_demo_setup import _DemoModel
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_T0 = datetime(2026, 1, 1)
_HORIZON = timedelta(days=1.0)

# MMS parameters: keep CTP*CTB*(B-D) > 0 so intra grows from 0 toward
# the analytical asymptote (no clipping over the horizon).
_CTP, _CTB = 0.10, 0.05
_BIOMASS, _DEATH = 20.0, 2.0
_K_REL = 2.0
_INTRA0 = 0.0
_S = _CTP * _CTB * (_BIOMASS - _DEATH)         # 0.09 ug-toxin/L/d
_INTRA_INF = _S / _K_REL                       # 0.045 ug-toxin/L


def _registry() -> InMemoryRegistry:
    r = InMemoryRegistry()
    r.register("algae_floating", xr.DataArray(
        np.array([_BIOMASS]), dims="cell"
    ))
    r.register("water_temperature", xr.DataArray(
        np.array([20.0]), dims="cell"
    ))
    # Toxin state: dims (cell, toxin), shape (1, 1).
    r.register("toxin_intra", xr.DataArray(
        np.array([[_INTRA0]], dtype=float), dims=("cell", "toxin")
    ))
    r.register("toxin_extra", xr.DataArray(
        np.array([[0.0]], dtype=float), dims=("cell", "toxin")
    ))
    return r


def _run_to_horizon(dt: timedelta) -> tuple[float, float]:
    """Integrate the Toxin process over [_T0, _T0+T] at fixed biomass
    and death (the manufactured-source linear ODE); return
    ``(intra_num(T), intra_exact(T))``."""
    n_steps = round(_HORIZON / dt)
    assert abs(n_steps * dt - _HORIZON) < timedelta(seconds=1), (
        "dt must divide the horizon exactly"
    )
    r = _registry()
    fa = FloatingAlgae(parameters={}, nal=1, time_step=dt)
    tx = Toxin(
        parameters={
            "n_toxins": 1,
            "toxin_prod_frac": _CTP, "toxin_yield": _CTB,
            "toxin_release": _K_REL, "toxin_decay": 0.0,
        },
        time_step=dt,
    )
    model = _DemoModel([fa, tx])
    diag = Diagnostics()
    model.diagnostics = diag
    for p in (fa, tx):
        p.diagnostics = diag
        p.init_process(model, r)
    # Override the FloatingAlgae death cache to the manufactured fixed
    # value; FloatingAlgae itself is NOT run (only Toxin is) so this
    # value persists across substeps -- the linear-ODE setup.
    fa.algal_death_rate = _DEATH

    t = _T0
    for _ in range(n_steps):
        tx.run(t, r)
        t += dt

    intra_num = float(r.get("toxin_intra").values[0, 0])
    t_days = _HORIZON.total_seconds() / 86400.0
    intra_exact = (
        _INTRA_INF + (_INTRA0 - _INTRA_INF) * math.exp(-_K_REL * t_days)
    )
    return intra_num, intra_exact


def test_forward_euler_is_first_order_on_toxin_intra():
    """Halve dt across 40 -> 20 -> 10 -> 5 -> 2.5 min and assert the
    observed convergence order is ~1 (Forward Euler)."""
    dts = [
        timedelta(minutes=40),
        timedelta(minutes=20),
        timedelta(minutes=10),
        timedelta(minutes=5),
        timedelta(minutes=2.5),
    ]
    errs = []
    for dt in dts:
        num, exact = _run_to_horizon(dt)
        errs.append(abs(num - exact))

    # Error must strictly shrink under refinement (genuine convergence,
    # not roundoff-limited at these step sizes / horizon).
    for a, b in zip(errs, errs[1:]):
        assert b < a, f"error did not decrease under refinement: {errs}"

    orders = [math.log2(a / b) for a, b in zip(errs, errs[1:])]
    for p in orders:
        assert 0.85 < p < 1.15, (
            f"FE convergence order off first-order: orders={orders}, "
            f"errors={errs}"
        )
    # Finest pair tightly first-order (asymptotic regime).
    assert abs(orders[-1] - 1.0) < 0.06, (
        f"finest-grid order not ~1: {orders[-1]!r} (orders={orders})"
    )


def test_toxin_intra_exact_solution_anchor():
    """Sanity anchor: at a small dt the numeric solution matches the
    closed-form analytical (manufactured) intra(T) to a few
    significant figures."""
    num, exact = _run_to_horizon(timedelta(minutes=2.5))
    assert 0.0 < exact < _INTRA_INF, (
        "manufactured intra must rise from 0 toward intra_inf"
    )
    np.testing.assert_allclose(num, exact, rtol=2e-3)
