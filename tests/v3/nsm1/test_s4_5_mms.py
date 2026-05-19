"""S4-5 MMS / transient-solver order verification (D-INT-4).

Closes the gold-standard "manufactured-solution test for the transient
solver" item for the NSM2 set. v3 advances every state with the same
explicit Forward-Euler update the NSM2 processes share
(``state_new = state + rate * dt_days``; e.g. ``pathogen.py:257``).

Representative process: ``Pathogen``. Its governing ODE is

    dPX/dt = -kdx_tc*PX - light_death - (vx/depth)*PX

With the light-inactivation efficiency ``apx = 0`` and settling
``vx = 0`` (and fixed temperature so ``kdx_tc`` is constant), it
reduces to the linear decay

    dPX/dt = -kdx_tc * PX     =>     PX*(t) = PX0 * exp(-kdx_tc * t)

i.e. a manufactured/exact solution with a zero source and the decay
operator. Forward Euler is globally **first-order** in dt, so the error
at a fixed horizon T must satisfy ``e(dt) ~ C*dt`` and the observed
order ``p = log2( e(dt) / e(dt/2) )`` must converge to 1 under
refinement. This exercises the actual v3 Process + integrator (not a
re-implemented stepper).
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.pathogen import Pathogen
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_T0 = datetime(2026, 1, 1)
_PX0 = 1.0e3            # MPN/100mL, well above 0 so no clipping over T
_HORIZON = timedelta(days=1.0)
_TEMP_C = 20.0          # fixed -> kdx_tc constant -> exact exponential


def _da(v: float) -> xr.DataArray:
    return xr.DataArray(np.array([v], dtype=float), dims="cell")


def _registry() -> InMemoryRegistry:
    r = InMemoryRegistry()
    r.register("pathogen", _da(_PX0))
    r.register("water_temperature", _da(_TEMP_C))
    r.register("depth", _da(2.0))
    r.register("solar_radiation", _da(0.0))   # no light-induced death
    return r


def _pathogen(dt: timedelta) -> Pathogen:
    # apx = 0 -> light death term is identically zero (even if q_solar
    # were nonzero); vx = 0 -> settling off. Pure first-order decay.
    p = Pathogen(parameters={"apx": 0.0, "vx": 0.0}, time_step=dt)
    p.diagnostics = Diagnostics()
    return p


def _run_to_horizon(dt: timedelta) -> tuple[float, float]:
    """Integrate Pathogen with the real v3 FE step over [_T0, _T0+T];
    return (numeric PX(T), analytic PX(T))."""
    n_steps = round(_HORIZON / dt)
    assert abs(n_steps * dt - _HORIZON) < timedelta(seconds=1), (
        "dt must divide the horizon exactly"
    )
    p = _pathogen(dt)
    reg = _registry()
    t = _T0
    for _ in range(n_steps):
        p.run(t, reg)
        t += dt
    px_num = float(reg.get("pathogen").values[0])

    kdx_tc = float(
        arrhenius_correction(_TEMP_C, p.kdx_20, p.kdx_theta)
    )
    t_days = _HORIZON.total_seconds() / 86400.0
    px_exact = _PX0 * math.exp(-kdx_tc * t_days)
    return px_num, px_exact


def test_forward_euler_is_first_order_on_pathogen_decay():
    # Halve dt four times: 40 -> 20 -> 10 -> 5 -> 2.5 min.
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

    # Observed order p_i = log2(e_i / e_{i+1}) -> 1 for Forward Euler.
    orders = [math.log2(a / b) for a, b in zip(errs, errs[1:])]
    for p in orders:
        assert 0.85 < p < 1.15, (
            f"FE convergence order off first-order: orders={orders}, "
            f"errors={errs}"
        )
    # The finest pair must be tightly first-order (asymptotic regime).
    assert abs(orders[-1] - 1.0) < 0.06, (
        f"finest-grid order not ~1: {orders[-1]!r} (orders={orders})"
    )


def test_pathogen_decay_exact_solution_anchor():
    """Sanity anchor: at a small dt the numeric solution matches the
    closed-form exponential to a few significant figures (the
    manufactured solution is genuinely exact, not approximate)."""
    num, exact = _run_to_horizon(timedelta(minutes=2.5))
    assert exact < _PX0, "decay must reduce PX (kdx_tc > 0)"
    np.testing.assert_allclose(num, exact, rtol=2e-3)
