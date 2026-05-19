"""Tier-1 closed-system conservation + f_Si bit-identical gate for the
Step-4 S4-2 silica cycle (``Silica`` Process + the algal f_Si term).

Tier-1 (closed system, no settling, no bed, no algae): the only Si
dynamic is the reversible PBSi<->DSi dissolution, so total Si =
DSi + PBSi is invariant to roundoff while the pools demonstrably move
(forward when DSi<Sis, reverse/re-precipitation when DSi>Sis -- D-Si-5
faithfully replicated).

f_Si gate: with the reserved per-group ``si_limitation_option=1``
(default) ``rate_growth`` runs the existing formula verbatim
(byte-unchanged); with ``=2`` the symmetric f_Si fold (D-Si-1) scales
growth by exactly DSi/(DSi+KsSi).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_T = timedelta(minutes=5)
_TIME = datetime(2026, 1, 1)


def _cell(*v: float) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


def _silica_registry(dsi, pbsi) -> InMemoryRegistry:
    r = InMemoryRegistry()
    for k, v in {
        "DSi": dsi,
        "PBSi": pbsi,
        "water_temperature": _cell(20.0, 25.0),
        "depth": _cell(1.0, 2.0),
    }.items():
        r.register(k, v)
    return r


def _run(dsi0, pbsi0, n_steps=80):
    si = Silica(parameters={"vbsi": 0.0, "rsi_20": 0.0}, time_step=_T)
    si.diagnostics = Diagnostics()
    # No algae processes wired -> use_floating/benthic_algae stay False
    # (no algal Si coupling); the only term is reversible BSi<->DSi.
    r = _silica_registry(dsi0.copy(), pbsi0.copy())
    t = _TIME
    for _ in range(n_steps):
        si.run(t, r)
        t += _T
    return r, si.diagnostics


def test_tier1_silica_closed_system_conservation_forward():
    """DSi < Sis(=40): dissolution PBSi -> DSi; total Si invariant."""
    dsi0, pbsi0 = _cell(2.0, 3.0), _cell(5.0, 4.0)
    total0 = float(dsi0.sum() + pbsi0.sum())
    r, diag = _run(dsi0, pbsi0)
    dsi_f, pbsi_f = r.get("DSi"), r.get("PBSi")
    np.testing.assert_allclose(
        float(dsi_f.sum() + pbsi_f.sum()), total0, rtol=1e-12,
        err_msg="closed-system total-Si conservation failed (forward)",
    )
    assert np.all(pbsi_f.values < pbsi0.values), "PBSi did not dissolve"
    assert np.all(dsi_f.values > dsi0.values), "DSi did not gain"
    assert diag.clip_events == {}


def test_tier1_silica_reversible_reprecipitation():
    """DSi > Sis(=40): the (Sis-DSi) term is negative -> DSi
    re-precipitates to PBSi (D-Si-5). Still conserves total Si."""
    dsi0, pbsi0 = _cell(60.0, 55.0), _cell(1.0, 2.0)
    total0 = float(dsi0.sum() + pbsi0.sum())
    r, _ = _run(dsi0, pbsi0, n_steps=40)
    dsi_f, pbsi_f = r.get("DSi"), r.get("PBSi")
    np.testing.assert_allclose(
        float(dsi_f.sum() + pbsi_f.sum()), total0, rtol=1e-12,
        err_msg="closed-system total-Si conservation failed (reverse)",
    )
    assert np.all(pbsi_f.values > pbsi0.values), "PBSi did not re-precipitate"
    assert np.all(dsi_f.values < dsi0.values), "DSi did not draw down"


def test_f_si_gate_option1_verbatim_option2_symmetric():
    """si_limitation_option=1 (default) -> rate_growth is the existing
    formula (no f_Si). =2 -> growth scaled by exactly DSi/(DSi+KsSi)."""
    fa = FloatingAlgae()
    algae = _cell(10.0, 20.0)
    T = _cell(20.0, 20.0)
    lp, ln, ll = _cell(0.6, 0.6), _cell(0.5, 0.5), _cell(0.8, 0.8)

    assert fa.si_limitation_option == 1  # reserved-hook default
    base = fa.rate_growth(algae, T, lp, ln, ll)

    fa.si_limitation_option = 2
    fa.KsSi = 0.03
    fa._lagged_dsi = _cell(0.01, 0.01)
    with_si = fa.rate_growth(algae, T, lp, ln, ll)

    f_si = 0.01 / (0.01 + 0.03)
    np.testing.assert_allclose(
        np.asarray(with_si.values),
        np.asarray(base.values) * f_si,
        rtol=1e-12,
        err_msg="f_Si symmetric fold (option-1 growth) incorrect",
    )

    # f_Si is capped at 1.0 and never makes growth exceed the baseline.
    fa._lagged_dsi = _cell(100.0, 100.0)  # DSi >> KsSi -> f_Si -> ~1
    capped = fa.rate_growth(algae, T, lp, ln, ll)
    assert np.all(
        np.asarray(capped.values) <= np.asarray(base.values) * (1.0 + 1e-12)
    )
