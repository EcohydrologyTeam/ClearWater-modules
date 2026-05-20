"""H2-3 tests: cyanotoxin tracer (W2 ALGAE_TOXINS).

* Default-off / bit-identical: n_toxins=0 -> Toxin not wired, no
  toxin state -> the demo trajectory/variable set is unchanged.
* Tier-5 W2 equation-parity (rtol 1e-12): the intracellular /
  extracellular one-substep deltas reproduce the verbatim W2
  source terms (water-quality.f90:1780-1805), mass-balanced:
    d_intra = CTP*CTB*biomass - CTP*CTB*algal_death - CTREL*intra
    d_extra = CTP*CTB*algal_death + CTREL*intra      - CTD*extra
* Tier-1 toxin mass balance: toxin is a non-conserved tracer; with
  decay off, cumulative production == d(intra)+d(extra); with decay
  on the budget closes once cumulative CTD*extra is added.
* Per-toxin coefficients: a length-n_toxins list parameterizes each
  toxin independently (W2 CTP(t)/CTB(t)/CTREL(t)/CTD(t)).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.toxin import Toxin
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

from .conftest import InMemoryRegistry

_T = datetime(2026, 1, 1)
_DT = timedelta(minutes=30)
_DT_D = (30 * 60) / 86400.0


def _ct(rows):
    """(cell, toxin) DataArray from a list of per-cell rows."""
    return xr.DataArray(np.array(rows, dtype=float), dims=("cell", "toxin"))


class _FakeAlgae:
    """Minimal FloatingAlgae stand-in exposing the death-rate cache."""

    def __init__(self, death):
        self.algal_death_rate = death


def _registry(intra, extra, biomass):
    r = InMemoryRegistry()
    r.register("toxin_intra", intra)
    r.register("toxin_extra", extra)
    r.register("algae_floating",
               xr.DataArray(np.array(biomass, dtype=float), dims=("cell",)))
    return r


def test_default_off_no_toxin_state_or_process():
    d0 = build_nsm1_demo()
    assert "Toxin" not in [type(p).__name__ for p in d0.processes]
    assert "toxin_intra" not in d0.registry.keys()
    assert "toxin_extra" not in d0.registry.keys()
    # n_toxins<=0 -> run() is a no-op even if toxin state somehow present.
    t = Toxin(parameters={"n_toxins": 0})
    r = _registry(_ct([[0.0]]), _ct([[0.0]]), [1.0])
    t.run(_T, r)  # must not raise / not write
    np.testing.assert_array_equal(r.get("toxin_intra").values, [[0.0]])


def test_tier5_w2_intra_extra_one_substep_parity():
    # Two toxins with distinct W2 coefficients; two cells.
    ctp = [0.6, 0.4]          # W2 CTP(t)
    ctb = [0.02, 0.05]        # W2 CTB(t)  (== generalized toxin_yield)
    ctrel = [0.10, 0.30]      # W2 CTREL(t) 1/d
    ctd = [0.05, 0.20]        # W2 CTD(t)  1/d
    biomass = [40.0, 25.0]    # ug-Chla/L (collapsed)
    death = xr.DataArray(np.array([0.8, 0.5]), dims=("cell",))  # algal_death_rate
    intra0 = _ct([[0.10, 0.20], [0.05, 0.15]])
    extra0 = _ct([[0.30, 0.40], [0.10, 0.25]])

    t = Toxin(
        parameters={"n_toxins": 2, "toxin_prod_frac": ctp,
                    "toxin_yield": ctb, "toxin_release": ctrel,
                    "toxin_decay": ctd},
        time_step=_DT,
    )
    t.use_floating_algae = True
    t.floating_algae_process = _FakeAlgae(death)
    r = _registry(intra0.copy(), extra0.copy(), biomass)
    t.run(_T, r)

    bm = np.array(biomass)[:, None]
    dr = np.array([0.8, 0.5])[:, None]
    P = np.array(ctp)[None, :]
    B = np.array(ctb)[None, :]
    R = np.array(ctrel)[None, :]
    D = np.array(ctd)[None, :]
    iv, ev = intra0.values, extra0.values
    prod = P * B * bm
    rel = P * B * dr
    d_intra = prod - rel - R * iv
    d_extra = rel + R * iv - D * ev

    np.testing.assert_allclose(
        r.get("toxin_intra").values, iv + d_intra * _DT_D, rtol=1e-12
    )
    np.testing.assert_allclose(
        r.get("toxin_extra").values, ev + d_extra * _DT_D, rtol=1e-12
    )


def test_tier1_toxin_mass_balance_decay_off_and_on():
    # Decay OFF: production (the only external source) == d(intra+extra)
    # over the run (mortality release + CTREL leakage are internal
    # intra<->extra transfers; toxin total only grows by production).
    ctp, ctb, ctrel = [0.5], [0.03], [0.2]
    biomass = [30.0, 50.0]
    death = xr.DataArray(np.array([0.4, 0.7]), dims=("cell",))
    t = Toxin(
        parameters={"n_toxins": 1, "toxin_prod_frac": ctp,
                    "toxin_yield": ctb, "toxin_release": ctrel,
                    "toxin_decay": [0.0]},
        time_step=_DT,
    )
    t.use_floating_algae = True
    t.floating_algae_process = _FakeAlgae(death)
    r = _registry(_ct([[0.0], [0.0]]), _ct([[0.0], [0.0]]), biomass)
    tot0 = float(r.get("toxin_intra").sum() + r.get("toxin_extra").sum())
    cum_prod = 0.0
    tm = _T
    for _ in range(20):
        t.run(tm, r)
        cum_prod += float(
            np.sum(np.asarray(t.toxin_production_rate))
        ) * _DT_D
        tm += _DT
    tot1 = float(r.get("toxin_intra").sum() + r.get("toxin_extra").sum())
    np.testing.assert_allclose(tot1 - tot0, cum_prod, rtol=1e-9)

    # Decay ON: the budget closes once cumulative CTD*extra is added.
    t2 = Toxin(
        parameters={"n_toxins": 1, "toxin_prod_frac": ctp,
                    "toxin_yield": ctb, "toxin_release": ctrel,
                    "toxin_decay": [0.15]},
        time_step=_DT,
    )
    t2.use_floating_algae = True
    t2.floating_algae_process = _FakeAlgae(death)
    r2 = _registry(_ct([[0.0], [0.0]]), _ct([[0.0], [0.0]]), biomass)
    cp = cdk = 0.0
    tm = _T
    for _ in range(20):
        t2.run(tm, r2)
        cp += float(np.sum(np.asarray(t2.toxin_production_rate))) * _DT_D
        cdk += float(np.sum(np.asarray(t2.toxin_decay_rate))) * _DT_D
        tm += _DT
    tot2 = float(r2.get("toxin_intra").sum() + r2.get("toxin_extra").sum())
    # production = d(intra+extra) + cumulative decay sink.
    np.testing.assert_allclose(cp, (tot2 - 0.0) + cdk, rtol=1e-9)


def test_demo_n_toxins_coupled_stable_and_active():
    demo = build_nsm1_demo(n_toxins=2)
    assert "Toxin" in [type(p).__name__ for p in demo.processes]
    # Give the toxins nonzero W2 coefficients via the process handle.
    tox = next(p for p in demo.processes if type(p).__name__ == "Toxin")
    tox.toxin_prod_frac = 0.5
    tox.toxin_yield = 0.02
    tox.toxin_release = 0.1
    tox.toxin_decay = 0.05
    demo.run(_T, n_steps=40)
    for name in demo.registry.keys():
        assert np.isfinite(demo.registry.get(name).values).all(), (
            f"{name!r} non-finite with n_toxins=2"
        )
    # Toxin was produced (algae present -> intra/extra > 0 somewhere).
    assert float(demo.registry.get("toxin_extra").sum()) > 0.0
