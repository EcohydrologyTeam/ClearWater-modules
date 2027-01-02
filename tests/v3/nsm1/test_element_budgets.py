"""Closed N, P and C budgets for one cell with all 11 NSM1 processes on.

The change in stored mass must equal the sum of the exchanges with the bed and
the atmosphere, which are added up from the rates the processes compute.
Everything is in mg/L of water, so benthic areal terms carry ``Fb / depth`` and
bed POM carries ``h2 / depth``.

All transfers between states cancel exactly in the equations, so the only
allowed residual is round-off. A 2-day run at a 30-minute step has 96 steps on
totals below 100 mg/L, which leaves round-off below 1e-11 mg/L.

Carbon is counted twice: once for the water column alone, and once with bed POM
included. Bed POM is stored as dry weight and converted to carbon with
``fcom``, so the second total closes only when the algal carbon fractions
``AWc / AWd`` and ``BWc / BWd`` equal ``fcom``.
"""
from __future__ import annotations

import math
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    build_nsm1_demo,
    default_initial_conditions,
)

BUDGET_ATOL = 1.0e-11  # mg/L
YAML_ORDER = (
    "FloatingAlgae", "BenthicAlgae", "Nitrogen", "Phosphorus", "POM", "CBOD",
    "Carbon", "DOX", "N2", "Pathogen", "Alkalinity",
)
BENTHIC_FIRST = ("BenthicAlgae", "FloatingAlgae") + YAML_ORDER[2:]


def _cell(value: float) -> xr.DataArray:
    return xr.DataArray(np.array([value], dtype=float), dims="cell")


def _f(value) -> float:
    return float(np.asarray(value).ravel()[0])


def run_budget(
    parameters: dict | None = None,
    initial: dict | None = None,
    days: float = 2.0,
    step_minutes: int = 30,
    order: tuple[str, ...] | None = None,
    carbon_limit: bool = True,
    light: float | None = None,
) -> dict:
    """Run one cell with a day-night light cycle and return its budget.

    ``residual`` is (storage change) - (net input across the boundary) for
    N, P, C in the water, and C in the water plus bed POM, in mg/L. ``light``
    (W/m2) replaces the day-night cycle.
    """
    ic = default_initial_conditions(n_cells=1)
    ic["alkalinity"] = _cell(100.0)  # mg-CaCO3/L
    ic["dic"] = _cell(20.0)  # mg-C/L
    for name, value in (initial or {}).items():
        ic[name] = _cell(value)
    demo = build_nsm1_demo(
        time_step=timedelta(minutes=step_minutes),
        initial_conditions=ic,
        process_parameters=parameters or {},
    )
    procs = {type(p).__name__: p for p in demo.processes}
    if order is not None:
        demo.processes[:] = [procs[name] for name in order]

    if not carbon_limit:
        procs["FloatingAlgae"].carbon_process = None
        procs["BenthicAlgae"].carbon_process = None

    fa, ba, pom = procs["FloatingAlgae"], procs["BenthicAlgae"], procs["POM"]
    nit, phos, carbon = procs["Nitrogen"], procs["Phosphorus"], procs["Carbon"]
    get = lambda name: _f(demo.registry.get(name).values)
    depth = get("depth")
    rna, rpa, rca = (w / fa.AWa for w in (fa.AWn, fa.AWp, fa.AWc))
    rnb, rpb, rcb = (w / ba.BWd for w in (ba.BWn, ba.BWp, ba.BWc))
    bed_to_water = pom.h2 / depth

    def storage() -> np.ndarray:
        floating = get("algae_floating")
        benthic = get("benthic_algae") * ba.Fb / depth
        n = (
            get("ammonium") + get("nitrate") + get("organic_nitrogen")
            + get("n2") + rna * floating + rnb * benthic
        )
        p = (
            get("tip") + get("organic_phosphorus")
            + rpa * floating + rpb * benthic
        )
        c = (
            get("poc") + get("doc") + get("dic")
            + rca * floating + rcb * benthic
            + get("cbod") / carbon.roc
        )
        return np.array([n, p, c, c + pom.fcom * get("pom") * bed_to_water])

    start_storage = storage()
    net_input = np.zeros(4)
    clipped_carbon = 0.0
    minimum_dic = math.inf  # mg-C/L
    minimum_limit = 1.0
    dt = step_minutes / 1440.0  # d
    t = datetime(2026, 7, 1)
    for i in range(round(days / dt)):
        cycle = 600.0 * max(0.0, math.sin(2.0 * math.pi * ((i * dt) % 1.0 - 0.25)))
        demo.registry.register(
            "solar_radiation", _cell(cycle if light is None else light)
        )
        poc_settled = carbon.vsoc * get("poc") / depth
        demo.step(t)
        t += demo.time_step
        minimum_dic = min(minimum_dic, get("dic"))
        minimum_limit = min(
            minimum_limit,
            _f(fa.algal_carbon_limitation), _f(ba.balgae_carbon_limitation),
        )

        settled = _f(fa.algal_settling_rate)
        # Benthic mortality that goes to bed POM (g-D/m2/d to mg-D/L/d).
        # Bed POM has no N or P state, so N and P leave the budget here.
        to_bed = _f(ba.balgae_death_rate) * ba.Fb * (1.0 - ba.Fw) / depth
        carbon_in = (
            _f(carbon.dic_atm_exchange_rate)
            + _f(carbon.dic_sed_release_rate)
            - _f(procs["CBOD"].cbod_settling_rate) / carbon.roc
            + _f(carbon.dic_clip_source_rate)
        )
        clipped_carbon += dt * _f(carbon.dic_clip_source_rate)
        pom_to_doc = _f(pom.pom_doc_source_rate)
        # Bed POM decay leaves the tracked carbon unless it goes to DOC.
        bed_decay = (
            pom.fcom * _f(pom.pom_hydrolysis_rate) * bed_to_water - pom_to_doc
        )
        bed_burial = pom.fcom * _f(pom.pom_settling_rate) * bed_to_water
        net_input += dt * np.array([
            _f(procs["N2"].n2_atm_exchange_rate)
            + _f(nit.nh4_from_bed)
            - _f(nit.no3_from_bed_denit)
            - _f(nit.orgn_settling_rate)
            - rna * settled - rnb * to_bed,
            _f(phos.dip_from_bed)
            - _f(phos.orgp_settling_rate)
            - _f(phos.tip_settling_rate)
            - rpa * settled - rpb * to_bed,
            carbon_in - poc_settled - rca * settled - rcb * to_bed
            + pom_to_doc,
            carbon_in - bed_burial - bed_decay,
        ])

    return {
        "residual": storage() - start_storage - net_input,
        "clipped_carbon": clipped_carbon,
        "minimum_dic": minimum_dic,
        "minimum_carbon_limit": minimum_limit,
        "registry": demo.registry,
        "clips": dict(demo.model.diagnostics.clip_events),
        "get": get,
        "processes": procs,
    }


@pytest.mark.parametrize(
    "parameters",
    [
        pytest.param({}, id="defaults"),
        pytest.param({"POM": {"pom_dissolution_to_doc": True}}, id="pom-to-doc"),
        pytest.param({"FloatingAlgae": {"AWn": 14.0}}, id="AWn"),
        pytest.param({"FloatingAlgae": {"AWc": 60.0}}, id="AWc"),
        pytest.param({"FloatingAlgae": {"AWa": 500.0}}, id="AWa"),
        pytest.param({"Carbon": {"AWc": 60.0}}, id="AWc-set-on-Carbon"),
        pytest.param(
            {"FloatingAlgae": {"AWc": 60.0, "AWd": 150.0}}, id="AWc-AWd"
        ),
        pytest.param({"BenthicAlgae": {"Fb": 0.5}}, id="Fb"),
        pytest.param(
            {"BenthicAlgae": {"BWn": 9.0, "BWc": 50.0, "BWd": 120.0}}, id="BW"
        ),
        pytest.param({"Carbon": {"vsoc": 0.5}}, id="vsoc"),
        pytest.param({"POM": {"h2": 0.2}}, id="h2"),
        pytest.param({"POM": {"fcom": 0.5}}, id="fcom"),
        pytest.param({"Carbon": {"roc": 2.5}}, id="roc"),
        pytest.param({"Nitrogen": {"vno3_20": 0.1, "rnh4_20": 0.05}}, id="bed-n"),
    ],
)
def test_budgets_close_to_round_off(parameters):
    """N, P and C close when a shared value is set on one process only."""
    result = run_budget(parameters)
    assert result["clips"] == {}
    residual = result["residual"]
    np.testing.assert_allclose(residual[:3], 0.0, atol=BUDGET_ATOL)
    fa, ba, pom = (
        result["processes"][n] for n in ("FloatingAlgae", "BenthicAlgae", "POM")
    )
    if fa.AWc / fa.AWd == ba.BWc / ba.BWd == pom.fcom:
        np.testing.assert_allclose(residual[3], 0.0, atol=BUDGET_ATOL)


def test_budgets_close_in_the_default_yaml_order():
    result = run_budget(order=YAML_ORDER)
    assert result["clips"] == {}
    np.testing.assert_allclose(result["residual"], 0.0, atol=BUDGET_ATOL)


def test_pom_to_doc_refuses_unequal_carbon_fractions():
    """POM built from algae at 0.6 mg-C/mg-D cannot decay at fcom = 0.4."""
    with pytest.raises(ValueError, match="fcom"):
        run_budget({
            "FloatingAlgae": {"AWc": 60.0},
            "POM": {"pom_dissolution_to_doc": True},
        })


@pytest.mark.parametrize(
    "alkalinity, dic", [(20.0, 5.0), (100.0, 24.0), (200.0, 47.0)]
)
def test_dic_stays_positive_near_air_equilibrium(alkalinity, dic):
    """With algae growing, DIC started near equilibrium is never clipped."""
    result = run_budget(
        initial={"alkalinity": alkalinity, "dic": dic}, days=4.0, step_minutes=60
    )
    assert result["clips"] == {}
    assert result["clipped_carbon"] == 0.0


@pytest.mark.parametrize("order", [None, YAML_ORDER, BENTHIC_FIRST])
@pytest.mark.parametrize("dic", [0.0, 0.05, 1.0])
def test_carbon_is_conserved_in_very_soft_water(dic, order):
    """Algal growth stops at the DIC present, so no carbon is added."""
    result = run_budget(
        initial={"alkalinity": 1.0, "dic": dic, "algae_floating": 300.0},
        days=2.0,
        step_minutes=60,
        order=order,
    )
    fa = result["processes"]["FloatingAlgae"]
    ba = result["processes"]["BenthicAlgae"]
    assert result["minimum_carbon_limit"] < 1.0
    assert result["minimum_dic"] >= 0.0
    assert "dic" not in result["clips"]
    assert result["clipped_carbon"] == 0.0
    np.testing.assert_allclose(result["residual"], 0.0, atol=BUDGET_ATOL)
    assert _f(fa.algal_carbon_limitation) <= 1.0
    assert _f(ba.balgae_carbon_limitation) <= 1.0


@pytest.mark.parametrize("order", [None, BENTHIC_FIRST])
def test_floating_and_benthic_algae_share_the_dic(order):
    """Together they use exactly the DIC present (0.05 mg-C/L in 0.5 day)."""
    procs = run_budget(
        initial={"alkalinity": 1.0, "dic": 0.05}, days=0.5, step_minutes=720,
        order=order, light=600.0,
    )["processes"]
    floating = _f(procs["FloatingAlgae"].algal_carbon_limitation)
    benthic = _f(procs["BenthicAlgae"].balgae_carbon_limitation)
    uptake = (
        _f(procs["Carbon"].carbon_algal_photo_rate)
        + _f(procs["Carbon"].carbon_balgae_photo_rate)
    )
    assert uptake * 0.5 == pytest.approx(0.05, rel=1e-6)
    assert 0.0 < floating < 0.1
    if order is BENTHIC_FIRST:
        # The state of benthic algae does not change floating growth, so both
        # are reduced by the same factor.
        assert benthic == pytest.approx(floating, rel=1e-12)
    else:
        # Benthic algae run second and use the light below the updated
        # floating algae. Their demand is then larger than the first estimate,
        # and the factor smaller, because the carbon left is fixed.
        assert 0.9 * floating < benthic < floating


def test_limited_growth_is_used_by_the_other_processes():
    """O2, N, P and alkalinity terms follow from the limited carbon uptake."""
    procs = run_budget(
        initial={"alkalinity": 1.0, "dic": 0.05, "benthic_algae": 0.0},
        days=0.5, step_minutes=720, light=600.0,
    )["processes"]
    fa = procs["FloatingAlgae"]
    uptake = 0.05 / 0.5  # mg-C/L/d
    growth = uptake / (fa.AWc / fa.AWa)  # ug-Chla/L/d
    assert _f(fa.algal_growth_rate) == pytest.approx(growth, rel=1e-6)
    assert _f(procs["Carbon"].carbon_algal_photo_rate) == pytest.approx(
        uptake, rel=1e-6
    )
    fraction = _f(fa.algal_nh4_uptake_fraction)
    # mol O2 per mol C: 138/106 for growth on NO3, 106/106 on NH4.
    oxygen = uptake / 12.0 * 32.0 * (138.0 - 32.0 * fraction) / 106.0
    assert _f(procs["DOX"].dox_algal_photo_rate) == pytest.approx(
        oxygen, rel=1e-6
    )
    assert abs(_f(procs["Phosphorus"].tip_algal_growth_rate)) == pytest.approx(
        growth * fa.AWp / fa.AWa, rel=1e-6
    )
    # eq per mol C: 14/106 for growth on NH4, 18/106 for growth on NO3
    # (opposite sign).
    sink = uptake / 12000.0 * 50000.0 * (
        14.0 / 106.0 * fraction - 18.0 / 106.0 * (1.0 - fraction)
    )
    assert _f(procs["Alkalinity"].alk_algal_growth_rate) == pytest.approx(
        sink, rel=1e-6
    )


@pytest.mark.parametrize(
    "alkalinity, dic", [(20.0, 5.0), (100.0, 24.0), (200.0, 47.0)]
)
def test_carbon_limit_changes_nothing_at_ordinary_alkalinity(alkalinity, dic):
    """All states are identical to a run without the limit."""
    runs = [
        run_budget(
            initial={"alkalinity": alkalinity, "dic": dic},
            days=4.0, step_minutes=60, carbon_limit=limit,
        )
        for limit in (True, False)
    ]
    assert runs[0]["minimum_carbon_limit"] == 1.0
    registries = [r["registry"] for r in runs]
    for name in registries[0].keys():
        np.testing.assert_array_equal(
            registries[0].get(name).values, registries[1].get(name).values,
            err_msg=name,
        )


def test_co2_loss_is_limited_to_the_dic_present():
    """Fast reaeration of water at low pH cannot remove more DIC than exists."""
    gas = {
        "hydraulic_reaeration_option": 1, "kah_20_user": 100.0, "FCO2": 1.0,
    }
    result = run_budget(
        {"Carbon": gas}, initial={"dic": 10.0, "alkalinity": 1.0},
        days=1.0, step_minutes=60,
    )
    assert result["minimum_dic"] >= 0.0
    assert "dic" not in result["clips"]
    np.testing.assert_allclose(result["residual"][2], 0.0, atol=BUDGET_ATOL)


def test_carbon_added_by_the_dic_clip_is_counted(caplog):
    """A negative bed flux can still empty DIC; the clip then reports it."""
    result = run_budget(
        {"Carbon": {"use_SedFlux": True, "JDIC": -50.0}},
        days=1.0, step_minutes=60,
    )
    assert result["clips"].get("dic", 0) > 0
    assert result["clipped_carbon"] > 0.0
    np.testing.assert_allclose(result["residual"], 0.0, atol=BUDGET_ATOL)
    assert sum("DIC was set to zero" in r.getMessage() for r in caplog.records) == 1
