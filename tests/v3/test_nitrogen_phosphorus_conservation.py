"""Total nitrogen and phosphorus in a closed cell, with each switch off in turn.

The cell has no exchange with the air or the bed: all settling velocities and
the gas exchange rate are 0, and all dead benthic algae go to the water
(``Fw = 1``). Total N is NH4 + NO3 + organic N + N2 + N in algae, and total P
is TIP + organic P + P in algae, in mg/L. Algal N and P follow from the NSM1
stoichiometry: 7.2 mg-N and 1 mg-P per 1000 ug-Chla in floating algae, and
7.2 mg-N and 1 mg-P per 100 mg of dry weight in benthic algae, which cover the
fraction ``Fb = 0.9`` of the bottom.
"""

from datetime import datetime, timedelta

import pytest

from clearwater_modules_v3.examples import build_nsm1_demo

START = datetime(2026, 7, 1)
STEP = timedelta(minutes=30)
STEPS = 5 * 48

CLOSED = {
    "FloatingAlgae": {"vsap": 0.0},
    "BenthicAlgae": {"Fw": 1.0},
    "Nitrogen": {"vson_20": 0.0},
    "Phosphorus": {"vsop": 0.0, "vs": 0.0},
    "N2": {"hydraulic_reaeration_option": 1, "kah_20_user": 0.0},
}


def _closed_cell(**changes):
    parameters = {name: dict(values) for name, values in CLOSED.items()}
    for name, values in changes.items():
        parameters.setdefault(name, {}).update(values)
    return build_nsm1_demo(
        time_step=STEP, n_cells=1, process_parameters=parameters
    )


def _value(demo, name):
    return float(demo.registry.get(name).values[0])


def _process(demo, name):
    return next(p for p in demo.processes if type(p).__name__ == name)


def _algal_mass(demo, per_chlorophyll, per_dry_weight):
    return (
        per_chlorophyll * _value(demo, "algae_floating")
        + per_dry_weight * 0.9 * _value(demo, "benthic_algae")
        / _value(demo, "depth")
    )


def total_nitrogen(demo):
    states = ("ammonium", "nitrate", "organic_nitrogen", "n2")
    return sum(_value(demo, s) for s in states) + _algal_mass(demo, 0.0072, 0.072)


def total_phosphorus(demo):
    states = ("tip", "organic_phosphorus")
    return sum(_value(demo, s) for s in states) + _algal_mass(demo, 0.001, 0.01)


@pytest.mark.parametrize(
    "changes",
    [
        {},
        {"Nitrogen": {"use_OrgN": False}},
        {"Phosphorus": {"use_OrgP": False}},
        {"Nitrogen": {"use_OrgN": False}, "Phosphorus": {"use_OrgP": False}},
        {"CBOD": {"use_DOX": False}},
        {"POM": {"use_Algae": False}},
        {"POM": {"use_Balgae": False}},
        {"POM": {"use_POC": False}},
        {"POM": {"pom_dissolution_to_doc": True}},
        {"Pathogen": {"use_Algae": False}},
        {"Pathogen": {"use_POC": False}},
    ],
    ids=lambda changes: ", ".join(
        f"{name} {key}={value}"
        for name, values in changes.items()
        for key, value in values.items()
    ) or "all on",
)
def test_total_nitrogen_and_phosphorus_are_constant(changes):
    demo = _closed_cell(**changes)
    nitrogen, phosphorus = total_nitrogen(demo), total_phosphorus(demo)
    algae = _value(demo, "algae_floating")

    demo.run(START, STEPS)

    assert abs(_value(demo, "algae_floating") - algae) > 1.0
    assert total_nitrogen(demo) == pytest.approx(nitrogen, rel=1e-12)
    assert total_phosphorus(demo) == pytest.approx(phosphorus, rel=1e-12)


def test_phosphorus_without_tip_changes_only_by_the_exchange_with_the_supply():
    """Without TIP, inorganic P is a supply outside the model.

    P in algae and organic P then changes by uptake - respiration - hydrolysis,
    and ``tip`` keeps its value (Fortran ``modPhosphorus.f90``).
    """
    off = {"use_TIP": False}
    demo = _closed_cell(Phosphorus=off, FloatingAlgae=off, BenthicAlgae=off)
    tip = _value(demo, "tip")
    nitrogen, phosphorus = total_nitrogen(demo), total_phosphorus(demo)
    process = _process(demo, "Phosphorus")
    floating, benthic = _process(demo, "FloatingAlgae"), _process(demo, "BenthicAlgae")

    received = 0.0
    time = START
    for _ in range(STEPS):
        demo.step(time)
        time += STEP
        rate = (
            process.tip_algal_growth_rate
            + process.tip_balgae_growth_rate
            - 0.001 * floating.algal_respiration_rate
            - 0.01 * 0.9 * benthic.balgae_respiration_rate / _value(demo, "depth")
            - process.orgp_hydrolysis_rate
        )
        received += float(rate.values[0]) * STEP.total_seconds() / 86400.0

    assert _value(demo, "tip") == tip
    assert abs(received) > 1e-3
    assert total_phosphorus(demo) - phosphorus == pytest.approx(received, rel=1e-10)
    assert total_nitrogen(demo) == pytest.approx(nitrogen, rel=1e-12)


def test_dead_algae_go_to_inorganic_pools_without_organic_states():
    """First step by hand: dead algal N goes to NH4, and dead algal P to TIP."""
    full = _closed_cell()
    reduced = _closed_cell(
        Nitrogen={"use_OrgN": False}, Phosphorus={"use_OrgP": False}
    )
    organic = {
        name: _value(reduced, name)
        for name in ("organic_nitrogen", "organic_phosphorus")
    }
    full.step(START)
    reduced.step(START)

    days = STEP.total_seconds() / 86400.0
    floating = _process(full, "FloatingAlgae")
    benthic = _process(full, "BenthicAlgae")
    nitrogen, phosphorus = _process(full, "Nitrogen"), _process(full, "Phosphorus")
    dead_n = (
        floating.algal_orgn_from_mortality_rate
        + benthic.balgae_orgn_from_mortality_rate
    )
    dead_p = (
        floating.algal_orgp_from_mortality_rate
        + benthic.balgae_orgp_from_mortality_rate
    )
    ammonium = dead_n - nitrogen.orgn_hydrolysis_rate
    tip = dead_p - phosphorus.orgp_hydrolysis_rate

    assert _value(reduced, "ammonium") - _value(full, "ammonium") == pytest.approx(
        float(ammonium.values[0]) * days, rel=1e-9
    )
    assert _value(reduced, "tip") - _value(full, "tip") == pytest.approx(
        float(tip.values[0]) * days, rel=1e-9
    )
    for name, value in organic.items():
        assert _value(reduced, name) == value
