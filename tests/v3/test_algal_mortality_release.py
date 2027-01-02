"""Nitrogen and phosphorus of dead algae released directly to NH4 and TIP.

``f_nh4_mortality`` and ``f_tip_mortality`` are the fractions of the N and P of
dead algae that go directly to the inorganic pools. Both are 0 by default, as in
QUAL2E and CE-QUAL-W2; WASP6 lists 0.5 (Tables 9-4 and 9-5).

The closed cell is that of ``test_nitrogen_phosphorus_conservation.py``: no exchange
with the air or the bed, so total N and total P are constant.
"""

from datetime import datetime, timedelta

import pytest

from clearwater_modules_v3.examples import build_nsm1_demo
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from tests.v3.test_nitrogen_phosphorus_conservation import (
    _closed_cell,
    _process,
    _value,
    total_nitrogen,
    total_phosphorus,
)

START = datetime(2026, 7, 1)
STEP = timedelta(minutes=30)
DAYS = 30.0 / 1440.0
STEPS = 5 * 48


def _released(f_n, f_p, **changes):
    nitrogen = {"f_nh4_mortality": f_n, **changes.get("Nitrogen", {})}
    phosphorus = {"f_tip_mortality": f_p, **changes.get("Phosphorus", {})}
    return _closed_cell(Nitrogen=nitrogen, Phosphorus=phosphorus)


@pytest.mark.parametrize("fraction", [0.0, 0.5, 1.0])
def test_total_nitrogen_and_phosphorus_are_constant(fraction):
    demo = _released(fraction, fraction)
    nitrogen, phosphorus = total_nitrogen(demo), total_phosphorus(demo)
    algae = _value(demo, "algae_floating")

    demo.run(START, STEPS)

    assert abs(_value(demo, "algae_floating") - algae) > 1.0
    assert total_nitrogen(demo) == pytest.approx(nitrogen, rel=1e-12)
    assert total_phosphorus(demo) == pytest.approx(phosphorus, rel=1e-12)


def test_first_step_moves_the_fraction_from_the_organic_to_the_inorganic_pool():
    """One step by hand, with fractions 0.5 (N) and 0.2 (P, as in ICM).

    Dead floating algae lose ``kdp * Ap`` ug-Chla/L/d, with 7.2 mg-N and 1 mg-P
    per 1000 ug-Chla. Dead benthic algae lose ``kdb * Ab`` g/m2/d, with 7.2 mg-N
    and 1 mg-P per 100 mg; ``Fw = 1`` of it goes to the water from ``Fb = 0.9``
    of the bottom, and is divided by the depth.
    """
    base = _closed_cell()
    demo = _released(0.5, 0.2)
    floating, benthic = _process(demo, "FloatingAlgae"), _process(demo, "BenthicAlgae")
    warming = _value(demo, "water_temperature") - 20.0
    dead_floating = (
        floating.kdp_20 * floating.kdp_theta**warming * _value(demo, "algae_floating")
    )
    dead_benthic = (
        benthic.kdb_20 * benthic.kdb_theta**warming * _value(demo, "benthic_algae")
        * 0.9 / _value(demo, "depth")
    )
    dead_n = 0.0072 * dead_floating + 0.072 * dead_benthic
    dead_p = 0.001 * dead_floating + 0.01 * dead_benthic

    base.step(START)
    demo.step(START)

    assert dead_n > 1e-3
    for name, expected in {
        "ammonium": 0.5 * dead_n,
        "organic_nitrogen": -0.5 * dead_n,
        "nitrate": 0.0,
        "tip": 0.2 * dead_p,
        "organic_phosphorus": -0.2 * dead_p,
    }.items():
        change = _value(demo, name) - _value(base, name)
        assert change == pytest.approx(expected * DAYS, rel=1e-9, abs=1e-15), name


def test_ammonium_released_directly_adds_alkalinity():
    """NH4 from organic N adds 1 eq per mol N: 50000/14000 mg-CaCO3 per mg-N."""
    base, demo = _closed_cell(), _released(0.5, 0.0)
    base.step(START)
    demo.step(START)
    ammonium = _value(demo, "ammonium") - _value(base, "ammonium")
    alkalinity = _value(demo, "alkalinity") - _value(base, "alkalinity")
    assert ammonium > 1e-5
    assert alkalinity == pytest.approx(ammonium * 50000.0 / 14000.0, rel=1e-6)


def test_fraction_has_no_effect_without_organic_states():
    """All N and P of dead algae already go to NH4 and TIP."""
    off = {"Nitrogen": {"use_OrgN": False}, "Phosphorus": {"use_OrgP": False}}
    none, half = _released(0.0, 0.0, **off), _released(0.5, 0.5, **off)
    none.run(START, 10)
    half.run(START, 10)
    for name in ("ammonium", "tip", "organic_nitrogen", "organic_phosphorus"):
        assert _value(half, name) == _value(none, name)


def test_default_releases_nothing_directly():
    default, zero = build_nsm1_demo(time_step=STEP, n_cells=1), build_nsm1_demo(
        time_step=STEP,
        n_cells=1,
        process_parameters={
            "Nitrogen": {"f_nh4_mortality": 0.0},
            "Phosphorus": {"f_tip_mortality": 0.0},
        },
    )
    assert _process(default, "Nitrogen").f_nh4_mortality == 0.0
    assert _process(default, "Phosphorus").f_tip_mortality == 0.0
    default.run(START, 10)
    zero.run(START, 10)
    for name in ("ammonium", "tip", "organic_nitrogen", "organic_phosphorus"):
        assert _value(default, name) == _value(zero, name)


@pytest.mark.parametrize("value", [-0.1, 1.1, float("nan")])
@pytest.mark.parametrize(
    "process, name",
    [(Nitrogen, "f_nh4_mortality"), (Phosphorus, "f_tip_mortality")],
)
def test_fraction_outside_zero_to_one_is_an_error(process, name, value):
    with pytest.raises(ValueError, match=f"{process.__name__}: {name}"):
        process(parameters={name: value})
