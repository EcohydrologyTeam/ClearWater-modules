"""Default benthic algae rates and light extinction.

Expected values are calculated by hand in each test.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import math

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    InMemoryRegistry,
    build_nsm1_demo,
    default_initial_conditions,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import _DemoModel
from clearwater_modules_v3.parameters import GLOBAL_VARS_DEFAULTS
from clearwater_modules_v3.processes import (
    BenthicAlgae,
    FloatingAlgae,
    Pathogen,
)
from clearwater_modules_v3.utils.light import L

START = datetime(2026, 7, 1)


def _run(process, values, remove=()):
    """Run one step of ``process`` on a two-cell registry."""
    registry = InMemoryRegistry()
    for name, value in default_initial_conditions(n_cells=2).items():
        if name not in remove:
            registry.register(name, value)
    for name, value in values.items():
        registry.register(name, xr.DataArray(np.full(2, value), dims="cell"))
    process.init_process(_DemoModel([process]), registry)
    process.run(START, registry)
    return registry


def test_default_benthic_algae_grow_in_good_conditions():
    """Every limit except space is 0.9 and 10 g/m^2 gives FSb = 0.5.

    FN = 2.25/(0.25 + 2.25), FP = 1.125/(0.125 + 1.125), FL = 90/(10 + 90).
    Growth = 1.0 * 0.9^3 * 0.5 * 10 = 3.645 g/m^2/d; respiration and death are
    0.1 * 10 = 1 g/m^2/d each; net 1.645 g/m^2/d. In a 5-minute step the
    biomass rises by 1.645/288.
    """
    ba = BenthicAlgae(
        time_step=timedelta(minutes=5),
        light_attenuation_coefficient=0.4,
        use_computed_light_extinction=False,
    )
    registry = _run(ba, {
        "benthic_algae": 10.0, "water_temperature": 20.0, "depth": 0.5,
        "ammonium": 0.0, "nitrate": 2.25, "tip": 1.125,
        "solar_radiation": 90.0 * math.exp(0.4 * 0.5) / 0.47,
    })
    np.testing.assert_allclose(ba.balgae_growth_rate, 3.645, rtol=1e-12)
    np.testing.assert_allclose(ba.balgae_respiration_rate, 1.0, rtol=1e-12)
    np.testing.assert_allclose(ba.balgae_death_rate, 1.0, rtol=1e-12)
    np.testing.assert_allclose(
        registry.get("benthic_algae"), 10.0 + 1.645 / 288.0, rtol=1e-12
    )


@pytest.mark.parametrize("cls", [FloatingAlgae, BenthicAlgae, Pathogen])
def test_default_background_extinction(cls):
    assert cls().lambda0 == 0.2
    assert cls().lambdad == 0.0
    assert GLOBAL_VARS_DEFAULTS["lambda0"] == 0.2
    assert GLOBAL_VARS_DEFAULTS["lambdad"] == 0.0


WATER = {
    "Solid": 10.0, "poc": 2.0, "algae_floating": 8.0, "doc": 5.0,
}
# 0.2 + 0.052*10 + 0.174*2/0.4 + 0.0088*8 + 0.054*8^0.66667
WITHOUT_DOC = 0.2 + 0.52 + 0.87 + 0.0704 + 0.054 * 8.0**0.66667


@pytest.mark.parametrize("cls", [FloatingAlgae, BenthicAlgae])
@pytest.mark.parametrize("lambdad, doc_term", [(0.0, 0.0), (0.18, 0.9)])
def test_light_extinction_of_the_algae(cls, lambdad, doc_term):
    """DOC of 5 mg-C/L adds 0.18 * 5 = 0.9 1/m when ``lambdad`` is 0.18."""
    process = cls(parameters={"lambdad": lambdad})
    _run(process, WATER)
    np.testing.assert_allclose(
        process._light_extinction, WITHOUT_DOC + doc_term, rtol=1e-12
    )


def test_doc_reduces_the_light_loss_of_pathogens():
    """Loss = apx * q * (1 - exp(-k d)) / (k d) * PX with apx = 0.086.

    The stored rate is the mean over the step of 5 minutes, in which PX falls
    by light, death (0.8 1/d) and settling (1.0 / 1.5 1/d).
    """
    for lambdad, k in ((0.0, WITHOUT_DOC), (0.18, WITHOUT_DOC + 0.9)):
        px = Pathogen(parameters={"lambdad": lambdad})
        _run(px, {
            **WATER, "pathogen": 100.0, "depth": 1.5, "solar_radiation": 400.0,
        })
        kd = k * 1.5
        light = 0.086 * 400.0 * (1.0 - math.exp(-kd)) / kd
        x = (light + 0.8 + 1.0 / 1.5) * 300.0 / 86400.0
        np.testing.assert_allclose(
            px.pathogen_light_death_rate,
            light * 100.0 * (1.0 - math.exp(-x)) / x,
            rtol=1e-12,
        )


def test_doc_term_is_left_out_of_the_equation_by_default():
    arguments = dict(
        lambda0=0.2, lambda1=0.0088, lambda2=0.054, lambdas=0.052,
        lambdam=0.174, Solid=1.0, POC=0.0, fcom=0.4, Ap=0.0,
        use_Algae=True, use_POC=True,
    )
    np.testing.assert_allclose(L(**arguments), 0.252, rtol=1e-12)
    np.testing.assert_allclose(
        L(**arguments, lambdad=0.1, DOC=3.0), 0.552, rtol=1e-12
    )


@pytest.mark.parametrize("cls", [FloatingAlgae, BenthicAlgae, Pathogen])
def test_doc_term_needs_doc(cls):
    _run(cls(), {}, remove=("doc",))
    with pytest.raises(ValueError, match=f"{cls.__name__}: lambdad=0.18"):
        _run(cls(parameters={"lambdad": 0.18}), {}, remove=("doc",))


def test_doc_coefficient_is_shared():
    demo = build_nsm1_demo(process_parameters={"BenthicAlgae": {"lambdad": 0.18}})
    for name in ("FloatingAlgae", "BenthicAlgae", "Pathogen"):
        assert demo.model.get_process(name).lambdad == 0.18
