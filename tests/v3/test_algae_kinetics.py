"""Light, nutrient, settling and dry-cell behavior of the algae processes.

Expected values are calculated by hand from the equations of the NSM report
(ERDC/EL TR-16-1, Sections 3.1 and 3.2) or from the Fortran NSM1 source.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
import math
import warnings

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    InMemoryRegistry,
    default_initial_conditions,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import _DemoModel
from clearwater_modules_v3.processes import (
    DOX,
    POM,
    BenthicAlgae,
    FloatingAlgae,
    Nitrogen,
    Phosphorus,
)
from clearwater_modules_v3.utils.light import L

START = datetime(2026, 7, 1)
STEP = timedelta(minutes=5)


def _cells(*values: float) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def _setup(processes, values=None, remove=()):
    """Initialize ``processes`` on a two-cell registry."""
    registry = InMemoryRegistry()
    for name, value in default_initial_conditions(n_cells=2).items():
        if name not in remove:
            registry.register(name, value)
    for name, value in (values or {}).items():
        registry.register(name, _cells(*np.broadcast_to(value, 2)))
    model = _DemoModel(processes)
    for process in processes:
        process.init_process(model, registry)
    return registry


def _run(processes, values=None, remove=()):
    registry = _setup(processes, values, remove)
    for process in processes:
        process.run(START, registry)
    return registry


# ---------------------------------------------------------------------------
# Solar radiation at or below zero
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("radiation", [0.0, -5.0, -25.0, -60.0])
@pytest.mark.parametrize("option", [1, 2, 3])
@pytest.mark.parametrize(
    "cls, limit, growth",
    [
        (FloatingAlgae, "algal_light_limitation", "algal_growth_rate"),
        (BenthicAlgae, "balgae_light_limitation", "balgae_growth_rate"),
    ],
)
def test_no_growth_without_light(cls, limit, growth, option, radiation):
    """Fortran ``AlgaeKinetics``: FL = 0 where PAR <= 0, without a numerical
    warning."""
    process = cls(light_limitation_option=option)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _run([process], {"solar_radiation": radiation})
    np.testing.assert_array_equal(getattr(process, limit), [0.0, 0.0])
    np.testing.assert_array_equal(getattr(process, growth), [0.0, 0.0])


def test_negative_radiation_makes_no_photosynthetic_oxygen():
    dox = DOX()
    _run([FloatingAlgae(), BenthicAlgae(), dox], {"solar_radiation": -5.0})
    np.testing.assert_array_equal(dox.dox_algal_photo_rate, [0.0, 0.0])
    np.testing.assert_array_equal(dox.dox_balgae_photo_rate, [0.0, 0.0])


# ---------------------------------------------------------------------------
# Light and growth options against hand calculations
# ---------------------------------------------------------------------------

LAMBDA, DEPTH, KL, PAR = 0.8, 2.0, 50.0, 120.0
KEXT = LAMBDA * DEPTH


def _smith() -> float:
    """Report eq. 3.11: (1/Kd) ln[(x0 + sqrt(1+x0^2)) / (x1 + sqrt(1+x1^2))].

    ln(x + sqrt(1 + x^2)) = asinh(x).
    """
    x0 = PAR / KL
    return (math.asinh(x0) - math.asinh(x0 * math.exp(-KEXT))) / KEXT


def _steele(e: float = 2.718) -> float:
    """Report eq. 3.12: (2.718/Kd) [exp(-x0 exp(-Kd)) - exp(-x0)]."""
    x0 = PAR / KL
    return e / KEXT * (math.exp(-x0 * math.exp(-KEXT)) - math.exp(-x0))


@pytest.mark.parametrize("option, expected", [(2, _smith()), (3, _steele())])
def test_floating_smith_and_steele_light(option, expected):
    fa = FloatingAlgae(
        parameters={"KL": KL},
        light_limitation_option=option,
        light_attenuation_coefficient=LAMBDA,
    )
    limit = fa.limit_light(_cells(40.0), _cells(DEPTH), _cells(PAR))
    np.testing.assert_allclose(limit, [expected], rtol=1e-12)


@pytest.mark.parametrize("option, rtol", [(1, 1e-7), (2, 1e-7), (3, 2e-4)])
def test_floating_light_is_the_depth_average(option, rtol):
    """The closed forms equal the mean over depth of the local light limit.

    The Steele form uses 2.718 for e, which gives a difference of 1e-4.
    """
    edges = np.linspace(0.0, DEPTH, 20001)
    light = PAR * np.exp(-LAMBDA * 0.5 * (edges[1:] + edges[:-1]))
    local = {
        1: light / (KL + light),
        2: light / np.sqrt(KL**2 + light**2),
        3: light / KL * np.exp(1.0 - light / KL),
    }[option]
    fa = FloatingAlgae(
        parameters={"KL": KL},
        light_limitation_option=option,
        light_attenuation_coefficient=LAMBDA,
    )
    limit = fa.limit_light(_cells(40.0), _cells(DEPTH), _cells(PAR))
    np.testing.assert_allclose(limit, [local.mean()], rtol=rtol)


def test_benthic_smith_light():
    """Report eq. 3.21 with the light at the bed, PAR exp(-Kd)."""
    bed = PAR * math.exp(-KEXT)
    ba = BenthicAlgae(
        parameters={"KLb": KL},
        light_limitation_option=2,
        light_attenuation_coefficient=LAMBDA,
    )
    limit = ba.limit_light(_cells(20.0), _cells(DEPTH), _cells(PAR))
    np.testing.assert_allclose(limit, [bed / math.hypot(KL, bed)], rtol=1e-12)


def test_floating_growth_uses_the_most_limiting_nutrient():
    """Cell 1: FN = 0.04/0.08 = 0.5, FP = 0.0108/0.012 = 0.9 (N limits).
    Cell 2: FN = 0.36/0.40 = 0.9, FP = 0.0012/0.0024 = 0.5 (P limits).
    Growth at 20 C = 2.0 * 0.5 * FL * 40 ug-Chla/L in both."""
    fa = FloatingAlgae(
        parameters={"KL": KL},
        growth_rate_option=2,
        light_limitation_option=2,
        light_attenuation_coefficient=LAMBDA,
        use_computed_light_extinction=False,
    )
    _run([fa], {
        "ammonium": (0.01, 0.06), "nitrate": (0.03, 0.30),
        "tip": (0.0108, 0.0012), "water_temperature": 20.0,
        "algae_floating": 40.0, "depth": DEPTH,
        "solar_radiation": PAR / 0.47,
    })
    expected = 2.0 * 0.5 * _smith() * 40.0
    np.testing.assert_allclose(fa.algal_growth_rate, [expected] * 2, rtol=1e-12)


def test_benthic_growth_uses_the_most_limiting_nutrient():
    """FNb = 0.25/0.50 = 0.5, FPb = 0.375/0.5 = 0.75 and the reverse; FSb =
    10/(10 + 10) = 0.5; growth at 20 C = 1.0 * 0.5 * FLb * 0.5 * 10."""
    bed = PAR * math.exp(-KEXT)
    ba = BenthicAlgae(
        growth_rate_option=2,
        light_attenuation_coefficient=LAMBDA,
        use_computed_light_extinction=False,
    )
    _run([ba], {
        "ammonium": 0.0, "nitrate": (0.25, 0.75), "tip": (0.375, 0.125),
        "water_temperature": 20.0, "benthic_algae": 10.0, "depth": DEPTH,
        "solar_radiation": PAR / 0.47,
    })
    expected = 1.0 * 0.5 * bed / (10.0 + bed) * 0.5 * 10.0
    np.testing.assert_allclose(ba.balgae_growth_rate, [expected] * 2, rtol=1e-12)


# ---------------------------------------------------------------------------
# Nutrients that are switched off or not in the model
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "cls, limit, growth",
    [
        (FloatingAlgae, "algal_nutrient_limitation_p", "algal_growth_rate"),
        (BenthicAlgae, "balgae_nutrient_limitation_p", "balgae_growth_rate"),
    ],
)
def test_phosphorus_switched_off_does_not_limit_growth(cls, limit, growth):
    """Fortran and v1: FP = 1 when TIP is off, the same as with ample TIP."""
    off = cls(parameters={"use_TIP": False})
    _run([off, Phosphorus(parameters={"use_TIP": False})], {"tip": 1.0e-4})
    ample = cls()
    _run([ample, Phosphorus()], {"tip": 1.0e9})
    np.testing.assert_allclose(getattr(off, limit), 1.0)
    assert np.all(np.asarray(getattr(off, growth)) > 0.0)
    np.testing.assert_allclose(
        getattr(off, growth), getattr(ample, growth), rtol=1e-9
    )


def test_floating_and_benthic_nutrient_limits_follow_the_same_rule():
    """Without Nitrogen and Phosphorus, both use the registry concentrations.

    FN = 0.05/(KsN + 0.05) and FP = 0.005/(KsP + 0.005) with KsN = 0.04 and
    0.25 mg-N/L, KsP = 0.0012 and 0.125 mg-P/L.
    """
    fa, ba = FloatingAlgae(), BenthicAlgae()
    _run([fa, ba], {"ammonium": 0.02, "nitrate": 0.03, "tip": 0.005})
    for actual, half_saturation, concentration in (
        (fa.algal_nutrient_limitation_n, 0.04, 0.05),
        (fa.algal_nutrient_limitation_p, 0.0012, 0.005),
        (ba.balgae_nutrient_limitation_n, 0.25, 0.05),
        (ba.balgae_nutrient_limitation_p, 0.125, 0.005),
    ):
        expected = concentration / (half_saturation + concentration)
        np.testing.assert_allclose(actual, [expected] * 2, rtol=1e-12)


def test_algae_run_without_any_nutrient_in_the_registry():
    """Fortran: FN = FP = 1 when NH4, NO3 and TIP are not modeled."""
    fa, ba = FloatingAlgae(), BenthicAlgae()
    _run([fa, ba], remove=("ammonium", "nitrate", "tip"))
    for limit in (
        fa.algal_nutrient_limitation_n, fa.algal_nutrient_limitation_p,
        ba.balgae_nutrient_limitation_n, ba.balgae_nutrient_limitation_p,
    ):
        np.testing.assert_allclose(limit, 1.0)
    assert np.all(np.asarray(fa.algal_growth_rate) > 0.0)
    assert np.all(np.asarray(ba.balgae_growth_rate) > 0.0)


@pytest.mark.parametrize(
    "missing, fraction", [("nitrate", 1.0), ("ammonium", 0.0)]
)
def test_algae_with_one_form_of_nitrogen(missing, fraction):
    """Fortran: only the modeled form limits growth and supplies uptake."""
    fa, ba = FloatingAlgae(), BenthicAlgae()
    present = {"ammonium", "nitrate"} - {missing}
    _run([fa, ba], {present.pop(): 0.04}, remove=(missing,))
    np.testing.assert_allclose(fa.algal_nutrient_limitation_n, 0.5)
    np.testing.assert_allclose(ba.balgae_nutrient_limitation_n, 0.04 / 0.29)
    np.testing.assert_allclose(fa.algal_nh4_uptake_fraction, fraction)
    np.testing.assert_allclose(ba.balgae_nh4_uptake_fraction, fraction)


def test_benthic_algae_declare_depth_and_temperature():
    registry = InMemoryRegistry()
    for name in ("benthic_algae", "solar_radiation"):
        registry.register(name, _cells(1.0))
    with pytest.raises(ValueError, match="depth"):
        BenthicAlgae().validate(registry)


# ---------------------------------------------------------------------------
# Benthic chlorophyll
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bwa, per_gram", [(1000.0, 10.0), (3500.0, 35.0)])
def test_benthic_chlorophyll(bwa, per_gram):
    """Report eq. 3.18, Chlb = (BWa/BWd) Ab: with BWd = 100, 24 g-D/m^2 holds
    240 or 840 mg-Chla/m^2. The value belongs to the biomass that is stored."""
    ba = BenthicAlgae(parameters={"BWa": bwa})
    registry = _setup([ba], {"benthic_algae": 24.0, "balgae_chlorophyll": 0.0})
    ba.run(START, registry)
    biomass = registry.get("benthic_algae")
    np.testing.assert_allclose(biomass, 24.0, rtol=1e-2)
    np.testing.assert_allclose(
        registry.get("balgae_chlorophyll"), per_gram * biomass, rtol=1e-12
    )


# ---------------------------------------------------------------------------
# Very shallow and dry cells
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "depth, minutes", [(0.005, 60), (0.001, 15), (0.0004, 5), (0.5, 5)]
)
def test_bed_gains_what_settles_from_the_water(depth, minutes):
    """With growth, death and respiration off, bed gain = water loss (g-D/m^2).

    Water: dAp (ug/L) * 0.1 mg-D/ug * depth (m) = g-D/m^2. Bed: rate (mg/L/d)
    * dt * h2 (m).
    """
    step = timedelta(minutes=minutes)
    fa = FloatingAlgae(
        parameters={"kdp_20": 0.0, "krp_20": 0.0}, time_step=step
    )
    registry = _run([fa], {
        "depth": depth, "solar_radiation": 0.0, "algae_floating": 40.0,
    })
    remaining = registry.get("algae_floating").values
    lost = (40.0 - remaining) * 0.1 * depth
    dt_days = minutes / 1440.0
    gained = np.asarray(fa.algal_pom_from_settling_rate) * dt_days * fa.h2
    np.testing.assert_allclose(gained, lost, rtol=1e-9)
    assert np.all(remaining >= 0.0)
    settled = min(0.15 * dt_days / depth, 1.0)
    np.testing.assert_allclose(remaining, 40.0 * (1.0 - settled), atol=1e-6)
    assert fa.diagnostics.clip_events == {}


def test_settling_takes_only_what_death_and_respiration_leave():
    """At 20 C death and respiration take 40 * (0.05 + 0.10) / 24 = 0.25 ug/L
    in one hour; the other 39.75 ug/L settle, 39.75 * 0.1 * 0.001 g-D/m^2."""
    fa = FloatingAlgae(time_step=timedelta(hours=1))
    _run([fa], {
        "depth": 0.001, "solar_radiation": 0.0, "algae_floating": 40.0,
        "water_temperature": 20.0,
    })
    gained = np.asarray(fa.algal_pom_from_settling_rate) / 24.0 * fa.h2
    np.testing.assert_allclose(gained, 39.75 * 0.1 * 0.001, rtol=1e-8)


@pytest.mark.parametrize("dry", [0.0, -0.01])
def test_dry_cell_keeps_its_algae(dry):
    """The first cell has no water; the second is the same as when alone."""
    def processes():
        return [
            FloatingAlgae(), BenthicAlgae(), Nitrogen(), POM(), Phosphorus(),
        ]

    both, wet = processes(), processes()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for process in both[:2]:
            process.run(START, _setup(both, {"depth": (dry, 1.5)}))
    registry = _setup(both, {"depth": (dry, 1.5)})
    reference = _setup(wet, {"depth": 1.5})
    before = {
        name: registry.get(name).values.copy()
        for name in ("algae_floating", "benthic_algae")
    }
    for p, q in zip(both[:2], wet[:2]):
        p.run(START, registry)
        q.run(START, reference)
        for name in p.REGISTRY_DIAGNOSTICS:
            value = np.broadcast_to(np.asarray(getattr(p, name)), 2)
            assert np.isfinite(value).all(), name
            if name.endswith("_rate"):
                assert value[0] == 0.0, name
            np.testing.assert_allclose(
                value[1], np.asarray(getattr(q, name))[1], rtol=1e-14
            )
    assert np.asarray(both[1].balgae_pom_from_mortality_rate)[0] == 0.0
    for name, value in before.items():
        assert registry.get(name).values[0] == value[0]
        assert registry.get(name).values[1] == reference.get(name).values[1]


def test_negative_algae_do_not_make_the_extinction_nan():
    """Transport can leave a small negative value, which counts as 0."""
    extinction = L(
        lambda0=0.02, lambda1=0.0088, lambda2=0.054, lambdas=0.052,
        lambdam=0.174, Solid=10.0, POC=0.0, fcom=0.4, Ap=_cells(-0.01, 8.0),
        use_Algae=True, use_POC=True,
    )
    expected = [0.54, 0.54 + 0.0704 + 0.054 * 8.0**0.66667]
    np.testing.assert_allclose(extinction, expected, rtol=1e-12)


# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name",
    ["ratio_chla_carbon", "ratio_chla_nitrogen", "ratio_chla_phosphorus",
     "density_michaelis_menton_constant"],
)
def test_floating_algae_reject_arguments_without_effect(name):
    with pytest.raises(TypeError, match=name):
        FloatingAlgae(**{name: 2.0})


def test_benthic_algae_reject_a_settling_velocity():
    with pytest.raises(ValueError, match="BenthicAlgae: settling_velocity=0.3"):
        BenthicAlgae(settling_velocity=0.3)


def test_density_constant_argument_sets_ksb():
    """FSb = 1 - 20/(20 + 5) = 0.2."""
    ba = BenthicAlgae(density_michaelis_menton_constant=5.0)
    assert ba.Ksb == 5.0
    np.testing.assert_allclose(ba.limit_density(_cells(20.0)), [0.2])


def test_unknown_parameter_is_not_set(caplog):
    with caplog.at_level(logging.WARNING):
        fa = FloatingAlgae(parameters={"rate_death": 5.0})
    assert "rate_death" in caplog.text
    assert callable(fa.rate_death)


@pytest.mark.parametrize(
    "cls, name, value",
    [
        (FloatingAlgae, "growth_rate_option", 4),
        (FloatingAlgae, "light_limitation_option", 0),
        (BenthicAlgae, "growth_rate_option", 3),
        (BenthicAlgae, "light_limitation_option", 4),
    ],
)
def test_invalid_option_is_reported_at_construction(cls, name, value):
    with pytest.raises(
        ValueError, match=rf"{cls.__name__}: {name}={value} is not valid"
    ):
        cls(**{name: value})
