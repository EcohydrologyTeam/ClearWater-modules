"""Arguments and parameters of Nitrogen, POM, CBOD and Pathogen."""

from datetime import datetime, timedelta
import logging
import math

import pytest
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry, build_nsm1_demo
from clearwater_modules_v3.processes.cbod import CBOD
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.pathogen import Pathogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.pom import POM

TIME = datetime(2026, 7, 1)
ONE_DAY = timedelta(days=1)


def _registry(**values):
    registry = InMemoryRegistry()
    for name, value in values.items():
        registry.register(name, xr.DataArray([float(value)], dims="cell"))
    return registry


@pytest.mark.parametrize(
    "name",
    [
        "ammonium_decay_rate",
        "ammonium_decay_theta",
        "settling_velocity",
        "death_rate",
        "float_algea_faction_uptake_from_nitrate",
        "not_an_argument",
    ],
)
def test_nitrogen_rejects_arguments_without_effect(name):
    with pytest.raises(TypeError, match=f"Nitrogen: '{name}'"):
        Nitrogen(**{name: 0.3})


def test_ammonium_preference_argument_sets_the_uptake_fraction():
    """PN * NH4 / (PN * NH4 + (1 - PN) * NO3) with PN = 0.9."""
    demo = build_nsm1_demo(n_cells=1)
    processes = {type(p).__name__: p for p in demo.processes}
    nitrogen = Nitrogen(floating_algae_preference_factor=0.9)
    demo.processes[demo.processes.index(processes["Nitrogen"])] = nitrogen

    class Model:
        def has_process(self, name):
            return name in ("FloatingAlgae", "Nitrogen")

        def get_process(self, name):
            return nitrogen if name == "Nitrogen" else processes[name]

    nitrogen.init_process(Model(), demo.registry)
    ammonium = float(demo.registry.get("ammonium").values[0])
    nitrate = float(demo.registry.get("nitrate").values[0])
    processes["FloatingAlgae"].run(TIME, demo.registry)

    expected = 0.9 * ammonium / (0.9 * ammonium + 0.1 * nitrate)
    fraction = processes["FloatingAlgae"].algal_nh4_uptake_fraction
    assert float(fraction.values[0]) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize(
    "parameters, oxygen",
    [({"use_DOX": False}, {"oxygen_dissolved": 1.0}), ({}, {})],
    ids=["use_DOX=False", "no oxygen supplied"],
)
def test_cbod_oxidation_without_oxygen_is_first_order(parameters, oxygen):
    """kbod * CBOD = 0.12 * 5 at 20 C, Fortran ``modCBOD.f90:109``."""
    registry = _registry(cbod=5.0, water_temperature=20.0, depth=1.0, **oxygen)
    process = CBOD(parameters=parameters, time_step=ONE_DAY)
    process.run(TIME, registry)
    assert float(registry.get("cbod").values[0]) == pytest.approx(4.4, rel=1e-12)


def test_cbod_reports_missing_oxygen_once(caplog):
    registry = _registry(cbod=5.0, water_temperature=20.0, depth=1.0)
    process = CBOD()
    with caplog.at_level(logging.WARNING):
        for _ in range(3):
            process.run(TIME, registry)
    assert len([r for r in caplog.records if "oxygen_dissolved" in r.message]) == 1


@pytest.mark.parametrize(
    "bed, temperature",
    [({"sediment_temperature": 15.0}, 15.0), ({}, 25.0)],
    ids=["sediment temperature", "water temperature only"],
)
def test_bed_pom_decays_at_the_bed_temperature(bed, temperature):
    """kpom = 0.1 * 1.047^(T - 20), with the T of Fortran: ``modPOM.f90:87`` uses the
    sediment temperature, which ``modMain.f90:2150`` sets to the water temperature
    when none is supplied."""
    registry = _registry(pom=10.0, water_temperature=25.0, depth=1.0, **bed)
    process = POM(parameters={"kpom_20": 0.1, "vb": 0.0}, time_step=ONE_DAY)
    process.run(TIME, registry)
    expected = 10.0 * (1.0 - 0.1 * 1.047 ** (temperature - 20.0))
    assert float(registry.get("pom").values[0]) == pytest.approx(expected, rel=1e-12)


def test_denitrification_is_not_limited_when_there_is_no_oxygen():
    """kdnit * NO3 = 0.05 * 2 at 20 C, as in Fortran ``modNitrogen.f90:309``."""
    process = Nitrogen(parameters={"KsOxdn": 0.0})
    one = xr.DataArray([1.0], dims="cell")
    rate = process.nitrate_denitrification(0.0 * one, 0.0, 2.0 * one, 20.0 * one)
    assert float(rate.values[0]) == pytest.approx(0.1, rel=1e-12)


@pytest.mark.parametrize("cls", [Nitrogen, Phosphorus, POM, CBOD, Pathogen])
def test_unknown_parameter_is_not_stored(cls, caplog):
    with caplog.at_level(logging.WARNING):
        process = cls(parameters={"not_a_parameter": 1.0})
    assert "not_a_parameter" in caplog.text
    assert not hasattr(process, "not_a_parameter")


@pytest.mark.parametrize(
    "owner, name, value, holders",
    [
        ("Phosphorus", "use_TIP", False, ("FloatingAlgae", "BenthicAlgae")),
        ("Phosphorus", "Solid", 20.0, ("FloatingAlgae", "BenthicAlgae", "Pathogen")),
        ("Pathogen", "lambda0", 1.0, ("FloatingAlgae", "BenthicAlgae")),
        ("FloatingAlgae", "lambdas", 0.1, ("BenthicAlgae", "Pathogen")),
    ],
)
def test_switch_or_light_parameter_set_once_applies_to_the_whole_model(
    owner, name, value, holders
):
    demo = build_nsm1_demo(n_cells=1, process_parameters={owner: {name: value}})
    processes = {type(p).__name__: p for p in demo.processes}
    for holder in (owner, *holders):
        assert getattr(processes[holder], name) == value


@pytest.mark.parametrize("registered", [False, True])
def test_pathogen_light_death_uses_the_suspended_solids(registered):
    """apx * I0 * (1 - exp(-k H)) / (k H) * PX with k = 0.2 + 0.052 * 20 1/m.

    The stored rate is the mean over the step of 5 minutes, in which PX falls
    by light, death (0.8 1/d) and settling (1.0 1/d).
    """
    forcing = {"Solid": 20.0} if registered else {}
    registry = _registry(
        pathogen=100.0, water_temperature=20.0, depth=1.0,
        solar_radiation=500.0, poc=0.0, algae_floating=0.0, **forcing,
    )
    process = Pathogen(parameters={} if registered else {"Solid": 20.0})
    process.run(TIME, registry)
    k = 0.2 + 0.052 * 20.0
    light = 0.086 * 500.0 * (1.0 - math.exp(-k)) / k
    x = (light + 0.8 + 1.0) * 300.0 / 86400.0
    expected = light * 100.0 * (1.0 - math.exp(-x)) / x
    rate = process.pathogen_light_death_rate
    assert float(rate.values[0]) == pytest.approx(expected, rel=1e-12)


def test_cbod_is_not_oxidized_without_oxygen_when_the_half_saturation_is_zero():
    registry = _registry(
        cbod=5.0, water_temperature=20.0, depth=1.0, oxygen_dissolved=0.0
    )
    CBOD(parameters={"KsOxbod": 0.0}).run(TIME, registry)
    assert float(registry.get("cbod").values[0]) == 5.0
