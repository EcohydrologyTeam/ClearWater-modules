"""Total dissolved gas, pressure, salinity and the ``use_*`` switches."""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.alkalinity import Alkalinity
from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.dox import DOX, dox_sat_apha
from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.utils.numerics import Diagnostics

TIME = datetime(2026, 7, 1)
STEP = timedelta(minutes=5)


class Registry(dict):
    def get_at_time(self, name, time):
        return self[name]

    def set_at_time(self, name, time, value):
        self[name] = value


class HostModel:
    """The model interface stated in ``processes/base.py``."""

    def __init__(self, *processes):
        self.processes = {type(p).__name__: p for p in processes}
        self.diagnostics = Diagnostics()

    def has_process(self, name):
        return name in self.processes

    def get_process(self, name):
        return self.processes[name]


def _registry(**values) -> Registry:
    values = {
        "oxygen_dissolved": 5.0, "n2": 10.0, "poc": 2.0, "doc": 3.0, "dic": 20.0,
        "alkalinity": 100.0, "water_temperature": 20.0, "depth": 1.0,
        "velocity": 0.3, **values,
    }
    return Registry({
        k: xr.DataArray(np.array([float(v)]), dims="cell")
        for k, v in values.items() if v is not None
    })


# ---- total dissolved gas ----------------------------------------------------


@pytest.mark.parametrize("order", [("n2", "dox"), ("dox", "n2")])
def test_total_dissolved_gas_includes_oxygen_in_percent(order):
    """``79 * N2 / N2sat + 21 * DOX / O2sat`` (Fortran ``modN2.f90:70-71``).

    Both gases have their value at the end of the step, in either order.
    """
    processes = {"n2": N2(time_step=STEP), "dox": DOX(time_step=STEP)}
    model = HostModel(*processes.values())
    reg = _registry(n2=15.0, oxygen_dissolved=13.0, total_dissolved_gas=0.0)
    for p in processes.values():
        p.init_process(model, reg)
    for name in order:
        processes[name].run(TIME, reg)
    n2, dox = processes["n2"], processes["dox"]
    expected = (
        79.0 * reg["n2"] / n2.n2_sat + 21.0 * reg["oxygen_dissolved"] / dox.dox_sat
    )
    assert 105.0 < float(expected[0]) < 115.0
    for value in (reg["total_dissolved_gas"], n2.total_dissolved_gas, n2.tdg):
        np.testing.assert_allclose(value, expected, rtol=1e-12)


def test_total_dissolved_gas_at_saturation_is_100_percent():
    n2 = N2(time_step=STEP)
    n2.run(TIME, _registry())
    reg = _registry(n2=float(n2.n2_sat[0]),
                    oxygen_dissolved=float(dox_sat_apha(20.0, 1013.25)))
    n2.run(TIME, reg)
    np.testing.assert_allclose(n2.tdg, 100.0, rtol=1e-12)


def test_total_dissolved_gas_without_oxygen_is_n2_in_percent():
    for parameters, values in (({}, {"oxygen_dissolved": None}), ({"use_DOX": False}, {})):
        n2 = N2(parameters=parameters, time_step=STEP)
        reg = _registry(n2=15.0, **values)
        n2.run(TIME, reg)
        np.testing.assert_allclose(n2.tdg, 100.0 * reg["n2"] / n2.n2_sat, rtol=1e-12)


def test_negative_velocity_exchanges_n2():
    results = []
    for velocity in (0.3, -0.3):
        reg = _registry(velocity=velocity)
        N2(time_step=STEP).run(TIME, reg)
        results.append(float(reg["n2"][0]))
    assert results[0] == results[1] > 10.0


# ---- pressure ---------------------------------------------------------------


def test_pressure_parameter_is_used_without_the_variable(caplog):
    """N2 saturation is proportional to pressure minus vapor pressure."""
    assert "atmospheric_pressure" not in N2.variables
    assert "atmospheric_pressure" in N2.optional_variables
    sat = {}
    for p in (1013.25, 800.0):
        n2 = N2(parameters={"pressure_mb": p}, time_step=STEP)
        n2.validate(_registry())
        n2.run(TIME, _registry())
        sat[p] = float(n2.n2_sat[0])
    t = 293.15
    vapor = np.exp(11.8571 - 3840.70 / t - 216961.0 / t ** 2)
    np.testing.assert_allclose(
        sat[800.0] / sat[1013.25], (800.0 / 1013.25 - vapor) / (1.0 - vapor),
        rtol=1e-12)


@pytest.mark.parametrize("cls", [N2, DOX])
def test_pressure_parameter_that_is_not_used_is_reported(cls, caplog):
    process = cls(parameters={"pressure_mb": 800.0}, time_step=STEP)
    with caplog.at_level(logging.WARNING):
        for _ in range(2):
            process.run(TIME, _registry(atmospheric_pressure=1013.25))
    assert caplog.text.count("pressure_mb = 800.0 is not used") == 1


# ---- salinity ---------------------------------------------------------------


def test_salinity_term():
    """At 20 C and 35 ppt: exp(-35 * 0.0059) = 0.8134 (T = 293.15 K)."""
    fresh = dox_sat_apha(20.0, 1013.25)
    assert dox_sat_apha(20.0, 1013.25, 0.0) == fresh
    factor = np.exp(-35.0 * (0.017674 - 10.754 / 293.15 + 2140.7 / 293.15 ** 2))
    np.testing.assert_allclose(dox_sat_apha(20.0, 1013.25, 35.0) / fresh, factor)


def test_salinity_from_the_registry_or_the_parameter():
    from_registry, from_parameter = DOX(), DOX(parameters={"salinity": 35.0})
    from_registry.run(TIME, _registry(salinity=35.0))
    from_parameter.run(TIME, _registry())
    np.testing.assert_allclose(from_registry.dox_sat, from_parameter.dox_sat)
    np.testing.assert_allclose(
        from_parameter.dox_sat, dox_sat_apha(20.0, 1013.25, 35.0))


# ---- switches ---------------------------------------------------------------


def _carbon(**parameters):
    carbon = Carbon(
        parameters={"kpoc_theta": 1.0, "kdoc_theta": 1.0, "vsoc": 0.0, **parameters},
        time_step=timedelta(days=0.1))
    reg = _registry()
    carbon.run(TIME, reg)
    return carbon, reg


def test_use_poc_false_stops_poc_and_hydrolysis():
    """Fortran ``modCarbon.f90:169, 204``."""
    carbon, reg = _carbon(use_POC=False, kpoc_20=0.1, kdoc_20=0.0)
    assert float(reg["poc"][0]) == 2.0
    assert float(reg["doc"][0]) == 3.0
    assert float(carbon.poc_hydrolysis_rate[0]) == 0.0
    _, reg = _carbon(kpoc_20=0.1, kdoc_20=0.0)
    np.testing.assert_allclose(reg["doc"], 3.0 + 0.1 * 2.0 * 0.1)


def test_use_doc_false_stops_doc_and_its_oxidation():
    """Fortran ``modCarbon.f90:196, 234``."""
    carbon, reg = _carbon(use_DOC=False, kpoc_20=0.1, kdoc_20=0.1)
    assert float(reg["doc"][0]) == 3.0
    assert float(carbon.doc_dic_oxidation_rate[0]) == 0.0
    np.testing.assert_allclose(reg["poc"], 2.0 - 0.1 * 2.0 * 0.1)


def test_use_dic_false_stops_dic():
    """Fortran ``modCarbon.f90:232``."""
    carbon, reg = _carbon(use_DIC=False, kdoc_20=0.1)
    assert float(reg["dic"][0]) == 20.0
    assert float(carbon.dic_atm_exchange_rate[0]) == 0.0
    assert float(carbon.doc_dic_oxidation_rate[0]) > 0.0


def test_use_dox_false_removes_the_oxygen_limit_on_doc():
    """Fortran ``modCarbon.f90:197-202``: kdoc * DOC, or * O2 / (O2 + KsOxmc)."""
    off, _ = _carbon(use_DOX=False, kdoc_20=0.1)
    on, _ = _carbon(kdoc_20=0.1)
    np.testing.assert_allclose(off.doc_dic_oxidation_rate, 0.3)
    np.testing.assert_allclose(on.doc_dic_oxidation_rate, 0.3 * 5.0 / 6.0)


def test_use_pom_false_stops_doc_from_bed_pom():
    for use_pom, expected in ((True, 3.0 + 0.5 * 0.1), (False, 3.0)):
        carbon = Carbon(
            parameters={"use_POM": use_pom, "kpoc_20": 0.0, "kdoc_20": 0.0},
            time_step=timedelta(days=0.1))
        carbon.use_pom = True
        carbon.pom_process = type("POM", (), {"pom_doc_source_rate": 0.5})()
        reg = _registry()
        carbon.run(TIME, reg)
        np.testing.assert_allclose(reg["doc"], expected)


def test_use_dox_false_on_dox_holds_oxygen():
    reg = _registry()
    DOX(parameters={"use_DOX": False}, time_step=STEP).run(TIME, reg)
    assert float(reg["oxygen_dissolved"][0]) == 5.0


def test_sediment_flux_needs_the_carbon_release():
    """Oxygen for the sediment must not be removed with no carbon returned."""
    with pytest.raises(ValueError, match="Carbon: use_SedFlux is True.*JDIC"):
        Carbon(parameters={"use_SedFlux": True})
    carbon, _ = _carbon(use_SedFlux=True, JDIC=0.3)
    np.testing.assert_allclose(carbon.dic_sed_release_rate, 0.3)


def test_sediment_oxygen_and_carbon_match_by_default():
    """32/12 g of oxygen per g of carbon."""
    carbon, dox = Carbon(time_step=STEP), DOX(time_step=STEP)
    model, reg = HostModel(carbon, dox), _registry()
    for p in (carbon, dox):
        p.init_process(model, reg)
        p.run(TIME, reg)
    np.testing.assert_allclose(
        dox.dox_sod_rate, carbon.dic_sed_release_rate * 32.0 / 12.0, rtol=1e-12)


@pytest.mark.parametrize("cls, names", [
    (DOX, ("KNR", "knit_20", "knit_theta", "Fw")), (Alkalinity, ("use_DOX",)),
])
def test_parameters_without_effect_are_not_offered(cls, names):
    process = cls()
    for name in names:
        assert not hasattr(process, name)
