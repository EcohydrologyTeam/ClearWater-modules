"""DIC exchange with the air and DIC release from the bed."""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples import (
    InMemoryRegistry, build_nsm1_demo, default_initial_conditions,
)
from clearwater_modules_v3.processes.carbon import Carbon, henrys_k_co2
from clearwater_modules_v3.utils.carbonate import apparent_constants

START = datetime(2026, 1, 1)
QUIET = {"kdoc_20": 0.0, "kpoc_20": 0.0, "vsoc": 0.0, "SOD_20": 0.0}


def _cell(value):
    return xr.DataArray(np.atleast_1d(np.asarray(value, dtype=float)), dims="cell")


def _exact_equilibrium(alkalinity, temperature, pco2_ppm=383.0):
    """Exact (DIC mg-C/L, pH) of water in balance with the air.

    With [CO2*] = KH * pCO2 fixed, the charge balance in x = 1/[H+] is
    Alk = K1*C*x + 2*K1*K2*C*x**2 + Kw*x - 1/x, a cubic in x with one
    positive root.
    """
    kw, k1, k2 = (float(k) for k in apparent_constants(temperature))
    co2 = float(henrys_k_co2(temperature)) * pco2_ppm * 1.0e-6  # mol/L
    alk = alkalinity / 50000.0  # eq/L
    # Scale x by 1e8 to keep the coefficients well conditioned.
    s = 1.0e8
    roots = np.roots([
        2.0 * k1 * k2 * co2 * s**3, (k1 * co2 + kw) * s**2, -alk * s, -1.0,
    ])
    x = max(r.real for r in roots if abs(r.imag) < 1e-9) * s
    dic = co2 * (1.0 + k1 * x + k1 * k2 * x * x) * 12000.0
    return dic, np.log10(x)


def _registry(dic, alkalinity=None, temperature=20.0, depth=1.5, oxygen=None):
    registry = InMemoryRegistry()
    values = {
        "poc": 0.0, "doc": 0.0, "dic": dic,
        "water_temperature": temperature, "depth": depth,
    }
    if alkalinity is not None:
        values["alkalinity"] = alkalinity
    if oxygen is not None:
        values["oxygen_dissolved"] = oxygen
    size = max(np.size(v) for v in values.values())
    for name, value in values.items():
        registry.register(name, _cell(np.broadcast_to(value, (size,)).copy()))
    return registry


def test_reference_equilibrium_at_alkalinity_100():
    dic, ph = _exact_equilibrium(100.0, 20.0)
    assert 23.5 < dic < 24.5
    assert 8.4 < ph < 8.5


@pytest.mark.parametrize("alkalinity", [50.0, 100.0, 200.0])
@pytest.mark.parametrize("temperature", [10.0, 20.0])
def test_no_exchange_at_exact_equilibrium(alkalinity, temperature):
    dic, _ = _exact_equilibrium(alkalinity, temperature)
    carbon = Carbon(parameters=QUIET)
    registry = _registry(dic, alkalinity, temperature)
    carbon.run(START, registry)
    # The exchange at a 1 percent DIC excess sets the scale.
    reference = Carbon(parameters=QUIET)
    reference.run(START, _registry(1.01 * dic, alkalinity, temperature))
    ratio = carbon.dic_atm_exchange_rate / reference.dic_atm_exchange_rate
    assert abs(float(ratio.values[0])) < 1e-4


def test_dic_relaxes_to_exact_equilibrium():
    """DIC started 10 percent low and high reaches the equilibrium value."""
    target, _ = _exact_equilibrium(100.0, 20.0)
    registry = _registry(np.array([0.9, 1.1]) * target, 100.0, depth=0.3)
    carbon = Carbon(
        parameters={**QUIET, "hydraulic_reaeration_option": 1, "kah_20_user": 100.0},
        time_step=timedelta(minutes=10),
    )
    for _ in range(144 * 20):
        carbon.run(START, registry)
    np.testing.assert_allclose(registry.get("dic").values, target, rtol=1e-6)


def _mean_exchange(ka, fraction, dic):
    """Mean CO2 exchange over 5 minutes (mg-C/L/d) for a constant fraction f.

    DIC goes to ``sat / f`` at the rate ``r = 0.923 * ka * f``, so the mean is
    ``(sat / f - DIC) * (1 - exp(-r * dt)) / dt``.
    """
    dt = 5.0 / 1440.0
    saturation = henrys_k_co2(20.0) * 383.0e-6 * 12000.0
    return (saturation / fraction - dic) * (
        1.0 - np.exp(-0.923 * ka * fraction * dt)) / dt


def test_user_fco2_is_used_as_a_constant():
    dic = 20.0
    carbon = Carbon(parameters={**QUIET, "FCO2": 0.01})
    carbon.run(START, _registry(dic, 100.0))
    ka = carbon._ka_tc(_cell(20.0), _cell(1.5))
    np.testing.assert_allclose(
        carbon.dic_atm_exchange_rate, _mean_exchange(ka, 0.01, dic), rtol=1e-10,
    )


def test_constant_fraction_without_alkalinity_warns_once(caplog):
    carbon = Carbon(parameters=QUIET)
    registry = _registry(20.0)
    with caplog.at_level(logging.WARNING):
        carbon.run(START, registry)
        carbon.run(START, registry)
    assert sum("free CO2" in r.getMessage() for r in caplog.records) == 1
    ka = carbon._ka_tc(_cell(20.0), _cell(1.5))
    first = Carbon(parameters={**QUIET, "FCO2": 0.2})
    first.run(START, _registry(20.0))
    np.testing.assert_allclose(
        first.dic_atm_exchange_rate, _mean_exchange(ka, 0.2, 20.0), rtol=1e-10,
    )


def test_sod_returns_dic_in_the_oxygen_ratio():
    """DIC from the bed is the oxygen DOX removes for SOD, divided by roc."""
    ic = default_initial_conditions(n_cells=3)
    ic["oxygen_dissolved"] = xr.DataArray([0.0, 1.0, 8.0], dims="cell")
    demo = build_nsm1_demo(
        initial_conditions=ic,
        process_parameters={"DOX": {"SOD_20": 2.0, "SOD_theta": 1.0}},
    )
    demo.step(START)
    carbon, dox = demo.model.get_process("Carbon"), demo.model.get_process("DOX")
    # 2.0 g-O2/m2/d * DO/(DO+1) / 1.5 m
    expected_o2 = 2.0 * np.array([0.0, 0.5, 8.0 / 9.0]) / 1.5
    np.testing.assert_allclose(dox.dox_sod_rate, expected_o2, rtol=1e-14)
    np.testing.assert_allclose(
        carbon.dic_sed_release_rate, expected_o2 * 12.0 / 32.0, rtol=1e-14
    )


def test_sod_without_a_dox_process_has_no_oxygen_limit():
    carbon = Carbon(parameters={"SOD_20": 2.0, "SOD_theta": 1.0})
    carbon.run(START, _registry(20.0, 100.0))
    np.testing.assert_allclose(
        carbon.dic_sed_release_rate, 2.0 / 1.5 * 12.0 / 32.0, rtol=1e-14
    )


def test_sediment_flux_option_uses_jdic():
    carbon = Carbon(parameters={"use_SedFlux": True, "JDIC": 0.3})
    carbon.run(START, _registry(20.0, 100.0))
    np.testing.assert_allclose(carbon.dic_sed_release_rate, 0.2, rtol=1e-14)


def test_pom_does_not_feed_doc_by_default():
    demo = build_nsm1_demo()
    demo.step(START)
    pom = demo.model.get_process("POM")
    assert (np.asarray(pom.pom_hydrolysis_rate) > 0.0).all()
    np.testing.assert_array_equal(np.asarray(pom.pom_doc_source_rate), 0.0)


def test_pom_feeds_doc_when_switched_on():
    demo = build_nsm1_demo(
        process_parameters={"POM": {"pom_dissolution_to_doc": True}}
    )
    demo.step(START)
    pom = demo.model.get_process("POM")
    # fcom * kpom_20 * POM * h2 / depth = 0.4 * 0.1 * 10 * 0.1 / 1.5
    np.testing.assert_allclose(pom.pom_doc_source_rate, 0.04 / 1.5, rtol=1e-14)


def test_three_gases_share_one_reaeration_setting():
    demo = build_nsm1_demo()
    names = ("hydraulic_reaeration_option", "kah_20_user",
             "wind_reaeration_option", "kaw_20_user", "kah_theta", "kaw_theta")
    settings = [
        tuple(getattr(demo.model.get_process(p), n) for n in names)
        for p in ("DOX", "N2", "Carbon")
    ]
    assert settings[0] == settings[1] == settings[2]
