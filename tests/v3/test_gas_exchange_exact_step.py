"""Gas exchange of O2, N2 and CO2 in shallow and in deep water.

With a constant sum S of the other sources and sinks, a gas follows
``c(t) = c_eq + (c0 - c_eq) * exp(-k * t)`` with ``c_eq = c_sat + S / k``.
Without S it never passes ``c_sat``.
"""
from __future__ import annotations

from datetime import datetime, timedelta
import logging
from types import SimpleNamespace

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon, henrys_k_co2
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.utils.carbonate import (
    apparent_constants, dic_at_co2, solve_ph, speciation,
)
from clearwater_modules_v3.utils.reaeration import mean_exchange_rate

TIME = datetime(2026, 7, 1)
STEPS = [5, 15, 60]                            # minutes
DEPTHS = np.array([0.001, 0.01, 0.02, 0.05, 0.1, 0.2])


class Registry(dict):
    def get_at_time(self, name, time):
        return self[name]

    def set_at_time(self, name, time, value):
        self[name] = value


def _registry(depth, **values) -> Registry:
    depth = np.atleast_1d(np.asarray(depth, dtype=float))
    values = {"depth": depth, "water_temperature": 20.0, "velocity": 0.3, **values}
    return Registry({
        name: xr.DataArray(
            np.broadcast_to(np.asarray(v, dtype=float), depth.shape).copy(),
            dims="cell")
        for name, v in values.items()
    })


def _series(process, reg, name, n=40):
    out = [reg[name].values.copy()]
    for k in range(n):
        process.run(TIME + k * process.time_step, reg)
        out.append(reg[name].values.copy())
    return np.array(out)


@pytest.mark.parametrize("minutes", STEPS)
@pytest.mark.parametrize("start", [0.0, 5.0, 20.0])
def test_oxygen_approaches_saturation_from_one_side(minutes, start):
    dox = DOX(parameters={"SOD_20": 0.0}, time_step=timedelta(minutes=minutes))
    do = _series(dox, _registry(DEPTHS, oxygen_dissolved=start), "oxygen_dissolved")
    sat = dox.dox_sat.values
    distance = np.abs(do - sat)
    assert np.all((do - sat) * np.sign(start - sat) >= -1e-9)
    assert np.all(np.diff(distance, axis=0) <= 1e-12)
    np.testing.assert_allclose(do[-1, :4], sat[:4], rtol=1e-6)


@pytest.mark.parametrize("minutes", STEPS)
@pytest.mark.parametrize("start", [0.0, 30.0])
def test_n2_approaches_saturation_from_one_side(minutes, start):
    n2 = N2(time_step=timedelta(minutes=minutes))
    values = _series(n2, _registry(DEPTHS, n2=start), "n2")
    sat = n2.n2_sat.values
    assert np.all((values - sat) * np.sign(start - sat) >= -1e-9)
    assert np.all(np.diff(np.abs(values - sat), axis=0) <= 1e-12)
    np.testing.assert_allclose(values[-1, :4], sat[:4], rtol=1e-6)


@pytest.mark.parametrize("minutes", STEPS)
@pytest.mark.parametrize("start", [1.0, 15.0, 40.0])
@pytest.mark.parametrize("alkalinity", [20.0, 100.0, 200.0])
def test_dic_approaches_equilibrium_with_the_air(minutes, start, alkalinity):
    """The DIC where free CO2 equals ``KH * pCO2``, at constant alkalinity."""
    carbon = Carbon(
        parameters={"SOD_20": 0.0}, time_step=timedelta(minutes=minutes))
    reg = _registry(DEPTHS, poc=0.0, doc=0.0, dic=start, alkalinity=alkalinity)
    dic = _series(carbon, reg, "dic")
    co2_sat = henrys_k_co2(20.0) * 383.0e-6 * 12000.0
    equilibrium = float(dic_at_co2(co2_sat, alkalinity, *apparent_constants(20.0)))
    side = np.sign(start - equilibrium)
    assert np.all((dic - equilibrium) * side >= -1e-8)
    assert np.all(np.diff(np.abs(dic - equilibrium), axis=0) <= 1e-9)
    np.testing.assert_allclose(dic[-1, 0], equilibrium, rtol=1e-6)


def test_dic_at_co2_inverts_the_speciation():
    """pH solved from the returned DIC gives back the CO2 that was asked for."""
    alk = np.array([0.0, 1.0, 20.0, 100.0, 300.0])
    for t_c in (0.0, 20.0, 35.0):
        k = apparent_constants(t_c)
        for co2 in (0.05, 0.2, 5.0):
            dic = dic_at_co2(co2, alk, *k)
            ph, held = solve_ph(alk, dic, *(np.full(5, x) for x in k))
            assert not np.any(held)
            np.testing.assert_allclose(speciation(ph, dic, *k[1:])[0], co2, rtol=1e-4)


def test_dic_with_a_constant_fraction_approaches_its_own_limit():
    """With ``FCO2`` given, DIC goes to ``KH * pCO2 / FCO2``."""
    carbon = Carbon(
        parameters={"SOD_20": 0.0, "FCO2": 0.2}, time_step=timedelta(hours=1))
    reg = _registry(DEPTHS, poc=0.0, doc=0.0, dic=10.0, alkalinity=100.0)
    dic = _series(carbon, reg, "dic")
    limit = henrys_k_co2(20.0) * 383.0e-6 * 12000.0 / 0.2
    assert np.all(dic >= limit - 1e-9)
    np.testing.assert_allclose(dic[-1, :4], limit, rtol=1e-6)


def test_mean_exchange_rate_hand_calculation():
    """k * dt of 0, 1e-12, 0.5 and 1000, with c_sat 9, c 5, S -10, dt 0.01 d.

    For k * dt = 0.5, k = 50 and c_eq = 9 - 10 / 50 = 8.8, so
    c_new = 8.8 - 3.8 * 0.606530659713 = 6.495183493092. At k = 0 it is
    5 - 10 * 0.01 = 4.9, and at k = 1e5 it is c_eq = 8.9999.
    """
    dt = 0.01
    k = xr.DataArray(np.array([0.0, 1e-12, 0.5, 1000.0]) / dt, dims="cell")
    exchange = mean_exchange_rate(k, 9.0, 5.0, -10.0, dt)
    assert float(exchange[0]) == 0.0
    np.testing.assert_allclose(
        5.0 + (exchange - 10.0) * dt, [4.9, 4.9, 6.495183493092, 8.9999],
        rtol=1e-11)
    # Saturation within one step when k * dt is 1e12.
    fast = mean_exchange_rate(xr.DataArray([1e12 / dt], dims="cell"), 9.0, 5.0, 0.0, dt)
    np.testing.assert_allclose(5.0 + fast * dt, 9.0, rtol=1e-14)
    dry = mean_exchange_rate(xr.DataArray([np.inf], dims="cell"), 9.0, 5.0, 0.0, dt)
    assert not np.isfinite(dry[0])


def _with_source(minutes, depth, k, oxygen=8.0, sod=2.0, n2=10.0, dic=10.0):
    """Processes with sources that stay constant, and their registry.

    SOD without oxygen limit is ``-sod / depth`` mg-O2/L/d, and the DIC from
    it ``sod / depth * 12 / 32``. N2 gets 3 mg-N/L/d from denitrification.
    """
    step = timedelta(minutes=minutes)
    given = {"hydraulic_reaeration_option": 1, "kah_20_user": k}
    bed = {"SOD_20": sod, "KsSOD": 0.0}
    dox = DOX(parameters={**given, **bed}, time_step=step)
    gas = N2(parameters=given, time_step=step)
    gas.use_nitrogen = True
    gas.nitrogen_process = SimpleNamespace(denitrification_flux_rate=3.0)
    carbon = Carbon(parameters={**given, **bed, "FCO2": 0.2}, time_step=step)
    reg = _registry(depth, oxygen_dissolved=oxygen, n2=n2, poc=0.0, doc=0.0, dic=dic)
    return dox, gas, carbon, reg


@pytest.mark.parametrize("minutes", [5, 60])
@pytest.mark.parametrize("k", [0.0, 1e-9, 2.0, 30.0])
def test_constant_source_gives_the_analytical_solution(minutes, k):
    """After 1 day at 1 m: ``c_eq + (c0 - c_eq) * exp(-r)``, with r in 1/d.

    Oxygen: r = k, S = -2. N2: r = 1.034 * k, S = 3. DIC: r = 0.923 * k * 0.2,
    S = 2 * 12 / 32 = 0.75. With r near 0 the result is ``c0 + S``.
    """
    dox, gas, carbon, reg = _with_source(minutes, 1.0, k)
    for i in range(1440 // minutes):
        for process in (carbon, gas, dox):
            process.run(TIME + i * process.time_step, reg)
    co2_sat = henrys_k_co2(20.0) * 383.0e-6 * 12000.0
    for name, start, rate, gain, source in (
        ("oxygen_dissolved", 8.0, k, k * float(dox.dox_sat[0]), -2.0),
        ("n2", 10.0, 1.034 * k, 1.034 * k * float(gas.n2_sat[0]), 3.0),
        ("dic", 10.0, 0.923 * 0.2 * k, 0.923 * k * co2_sat, 0.75),
    ):
        factor = -np.expm1(-rate) / rate if rate > 0.0 else 1.0
        np.testing.assert_allclose(
            reg[name], start * np.exp(-rate) + (gain + source) * factor,
            rtol=1e-11, err_msg=name)


def test_steady_state_does_not_depend_on_the_step():
    """k = 40 1/d and SOD 2 g/m2/d at 1 m: oxygen is ``O2sat - 2 / 40``.

    N2 is ``N2sat + 3 / 41.36`` and DIC ``(CO2sat + 0.75 / 36.92) / 0.2``.
    """
    co2_sat = henrys_k_co2(20.0) * 383.0e-6 * 12000.0
    for minutes in (5, 60):
        dox, gas, carbon, reg = _with_source(minutes, 1.0, 40.0)
        for i in range(4 * 1440 // minutes):
            for process in (carbon, gas, dox):
                process.run(TIME, reg)
        np.testing.assert_allclose(reg["oxygen_dissolved"], dox.dox_sat - 0.05, rtol=1e-11)
        np.testing.assert_allclose(reg["n2"], gas.n2_sat + 3.0 / 41.36, rtol=1e-11)
        np.testing.assert_allclose(
            reg["dic"], (co2_sat + 0.75 / 36.92) / 0.2, rtol=1e-11)


@pytest.mark.parametrize("minutes", [5, 60])
@pytest.mark.parametrize("depth, k", [(0.05, 400.0), (1.0, 20.0)])
def test_dic_settles_where_its_exchange_balances_the_source(minutes, depth, k):
    """With alkalinity, free CO2 settles at ``KH * pCO2 + S / k``.

    S = 2 / depth * 12 / 32 mg-C/L/d and the coefficient 0.923 * k.
    """
    _, _, carbon, reg = _with_source(minutes, depth, k, dic=24.0)
    del carbon.user_parameters["FCO2"]
    reg["alkalinity"] = xr.full_like(reg["dic"], 100.0)
    for i in range(4 * 1440 // minutes):
        carbon.run(TIME, reg)
    source = 2.0 / depth * 12.0 / 32.0
    co2 = henrys_k_co2(20.0) * 383.0e-6 * 12000.0 + source / (0.923 * k)
    expected = float(dic_at_co2(co2, 100.0, *apparent_constants(20.0)))
    np.testing.assert_allclose(reg["dic"], expected, rtol=1e-6)
    np.testing.assert_allclose(carbon.dic_atm_exchange_rate, -source, rtol=1e-4)


@pytest.mark.parametrize("minutes, k", [(60, 0.0), (60, 2.0), (1440, 0.0)])
def test_sink_larger_than_the_oxygen_present(minutes, k, caplog):
    """0.1 mg/L of oxygen and SOD 48 g/m2/d at 1 m: oxygen is 0, not negative.

    The budget closes: the change is the exchange, less the SOD, plus the
    oxygen that ``dox_clip_source_rate`` reports. Without exchange over 1 hour
    that is 48 - 0.1 * 24 = 45.6 mg/L/d. The exchange is at most ``k * O2sat``.
    """
    dox, _, _, reg = _with_source(minutes, 1.0, k, oxygen=0.1, sod=48.0)
    with caplog.at_level(logging.WARNING):
        dox.run(TIME, reg)
    assert float(reg["oxygen_dissolved"][0]) == 0.0
    added = float(dox.dox_clip_source_rate[0])
    if (minutes, k) == (60, 0.0):
        assert added == pytest.approx(45.6, rel=1e-12)
    assert float(dox.atm_reaeration_rate[0]) <= k * float(dox.dox_sat[0])
    change = float(dox.atm_reaeration_rate[0] - dox.dox_sod_rate[0]) + added
    assert 0.1 + change * minutes / 1440.0 == pytest.approx(0.0, abs=1e-12)
    assert "dox_clip_source_rate" in caplog.text


def test_no_clip_is_reported_when_oxygen_stays_positive(caplog):
    dox, _, _, reg = _with_source(5, 1.0, 2.0)
    with caplog.at_level(logging.WARNING):
        dox.run(TIME, reg)
    assert float(dox.dox_clip_source_rate[0]) == 0.0
    assert "dox_clip_source_rate" not in caplog.text


@pytest.mark.parametrize("minutes", STEPS)
@pytest.mark.parametrize("depth", [0.1, 1.0, 3.0])
def test_result_is_the_exact_solution_at_any_step(minutes, depth):
    """After 1 day, ``c = c_sat + (c0 - c_sat) * exp(-k)`` for every step length.

    The oxygen coefficient is given as 3 / depth 1/d at 20 C. N2 uses 1.034
    and CO2 0.923 times that. With ``FCO2`` = 0.2, DIC approaches
    ``KH * pCO2 / 0.2`` at the rate ``0.2 * 0.923 * k``.
    """
    k = 3.0 / depth
    step = timedelta(minutes=minutes)
    given = {"hydraulic_reaeration_option": 1, "kah_20_user": k}
    dox = DOX(parameters={**given, "SOD_20": 0.0}, time_step=step)
    n2 = N2(parameters=given, time_step=step)
    carbon = Carbon(parameters={**given, "SOD_20": 0.0, "FCO2": 0.2}, time_step=step)
    reg = _registry(depth, oxygen_dissolved=5.0, n2=10.0, poc=0.0, doc=0.0, dic=10.0)
    for i in range(1440 // minutes):
        for process in (carbon, n2, dox):
            process.run(TIME + i * step, reg)
    dic_limit = henrys_k_co2(20.0) * 383.0e-6 * 12000.0 / 0.2
    for name, start, limit, rate in (
        ("oxygen_dissolved", 5.0, float(dox.dox_sat[0]), k),
        ("n2", 10.0, float(n2.n2_sat[0]), 1.034 * k),
        ("dic", 10.0, dic_limit, 0.2 * 0.923 * k),
    ):
        np.testing.assert_allclose(
            reg[name], limit + (start - limit) * np.exp(-rate), rtol=1e-10,
            err_msg=name)


def test_reported_rate_is_the_mass_added():
    for depth in (0.02, 1.0):
        dox = DOX(parameters={"SOD_20": 0.0}, time_step=timedelta(minutes=15))
        reg = _registry(depth, oxygen_dissolved=5.0)
        dox.run(TIME, reg)
        np.testing.assert_allclose(
            reg["oxygen_dissolved"] - 5.0, dox.atm_reaeration_rate * 15.0 / 1440.0,
            rtol=1e-12)


def test_other_sources_are_added_to_the_exchange():
    """SOD of 1 g/m2/d without oxygen limit at 0.05 m is 20 mg/L/d."""
    dox = DOX(
        parameters={"SOD_theta": 1.0, "KsSOD": 0.0}, time_step=timedelta(minutes=5))
    reg = _registry(0.05, oxygen_dissolved=9.0)
    dox.run(TIME, reg)
    exchange = float(dox.atm_reaeration_rate[0])
    np.testing.assert_allclose(
        reg["oxygen_dissolved"], 9.0 + (exchange - 20.0) * 5.0 / 1440.0, rtol=1e-12)


def test_cell_without_water_keeps_its_gases():
    step = timedelta(minutes=5)
    reg = _registry([0.0, 0.05], oxygen_dissolved=5.0, n2=10.0, poc=1.0, doc=1.0,
                    dic=20.0, alkalinity=100.0)
    for cls in (Carbon, N2, DOX):
        cls(time_step=step).run(TIME, reg)
    assert [float(reg[n][0]) for n in ("oxygen_dissolved", "n2", "dic")] == [
        5.0, 10.0, 20.0]
