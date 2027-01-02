"""Reaeration formulas, their selection, and the messages about their inputs.

The expected numbers were calculated from the published equations with a
separate calculator, to 12 digits. The equations are in the QUAL2K manual v2.11
(December 2008), pp. 55-57, and in Fortran ``modGlobalParam.f90:265-414``.
"""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.dox import DOX
from clearwater_modules_v3.processes.n2 import N2
from clearwater_modules_v3.utils.reaeration import kah_20, kaw_20

TIME = datetime(2026, 7, 1)
PROCESSES = (DOX, N2, Carbon)


def _da(*values) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims="cell")


def _kah(option, velocity, depth, flow=3.0, topwidth=8.0, slope=0.0005,
         shear_velocity=0.06, user=7.0):
    return np.asarray(kah_20(
        kah_20_user=user, hydraulic_reaeration_option=option,
        velocity=_da(*np.atleast_1d(velocity)), depth=_da(*np.atleast_1d(depth)),
        flow=flow, topwidth=topwidth, slope=slope,
        shear_velocity=shear_velocity,
    ))


class Registry(dict):
    """The registry interface stated in ``processes/base.py``."""

    def get_at_time(self, name, time):
        return self[name]

    def set_at_time(self, name, time, value):
        self[name] = value


def _registry(n=1, **values) -> Registry:
    reg = Registry(
        oxygen_dissolved=5.0, n2=10.0, poc=1.0, doc=1.0, dic=20.0,
        alkalinity=100.0, water_temperature=20.0, depth=1.0,
    )
    reg.update(values)
    for name, value in reg.items():
        reg[name] = _da(*np.broadcast_to(np.asarray(value, dtype=float), n))
    return reg


# Velocity 0.4 m/s, depth 1.2 m, slope 0.0005, width 8 m, shear velocity
# 0.06 m/s; flow as given (m3/s).
@pytest.mark.parametrize("option, flow, expected", [
    (1, 3.0, 7.0),                # user value
    (2, 3.0, 1.890822131598),     # 3.93 U^0.5 / H^1.5
    (3, 3.0, 2.054974898292),     # 5.32 U^0.67 / H^1.85
    (4, 3.0, 1.482688075228),     # 5.026 U / H^1.67
    (6, 0.3, 7.975665239697),     # 517 (U S)^0.524 Q^-0.242
    (6, 3.0, 5.718756523023),     # 596 (U S)^0.528 Q^-0.136
    (7, 0.3, 5.737914610291),     # 88 (U S)^0.313 H^-0.353
    (7, 3.0, 4.454724430297),     # 142 (U S)^0.333 H^-0.66 B^-0.243
    (8, 0.3, 6.2366),             # 31183 U S
    (8, 3.0, 3.0616),             # 15308 U S
    (9, 3.0, 0.675969456038),     # 2.16 (1 + 9 F^0.25) U* / H
])
def test_hydraulic_formula(option, flow, expected):
    np.testing.assert_allclose(_kah(option, 0.4, 1.2, flow=flow), expected, rtol=1e-10)


@pytest.mark.parametrize("velocity, depth, expected", [
    # H < 0.61 m: Owens-Gibbs
    (0.3, 0.4, 12.935162500635),
    # H > 0.61 m and H > 3.45 U^2.5 = 0.610 m: O'Connor-Dobbins
    (0.5, 2.0, 0.9825),
    # H > 0.61 m and H < 3.45 U^2.5 = 9.507 m: Churchill
    (1.5, 2.0, 2.369155957635),
])
def test_qual2k_rule_in_each_range(velocity, depth, expected):
    """QUAL2K manual p. 56, option "Internal" (Covar 1976)."""
    np.testing.assert_allclose(_kah(10, velocity, depth), expected, rtol=1e-10)


def test_qual2k_rule_is_the_default():
    for cls in PROCESSES:
        assert cls().hydraulic_reaeration_option == 10


def test_legacy_nsm_option_selects_by_depth_only():
    """Option 5 gives exactly the numbers of the three formulas."""
    v, d = (x.ravel() for x in np.meshgrid(
        [0.01, 0.1, 0.5, 1.0, 1.5, 3.0], [0.02, 0.3, 0.6, 0.61, 0.62, 1.0, 5.0]
    ))
    expected = np.where(
        d < 0.61, (5.32 * v ** 0.67) / (d ** 1.85),
        np.where(d > 0.61, (3.93 * v ** 0.5) / (d ** 1.5),
                 (5.026 * v) / (d ** 1.67)),
    )
    np.testing.assert_array_equal(_kah(5, v, d), expected)
    # Worked values: 1.5 m/s at 2 m, and 0.4 m/s at 0.61 m (Churchill).
    np.testing.assert_allclose(
        _kah(5, [1.5, 0.4], [2.0, 0.61]), [1.701739918439, 4.589672013090],
        rtol=1e-10,
    )


# Wind at 10 m of 3 m/s and 6 m/s, so each formula with two parts uses both.
@pytest.mark.parametrize("option, at_3, at_6", [
    (1, 7.0, 7.0),                          # user value
    (2, 2.592, 5.184),                      # 0.864 W
    (3, 0.6, 2.052),                        # 0.2 W; 0.057 W^2 above 3.5
    (4, 0.644732987909, 1.220428532746),    # 0.728 W^0.5 - 0.317 W + 0.0372 W^2
    (5, 0.597524576408, 1.862279941654),    # 0.0986 W^1.64
    (6, 0.95, 2.3),                         # 0.5 + 0.05 W^2
    (7, 0.627002392339, 0.9972),            # 0.362 W^0.5; 0.0277 W^2 above 5.5
    (8, 1.792, 5.248),                      # 0.64 + 0.128 W^2
    (9, 0.311681473830, 0.809542503932),    # 0.156 W^0.63; 0.0269 W^1.9 above 4.1
    (10, 0.2484, 0.9936),                   # 0.0276 W^2
    (11, 0.3888, 1.5552),                   # 0.0432 W^2
    (12, 0.957, 1.914),                     # 0.319 W
    (13, 1.395, 5.58),                      # 0.155 W^2
])
def test_wind_formula(option, at_3, at_6):
    result = kaw_20(7.0, _da(3.0, 6.0), option, wind_input_height=10.0)
    np.testing.assert_allclose(result, [at_3, at_6], rtol=1e-10)


def test_wind_formula_below_the_threshold_of_option_13_and_height():
    np.testing.assert_allclose(
        kaw_20(7.0, _da(1.0), 13, wind_input_height=10.0), 0.398)
    # Wind at 2 m is multiplied by (10 / 2)^0.143 = 1.258788337611.
    np.testing.assert_allclose(
        kaw_20(7.0, _da(3.0), 2), 2.592 * 1.258788337611, rtol=1e-10)


@pytest.mark.parametrize("cls", PROCESSES)
@pytest.mark.parametrize("parameters, text", [
    ({"hydraulic_reaeration_option": 12}, "hydraulic_reaeration_option is 12"),
    ({"hydraulic_reaeration_option": 0}, "hydraulic_reaeration_option is 0"),
    ({"wind_reaeration_option": 20}, "wind_reaeration_option is 20"),
])
def test_option_that_does_not_exist_raises(cls, parameters, text):
    with pytest.raises(ValueError, match=f"{cls.__name__}: {text}"):
        cls(parameters=parameters)


@pytest.mark.parametrize("option", [2, 3, 4, 5, 6, 7, 8, 9, 10])
def test_direction_of_flow_does_not_change_reaeration(option):
    forward = _kah(option, 0.4, 1.2, flow=3.0)
    reverse = _kah(option, -0.4, 1.2, flow=-3.0, slope=-0.0005,
                   shear_velocity=-0.06)
    np.testing.assert_array_equal(reverse, forward)


@pytest.mark.parametrize("option", [2, 3, 4, 5, 6, 7, 8, 9, 10])
def test_still_water_has_zero_hydraulic_reaeration(option):
    """Zero, as in the Fortran formulas, and never NaN."""
    result = _kah(option, 0.0, 1.2, flow=0.0, shear_velocity=0.0)
    np.testing.assert_array_equal(result, 0.0)


@pytest.mark.parametrize("cls", PROCESSES)
def test_wind_acts_in_still_water(cls, caplog):
    """Wanninkhof, 4 m/s at 10 m, depth 2 m, 20 C: 0.0986 * 4^1.64 / 2.

    The mean rate over the step is ``(1 - exp(-k * dt)) / dt`` times the
    difference from saturation, with k = ka for O2 and 1.034 * ka for N2.
    """
    process = cls(parameters={
        "hydraulic_reaeration_option": 6, "wind_reaeration_option": 5,
        "wind_input_height": 10.0, **({} if cls is N2 else {"SOD_20": 0.0}),
    })
    reg = _registry(depth=2.0, velocity=0.0, flow=0.0, slope=0.001, wind_speed=4.0)
    with caplog.at_level(logging.WARNING):
        process.run(TIME, reg)
    assert "no gas is exchanged" not in caplog.text
    ka = 0.0986 * 4.0 ** 1.64 / 2.0
    dt = process.time_step.total_seconds() / 86400.0
    if cls is DOX:
        np.testing.assert_allclose(
            process.atm_reaeration_rate,
            (1.0 - np.exp(-ka * dt)) / dt * (process.dox_sat - 5.0), rtol=1e-10)
    elif cls is N2:
        np.testing.assert_allclose(
            process.n2_atm_exchange_rate,
            (1.0 - np.exp(-1.034 * ka * dt)) / dt * (process.n2_sat - 10.0),
            rtol=1e-10)
    else:
        assert abs(float(process.dic_atm_exchange_rate[0])) > 0.0


@pytest.mark.parametrize("cls", PROCESSES)
def test_wet_cell_without_reaeration_warns_once(cls, caplog):
    process = cls()
    reg = _registry(3, velocity=[0.5, 0.0, 0.0], depth=[1.0, 1.0, 0.0])
    with caplog.at_level(logging.WARNING):
        for k in range(3):
            process.run(TIME + k * timedelta(minutes=5), reg)
    found = [r.getMessage() for r in caplog.records
             if "no gas is exchanged" in r.getMessage()]
    assert len(found) == 1
    assert found[0].startswith(f"{cls.__name__}:")
    assert "1 of 2 wet cells (first: cell 1)" in found[0]


@pytest.mark.parametrize("cls", PROCESSES)
@pytest.mark.parametrize("parameters, named", [
    ({}, ["velocity = 1.0 m/s"]),
    ({"hydraulic_reaeration_option": 7},
     ["velocity = 1.0 m/s", "slope = 2.0 m/m", "flow = 2.0 m3/s",
      "topwidth = 1.0 m"]),
    ({"hydraulic_reaeration_option": 9}, ["shear_velocity = 4.0 m/s"]),
    ({"hydraulic_reaeration_option": 1, "kah_20_user": 2.0,
      "wind_reaeration_option": 5}, ["wind_speed = 4.0 m/s"]),
])
def test_input_that_nobody_supplies_is_named_once(cls, parameters, named, caplog):
    """The numbers are the defaults in ``parameters/global_vars.py``."""
    process = cls(parameters=parameters)
    reg = _registry()
    with caplog.at_level(logging.WARNING):
        process.run(TIME, reg)
        process.run(TIME + timedelta(minutes=5), reg)
    found = [r.getMessage() for r in caplog.records
             if "does not supply" in r.getMessage()]
    assert len(found) == 1
    assert found[0].startswith(f"{cls.__name__}:")
    for text in named:
        assert text in found[0]


@pytest.mark.parametrize("cls", PROCESSES)
def test_supplied_input_gives_no_message(cls, caplog):
    with caplog.at_level(logging.WARNING):
        cls().run(TIME, _registry(velocity=0.3))
        cls(parameters={"velocity": 0.3}).run(TIME, _registry())
        cls(parameters={"hydraulic_reaeration_option": 1, "kah_20_user": 2.0}
            ).run(TIME, _registry())
    assert "does not supply" not in caplog.text


def test_wind_input_height_given_by_the_user_is_kept():
    class Model:
        diagnostics = None

        def has_process(self, name):
            return name == "Temperature"

        def get_process(self, name):
            return type("Temperature", (), {"wind_input_height": 5.0})()

    for cls in PROCESSES:
        given = cls(parameters={"wind_input_height": 10.0})
        given.init_process(Model(), Registry())
        assert given.wind_input_height == 10.0
        default = cls()
        default.init_process(Model(), Registry())
        assert default.wind_input_height == 5.0
