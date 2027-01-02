"""The bulk-transfer stability function of the v3 TSM against its sources.

Sources:

* HEC-RAS 4.1 User's Manual, ch. 19 (the HEC-RAS water quality TSM): latent
  and sensible heat, eqs. 19-30 and 19-31; wind function
  ``f(U) = R (a + b U^c)``, eq. 19-32, with R "set by the software to one
  unless the Use Richardson Number box has been checked"; Richardson number
  ``Ri = -g (rho_air - rho_sat) z / (rho_air u^2)``, eq. 19-33; R = 12.3 for
  Ri <= -1, (1 - 22 Ri)^0.80 for -1 < Ri < -0.01, 1 for |Ri| <= 0.01,
  (1 + 34 Ri)^-0.80 for 0.01 < Ri < 2, 0.03 for Ri >= 2; the flux
  formulations are "developed for wind measured at" the standard 2 m
  height, and a wind measured elsewhere is corrected to 2 m.
* HEC-RAS-WQ ``modTemperature.f90``: ``Richardson_option`` (default
  ``.true.``) and the guard ``if (wind_speed > 0. .and. Richardson_option)``,
  else the function is 1.
* Orlob (1983), Mathematical Modeling of Water Quality, appendix A5,
  eq. A5.9 (from TVA 1972 Report 14): the same function, with the wind and
  the air density taken at z = 2 m.

What these tests pin: the bounds and regimes of the function; that the
Richardson number is taken on the 2 m wind the transfer function uses;
the zero-wind guard; the ``use_richardson_stability`` switch; NaN
propagation; and that with wind at 2 m and no shelter the function is that of
the raw wind. At zero wind the function is 1. The Richardson number itself is
unbounded there, so the function jumps between 1 at zero wind and 12.3 or 0.03
just above it when the air and water densities differ.
"""
from __future__ import annotations

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.processes.temperature import Temperature

#: Gravity [m/s2] of HEC-RAS 4.1 UM eq. 19-33 ("G = gravity (9.806 m s-2)").
G = 9.806
#: Reference height [m] of the bulk Richardson number, the 2 m standard.
Z = 2.0


def _da(values):
    return xr.DataArray(np.asarray(values, dtype=float), dims=["c"])


def _densities_for(ri: float, wind: float, rho_air: float = 1.0):
    """rho_air and rho_sat that give a target Ri at a wind [m/s] (eq. 19-33)."""
    rho_sat = rho_air + ri * rho_air * wind**2 / (G * Z)
    return rho_air, rho_sat


def _hecras_r(ri: float) -> float:
    """R of HEC-RAS 4.1 UM eq. 19-33 text, with the exact bound values."""
    if ri <= -1.0:
        return (1.0 + 22.0) ** 0.80
    if ri < -0.01:
        return (1.0 - 22.0 * ri) ** 0.80
    if ri <= 0.01:
        return 1.0
    if ri < 2.0:
        return (1.0 + 34.0 * ri) ** -0.80
    return (1.0 + 68.0) ** -0.80


# ---------------------------------------------------------------------------
# Bounds and regimes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ri", [-5.0, -1.0, -0.5, -0.1, -0.02, -0.005, 0.0,
                                0.005, 0.02, 0.1, 0.5, 1.9, 2.0, 10.0])
def test_stability_function_regimes_match_hecras(ri):
    """Each regime of HEC-RAS 4.1 UM eq. 19-33 at a target Ri."""
    t = Temperature()
    rho_a, rho_s = _densities_for(ri, wind=1.0)
    rn, fn = t.richardson_number(_da([1.0]), density_air_sat=_da([rho_s]),
                                 density_air=_da([rho_a]))
    assert float(rn[0]) == pytest.approx(min(2.0, max(-1.0, ri)), abs=1e-12)
    assert float(fn[0]) == pytest.approx(_hecras_r(ri), rel=1e-12)


def test_stability_function_bounds_match_manual_rounding():
    """The manual's 12.3 and 0.03 are the function at Ri = -1 and 2, rounded."""
    t = Temperature()
    rho_a, rho_s = _densities_for(-3.0, wind=1.0)
    _, f_unstable = t.richardson_number(_da([1.0]), _da([rho_s]), _da([rho_a]))
    rho_a, rho_s = _densities_for(3.0, wind=1.0)
    _, f_stable = t.richardson_number(_da([1.0]), _da([rho_s]), _da([rho_a]))
    assert float(f_unstable[0]) == pytest.approx(12.3, abs=0.05)
    assert float(f_stable[0]) == pytest.approx(0.03, abs=0.005)


# ---------------------------------------------------------------------------
# Which wind
# ---------------------------------------------------------------------------


def test_wind_at_2m_without_shelter_is_used_as_given():
    """Wind at 2 m and no shelter: the function is that of the raw wind."""
    t = Temperature(use_richardson_stability=True)
    rho_a, rho_s = _densities_for(-0.2, wind=2.0)
    _, raw = t.richardson_number(_da([2.0]), _da([rho_s]), _da([rho_a]))
    used = t._stability_function(_da([2.0]), _da([rho_s]), _da([rho_a]))
    assert float(used[0]) == float(raw[0])


def test_richardson_number_taken_on_the_2m_wind():
    """wind_input_height = 10: Ri uses U2 = U10 ln(2/z0)/ln(10/z0)."""
    t = Temperature(wind_input_height=10.0, surface_z0=0.001,
                    use_richardson_stability=True)
    u10 = 2.0
    u2 = u10 * np.log(2.0 / 0.001) / np.log(10.0 / 0.001)
    rho_a, rho_s = _densities_for(-0.2, wind=u2)
    used = t._stability_function(_da([u10]), _da([rho_s]), _da([rho_a]))
    assert float(used[0]) == pytest.approx(_hecras_r(-0.2), rel=1e-12)
    _, on_raw = t.richardson_number(_da([u10]), _da([rho_s]), _da([rho_a]))
    assert float(on_raw[0]) < float(used[0])


def test_shelter_applies_to_the_richardson_number():
    """The sheltered wind is the wind of both terms (as W2's WSC is)."""
    t = Temperature(wind_shelter=0.5, use_richardson_stability=True)
    rho_a, rho_s = _densities_for(-0.2, wind=1.5)
    used = t._stability_function(_da([3.0]), _da([rho_s]), _da([rho_a]))
    assert float(used[0]) == pytest.approx(_hecras_r(-0.2), rel=1e-12)


def test_latent_heat_matches_hecras_eq_19_30_on_2m_wind():
    """flux_components latent term = eqs. 19-30 and 19-32 on the 2 m wind."""
    t = Temperature(wind_a=0.3, wind_b=1.5, wind_c=2.0,
                    wind_input_height=10.0, surface_z0=0.001,
                    wind_function_height=2.0, use_richardson_stability=True)
    tw, ta, ea, p, u10 = 12.6, 6.3, 5.9, 805.0, 2.0
    comp = t.flux_components(
        water_temperature=_da([tw]), cloudiness=_da([0.2]),
        air_temperature=_da([ta]), solar_flux=_da([0.0]),
        wind_speed=_da([u10]), atmospheric_pressure=_da([p]),
        atmospheric_vapor_pressure=_da([ea]),
        sediment_temperature=_da([5.0]), sediment_thickness=_da([1.0]))
    u2 = u10 * np.log(2.0 / 0.001) / np.log(10.0 / 0.001)
    mix = t.mixing_ratio_air(_da([ea]), _da([p]))
    rho_a = float(t.density_air(_da([p]), _da([ta]), mix)[0])
    rho_s = float(t.density_air_sat(_da([tw]), _da([p]))[0])
    ri = -G * (rho_a - rho_s) * Z / (rho_a * u2**2)
    r = _hecras_r(ri)
    lv = float(t.latent_heat_vaporization(_da([tw]))[0])
    rho_w = float(t.water_density(_da([tw]))[0])
    es = float(t.saturation_vapor_pressure(_da([tw]))[0])
    f_u = r * (0.3 + 1.5 * u2**2) / 1e6
    expected = 0.622 / p * lv * rho_w * f_u * (es - ea)
    assert float(comp["q_latent"][0]) == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------------------
# Zero wind, the switch, NaN
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ta", [0.0, 10.0, 20.0])
def test_zero_wind_gives_one(ta):
    """The Fortran guard: the function is 1 when the wind is not positive."""
    t = Temperature(use_richardson_stability=True)
    mix = t.mixing_ratio_air(_da([6.0]), _da([900.0]))
    rho_a = t.density_air(_da([900.0]), _da([ta]), mix)
    rho_s = t.density_air_sat(_da([10.0]), _da([900.0]))
    f = t._stability_function(_da([0.0]), rho_s, rho_a)
    assert float(f[0]) == 1.0


def test_function_jumps_at_zero_wind():
    """Dense air over warm water: 1 at zero wind, 12.3 just above it."""
    t = Temperature(use_richardson_stability=True)
    mix = t.mixing_ratio_air(_da([6.0]), _da([1013.0]))
    rho_a = t.density_air(_da([1013.0]), _da([10.0]), mix)
    rho_s = t.density_air_sat(_da([20.0]), _da([1013.0]))
    assert float(t._stability_function(_da([0.0]), rho_s, rho_a)[0]) == 1.0
    assert float(t._stability_function(_da([1e-3]), rho_s, rho_a)[0]) == (
        pytest.approx(23.0**0.80, rel=1e-12))


def test_switch_default_off():
    """The function is 1 by default, as in CE-QUAL-W2, also in light wind over
    water warmer than the air, where it would be 12.3."""
    t = Temperature()
    assert t.use_richardson_stability is False
    mix = t.mixing_ratio_air(_da([6.0]), _da([1013.0]))
    rho_a = t.density_air(_da([1013.0]), _da([10.0]), mix)
    rho_s = t.density_air_sat(_da([20.0]), _da([1013.0]))
    f = t._stability_function(_da([0.0, 1e-3, 2.0]), float(rho_s[0]),
                              float(rho_a[0]))
    assert f.values.tolist() == [1.0, 1.0, 1.0]


# Fluxes (W/m2) and temperature change in one 5-minute step (deg C) with the
# stability function on, the wind function at 2 m and every other argument at
# its default, except as given. They were calculated with this class, so they
# show a change of the results and are not an independent check. The five cells
# are unstable light wind, zero wind, unstable moderate wind, stable moderate
# wind and stable strong wind.
_STABILITY_ON = [
    ({}, {
        "q_latent": [
            1146.1880356003492,
            92.14644187040946,
            265.5975607384713,
            6.191779132489807,
            42.28654773879244,
        ],
        "q_sensible": [
            -572.7650657574773,
            0.0,
            -101.63168191499405,
            24.841116374113984,
            67.50733576495269,
        ],
        "q_net": [
            -1984.7109600038923,
            199.6517774690527,
            -532.6204929686168,
            705.0837931195632,
            140.9257955389186,
        ],
        "change": [
            -0.14263103074040606,
            0.07173976307741385,
            -0.01909669412385961,
            0.10150783112647663,
            0.010086856122496615,
        ],
    }),
    ({"wind_input_height": 10.0, "wind_shelter": 0.8}, {
        "q_latent": [
            1138.2053589520158,
            92.14644187040946,
            411.326262593655,
            3.034018797916834,
            20.640469481401837,
        ],
        "q_sensible": [
            -568.776018434183,
            0.0,
            -157.39519507246158,
            12.17233567728937,
            32.95097798558296,
        ],
        "q_net": [
            -1972.7392360322647,
            199.6517774690527,
            -734.1127079812679,
            695.5727727573117,
            128.0155160169395,
        ],
        "change": [
            -0.14177068413869762,
            0.07173976307741385,
            -0.026321041007302332,
            0.10013857110633007,
            0.009162794409441007,
        ],
    }),
]


@pytest.mark.parametrize("settings, expected", _STABILITY_ON,
                         ids=["wind at 2 m", "wind at 10 m, sheltered"])
def test_switch_on_gives_the_recorded_results(settings, expected):
    """The fluxes are equal to the recorded values to 1e-12, which allows only
    for the rounding of ``exp``, ``log`` and powers on different platforms.

    The recorded change is ``q_net dt / C``, with ``C = rho_w cp depth``. The
    step is that times ``(1 - exp(-x)) / x`` with ``x = K dt / C``, where K is
    taken here from a difference of ``flux_net``."""
    t = Temperature(use_richardson_stability=True, wind_function_height=2.0,
                    **settings)
    forcing = dict(
        water_temperature=_da([20.0, 20.0, 12.6, 25.0, 8.0]),
        cloudiness=_da([0.1, 0.5, 0.2, 0.0, 1.0]),
        air_temperature=_da([10.0, 20.0, 6.3, 35.0, 15.0]),
        solar_flux=_da([0.0, 400.0, 150.0, 800.0, 50.0]),
        wind_speed=_da([0.5, 0.0, 2.0, 3.0, 6.0]),
        atmospheric_pressure=_da([1013.0, 1013.0, 805.0, 1000.0, 950.0]),
        atmospheric_vapor_pressure=_da([10.0, 10.0, 5.9, 30.0, 8.0]),
        sediment_temperature=_da([15.0, 18.0, 5.0, 20.0, 10.0]),
        sediment_thickness=_da([0.1] * 5))
    result = dict(t.flux_components(**forcing))
    for name in ("q_latent", "q_sensible", "q_net"):
        np.testing.assert_allclose(result[name], expected[name], rtol=1e-12,
                                   atol=0.0, err_msg=name)

    water = forcing.pop("water_temperature")
    change = t.temperature_change(
        water_temperature=water, surface_area=_da([1.0] * 5),
        volume=_da([1.0, 0.2, 2.0, 0.5, 1.0]), **forcing)
    low, high = (t.flux_net(water_temperature=water + d, **forcing)
                 for d in (-1e-3, 1e-3))
    k = -(high - low) / 2e-3
    explicit = np.array(expected["change"])
    x = k * explicit / expected["q_net"]  # explicit / q_net = dt / C
    np.testing.assert_allclose(change, explicit * (1 - np.exp(-x)) / x,
                               rtol=1e-8)


def test_switch_off_gives_neutral_fluxes():
    """use_richardson_stability False: latent and sensible = on / R."""
    kw = dict(water_temperature=_da([12.6]), cloudiness=_da([0.2]),
              air_temperature=_da([6.3]), solar_flux=_da([0.0]),
              wind_speed=_da([2.0]), atmospheric_pressure=_da([805.0]),
              atmospheric_vapor_pressure=_da([5.9]),
              sediment_temperature=_da([5.0]),
              sediment_thickness=_da([1.0]))
    on = Temperature(wind_input_height=10.0, use_richardson_stability=True)
    off = Temperature(wind_input_height=10.0, use_richardson_stability=False)
    c_on = on.flux_components(**kw)
    c_off = off.flux_components(**kw)
    mix = on.mixing_ratio_air(kw["atmospheric_vapor_pressure"],
                              kw["atmospheric_pressure"])
    rho_a = on.density_air(kw["atmospheric_pressure"], kw["air_temperature"],
                           mix)
    rho_s = on.density_air_sat(kw["water_temperature"],
                               kw["atmospheric_pressure"])
    r = float(on._stability_function(kw["wind_speed"], rho_s, rho_a)[0])
    assert r > 1.0
    for name in ("q_latent", "q_sensible"):
        assert float(c_off[name][0]) == pytest.approx(
            float(c_on[name][0]) / r, rel=1e-12)
    for name in ("q_longwave_up", "q_longwave_down", "q_solar"):
        assert float(c_off[name][0]) == float(c_on[name][0])


@pytest.mark.parametrize("switch", [True, False])
def test_nan_wind_stays_nan(switch):
    t = Temperature(use_richardson_stability=switch)
    comp = t.flux_components(
        water_temperature=_da([12.0]), cloudiness=_da([0.2]),
        air_temperature=_da([6.0]), solar_flux=_da([0.0]),
        wind_speed=_da([np.nan]), atmospheric_pressure=_da([900.0]),
        atmospheric_vapor_pressure=_da([5.0]),
        sediment_temperature=_da([5.0]), sediment_thickness=_da([1.0]))
    assert np.isnan(float(comp["q_latent"][0]))
    assert np.isnan(float(comp["q_sensible"][0]))


def test_equilibrium_temperature_uses_the_same_function():
    """Off: T_eq is the root of the neutral budget."""
    kw = dict(cloudiness=_da([0.2]), air_temperature=_da([6.0]),
              solar_flux=_da([150.0]), wind_speed=_da([2.0]),
              atmospheric_pressure=_da([805.0]),
              atmospheric_vapor_pressure=_da([5.0]),
              sediment_temperature=_da([5.0]),
              sediment_thickness=_da([1.0]))
    off = Temperature(wind_input_height=10.0, use_richardson_stability=False,
                      use_sediment_temperature=False)
    teq = off.equilibrium_temperature(**kw)
    comp = off.flux_components(water_temperature=teq,
                               **{k: v for k, v in kw.items()})
    assert abs(float(comp["q_net"][0])) < 1.0
