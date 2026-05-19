"""S4-5 composite NSM2-Fortran equation-parity (Tier-5, D-INT-1).

D-INT-1 (locked 2026-05-18): the "Fortran NSM2 -> v3 regression on a
representative river reach" is an **analytical equation-parity**
composite (the S4-1 Tier-5 precedent), not a Fortran build/run.

The per-subsystem Tier-5 tests (``test_multipool_fortran_parity_tier5``,
``test_silica_fortran_parity_tier5``, ``test_methane_sulfide``) already
validate each kinetic in isolation. This composite's distinct value:
run all S4 subsystems **together** in one coupled reach -- shared
registry, Section-5 sub-order, real cross-process handles wired via
``init_process`` -- advance **one** substep, then independently
recompute the one-substep delta of a representative state per subsystem
from the NSM2 Fortran equations (constants read off the processes
themselves, cited to the extraction docs) and assert v3 matches to
``rtol = 1e-12``. I.e. integration does not corrupt per-process
equation fidelity.

Representative states (each self-contained at one substep with no algae
wired -> the algal-death fan-out terms are identically zero):

* Carbon  ``RPOC``  -- RPOC hydrolysis + refractory settling.
* Nitrogen ``RPON`` -- RPON hydrolysis + refractory settling.
* Phosphorus ``RPOP`` -- RPOP hydrolysis + refractory settling.
* Silica  ``PBSi``/``DSi`` -- reversible BSi<->DSi + settling.
* MethaneSulfide ``CH4`` -- atmospheric degassing + DO-limited
  oxidation (``ka_tc`` from the shared reaeration util is taken as a
  given, the established Tier-5 carve-out).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.processes.methane_sulfide import MethaneSulfide
from clearwater_modules_v3.examples.nsm1_demo_setup import _DemoModel
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_DT = timedelta(minutes=5)
_DT_DAYS = (5 * 60) / 86400.0
_T0 = datetime(2026, 1, 1)
_RTOL = 1e-12


def _da(v: list[float]) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims="cell")


def _registry() -> InMemoryRegistry:
    r = InMemoryRegistry()
    st = {
        "water_temperature": _da([19.0, 23.0, 27.0]),
        "depth": _da([1.6, 2.0, 2.4]),
        "oxygen_dissolved": _da([8.0, 6.5, 5.0]),
        "pH": _da([6.8, 7.4, 8.0]),
        "RPOC": _da([1.10, 1.30, 1.50]),
        "LPOC": _da([0.80, 0.90, 1.00]),
        "RDOC": _da([0.50, 0.60, 0.70]),
        "LDOC": _da([1.40, 1.55, 1.70]),
        "dic": _da([3.0, 3.3, 3.6]),
        "RPON": _da([0.42, 0.48, 0.54]),
        "LPON": _da([0.30, 0.34, 0.38]),
        "DON": _da([0.18, 0.21, 0.24]),
        "ammonium": _da([0.22, 0.28, 0.34]),
        "nitrate": _da([0.50, 0.58, 0.66]),
        "RPOP": _da([0.060, 0.068, 0.076]),
        "LPOP": _da([0.050, 0.056, 0.062]),
        "DOP": _da([0.020, 0.023, 0.026]),
        "tip": _da([0.030, 0.035, 0.040]),
        "DSi": _da([2.0, 2.4, 2.8]),
        "PBSi": _da([0.50, 0.58, 0.66]),
        "CH4": _da([0.20, 0.28, 0.36]),
        "HxS": _da([0.10, 0.13, 0.16]),
    }
    for k, v in st.items():
        r.register(k, v)
    return r


def test_s4_5_composite_nsm2_equation_parity_one_coupled_substep():
    registry = _registry()
    # Snapshot the substep-start state (the oracle inputs).
    t_c = registry.get("water_temperature").values
    depth = registry.get("depth").values
    dox = registry.get("oxygen_dissolved").values
    rpoc0 = registry.get("RPOC").values.copy()
    rpon0 = registry.get("RPON").values.copy()
    rpop0 = registry.get("RPOP").values.copy()
    pbsi0 = registry.get("PBSi").values.copy()
    dsi0 = registry.get("DSi").values.copy()
    ch40 = registry.get("CH4").values.copy()

    carbon = Carbon(parameters={"multipool_om": True}, time_step=_DT)
    nitrogen = Nitrogen(parameters={"multipool_om": True}, time_step=_DT)
    phosphorus = Phosphorus(parameters={"multipool_om": True}, time_step=_DT)
    silica = Silica(time_step=_DT)
    ms = MethaneSulfide(
        parameters={"use_CH4": True, "use_HxS": True}, time_step=_DT
    )
    # Section-5 OM sub-order: N -> P -> Si -> Carbon -> Methane-Sulfide.
    processes = [nitrogen, phosphorus, silica, carbon, ms]
    model = _DemoModel(processes)
    diag = Diagnostics()
    model.diagnostics = diag
    for p in processes:
        p.diagnostics = diag
        p.init_process(model, registry)
    # No algae/POM wired -> the algal-death fan-out terms vanish, so the
    # representative particulate equations are self-contained.
    assert not carbon.use_floating_algae and not carbon.use_benthic_algae

    # ka_tc for the CH4 degassing term -- shared reaeration util taken
    # as a given (the established Tier-5 carve-out).
    ka_tc = np.asarray(ms._ka_tc(
        registry.get("water_temperature"), registry.get("depth")
    ), dtype=float)

    for p in processes:
        p.run(_T0, registry)

    # --- Independent NSM2 one-substep oracle (constants off the procs) ---
    # Refractory particulate pools: dX = -(k_hyd_tc + vsr/depth) * X.
    krpoc = arrhenius_correction(t_c, carbon.krpoc_20, carbon.krpoc_theta)
    d_rpoc = -(krpoc + carbon.vsr / depth) * rpoc0
    krpon = arrhenius_correction(t_c, nitrogen.krpon_20, nitrogen.krpon_theta)
    d_rpon = -(krpon + nitrogen.vsr / depth) * rpon0
    krpop = arrhenius_correction(
        t_c, phosphorus.krpop_20, phosphorus.krpop_theta
    )
    d_rpop = -(krpop + phosphorus.vsr / depth) * rpop0

    # Silica reversible BSi<->DSi (algae terms 0; rsi_20=0 -> no bed).
    kbsi_tc = arrhenius_correction(t_c, silica.kbsi_20, silica.kbsi_theta)
    rsi_tc = arrhenius_correction(t_c, silica.rsi_20, silica.rsi_theta)
    bsi_dsi = (
        kbsi_tc * pbsi0 / (silica.KsSi_diss + pbsi0) * (silica.Sis - dsi0)
    )
    bsi_settling = silica.vbsi / depth * pbsi0
    dsi_from_bed = rsi_tc / depth
    d_pbsi = -bsi_dsi - bsi_settling
    d_dsi = bsi_dsi + dsi_from_bed

    # CH4: -CH4_Atm - CH4_Ox + rch4_tc/depth (rch4_20=0 -> bed term 0).
    kch4_tc = arrhenius_correction(t_c, ms.kch4_20, ms.kch4_theta)
    rch4_tc = arrhenius_correction(t_c, ms.rch4_20, ms.rch4_theta)
    ch4_atm = ka_tc * ms.ch4_gas_factor * ch40
    ch4_ox = dox / (ms.KsOch4 + dox) * kch4_tc * ch40
    d_ch4 = -ch4_atm - ch4_ox + rch4_tc / depth

    np.testing.assert_allclose(
        registry.get("RPOC").values, rpoc0 + d_rpoc * _DT_DAYS,
        rtol=_RTOL, err_msg="RPOC != NSM2 modCarbon one-substep oracle")
    np.testing.assert_allclose(
        registry.get("RPON").values, rpon0 + d_rpon * _DT_DAYS,
        rtol=_RTOL, err_msg="RPON != NSM2 modNitrogen one-substep oracle")
    np.testing.assert_allclose(
        registry.get("RPOP").values, rpop0 + d_rpop * _DT_DAYS,
        rtol=_RTOL, err_msg="RPOP != NSM2 modPhosphorus one-substep oracle")
    np.testing.assert_allclose(
        registry.get("PBSi").values, pbsi0 + d_pbsi * _DT_DAYS,
        rtol=_RTOL, err_msg="PBSi != NSM2 modSilica one-substep oracle")
    np.testing.assert_allclose(
        registry.get("DSi").values, dsi0 + d_dsi * _DT_DAYS,
        rtol=_RTOL, err_msg="DSi != NSM2 modSilica one-substep oracle")
    np.testing.assert_allclose(
        registry.get("CH4").values, ch40 + d_ch4 * _DT_DAYS,
        rtol=_RTOL, err_msg="CH4 != NSM2 modMethaneSulfide one-substep oracle")

    # Coupled run was genuinely active (guard against a vacuous pass).
    assert np.all(registry.get("RPOC").values < rpoc0)
    assert np.all(registry.get("CH4").values < ch40)
    assert diag.clip_events == {}, f"unexpected clips: {diag.clip_events}"
