"""Tier 5 NSM2-Fortran analytical equation-parity for the Step-4
multi-pool organic-matter kinetics (``multipool_om=true``).

This is the *analytical* Tier-5: rather than building and running the
NSM2 Fortran, each test computes the expected one-substep pool deltas
**independently** from the NSM2 Fortran governing equations as
transcribed verbatim in
``design/nsm2_multipool_om_fortran_extraction.md`` (the authoritative
V&V transcription of ``modCarbon.f90`` / ``modNitrogen.f90`` /
``modPhosphorus.f90``), then asserts that v3's ``_run_multipool``
reproduces them to ``rtol=1e-12``.

The reference constants are hardcoded here *with extraction-doc
citations* so this module is a true independent oracle: it pins v3 to
the NSM2 Fortran values and catches any silent drift in either the
parameter table or the kinetics.

Arrhenius form (van't Hoff, ``utils/conversions.py``):
``k(T) = k20 * theta ** (T - 20)``.

**D2 carve-out (documented deliberate divergence).** The NSM2 Fortran
routes RPOC hydrolysis to **LDOC** (``modCarbon.f90``); v3 routes it to
**RDOC** (CE-QUAL-W2-consistent reactivity-class preservation;
extraction §8-D2). The carbon test asserts v3 against the *D2-corrected*
reference for the RDOC/LDOC budgets and additionally asserts that v3
deviates from the *raw-Fortran* routing exactly by the ``rpoc_hyd``
term -- making the carve-out auditable. N and P have a single dissolved
pool, so no D2-style divergence.

All non-OM couplings (algae, POM, CBOD, sediment, atmospheric
exchange, nitrification, denitrification, sediment release, TIP
settling) are switched off so each test isolates the new multi-pool
hydrolysis / DO-Monod mineralization / particulate settling kinetics.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_T = timedelta(minutes=5)
_TIME = datetime(2026, 1, 1)
_DT_DAYS = (5 * 60) / 86400.0
_TEMP = 25.0          # != 20 so the Arrhenius correction is exercised
_DEPTH = 2.0
_RTOL = 1e-12


def _cell(*v: float) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


def _arr(k20: float, theta: float) -> float:
    return k20 * theta ** (_TEMP - 20.0)


def _registry(extra: dict) -> InMemoryRegistry:
    r = InMemoryRegistry()
    base = {
        "water_temperature": _cell(_TEMP, _TEMP),
        "depth": _cell(_DEPTH, _DEPTH),
    }
    base.update(extra)
    for k, v in base.items():
        r.register(k, v)
    return r


# ---------------------------------------------------------------------------
# Carbon: RPOC/LPOC/RDOC/LDOC + DIC  (extraction §2-5; D2 + D4)
# ---------------------------------------------------------------------------


def test_tier5_carbon_multipool_fortran_equation_parity():
    # Extraction-doc constants (modCarbon.f90; parameters/carbon.py).
    KRPOC_20, KRPOC_TH = 0.0025, 1.047   # §2 modCarbon:110
    KLPOC_20, KLPOC_TH = 0.075, 1.047    # §2 modCarbon:114
    KRDOC_20, KRDOC_TH = 0.0025, 1.047   # §3 modCarbon:118
    KLDOC_20, KLDOC_TH = 0.05, 1.047     # §3 modCarbon:122
    KS_OXMC = 1.0                        # §3 shared FOxmc
    VSR = VSL = 0.01                     # §4 modGlobalParam:79-85

    dox = 6.0
    rpoc0, lpoc0 = _cell(3.0, 4.0), _cell(1.0, 1.5)
    rdoc0, ldoc0 = _cell(0.5, 0.7), _cell(0.6, 0.9)
    dic0 = _cell(1.0, 1.2)

    c = Carbon(
        parameters={
            "multipool_om": True, "vsr": VSR, "vsl": VSL,
            "kah_20_user": 0.0, "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1, "wind_reaeration_option": 1,
            "JDIC": 0.0, "use_SedFlux": False,
            "use_Balgae": False, "use_POM": False,
        },
        time_step=_T,
    )
    c.use_floating_algae = False
    c.use_benthic_algae = False
    c.use_pom = False
    c.use_dox = False
    c.use_cbod = False
    c.use_nitrogen = False
    c.nitrogen_process = None
    c.diagnostics = Diagnostics()
    r = _registry({
        "RPOC": rpoc0, "LPOC": lpoc0, "RDOC": rdoc0, "LDOC": ldoc0,
        "dic": dic0, "oxygen_dissolved": _cell(dox, dox),
    })
    c.run(_TIME, r)

    # --- Independent NSM2-Fortran reference (extraction §2-5) ---
    rpoc0n, lpoc0n = rpoc0.values, lpoc0.values
    rdoc0n, ldoc0n = rdoc0.values, ldoc0.values
    dic0n = dic0.values
    krpoc = _arr(KRPOC_20, KRPOC_TH)
    klpoc = _arr(KLPOC_20, KLPOC_TH)
    krdoc = _arr(KRDOC_20, KRDOC_TH)
    kldoc = _arr(KLDOC_20, KLDOC_TH)
    f_oxmc = dox / (KS_OXMC + dox)
    rpoc_hyd = krpoc * rpoc0n
    lpoc_hyd = klpoc * lpoc0n
    rdoc_min = f_oxmc * krdoc * rdoc0n
    ldoc_min = f_oxmc * kldoc * ldoc0n
    rpoc_set = VSR / _DEPTH * rpoc0n
    lpoc_set = VSL / _DEPTH * lpoc0n

    d_rpoc = -rpoc_hyd - rpoc_set
    d_lpoc = -lpoc_hyd - lpoc_set
    d_rdoc = rpoc_hyd - rdoc_min          # D2: RPOC_hyd -> RDOC (v3-correct)
    d_ldoc = lpoc_hyd - ldoc_min
    d_dic = rdoc_min + ldoc_min           # D4: mg-C/L/d, NO /12000

    np.testing.assert_allclose(
        r.get("RPOC").values, rpoc0n + d_rpoc * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("LPOC").values, lpoc0n + d_lpoc * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("RDOC").values, rdoc0n + d_rdoc * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("LDOC").values, ldoc0n + d_ldoc * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("dic").values, dic0n + d_dic * _DT_DAYS, rtol=_RTOL)

    # --- D2 carve-out is real & auditable: the raw NSM2 Fortran routes
    # RPOC hydrolysis to LDOC. v3's RDOC/LDOC must match the D2-corrected
    # budget and NOT the raw-Fortran budget (difference == rpoc_hyd term).
    fortran_raw_d_rdoc = -rdoc_min                     # no RPOC_hyd inflow
    fortran_raw_d_ldoc = lpoc_hyd + rpoc_hyd - ldoc_min  # RPOC_hyd -> LDOC
    rdoc_v3 = (r.get("RDOC").values - rdoc0n) / _DT_DAYS
    ldoc_v3 = (r.get("LDOC").values - ldoc0n) / _DT_DAYS
    assert np.all(np.abs(rdoc_v3 - fortran_raw_d_rdoc) > 1e-9)
    assert np.all(np.abs(ldoc_v3 - fortran_raw_d_ldoc) > 1e-9)
    np.testing.assert_allclose(
        rdoc_v3 - fortran_raw_d_rdoc, rpoc_hyd, rtol=1e-9)
    np.testing.assert_allclose(
        fortran_raw_d_ldoc - ldoc_v3, rpoc_hyd, rtol=1e-9)


# ---------------------------------------------------------------------------
# Nitrogen: RPON/LPON/DON + NH4  (extraction §2-5; no D2 for N)
# ---------------------------------------------------------------------------


def test_tier5_nitrogen_multipool_fortran_equation_parity():
    KRPON_20, KRPON_TH = 0.001, 1.02     # §2 modNitrogen:108
    KLPON_20, KLPON_TH = 0.08, 1.02      # §2 modNitrogen:112
    KDON_20, KDON_TH = 0.018, 1.02       # §3 modNitrogen:116
    KS_OXMN = 0.5                        # §3 modNitrogen:147
    VSR = VSL = 0.01

    dox = 7.0
    nh40, no30 = _cell(0.05, 0.08), _cell(5.0, 4.0)
    rpon0, lpon0, don0 = _cell(0.8, 0.9), _cell(0.6, 0.5), _cell(0.2, 0.3)

    n = Nitrogen(
        parameters={
            "multipool_om": True, "knit_20": 0.0, "kdnit_20": 0.0,
            "kdnit_theta": 1.0, "vsr": VSR, "vsl": VSL,
            "rnh4_20": 0.0, "vno3_20": 0.0,
        },
        time_step=_T,
    )
    n.use_nitrate = True
    n.use_ammonium = True
    n.use_floating_algae = False
    n.use_benthic_algae = False
    n.floating_algae_process = None
    n.benthic_algae_process = None
    n.diagnostics = Diagnostics()
    r = _registry({
        "ammonium": nh40, "nitrate": no30,
        "RPON": rpon0, "LPON": lpon0, "DON": don0,
        "oxygen_dissolved": _cell(dox, dox),
    })
    n.run(_TIME, r)

    krpon = _arr(KRPON_20, KRPON_TH)
    klpon = _arr(KLPON_20, KLPON_TH)
    kdon = _arr(KDON_20, KDON_TH)
    f_oxmn = dox / (KS_OXMN + dox)
    rpon_hyd = krpon * rpon0.values
    lpon_hyd = klpon * lpon0.values
    don_min = f_oxmn * kdon * don0.values
    rpon_set = VSR / _DEPTH * rpon0.values
    lpon_set = VSL / _DEPTH * lpon0.values

    d_rpon = -rpon_hyd - rpon_set
    d_lpon = -lpon_hyd - lpon_set
    d_don = rpon_hyd + lpon_hyd - don_min
    d_nh4 = don_min                       # nitrification/denit/bed all off
    d_no3 = 0.0

    np.testing.assert_allclose(
        r.get("RPON").values, rpon0.values + d_rpon * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("LPON").values, lpon0.values + d_lpon * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("DON").values, don0.values + d_don * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("ammonium").values, nh40.values + d_nh4 * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("nitrate").values, no30.values + d_no3 * _DT_DAYS, rtol=_RTOL)


# ---------------------------------------------------------------------------
# Phosphorus: RPOP/LPOP/DOP + TIP  (extraction §2-5; no D2 for P)
# ---------------------------------------------------------------------------


def test_tier5_phosphorus_multipool_fortran_equation_parity():
    KRPOP_20, KRPOP_TH = 0.001, 1.07     # §2 modPhosphorus:88
    KLPOP_20, KLPOP_TH = 0.1, 1.07       # §2 modPhosphorus:92
    KDOP_20, KDOP_TH = 0.22, 1.08        # §3 modPhosphorus:96
    KS_OXMP = 1.0                        # §3 modPhosphorus:114
    VSR = VSL = 0.01

    dox = 8.0
    tip0 = _cell(0.07, 0.09)
    rpop0, lpop0, dop0 = _cell(0.12, 0.10), _cell(0.10, 0.08), _cell(0.02, 0.03)

    p = Phosphorus(
        parameters={
            "multipool_om": True, "vsr": VSR, "vsl": VSL,
            "rpo4_20": 0.0, "kdpo4": 0.0,
        },
        time_step=_T,
    )
    p.use_floating_algae = False
    p.use_benthic_algae = False
    p.floating_algae_process = None
    p.benthic_algae_process = None
    p.diagnostics = Diagnostics()
    r = _registry({
        "tip": tip0, "RPOP": rpop0, "LPOP": lpop0, "DOP": dop0,
        "oxygen_dissolved": _cell(dox, dox),
    })
    p.run(_TIME, r)

    krpop = _arr(KRPOP_20, KRPOP_TH)
    klpop = _arr(KLPOP_20, KLPOP_TH)
    kdop = _arr(KDOP_20, KDOP_TH)
    f_oxmp = dox / (KS_OXMP + dox)
    rpop_hyd = krpop * rpop0.values
    lpop_hyd = klpop * lpop0.values
    dop_min = f_oxmp * kdop * dop0.values
    rpop_set = VSR / _DEPTH * rpop0.values
    lpop_set = VSL / _DEPTH * lpop0.values

    d_rpop = -rpop_hyd - rpop_set
    d_lpop = -lpop_hyd - lpop_set
    d_dop = rpop_hyd + lpop_hyd - dop_min
    d_tip = dop_min                       # bed release off; TIP settling 0 (fdp=1)

    np.testing.assert_allclose(
        r.get("RPOP").values, rpop0.values + d_rpop * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("LPOP").values, lpop0.values + d_lpop * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("DOP").values, dop0.values + d_dop * _DT_DAYS, rtol=_RTOL)
    np.testing.assert_allclose(
        r.get("tip").values, tip0.values + d_tip * _DT_DAYS, rtol=_RTOL)
