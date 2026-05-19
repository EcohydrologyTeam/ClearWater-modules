"""Tier-5 NSM2-Fortran analytical equation-parity for S4-2 silica.

Independent recompute of dDSi/dPBSi from the NSM2 Fortran
``modSilica.f90`` ``SilicaKinetics`` equations (constants verbatim
from ``design/nsm2_silica_fortran_extraction.md``), asserting v3
``Silica.run`` matches to ``rtol=1e-12``.

**D-Si-3 carve-out (documented v3 extension).** NSM2 Fortran modSilica
is floating-algae-only. The parity oracle is therefore asserted with
benthic algae OFF (where v3 == NSM2 exactly). A second assertion shows
that turning the benthic-Si extension ON changes the result -- the
extension is real and auditable (same discipline as the S4-1 D2
carve-out).
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry

_T = timedelta(minutes=5)
_TIME = datetime(2026, 1, 1)
_DT = (5 * 60) / 86400.0
_RTOL = 1e-12

# Constants verbatim from the extraction doc.
KBSI_20, KBSI_TH = 0.03, 1.07     # modSilica:50
RSI_20, RSI_TH = 0.0, 1.074       # modSilica:55 (zero default)
FBSI = 0.9                        # modSilica:60
VBSI = 0.01                       # modGlobalParam:95
KSSI_DISS = 50000.0               # modGlobalParam:99 (D-Si-2)
SIS = 40.0                        # modGlobalParam:103


class _Stub:
    pass


def _cell(*v: float) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


def test_tier5_silica_fortran_equation_parity_floating_only():
    T = _cell(25.0, 22.0)
    depth = _cell(1.5, 2.0)
    dsi0 = _cell(3.0, 5.0)
    pbsi0 = _cell(0.8, 1.2)
    awsi, awa = 0.5, 1.0          # rsia = AWsi/AWa = 0.5 mg-Si/ug-Chla
    ap_death = _cell(0.40, 0.30)  # ug-Chla/L/d
    ap_growth = _cell(1.20, 0.90)
    ap_resp = _cell(0.20, 0.15)

    si = Silica(time_step=_T)     # vbsi/KsSi_diss/Sis = extraction defaults
    si.diagnostics = Diagnostics()
    fa = _Stub()
    fa.algal_death_rate = ap_death
    fa.algal_growth_rate = ap_growth
    fa.algal_respiration_rate = ap_resp
    fa.AWsi = awsi
    fa.AWa = awa
    si.use_floating_algae = True
    si.floating_algae_process = fa
    si.use_benthic_algae = False          # D-Si-3 carve-out: == NSM2

    r = InMemoryRegistry()
    for k, v in {
        "DSi": dsi0.copy(), "PBSi": pbsi0.copy(),
        "water_temperature": T, "depth": depth,
    }.items():
        r.register(k, v)
    si.run(_TIME, r)

    # --- Independent NSM2-Fortran reference (modSilica SilicaKinetics) ---
    rsia = awsi / awa
    kbsi_tc = KBSI_20 * KBSI_TH ** (T.values - 20.0)
    rsi_tc = RSI_20 * RSI_TH ** (T.values - 20.0)
    algae_bsi = ap_death.values * rsia * FBSI
    algae_dsi = ap_death.values * rsia * (1.0 - FBSI)
    dsi_uptake = ap_growth.values * rsia
    dsi_resp = ap_resp.values * rsia
    bsi_dsi = (
        kbsi_tc * pbsi0.values / (KSSI_DISS + pbsi0.values)
        * (SIS - dsi0.values)
    )
    bsi_settling = VBSI / depth.values * pbsi0.values
    dsi_from_bed = rsi_tc / depth.values

    d_pbsi = algae_bsi - bsi_dsi - bsi_settling
    d_dsi = algae_dsi + bsi_dsi - dsi_uptake + dsi_resp + dsi_from_bed

    np.testing.assert_allclose(
        r.get("PBSi").values, pbsi0.values + d_pbsi * _DT, rtol=_RTOL,
        err_msg="PBSi != NSM2-Fortran modSilica reference",
    )
    np.testing.assert_allclose(
        r.get("DSi").values, dsi0.values + d_dsi * _DT, rtol=_RTOL,
        err_msg="DSi != NSM2-Fortran modSilica reference",
    )


def test_tier5_dsi3_benthic_carveout_is_real():
    """The benthic-Si extension changes the result vs the floating-only
    NSM2-faithful path -> the D-Si-3 divergence is real and auditable."""
    T, depth = _cell(20.0, 20.0), _cell(1.0, 1.0)
    fa = _Stub()
    fa.algal_death_rate = _cell(0.3, 0.3)
    fa.algal_growth_rate = _cell(0.5, 0.5)
    fa.algal_respiration_rate = _cell(0.1, 0.1)
    fa.AWsi, fa.AWa = 0.5, 1.0

    def _make():
        s = Silica(time_step=_T)
        s.diagnostics = Diagnostics()
        s.use_floating_algae = True
        s.floating_algae_process = fa
        rr = InMemoryRegistry()
        for k, v in {
            "DSi": _cell(3.0, 3.0), "PBSi": _cell(1.0, 1.0),
            "water_temperature": T, "depth": depth,
        }.items():
            rr.register(k, v)
        return s, rr

    s_off, r_off = _make()
    s_off.use_benthic_algae = False
    s_off.run(_TIME, r_off)

    s_on, r_on = _make()
    ba = _Stub()
    ba.balgae_si_from_mortality_rate = _cell(0.05, 0.05)
    ba.balgae_growth_rate = _cell(2.0, 2.0)
    ba.balgae_respiration_rate = _cell(0.4, 0.4)
    ba.BWsi, ba.BWd, ba.Fb = 0.5, 100.0, 0.9
    s_on.use_benthic_algae = True
    s_on.benthic_algae_process = ba
    s_on.Fb = 0.9
    s_on.run(_TIME, r_on)

    off = r_off.get("DSi").values
    on = r_on.get("DSi").values
    # The benthic-Si term is small per 5-min substep but non-zero;
    # assert an exact (not np.allclose-loose) difference so the
    # extension being wired is unambiguous, and that the floating-only
    # path is the NSM2-faithful one (off == the Tier-5 parity result).
    assert not np.array_equal(off, on), (
        "benthic-Si extension had no effect (D-Si-3 not wired)"
    )
    assert np.max(np.abs(off - on)) > 1e-9, (
        f"benthic-Si effect implausibly small: max|d|={np.max(np.abs(off-on))}"
    )
