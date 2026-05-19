"""S4-4 tests: NSM2 methane (CH4) + sulfide (HxS).

* Tier-5: MethaneSulfide.run reproduces the NSM2 Fortran
  ``modMethaneSulfide`` CH4Kinetics / HxSKinetics equations to
  rtol=1e-12 (ka_tc from the shared reaeration util is a given; the
  CH4/HxS kinetic composition is the unit under test).
* fh2s: NSM2 piecewise-cubic; lagged solver pH else 0.5.
* Gating: use_CH4/use_HxS default False -> process is a no-op / not
  in the demo -> bit-identical to 9e3d157.
* Demo: use_CH4=use_HxS=True coupled run is finite; H2S diagnostic
  present; default demo has no CH4/HxS variables.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.processes.methane_sulfide import MethaneSulfide
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import Diagnostics
from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo

from .conftest import InMemoryRegistry

_T = timedelta(minutes=5)
_TIME = datetime(2026, 1, 1)
_DT = (5 * 60) / 86400.0


def _cell(*v: float) -> xr.DataArray:
    return xr.DataArray(np.array(v, dtype=float), dims=("cell",))


def _registry(extra: dict) -> InMemoryRegistry:
    r = InMemoryRegistry()
    base = {
        "water_temperature": _cell(22.0, 26.0),
        "depth": _cell(1.5, 2.0),
        "oxygen_dissolved": _cell(6.0, 4.0),
    }
    base.update(extra)
    for k, v in base.items():
        r.register(k, v)
    return r


def test_tier5_ch4_hxs_nsm2_equation_parity():
    """Independent NSM2 modMethaneSulfide reference for one substep."""
    ch40 = _cell(0.20, 0.35)
    hxs0 = _cell(0.10, 0.18)
    ph = _cell(6.5, 8.0)

    m = MethaneSulfide(
        parameters={"use_CH4": True, "use_HxS": True}, time_step=_T
    )
    m.diagnostics = Diagnostics()
    r = _registry({"CH4": ch40.copy(), "HxS": hxs0.copy(), "pH": ph})
    t_c = r.get("water_temperature")
    depth = r.get("depth")
    dox = r.get("oxygen_dissolved")
    ka = m._ka_tc(t_c, depth)              # shared util (a given)
    fh2s = m._fh2s(ph, hxs0)
    m.run(_TIME, r)

    kch4_tc = arrhenius_correction(t_c, m.kch4_20, m.kch4_theta)
    rch4_tc = arrhenius_correction(t_c, m.rch4_20, m.rch4_theta)
    khs_tc = arrhenius_correction(t_c, m.khs_20, m.khs_theta)
    rh2s_tc = arrhenius_correction(t_c, m.rh2s_20, m.rh2s_theta)

    ch4_atm = ka * m.ch4_gas_factor * ch40
    ch4_ox = dox / (m.KsOch4 + dox) * kch4_tc * ch40
    d_ch4 = -ch4_atm - ch4_ox + rch4_tc / depth
    h2s_atm = ka * m.h2s_gas_factor * hxs0 * fh2s
    hs_ox = dox / (m.KsOhs + dox) * khs_tc * hxs0 * (1.0 - fh2s)
    d_hxs = -h2s_atm - hs_ox + rh2s_tc / depth

    np.testing.assert_allclose(
        r.get("CH4").values, (ch40 + d_ch4 * _DT).values, rtol=1e-12
    )
    np.testing.assert_allclose(
        r.get("HxS").values, (hxs0 + d_hxs * _DT).values, rtol=1e-12
    )
    # O2-equivalent oxidation caches -> DOX sink (D-MS-2): direct.
    np.testing.assert_allclose(
        np.asarray(m.ch4_oxidation_rate), ch4_ox.values, rtol=1e-12
    )
    np.testing.assert_allclose(
        np.asarray(m.hs_oxidation_rate), hs_ox.values, rtol=1e-12
    )
    # Derived H2S diagnostic = fh2s * HxS_new.
    np.testing.assert_allclose(
        np.asarray(m.h2s),
        (fh2s * r.get("HxS")).values,
        rtol=1e-12,
    )


def test_fh2s_piecewise_and_pH_fallback():
    m = MethaneSulfide(parameters={"use_HxS": True}, time_step=_T)
    tmpl = _cell(1.0)
    # NSM2 ComputeFH2S piecewise: pH<5 ->1; pH 5-7 cubic; 7-9 cubic;
    # >9 ->0; monotone non-increasing across the range.
    assert float(m._fh2s(_cell(4.0), tmpl)[0]) == 1.0
    assert float(m._fh2s(_cell(10.0), tmpl)[0]) == 0.0
    f6 = float(m._fh2s(_cell(6.0), tmpl)[0])
    f8 = float(m._fh2s(_cell(8.0), tmpl)[0])
    assert 0.0 < f8 < f6 < 1.0
    # No solver pH -> NSM2 not-use_Alk fallback 0.5.
    assert m._fh2s(None, 1.0) == 0.5


def test_gating_default_off_is_inert():
    """use_CH4=use_HxS=False: run() reads/writes nothing (even if
    CH4/HxS happen to be in the registry) -> the demo default has no
    CH4/HxS variables -> bit-identical discipline."""
    m = MethaneSulfide()  # both flags default False
    m.diagnostics = Diagnostics()
    r = _registry({"CH4": _cell(1.0, 1.0), "HxS": _cell(1.0, 1.0)})
    m.run(_TIME, r)
    # Untouched (no kinetics applied when both flags off).
    np.testing.assert_array_equal(r.get("CH4").values, [1.0, 1.0])
    np.testing.assert_array_equal(r.get("HxS").values, [1.0, 1.0])

    d_off = build_nsm1_demo()
    assert "CH4" not in d_off.registry.keys()
    assert "HxS" not in d_off.registry.keys()
    assert "MethaneSulfide" not in [
        type(p).__name__ for p in d_off.processes
    ]


def test_demo_ch4_hxs_run_stable():
    """Coupled use_CH4=use_HxS=True: MethaneSulfide is in the firing
    order after Carbon, before DOX; CH4/HxS + H2S finite over 60
    substeps."""
    demo = build_nsm1_demo(use_CH4=True, use_HxS=True)
    names = [type(p).__name__ for p in demo.processes]
    assert "MethaneSulfide" in names
    assert names.index("MethaneSulfide") > names.index("Carbon")
    assert names.index("MethaneSulfide") < names.index("DOX")

    demo.run(datetime(2026, 1, 1), n_steps=60)
    for v in ("CH4", "HxS"):
        assert v in demo.registry.keys()
    for name in demo.registry.keys():
        assert np.isfinite(demo.registry.get(name).values).all(), (
            f"{name!r} non-finite after 60 CH4/HxS substeps"
        )
    # CH4-only and HxS-only single-flag runs also build & run.
    build_nsm1_demo(use_CH4=True).run(datetime(2026, 1, 1), n_steps=10)
    build_nsm1_demo(use_HxS=True).run(datetime(2026, 1, 1), n_steps=10)
