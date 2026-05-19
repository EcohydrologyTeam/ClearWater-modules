"""Step-1 multi-group consumer-collapse tests (multi-group spec §3.3, Q3).

``collapse_groups`` is the single audited collapse point: identity on
scalars / ``(cell,)`` arrays (the nal=1 bit-identical path) and a sum
over ``algae_group``/``balgae_group`` otherwise. The consumer-boundary
checks confirm 2-group-identical == 1-group-doubled, including the
R4-sensitive per-group-fraction path in Nitrogen.
"""
from datetime import datetime, timedelta

import numpy as np
import numpy.testing as npt
import xarray as xr

from clearwater_modules_v3.utils.multigroup import collapse_groups
from clearwater_modules_v3.processes.carbon import Carbon
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus
from clearwater_modules_v3.utils.numerics import Diagnostics

from .conftest import InMemoryRegistry


class _Stub:
    pass


# ---------------------------------------------------------------------------
# Step-1 <-> Step-4 seam: multi-pool fan-out at nal=2 / nalb=2
# ---------------------------------------------------------------------------
# The multipool _run_multipool methods reconstruct total algal/benthic
# C/N/P death via the collapse_groups-wrapped mortality helpers, then
# re-split it by the NSM2 reactivity fractions into the particulate /
# dissolved pools. These tests prove the seam at 2 groups: a 2-group
# mortality cache whose group-sum equals a (cell,) single-group cache
# must yield byte-identical pool rates (collapse happens, fan-out is
# linear, no double-count) and no ``algae_group`` / ``balgae_group``
# dim may leak into any written pool.

_T = timedelta(minutes=5)
_TIME = datetime(2026, 1, 1)


def _two_cell(*vals: float) -> xr.DataArray:
    return xr.DataArray(np.array(vals, dtype=float), dims=("cell",))


def _grouped(rows: list[list[float]], group_dim: str) -> xr.DataArray:
    return xr.DataArray(np.array(rows, dtype=float), dims=("cell", group_dim))


def _base_forcings() -> dict:
    return {
        "water_temperature": _two_cell(20.0, 20.0),
        "depth": _two_cell(1.0, 2.0),
        "oxygen_dissolved": _two_cell(8.0, 9.0),
    }


def _registry(extra: dict) -> InMemoryRegistry:
    r = InMemoryRegistry()
    state = _base_forcings()
    state.update(extra)
    for k, v in state.items():
        r.register(k, v)
    return r


def _carbon_pools(cache_poc, cache_doc) -> dict:
    c = Carbon(
        parameters={
            "multipool_om": True, "vsr": 0.0, "vsl": 0.0,
            "kah_20_user": 0.0, "kaw_20_user": 0.0,
            "hydraulic_reaeration_option": 1, "wind_reaeration_option": 1,
            "JDIC": 0.0, "use_SedFlux": False,
            "use_Balgae": False, "use_POM": False,
        },
        time_step=_T,
    )
    c.use_floating_algae = True
    c.use_benthic_algae = False
    c.use_pom = False
    c.use_dox = False
    c.use_cbod = False
    c.use_nitrogen = False
    c.nitrogen_process = None
    fa = _Stub()
    fa.algal_poc_from_mortality_rate = cache_poc
    fa.algal_doc_from_mortality_rate = cache_doc
    c.floating_algae_process = fa
    c.diagnostics = Diagnostics()
    r = _registry({
        "RPOC": _two_cell(2.0, 2.0), "LPOC": _two_cell(1.0, 1.0),
        "RDOC": _two_cell(0.5, 0.5), "LDOC": _two_cell(0.5, 0.5),
        "dic": _two_cell(1.0, 1.0),
    })
    c.run(_TIME, r)
    return {n: r.get(n) for n in ("RPOC", "LPOC", "RDOC", "LDOC", "dic")}


def test_carbon_multipool_fanout_seam_2group_equals_1group():
    s_poc, s_doc = _two_cell(0.04, 0.06), _two_cell(0.02, 0.03)
    one = _carbon_pools(s_poc, s_doc)
    two = _carbon_pools(
        _grouped([[0.02, 0.02], [0.03, 0.03]], "algae_group"),
        _grouped([[0.01, 0.01], [0.015, 0.015]], "algae_group"),
    )
    for name in ("RPOC", "LPOC", "RDOC", "LDOC", "dic"):
        assert "algae_group" not in getattr(two[name], "dims", ())
        npt.assert_allclose(two[name].values, one[name].values)
    # Fan-out genuinely fired (RPOC gained Frpocp * total algal C death).
    assert not np.array_equal(one["RPOC"].values, np.array([2.0, 2.0]))


# Nitrogen / Phosphorus: the multipool fan-out reuses the same
# collapse_groups-wrapped mortality helpers as the lumped path, then
# applies linear NSM2 reactivity fractions (structurally identical to
# carbon's, which the full-_run_multipool test above proves end-to-end).
# The collapse boundary itself is asserted here at the helper level
# (mirroring ``test_phosphorus_orgp_boundary_additive_and_collapsed``);
# the integrated N/P fan-out under REAL 2-group producers is covered by
# ``test_build_nsm1_demo_multipool_two_group_seam_stable`` (group-free
# pools + finite + evolved).


def test_nitrogen_orgn_boundary_additive_and_collapsed():
    """``organic_nitrogen_from_floating_algae_mortality`` collapses the
    per-group death cache additively (2-group sum == single-group);
    this is the cache the multipool RPON/LPON/DON fan-out splits."""
    ni = Nitrogen()
    ni.use_floating_algae = True
    fa = _Stub()
    fa.algal_orgn_from_mortality_rate = xr.DataArray(
        np.array([0.10, 0.14]), dims=("cell",))
    ni.floating_algae_process = fa
    single = ni.organic_nitrogen_from_floating_algae_mortality()
    fa.algal_orgn_from_mortality_rate = xr.DataArray(
        np.array([[0.05, 0.05], [0.07, 0.07]]),
        dims=("cell", "algae_group"))
    two = ni.organic_nitrogen_from_floating_algae_mortality()
    assert "algae_group" not in getattr(two, "dims", ())
    npt.assert_allclose(two.values, single.values)


def test_collapse_groups_identity_on_single_group_shapes():
    assert collapse_groups(0.0) == 0.0
    cell = xr.DataArray(np.array([1.0, 2.0, 3.0]), dims=("cell",))
    npt.assert_array_equal(collapse_groups(cell).values, cell.values)


def test_collapse_groups_sums_group_dims():
    g = xr.DataArray(np.array([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]]),
                     dims=("cell", "algae_group"))
    npt.assert_array_equal(collapse_groups(g).values, [2.0, 4.0, 6.0])
    bg = xr.DataArray(np.array([[5.0, 5.0]]), dims=("cell", "balgae_group"))
    npt.assert_array_equal(collapse_groups(bg).values, [10.0])


def test_phosphorus_orgp_boundary_additive_and_collapsed():
    ph = Phosphorus()
    ph.use_floating_algae = True
    fa = _Stub()
    fa.algal_orgp_from_mortality_rate = xr.DataArray(
        np.array([0.020, 0.040]), dims=("cell",))
    ph.floating_algae_process = fa
    single = ph._orgp_from_floating_algae_mortality()
    fa.algal_orgp_from_mortality_rate = xr.DataArray(
        np.array([[0.010, 0.010], [0.020, 0.020]]),
        dims=("cell", "algae_group"))
    two = ph._orgp_from_floating_algae_mortality()
    assert "algae_group" not in getattr(two, "dims", ())
    npt.assert_allclose(two.values, single.values)


def test_nitrogen_nitrate_uptake_per_group_fraction_path_additive():
    """R4-sensitive: the NO3 uptake fraction is per-group; collapsing the
    formed product (not the bare fraction) must give 2-group == doubled."""
    ni = Nitrogen()
    ni.use_floating_algae = True
    fa = _Stub()
    fa.algal_nh4_uptake_fraction = xr.DataArray(
        np.array([[0.5, 0.5], [0.5, 0.5]]), dims=("cell", "algae_group"))
    ni.floating_algae_process = fa
    growth_grp = xr.DataArray(np.array([[1.0, 1.0], [2.0, 2.0]]),
                              dims=("cell", "algae_group"))
    r_two = ni.nitrate_uptake_floating_algae(None, None, growth_grp)

    fa.algal_nh4_uptake_fraction = xr.DataArray(
        np.array([0.5, 0.5]), dims=("cell",))
    growth_dbl = xr.DataArray(np.array([2.0, 4.0]), dims=("cell",))
    r_one = ni.nitrate_uptake_floating_algae(None, None, growth_dbl)

    assert "algae_group" not in getattr(r_two, "dims", ())
    a = r_two.values if hasattr(r_two, "values") else np.asarray(r_two)
    b = r_one.values if hasattr(r_one, "values") else np.asarray(r_one)
    npt.assert_allclose(a, b)


# ---------------------------------------------------------------------------
# S4-2 silica fan-in seam (rsia * per-group algal rate, collapse_groups)
# ---------------------------------------------------------------------------


def test_silica_float_seam_2group_equals_1group():
    """``Silica._float`` collapses ``rsia * per-group rate`` over
    ``algae_group`` additively: a 2-group death cache summing to a
    (cell,) single-group cache yields an identical group-free result
    (the Step-1 <-> S4-2 fan-in boundary)."""
    from clearwater_modules_v3.processes.silica import Silica

    si = Silica()
    si.use_floating_algae = True
    fa = _Stub()
    fa.AWsi = 0.5
    fa.AWa = 1.0  # rsia = 0.5 mg-Si/ug-Chla
    si.floating_algae_process = fa

    template = xr.DataArray(np.array([1.0, 1.0]), dims=("cell",))
    fa.algal_death_rate = xr.DataArray(
        np.array([0.40, 0.60]), dims=("cell",))
    one = si._float("algal_death_rate", template)

    fa.algal_death_rate = xr.DataArray(
        np.array([[0.20, 0.20], [0.30, 0.30]]),
        dims=("cell", "algae_group"))
    two = si._float("algal_death_rate", template)

    assert "algae_group" not in getattr(two, "dims", ())
    npt.assert_allclose(np.asarray(two.values), np.asarray(one.values))
    # rsia * collapsed death = 0.5 * [0.40, 0.60]
    npt.assert_allclose(np.asarray(one.values), [0.20, 0.30])
