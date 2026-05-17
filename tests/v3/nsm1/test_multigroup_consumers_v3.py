"""Step-1 multi-group consumer-collapse tests (multi-group spec §3.3, Q3).

``collapse_groups`` is the single audited collapse point: identity on
scalars / ``(cell,)`` arrays (the nal=1 bit-identical path) and a sum
over ``algae_group``/``balgae_group`` otherwise. The consumer-boundary
checks confirm 2-group-identical == 1-group-doubled, including the
R4-sensitive per-group-fraction path in Nitrogen.
"""
import numpy as np
import numpy.testing as npt
import xarray as xr

from clearwater_modules_v3.utils.multigroup import collapse_groups
from clearwater_modules_v3.processes.nitrogen import Nitrogen
from clearwater_modules_v3.processes.phosphorus import Phosphorus


class _Stub:
    pass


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
