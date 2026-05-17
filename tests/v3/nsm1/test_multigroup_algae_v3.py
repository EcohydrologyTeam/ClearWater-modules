"""Step-1 multi-group FloatingAlgae tests (multi-group spec §4.1/§4.2).

Tier 2 (single-group exact-shape preservation), per-group broadcast, and
the group-0 == scalar-path invariant. The full bit-identical coupled-demo
contract vs the terminal baseline 6c10f36 is covered by
``test_coupled_demo_parity.py`` (the default demo is nal=1, so the algae
state stays ``(cell,)`` and that harness needs no group-dim change).
"""
import numpy as np
import numpy.testing as npt
import pytest
import xarray as xr

from clearwater_modules_v3.processes.floating_algae import FloatingAlgae


def test_nal1_scalar_exact_shape_preservation():
    """nal=1 keeps scalar params and no group dim (bit-identical path)."""
    f = FloatingAlgae()
    assert f.nal == 1
    assert f._GROUP_DIM == "algae_group"
    assert len(f.group_params) == 1
    assert isinstance(f.AWn, float) and f.AWn == 7.2
    assert isinstance(f.death_rate, float) and f.death_rate == 0.05
    # selector stays a plain int (option ladders are not array-valued)
    assert isinstance(f.growth_rate_option, int) and f.growth_rate_option == 1


def test_nal2_per_group_dataarrays():
    f = FloatingAlgae(nal=2, parameters=[{"AWn": 7.2, "kdp_20": 0.05},
                                          {"AWn": 14.4, "kdp_20": 0.10}])
    assert f.nal == 2
    assert isinstance(f.AWn, xr.DataArray) and list(f.AWn.dims) == ["algae_group"]
    npt.assert_array_equal(f.AWn.values, [7.2, 14.4])
    # legacy-mapped attr is per-group too (kdp_20 -> death_rate)
    assert isinstance(f.death_rate, xr.DataArray)
    npt.assert_array_equal(f.death_rate.values, [0.05, 0.10])
    # selector stays scalar
    assert isinstance(f.growth_rate_option, int)


def test_nal2_rate_death_broadcasts_over_group():
    f = FloatingAlgae(nal=2, parameters=[{"kdp_20": 0.05}, {"kdp_20": 0.10}])
    algae = xr.DataArray(
        np.array([[10.0, 20.0], [5.0, 8.0], [0.0, 3.0]]),
        dims=("cell", "algae_group"),
    )
    T = xr.DataArray(np.array([20.0, 25.0, 15.0]), dims=("cell",))
    d = f.rate_death(algae, T)
    assert set(d.dims) == {"cell", "algae_group"} and d.shape == (3, 2)
    # higher kdp -> larger death at equal algae & T (cell 0, T=20)
    assert float(d.isel(cell=0, algae_group=1)) > float(
        d.isel(cell=0, algae_group=0)
    )


def test_nal2_group0_equals_scalar_single_group():
    """Group-0 of a 2-group run is numerically identical to nal=1."""
    f2 = FloatingAlgae(nal=2, parameters=[{"kdp_20": 0.05}, {"kdp_20": 0.10}])
    f1 = FloatingAlgae(parameters={"kdp_20": 0.05})
    a2 = xr.DataArray(np.array([[10.0, 1.0], [5.0, 1.0], [0.0, 1.0]]),
                      dims=("cell", "algae_group"))
    a1 = xr.DataArray(np.array([10.0, 5.0, 0.0]), dims=("cell",))
    T = xr.DataArray(np.array([20.0, 25.0, 15.0]), dims=("cell",))
    npt.assert_array_equal(
        f2.rate_death(a2, T).isel(algae_group=0).values,
        f1.rate_death(a1, T).values,
    )


def test_parameters_list_length_must_match_nal():
    with pytest.raises(ValueError):
        FloatingAlgae(nal=3, parameters=[{"AWn": 1.0}, {"AWn": 2.0}])
