"""Step-1 multi-group BenthicAlgae tests (multi-group spec §4.1/§4.2).

Covers the Phase-4 mirror (shared resolver, ``balgae_group`` dim,
``nalb``), the legacy-kwarg remap, and the pre-existing latent-bug fix
(``parameters`` overrides used to be silently discarded by the old
``FloatingAlgae.__init__(parameters=None)`` reset).
"""
import numpy as np
import numpy.testing as npt
import pytest
import xarray as xr

from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae


def test_nalb1_scalar_exact_shape_preservation():
    b = BenthicAlgae()
    assert b._GROUP_DIM == "balgae_group"
    assert b.nal == 1 and len(b.group_params) == 1
    for k, v in {"BWc": 40.0, "BWd": 100.0, "mub_max_20": 0.4,
                 "kdb_20": 0.3, "KsNb": 0.25, "krb_theta": 1.06,
                 "Fw": 0.9, "Fb": 0.9}.items():
        assert isinstance(getattr(b, k), float) and getattr(b, k) == v
    # legacy remap: death_rate -> kdb_20 (benthic), not algae kdp_20
    assert b.death_rate == 0.3
    # benthic FDP routing default preserved
    assert getattr(b, "f_pocb", None) == 0.8


def test_nalb2_per_group_balgae_group_dataarrays():
    b = BenthicAlgae(nalb=2, parameters=[{"mub_max_20": 0.4},
                                          {"mub_max_20": 0.8}])
    assert b.nal == 2
    assert isinstance(b.mub_max_20, xr.DataArray)
    assert list(b.mub_max_20.dims) == ["balgae_group"]
    npt.assert_array_equal(b.mub_max_20.values, [0.4, 0.8])
    # legacy-mapped growth_rate_max also per-group on balgae_group
    assert isinstance(b.growth_rate_max, xr.DataArray)
    assert list(b.growth_rate_max.dims) == ["balgae_group"]


def test_latent_bug_fix_parameters_override_now_honored():
    """Pre-Phase-4: BenthicAlgae(parameters={...}) overrides were reset to
    DEFAULTS by super().__init__(parameters=None). Now honored."""
    assert BenthicAlgae(parameters={"mub_max_20": 0.9}).mub_max_20 == 0.9
    # default unchanged when no override (the bit-identical demo path)
    assert BenthicAlgae().mub_max_20 == 0.4


def test_parameters_list_length_must_match_nalb():
    with pytest.raises(ValueError):
        BenthicAlgae(nalb=2, parameters=[{"mub_max_20": 0.4}])
