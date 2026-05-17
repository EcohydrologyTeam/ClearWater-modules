"""Step-1 multi-group end-to-end additivity (multi-group spec §4.2 Tier 3).

The headline contract: a 2-group run with identical per-group kinetics,
each group's initial biomass = x, must reproduce a single-group run with
initial biomass = 2x -- for the algae group-totals *and* every consumer
state variable -- because the per-group kinetics are linear in biomass
and shared-per-cell resource terms (benthic space) use the cross-group
total. This is the catch-all that surfaced and now guards the
``BenthicAlgae.limit_density`` shared-space fix (Phase 5).

The nal=1 default demo keeps ``(cell,)`` shapes (bit-identical path; the
full byte-for-byte contract vs 6c10f36 is ``test_coupled_demo_parity``).
"""
from datetime import datetime

import numpy.testing as npt
import pytest

from clearwater_modules_v3.examples.nsm1_demo_setup import (
    build_nsm1_demo,
    default_initial_conditions,
)
from clearwater_modules_v3.utils.multigroup import collapse_groups

START = datetime(2026, 1, 1)
N_STEPS = 60
_CONSUMER_VARS = (
    "oxygen_dissolved", "nitrate", "ammonium", "dic",
    "organic_nitrogen", "tip", "pom", "alkalinity",
)


def test_nal1_default_demo_keeps_cell_only_shapes():
    demo = build_nsm1_demo()
    demo.run(START, n_steps=5)
    assert demo.registry.get("algae_floating").dims == ("cell",)
    assert demo.registry.get("benthic_algae").dims == ("cell",)


def test_default_ic_shapes_scale_with_group_count():
    ic1 = default_initial_conditions()
    assert ic1["algae_floating"].dims == ("cell",)
    assert ic1["benthic_algae"].dims == ("cell",)
    icg = default_initial_conditions(nal=3, nalb=2)
    assert icg["algae_floating"].dims == ("cell", "algae_group")
    assert icg["algae_floating"].shape[1] == 3
    assert icg["benthic_algae"].dims == ("cell", "balgae_group")
    assert icg["benthic_algae"].shape[1] == 2


@pytest.mark.parametrize("nal,nalb", [(2, 1), (1, 2), (2, 2), (3, 2)])
def test_multigroup_identical_equals_single_group_doubled(nal, nalb):
    """N identical groups each at IC=x == 1 group at IC=N*x, end-to-end."""
    demo_mg = build_nsm1_demo(nal=nal, nalb=nalb)
    demo_mg.run(START, n_steps=N_STEPS)

    ic = default_initial_conditions()
    ic["algae_floating"] = ic["algae_floating"] * nal
    ic["benthic_algae"] = ic["benthic_algae"] * nalb
    demo_sg = build_nsm1_demo(initial_conditions=ic)
    demo_sg.run(START, n_steps=N_STEPS)

    # collapse_groups is the identity when the group dim is absent
    # (nal==1 or nalb==1), so this handles the asymmetric cases too.
    af_mg = collapse_groups(demo_mg.registry.get("algae_floating"))
    ab_mg = collapse_groups(demo_mg.registry.get("benthic_algae"))
    npt.assert_allclose(
        af_mg.values, demo_sg.registry.get("algae_floating").values,
        rtol=1e-9, err_msg="algae_floating total")
    npt.assert_allclose(
        ab_mg.values, demo_sg.registry.get("benthic_algae").values,
        rtol=1e-9, err_msg="benthic_algae total")

    for name in _CONSUMER_VARS:
        a = demo_mg.registry.get(name)
        assert "algae_group" not in a.dims and "balgae_group" not in a.dims
        npt.assert_allclose(
            a.values, demo_sg.registry.get(name).values,
            rtol=1e-9, err_msg=f"{name}: multi-group != single-group-scaled")
