"""S4-5 process order-of-record assertion (D-INT-5).

Plan Section 5 declares the Step-4 order of record. D-INT-5 (locked
2026-05-18): the S4-1/2/4-validated insert-based assembly already
satisfies every *coupling-relevant* Section-5 constraint; the sole
divergence (Phosphorus/Silica block vs Carbon/Methane-Sulfide block)
is coupling-neutral (no same-step cross-coupling), so S4-5 does NOT
physically reorder. This test codifies the contract instead:

1. Features-OFF assembly == the proven base list, verbatim (the
   bit-identical-vs-9e3d157 order; D-INT-2).
2. Every Section-5 hard-constraint relation holds in all feature
   combinations (the coupling-relevant orderings producers->consumers
   depend on).

If a future change perturbs either, this test fails loudly -- the
order of record is now executable, not just documented.
"""

from __future__ import annotations

from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo


# The proven features-OFF base list (nsm1_demo_setup.py:565). This is
# the order the coupled-demo baseline 9e3d157 was captured under;
# D-INT-2 pins it byte-for-byte.
_BASE_ORDER = [
    "FloatingAlgae",
    "BenthicAlgae",
    "Nitrogen",
    "POM",
    "CBOD",
    "Carbon",
    "Phosphorus",
    "N2",
    "DOX",
    "Pathogen",
    "Alkalinity",
]


def _names(demo) -> list[str]:
    return [type(p).__name__ for p in demo.processes]


def _assert_before(names: list[str], a: str, b: str) -> None:
    """Assert process ``a`` fires before ``b`` (both present)."""
    assert a in names and b in names, f"{a!r}/{b!r} missing from {names}"
    assert names.index(a) < names.index(b), (
        f"Section-5 violated: {a!r} must fire before {b!r} in {names}"
    )


def assert_section5_hard_constraints(names: list[str]) -> None:
    """Every coupling-relevant Section-5 ordering relation.

    These are the producer->consumer orderings the kinetics depend on
    (the coupling-neutral P/Si-vs-Carbon block position is deliberately
    NOT asserted -- see D-INT-5 / S4-5 doc Sec. 2)."""
    # Algae then benthic algae lead the biota.
    _assert_before(names, "FloatingAlgae", "BenthicAlgae")
    _assert_before(names, "BenthicAlgae", "Nitrogen")
    # Parallel nutrients in order N -> P -> Si.
    _assert_before(names, "Nitrogen", "Phosphorus")
    if "Silica" in names:
        _assert_before(names, "Phosphorus", "Silica")
    # Carbon -> Methane-Sulfide -> DOX (O2 demand + DIC sequenced).
    if "MethaneSulfide" in names:
        _assert_before(names, "Carbon", "MethaneSulfide")
        _assert_before(names, "MethaneSulfide", "DOX")
    _assert_before(names, "Carbon", "DOX")
    # POM mortality source before its Carbon consumer.
    _assert_before(names, "POM", "Carbon")
    # CBOD oxygen demand before DOX; N2 after its Nitrogen producer.
    _assert_before(names, "CBOD", "DOX")
    _assert_before(names, "Nitrogen", "N2")
    # Carbonate/pH solver sees the fully updated Alk/DIC -> strictly last.
    assert names[-1] == "Alkalinity", (
        f"Section-5: Alkalinity/pH solver must be LAST, got {names}"
    )


def test_features_off_is_the_proven_base_list_verbatim():
    """D-INT-2: all S4 features OFF -> exactly the 9e3d157 order."""
    assert _names(build_nsm1_demo()) == _BASE_ORDER


def test_section5_hard_constraints_default():
    assert_section5_hard_constraints(_names(build_nsm1_demo()))


def test_section5_hard_constraints_all_features_on():
    demo = build_nsm1_demo(
        multipool_om=True,
        use_silica=True,
        use_CH4=True,
        use_HxS=True,
        use_pH_solver=True,
        salinity=15.0,
    )
    names = _names(demo)
    assert_section5_hard_constraints(names)
    # Sanity: the S4 processes are actually present in the all-on build.
    for required in ("Silica", "MethaneSulfide"):
        assert required in names


def test_section5_hard_constraints_each_feature_alone():
    for kw in (
        {"multipool_om": True},
        {"use_silica": True},
        {"use_CH4": True},
        {"use_HxS": True},
        {"use_pH_solver": True},
        {"salinity": 20.0},
    ):
        assert_section5_hard_constraints(_names(build_nsm1_demo(**kw)))


def test_alkalinity_is_last_in_every_combination():
    """The pH/carbonate solver-last invariant is the one Section-5
    constraint with a hard coupling reason (it must see the fully
    updated Alk/DIC for the substep)."""
    for kw in (
        {},
        {"use_silica": True},
        {"use_CH4": True, "use_HxS": True},
        {"multipool_om": True, "use_silica": True, "use_CH4": True,
         "use_HxS": True, "use_pH_solver": True},
    ):
        assert _names(build_nsm1_demo(**kw))[-1] == "Alkalinity"
