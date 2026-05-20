"""H2-6 HAB order-of-record assertion (the S4-5 process-order
precedent, extended for the HAB Step-2 slots).

Codifies that:

1. HAB features OFF -> the proven NSM2 base list verbatim (the
   bit-identical-from-H2-5 order; the integrated base every prior
   default-off gate proves byte-for-byte).
2. Every Section-5 coupling-relevant producer->consumer ordering
   holds, including the HAB additions (Toxin reads FloatingAlgae;
   AttributionTracer and Toxin slotted just before Alkalinity; the
   carbonate/pH solver strictly §5-last).
3. ``p_luxury_option > 0`` (H2-4) introduces NO new Process -- Droop
   is internal to BenthicAlgae.run -- so the order is unchanged.

If a future change perturbs either, this test fails loudly -- the
HAB order of record is executable, not just documented.
"""

from __future__ import annotations

from clearwater_modules_v3.examples.nsm1_demo_setup import build_nsm1_demo


# The proven HAB-features-OFF base list (S4-5 D-INT-2 / H2-5 default
# trajectory). H2-1..H2-5 default-off bit-identical gates all pin this
# byte-for-byte.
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
    assert a in names and b in names, f"{a!r}/{b!r} missing from {names}"
    assert names.index(a) < names.index(b), (
        f"order-of-record violated: {a!r} must fire before {b!r} in {names}"
    )


def assert_hab_section5_hard_constraints(names: list[str]) -> None:
    """The coupling-relevant producer->consumer orderings the HAB
    kinetics depend on (S4-5 base + HAB additions). Alkalinity / pH
    is strictly §5-last in EVERY combination."""
    # S4-5 base (reused): biota lead nutrients; carbon block ordering.
    _assert_before(names, "FloatingAlgae", "BenthicAlgae")
    _assert_before(names, "BenthicAlgae", "Nitrogen")
    _assert_before(names, "Nitrogen", "Phosphorus")
    _assert_before(names, "Carbon", "DOX")
    _assert_before(names, "POM", "Carbon")
    _assert_before(names, "CBOD", "DOX")
    _assert_before(names, "Nitrogen", "N2")
    # HAB additions: Toxin reads FloatingAlgae (algae_floating +
    # algal_death_rate caches); AttributionTracer is decoupled but
    # placed just before Alkalinity so the carbonate solver stays last.
    if "Toxin" in names:
        _assert_before(names, "FloatingAlgae", "Toxin")
        _assert_before(names, "Toxin", "Alkalinity")
    if "AttributionTracer" in names:
        _assert_before(names, "AttributionTracer", "Alkalinity")
    # Both on: Toxin precedes AttributionTracer (the demo wiring
    # inserts Toxin first, then inserts AttributionTracer at the
    # then-Alkalinity slot -- so Toxin ends up earlier).
    if "Toxin" in names and "AttributionTracer" in names:
        _assert_before(names, "Toxin", "AttributionTracer")
    # Carbonate/pH solver sees the fully updated Alk/DIC -> last.
    assert names[-1] == "Alkalinity", (
        f"Section-5: Alkalinity/pH solver must be LAST, got {names}"
    )


def test_hab_features_off_is_the_base_list_verbatim():
    """HAB defaults (no H2 features on) -> the proven base order."""
    assert _names(build_nsm1_demo()) == _BASE_ORDER


def test_hab_constraints_default():
    assert_hab_section5_hard_constraints(_names(build_nsm1_demo()))


def test_p_luxury_does_not_change_order():
    """H2-4 Droop is internal to BenthicAlgae.run -- no new process,
    no reordering."""
    for opt in (1, 2):
        assert _names(build_nsm1_demo(p_luxury_option=opt)) == _BASE_ORDER


def test_toxin_slot_just_before_alkalinity():
    demo = build_nsm1_demo(n_toxins=2)
    names = _names(demo)
    assert "Toxin" in names
    assert names[-2] == "Toxin", (
        f"Toxin must be immediately before Alkalinity, got {names}"
    )
    assert_hab_section5_hard_constraints(names)


def test_attrib_slot_just_before_alkalinity():
    demo = build_nsm1_demo(n_attrib_tracers=2)
    names = _names(demo)
    assert "AttributionTracer" in names
    assert names[-2] == "AttributionTracer", (
        f"AttributionTracer must be immediately before Alkalinity, "
        f"got {names}"
    )
    assert_hab_section5_hard_constraints(names)


def test_toxin_and_attrib_both_on_order():
    demo = build_nsm1_demo(n_toxins=2, n_attrib_tracers=2)
    names = _names(demo)
    assert names[-3:] == ["Toxin", "AttributionTracer", "Alkalinity"], (
        f"Toxin -> AttributionTracer -> Alkalinity expected, got "
        f"{names[-3:]}"
    )
    assert_hab_section5_hard_constraints(names)


def test_all_hab_on_with_all_s4_features():
    """The cross-step combination: every HAB option on + every S4
    feature on -- the order-of-record contract still holds."""
    demo = build_nsm1_demo(
        multipool_om=True, use_silica=True,
        use_CH4=True, use_HxS=True, use_pH_solver=True,
        salinity=15.0,
        n_toxins=2, n_attrib_tracers=2, p_luxury_option=2,
    )
    names = _names(demo)
    assert_hab_section5_hard_constraints(names)
    for required in ("Silica", "MethaneSulfide", "Toxin",
                     "AttributionTracer"):
        assert required in names, f"{required!r} missing in all-on order"


def test_alkalinity_is_last_in_every_hab_combination():
    """The pH/carbonate solver-last invariant across HAB combinations."""
    for kw in (
        {},
        {"n_toxins": 1},
        {"n_attrib_tracers": 1},
        {"p_luxury_option": 1},
        {"n_toxins": 2, "n_attrib_tracers": 2, "p_luxury_option": 2},
        {"n_toxins": 1, "p_luxury_option": 2,
         "use_silica": True, "use_pH_solver": True},
    ):
        names = _names(build_nsm1_demo(**kw))
        assert names[-1] == "Alkalinity", (
            f"Alkalinity not last for kw={kw}: {names}"
        )
