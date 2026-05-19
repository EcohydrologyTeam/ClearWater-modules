"""Step-1 multi-group config-schema tests (multi-group spec §3.2, Phase 1).

``_normalize_group_parameters`` accepts the legacy flat dict unchanged
(bit-identical path), collapses a length-1 list to the flat dict, and
validates / defers the length>1 list (multi-group execution lands later;
production config→registry plumbing is the riverine-gated 5b).
"""
import pytest

from clearwater_modules_v3.config.init import _normalize_group_parameters


def test_dict_path_untouched():
    pc = {"parameters": {"KsN": 0.02}}
    _normalize_group_parameters("floating_algae", pc, {})
    assert pc["parameters"] == {"KsN": 0.02}


def test_absent_parameters_untouched():
    pc = {"time_step": 300}
    _normalize_group_parameters("floating_algae", pc, {})
    assert "parameters" not in pc


def test_length1_list_collapses_to_flat_dict():
    pc = {"parameters": [{"KsN": 0.02}]}
    _normalize_group_parameters("floating_algae", pc, {})
    assert pc["parameters"] == {"KsN": 0.02}


def test_length_mismatch_raises_valueerror():
    with pytest.raises(ValueError):
        _normalize_group_parameters(
            "floating_algae",
            {"parameters": [{"a": 1}, {"b": 2}]},
            {"global": {"nal": 3}},
        )


def test_multigroup_list_deferred_with_actionable_error():
    with pytest.raises(NotImplementedError):
        _normalize_group_parameters(
            "floating_algae",
            {"parameters": [{"a": 1}, {"b": 2}]},
            {"global": {"nal": 2}},
        )


def test_benthic_uses_nalb_key():
    # length-1 benthic list collapses regardless of global.nalb default 1
    pc = {"parameters": [{"mub_max_20": 0.4}]}
    _normalize_group_parameters("benthic_algae", pc, {})
    assert pc["parameters"] == {"mub_max_20": 0.4}
    with pytest.raises(NotImplementedError):
        _normalize_group_parameters(
            "benthic_algae",
            {"parameters": [{"a": 1}, {"b": 2}]},
            {"global": {"nalb": 2}},
        )
