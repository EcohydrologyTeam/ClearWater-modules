"""Check that every v3 NSM1 process has the same structure.

Each test runs for all 11 processes: a helper that returns the change and its
components, ``REGISTRY_DIAGNOSTICS``, ``init_process``, and logging of values
that are clipped at zero.
"""

from __future__ import annotations

import inspect
import re
from pathlib import Path

import pytest

from clearwater_modules_v3.processes import (
    Alkalinity,
    BenthicAlgae,
    CBOD,
    Carbon,
    DOX,
    FloatingAlgae,
    N2,
    Nitrogen,
    POM,
    Pathogen,
    Phosphorus,
)
from clearwater_modules_v3.utils.numerics import Diagnostics


# The 11 v3 NSM1 processes. Riverine and Temperature have their own
# structure and are not in this list.
ALL_NSM1_PROCESSES = [
    Alkalinity,
    BenthicAlgae,
    CBOD,
    Carbon,
    DOX,
    FloatingAlgae,
    N2,
    Nitrogen,
    POM,
    Pathogen,
    Phosphorus,
]


# Pathogen returns a rate (``_rate_with_components``); the other processes
# return a change (``_change_with_components``).
RATE_FORM_PROCESSES = {Pathogen}


def _helper_name(cls) -> str:
    return (
        "_rate_with_components"
        if cls in RATE_FORM_PROCESSES
        else "_change_with_components"
    )


# ---------------------------------------------------------------------------
# Helper that returns the change and its components
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_helper_exists(cls) -> None:
    """Every process has ``_change_with_components``, or
    ``_rate_with_components`` if it returns a rate."""
    name = _helper_name(cls)
    assert hasattr(cls, name), (
        f"{cls.__name__} has no helper {name!r}"
    )
    helper = getattr(cls, name)
    assert callable(helper), f"{cls.__name__}.{name} is not callable"


# ---------------------------------------------------------------------------
# REGISTRY_DIAGNOSTICS class attribute
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_registry_diagnostics_present_and_nonempty(cls) -> None:
    """Every process declares ``REGISTRY_DIAGNOSTICS: tuple[str, ...]``
    as a non-empty class attribute."""
    assert hasattr(cls, "REGISTRY_DIAGNOSTICS"), (
        f"{cls.__name__} missing REGISTRY_DIAGNOSTICS class attribute"
    )
    rd = cls.REGISTRY_DIAGNOSTICS
    assert isinstance(rd, tuple), (
        f"{cls.__name__}.REGISTRY_DIAGNOSTICS is {type(rd).__name__}, "
        "expected tuple"
    )
    assert len(rd) > 0, f"{cls.__name__}.REGISTRY_DIAGNOSTICS is empty"
    for name in rd:
        assert isinstance(name, str), (
            f"{cls.__name__}.REGISTRY_DIAGNOSTICS contains non-string {name!r}"
        )


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_registry_diagnostics_names_unique(cls) -> None:
    """Within a Process, REGISTRY_DIAGNOSTICS names are unique."""
    rd = cls.REGISTRY_DIAGNOSTICS
    assert len(rd) == len(set(rd)), (
        f"{cls.__name__}.REGISTRY_DIAGNOSTICS has duplicate names: {rd}"
    )


# ---------------------------------------------------------------------------
# init_process stores the diagnostics object
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_init_process_method_exists(cls) -> None:
    """Every process implements ``init_process(model, registry)``, which
    finds the other processes and stores the diagnostics object."""
    assert hasattr(cls, "init_process"), (
        f"{cls.__name__} missing init_process method"
    )


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_init_process_captures_diagnostics(cls) -> None:
    """``init_process`` reads ``model.diagnostics`` and assigns to
    ``self.diagnostics``. We verify by source inspection rather than
    runtime mocking so a refactor that changes the attribute name
    (e.g., ``self._diag``) is caught."""
    init_process_src = inspect.getsource(cls.init_process)
    # Two forms are used:
    #   1. ``self.diagnostics = model_diagnostics`` after a getattr
    #   2. ``self.diagnostics = getattr(model, "diagnostics", ...)``
    assert "self.diagnostics" in init_process_src, (
        f"{cls.__name__}.init_process does not assign to "
        "self.diagnostics"
    )


# ---------------------------------------------------------------------------
# Clipping at zero is always logged
# ---------------------------------------------------------------------------


_GUARD_PATTERNS = [
    re.compile(r"isinstance\([^)]*xr\.DataArray\)[^:]*self\.diagnostics"),
    re.compile(r"self\.diagnostics is not None"),
]


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_no_clip_with_log_guard_branches(cls) -> None:
    """No process guards clipping with ``isinstance(... DataArray) and
    self.diagnostics is not None``; every clip is logged."""
    src = inspect.getsource(inspect.getmodule(cls))
    for pat in _GUARD_PATTERNS:
        match = pat.search(src)
        assert match is None, (
            f"{cls.__name__} (file {inspect.getsourcefile(cls)}) contains "
            f"a clip-with-log guard branch: {match.group(0)!r}"
        )


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_no_constant_step_in_clip_calls(cls) -> None:
    """No process passes a constant ``step=0`` to ``clip_negative_state``.
    The step comes from ``diagnostics.current_step``."""
    src = inspect.getsource(inspect.getmodule(cls))
    bad_pattern = re.compile(r"clip_negative_state\([^)]*step\s*=\s*0[^)]*\)")
    matches = bad_pattern.findall(src)
    assert not matches, (
        f"{cls.__name__} (file {inspect.getsourcefile(cls)}) contains "
        f"clip_negative_state(..., step=0): {matches}"
    )


# ---------------------------------------------------------------------------
# Sanity check: each Process has its REGISTRY_DIAGNOSTICS exercised
# by a registry-diagnostics test file (single source of truth).
# ---------------------------------------------------------------------------


_TESTS_DIR = Path(__file__).resolve().parent


_PROCESS_TO_TEST_FILE = {
    Alkalinity: "test_alkalinity_registry_diagnostics.py",
    BenthicAlgae: "test_benthic_algae_registry_diagnostics.py",
    CBOD: "test_cbod_registry_diagnostics.py",
    Carbon: "test_carbon_registry_diagnostics.py",
    DOX: "test_dox_registry_diagnostics.py",
    FloatingAlgae: "test_floating_algae_registry_diagnostics.py",
    N2: "test_n2_registry_diagnostics.py",
    Nitrogen: "test_nitrogen_registry_diagnostics.py",
    POM: "test_pom_registry_diagnostics.py",
    Pathogen: "test_pathogen_registry_diagnostics.py",
    Phosphorus: "test_phosphorus_registry_diagnostics.py",
}


@pytest.mark.parametrize("cls", ALL_NSM1_PROCESSES, ids=lambda c: c.__name__)
def test_process_has_registry_diagnostics_test_file(cls) -> None:
    """Every process has a ``test_<process>_registry_diagnostics.py`` file."""
    fname = _PROCESS_TO_TEST_FILE[cls]
    test_file = _TESTS_DIR / fname
    assert test_file.is_file(), (
        f"{cls.__name__} is missing its registry-diagnostics test file "
        f"({test_file})"
    )
