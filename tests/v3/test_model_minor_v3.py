"""Constructor arguments of ``Model``, and the module docstring of
``processes/base.py``.

- An empty string or ``Path("")`` for ``simulation_directory`` means "not
  provided" and gives ``Path(".")``; every other value is kept.
- ``processes`` can be any iterable of ``Process``.
"""

from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path

import pytest

from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes import base as v3_process_base
from clearwater_modules_v3.processes.base import Process


# ---------------------------------------------------------------------------
# Local stubs (mirror the patterns used in test_model_orchestration_v3.py)
# ---------------------------------------------------------------------------


class _StubRegistry:
    def __init__(self) -> None:
        self._data: dict[str, object] = {}

    def register(self, name: str, value) -> None:
        self._data[name] = value

    def get(self, name: str):
        return self._data[name]

    def get_at_time(self, name: str, time):
        return self._data[name]

    def set_at_time(self, name: str, time, value) -> None:
        self._data[name] = value

    def get_variable(self, name: str):
        raise KeyError(name)

    def __contains__(self, name: str) -> bool:
        return name in self._data


class _StubProcess(Process):
    """Minimal process for orchestration smoke-tests."""

    variables: list[str] = []

    def __init__(self, name: str = "stub", time_step: timedelta = timedelta(minutes=5)) -> None:
        super().__init__(time_step)
        self._name = name

    def run(self, time, registry) -> None:  # pragma: no cover - not exercised
        pass

    def process_name(self) -> str:
        return self._name


def _build_model(
    processes,
    *,
    simulation_directory=None,
) -> Model:
    return Model(
        processes=processes,
        variable_registry=_StubRegistry(),
        variable_data_sources={},
        start_time=datetime(2026, 1, 1, 0, 0, 0),
        end_time=datetime(2026, 1, 1, 0, 30, 0),
        time_step=timedelta(minutes=5),
        output_variables=[],
        simulation_directory=simulation_directory,
        chunk_size=None,
    )


# ---------------------------------------------------------------------------
# Module docstring of processes/base.py
# ---------------------------------------------------------------------------


def test_process_base_docstring_describes_both_update_forms():
    """A process may add ``rate * time_step_seconds`` or compute the change
    over the substep directly; the module docstring allows both."""
    doc = v3_process_base.__doc__ or ""
    assert "integrator-pattern contract" not in doc
    assert "rate * time_step_seconds" in doc
    assert "change over the substep directly" in doc
    assert "from_hotstart" in doc


# ---------------------------------------------------------------------------
# Empty simulation_directory
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "sim_dir",
    [None, "", Path("")],
    ids=["none", "empty_str", "empty_path"],
)
def test_empty_simulation_directory_falls_back_to_cwd(sim_dir):
    """``None``, ``""``, and ``Path("")`` are all treated as "not
    provided" and resolve to ``Path(".")``."""
    model = _build_model(processes=[], simulation_directory=sim_dir)
    assert isinstance(model._Model__simulation_directory, Path)
    assert model._Model__simulation_directory == Path(".")


def test_explicit_dot_path_is_preserved():
    """``Path(".")`` is a valid explicit user choice and is kept."""
    model = _build_model(processes=[], simulation_directory=Path("."))
    assert isinstance(model._Model__simulation_directory, Path)
    assert model._Model__simulation_directory == Path(".")


def test_explicit_nonempty_path_is_preserved():
    """Sanity: a real user path is not rewritten."""
    model = _build_model(
        processes=[], simulation_directory=Path("/tmp/v3_m12_check")
    )
    assert model._Model__simulation_directory == Path("/tmp/v3_m12_check")


# ---------------------------------------------------------------------------
# The processes annotation is Iterable[Process]
# ---------------------------------------------------------------------------


def test_processes_accepts_plain_list_and_stores_tuple():
    """Pass a plain ``list`` (not a ``tuple``) for ``processes``;
    construction succeeds and the internal attribute is normalized to
    a ``tuple``."""
    stub_a = _StubProcess("a")
    stub_b = _StubProcess("b")
    model = _build_model(processes=[stub_a, stub_b])  # plain list, not tuple
    assert isinstance(model._Model__processes, tuple)
    assert model._Model__processes == (stub_a, stub_b)


def test_processes_accepts_generator():
    """Generators are also iterables; construction must succeed."""
    stubs = [_StubProcess("g0"), _StubProcess("g1")]
    model = _build_model(processes=(p for p in stubs))
    assert isinstance(model._Model__processes, tuple)
    assert model._Model__processes == tuple(stubs)
