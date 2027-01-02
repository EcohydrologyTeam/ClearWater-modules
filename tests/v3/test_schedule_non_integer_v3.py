"""Process time steps that are not multiples of the model time step, and time
steps shorter than a second.

``Model.__build_process_schedule`` requires ``process.time_step_seconds`` to
be an integer multiple of the model's, and tests it with ``%`` on floats. That
is exact for whole seconds.

1. ``time_step=5min``, process 7 s: ``ValueError`` with "integer multiple".
2. ``time_step=0.1s``, process 0.3 s: a multiple in real arithmetic, but
   ``0.3 % 0.1`` is ``0.09999999999999998`` in floating point, so it is
   rejected. Time steps below one second are therefore limited to ratios
   that are exact in floating point.
3. ``time_step=0.1s``, process 0.25 s: not a multiple; rejected.
4. ``time_step=0s``: ``ZeroDivisionError`` from ``__count_substeps``.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import pytest

from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes.base import Process


# ---------------------------------------------------------------------------
# Stubs (inlined from test_model_orchestration_v3.py)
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
    """Minimal Process: configurable per-process ``time_step``."""

    variables: list[str] = []

    def __init__(
        self, name: str, time_step: timedelta = timedelta(minutes=5)
    ) -> None:
        super().__init__(time_step)
        self._name = name

    def run(self, time, registry) -> None:
        pass

    def process_name(self) -> str:
        return self._name


def _build_model(
    processes,
    *,
    time_step: timedelta,
    end_time: datetime,
    start_time: datetime = datetime(2026, 1, 1, 0, 0, 0),
) -> Model:
    return Model(
        processes=tuple(processes),
        variable_registry=_StubRegistry(),
        variable_data_sources={},
        start_time=start_time,
        end_time=end_time,
        time_step=time_step,
        output_variables=[],
    )


# ---------------------------------------------------------------------------
# Scenario 1: integer-second non-divisor (5min model, 7s process)
# ---------------------------------------------------------------------------


def test_integer_second_non_divisor_rejected_by_init_model():
    """``time_step=5min`` (300s) and a process with ``time_step=7s``
    (420s/60 = 7s; 7 is not a divisor of 300). ``init_model()``
    invokes ``__build_process_schedule``, which raises ``ValueError``
    mentioning "integer multiple"."""
    bad = _StubProcess("p_7sec", time_step=timedelta(seconds=7))
    model = _build_model(
        processes=[bad],
        time_step=timedelta(minutes=5),
        end_time=datetime(2026, 1, 1, 1, 0, 0),
    )
    with pytest.raises(ValueError, match="integer multiple"):
        model.init_model()


def test_integer_second_non_divisor_rejected_by_build_schedule_directly():
    """Same configuration as above, but exercising the private
    ``__build_process_schedule`` directly. Mirrors the pattern used by
    ``test_c6_schedule_validation_rejects_non_divisor_cadence`` in
    ``tests/v3/test_model_orchestration_v3.py``."""
    bad = _StubProcess("p_7sec", time_step=timedelta(seconds=7))
    model = _build_model(
        processes=[bad],
        time_step=timedelta(minutes=5),
        end_time=datetime(2026, 1, 1, 1, 0, 0),
    )
    with pytest.raises(ValueError, match="integer multiple"):
        model._Model__build_process_schedule()


# ---------------------------------------------------------------------------
# Scenario 2: sub-second mathematically-integer ratio (0.1s model, 0.3s proc)
# ---------------------------------------------------------------------------


def test_sub_second_three_to_one_ratio_is_rejected():
    """``time_step=0.1s`` and process ``time_step=0.3s``: 3:1 in real
    arithmetic, but ``0.3 % 0.1 == 0.09999999999999998`` in floating point,
    so ``__build_process_schedule`` rejects it.

    If the schedule accepts this ratio, change the assertion: the process
    then runs at substeps 0, 3, 6 and so on.
    """
    proc_03 = _StubProcess("p_0.3sec", time_step=timedelta(seconds=0.3))
    model = _build_model(
        processes=[proc_03],
        time_step=timedelta(seconds=0.1),
        end_time=datetime(2026, 1, 1, 0, 0, 1),  # 1s window -> 10 substeps
    )
    # The ratio is rejected.
    with pytest.raises(ValueError, match="integer multiple"):
        model._Model__build_process_schedule()


# ---------------------------------------------------------------------------
# Scenario 3: sub-second genuine non-divisor (0.1s model, 0.25s proc)
# ---------------------------------------------------------------------------


def test_sub_second_two_point_five_to_one_ratio_rejected():
    """``time_step=0.1s`` and process ``time_step=0.25s``: 0.25 / 0.1 ==
    2.5 in real arithmetic, genuinely not an integer multiple. The
    cadence-multiple validation correctly rejects this configuration
    (regardless of float-precision concerns; the rejection is correct
    here although the ratio 3:1 above is rejected only because
    of rounding)."""
    proc_025 = _StubProcess("p_0.25sec", time_step=timedelta(seconds=0.25))
    model = _build_model(
        processes=[proc_025],
        time_step=timedelta(seconds=0.1),
        end_time=datetime(2026, 1, 1, 0, 0, 1),
    )
    with pytest.raises(ValueError, match="integer multiple"):
        model._Model__build_process_schedule()


# ---------------------------------------------------------------------------
# Scenario 4: zero time_step edge case
# ---------------------------------------------------------------------------


def test_zero_time_step_raises_zero_division_error():
    """``time_step=timedelta(seconds=0)`` is pathological. The
    constructor (``Model.__init__``) does not currently validate that
    ``time_step > 0``; ``validate()`` checks only that
    ``start_time < end_time``. The first place the bad value hits an
    arithmetic op is ``__count_substeps``, which computes
    ``delta_seconds // 0.0`` and raises ``ZeroDivisionError``.

    A ``ValueError`` from an explicit check is accepted as well.
    """
    p = _StubProcess("p", time_step=timedelta(minutes=5))
    model = _build_model(
        processes=[p],
        time_step=timedelta(seconds=0),
        end_time=datetime(2026, 1, 1, 0, 0, 1),
    )
    # ZeroDivisionError comes from __count_substeps.
    with pytest.raises((ZeroDivisionError, ValueError)):
        model._Model__build_process_schedule()


def test_zero_time_step_constructor_does_not_validate():
    """``Model.__init__`` and ``validate()`` accept ``time_step=0``. The
    error comes later, when the number of substeps is computed."""
    p = _StubProcess("p", time_step=timedelta(minutes=5))
    # No exception at construction time.
    model = _build_model(
        processes=[p],
        time_step=timedelta(seconds=0),
        end_time=datetime(2026, 1, 1, 0, 0, 1),
    )
    # ``validate()`` checks only start_time < end_time; it does not
    # catch the zero time_step.
    model.validate()  # does not raise
