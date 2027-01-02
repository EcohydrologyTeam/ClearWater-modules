"""``Process`` and ``ProcessFactory``.

A process implements ``run(time, registry)``, which advances its state by one
substep. It can compute a rate and add ``rate * time_step_seconds``, or
compute the change over the substep directly when that depends on the substep
length, as ``Temperature`` does.

Ordering of ``init_process`` and ``from_hotstart``
--------------------------------------------------

``Model`` initializes a run in this order:

1. The data sources (or their first chunk) are loaded into the registry.
2. The hotstart state, if any, is written into the registry.
3. ``init_process`` is called on every process. It sets process-internal
   state for a fresh start and does not need to know about a hotstart.
4. With a hotstart, ``from_hotstart`` is called on every process that defines
   it, with the ``attrs`` of the saved dataset. It must replace the
   fresh-start values that ``init_process`` set.

In a fresh start, step 4 is ``from_hotstart({})``. No process runs at the
start time, in a fresh start or in a restart, because the state at that time is
the initial condition or the saved state. A process that skips its first call
to ``run`` must therefore turn the skip off in ``from_hotstart``. A process
without internal state between substeps can leave the method out.

Cells without water, and missing inputs
---------------------------------------

Around every ``run`` of a subclass, ``Process`` does two things:

* A cell has no water when its ``depth`` or ``volume`` is 0 or less, or when it
  is outside ``wet_mask``. It keeps the values it had of every variable in
  ``output_variables``.
* In the other cells an input that is NaN or infinite raises ``ValueError``,
  with the process, the variable, the time and the first cell.

Using the processes without ``Model``
-------------------------------------

Another model can construct the processes and call them directly. It supplies:

* A registry with ``name in registry``, ``get_at_time(name, time)`` and
  ``set_at_time(name, time, value)``, with one value per cell for each variable.
* A model object with ``has_process(name)``, ``get_process(name)`` and
  ``diagnostics`` (a ``utils.numerics.Diagnostics``, or ``None``).

It then calls ``init_process(model, registry)`` once on every process,
``from_hotstart({})`` on those that define it, and ``run(time, registry)`` at
each step in an order that satisfies ``upstream_processes``. All variables are
in SI units (m, m2, m3, m/s) whatever the units of the host model. It can set
``wet_mask`` on a process before each step. A process uses more of the model or
registry only when it is there.
"""

from abc import ABC, abstractmethod
from datetime import datetime, timedelta
from difflib import get_close_matches
import functools
from typing import Any, Callable, TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.utils.reaeration import (
    HYDRAULIC_REAERATION_INPUTS,
    WIND_REAERATION_INPUTS,
)
from clearwater_modules_v3.utils.registry_views import WithoutWater

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


def _check_cells_around(run: Callable) -> Callable:
    """Wrap ``run`` with the checks described in the module docstring."""

    @functools.wraps(run)
    def checked_run(self, time: datetime, registry: VariableRegistry) -> None:
        if self._is_running:
            # Called with ``super().run()`` from a subclass.
            return run(self, time, registry)
        self._is_running = True
        try:
            if self.wet_mask is not None:
                registry = WithoutWater(registry, self.wet_mask)
            dry = self._cells_without_water(time, registry)
            self._check_missing_inputs(time, registry, dry)
            before = {} if dry is None else self._copy_state(time, registry)
            diagnostics = getattr(self, "diagnostics", None)
            if diagnostics is not None:
                diagnostics.dry_cells = dry
            try:
                run(self, time, registry)
            finally:
                if diagnostics is not None:
                    diagnostics.dry_cells = None
            for name, value in before.items():
                _restore(registry, name, time, value, dry)
        finally:
            self._is_running = False

    return checked_run


def _restore(registry, name: str, time: datetime, before: Any, dry: Any) -> None:
    """Give the cells in ``dry`` their value in ``before`` again."""
    after = registry.get_at_time(name, time)
    if isinstance(after, xr.DataArray):
        cells = dry.transpose(*after.dims) if isinstance(dry, xr.DataArray) else dry
        after = after.copy(data=np.where(cells, before, after))
    else:
        after = np.where(dry, before, after)
        after = float(after) if after.ndim == 0 else after
    registry.set_at_time(name, time, after)


class Process(ABC):
    """
    Base class for processes. Defines a class-level variable registry and a run method to be implemented by subclasses.
    """

    # Class-level definition of variables associated with this process
    variables = []

    # Variables that ``run`` reads when they are in the registry, and for which
    # it has a default or leaves out a term otherwise. An input in the
    # configuration is used when its name is in one of the two lists.
    optional_variables: tuple[str, ...] = ()

    # True for a process that moves the state to the current time, such as
    # ``Riverine``. It must be the first process.
    is_transport: bool = False

    # Cells that the process may change; ``None`` means all. ``Model`` sets it
    # at each step when it has a wet mask.
    wet_mask: Any = None

    time_step_seconds: int

    _is_running: bool = False

    # ``process_name()`` of every process whose rates (``self.<name>``
    # attributes) this one reads in ``run``. ``Model`` raises if one of them is
    # in the model but listed later, because its rates would be those of the
    # previous step. One that is not in the model is allowed, and the reader
    # must then take its contribution as zero.
    upstream_processes: tuple[str, ...] = ()

    def __init__(self, time_step: timedelta) -> None:
        self.time_step = time_step
        self.time_step_seconds = self.time_step.total_seconds()

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        if "run" in cls.__dict__ and not cls.is_transport:
            cls.run = _check_cells_around(cls.run)

    @classmethod
    def from_config(
        cls, config: dict, variable_registry: VariableRegistry
    ) -> "Process":
        return cls(**config)

    def written_variables(self) -> tuple[str, ...]:
        """Names of the variables that ``run`` writes.

        A process without an ``output_variables`` list is taken to write
        everything in ``variables``.
        """
        names = getattr(self, "output_variables", None)
        return tuple(self.variables if names is None else names)

    def inputs_to_check(self) -> tuple[str, ...]:
        """Variables that must have a value in every cell with water.

        The inputs of reaeration formulas that are not selected are left out.
        """
        names = (*self.variables, *self.optional_variables)
        selected = [
            (table, getattr(self, option, None))
            for option, table in (
                ("hydraulic_reaeration_option", HYDRAULIC_REAERATION_INPUTS),
                ("wind_reaeration_option", WIND_REAERATION_INPUTS),
            )
        ]
        unused: set[str] = set()
        for table, option in selected:
            if np.ndim(option) == 0 and option in table:
                unused.update(*table.values())
                unused.difference_update(table[option])
        return tuple(name for name in names if name not in unused)

    @staticmethod
    def _cells_without_water(time: datetime, registry: VariableRegistry) -> Any:
        """True in every cell without water, or ``None`` if there is none."""
        dry = None
        for name in ("depth", "volume"):
            if name in registry:
                # False for NaN, which is a missing input.
                empty = registry.get_at_time(name, time) <= 0.0
                dry = empty if dry is None else dry | empty
        return dry if dry is not None and np.any(dry) else None

    def _copy_state(self, time: datetime, registry: VariableRegistry) -> dict[str, Any]:
        """Copy the floating-point variables that ``run`` writes."""
        state = {}
        for name in self.written_variables():
            if name in registry:
                value = np.array(registry.get_at_time(name, time))
                if np.issubdtype(value.dtype, np.floating):
                    state[name] = value
        return state

    def _check_missing_inputs(self, time: datetime, registry: VariableRegistry, dry: Any) -> None:
        """Raise if an input has no finite value in a cell with water."""
        for name in self.inputs_to_check():
            if name not in registry:
                continue
            missing = ~np.isfinite(
                np.asarray(registry.get_at_time(name, time), dtype=float)
            )
            if not missing.any():
                continue
            if dry is not None:
                missing = missing & ~np.asarray(dry)
            if not missing.any():
                continue
            where = ""
            if missing.ndim > 0:
                first = tuple(int(i) for i in np.argwhere(missing)[0])
                where = (
                    f" in {int(missing.sum())} cell(s) with water; the first is "
                    f"cell {first[0] if len(first) == 1 else first}"
                )
            raise ValueError(
                f"{self.process_name()}: {name} is missing (NaN) or infinite at "
                f"{time}{where}. Supply a value for every cell that has water."
            )

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """
        Initialize of the process.
        """
        # base method assumes no initialization is needed
        pass

    def validate(self, registry: VariableRegistry) -> None:
        """
        Validate the process.
        """
        for variable in self.variables:
            if variable not in registry:
                raise ValueError(
                    f"Variable {variable} not found. Are you sure you provided a valid configuration for {variable}?"
                )

    def finalize_process(self, model: "Model", registry: VariableRegistry) -> None:
        return None

    @abstractmethod
    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """
        Run the process. To be implemented by subclasses.
        """
        raise NotImplementedError

    def process_name(self) -> str:
        return self.__class__.__name__


class ProcessFactory:
    processes: dict[str, Callable] = {}

    @classmethod
    def from_config(
        cls, process_name: str, config: dict, variable_registry: VariableRegistry
    ) -> "Process":
        if process_name not in cls.processes:
            close = get_close_matches(str(process_name).lower(), cls.processes, n=1)
            hint = f" Did you mean {close[0]!r}?" if close else ""
            raise ValueError(
                f"Process type {process_name!r} is not registered.{hint} "
                f"Registered: {', '.join(sorted(cls.processes))}."
            )
        return cls.processes[process_name](config, variable_registry)

    @classmethod
    def register(cls, process_name: str):
        def init_method(from_config_method: Callable) -> Callable:
            cls.processes[process_name] = from_config_method

            @functools.wraps(from_config_method)
            def from_config_method(config: dict) -> "Process":
                return from_config_method(config)

            return from_config_method

        return init_method


__all__ = ["Process", "ProcessFactory"]
