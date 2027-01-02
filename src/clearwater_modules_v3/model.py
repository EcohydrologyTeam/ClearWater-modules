"""v3 ``Model`` orchestration.

``Model`` loads the inputs into a variable registry, runs the processes in
the order given at each time step, and writes the output variables:

1. **Schedule.** The processes that run at each step are worked out once,
   before the time loop.
2. **Dry cells.** A cell without water keeps its state; see
   ``processes.base``. With a wet mask configured, so does a cell outside the
   mask, and the output file has NaN there.
3. **Hotstart.** The registry can be seeded from a saved
   ``xarray.Dataset``. A run restarted at a saved time continues as the
   saved run would have.
4. **Chunking.** Chunk boundaries are integer step indices, so they do not
   depend on time zones or on rounding in ``datetime`` arithmetic.
"""

from __future__ import annotations

import os
from datetime import datetime, timedelta
from logging import basicConfig, getLogger
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np
import pandas as pd
import xarray as xr

from clearwater_data.io.base import ChunkedDataSource, DataSource
from clearwater_data.io.zarr import ChunkedZarrDataStore
from clearwater_data.variables import (
    DataArrayVariable,
    FloatVariable,
    VariableRegistry,
)

from clearwater_modules_v3.processes.base import Process
from clearwater_modules_v3.utils.numerics import Diagnostics
from clearwater_modules_v3.utils.registry_views import RenamedVariables

LOGGER = getLogger(__name__)

# Names accepted for the time axis of a hotstart dataset.
_HOTSTART_TIME_DIMENSIONS = ("time", "time_step", "datetime")


def set_logging_config(log_level: str = "WARNING") -> None:
    """Configure the root logger with the ClearWater message format."""
    basicConfig(
        level=log_level,
        format="[%(asctime)s] %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def _on_the_mesh(
    name: str, data: xr.DataArray, time_dimension: str | None, template: xr.DataArray
) -> xr.DataArray:
    """Give a variable with one value per cell the cell dimension of the mesh.

    The coordinate of the cell dimension of ``data`` holds the cell numbers.
    Cells of the mesh that it does not have get NaN. A variable without a cell
    dimension is returned as it is.
    """
    own = [dim for dim in data.dims if dim != time_dimension]
    if len(own) != 1 or template.ndim != 1:
        return data
    cells = template.dims[0]
    if own == [cells] and data.sizes[cells] == template.sizes[cells]:
        return data
    numbers = template[cells].values
    unknown = np.setdiff1d(data[own[0]].values, numbers)
    if unknown.size > 0:
        raise ValueError(
            f"The data source of {name!r} has values for cells that are not in "
            f"the mesh, which has {numbers.size} cells numbered from "
            f"{numbers.min()} to {numbers.max()}: {unknown[:10].tolist()}."
        )
    return data.rename({own[0]: cells}).reindex({cells: numbers})


class Model:
    """v3 orchestration model. See module docstring for capabilities."""

    def __init__(
        self,
        processes: Iterable[Process],
        variable_registry: VariableRegistry,
        variable_data_sources: dict[str, DataSource | ChunkedDataSource],
        start_time: datetime,
        end_time: datetime,
        time_step: timedelta,
        output_variables: Iterable[str],
        simulation_directory: os.PathLike | None = None,
        chunk_size: timedelta | None = None,
        wet_mask_variable: str | None = None,
        wet_mask_threshold: float = 0.0,
        wet_mask_provider: Callable[[datetime, VariableRegistry], xr.DataArray] | None = None,
        hotstart_dataset: xr.Dataset | None = None,
        hotstart_timestep: datetime | str | int | None = None,
    ) -> None:
        """Initialize the model.

        Args:
            processes: Processes in the order they run at each time step.
                A transport process, such as ``Riverine``, must come first,
                because the other processes act on the state it has moved to
                the current time.
            variable_registry: Registry shared by all processes.
            variable_data_sources: Data source for each input variable. For a
                variable that a process computes, such as ``water_temperature``
                with ``Temperature``, the source gives the initial condition:
                its value at ``start_time``, for all cells or for each cell.
                The state then follows from the processes, and a series that
                varies in time gives a warning. To prescribe the series, leave
                out the process that computes it.
            start_time, end_time: Simulation period. The state at
                ``start_time`` is the initial condition, and no process runs
                then; ``end_time`` itself is not computed.
            time_step: Model time step. The time step of every process must
                be a multiple of it, and that of a transport process equal to
                it. Processes that use each other's rates must have the same
                time step.
            output_variables: Names written to ``model_outputs.zarr``.
            simulation_directory: Output directory; default is the current
                directory.
            chunk_size: Length of each input and output chunk. ``None``
                keeps the whole period in memory.
            wet_mask_variable: Registry variable that decides which cells
                are wet. ``None`` means no mask.
            wet_mask_threshold: Cells with ``value > threshold`` are wet.
                With the default of 0.0 any positive value is wet, so for a
                volume (m3), area (m2) or depth (m) set a small positive
                threshold that suits the mesh.

                In a dry cell the variables that a process writes keep the
                value they had before it ran. When ``Riverine`` shares them,
                that is the transported value, so a masked cell that still
                holds water exchanges its own heat and mass with its
                neighbors. ``model_outputs.zarr`` has NaN for those
                variables in dry cells.
            wet_mask_provider: Function of ``(current_time, registry)`` that
                returns a boolean DataArray (True is wet). It takes
                precedence over ``wet_mask_variable``.
            hotstart_dataset: Dataset with the state to start from, in place
                of the initial condition in ``variable_data_sources``. For a
                run that continues exactly as the saved run, set
                ``start_time`` to the saved time. If a process has a longer time step than
                the model, start at a time when that process ran. Cells that
                are NaN in the dataset, such as masked dry cells, keep the
                initial condition, with a warning.
            hotstart_timestep: Time in ``hotstart_dataset`` to use: a
                datetime, a string that pandas can parse, or an integer
                index. ``None`` uses ``start_time`` if the dataset has it,
                and otherwise the last time.
        """
        self.__processes: tuple[Process, ...] = tuple(processes)
        self.__registry: VariableRegistry = variable_registry
        # What the processes other than transport see; see
        # ``__init_registry_of_processes``.
        self.__si_registry: Any = variable_registry
        self.__variable_data_sources: dict[
            str, DataSource | ChunkedDataSource
        ] = variable_data_sources
        self.__start_time: datetime = start_time
        self.__end_time: datetime = end_time
        self.__time_step: timedelta = time_step
        self.__output_variables: list[str] = list(output_variables) if output_variables else []
        if simulation_directory is None or simulation_directory in ("", Path("")):
            self.__simulation_directory: Path = Path(".")
        else:
            self.__simulation_directory = Path(simulation_directory)

        self.__chunked_mode: bool = chunk_size is not None
        self.__chunk_size: timedelta | None = chunk_size

        self.__wet_mask_variable: str | None = wet_mask_variable
        self.__wet_mask_threshold: float = wet_mask_threshold
        self.__wet_mask_provider = wet_mask_provider
        self.__hotstart_dataset: xr.Dataset | None = hotstart_dataset
        self.__hotstart_timestep = hotstart_timestep

        # Run-level record of clipped negative states. Processes keep a
        # reference to it from ``init_process``.
        self.diagnostics: Diagnostics = Diagnostics()

        self.__init_complete: bool = False
        # A second ``run()`` would start from the final state, so it is refused.
        self.__run_complete: bool = False
        self.__output_data_store: ChunkedZarrDataStore | None = None

        # Wet masks of the steps computed since the last output write, and the
        # variables they apply to.
        self.__step_wet_masks: list[tuple[datetime, xr.DataArray]] = []
        self.__masked_variables: set[str] = set()
        # Output variables with no time axis, and their value at each step
        # since the last output write.
        self.__untimed_outputs: list[str] = []
        self.__untimed_records: list[tuple[datetime, dict[str, Any]]] = []

        # ``__process_schedule[i]`` is the tuple of processes that run at
        # step index ``i``.
        self.__process_schedule: tuple[tuple[Process, ...], ...] = ()
        self.__chunked_inputs: set[str] = set()

    # ---------- public lifecycle ----------

    @property
    def start_time(self) -> datetime:
        """Start of the simulation, the time of the initial condition."""
        return self.__start_time

    @property
    def processes(self) -> tuple[Process, ...]:
        """Processes in the order they run."""
        return self.__processes

    @property
    def time_step(self) -> timedelta:
        """Model time step."""
        return self.__time_step

    def validate(self) -> None:
        if self.__start_time >= self.__end_time:
            raise ValueError(
                f"The start time {self.__start_time} must be before the end "
                f"time {self.__end_time}."
            )

    def init_model(self) -> None:
        self.__init_model()
        self.__init_complete = True

    def run(self) -> None:
        if self.__run_complete:
            raise RuntimeError(
                "Model.run() has already completed for this instance. "
                "Construct a fresh Model to run the configuration again; "
                "the current registry has been advanced from start_time "
                "to end_time and a second run() would re-iterate against "
                "post-final state."
            )
        if not self.__init_complete:
            self.__init_model()
            self.__init_complete = True
        if self.__chunked_mode:
            self.__process_loop_chunked()
        else:
            self.__process_loop_full()
        self.__run_complete = True

    def has_process(self, process_type: type[Process] | str) -> bool:
        if isinstance(process_type, str):
            return any(
                p.process_name().lower() == process_type.lower()
                for p in self.__processes
            )
        return any(isinstance(p, process_type) for p in self.__processes)

    def get_process(self, process_type: type[Process] | str) -> Process:
        if not self.has_process(process_type):
            raise ValueError(f"Process {process_type} not found in model.")
        if isinstance(process_type, str):
            return next(
                p
                for p in self.__processes
                if p.process_name().lower() == process_type.lower()
            )
        return next(p for p in self.__processes if isinstance(p, process_type))

    # ---------- hotstart export ----------

    def to_hotstart(self) -> dict[str, dict[str, Any]]:
        """Collect process-internal state for a hotstart save.

        Returns a dict mapping ``process_name`` to the result of the
        process's ``to_hotstart()``. Processes without that method are left
        out. Store the inner dicts in the ``attrs`` of the hotstart dataset::

            for state in model.to_hotstart().values():
                dataset.attrs.update(state)

        netCDF has no boolean attributes; convert the values to ``int`` for
        that format. The state variables themselves are in the registry and
        in ``model_outputs.zarr``.
        """
        snapshot: dict[str, dict[str, Any]] = {}
        for process in self.__processes:
            to_hotstart = getattr(process, "to_hotstart", None)
            if callable(to_hotstart):
                snapshot[process.process_name()] = to_hotstart()
        return snapshot

    # ---------- private lifecycle ----------

    def __init_model(self) -> None:
        """Initialize the registry, processes, schedule, and output store.

        Ordering of the steps:

        1. Check the period and the process order.
        2. Load every data source (or its first chunk) into the registry, and
           turn the sources of computed variables into initial conditions.
        3. Write the hotstart state, if any, into the registry.
        4. Call ``init_process`` on every process. It sets
           process-internal state for a fresh start.
        5. Call ``from_hotstart`` on every process that defines it, with the
           saved attributes or, in a fresh start, with none. It must replace
           what ``init_process`` set. A process that keeps internal state and
           does not restore it here gives a restart that differs from the
           unbroken run.
        6. Build the schedule and the output store.
        7. Check that the wet mask variable and every declared process
           input are in the registry.
        """
        self.validate()
        self.__validate_process_order()

        if self.__chunked_mode:
            chunk_end = self.__start_time + self.__chunk_size
        else:
            chunk_end = self.__end_time
        for variable_name, data_source in self.__variable_data_sources.items():
            if isinstance(data_source, ChunkedDataSource):
                data = data_source.read_chunk(
                    variable_name, self.__start_time, chunk_end
                )
            else:
                data = data_source.read(variable_name)
            self.__registry.register(variable_name, data)
        initial_conditions = self.__init_cell_values()

        if self.__hotstart_dataset is not None:
            self.__seed_from_hotstart()

        # A process can replace an input with its own state in
        # ``init_process``; that state must survive the next chunk load.
        chunked_inputs = {
            name: self.__registry.get_variable(name)
            for name, source in self.__variable_data_sources.items()
            if self.__chunked_mode
            and isinstance(source, ChunkedDataSource)
            and name not in initial_conditions
        }
        for process in self.__processes:
            if process.is_transport:
                process.init_process(self, self.__registry)
                self.__init_registry_of_processes(process)
            else:
                process.init_process(self, self.__si_registry)

        self.__chunked_inputs = {
            name
            for name, variable in chunked_inputs.items()
            if self.__registry.get_variable(name) is variable
        }

        self.__restore_process_hotstart()

        self.__process_schedule = self.__build_process_schedule()

        self.__init_output_source()

        # Checked here so that a misspelled name stops the run before it starts.
        if self.__wet_mask_variable is not None:
            if self.__wet_mask_variable not in self.__registry:
                # List what is registered, to help find the typo.
                declared_dict = (
                    getattr(self.__registry, "_registry", None)
                    or getattr(self.__registry, "_data", None)
                    or {}
                )
                declared = sorted(declared_dict.keys()) if hasattr(
                    declared_dict, "keys"
                ) else []
                raise KeyError(
                    f"wet_mask_variable={self.__wet_mask_variable!r} not "
                    f"registered; declared variables: {declared!r}"
                )

        # Every required process input must have a provider by now. The names in
        # ``optional_variables`` are not required.
        required_by: dict[str, list[str]] = {}
        for process in self.__processes:
            for variable in process.variables:
                required_by.setdefault(variable, []).append(
                    process.process_name()
                )
        missing = [
            variable
            for variable in sorted(required_by)
            if variable not in self.__registry
        ]
        if missing:
            declared_dict = (
                getattr(self.__registry, "_registry", None)
                or getattr(self.__registry, "_data", None)
                or {}
            )
            declared = sorted(declared_dict.keys()) if hasattr(
                declared_dict, "keys"
            ) else []
            details = "; ".join(
                f"{variable!r} (declared by {required_by[variable]!r})"
                for variable in missing
            )
            raise KeyError(
                f"Process input(s) have no provider: {details}. Each must be "
                "supplied by a data source, the riverine bridge, a hotstart "
                "dataset, or pre-registration before the substep loop. "
                f"Registered variables: {declared!r}."
            )

    def __init_registry_of_processes(self, transport: Process) -> None:
        """Let the processes read hydraulic variables in SI units.

        A transport model can hold ``volume``, for example, in the units of its
        own input file. ``si_names`` then gives the name under which the
        transport process registers the same variable in SI units.
        """
        names = getattr(transport, "si_names", dict)()
        if names:
            self.__si_registry = RenamedVariables(self.__registry, names)

    def __mesh_template(self) -> xr.DataArray | None:
        """A variable with one value per cell, or ``None`` without a mesh."""
        names = ["volume", "depth"]
        for process in self.__processes:
            names.extend((*process.variables, *process.optional_variables))
        for name in names:
            if name not in self.__registry:
                continue
            variable = self.__registry.get_variable(name)
            data = variable.get_data()
            if not isinstance(data, xr.DataArray):
                continue
            if variable.time_dimension in data.dims:
                data = data.isel({variable.time_dimension: 0}, drop=True)
            if data.ndim > 0:
                return data
        return None

    def __init_cell_values(self) -> set[str]:
        """Prepare data sources that are initial conditions or given per cell.

        A variable with one value per cell gets the cell dimension of the mesh.
        A variable that a process computes becomes a state without a time axis:
        its value at the start time, in every cell. A process writes its result
        to such a state at each step and reads it again at the next one. In a
        time series it would read the next value of the series instead. Returns
        the names of these states.
        """
        initial_conditions: set[str] = set()
        if not self.__variable_data_sources:
            return initial_conditions
        template = self.__mesh_template()
        computed = {
            name: process.process_name()
            for process in self.__processes
            if not process.is_transport
            for name in process.written_variables()
            if getattr(process, "output_variables", None) is not None
        }
        for name in self.__variable_data_sources:
            variable = self.__registry.get_variable(name)
            data = variable.get_data()
            if isinstance(data, xr.DataArray) and template is not None:
                aligned = _on_the_mesh(name, data, variable.time_dimension, template)
                if aligned is not data:
                    data = aligned
                    variable = DataArrayVariable(
                        data,
                        time_dimension=variable.time_dimension,
                        space_dimension=list(template.dims),
                    )
                    self.__registry.register(name, variable, overwrite=True)
            if name not in computed:
                continue

            initial = self.__registry.get_at_time(name, self.__start_time)
            time_dimension = variable.time_dimension
            if time_dimension in getattr(data, "dims", ()):
                varies = (data != initial) & data.notnull()
                if bool(varies.any()):
                    LOGGER.warning(
                        "The data source of %r varies in time, and %s computes "
                        "this variable. Only the value at the start time is "
                        "used, as the initial condition.",
                        name,
                        computed[name],
                    )
            if template is not None:
                values = np.broadcast_to(
                    np.asarray(initial, dtype=float), template.shape
                ).copy()
                state = DataArrayVariable(
                    xr.DataArray(
                        values, dims=template.dims, coords=template.coords, name=name
                    ),
                    time_dimension=None,
                    space_dimension=list(template.dims),
                )
            elif np.ndim(initial) == 0:
                state = FloatVariable(float(initial))
            else:
                state = DataArrayVariable(
                    initial.drop_vars(time_dimension, errors="ignore").copy(),
                    time_dimension=None,
                    space_dimension=list(initial.dims),
                )
            self.__registry.register(name, state, overwrite=True)
            initial_conditions.add(name)
        return initial_conditions

    def __validate_process_order(self) -> None:
        """Raise if the order or the time steps of the processes are not valid.

        At each step the processes run in the order given. A transport process
        moves the state to the current time, so it must run first and at
        every step. ``Process.upstream_processes`` names the processes whose
        rates a process reads. One that is in the model must run earlier,
        or its rates would be those of the previous step. It must also have
        the same time step, or the mass that one process removes is not the
        mass that the other adds. One that is not in the model contributes
        nothing, and no error is raised.
        """
        names = [process.process_name() for process in self.__processes]

        repeated = sorted({name for name in names if names.count(name) > 1})
        if repeated:
            raise ValueError(
                f"{repeated!r} is listed more than once. Each process can be in "
                f"the model once, or its reactions are counted twice."
            )

        for index, process in enumerate(self.__processes):
            if not process.is_transport:
                continue
            name = names[index].lower()
            if index != 0:
                raise ValueError(
                    f"The {name} process must be listed first; got the order "
                    f"{names!r}. Transport moves the state to the current time, "
                    f"and changes made by processes that run before it are lost."
                )
            if process.time_step_seconds != self.__time_step.total_seconds():
                raise ValueError(
                    f"The {name} time step "
                    f"({process.time_step_seconds:g} s) must equal the model "
                    f"time step ({self.__time_step.total_seconds():g} s), "
                    f"because each step advances transport by one hydrodynamic "
                    f"output interval."
                )

        for index, process in enumerate(self.__processes):
            upstream = tuple(getattr(process, "upstream_processes", ()))
            for other_name, other in zip(names[:index], self.__processes):
                if (
                    other_name in upstream
                    and other.time_step_seconds != process.time_step_seconds
                ):
                    raise ValueError(
                        f"{names[index]} has a time step of "
                        f"{process.time_step_seconds:g} s and {other_name}, whose "
                        f"rates it uses, has {other.time_step_seconds:g} s. Give "
                        f"them the same time step, or mass is not conserved."
                    )
            late = [name for name in upstream if name in names[index + 1 :]]
            if late:
                raise ValueError(
                    f"Process order violation: {names[index]!r} reads rates "
                    f"from {late!r}, which must be listed before it; got the "
                    f"order {names!r}."
                )

    def __finalize_model(self) -> None:
        for process in self.__processes:
            finalize = getattr(process, "finalize_process", None)
            if callable(finalize):
                finalize(self, self.__registry)

    @staticmethod
    def __resolve_space_dimensions(variable) -> list[tuple[str, Any]]:
        """Resolve the (dim_name, coord_values) pairs that size an output
        variable's spatial axes for the model-output zarr store.

        Every constituent that ``Riverine`` bridges reports its spatial
        dimension via ``DataArrayVariable(space_dimension="nface")``.

        Two paths, in precedence order:

        1. The variable self-reports ``space_dimension`` (one name or a
           list). Use ``space_dimension_values`` when the variable supplies
           them; otherwise derive the coordinate values from the underlying
           array (``data[dim].values`` -- which returns the default integer
           index when the dim has no explicit coordinate, as the riverine
           mesh constituents do).
        2. The variable does not report a spatial dimension (for example an
           array registered by a data source). Use every non-time dimension
           of the underlying array.

        Variables with no array-like payload (e.g. scalar float providers)
        contribute no spatial dimension.
        """
        declared = variable.space_dimension
        names = (
            [declared]
            if isinstance(declared, str)
            else list(declared)
            if declared is not None
            else None
        )

        data = None
        get = getattr(variable, "get", None)
        if callable(get):
            try:
                data = get()
            except Exception:
                data = None

        def coord_values(dim: str):
            if data is not None and hasattr(data, "__getitem__"):
                try:
                    return data[dim].values
                except Exception:
                    return None
            return None

        resolved: list[tuple[str, Any]] = []
        if names is not None:
            declared_values = variable.space_dimension_values
            single = len(names) == 1
            for index, dim in enumerate(names):
                values = None
                if declared_values is not None:
                    values = declared_values if single else declared_values[index]
                if values is None:
                    values = coord_values(dim)
                if values is not None:
                    resolved.append((dim, values))
            return resolved

        # No self-reported spatial dimension: derive from the array's
        # non-time dimensions so externally-registered fields on the mesh
        # (water_temperature, etc.) still size the output store.
        dims = getattr(data, "dims", None)
        if dims is not None:
            for dim in dims:
                if dim == "time":
                    continue
                values = coord_values(dim)
                if values is not None:
                    resolved.append((dim, values))
        return resolved

    def __init_output_source(self) -> None:
        if self.__output_variables is None or len(self.__output_variables) == 0:
            return

        space_dimensions: dict[str, Any] = {}
        for variable_name in self.__output_variables:
            variable = self.__si_registry.get_variable(variable_name)
            for dim, values in self.__resolve_space_dimensions(variable):
                if dim not in space_dimensions:
                    space_dimensions[dim] = values
            data = variable.get_data()
            if variable.time_dimension not in getattr(data, "dims", ()):
                self.__untimed_outputs.append(variable_name)

        # The template covers ``end_time`` too, so a single chunk for the
        # whole period is one step longer than the run.
        chunk_size = self.__chunk_size
        if chunk_size is None:
            chunk_size = self.__time_step * (self.__count_substeps() + 1)

        self.__output_data_store = ChunkedZarrDataStore(
            store_path=self.__simulation_directory / "model_outputs.zarr",
            start_date=self.__start_time,
            end_date=self.__end_time,
            time_step=self.__time_step,
            variables=self.__output_variables,
            spatial_field=(
                list(space_dimensions.keys()) if len(space_dimensions) > 0 else None
            ),
            spatial_field_values=(
                list(space_dimensions.values()) if len(space_dimensions) > 0 else None
            ),
            chunk_size=chunk_size,
        )

    def __load_chunk_data(self, chunk_start: datetime, chunk_end: datetime) -> None:
        for variable_name, data_source in self.__variable_data_sources.items():
            if variable_name not in self.__chunked_inputs:
                continue
            data = data_source.read_chunk(variable_name, chunk_start, chunk_end)
            self.__registry.register(variable_name, data, overwrite=True)

    # ---------- process schedule ----------

    def __build_process_schedule(self) -> tuple[tuple[Process, ...], ...]:
        """Precompute, for each step index, the tuple of processes that fire.

        Firing semantic: nothing fires at index 0, where the state is the
        initial condition or the saved state. After that a process fires
        every Nth substep, where ``N = process.time_step_seconds /
        time_step_seconds``, so each call covers the process time step that
        ends at that index. This is timezone-independent and well-defined for
        naive ``datetime`` objects.

        Validation: ``process.time_step_seconds`` must be an integer
        multiple of the model's ``time_step_seconds``; otherwise this raises
        ``ValueError``.
        """
        n_steps = self.__count_substeps()
        time_step_seconds = self.__time_step.total_seconds()
        for p in self.__processes:
            interval = p.time_step_seconds
            if interval % time_step_seconds != 0:
                raise ValueError(
                    "process.time_step_seconds must be an integer multiple of "
                    "model time_step; got "
                    f"process={p.process_name()!r}, "
                    f"process.time_step_seconds={interval}, "
                    f"time_step={self.__time_step!r}"
                )
        process_intervals = [(p, p.time_step_seconds) for p in self.__processes]
        schedule: list[tuple[Process, ...]] = []
        for i in range(n_steps + 1):
            delta_seconds = i * time_step_seconds
            firing = tuple(
                p
                for p, interval in process_intervals
                if i > 0 and delta_seconds % interval == 0
            )
            schedule.append(firing)
        return tuple(schedule)

    def __count_substeps(self) -> int:
        """Number of model substeps from ``start_time`` (inclusive) to
        ``end_time`` (exclusive)."""
        delta_seconds = (self.__end_time - self.__start_time).total_seconds()
        return int(delta_seconds // self.__time_step.total_seconds())

    # ---------- wet-mask ----------

    def __compute_wet_mask(
        self, current_time: datetime
    ) -> xr.DataArray | None:
        """Resolve the wet-mask for ``current_time``.

        Returns ``None`` when no wet-mask is configured. Otherwise
        returns a boolean DataArray (True == wet).
        """
        if self.__wet_mask_provider is not None:
            mask = self.__wet_mask_provider(current_time, self.__si_registry)
            return None if mask is None else mask.astype(bool)
        if self.__wet_mask_variable is None:
            return None
        value = self.__si_registry.get_at_time(self.__wet_mask_variable, current_time)
        return value > self.__wet_mask_threshold

    def __run_step(self, time: datetime, step_index: int) -> None:
        """Run the scheduled processes at ``time`` and record for output."""
        # ``clip_negative_state`` reports the step index from here.
        self.diagnostics.current_step = step_index
        firing = self.__process_schedule[step_index]
        if firing and firing[0].is_transport:
            firing[0].run(time, self.__registry)
            firing = firing[1:]
        # Also needed at the start time, for the output.
        wet_mask = self.__compute_wet_mask(time)
        for process in firing:
            # A dry cell keeps its state. NaN is not written to the registry,
            # because transport would carry it to other cells and the cell could
            # not recover when it becomes wet again. The output file gets the
            # NaN instead, in ``__save_output_model``.
            process.wet_mask = wet_mask
            process.run(time, self.__si_registry)
            if wet_mask is not None:
                self.__masked_variables.update(process.written_variables())

        if self.__output_data_store is None:
            return
        if wet_mask is not None:
            self.__step_wet_masks.append((time, wet_mask))
        if self.__untimed_outputs:
            self.__untimed_records.append(
                (
                    time,
                    {
                        name: np.array(
                            self.__si_registry.get_variable(name).get_data(), dtype=float
                        )
                        for name in self.__untimed_outputs
                    },
                )
            )

    # ---------- hotstart ----------

    def __select_hotstart_state(self) -> xr.Dataset:
        """Return the time slice of the hotstart dataset to start from.

        A dataset without a time axis is used as it is.
        """
        dataset = self.__hotstart_dataset
        requested = self.__hotstart_timestep
        time_dim = next(
            (name for name in _HOTSTART_TIME_DIMENSIONS if name in dataset.dims), None
        )
        if time_dim is None:
            if requested is not None:
                raise ValueError(
                    "hotstart_dataset has no recognizable time dimension "
                    "(expected one of 'time', 'time_step', 'datetime') but "
                    f"hotstart_timestep={requested!r} was provided. Either "
                    "provide a dataset with a time dimension or pass "
                    "hotstart_timestep=None to use the single-snapshot "
                    "dataset as-is."
                )
            return dataset

        has_dates = np.issubdtype(dataset[time_dim].dtype, np.datetime64)
        start = pd.Timestamp(self.__start_time)
        if requested is None:
            if has_dates and start in dataset.indexes[time_dim]:
                state = dataset.sel({time_dim: start})
            else:
                state = dataset.isel({time_dim: -1})
        elif isinstance(requested, int):
            state = dataset.isel({time_dim: requested})
        else:
            state = dataset.sel(
                {time_dim: pd.to_datetime(requested)}, method="nearest"
            )

        if has_dates and pd.Timestamp(state[time_dim].values) != start:
            LOGGER.warning(
                "The hotstart state is from %s and is used as the state at the "
                "start time, %s. To continue a saved run, start at the saved "
                "time.",
                pd.Timestamp(state[time_dim].values),
                start,
            )
        return state.drop_vars(time_dim, errors="ignore")

    def __seed_from_hotstart(self) -> None:
        """Write the saved state into the registry.

        A variable that has a time axis and a value for every saved cell is
        written at the start time, in place, because ``Riverine`` transports
        that array. Any other registered variable is replaced, and one that
        is not registered yet is added.

        Raises:
            ValueError: If a variable has no value at all at the chosen time.
                ``model_outputs.zarr`` is empty at the end time of its run.
        """
        state = self.__select_hotstart_state()
        aliases: dict[str, str] = {}
        for process in self.__processes:
            aliases.update(getattr(process, "registry_aliases", dict)())

        for saved_name, saved in state.data_vars.items():
            name = str(saved_name)
            # ``ammonium``, for example, is transported as ``NH4``.
            if name not in self.__registry and name in aliases:
                if aliases[name] in state.data_vars:
                    continue
                name = aliases[name]

            values = saved.load()
            if np.issubdtype(values.dtype, np.floating):
                missing = values.isnull()
                if bool(missing.all()):
                    raise ValueError(
                        f"hotstart_dataset has no value for {saved_name!r} at the "
                        f"chosen time. The end time of a run is not computed; "
                        f"use the last computed time and start the model there."
                    )
            else:
                missing = xr.zeros_like(values, dtype=bool)

            if name in self.__registry:
                current = self.__registry.get_at_time(name, self.__start_time)
                same_cells = getattr(current, "dims", None) == values.dims
                if same_cells and current.shape != values.shape:
                    raise ValueError(
                        f"hotstart_dataset has {dict(values.sizes)} for "
                        f"{saved_name!r}, but the model has "
                        f"{dict(current.sizes)}."
                    )
                variable = self.__registry.get_variable(name)
                timed = variable.time_dimension in getattr(
                    variable.get_data(), "dims", ()
                )
                filled = missing.values
                if same_cells:
                    filled = filled & ~np.isnan(current.values)
                if same_cells and filled.any():
                    # Boundary cells and masked dry cells are NaN in the
                    # output file.
                    LOGGER.warning(
                        "hotstart_dataset has no value for %r in %d cell(s); the "
                        "initial condition is used there.",
                        saved_name,
                        int(filled.sum()),
                    )
                    values = values.copy(
                        data=np.where(missing.values, current.values, values.values)
                    )
                if same_cells and timed:
                    self.__registry.set_at_time(
                        name, self.__start_time, values.values
                    )
                    continue

            if values.ndim == 0:
                variable = FloatVariable(float(values))
            else:
                variable = DataArrayVariable(
                    values, time_dimension=None, space_dimension=list(values.dims)
                )
            self.__registry.register(name, variable, overwrite=True)

    def __restore_process_hotstart(self) -> None:
        """Pass the ``attrs`` of the hotstart dataset to ``from_hotstart`` of
        every process that defines it. Each process picks out its own keys,
        for example ``"temperature.skip_first_time_step"``. In a fresh start
        there are no attributes. That also turns off the skipping of a first
        call, because no process is called at the start time."""
        dataset = self.__hotstart_dataset
        attrs = {} if dataset is None else dict(dataset.attrs)
        for process in self.__processes:
            from_hotstart = getattr(process, "from_hotstart", None)
            if callable(from_hotstart):
                from_hotstart(attrs)

    # ---------- substep loops ----------

    def __process_loop_full(self) -> None:
        current_time = self.__start_time
        step_index = 0
        while current_time < self.__end_time:
            LOGGER.info("Running timestep: %s", current_time)
            self.__run_step(current_time, step_index)
            current_time += self.__time_step
            step_index += 1
        self.__save_output_model(self.__start_time, self.__end_time)
        self.__finalize_model()

    def __process_loop_chunked(self) -> None:
        """Substep loop that loads input and writes output one chunk at a time."""
        # Compute chunk boundaries as step indices, not as time values.
        # The first boundary (step_index == 0) is the start; the last
        # boundary (step_index == n_steps) coincides with end_time when
        # the total duration is an integer multiple of chunk_size and
        # is handled by the write after the loop.
        chunk_size_seconds = self.__chunk_size.total_seconds()
        time_step_seconds = self.__time_step.total_seconds()
        if chunk_size_seconds % time_step_seconds != 0:
            # Chunk size must be an integer multiple of the substep so
            # boundaries align with substep grid. Otherwise the chunk
            # transition would land between two substeps.
            raise ValueError(
                "chunk_size must be an integer multiple of time_step; got "
                f"chunk_size={self.__chunk_size!r}, time_step={self.__time_step!r}"
            )
        steps_per_chunk = int(round(chunk_size_seconds / time_step_seconds))
        n_steps = self.__count_substeps()
        # Interior boundaries: step indices that mark the start of each
        # new chunk after the first. Excludes 0 (== start_time) and any
        # boundary >= n_steps (== or past end_time).
        interior_chunk_step_indices = {
            i for i in range(steps_per_chunk, n_steps, steps_per_chunk)
        }

        current_chunk_start = self.__start_time
        # Initial chunk's data is already loaded by __init_model; subsequent
        # chunks are loaded on-demand at chunk transitions below.

        current_time = self.__start_time
        step_index = 0
        while current_time < self.__end_time:
            if step_index in interior_chunk_step_indices:
                # Finalize this chunk before crossing the boundary.
                self.__save_output_model(
                    start_time=current_chunk_start,
                    end_time=current_time,
                )
                # Load the next chunk's data; the minus-one-timestep on the
                # start ensures previous-step lookups still resolve at the
                # chunk boundary.
                self.__load_chunk_data(
                    current_time - self.__time_step,
                    current_time + self.__chunk_size,
                )
                current_chunk_start = current_time

            LOGGER.info("Running timestep: %s", current_time)
            self.__run_step(current_time, step_index)
            current_time += self.__time_step
            step_index += 1

        # Final chunk, written exactly once for the closing partial chunk.
        self.__save_output_model(
            start_time=current_chunk_start,
            end_time=self.__end_time,
        )
        self.__finalize_model()

    def __save_output_model(self, start_time: datetime, end_time: datetime) -> None:
        """Write the output variables for the steps since the last write."""
        if self.__output_data_store is None:
            return
        for variable_name in self.__output_variables:
            if variable_name in self.__untimed_outputs:
                data = self.__untimed_output(variable_name)
            else:
                data = self.__si_registry.get_variable(variable_name).get_data()
            if self.__step_wet_masks and variable_name in self.__masked_variables:
                # Only this window: the masks of earlier steps are gone, and
                # writing those steps again would undo their NaN.
                data = data.sel(time=slice(start_time, end_time))
                data = data.where(self.__wet_at(data))
            self.__output_data_store.write_chunk(
                data=data,
                parameter_name=variable_name,
                start_time=start_time,
                end_time=end_time,
            )
        self.__step_wet_masks.clear()
        self.__untimed_records.clear()

    def __untimed_output(self, variable_name: str) -> xr.DataArray:
        """Time series of a variable that holds only its current value."""
        times = [time for time, _ in self.__untimed_records]
        values = np.stack([record[variable_name] for _, record in self.__untimed_records])
        data = self.__si_registry.get_variable(variable_name).get_data()
        dims = getattr(data, "dims", ())
        return xr.DataArray(
            values,
            dims=("time", *dims),
            coords={
                "time": pd.DatetimeIndex(times),
                **{dim: data[dim].values for dim in dims},
            },
            name=variable_name,
        )

    def __wet_at(self, data: xr.DataArray) -> xr.DataArray:
        """Wet mask for each time in ``data``; steps without a mask are wet."""
        times = [time for time, _ in self.__step_wet_masks]
        dry = xr.DataArray(
            np.stack([~np.asarray(mask) for _, mask in self.__step_wet_masks]),
            dims=("time", *self.__step_wet_masks[0][1].dims),
            coords={"time": pd.DatetimeIndex(times)},
        )
        return ~dry.reindex(time=data["time"], fill_value=False)


__all__ = ["Model", "set_logging_config"]
