"""Build a ``Model`` from a YAML configuration.

``example_config.yml`` in this folder shows every section;
``clearwater_modules_v3.config.export_example`` writes a copy of it. Two
top-level sections are optional:

```yaml
hotstart:
  dataset_path: hotstart.nc   # relative to simulation_directory
  timestep: '2022-05-13 12:00:00'   # default: the model start_datetime

wet_mask:
  variable: wetted_surface_area     # registry variable to threshold
  threshold: 1.0              # cells with value > threshold are wet
```

To continue a saved run, set ``model.start_datetime`` to the saved time.

A key that is not read stops the run, and the message gives the closest valid
key.
"""

from __future__ import annotations

import inspect
import warnings
from datetime import datetime, timedelta
from difflib import get_close_matches
from pathlib import Path
from typing import Any, Iterable

import pandas as pd
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.io.base import ChunkedDataSource, DataSource
from clearwater_data.io.csv import CSVDataSource
from clearwater_data.io.float import FloatDataSource
from clearwater_data.io.pathing import resolve_path
from clearwater_data.io.zarr import ZarrDataSource, ZarrDataStore
from clearwater_data.variables import DataArrayVariable, Variable, VariableRegistry

from clearwater_modules_v3.config.read import read_config
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes.base import Process, ProcessFactory

# Every key that is read from the configuration. Other keys are refused, so a
# key that is added below must be added here too.
_TOP_LEVEL_KEYS = (
    "model", "processes", "data_sources", "variable_map", "hotstart", "wet_mask",
)
_MODEL_KEYS = (
    "start_datetime", "end_datetime", "time_step", "simulation_directory",
    "output_variables", "chunk_size", "chunk_time_step",
)
_SOURCE_KEYS = ("provider", "data")
_PROVIDER_DATA_KEYS = {
    "csv": ("file_path", "time_field", "spatial_field", "value_field"),
    "float": ("value",),
}
_HOTSTART_KEYS = ("dataset_path", "timestep")
_WET_MASK_KEYS = ("variable", "threshold")


def init_from_file(file_path: Path | str) -> Model:
    """Build a v3 ``Model`` from a YAML configuration file."""
    config = read_config(file_path)
    return init_from_config(config)


def init_from_config(config: dict) -> Model:
    """Build a v3 ``Model`` from an already-parsed configuration dict."""
    # Errors name the full path of the missing or invalid key.
    _check_keys(config, _TOP_LEVEL_KEYS, "the configuration")
    _check_keys(config.get("model"), _MODEL_KEYS, "model")
    _check_keys(config.get("hotstart"), _HOTSTART_KEYS, "hotstart")
    _check_keys(config.get("wet_mask"), _WET_MASK_KEYS, "wet_mask")

    # config['model'] required keys
    start_time = pd.to_datetime(_required(config, "model", "start_datetime"))
    end_time = pd.to_datetime(_required(config, "model", "end_datetime"))
    time_step = pd.Timedelta(_required(config, "model", "time_step"))

    simulation_directory_path = resolve_path(
        Path(_required(config, "model", "simulation_directory"))
    )
    config["model"]["simulation_directory"] = simulation_directory_path

    # config['processes'] required: list of single-key dicts
    processes_section = _required(config, "processes")
    for index, process_dict in enumerate(processes_section):
        if not isinstance(process_dict, dict) or not process_dict:
            raise ValueError(
                f"Invalid entry at config['processes'][{index}]: expected a "
                f"single-key dict naming the process; got {process_dict!r}"
            )
        if len(process_dict) > 1:
            raise ValueError(
                f"The entry at config['processes'][{index}] has "
                f"{len(process_dict)} keys: {list(process_dict)!r}. Each process "
                f"needs its own list item, and its settings must be indented "
                f"below its name."
            )
        process_name = next(iter(process_dict.keys()))
        process_spec = process_dict[process_name]
        if process_spec is None:
            # A process with no settings.
            continue
        if not isinstance(process_spec, dict):
            raise ValueError(
                f"Invalid spec at config['processes'][{index}][{process_name!r}]: "
                f"expected a mapping; got {process_spec!r}"
            )
        file_path_value = process_spec.get("configuration_path")
        if file_path_value is not None:
            config["processes"][index][process_name]["configuration_path"] = (
                resolve_path(simulation_directory_path / file_path_value)
            )

    # config['data_sources'] required: name -> spec mapping
    data_sources_section = _required(config, "data_sources")
    if not isinstance(data_sources_section, dict):
        raise ValueError(
            f"Invalid value at config['data_sources']: expected a mapping; "
            f"got {data_sources_section!r}"
        )
    for source_name in data_sources_section.keys():
        # Each source must declare a ``data`` block; the ``file_path`` key
        # within ``data`` is optional (e.g. float sources have no file).
        source_data = _required(
            config, "data_sources", source_name, "data"
        )
        if not isinstance(source_data, dict):
            raise ValueError(
                f"Invalid value at config['data_sources'][{source_name!r}]['data']: "
                f"expected a mapping; got {source_data!r}"
            )
        source_config = data_sources_section[source_name]
        _check_keys(source_config, _SOURCE_KEYS, f"data_sources.{source_name}")
        provider = str(_required(config, "data_sources", source_name, "provider"))
        if provider.lower() in _PROVIDER_DATA_KEYS:
            _check_keys(
                source_data,
                _PROVIDER_DATA_KEYS[provider.lower()],
                f"data_sources.{source_name}.data",
            )
        file_path_value = source_data.get("file_path")
        if file_path_value is not None:
            config["data_sources"][source_name]["data"]["file_path"] = resolve_path(
                simulation_directory_path / file_path_value
            )

    chunk_size = config["model"].get("chunk_size", None)
    if chunk_size is None:
        chunk_size = config["model"].get("chunk_time_step", None)
        if chunk_size is not None:
            warnings.warn(
                "The `chunk_time_step` configuration option is deprecated and "
                "will be removed in a future release. Please use `chunk_size` "
                "instead.",
                DeprecationWarning,
                stacklevel=2,
            )
    if chunk_size is not None:
        chunk_size = pd.Timedelta(chunk_size)

    variable_registry = VariableRegistry()

    processes = _init_processes(
        config, variable_registry, default_time_step=time_step
    )
    _required(config, "variable_map")
    variables = {
        v for p in processes for v in (*p.variables, *p.optional_variables)
    }
    wet_mask_variable, wet_mask_threshold = _resolve_wet_mask(config.get("wet_mask"))
    _check_variable_names(
        config["variable_map"], processes, variables, wet_mask_variable
    )
    variable_data_sources = _init_model_data(
        config=config,
        variables=variables,
        start_time=start_time,
        end_time=end_time,
        time_step=time_step,
    )

    hotstart_dataset, hotstart_timestep = _resolve_hotstart(
        config.get("hotstart"), simulation_directory_path
    )

    return Model(
        processes=processes,
        variable_registry=variable_registry,
        variable_data_sources=variable_data_sources,
        start_time=start_time,
        end_time=end_time,
        time_step=time_step,
        output_variables=config["model"].get("output_variables", []),
        simulation_directory=simulation_directory_path,
        chunk_size=chunk_size,
        hotstart_dataset=hotstart_dataset,
        hotstart_timestep=hotstart_timestep,
        wet_mask_variable=wet_mask_variable,
        wet_mask_threshold=wet_mask_threshold,
    )


def _closest(name: str, valid: Iterable[str], cutoff: float = 0.6) -> str | None:
    """The name in ``valid`` that is most like ``name``, if any is like it."""
    lower = {str(key).lower(): str(key) for key in valid}
    close = get_close_matches(str(name).lower(), lower, n=1, cutoff=cutoff)
    return lower[close[0]] if close else None


def _check_keys(block: Any, valid: Iterable[str], location: str) -> None:
    """Raise ``ValueError`` if ``block`` has a key that is not in ``valid``."""
    if not isinstance(block, dict):
        return
    valid = tuple(valid)
    unknown = []
    for key in block:
        if key not in valid:
            close = _closest(key, valid)
            unknown.append(
                f"{key!r} (did you mean {close!r}?)" if close else f"{key!r}"
            )
    if unknown:
        raise ValueError(
            f"Unknown key(s) in {location}: {', '.join(unknown)}. "
            f"Valid keys: {', '.join(sorted(valid))}."
        )


def _check_variable_names(
    variable_map: dict | None,
    processes: list[Process],
    inputs: set[str],
    wet_mask_variable: str | None,
) -> None:
    """Check the names of the variables in ``variable_map``.

    A name that no process reads raises ``ValueError`` if it is nearly that of
    a variable that one does read, and gives a warning otherwise.
    """
    known = set(inputs)
    for process in processes:
        known.update(process.written_variables())
        known.update(getattr(process, "REGISTRY_DIAGNOSTICS", ()))
    if wet_mask_variable is not None:
        known.add(wet_mask_variable)
    for name in variable_map or ():
        if name in known:
            continue
        close = _closest(name, known, cutoff=0.8)
        if close is not None:
            raise ValueError(
                f"variable_map: no process reads {name!r}. Did you mean {close!r}?"
            )
        warnings.warn(
            f"variable_map: no process reads {name!r}, so it has no effect on "
            f"the reactions.",
            UserWarning,
            stacklevel=3,
        )


def _process_keys(process_name: str) -> tuple[str, ...] | None:
    """Keys that the configuration of a process can have.

    ``None`` for a process that builds itself in its own way.
    """
    if process_name == "riverine":
        return ("configuration_path", "time_step")
    factory = ProcessFactory.processes.get(process_name)
    # ``factory`` is the ``from_config`` function in the body of the class.
    class_name = getattr(factory, "__qualname__", "").split(".")[0]
    cls = getattr(inspect.getmodule(factory), class_name, None)
    if not inspect.isclass(cls):
        return None
    names: list[str] = []
    for base in cls.__mro__:
        if "__init__" not in base.__dict__:
            continue
        parameters = inspect.signature(base.__init__).parameters.values()
        names.extend(
            p.name for p in parameters
            if p.name != "self" and p.kind not in (p.VAR_POSITIONAL, p.VAR_KEYWORD)
        )
        # ``**kwargs`` passes the other keys on to the parent class.
        if not any(p.kind is p.VAR_KEYWORD for p in parameters):
            break
    return tuple(dict.fromkeys(names))


class _InMemorySource(DataSource):
    """Values that are already on the time steps of the model."""

    def __init__(self, variable: Variable) -> None:
        self._variable = variable

    def read(self, parameter_name: str) -> Variable:
        return self._variable


def _required(d: dict, *path):
    """Look up ``d[path[0]][path[1]]...`` and raise ``ValueError`` with the
    full key path on ``KeyError`` or on a non-mapping intermediate value.
    """
    cur = d
    for i, key in enumerate(path):
        try:
            cur = cur[key]
        except (KeyError, TypeError, IndexError):
            location = ".".join(repr(p) for p in path[: i + 1])
            raise ValueError(
                f"Missing required key {key!r} at config path: {location}"
            ) from None
    return cur


_HOTSTART_NETCDF_SUFFIXES = (".nc", ".cdf", ".netcdf4")
_HOTSTART_ZARR_SUFFIXES = (".zarr", "")


def _resolve_hotstart(
    hotstart_cfg: dict | None,
    simulation_directory_path: Path,
) -> tuple[xr.Dataset | None, datetime | str | int | None]:
    """Resolve the optional ``hotstart`` YAML block to constructor kwargs.

    Returns ``(hotstart_dataset, hotstart_timestep)``. Both ``None`` when
    the YAML block is absent. ``dataset_path`` is resolved relative to
    ``simulation_directory_path`` if not absolute. Supports netCDF
    (``.nc``, ``.cdf``, ``.netcdf4``) via ``xarray.open_dataset`` and
    Zarr (``.zarr`` or directory) via ``xarray.open_zarr``.

    Raises a descriptive ``ValueError`` naming the YAML key when the
    suffix is unsupported, when the dataset cannot be opened, or when
    a non-integer ``timestep`` cannot be parsed by ``pandas``.
    """
    if hotstart_cfg is None:
        return (None, None)
    dataset_path = hotstart_cfg.get("dataset_path")
    if dataset_path is None:
        raise ValueError(
            "hotstart YAML block must include `dataset_path` when present"
        )

    # Resolve relative to simulation_directory_path without invoking
    # ``resolve_path``'s existence validation: we want our own error
    # messages naming the YAML key to take precedence over a bare
    # ``FileNotFoundError``. The suffix check below also runs before any
    # filesystem access so unsupported suffixes are caught even when the
    # file is missing.
    raw_path = Path(dataset_path)
    if raw_path.is_absolute():
        dataset_path = raw_path
    else:
        dataset_path = simulation_directory_path / raw_path
    suffix = dataset_path.suffix.lower()

    # Enumerate supported suffixes upfront so users get a clear breadcrumb
    # naming the YAML key rather than a deep xarray traceback.
    if suffix in _HOTSTART_ZARR_SUFFIXES:
        opener = xr.open_zarr
    elif suffix in _HOTSTART_NETCDF_SUFFIXES:
        opener = xr.open_dataset
    else:
        supported = ", ".join(
            repr(s) for s in (*_HOTSTART_NETCDF_SUFFIXES, *_HOTSTART_ZARR_SUFFIXES)
        )
        raise ValueError(
            f"Unsupported file suffix {suffix!r} for "
            f"hotstart.dataset_path={str(dataset_path)!r}. "
            f"Supported suffixes: {supported}."
        )

    try:
        ds = opener(dataset_path)
    except (FileNotFoundError, OSError, ValueError) as exc:
        raise ValueError(
            f"Failed to open hotstart.dataset_path={str(dataset_path)!r}: {exc}"
        ) from exc

    timestep = hotstart_cfg.get("timestep")
    # Eagerly validate non-integer timesteps so a typo surfaces here with a
    # breadcrumb to ``hotstart.timestep`` rather than deep inside
    # ``Dataset.sel(method='nearest')``. Integer indexing is
    # routed through ``isel`` downstream and is left untouched. ``bool`` is
    # a subclass of ``int`` in Python; reject it explicitly because
    # ``timestep: true`` in YAML is never meaningful.
    is_int_index = isinstance(timestep, int) and not isinstance(timestep, bool)
    if timestep is not None and not is_int_index:
        try:
            pd.to_datetime(timestep)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError(
                f"Could not parse hotstart.timestep={timestep!r} as a "
                f"datetime: {exc}"
            ) from exc
    return (ds, timestep)


def _resolve_wet_mask(
    wet_mask_cfg: dict | None,
) -> tuple[str | None, float]:
    """Resolve the optional ``wet_mask`` YAML block to constructor kwargs.

    Returns ``(wet_mask_variable, wet_mask_threshold)``. ``(None, 0.0)``
    when the YAML block is absent.
    """
    if wet_mask_cfg is None:
        return (None, 0.0)
    variable = wet_mask_cfg.get("variable")
    if variable is None:
        raise ValueError(
            "wet_mask YAML block must include `variable` when present"
        )
    threshold = float(wet_mask_cfg.get("threshold", 0.0))
    return (variable, threshold)


def _init_processes(
    config: dict,
    variable_registry: VariableRegistry,
    default_time_step: timedelta,
) -> list[Process]:
    """Construct Process instances from the YAML ``processes:`` block.

    Routes through ``ProcessFactory.from_config`` keyed on the process
    name. ``riverine`` is special-cased to receive the model-level
    ``start_datetime`` / ``end_datetime`` because the underlying
    ``ClearwaterRiverine`` is a standalone solver that needs the time
    range up front; all other Process classes derive time information
    from the registry and the per-substep ``time`` argument to ``run``.
    """
    process_instances: list[Process] = []
    for process_spec in config["processes"]:
        process_name, process_config = (
            *process_spec.keys(),
            *process_spec.values(),
        )

        process_config = process_config if process_config is not None else {}
        valid = _process_keys(process_name)
        if valid is not None:
            _check_keys(process_config, valid, f"processes.{process_name}")
        if "time_step" not in process_config:
            process_config["time_step"] = default_time_step
        if not isinstance(process_config["time_step"], timedelta):
            process_config["time_step"] = pd.to_timedelta(
                process_config["time_step"]
            )

        # riverine is a standalone solver and needs the datetime range
        # from the model config.
        if process_name.lower() == "riverine":
            process_config["start_datetime"] = pd.to_datetime(
                config["model"]["start_datetime"]
            )
            process_config["end_datetime"] = pd.to_datetime(
                config["model"]["end_datetime"]
            )

        process_instance = ProcessFactory.from_config(
            process_name, process_config, variable_registry
        )
        # Known only now: a process collects its defaults in its constructor.
        defaults = getattr(process_instance, "DEFAULTS", None)
        if defaults:
            _check_keys(
                process_config.get("parameters"),
                defaults,
                f"processes.{process_name}.parameters",
            )
        process_instances.append(process_instance)

    return process_instances


def _init_model_data(
    config: dict,
    variables: set[str],
    start_time: datetime,
    end_time: datetime,
    time_step: timedelta,
) -> dict[str, DataSource | ChunkedDataSource]:
    """Wire raw data sources into a model-input zarr store and per-variable
    DataSource handles.

    For each variable consumed by any Process, locate its source in the
    YAML ``data_sources:`` block, read the raw values, resample to the
    model time step, and write into a per-simulation zarr store. The
    result is a dict mapping variable names to DataSource instances that
    the Model uses for time-indexed reads at run time.

    Float data sources are passed on directly, because a constant needs no
    resampling. A variable with one value per cell stays in memory, with or
    without a time axis. One source can supply several variables.
    """
    sources = _init_data_sources(config)
    source_variable_map = _parse_variable_map(config["variable_map"])

    data_store = ZarrDataStore(
        store_path=config["model"]["simulation_directory"] / "model_inputs.zarr",
        start_date=start_time,
        end_date=end_time,
        time_step=time_step,
        variables=variables,
    )

    model_input_data_source = ZarrDataSource(store_path=data_store.store_path)

    variable_data_sources: dict[str, DataSource | ChunkedDataSource] = {}

    for source_name, variable_parameter_map in source_variable_map.items():
        if source_name not in sources:
            raise KeyError(f"Source {source_name} not found in configuration")

        source = sources[source_name]
        if isinstance(source, FloatDataSource):
            for variable_name in variable_parameter_map:
                variable_data_sources[variable_name] = source
            continue

        for variable_name, parameter_name in variable_parameter_map.items():
            # ``_check_variable_names`` has given a warning for these.
            if variable_name not in variables:
                continue

            data = source.read(parameter_name)
            time_dimension = data.time_dimension
            values = data.get_data()
            if time_dimension is None:
                variable_data_sources[variable_name] = _InMemorySource(
                    DataArrayVariable(
                        values.rename(variable_name),
                        time_dimension=None,
                        space_dimension=list(values.dims),
                    )
                )
                continue
            if len(values.dims) > 1:
                data.resample(new_time_frequency=time_step, origin=start_time)
                data.subset_time(start_time, end_time)
                variable_data_sources[variable_name] = _InMemorySource(data)
                continue

            # Resample first: the values at the start and end times can need
            # the samples just outside the run.
            data.resample(new_time_frequency=time_step, origin=start_time)
            data.subset_time(start_time, end_time)
            data = _rename_parameter(
                variable=data,
                parameter_name=parameter_name,
                variable_name=variable_name,
            )
            data_store.write(data, variable_name)
            variable_data_sources[variable_name] = model_input_data_source

    return variable_data_sources


def _parse_variable_map(
    variable_map: dict[str, str],
) -> dict[str, dict[str, str | None]]:
    """Convert the user-facing ``variable_map`` block to a source-keyed dict.

    The YAML's ``variable_map`` is keyed by variable name and values
    are ``"source_name|parameter_name"`` strings (or just ``"source_name"``
    if the source uses the same name for the parameter). This helper
    inverts the mapping so the caller can iterate by source.
    """
    parsed_map: dict[str, dict[str, str | None]] = {}
    for variable_name, source_specification in variable_map.items():
        if len(source_specification.split("|")) == 2:
            source_name, parameter_name = source_specification.split("|")
        else:
            source_name, parameter_name = source_specification, None

        if parsed_map.get(source_name) is None:
            parsed_map[source_name] = {}
        parsed_map[source_name][variable_name] = parameter_name

    return parsed_map


def _init_data_sources(config: dict) -> dict[str, DataSource]:
    """Instantiate the DataSource subclasses listed in ``data_sources:``.

    Currently supports ``csv`` and ``float`` providers. Source names
    cannot contain ``|`` (that character is reserved for the
    ``variable_map`` parser).
    """
    data_source: dict[str, DataSource] = {}
    for source_name, source_config in config["data_sources"].items():
        provider_name = source_config["provider"]
        if "|" in source_name:
            raise ValueError(
                f"Invalid source name: {source_name}. Source names cannot "
                f"contain the '|' character."
            )
        if provider_name.lower() == "csv":
            data_source[source_name] = CSVDataSource(**source_config["data"])
        elif provider_name.lower() == "float":
            data_source[source_name] = FloatDataSource(**source_config["data"])
        else:
            raise ValueError(
                f"Unknown data or unsupported data provider type: "
                f"`{provider_name}` for data_source {source_name}"
            )
    return data_source


def _rename_parameter(
    variable: Variable,
    parameter_name: str,
    variable_name: str,
) -> ArrayLike:
    """Rename a raw variable's data to the canonical model-side name."""
    if isinstance(variable.get(), xr.Dataset):
        return variable.get().rename({parameter_name: variable_name})
    elif isinstance(variable.get(), xr.DataArray):
        return variable.get().rename(variable_name)


__all__ = ["init_from_file", "init_from_config"]
