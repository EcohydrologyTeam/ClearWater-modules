"""ClearWater-Riverine transport as an APL process."""

from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path
from typing import TYPE_CHECKING
import warnings

import numpy as np
import xarray as xr

from clearwater_data.variables import DataArrayVariable, VariableRegistry

from clearwater_modules_v3.processes.base import Process, ProcessFactory

# clearwater_riverine is imported inside the methods that use it, so that the
# processes package can be imported without it.
if TYPE_CHECKING:
    import clearwater_riverine as cwr
    from clearwater_modules_v3.model import Model


class Riverine(Process):
    """Transport of all constituents by one ClearWater-Riverine step.

    The other processes get the transported constituents under their canonical
    names, and the hydraulic variables of each cell in SI units: ``depth``
    (m), ``velocity`` (m/s), ``volume`` (m3) and ``wetted_surface_area`` (m2).
    A HEC-RAS file in US customary units is converted. ``velocity`` is not
    replaced if the configuration has a source for it.

    ``flow``, ``topwidth``, ``slope`` and ``shear_velocity``, which some
    reaeration formulas need, are not supplied. Flow and top width belong to
    the cross section of a channel, which usually has several cells, and the
    formulas were fitted to the slope of a reach. Give them as data sources to
    use those formulas.

    Attached algae (``Ab``) and organic matter in the bed (``POM``) do not move
    with the water. Give ``benthic_algae`` and ``pom`` as data sources of the
    model. If Riverine has a constituent ``Ab`` or ``POM``, its initial
    condition is used when there is no data source, and the constituent that
    Riverine transports has no effect on the reactions.

    ``Riverine`` must be the first process in the model, and its time step must
    equal the model time step and the hydrodynamic output interval, because
    each :py:meth:`run` advances the transport by one interval.
    """

    variables = []
    is_transport = True

    # Constituent name in Riverine -> canonical registry name.
    _MESH_TO_CANONICAL = {
        "Ap": "algae_floating",
        "NH4": "ammonium",
        "NO3": "nitrate",
        "OrgN": "organic_nitrogen",
        "N2": "n2",
        "TIP": "tip",
        "OrgP": "organic_phosphorus",
        "POC": "poc",
        "DOC": "doc",
        "DIC": "dic",
        "CBOD": "cbod",
        "DOX": "oxygen_dissolved",
        "Alk": "alkalinity",
        "PX": "pathogen",
    }

    # Constituents of the bed, which the water does not carry.
    _BED_CONSTITUENTS = {
        "Ab": "benthic_algae",
        "POM": "pom",
    }

    # Hydraulic variables that Riverine holds in the units of the HEC-RAS
    # file -> (name in SI units, power of the length in the unit).
    _SI_VARIABLES = {
        "volume": ("volume_si", 3),
        "wetted_surface_area": ("wetted_surface_area_si", 2),
    }

    def __init__(
        self,
        riverine_instance: cwr.ClearwaterRiverine,
        time_step: timedelta = timedelta(seconds=30),
    ) -> None:
        self.riverine_instance = riverine_instance
        self._supplies_velocity = False
        # Source array and converted array by registry name, so that a window
        # is converted once and not at every step.
        self._converted: dict[str, tuple] = {}
        Process.__init__(self, time_step)

    @staticmethod
    def from_file_path(
        configuration_path: str | Path,
        variable_registry: VariableRegistry,
        start_datetime: str | datetime,
        end_datetime: str | datetime,
        time_step: timedelta = timedelta(seconds=30),
    ) -> "Riverine":
        import clearwater_riverine as cwr  # lazy: only riverine consumers need CWR

        return Riverine(
            cwr.ClearwaterRiverine(
                config_filepath=configuration_path,
                start_datetime=start_datetime,
                end_datetime=end_datetime,
                variable_registry=variable_registry,
            ),
            time_step,
        )

    @ProcessFactory.register("riverine")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "Riverine":
        return Riverine.from_file_path(**config, variable_registry=variable_registry)

    def _coupling_flags(self) -> dict:
        """Per-constituent two-way coupling flags from the riverine instance.

        Returns ``{mesh_name: bool}``. The dict is empty, which means
        two-way for every constituent, when the instance has no
        ``constituent_coupling()`` accessor.
        """
        getter = getattr(self.riverine_instance, "constituent_coupling", None)
        if getter is None:
            return {}
        return dict(getter())

    def _check_one_way_constituents(self, model: "Model") -> None:
        """Raise if one-way coupling is set where it cannot be applied.

        One-way coupling gives the reactions a copy of a transported
        constituent under its canonical name. A constituent whose Riverine
        name is itself the name that a process writes, such as
        ``water_temperature``, has no second name to hold the copy, so the
        process would change the transported field in spite of the setting.
        """
        for name, two_way in self._coupling_flags().items():
            if two_way or name in self._MESH_TO_CANONICAL:
                continue
            writers = [
                process.process_name()
                for process in getattr(model, "processes", ())
                if name in (getattr(process, "output_variables", None) or ())
            ]
            if writers:
                raise ValueError(
                    f"two_way_coupling: false cannot be applied to {name!r}, "
                    f"because {writers!r} writes to the same variable that "
                    f"Riverine transports. Remove the setting, or transport a "
                    f"second constituent under another name (for example "
                    f"'{name}_transport') to keep a field without reactions."
                )

    def _warn_about_sources(self, model: "Model", registry: VariableRegistry) -> None:
        """Warn about states that a data source gives and water should carry."""
        mesh = self.riverine_instance.mesh
        constituents = {
            canonical: name for name, canonical in self._MESH_TO_CANONICAL.items()
        }
        constituents["water_temperature"] = "water_temperature"
        written = {
            name
            for process in getattr(model, "processes", ())
            for name in (getattr(process, "output_variables", None) or ())
        }
        for canonical, name in constituents.items():
            if name in mesh:
                if canonical != name and canonical in registry:
                    warnings.warn(
                        f"{canonical!r} is given to the model and is also the "
                        f"Riverine constituent {name!r}. The initial and boundary "
                        f"conditions of Riverine are used.",
                        UserWarning,
                        stacklevel=3,
                    )
            elif canonical in written and canonical in registry:
                warnings.warn(
                    f"{canonical!r} changes by reactions in each cell but is not "
                    f"transported. Add the constituent {name!r} to the Riverine "
                    f"configuration to transport it.",
                    UserWarning,
                    stacklevel=3,
                )

    def registry_aliases(self) -> dict[str, str]:
        """Riverine name of each two-way constituent, by canonical name.

        ``Model`` uses it to write a saved canonical variable, such as
        ``ammonium``, to the array that is transported, ``NH4``.
        """
        mesh = self.riverine_instance.mesh
        coupling = self._coupling_flags()
        return {
            canonical: name
            for name, canonical in self._MESH_TO_CANONICAL.items()
            if name in mesh and coupling.get(name, True)
        }

    def _meters_per_unit(self) -> float:
        """Length unit of the HEC-RAS file in meters."""
        return 1.0 / getattr(self.riverine_instance, "length_units_per_meter", 1.0)

    def si_names(self) -> dict[str, str]:
        """Names of the variables that hold the hydraulics in SI units.

        Empty for a file in SI units, whose variables need no conversion.
        """
        if self._meters_per_unit() == 1.0:
            return {}
        return {name: si_name for name, (si_name, _) in self._SI_VARIABLES.items()}

    def _register_si(
        self, registry: VariableRegistry, name: str, source: xr.DataArray, power: int
    ) -> None:
        """Register ``source`` under ``name``, converted to SI units.

        Boundary cells with no value, which have no water, get 0.
        """
        known = self._converted.get(name)
        if known is None or known[0] is not source:
            converted = source * self._meters_per_unit() ** power
            count = self._real_cell_count(registry)
            if count is not None:
                cells = np.arange(converted.sizes["nface"])
                boundary = xr.DataArray(cells >= count, dims="nface")
                converted = converted.where(~(boundary & converted.isnull()), 0.0)
            self._converted[name] = (source, converted)
        registry.register(
            name,
            DataArrayVariable(self._converted[name][1], space_dimension="nface"),
            overwrite=True,
        )

    @staticmethod
    def _real_cell_count(registry: VariableRegistry) -> int | None:
        """Number of cells before the boundary cells, if Riverine gives it."""
        if "nreal" not in registry:
            return None
        return int(registry.get_variable("nreal").get_data())

    def _bridge_hydraulics(self, registry: VariableRegistry) -> None:
        """Register depth, velocity, volume and area in SI units."""
        # The mean depth of the cell: "Cell Hydraulic Depth" of HEC-RAS, or
        # volume / wetted surface area, or water surface - bed.
        if "coupling_depth" not in self.riverine_instance.mesh:
            raise KeyError(
                "Riverine coupling requires 'coupling_depth' (the resolved "
                "cell mean water-column depth) from the transport mesh. Ensure "
                "the ClearWater-Riverine model is coupling-enabled "
                "(enable_coupling_depth() must have been called) or depth could "
                "not be resolved."
            )
        self._register_si(
            registry, "depth", registry.get_variable("coupling_depth").get_data(), 1
        )
        if self._supplies_velocity:
            self._register_si(
                registry, "velocity", registry.get_variable("cell_velocity").get_data(), 1
            )
        for name, si_name in self.si_names().items():
            if name in registry:
                power = self._SI_VARIABLES[name][1]
                self._register_si(
                    registry, si_name, registry.get_variable(name).get_data(), power
                )

    def _enable_velocity(self, model: "Model", registry: VariableRegistry) -> None:
        """Turn on the cell velocity if a process uses it and nobody gives it."""
        used = any(
            "velocity" in process.inputs_to_check()
            for process in getattr(model, "processes", ())
            if not process.is_transport
        )
        if not used or "velocity" in registry:
            return
        enable = getattr(self.riverine_instance, "enable_coupling_velocity", None)
        if enable is None:
            raise RuntimeError(
                "The installed ClearWater-Riverine cannot supply the velocity "
                "that the reaeration formulas need (it has no "
                "'enable_coupling_velocity'). Install a newer version of "
                "ClearWater-Riverine, or give 'velocity' (m/s) as a data source."
            )
        enable()
        self._supplies_velocity = True

    def _init_bed_constituents(self, model: "Model", registry: VariableRegistry) -> None:
        """Register the bed states that Riverine has an initial condition for."""
        start_time = getattr(model, "start_time", None)
        for name, canonical in self._BED_CONSTITUENTS.items():
            if name not in registry:
                continue
            data = registry.get_variable(name).get_data()
            initial = (
                data.isel(time=0) if start_time is None else data.sel(time=start_time)
            ).drop_vars("time", errors="ignore").astype(float)
            if canonical not in registry:
                warnings.warn(
                    f"The Riverine constituent {name!r} is attached to the bed or "
                    f"lies in it. Its initial condition is used for "
                    f"{canonical!r}, which the water does not carry. The values of "
                    f"{name!r} that Riverine transports and writes are not "
                    f"{canonical!r}. Give {canonical!r} as a data source of the "
                    f"model and remove {name!r} from the Riverine configuration.",
                    UserWarning,
                    stacklevel=2,
                )
                values = initial.copy()
            else:
                values = registry.get_variable(canonical).get_data()
                if (
                    not isinstance(values, xr.DataArray)
                    or values.dims != initial.dims
                    or not bool(values.isnull().any())
                ):
                    continue
                # Cells without a value in the file of a restart.
                values = values.where(values.notnull(), initial)
            registry.register(
                canonical,
                DataArrayVariable(values, time_dimension=None, space_dimension="nface"),
                overwrite=True,
            )

    def _bridge_mesh_to_registry(self, registry: VariableRegistry) -> None:
        """(Re)point canonical registry names at the current mesh objects.

        Idempotent and cheap: rebinds references (``copy(deep=False)``
        shares buffers). Safe to call every substep; required after
        ``update()`` so a chunk reload's freshly re-registered DataArrays
        are picked up rather than left stranded on the previous chunk's
        buffers.

        The mesh is a ``MeshView`` exposing constituents by item access
        (``mesh["Ap"]``) and membership via ``name in mesh``.

        Coupling direction is per-constituent. A two-way constituent
        (the default) is registered as ``copy(deep=False)`` so it shares
        the mesh's buffer: kinetics writes propagate back into transport.
        A one-way constituent (``two_way_coupling=False`` in the riverine
        config) is registered as ``copy(deep=True)`` so the kinetics get
        an isolated per-step snapshot of the transported value -- they
        read and react on it, but their writes do not overwrite the
        transported field (the next re-bridge re-seeds the snapshot from
        transport). Flags come from the riverine instance's public
        ``constituent_coupling()`` accessor; an instance predating that
        accessor defaults every constituent to two-way.
        """
        mesh = self.riverine_instance.mesh
        coupling = self._coupling_flags()
        for mesh_name, canonical in self._MESH_TO_CANONICAL.items():
            if mesh_name in mesh:
                two_way = coupling.get(mesh_name, True)
                bridged = mesh[mesh_name].copy(deep=not two_way)
                registry.register(
                    canonical,
                    # ``space_dimension="nface"`` lets every bridged
                    # constituent self-report the riverine mesh's spatial
                    # dimension. ``Model.__init_output_source`` reads this
                    # generically to size the model-output zarr store, so any
                    # constituent (not just water_temperature) can be an
                    # output variable. The riverine mesh's spatial axis is
                    # always ``nface``.
                    DataArrayVariable(bridged, space_dimension="nface"),
                    overwrite=True,  # re-bridge: upsert, not first-insert
                )
        self._bridge_hydraulics(registry)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """
        Initialize the riverine process.
        """
        if not hasattr(self.riverine_instance, "enable_coupling_depth"):
            raise RuntimeError(
                "The installed ClearWater-Riverine cannot supply the water depth "
                "for coupled runs (it has no 'enable_coupling_depth'). Install "
                "a newer version of ClearWater-Riverine."
            )
        self._check_one_way_constituents(model)

        def check_variable_in_registry(variable_name: str) -> None:
            if variable_name not in registry:
                raise KeyError(
                    f"Variable '{variable_name}' not found in registry. Did models initialize correctly."
                )

        # register the water temperature, volume, and surface area to the registry
        # verify required varables have initialized correctly
        check_variable_in_registry("water_temperature")
        check_variable_in_registry("volume")
        try:
            check_variable_in_registry("wetted_surface_area")
        except KeyError:
            # Temperature reads wetted_surface_area from the registry. The
            # riverine mesh does not auto-register it, so derive it from the
            # elevation-volume lookups and register it on the shared registry.
            # calculate_wetted_surface_area takes the registry (not the model
            # instance) and RETURNS a DataArrayVariable without registering it.
            import clearwater_riverine.utilities as cwr_utils  # lazy import

            registry.register(
                "wetted_surface_area",
                cwr_utils.calculate_wetted_surface_area(registry),
            )

        self._warn_about_sources(model, registry)
        self._enable_velocity(model, registry)
        self._init_bed_constituents(model, registry)

        # Turn on resolved-depth computation for this coupled run. Idempotent:
        # enables the flag, seed-computes the resolved depth for the current
        # window, and registers it under 'coupling_depth' (refreshed per chunk
        # on the riverine side). Standalone runs never call this. Must precede
        # the first _bridge_mesh_to_registry call below, which reads
        # mesh["coupling_depth"].
        self.riverine_instance.enable_coupling_depth()

        # Register the canonical names at the start time. run() does it again
        # after each update(), so that the names follow the current window.
        self._bridge_mesh_to_registry(registry)

        # A caller that runs every process at the start time has the initial
        # condition there, so the first call does nothing. ``Model`` does not
        # run the processes at that time, and turns this off.
        self.__skip_first_time_step = True

    def from_hotstart(self, state: dict) -> None:
        """Make the first call to :py:meth:`run` a full transport step.

        ``Model`` calls this because it does not run any process at the start
        time.
        """
        self.__skip_first_time_step = False

    def finalize_process(self, model, registry) -> None:
        self.riverine_instance.finalize()

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """
        Run the riverine process.
        """
        if self.__skip_first_time_step:
            self.__skip_first_time_step = False
            return

        # run the next time step
        self.riverine_instance.update()
        self._check_clock(time)

        # Chunk-safe re-bridge: re-point the canonical registry names at the
        # current mesh objects. In chunked mode, update() may load a new
        # chunk, re-registering FRESH DataArrays for the constituents and
        # average_depth; re-bridging here picks them up rather than leaving
        # the canonical names stranded on the previous chunk's buffers.
        self._bridge_mesh_to_registry(registry)

    def _check_clock(self, time: datetime) -> None:
        """Raise if Riverine is not at the model time after its step."""
        clock = getattr(self.riverine_instance, "current_time", None)
        if clock is None:
            return
        difference = abs((clock - time).total_seconds())
        if difference > 1e-3 * self.time_step_seconds:
            raise ValueError(
                f"Riverine is at {clock} after its step, but the model is at "
                f"{time}. Each step advances Riverine by one hydrodynamic "
                f"output interval, so the model time step "
                f"({self.time_step_seconds:g} s) must equal the output interval "
                f"of the hydrodynamic file."
            )
