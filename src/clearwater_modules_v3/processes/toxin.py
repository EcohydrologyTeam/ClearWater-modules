"""H2-3 cyanotoxin tracer Process.

CE-QUAL-W2 v2026.02 ``ALGAE_TOXINS`` (``w2modules.F90:553-563``;
kinetics ``water-quality.f90:1780-1805``), the floating-phytoplankton
four-toxin model (W2's toxin module is tied to the ``ALG`` array;
benthic-mat toxin is beyond W2 ALGAE_TOXINS -> a documented future v3
extension, not implemented here).

State (registered ONLY when ``n_toxins > 0`` -> default off ->
bit-identical, the CH4/HxS/salinity precedent):

* ``toxin_intra``  -- intracellular toxin, dims ``(cell, toxin)``
* ``toxin_extra``  -- extracellular (dissolved) toxin, ``(cell, toxin)``

Per-toxin one-substep kinetics (D-H23-STATE group-aggregated; verbatim
W2 source terms, mass-balanced reading):

    production       = CTP * CTB * biomass            (W2 IN_TOXIN +=)
    mortality_release= CTP * CTB * algal_death_flux   (W2 CTESS +=, AMR*ALG)
    d_intra = production - mortality_release - CTREL*intra
    d_extra = mortality_release + CTREL*intra - CTD*extra

``biomass`` and ``algal_death_flux`` are the group-collapsed
``algae_floating`` state and the FloatingAlgae ``algal_death_rate``
cache (already carries the H2-1 double-limb + H2-2 ``am_low_do``
mortality). Toxin is a non-conserved tracer by design: its Tier-1
invariant is ``production = d(intra)+d(extra)+cumulative CTD*extra``.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging

import numpy as np
import xarray as xr

from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
)
from clearwater_modules_v3.utils.multigroup import collapse_groups

logger = logging.getLogger(__name__)


def _to_cell(value: ArrayLike) -> ArrayLike:
    """Collapse a possibly per-group algal array to ``(cell,)``; pass
    a scalar (0.0 when the cache is unset) through."""
    if isinstance(value, xr.DataArray):
        return collapse_groups(value)
    return value


class Toxin(Process):
    """Floating-phytoplankton cyanotoxin tracer (W2 ALGAE_TOXINS)."""

    variables = ["toxin_intra", "toxin_extra"]

    DEFAULTS: dict[str, float | int] = {}

    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "toxin_production_rate",       # CTP*CTB*biomass (intra source)
        "toxin_mortality_release_rate",  # CTP*CTB*algal_death (intra->extra)
        "toxin_decay_rate",            # CTD*extra (extracellular sink)
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.toxin import (
                DEFAULTS as TOXIN_DEFAULTS,
            )
            type(self).DEFAULTS = dict(TOXIN_DEFAULTS)

        user_params = parameters or {}
        for key in sorted(set(user_params) - set(self.DEFAULTS)):
            logger.warning(
                "Toxin: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in TOXIN_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k, v in merged.items():
            setattr(self, k, v)
        self.n_toxins = int(self.n_toxins)

        self.use_floating_algae = False
        self.floating_algae_process = None
        self.diagnostics: Diagnostics = Diagnostics()
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, 0.0)

    @ProcessFactory.register("toxin")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "Toxin":
        return Toxin(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry  # noqa: F821
    ) -> None:
        self.diagnostics = (
            getattr(model, "diagnostics", None) or self.diagnostics
        )
        if hasattr(model, "has_process") and model.has_process(
            "FloatingAlgae"
        ):
            self.use_floating_algae = True
            self.floating_algae_process = model.get_process("FloatingAlgae")

    def _per_toxin(self, name: str, like: xr.DataArray) -> xr.DataArray:
        """Per-toxin coefficient as a ``(toxin,)`` DataArray. A scalar
        default broadcasts uniformly; a length-n_toxins list/array
        parameterizes each toxin (W2 ``CTP(t)``/``CTB(t)``/...)."""
        v = getattr(self, name)
        arr = np.asarray(v, dtype=float)
        if arr.ndim == 0:
            arr = np.full(self.n_toxins, float(arr))
        return xr.DataArray(arr, dims=("toxin",))

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance toxin_intra/toxin_extra one substep (Forward Euler).
        ``n_toxins <= 0`` or state absent -> nothing read/written ->
        bit-identical to the integrated base."""
        if self.n_toxins <= 0 or "toxin_intra" not in registry:
            return

        intra = registry.get_at_time("toxin_intra", time)
        extra = registry.get_at_time("toxin_extra", time)

        if self.use_floating_algae and self.floating_algae_process is not None:
            biomass = _to_cell(registry.get_at_time("algae_floating", time))
            death = _to_cell(
                getattr(self.floating_algae_process, "algal_death_rate", 0.0)
            )
        else:
            biomass = 0.0
            death = 0.0

        ctp = self._per_toxin("toxin_prod_frac", intra)
        ctb = self._per_toxin("toxin_yield", intra)
        ctrel = self._per_toxin("toxin_release", intra)
        ctd = self._per_toxin("toxin_decay", intra)

        # (cell,) * (toxin,) -> (cell, toxin) by xarray broadcasting.
        production = ctp * ctb * biomass
        mortality_release = ctp * ctb * death
        decay = ctd * extra

        dt_days = self.time_step.total_seconds() / 86400.0
        d_intra = production - mortality_release - ctrel * intra
        d_extra = mortality_release + ctrel * intra - decay

        intra_new = clip_negative_state(
            intra + d_intra * dt_days, "toxin_intra", self.diagnostics
        )
        extra_new = clip_negative_state(
            extra + d_extra * dt_days, "toxin_extra", self.diagnostics
        )
        registry.set_at_time("toxin_intra", time, intra_new)
        registry.set_at_time("toxin_extra", time, extra_new)

        self.toxin_production_rate = production
        self.toxin_mortality_release_rate = mortality_release
        self.toxin_decay_rate = decay
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(
                    name, time, getattr(self, name)
                )
