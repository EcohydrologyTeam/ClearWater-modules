"""H2-5 source-attribution / water-age tracer Process.

Verbatim CE-QUAL-W2 (`W2_v45_ERDC25coding_2025-02-28`) generic-
constituent + water-age kinetics:

* ``ENTRY GENERIC_CONST`` (``water-quality.f90:1003``,
  source/sink ``:1037-1041``):
  ``CGSS = -CG0DK*CGQ10**(T-20) - CG1DK*CGQ10**(T-20)*CG`` (the
  light-decay / settling / SOD / reaeration extras are reserved,
  not required for decoupled source / residence tracking).
* ``ENTRY WATER_AGE`` (``water-quality.f90:1156-1159``):
  ``AGESS = 1.0/DAY`` -- a pure unit-rate clock, no decay.

State (registered ONLY when ``n_attrib_tracers > 0`` -> default off
-> bit-identical, the CH4/HxS/salinity/toxin precedent):

* ``attrib_tracer`` -- dims ``(cell, attrib_tracer)``

Per-tracer one-substep kinetics (Forward Euler + clip; the H2-3
Toxin scaffold):

    is_age == 1 :  d/dt = +1.0                          (W2 AGESS)
    else        :  fT   = q10**(T-20)  if q10 != 0 else 1
                   d/dt = -cg0*fT - decay*fT*C           (W2 GENERIC_CONST)

A conservative tracer (``decay = cg0 = 0, is_age = 0``) has
``d/dt = 0`` and conserves mass exactly (Tier-1). D2 (locked): the
biomass-tagged variant (``attrib_biomass_tag``) is a reserved inert
hook, not wired here (no W2 oracle, no headless-demo exercise path).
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

logger = logging.getLogger(__name__)


class AttributionTracer(Process):
    """Passive / first-order source-attribution + water-age tracers
    (W2 ``GENERIC_CONST`` + ``WATER_AGE``)."""

    variables = ["attrib_tracer"]

    DEFAULTS: dict[str, float | int] = {}

    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "attrib_decay_rate",   # cg0*fT + decay*fT*C (the GENERIC_CONST sink)
        "attrib_age_rate",     # 1.0 where is_age (the WATER_AGE clock)
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.attribution_tracer import (
                DEFAULTS as ATTRIB_DEFAULTS,
            )
            type(self).DEFAULTS = dict(ATTRIB_DEFAULTS)

        user_params = parameters or {}
        for key in sorted(set(user_params) - set(self.DEFAULTS)):
            logger.warning(
                "AttributionTracer: unknown parameter %r in 'parameters' "
                "dict; ignoring (not in ATTRIB_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k, v in merged.items():
            setattr(self, k, v)
        self.n_attrib_tracers = int(self.n_attrib_tracers)

        self.diagnostics: Diagnostics = Diagnostics()
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, 0.0)

    @ProcessFactory.register("attribution_tracer")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "AttributionTracer":
        return AttributionTracer(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry  # noqa: F821
    ) -> None:
        self.diagnostics = (
            getattr(model, "diagnostics", None) or self.diagnostics
        )

    def _per_tracer(self, name: str) -> xr.DataArray:
        """Per-tracer coefficient as a ``(attrib_tracer,)`` DataArray.
        A scalar default broadcasts uniformly; a length-N list/array
        parameterizes each tracer (W2 ``CG1DK(jg)``/``CGQ10(jg)``)."""
        v = getattr(self, name)
        arr = np.asarray(v, dtype=float)
        if arr.ndim == 0:
            arr = np.full(self.n_attrib_tracers, float(arr))
        return xr.DataArray(arr, dims=("attrib_tracer",))

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance ``attrib_tracer`` one substep (Forward Euler).
        ``n_attrib_tracers <= 0`` or state absent -> nothing
        read/written -> bit-identical to the integrated base."""
        if self.n_attrib_tracers <= 0 or "attrib_tracer" not in registry:
            return

        c = registry.get_at_time("attrib_tracer", time)
        water_temperature = registry.get_at_time("water_temperature", time)

        decay = self._per_tracer("attrib_decay")
        cg0 = self._per_tracer("attrib_cg0")
        q10 = self._per_tracer("attrib_q10")
        is_age = self._per_tracer("attrib_is_age")

        # W2 GENERIC_CONST Arrhenius branch: fT = CGQ10**(T-20) when
        # CGQ10 /= 0, else 1 (no temperature correction). Use a safe
        # base (1.0 where CGQ10==0; 1**x == 1) so the inactive tracers
        # never evaluate 0**(negative) -> exactly equivalent, no
        # divide warning. (cell,) x (attrib_tracer,) -> (cell,
        # attrib_tracer) by broadcasting.
        q10_base = xr.where(q10 != 0.0, q10, 1.0)
        f_t = q10_base ** (water_temperature - 20.0)
        decay_rate = cg0 * f_t + decay * f_t * c          # GENERIC_CONST sink
        age_rate = xr.ones_like(c)                         # W2 AGESS = 1/DAY

        is_age_b = is_age == 1
        d_dt = xr.where(is_age_b, age_rate, -decay_rate)

        dt_days = self.time_step.total_seconds() / 86400.0
        c_new = clip_negative_state(
            c + d_dt * dt_days, "attrib_tracer", self.diagnostics
        )
        registry.set_at_time("attrib_tracer", time, c_new)

        self.attrib_decay_rate = xr.where(is_age_b, 0.0, decay_rate)
        self.attrib_age_rate = xr.where(is_age_b, age_rate, 0.0)
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, getattr(self, name))
