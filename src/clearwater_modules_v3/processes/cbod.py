"""v3 NSM1 CBOD Process.

CBOD (carbonaceous biochemical oxygen demand) is one state with one
oxidation rate. v1 also allows several CBOD groups, each with its own rate;
this process covers a single group.

Kinetics (mirrors v1 ``processes.py:2334-2422``):

    dCBOD/dt = -kbod_tc * DOX / (KsOxbod + DOX) * CBOD     # oxidation
               -ksbod_tc * CBOD                             # settling (1/d)

where:

* ``kbod_tc = arrhenius_correction(kbod_20, kbod_theta, T)``
* ``ksbod_tc = arrhenius_correction(ksbod_20, ksbod_theta, T)``
* ``KsOxbod`` is the DOX half-saturation for CBOD oxidation
* ``DOX`` is read from the registry. Without ``oxygen_dissolved``, or with
  ``use_DOX=False``, the oxidation is first order, ``kbod_tc * CBOD``, as in
  v1 and Fortran (``modCBOD.f90:109``).

CBOD settling is a first-order rate (1/d at 20 deg C), not a settling
velocity. Fortran NSM1 ``modCBOD.f90:114`` and QUAL2E apply
``ksbod_tc * CBOD`` with no depth division. The Arrhenius coefficient for
settling is ``ksbod_theta = 1.024`` (Bowie 1985 / QUAL2E), not the oxidation
value ``1.047``. See ``docs/clearwater_modules_v3_nsm1_research_2_3_ksbod.md``
and ``parameter_defaults_corrections.md`` Section 2.3.

With the default ``ksbod_20=0`` CBOD does not settle.

The oxidation rate ``self.cbod_oxidation_rate`` is stored after ``run`` and
read by DOX as a sink.
"""

from __future__ import annotations

from datetime import datetime, timedelta
import logging
from typing import TYPE_CHECKING

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.parameters.cbod import DEFAULTS as CBOD_DEFAULTS
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
)
from clearwater_modules_v3.utils.wet_cells import zero_in_dry_cells


if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


logger = logging.getLogger(__name__)



class CBOD(Process):
    """v3 NSM1 single-group CBOD Process.

    Forward Euler integrator advances CBOD by ``dt_days = time_step / 86400``
    each substep:

        cbod_new = cbod + (-oxidation_rate - settling_rate) * dt_days

    Negative cells are clipped to zero via ``clip_negative_state`` with
    diagnostics on ``self.diagnostics`` (a v3 ``Diagnostics`` instance,
    or the v3 Model's run-level diagnostics if ``init_process`` is
    called with a v3 Model).
    """

    variables = [
        "cbod",
        "water_temperature",
        "depth",
        "oxygen_dissolved",
    ]

    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["cbod"]

    # Class-level v3 defaults, from ``parameters.cbod``.
    DEFAULTS: dict[str, float | int | bool] = CBOD_DEFAULTS

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # ``cbod_oxidation_rate`` is the preserved attribute name DOX and
    # Carbon read via getattr (sibling-consumer contract).
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "cbod_oxidation_rate",
        "cbod_settling_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        """Initialize the CBOD process.

        Args:
            parameters: Optional dict of v3 CBOD parameter overrides.
                Merged with the class-level ``DEFAULTS``
                (``clearwater_modules_v3.parameters.cbod.DEFAULTS``).
                Unknown keys are warned and ignored. Recognized keys
                include ``KsOxbod``, ``kbod_20``, ``ksbod_20``,
                ``kbod_theta``, ``ksbod_theta``, ``use_DOX``.
            time_step: Substep cadence for this Process.
        """
        user_params = parameters or {}
        unknown_keys = set(user_params) - set(self.DEFAULTS)
        for key in sorted(unknown_keys):
            logger.warning(
                "CBOD: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in CBOD_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k in unknown_keys:
            merged.pop(k)
        for k, v in merged.items():
            setattr(self, k, v)

        # Oxidation rate of the current step, read by DOX as a sink (mg-O2/L/d;
        # 1 mg-CBOD == 1 mg-O2 by definition).
        self.cbod_oxidation_rate: ArrayLike = 0.0
        self.cbod_settling_rate: ArrayLike = 0.0

        # Whether the message about missing oxygen has been logged.
        self._warned_missing_dox = False

        # Diagnostics handle: a fresh v3 ``Diagnostics`` until
        # ``init_process`` overrides with the v3 Model's run-level
        # handle. v2 Models do not provide ``model.diagnostics``.
        self.diagnostics: Diagnostics = Diagnostics()

        Process.__init__(self, time_step)

    @ProcessFactory.register("cbod")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "CBOD":
        return CBOD(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Capture the v3 Model's run-level Diagnostics handle if present.

        """
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance CBOD by one substep using Forward Euler.

        Reads the states and forcings, computes the rates, and takes one
        Forward Euler step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.
        """
        # --- State and forcing reads ---
        cbod = registry.get_at_time("cbod", time)
        water_temperature = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        dox = None
        if self.use_DOX and "oxygen_dissolved" in registry:
            dox = registry.get_at_time("oxygen_dissolved", time)
        elif self.use_DOX and not self._warned_missing_dox:
            logger.warning(
                "CBOD: 'oxygen_dissolved' is not in the registry; the "
                "oxidation rate is not limited by oxygen. Supply "
                "'oxygen_dissolved' to limit it, or set use_DOX=False."
            )
            self._warned_missing_dox = True

        # --- Fused rate composition ---
        rate, components = self._change_with_components(
            cbod=cbod,
            water_temperature=water_temperature,
            depth=depth,
            dox=dox,
        )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        # ``cbod_oxidation_rate`` is consumed by DOX and Carbon via
        # getattr; preserved attribute name.
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days ---
        dt_days = self.time_step.total_seconds() / 86400.0
        cbod_new = cbod + rate * dt_days

        # --- Set negative values to zero and log them ---
        cbod_new = clip_negative_state(cbod_new, "cbod", self.diagnostics)

        # --- Persist primary output ---
        registry.set_at_time("cbod", time, cbod_new)

        # --- Opportunistic diagnostic registry writes ---
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])

    # ------------------------------------------------------------------
    # Rate-composition helpers
    # ------------------------------------------------------------------

    def _change_with_components(
        self,
        *,
        cbod: ArrayLike,
        water_temperature: ArrayLike,
        depth: ArrayLike,
        dox: ArrayLike | None,
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for CBOD.

        ``rate`` is the net per-day CBOD rate of change (mg-O2/L/d) —
        the sum of the negated oxidation and settling sinks. The
        positive-magnitude oxidation and settling terms are exposed in
        the components dict.
        """
        # Temperature-corrected rate constants (Arrhenius / van't Hoff).
        kbod_tc = arrhenius_correction(
            water_temperature, self.kbod_20, self.kbod_theta
        )
        ksbod_tc = arrhenius_correction(
            water_temperature, self.ksbod_20, self.ksbod_theta
        )

        # Oxidation rate (mg-O2/L/d). Monod attenuation by DOX when
        # use_DOX is True and DOX is supplied; otherwise first-order in CBOD.
        if self.use_DOX and dox is not None:
            # The denominator is 0 only without oxygen and with KsOxbod = 0;
            # there is then no oxidation.
            denominator = self.KsOxbod + dox
            denominator = denominator + (denominator == 0.0)
            oxidation_rate = kbod_tc * dox / denominator * cbod
        else:
            oxidation_rate = kbod_tc * cbod

        # Settling rate (mg-O2/L/d). ``ksbod`` is a first-order rate (1/d at
        # 20 deg C), so the form is ``ksbod_tc * cbod`` with no depth
        # division, as in Fortran ``modCBOD.f90:114`` and QUAL2E. ``depth`` is
        # read from the registry but not used by this term.
        settling_rate = ksbod_tc * cbod

        oxidation_rate = zero_in_dry_cells(oxidation_rate, depth)
        settling_rate = zero_in_dry_cells(settling_rate, depth)

        rate = -oxidation_rate - settling_rate

        components = {
            "cbod_oxidation_rate": oxidation_rate,
            "cbod_settling_rate": settling_rate,
        }

        return rate, components
