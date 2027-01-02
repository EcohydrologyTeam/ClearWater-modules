"""v3 NSM1 Particulate Organic Matter (POM) Process.

Kinetics follow v1 ``clearwater_modules/nsm1/processes.py`` lines
2185-2329 (``kpom_tc``, ``POM_algal_settling``, ``POM_dissolution``,
``POM_POC_settling``, ``POM_benthic_algae_mortality``, ``POM_burial``,
``dPOMdt``, ``POM``):

    dPOM/dt =   POM_algal_settling             (floating algae source)
              - POM_dissolution                (bed decay sink)
              + POM_POC_settling               (POC settling source)
              + POM_benthic_algae_mortality    (benthic algae source)
              - POM_burial                     (sediment loss)

Where (per v1):

    POM_algal_settling          = vsap * Ap * rda / h2          ; rda = AWd/AWa
    POM_dissolution             = kpom_tc * POM                 ; at the bed temperature
    POM_POC_settling            = vsoc * POC / h2 / fcom
    POM_benthic_algae_mortality = Ab * kdb_tc * Fb * (1 - Fw) / h2
    POM_burial                  = vb * POM / h2

The dissolution rate uses ``sediment_temperature`` when it is in the
registry, and otherwise ``water_temperature``. Fortran does the same
(``modPOM.f90:87``, ``modMain.f90:2150-2151``). v1 always uses the water
temperature.

POM is normalized by ``h2`` (active sediment layer thickness, m), not by
water depth.

The POM state is the **bed-sediment** organic matter, not the water-column
POM. It is Fortran ``POM2``, where the "2" is Di Toro's "layer 2", the
lower anaerobic sediment layer; v1 and v3 name it ``POM``. ``h2 = 0.1`` m
matches the Di Toro (2001) / QUAL2K v2.11 Section 5.6 thickness ``H_2`` of
that layer (approx 10 cm). Dividing by ``h2`` converts areal water-column
fluxes (m * mg/L/d) into bed concentration changes (mg/L/d). One layer with
first-order dissolution and burial is modeled, as in v1 and Fortran. See
Section 2.5 of ``parameter_defaults_corrections.md``.

Forward Euler: rates are 1/d,
``dt_days = time_step.total_seconds() / 86400``, ``state_new = state +
rate * dt_days``, then ``clip_negative_state`` with diagnostics, then
``set_at_time``.

Where the dissolved POM carbon goes: by default it leaves the POM state and
is not added to any water-column state, as in the Fortran (``modPOM.f90``
dissolves POM2 to DOM2 inside the bed) and in v1. Its oxygen use and DIC
release are represented by the prescribed sediment oxygen demand
(``SOD_20`` on DOX), which removes oxygen and returns ``SOD / roc`` of DIC.
Setting ``pom_dissolution_to_doc=True`` adds the dissolved carbon to
water-column DOC, where its oxidation uses oxygen in addition to SOD. A
user who turns it on should lower ``SOD_20`` to the part of the demand that
does not come from this POM.

Rates read from FloatingAlgae and BenthicAlgae (mg/L/d):

* ``algal_pom_from_settling_rate``    -- v1 ``vsap * Ap * rda / h2``
* ``balgae_pom_from_mortality_rate``  -- v1 ``kdb_tc * Ab * Fb * (1 - Fw)
                                          / h2``

With ``pom_dissolution_to_doc=True``, POM also stores
``pom_doc_source_rate`` for Carbon to read as a DOC source, in mg-C/L/d of
water: ``fcom * kpom_tc * pom * h2 / depth``. The dissolution rate
(``kpom_tc * pom``, mg-D/L of bed/d) is multiplied by ``fcom`` (mg-C per
mg-D, the carbon fraction of organic dry weight) and by ``h2 / depth``
(bed volume to water-column volume), which conserves carbon.
"""

from datetime import datetime, timedelta
import logging

import numpy as np
import xarray as xr

from clearwater_modules_v3.parameters.shared import share_parameters
from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_data.variables import VariableRegistry
from clearwater_data.custom_types import ArrayLike

from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import clip_negative_state
from clearwater_modules_v3.utils.wet_cells import zero_in_dry_cells

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from model import Model


logger = logging.getLogger(__name__)


# Inline fallback defaults for parameters that live in v3 ``global_vars``
# / ``global_parameters`` rather than in ``pom`` itself. Used only when
# the user does not pass them in the ``parameters`` dict.
_POM_GLOBAL_DEFAULTS = {
    "vsoc": 0.01,    # m/d; POC settling velocity (v3 global_vars)
    "fcom": 0.4,     # unitless; fraction of sediment as combustible OM (v3 global_vars)
    "vb": 6.85e-6,   # m/d; sediment burial velocity (= 0.0025 m/yr = 0.25 cm/yr; matches v3 global_vars)
    "use_Algae": True,
    "use_Balgae": True,
    "use_POC": True,
}


class POM(Process):
    """v3 NSM1 Particulate Organic Matter Process.

    State variable: ``pom`` (mg/L).

    Sources / sinks (per v1 NSM1):
      * Floating algae settling -> POM (source)
      * POC settling            -> POM (source)
      * Benthic algae mortality -> POM (source, fraction routed to water)
      * POM dissolution         -> bed decay, or DOC when
        ``pom_dissolution_to_doc`` is True (sink)
      * POM burial              -> sediment (sink)
    """

    variables = ["pom", "water_temperature", "depth"]
    optional_variables = ("poc", "sediment_temperature")

    # Class-level v3 defaults, loaded on first instantiation.
    # State that ``run`` writes. Cells without water, and cells outside the wet
    # mask, keep these values; see ``processes/base.py``.
    output_variables = ["pom"]

    # Processes whose rates POM reads in ``run``. Those in the model must
    # be listed before POM.
    upstream_processes = ("FloatingAlgae", "BenthicAlgae")

    DEFAULTS: dict[str, float | int | bool] = {}

    # Diagnostics that ``run`` writes when the same name is in the registry.
    # Each one is a ``self.<name>`` attribute set in
    # ``_change_with_components``.
    #
    # Note: ``pom_doc_source_rate`` (consumer-ready unit-converted DOC
    # source rate that Carbon reads via getattr) is NOT in
    # REGISTRY_DIAGNOSTICS — it is set as a side effect of the helper
    # for sibling consumption but not exposed to the registry; the
    # raw POM dissolution rate is exposed instead under
    # ``pom_hydrolysis_rate``. ``pom_settling_rate`` is the burial rate, and
    # ``pom_algal_mortality_rate`` is the settling of floating algae.
    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "pom_hydrolysis_rate",
        "pom_settling_rate",
        "pom_algal_mortality_rate",
        "pom_balgae_mortality_rate",
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        """Initialize the POM process.

        Args:
            parameters: Optional dict of v3 POM parameter overrides.
                Merged with the class-level ``DEFAULTS`` (v3
                ``POM_DEFAULTS``). Unknown keys (relative to the union of
                POM_DEFAULTS and the inline coupling defaults) are warned
                and ignored.
            time_step: Substep cadence for this Process.
        """
        Process.__init__(self, time_step)

        # --- v3-style parameter merge (DEFAULTS + user overrides) ---
        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.pom import DEFAULTS as POM_DEFAULTS
            type(self).DEFAULTS = POM_DEFAULTS

        user_params = parameters or {}
        self.user_parameters = dict(user_params)
        # Allowed user keys: POM_DEFAULTS keys plus the inline coupling
        # defaults (vsoc, fcom, vb, use_*) that POM reads from the
        # global parameter groups.
        known_keys = set(self.DEFAULTS) | set(_POM_GLOBAL_DEFAULTS)
        unknown_keys = set(user_params) - known_keys
        for key in sorted(unknown_keys):
            logger.warning(
                "POM: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in POM_DEFAULTS or POM coupling defaults).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        for k in unknown_keys:
            merged.pop(k)
        for k, v in merged.items():
            setattr(self, k, v)

        # Inline coupling defaults that come from non-POM v3 groups.
        for k, v in _POM_GLOBAL_DEFAULTS.items():
            if not hasattr(self, k):
                setattr(self, k, user_params.get(k, v))

        # Diagnostics handle: defaults to a local Diagnostics so
        # ``clip_negative_state`` has somewhere to record when the
        # Process is driven directly from a unit test (no Model).
        from clearwater_modules_v3.utils.numerics import Diagnostics
        self.diagnostics = Diagnostics()

        # Coupling flags filled in by ``init_process``; default False so
        # ``run`` works in unit-test mode without a Model.
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None

        # Rate read by Carbon as a DOC source (mg-C/L/d of water, with
        # ``fcom`` and ``h2 / depth`` already applied). Zero unless
        # ``pom_dissolution_to_doc`` is True. Set to 0 here so Carbon can
        # read it before POM has run.
        self.pom_doc_source_rate: ArrayLike = 0.0

    @ProcessFactory.register("pom")
    @staticmethod
    def from_config(config: dict, variable_registry: VariableRegistry) -> "POM":
        return POM(**config)

    def init_process(self, model: "Model", registry: VariableRegistry) -> None:
        """Capture cross-process refs and the run-level Diagnostics handle."""
        share_parameters(model)
        self.use_floating_algae = model.has_process("FloatingAlgae")
        self.use_benthic_algae = model.has_process("BenthicAlgae")

        if self.use_floating_algae:
            self.floating_algae_process = model.get_process("FloatingAlgae")
        if self.use_benthic_algae:
            self.benthic_algae_process = model.get_process("BenthicAlgae")
        if self.pom_dissolution_to_doc:
            self._check_carbon_fractions()

        # Capture the v3 Model's run-level Diagnostics handle so
        # ``clip_negative_state`` records clip events on the canonical
        # diagnostics. v2's Model has no ``diagnostics`` attribute; in
        # that case the locally-instantiated Diagnostics is retained.
        model_diagnostics = getattr(model, "diagnostics", None)
        if model_diagnostics is not None:
            self.diagnostics = model_diagnostics

    def _check_carbon_fractions(self) -> None:
        """Require algae and bed POM to have the same carbon fraction.

        Algae enter bed POM as dry weight, and the DOC source converts dry
        weight to carbon with ``fcom``. A different algal carbon fraction
        would add or remove carbon on the way through the bed.
        """
        fractions = []
        if self.use_floating_algae:
            algae = self.floating_algae_process
            fractions.append(("FloatingAlgae AWc / AWd", algae.AWc / algae.AWd))
        if self.use_benthic_algae:
            algae = self.benthic_algae_process
            fractions.append(("BenthicAlgae BWc / BWd", algae.BWc / algae.BWd))
        for label, fraction in fractions:
            if not np.allclose(fraction, self.fcom, rtol=1e-9, atol=0.0):
                raise ValueError(
                    f"POM: pom_dissolution_to_doc=True needs {label} "
                    f"({fraction}) to equal fcom ({self.fcom}), or carbon is "
                    "not conserved between algae, bed POM and DOC."
                )

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Run the POM process for one time step.

        Reads the states and forcings, computes the rates, and takes one
        Forward Euler step. Negative results are set to zero and logged. Rates
        that other processes read are stored on ``self``, and any diagnostic
        name present in the registry is updated.

        ``_change_with_components`` sets ``pom_doc_source_rate``, which Carbon
        reads.
        """
        # --- State and forcing reads ---
        pom = registry.get_at_time("pom", time)
        depth = registry.get_at_time("depth", time)

        # POC source (only present if POC Process / state is registered).
        # Without it the POC settling source is 0.
        if "poc" in registry:
            poc = registry.get_at_time("poc", time)
        else:
            poc = xr.zeros_like(pom)

        # The bed decays at its own temperature when one is supplied.
        if "sediment_temperature" in registry:
            bed_temperature = registry.get_at_time("sediment_temperature", time)
        else:
            bed_temperature = registry.get_at_time("water_temperature", time)

        # --- Fused rate composition ---
        # Division by the depth of a dry cell is undefined; those rates are
        # set to 0.
        with np.errstate(divide="ignore", invalid="ignore"):
            rate, components = self._change_with_components(
                pom=pom,
                bed_temperature=bed_temperature,
                poc=poc,
                depth=depth,
            )

        # --- Cache step-scoped rates on ``self.<name>`` ---
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        # --- Forward Euler in days ---
        dt_days = self.time_step.total_seconds() / 86400.0
        pom_new = pom + rate * dt_days

        # --- Set negative values to zero and log them ---
        pom_new = clip_negative_state(pom_new, "pom", self.diagnostics)

        # --- Persist primary output ---
        registry.set_at_time("pom", time, pom_new)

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
        pom: ArrayLike,
        bed_temperature: ArrayLike,
        poc: ArrayLike,
        depth: ArrayLike,
    ) -> tuple[ArrayLike, dict]:
        """Compute ``(rate, components)`` for POM.

        ``rate`` is the net per-day POM rate of change (mg/L/d).
        ``components`` is the dict[str, ArrayLike] indexed by
        ``REGISTRY_DIAGNOSTICS``.

        Also sets ``self.pom_doc_source_rate``, which Carbon reads.
        ``rate()`` computes the same net rate for direct callers.
        """
        # Temperature-corrected dissolution rate.
        kpom_tc = arrhenius_correction(
            bed_temperature, self.kpom_20, self.kpom_theta
        )

        # Sink: dissolution. POM mass loss is in mg-D/L_sed/d (POM state
        # is dry-mass-per-sediment-volume). Used as a sink in dPOM/dt.
        rate_dissolution = kpom_tc * pom

        # DOC source for Carbon (mg-C/L/d of water). The dissolution rate
        # (mg-D/L of bed/d) is converted to carbon with ``fcom`` (mg-C/mg-D)
        # and to water-column volume with ``h2 / depth``.
        self.pom_doc_source_rate = zero_in_dry_cells(
            self._doc_source(rate_dissolution, depth), depth
        )

        # Sink: burial.
        rate_burial = self.vb * pom / self.h2

        # Source: POC settling. Disabled when ``use_POC`` is False or
        # when ``vsoc == 0`` (closed-system mode).
        if self.use_POC:
            rate_poc_settling = self.vsoc * poc / self.h2 / self.fcom
        else:
            rate_poc_settling = xr.zeros_like(pom)

        # Source: floating-algae settling, from
        # ``algal_pom_from_settling_rate`` (mg/L/d) set by FloatingAlgae. It
        # is 0 when FloatingAlgae is absent or has not run.
        if self.use_floating_algae and self.use_Algae and self.floating_algae_process is not None:
            rate_algal_settling = getattr(
                self.floating_algae_process,
                "algal_pom_from_settling_rate",
                0,
            )
        else:
            rate_algal_settling = xr.zeros_like(pom)

        # Source: benthic-algae mortality. The BenthicAlgae Process
        # caches ``balgae_pom_from_mortality_rate`` (mg/L/d). Same
        # getattr-with-zero fallback.
        if self.use_benthic_algae and self.use_Balgae and self.benthic_algae_process is not None:
            rate_benthic_mortality = getattr(
                self.benthic_algae_process,
                "balgae_pom_from_mortality_rate",
                0,
            )
        else:
            rate_benthic_mortality = xr.zeros_like(pom)

        rate = (
            rate_algal_settling
            - rate_dissolution
            + rate_poc_settling
            + rate_benthic_mortality
            - rate_burial
        )

        components = {
            "pom_hydrolysis_rate": rate_dissolution,
            "pom_settling_rate": rate_burial,
            "pom_algal_mortality_rate": rate_algal_settling,
            "pom_balgae_mortality_rate": rate_benthic_mortality,
        }
        components = {
            name: zero_in_dry_cells(value, depth)
            for name, value in components.items()
        }

        return zero_in_dry_cells(rate, depth), components

    # ------------------------------------------------------------------
    # Kinetic helpers
    # ------------------------------------------------------------------

    def _doc_source(
        self, rate_dissolution: ArrayLike, depth: ArrayLike
    ) -> ArrayLike:
        """Water-column DOC source from bed POM (mg-C/L/d).

        ``rate_dissolution`` is mg-D per litre of bed per day. Returns zero
        when ``pom_dissolution_to_doc`` is False.
        """
        source = self.fcom * rate_dissolution * self.h2 / depth
        return source if self.pom_dissolution_to_doc else 0.0 * source

    def rate(
        self,
        pom: ArrayLike,
        water_temperature: ArrayLike,
        poc: ArrayLike,
        time: datetime,
        registry: VariableRegistry,
    ) -> ArrayLike:
        """Compute the rate of change of POM (mg/L/d).

        Returns the sum of source/sink terms per v1 ``dPOMdt``, with the bed
        at ``water_temperature``. ``run`` does not use this method.
        """
        net_rate, _ = self._change_with_components(
            pom=pom,
            bed_temperature=water_temperature,
            poc=poc,
            depth=registry.get_at_time("depth", time),
        )
        return net_rate
