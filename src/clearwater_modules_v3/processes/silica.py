"""v3 NSM2 Silica Process (Step-4 phase S4-2): DSi + PBSi.

Verbatim transcription of NSM2 Fortran ``modSilica.f90``
(``design/nsm2_silica_fortran_extraction.md``), with the LOCKED
decisions:

* **D-Si-3** benthic-algae Si is a documented v3 extension BEYOND the
  NSM2 Fortran (which is floating-only). Inert at the default
  ``BWsi=0``; the Tier-5 Fortran-parity oracle carves it out (asserts
  with benthic algae off, where v3 == NSM2 exactly).
* **D-Si-2** the BSi-dissolution Monod half-saturation is
  ``KsSi_diss`` (= Fortran ``modGlobalParam KsSi`` = 50000), distinct
  from the per-group algae-growth ``KsSi`` (= Fortran ``KsSip`` =
  0.03, the Step-1 reserved hook).
* **D-Si-5** the BSi<->DSi dissolution is reversible (``Sis-DSi``
  deficit; re-precipitates when ``DSi>Sis``) — replicated faithfully.

This Process is only instantiated when ``use_silica=true``; with the
default ``use_silica=false`` it is absent and there is no DSi/PBSi
state -> bit-identical to 6c10f36 (the S4-1 ``multipool_om=false``
gating analog).
"""

from __future__ import annotations

import logging
from datetime import datetime, timedelta
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry

from clearwater_modules_v3.processes.base import Process, ProcessFactory
from clearwater_modules_v3.utils.multigroup import collapse_groups
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model

logger = logging.getLogger(__name__)


def _zeros_like(template: ArrayLike) -> ArrayLike:
    if isinstance(template, xr.DataArray):
        return xr.zeros_like(template)
    return 0.0


def _ratio(weight: ArrayLike, awa: ArrayLike) -> ArrayLike:
    """Si:Chla (rsia=AWsi/AWa) or Si:dryweight (rsib=BWsi/BWd), with
    the Fortran guard ``AWa<=0 -> ratio=0`` (modAlgae:248-256)."""
    if isinstance(awa, xr.DataArray) or isinstance(weight, xr.DataArray):
        return xr.where(awa > 0.0, weight / xr.where(awa > 0.0, awa, 1.0), 0.0)
    return weight / awa if awa > 0.0 else 0.0


class Silica(Process):
    """NSM2 silica cycle: dissolved silica (``DSi``) and particulate
    biogenic silica (``PBSi``, Fortran ``BSi``).

    State registry keys:

    * ``DSi``  — dissolved available silica (mg-Si/L)
    * ``PBSi`` — particulate biogenic silica / opal (mg-Si/L)

    Couples to FloatingAlgae (always) and BenthicAlgae (D-Si-3 v3
    extension) via the Step-1 per-group rate caches; per-group products
    are summed across algae groups at the ``collapse_groups`` consumer
    boundary (the S4-1 fan-in discipline).
    """

    variables = [
        "DSi",
        "PBSi",
        "water_temperature",
        "depth",
    ]

    DEFAULTS: dict[str, float | int | bool] = {}

    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "algae_bsi_rate",                # Ap/Ab mortality -> PBSi
        "bsi_dsi_rate",                  # PBSi <-> DSi dissolution (reversible)
        "bsi_settling_rate",             # PBSi -> bed
        "algae_dsi_rate",                # Ap/Ab mortality -> DSi
        "dsi_algal_uptake_rate",         # DSi -> Ap/Ab growth
        "dsi_algal_respiration_rate",    # Ap/Ab respiration -> DSi
        "dsi_from_bed_rate",             # bed -> DSi
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.silica import (
                DEFAULTS as SILICA_DEFAULTS,
            )
            type(self).DEFAULTS = SILICA_DEFAULTS

        user_params = parameters or {}

        # Phase-9.F.C convention: the sediment-flux path requires the
        # J-2 (post-Step-3): the NSM2 SedFlux mechanistic DSi bed flux
        # now exists. When ``use_SedFlux=True`` the JSi registry flux
        # supersedes the parameterized rsi_20 term in ``run``. When
        # False (default) the parameterized path runs byte-unchanged —
        # Tier-2 9e3d157 bit-identical contract. Phase-9.F.C guard
        # retired.
        self.use_SedFlux = bool(user_params.get("use_SedFlux", False))
        self._sed_jsi = None

        allowed = set(self.DEFAULTS) | {"use_SedFlux"}
        for key in sorted(set(user_params) - allowed):
            logger.warning(
                "Silica: unknown parameter %r in 'parameters' dict; "
                "ignoring (not in SILICA_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        merged.pop("use_SedFlux", None)
        for k, v in merged.items():
            setattr(self, k, v)

        self.diagnostics: Diagnostics = Diagnostics()

        # Optional algae couplings; default disconnected so standalone
        # Tier-1 runs work. Set in init_process when a Model is wired.
        self.use_floating_algae: bool = False
        self.use_benthic_algae: bool = False
        self.floating_algae_process = None
        self.benthic_algae_process = None
        self.Fb: float = 1.0  # benthic bottom-area fraction (from BenthicAlgae)

        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, 0.0)

    @ProcessFactory.register("silica")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "Silica":
        return Silica(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry
    ) -> None:
        self.diagnostics = getattr(model, "diagnostics", None) or self.diagnostics
        if hasattr(model, "has_process"):
            self.use_floating_algae = model.has_process("FloatingAlgae")
            self.use_benthic_algae = model.has_process("BenthicAlgae")
            if self.use_floating_algae:
                self.floating_algae_process = model.get_process("FloatingAlgae")
            if self.use_benthic_algae:
                self.benthic_algae_process = model.get_process("BenthicAlgae")
                # Reuse BenthicAlgae's own Fb (the Fw/Fb/depth death
                # conversion already lives inside BenthicAlgae; growth/
                # respiration use the carbon-process Fb/depth convention).
                self.Fb = getattr(self.benthic_algae_process, "Fb", 1.0)

    # ------------------------------------------------------------------
    # Algae coupling helpers (collapse_groups consumer boundary; the
    # per-group product is summed over algae groups exactly as the
    # Fortran ``do i = 1, nAp`` Sigma).
    # ------------------------------------------------------------------

    def _rsia(self) -> ArrayLike:
        fa = self.floating_algae_process
        if fa is None:
            return 0.0
        return _ratio(getattr(fa, "AWsi", 0.0), getattr(fa, "AWa", 1.0))

    def _rsib(self) -> ArrayLike:
        ba = self.benthic_algae_process
        if ba is None:
            return 0.0
        return _ratio(getattr(ba, "BWsi", 0.0), getattr(ba, "BWd", 1.0))

    def _float(self, attr: str, template: ArrayLike) -> ArrayLike:
        if not self.use_floating_algae or self.floating_algae_process is None:
            return _zeros_like(template)
        rate = getattr(self.floating_algae_process, attr, None)
        if rate is None:
            return _zeros_like(template)
        return collapse_groups(self._rsia() * rate)

    def _benth_growth_resp(self, attr: str, depth: ArrayLike) -> ArrayLike:
        """Benthic DSi uptake/respiration: g-D/m^2/d rate -> mg-Si/L/d
        via rsib * Fb / depth (the carbon-process benthic convention)."""
        if not self.use_benthic_algae or self.benthic_algae_process is None:
            return _zeros_like(depth)
        rate = getattr(self.benthic_algae_process, attr, None)
        if rate is None:
            return _zeros_like(depth)
        return collapse_groups(self._rsib() * rate) * self.Fb / depth

    def _benth_si_death(self, depth: ArrayLike) -> ArrayLike:
        """Benthic mortality Si flux (mg-Si/L/d). Reads the
        BenthicAlgae-published ``balgae_si_from_mortality_rate`` cache
        (= rsib*Fw*Fb*AbDeath/depth, the same Fw/Fb/depth convention as
        ``balgae_orgn_from_mortality_rate``; 0 when BWsi=0)."""
        if not self.use_benthic_algae or self.benthic_algae_process is None:
            return _zeros_like(depth)
        return collapse_groups(getattr(
            self.benthic_algae_process,
            "balgae_si_from_mortality_rate",
            _zeros_like(depth),
        ))

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance DSi and PBSi by one substep (Forward Euler).

        modSilica.f90 ``SilicaKinetics`` verbatim (floating); the
        benthic terms are the D-Si-3 documented v3 extension.
        """
        # --- State + forcing reads (pattern A) ---
        dsi = registry.get_at_time("DSi", time)
        pbsi = registry.get_at_time("PBSi", time)
        t_water_c = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)

        # J-2 SedFlux wiring: when enabled, read JSi from registry
        # (SedFlux runs first per spec §5). Skipped when
        # use_SedFlux=False -> parameterized rsi_20 path byte-identical.
        if self.use_SedFlux:
            self._sed_jsi = registry.get_at_time("JSi", time) if "JSi" in registry else None

        # --- Temperature corrections ---
        kbsi_tc = arrhenius_correction(t_water_c, self.kbsi_20, self.kbsi_theta)
        rsi_tc = arrhenius_correction(t_water_c, self.rsi_20, self.rsi_theta)

        # --- Algal mortality -> PBSi / DSi (Fbsi split) ---
        float_death = self._float("algal_death_rate", pbsi)
        benth_death = self._benth_si_death(depth)
        total_si_death = float_death + benth_death
        algae_bsi = total_si_death * self.Fbsi
        algae_dsi = total_si_death * (1.0 - self.Fbsi)

        # --- DSi algal uptake (growth) and respiration release ---
        dsi_uptake = self._float("algal_growth_rate", dsi) + \
            self._benth_growth_resp("balgae_growth_rate", depth)
        dsi_resp = self._float("algal_respiration_rate", dsi) + \
            self._benth_growth_resp("balgae_respiration_rate", depth)

        # --- PBSi (BSi) reversible dissolution: kbsi_tc * BSi/(KsSi_diss
        # + BSi) * (Sis - DSi). Negative when DSi > Sis (re-precip). ---
        denom = self.KsSi_diss + pbsi
        bsi_dsi = xr.where(
            denom <= 0.0,
            0.0,
            kbsi_tc * pbsi / xr.where(denom <= 0.0, 1.0, denom)
            * (self.Sis - dsi),
        )

        # --- PBSi settling ---
        bsi_settling = self.vbsi / depth * pbsi

        # --- DSi from bed ---
        # When use_SedFlux=True, the SedFlux JSi (g-Si/m^2/d) supersedes
        # the parameterized rsi_20 term; /depth -> mg-Si/L/d source.
        # When False -> parameterized path byte-unchanged.
        if self.use_SedFlux and self._sed_jsi is not None:
            dsi_from_bed = self._sed_jsi / depth
        else:
            dsi_from_bed = rsi_tc / depth

        # --- Rates (mg-Si/L/d) ---
        d_pbsi = algae_bsi - bsi_dsi - bsi_settling
        d_dsi = (
            algae_dsi + bsi_dsi - dsi_uptake + dsi_resp + dsi_from_bed
        )

        d_pbsi = sanitize_rate(d_pbsi)
        d_dsi = sanitize_rate(d_dsi)

        components = {
            "algae_bsi_rate": sanitize_rate(algae_bsi),
            "bsi_dsi_rate": sanitize_rate(bsi_dsi),
            "bsi_settling_rate": sanitize_rate(bsi_settling),
            "algae_dsi_rate": sanitize_rate(algae_dsi),
            "dsi_algal_uptake_rate": sanitize_rate(dsi_uptake),
            "dsi_algal_respiration_rate": sanitize_rate(dsi_resp),
            "dsi_from_bed_rate": sanitize_rate(dsi_from_bed),
        }
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])

        dt_days = self.time_step.total_seconds() / 86400.0
        pbsi_new = clip_negative_state(
            pbsi + d_pbsi * dt_days, "PBSi", self.diagnostics
        )
        dsi_new = clip_negative_state(
            dsi + d_dsi * dt_days, "DSi", self.diagnostics
        )
        registry.set_at_time("PBSi", time, pbsi_new)
        registry.set_at_time("DSi", time, dsi_new)
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])
