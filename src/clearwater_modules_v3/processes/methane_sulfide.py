"""v3 NSM2 Methane & Sulfide Process (Step-4 phase S4-4): CH4 + HxS.

Verbatim transcription of NSM2 Fortran ``modMethaneSulfide.f90``
(``design/nsm2_methane_sulfide_fortran_extraction.md``) with the
LOCKED decisions:

* **D-MS-1** transport total reduced sulfide ``HxS``; expose
  ``H2S = fh2s*HxS`` as a derived diagnostic.
* **D-MS-2** CH4/HxS in O2-equivalent units (mg-O2/L; the v3 CBOD
  convention). The oxidation term IS the O2 sink (DOX consumes it
  directly); CH4-oxidation DIC source = ``CH4_Oxidation * 12/64``.
* **D-MS-3** degassing verbatim: ``ka_tc * ch4_gas_factor * CH4`` and
  ``ka_tc * h2s_gas_factor * HxS * fh2s`` (C_sat == 0).
* **D-MS-4** independent ``use_CH4`` / ``use_HxS`` flags; each off ->
  that state/kinetics absent -> bit-identical to 9e3d157.
* **D-MS-5** no SO4 state, no in-situ anaerobic LDOC->CH4/H2S
  (sediment-source + water-column kinetics only).
* **D-MS-6** ``fh2s`` uses the lagged S4-3 solver ``pH`` (registry)
  when available, else 0.5 (the NSM2 ``not use_Alk`` fallback); the
  pH->fh2s piecewise cubic is replicated verbatim.

Process order (plan §5): after Carbon, before DOX. The parameterized
``rch4``/``rh2s`` bed flux is the §4.E Step-3 swap interface
(``use_SedFlux=True`` is refused -- Step-3 territory). Only
instantiated when ``use_CH4`` or ``use_HxS``; absent at the defaults
-> no CH4/HxS trajectory variable -> bit-identical to 9e3d157.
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
from clearwater_modules_v3.utils.conversions import arrhenius_correction
from clearwater_modules_v3.utils.numerics import (
    Diagnostics,
    clip_negative_state,
    sanitize_rate,
)
from clearwater_modules_v3.utils.reaeration import kah_20, kaw_20, ka_tc

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model

logger = logging.getLogger(__name__)

_DOX_FALLBACK_MG_PER_L = 8.0


# ---------------------------------------------------------------------------
# K-2: salinity-aware CH4 / H2S salting-out factors. Canonical extension
# beyond NSM2 (Fortran has no salinity term for CH4/H2S). Source choices
# and Tier-6 anchors documented in ``design/k2_ch4_h2s_salinity_research.md``.
# Both factors are exactly 1.0 at salinity=0 (the S=0 carve-out, same
# discipline as S4-2.5 DOX O2sat / S4-2.5b N2/CO2 Henry).
# ---------------------------------------------------------------------------

def ch4_salinity_factor(
    t_water_c: ArrayLike,
    salinity: ArrayLike = 0.0,
) -> ArrayLike:
    """CH4 multiplicative salting-out factor — Setschenow form anchored
    to Wiesenburg & Guinasso (1979) seawater solubility.

    Returns ``Ks_CH4(S) = exp(−kS_CH4 · S)`` with ``kS_CH4 = 0.00862
    PSU⁻¹``, anchored so that ``Ks_CH4(S=35 PSU) ≈ 0.74`` matches
    Wiesenburg & Guinasso 1979 Table III seawater solubility reduction
    (≈26%) at 25 °C. The T-dependence of the full W&G 1979 multi-term
    form (``B1 + B2(T/100) + B3(T/100)²``) is mild over 0–30 °C; this
    first-order Setschenow approximation is T-independent and captures
    the dominant salinity direction. **A T-dependent refinement using
    the verified W&G 1979 Table II coefficients (primary source) is a
    documented follow-up** — flagged in
    ``k2_ch4_h2s_salinity_research.md`` §3.

    ``Ks_CH4 = 1.0`` exactly at S=0 (``exp(0)`` is IEEE-exact) →
    bit-identical to the pre-K-2 freshwater path.

    Args:
        t_water_c | °C  | water temperature (unused in this first-order
            form; kept in the signature for the T-dependent refinement).
        salinity  | PSU | practical salinity (default 0.0 = freshwater).
    """
    del t_water_c  # T-dependence is a documented follow-up; see docstring.
    return np.exp(-0.00862 * np.asarray(salinity, dtype=np.float64))


def h2s_salinity_factor(salinity: ArrayLike = 0.0) -> ArrayLike:
    """H2S multiplicative salting-out factor — Setschenow form anchored
    to Hershey et al. (1988).

    Returns ``Ks_H2S(S) = exp(−kS_H2S · S)`` with ``kS_H2S = 0.00168
    PSU⁻¹``, anchored so that ``Ks_H2S(S=35 PSU) ≈ 0.943`` matches
    the Hershey et al. 1988 figure 2 trend at 25 °C (≈5.7% salting-
    out — H2S is more polar / more soluble in salt water than CH4).
    T-independent first implementation; a T-dependent refinement is a
    follow-up if Lake Pontchartrain / ACTIONS calibration shows H2S
    sensitivity. See ``k2_ch4_h2s_salinity_research.md`` §4.

    ``Ks_H2S = 1.0`` exactly at S=0 → bit-identical to the pre-K-2
    freshwater path.

    Args:
        salinity | PSU | practical salinity (default 0.0 = freshwater).
    """
    return np.exp(-0.00168 * np.asarray(salinity, dtype=np.float64))


class MethaneSulfide(Process):
    """NSM2 methane (``CH4``) + sulfide (``HxS``) cycle.

    State registry keys (O2-equivalent, mg-O2/L):

    * ``CH4``  — dissolved methane (when ``use_CH4``)
    * ``HxS``  — total reduced sulfide (when ``use_HxS``)
    * ``H2S``  — derived diagnostic ``fh2s * HxS``
    """

    variables = [
        "CH4",
        "HxS",
        "water_temperature",
        "depth",
        "oxygen_dissolved",
    ]

    DEFAULTS: dict[str, float | int | bool] = {}

    REGISTRY_DIAGNOSTICS: tuple[str, ...] = (
        "ch4_oxidation_rate",        # O2 sink -> DOX; *12/64 -> DIC
        "ch4_atm_rate",              # degassing
        "ch4_from_bed_rate",         # parameterized sediment release
        "hs_oxidation_rate",         # O2 sink -> DOX
        "h2s_atm_rate",              # degassing
        "h2s_from_bed_rate",
        "fh2s",                      # pH-dependent H2S fraction
        "h2s",                       # derived: fh2s * HxS
    )

    def __init__(
        self,
        parameters: dict | None = None,
        time_step: timedelta = timedelta(minutes=5),
    ) -> None:
        Process.__init__(self, time_step)

        if not type(self).DEFAULTS:
            from clearwater_modules_v3.parameters.methane_sulfide import (
                DEFAULTS as MS_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.dox import (
                DEFAULTS as DOX_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_vars import (
                DEFAULTS as GLOBAL_VAR_DEFAULTS,
            )
            from clearwater_modules_v3.parameters.global_parameters import (
                DEFAULTS as GLOBAL_PARAM_DEFAULTS,
            )

            composed: dict[str, float | int | bool] = {}
            composed.update(MS_DEFAULTS)
            # Reaeration menu (shared ka_tc; carbon._ka_tc pattern).
            for k in (
                "kah_20_user",
                "kaw_20_user",
                "kah_theta",
                "kaw_theta",
                "hydraulic_reaeration_option",
                "wind_reaeration_option",
            ):
                composed[k] = DOX_DEFAULTS[k]
            for k in (
                "velocity",
                "flow",
                "topwidth",
                "slope",
                "shear_velocity",
                "wind_speed",
            ):
                composed[k] = GLOBAL_VAR_DEFAULTS[k]
            for k in ("use_CH4", "use_HxS"):
                composed[k] = GLOBAL_PARAM_DEFAULTS.get(k, False)
            type(self).DEFAULTS = composed

        user_params = parameters or {}

        # J-2 (post-Step-3): the NSM2 SedFlux mechanistic CH4/H2S bed
        # flux now exists. When ``use_SedFlux=True`` the JCH4/JH2S
        # registry fluxes (g-O2/m^2/d, O2-equivalents per Decision #8
        # / D-F1) supersede the parameterized rch4_20/rh2s_20 terms in
        # ``run``. When False (default) the parameterized path runs
        # byte-unchanged — Decision #1 "parallel" / the Tier-2
        # 9e3d157 bit-identical contract. Phase-9.F.C guard retired.
        self.use_SedFlux = bool(user_params.get("use_SedFlux", False))
        self._sed_jch4 = None
        self._sed_jh2s = None

        allowed = set(self.DEFAULTS) | {"use_SedFlux"}
        for key in sorted(set(user_params) - allowed):
            logger.warning(
                "MethaneSulfide: unknown parameter %r in 'parameters' "
                "dict; ignoring (not in METHANE_SULFIDE_DEFAULTS).",
                key,
            )
        merged = {**self.DEFAULTS, **user_params}
        merged.pop("use_SedFlux", None)
        for k, v in merged.items():
            setattr(self, k, v)

        self.diagnostics: Diagnostics = Diagnostics()
        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, 0.0)

    @ProcessFactory.register("methane_sulfide")
    @staticmethod
    def from_config(
        config: dict, variable_registry: VariableRegistry
    ) -> "MethaneSulfide":
        return MethaneSulfide(**config)

    def init_process(
        self, model: "Model", registry: VariableRegistry
    ) -> None:
        self.diagnostics = getattr(model, "diagnostics", None) or self.diagnostics

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _ka_tc(self, t_water_c: ArrayLike, depth: ArrayLike) -> ArrayLike:
        """Effective reaeration coefficient (1/d). Same hydraulic+wind
        menu as DOX/N2/Carbon (carbon._ka_tc pattern; NSM2 uses the
        shared modGlobalParam ka_tc)."""
        kah_20_value = kah_20(
            kah_20_user=self.kah_20_user,
            hydraulic_reaeration_option=self.hydraulic_reaeration_option,
            velocity=self.velocity,
            depth=depth,
            flow=self.flow,
            topwidth=self.topwidth,
            slope=self.slope,
            shear_velocity=self.shear_velocity,
        )
        kaw_20_value = kaw_20(
            kaw_20_user=self.kaw_20_user,
            wind_speed=self.wind_speed,
            wind_reaeration_option=self.wind_reaeration_option,
        )
        return ka_tc(
            kah_20=kah_20_value,
            kaw_20=kaw_20_value,
            kah_theta=self.kah_theta,
            kaw_theta=self.kaw_theta,
            T_water_C=t_water_c,
            depth=depth,
        )

    def _fh2s(self, ph: ArrayLike | None, template: ArrayLike) -> ArrayLike:
        """Fraction of HxS present as H2S (vs HS-). NSM2
        ``ComputeFH2S`` verbatim (modMethaneSulfide:195-209): piecewise
        cubic in pH. ``ph is None`` (carbonate solver off / not yet
        run) -> 0.5 (the NSM2 ``not use_Alk`` fallback). Capped [0,1].
        """
        if ph is None:
            return 0.5 if not isinstance(template, xr.DataArray) else (
                xr.full_like(template, 0.5)
            )
        seg_lt7 = (
            -8.3813 * ph ** 3 + 135.898 * ph ** 2
            - 742.31 * ph + 1461.46
        ) / 100.0
        seg_le9 = (
            -8.25406 * ph ** 3 + 213.821 * ph ** 2
            - 1852.79 * ph + 5374.11
        ) / 100.0
        f = xr.where(
            ph < 5.0,
            1.0,
            xr.where(
                ph < 7.0,
                seg_lt7,
                xr.where(ph <= 9.0, seg_le9, 0.0),
            ),
        )
        return xr.where(f < 0.0, 0.0, xr.where(f > 1.0, 1.0, f))

    def run(self, time: datetime, registry: VariableRegistry) -> None:
        """Advance CH4 and/or HxS one substep (Forward Euler).

        NSM2 ``CH4Kinetics`` / ``HxSKinetics`` verbatim. Only the
        enabled constituents run; absent flags -> nothing read/written
        -> bit-identical to 9e3d157.
        """
        t_water_c = registry.get_at_time("water_temperature", time)
        depth = registry.get_at_time("depth", time)
        # K-2: salinity forcing for CH4/H2S salting-out (Wiesenburg &
        # Guinasso 1979 / Hershey et al. 1988). Absent ``salinity`` ->
        # 0.0 -> factors return 1.0 exactly -> degassing terms
        # byte-identical to the pre-K-2 freshwater path.
        if "salinity" in registry:
            salinity = registry.get_at_time("salinity", time)
        else:
            salinity = 0.0
        # J-2 SedFlux wiring: when enabled, read the SedFlux-provided
        # CH4/H2S sediment-water fluxes (SedFlux runs first per spec §5).
        # Skipped when use_SedFlux=False -> parameterized rch4_20/rh2s_20
        # path byte-identical to 9e3d157.
        if self.use_SedFlux:
            self._sed_jch4 = registry.get_at_time("JCH4", time) if "JCH4" in registry else None
            self._sed_jh2s = registry.get_at_time("JH2S", time) if "JH2S" in registry else None
        if "oxygen_dissolved" in registry:
            dox = registry.get_at_time("oxygen_dissolved", time)
        else:
            dox = _DOX_FALLBACK_MG_PER_L
        # Lagged carbonate-solver pH (S4-3); absent -> fh2s fallback 0.5.
        ph = (
            registry.get_at_time("pH", time)
            if "pH" in registry else None
        )

        ka = self._ka_tc(t_water_c, depth)
        dt_days = self.time_step.total_seconds() / 86400.0
        components = {n: 0.0 for n in self.REGISTRY_DIAGNOSTICS}

        # --- Methane (NSM2 CH4Kinetics) ---
        if getattr(self, "use_CH4", False) and "CH4" in registry:
            ch4 = registry.get_at_time("CH4", time)
            kch4_tc = arrhenius_correction(
                t_water_c, self.kch4_20, self.kch4_theta
            )
            rch4_tc = arrhenius_correction(
                t_water_c, self.rch4_20, self.rch4_theta
            )
            # K-2: salting-out enhances degassing — apply 1/Ks_CH4(T,S)
            # so the C_sat ≈ 0 simplification (D-MS-3) captures the
            # salinity direction. At S=0, Ks=1 -> ch4_atm byte-unchanged.
            ch4_atm = ka * self.ch4_gas_factor * ch4 / ch4_salinity_factor(
                t_water_c, salinity
            )
            ch4_ox = dox / (self.KsOch4 + dox) * kch4_tc * ch4
            if self.use_SedFlux and self._sed_jch4 is not None:
                # SedFlux JCH4 = escaping aqueous methane in
                # g-O2/m^2/d (O2-equivalents; Decision #8 / D-F1).
                # /depth -> mg-O2/L/d source (same volumetric-rate
                # convention as the parameterized term it replaces).
                ch4_bed = self._sed_jch4 / depth
            else:
                ch4_bed = rch4_tc / depth
            d_ch4 = sanitize_rate(-ch4_atm - ch4_ox + ch4_bed)
            ch4_new = clip_negative_state(
                ch4 + d_ch4 * dt_days, "CH4", self.diagnostics
            )
            registry.set_at_time("CH4", time, ch4_new)
            components["ch4_oxidation_rate"] = sanitize_rate(ch4_ox)
            components["ch4_atm_rate"] = sanitize_rate(ch4_atm)
            components["ch4_from_bed_rate"] = sanitize_rate(ch4_bed)

        # --- Sulfide (NSM2 HxSKinetics) ---
        if getattr(self, "use_HxS", False) and "HxS" in registry:
            hxs = registry.get_at_time("HxS", time)
            khs_tc = arrhenius_correction(
                t_water_c, self.khs_20, self.khs_theta
            )
            rh2s_tc = arrhenius_correction(
                t_water_c, self.rh2s_20, self.rh2s_theta
            )
            fh2s = self._fh2s(ph, hxs)
            # K-2: salting-out enhances degassing — apply 1/Ks_H2S(S)
            # to the H2S volatile-fraction degassing. At S=0, Ks=1 ->
            # h2s_atm byte-unchanged.
            h2s_atm = (
                ka * self.h2s_gas_factor * hxs * fh2s
                / h2s_salinity_factor(salinity)
            )
            hs_ox = (
                dox / (self.KsOhs + dox) * khs_tc * hxs * (1.0 - fh2s)
            )
            if self.use_SedFlux and self._sed_jh2s is not None:
                # SedFlux JH2S = escaping aqueous sulfide in
                # g-O2/m^2/d (O2-equivalents; Decision #8 / D-F1).
                h2s_bed = self._sed_jh2s / depth
            else:
                h2s_bed = rh2s_tc / depth
            d_hxs = sanitize_rate(-h2s_atm - hs_ox + h2s_bed)
            hxs_new = clip_negative_state(
                hxs + d_hxs * dt_days, "HxS", self.diagnostics
            )
            registry.set_at_time("HxS", time, hxs_new)
            components["hs_oxidation_rate"] = sanitize_rate(hs_ox)
            components["h2s_atm_rate"] = sanitize_rate(h2s_atm)
            components["h2s_from_bed_rate"] = sanitize_rate(h2s_bed)
            components["fh2s"] = fh2s
            components["h2s"] = sanitize_rate(fh2s * hxs_new)

        for name in self.REGISTRY_DIAGNOSTICS:
            setattr(self, name, components[name])
        for name in self.REGISTRY_DIAGNOSTICS:
            if name in registry:
                registry.set_at_time(name, time, components[name])
