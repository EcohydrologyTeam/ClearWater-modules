"""H2-5 source-attribution / water-age tracer parameters.

Grounded verbatim in the in-use CE-QUAL-W2 source
(`W2_v45_ERDC25coding_2025-02-28`): the generic-constituent kinetics
``ENTRY GENERIC_CONST`` (``water-quality.f90:1003``;
``CGSS = -CG0DK*CGQ10**(T-20) - CG1DK*CGQ10**(T-20)*CG - ...``) and
the water-age clock ``ENTRY WATER_AGE``
(``water-quality.f90:1156-1159``; ``AGESS = 1.0/DAY``).

D-HAB-ATTRIB / D2 (locked Todd 2026-05-19): the **passive /
first-order (+ optional Q10) / water-age** subset is implemented now
(fully W2-grounded, decoupled, headless-testable). The
**biomass-tagged** variant (spec §2.6 "optional"; partitions a
group's growth by a driver-supplied inflow source fraction) is a
**reserved, inert** hook (``attrib_biomass_tag``) -- it needs
driver-supplied inflow fractions the headless demo cannot exercise
and has no W2 oracle (mirrors D-H24-SCOPE). The W2 generic-constituent
light-decay / settling / SOD / reaeration terms are likewise reserved
inert slots (not required for decoupled source / age tracking).

``n_attrib_tracers`` gates the feature (0 = off, the default -> no
tracer state registered -> bit-identical, the CH4/HxS/salinity/toxin
feature-off-no-new-variable precedent). The transported state is
``attrib_tracer[cell, attrib_tracer]`` (one tracer dimension).

Per-tracer coefficients are scalars here (broadcast over the tracer
dimension -- the uniform-tracer default); a caller may pass a
length-``n_attrib_tracers`` list/array for any of them to parameterize
each tracer independently (W2 ``CG0DK(jg)``/``CG1DK(jg)``/
``CGQ10(jg)``).
"""

DEFAULTS: dict[str, float | int] = {
    # D-HAB-ATTRIB: 0 = OFF (default) -> AttributionTracer not wired,
    # no tracer state -> bit-identical to the integrated base.
    "n_attrib_tracers": 0,
    # W2 CG1DK (1/d): first-order decay. 0 = conservative tracer
    # (exact mass conservation -- the source-fraction tracking mode).
    "attrib_decay": 0.0,
    # W2 CG0DK: zero-order decay (concentration/d). Default 0.
    "attrib_cg0": 0.0,
    # W2 CGQ10: base-20 Arrhenius factor on BOTH decay terms.
    # 0 = no temperature correction (W2 `IF (CGQ10/=0)` branch).
    "attrib_q10": 0.0,
    # W2 WATER_AGE: 1 -> the d/dt = +1.0/day age clock (decay
    # ignored); 0 -> the GENERIC_CONST decay kinetics. Per tracer.
    "attrib_is_age": 0,
    # RESERVED / inert (D2): the biomass-tagged variant enable flag.
    # No Process reads this in H2-5 -> no behavioral effect; declared
    # so multi-tracer configs can be authored without a schema break
    # when the variant lands (the H2-1 reserved-slot discipline).
    "attrib_biomass_tag": 0,
}
