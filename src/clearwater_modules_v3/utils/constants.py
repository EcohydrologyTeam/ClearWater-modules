"""v3 physical constants.

Constants are defined in-place. ``KELVIN_OFFSET`` follows the SI
convention (273.15 K = 0 deg C). The temperature module of
``clearwater_modules`` (v1) and ``clearwater_modules_v2`` use 273.16, the
triple point of water. See ``utils/conversions.py:celsius_to_kelvin`` for the
C-to-K conversion function.
"""

GRAVITY: float = -9.806
"""m/s^2. Negative: the upward direction is positive."""

STEFAN_BOLTZMANN: float = 5.67e-8
"""W/m^2/K^4. Note this is the truncated v1-parity value; the SI value
is 5.670374e-8."""

EMISSIVITY_WATER: float = 0.97
"""Dimensionless. Used in the upwelling-longwave term."""

AIR_SPECIFIC_HEAT: float = 1005.0
"""J/(kg*K). Used in the sensible-heat flux term."""

KELVIN_OFFSET: float = 273.15
"""SI definition of the absolute-temperature offset for 0 deg C.

Use ``T_K = T_C + KELVIN_OFFSET`` and ``T_C = T_K - KELVIN_OFFSET``.
The triple point of water, 273.16 K, is 0.01 K higher, a relative
difference of about 3.4e-5 at 293 K.
"""

__all__ = [
    "AIR_SPECIFIC_HEAT",
    "EMISSIVITY_WATER",
    "GRAVITY",
    "KELVIN_OFFSET",
    "STEFAN_BOLTZMANN",
]
