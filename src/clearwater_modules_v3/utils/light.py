"""v3 NSM1 light extinction utilities.

Stateless light primitives ported from v1 NSM1's shared library
(``clearwater_modules/shared/processes.py``). Provides the Beer-Lambert
extinction coefficient with contributions from inorganic suspended solids,
particulate organic matter (via POC and the C/OM ratio), and chlorophyll-a
self-shading, plus the photosynthetically active radiation conversion.

The form and the coefficients of the solids, organic matter and chlorophyll
terms are those of QUAL2K (Chapra, Pelletier and Tao 2008, QUAL2K v2.11 manual,
Eq. 84 and Table 6, p. 41).

Dissolved organic carbon (DOC, color) is part of the background coefficient
``lambda0`` in QUAL2K and CE-QUAL-W2. The term ``lambdad * DOC`` is for models
in which DOC changes in space or time. It has precedent in WASP8 (The Light
Module, draft of March 30, 2017, Section 4) and in the CE-QUAL-ICM manual for
Lake Washington. ``lambdad`` is 0 by default, which leaves the term out.

To use it, a value of about 0.18 L/mg/m fits visible light. It is the average
of the WASP8 DOC coefficients (Light Module Table 3: blue 0.514, green 0.289,
yellow-orange 0.115, red 0), weighted here with the radiation in each band
(Table 2, 30 to 50 degrees north). WASP8 does not print the average itself.
Lower ``lambda0`` at the same time, so that color is not counted twice.
"""

from datetime import datetime

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike
from clearwater_data.variables import VariableRegistry


def read_doc(
    registry: VariableRegistry,
    name: str,
    time: datetime,
    lambdad: ArrayLike,
    process: str,
) -> ArrayLike:
    """Return the DOC (mg-C/L) for the light extinction, or 0 if it is not used.

    Args:
        registry: Registry with the DOC.
        name: Name of the DOC variable.
        time: Time to read.
        lambdad: DOC extinction coefficient (L/mg/m). With 0, DOC is not read.
        process: Name of the process, for the error message.

    Raises:
        ValueError: ``lambdad`` is set and the DOC is not in the registry.
    """
    if not np.any(np.asarray(lambdad)):
        return 0.0
    if name not in registry:
        raise ValueError(
            f"{process}: lambdad={lambdad!r} adds dissolved organic carbon to "
            f"the light extinction, but {name!r} is not in the registry. "
            f"Supply {name!r} or set lambdad to 0."
        )
    return registry.get_at_time(name, time)


def L(
    lambda0: xr.DataArray,
    lambda1: xr.DataArray,
    lambda2: xr.DataArray,
    lambdas: xr.DataArray,
    lambdam: xr.DataArray,
    Solid: xr.DataArray,
    POC: xr.DataArray,
    fcom: xr.DataArray,
    Ap: xr.DataArray,
    use_Algae: xr.DataArray,
    use_POC: xr.DataArray,
    lambdad: xr.DataArray = 0.0,
    DOC: xr.DataArray = 0.0,
) -> xr.DataArray:
    """Beer-Lambert light extinction coefficient.

    Args:
        lambda0 | 1/m | background extinction coefficient.
        lambda1 | 1/m / (ug-Chla/L) | linear chlorophyll self-shading
            coefficient.
        lambda2 | 1/m / (ug-Chla/L)^(2/3) | non-linear chlorophyll
            self-shading coefficient.
        lambdas | L/mg/m | inorganic suspended solids extinction coefficient.
        lambdam | L/mg/m | particulate organic matter extinction coefficient.
        Solid | mg/L | inorganic suspended solids concentration.
        POC | mg-C/L | particulate organic carbon concentration.
        fcom | mg-C/mg-D | carbon-to-organic-matter mass ratio.
        Ap | ug-Chla/L | floating algae chlorophyll-a concentration. A
            negative value, which transport can produce, counts as 0.
        use_Algae | bool | floating algae module switch.
        use_POC | bool | particulate organic carbon module switch.
        lambdad | L/mg/m | dissolved organic carbon extinction coefficient.
        DOC | mg-C/L | dissolved organic carbon concentration.

    Returns:
        1/m | total light extinction coefficient.
    """
    Ap = xr.where(Ap < 0.0, 0.0, Ap)
    extinction = lambda0 + lambdas * Solid + lambdad * DOC
    extinction = xr.where(use_POC, extinction + lambdam * POC / fcom, extinction)
    extinction = xr.where(
        use_Algae,
        extinction + lambda1 * Ap + lambda2 * Ap ** 0.66667,
        extinction,
    )
    return extinction


def PAR(
    q_solar: xr.DataArray,
    Fr_PAR: xr.DataArray,
) -> xr.DataArray:
    """Photosynthetically active radiation at the water surface.

    Args:
        q_solar | W/m^2 | total incident solar radiation at the water surface.
        Fr_PAR | dimensionless | fraction of incident solar radiation in the
            PAR band (typical 0.45-0.50).

    Returns:
        W/m^2 | photosynthetically active radiation at the water surface.
    """
    return q_solar * Fr_PAR
