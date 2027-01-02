"""Carbonate-system equilibrium solver.

Vectorized (numpy / xarray) functions for pH, carbonate speciation and the
un-ionized ammonia fraction.

* **Kw / K1 / K2** are the temperature formulas of Fortran
  ``modAlkalinity`` ``ComputeAlkalinityDerivedVariables`` (fresh water,
  ionic strength I = 0).
* **Ionic strength:** a Davies-equation activity correction is applied to
  the constants. The Davies bracket ``sqrt(I)/(1+sqrt(I)) - 0.3*I`` is
  exactly 0 at I = 0, so the constants there equal the Fortran ones.
  ``A=0.5092`` (25 deg C Debye-Huckel) is used at all temperatures.
* **Solution method:** Newton-Raphson with the Fortran analytic step, then
  bisection over pH 3 to 13 for cells that have not converged. A cell that
  still fails keeps its previous pH, or 7.0. No error is raised.
* **f_NH3** uses the Emerson et al. (1975) ammonium pKa(T) =
  0.09018 + 2729.92/Tk, as in CE-QUAL-W2 and QUAL2K.

Unit conventions: ``dic`` is mg-C/L and ``alkalinity`` is mg-CaCO3/L. The
charge-balance residual is in mol/L and eq/L;
``dic_mol = dic_mgC / 12000`` and ``alk_eq = alk_mgCaCO3 / 50000``, as in
Fortran ``modAlkalinity``.
"""

from __future__ import annotations

import numpy as np
import xarray as xr

from clearwater_data.custom_types import ArrayLike

MG_C_PER_MOL = 12000.0          # mg-C per mol-C
MG_CACO3_PER_EQ = 50000.0       # Fortran modAlkalinity: Alk/50000 (eq/L)
_DAVIES_A = 0.5092              # 25 C Debye-Huckel; see module docstring


def _log10(x: ArrayLike) -> ArrayLike:
    return np.log10(x)


def apparent_constants(
    t_water_c: ArrayLike,
    ionic_strength: ArrayLike = 0.0,
) -> tuple[ArrayLike, ArrayLike, ArrayLike]:
    """Return ``(Kw, K1, K2)`` (mol/L scale).

    Fortran ``modAlkalinity`` temperature formulas, then a Davies
    ionic-strength activity correction that is exactly 1 at I = 0.
    """
    tk = t_water_c + 273.15
    kw0 = 10.0 ** (
        -4787.3 / tk - 7.1321 * _log10(tk) - 0.010365 * tk + 22.80
    )
    k10 = 10.0 ** (
        -356.3094
        - 0.06091964 * tk
        + 21834.37 / tk
        + 126.8339 * _log10(tk)
        - 1684915.0 / (tk ** 2)
    )
    k20 = 10.0 ** (
        -107.8871
        - 0.03252849 * tk
        + 5151.79 / tk
        + 38.92561 * _log10(tk)
        - 563713.9 / (tk ** 2)
    )
    # Davies: log10(gamma_z) = -A z^2 (sqrt(I)/(1+sqrt(I)) - 0.3 I).
    # The bracket is exactly 0 at I = 0, so gamma = 1 and K' = K0 there.
    i = np.maximum(ionic_strength, 0.0)
    s_i = np.sqrt(i)
    bracket = s_i / (1.0 + s_i) - 0.3 * i
    g1 = 10.0 ** (-_DAVIES_A * 1.0 * bracket)   # z=1 (H+, HCO3-, OH-)
    g2 = 10.0 ** (-_DAVIES_A * 4.0 * bracket)   # z=2 (CO3 2-)
    # Apparent (concentration) constants from the thermodynamic K0
    # (Stumm & Morgan; gamma_CO2(neutral) ~ 1):
    #   K1' = K10 / (gH gHCO3) = K10 / g1^2
    #   K2' = K20 gHCO3/(gH gCO3) = K20 / g2
    #   Kw' = Kw0 / (gH gOH) = Kw0 / g1^2
    kw = kw0 / (g1 * g1)
    k1 = k10 / (g1 * g1)
    k2 = k20 / g2
    return kw, k1, k2


def _residual(
    ph: ArrayLike, dic_mol: ArrayLike, alk_eq: ArrayLike,
    kw: ArrayLike, k1: ArrayLike, k2: ArrayLike,
) -> ArrayLike:
    """Charge-balance residual f(pH) (function ``f`` of Fortran
    ``modAlkalinity``)."""
    h = 10.0 ** (-ph)
    return (
        (k1 * h + 2.0 * k1 * k2) / (h * h + k1 * h + k1 * k2) * dic_mol
        + kw / h
        - h
        - alk_eq
    )


def _zeros_like(x: ArrayLike) -> ArrayLike:
    return xr.zeros_like(x) if isinstance(x, xr.DataArray) else np.zeros_like(
        np.asarray(x, dtype=float)
    )


def solve_ph(
    alkalinity_mgcaco3: ArrayLike,
    dic_mgc: ArrayLike,
    kw: ArrayLike,
    k1: ArrayLike,
    k2: ArrayLike,
    prev_ph: ArrayLike | None = None,
    *,
    imax: int = 25,
    tol: float = 1.0e-8,
) -> tuple[ArrayLike, ArrayLike]:
    """Solve the charge balance for pH in every cell.

    Returns ``(pH, fallback_mask)`` where ``fallback_mask`` is True for
    cells that needed the hold-previous fallback (no error
    is raised).

    The iterations run on numpy arrays because the carbon process calls
    this every step. They stop as soon as no cell changes, and the
    bisection runs only when a cell with valid input has not converged.
    Neither shortcut changes the result.
    """
    template = None
    inputs = (alkalinity_mgcaco3, dic_mgc, kw, k1, k2)
    if any(isinstance(x, xr.DataArray) for x in inputs):
        if prev_ph is not None:
            *inputs, prev_ph = xr.broadcast(
                *(xr.DataArray(x) for x in inputs), xr.DataArray(prev_ph)
            )
            prev_ph = prev_ph.values
        else:
            inputs = xr.broadcast(*(xr.DataArray(x) for x in inputs))
        template = inputs[0]
        inputs = tuple(x.values for x in inputs)
    alkalinity_mgcaco3, dic_mgc, kw, k1, k2 = inputs

    alk_eq = alkalinity_mgcaco3 / MG_CACO3_PER_EQ
    dic_mol = dic_mgc / MG_C_PER_MOL

    # Newton-Raphson (the analytic step of Fortran modAlkalinity), pH0=7.
    ph = _zeros_like(alk_eq) + 7.0
    for _ in range(imax):
        h = 10.0 ** (-ph)
        denom = h * h + k1 * h + k1 * k2
        # Fortran NewtonRaphson: pH - f / (ln10 * (K1 h DIC (h^2+4 K2 h+
        # K1 K2)/denom^2 + Kw/h + h)).
        slope = np.log(10.0) * (
            k1 * h * dic_mol * (h * h + 4.0 * k2 * h + k1 * k2)
            / (denom * denom)
            + kw / h
            + h
        )
        ph_new = np.clip(
            ph - _residual(ph, dic_mol, alk_eq, kw, k1, k2) / slope, 0.0, 14.0
        )
        unchanged = np.array_equal(ph_new, ph, equal_nan=True)
        ph = ph_new
        if unchanged:
            break

    residual = np.abs(_residual(ph, dic_mol, alk_eq, kw, k1, k2))
    use_bis = ~(residual < tol)

    # Bisection fallback over [3, 13] for non-converged cells. Cells with
    # missing input have a NaN residual and go to the hold value below.
    if np.any(use_bis & ~np.isnan(residual)):
        lo = _zeros_like(alk_eq) + 3.0
        hi = _zeros_like(alk_eq) + 13.0
        f_lo = _residual(lo, dic_mol, alk_eq, kw, k1, k2)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            f_mid = _residual(mid, dic_mol, alk_eq, kw, k1, k2)
            same = (f_lo * f_mid) > 0.0
            lo = np.where(same, mid, lo)
            hi = np.where(same, hi, mid)
            f_lo = np.where(same, f_mid, f_lo)
        ph = np.where(use_bis, 0.5 * (lo + hi), ph)

    converged2 = np.abs(
        _residual(ph, dic_mol, alk_eq, kw, k1, k2)
    ) < (tol * 1.0e3)

    # Hold previous pH (or 7.0) for any still-bad cell; never raise.
    hold = prev_ph if prev_ph is not None else (_zeros_like(alk_eq) + 7.0)
    hold = np.clip(hold, 3.0, 13.0)
    fallback_mask = ~converged2
    ph = np.where(fallback_mask, hold, ph)
    # Final limit: natural-water pH is ~4-10; [3, 13]
    # is the bisection bracket. Real inputs converge well inside this
    # range so the clamp is a no-op for them; it only tames a
    # mathematically-valid-but-non-physical NR root from garbage input.
    ph = np.clip(ph, 3.0, 13.0)
    if template is not None:
        ph = template.copy(data=ph)
        fallback_mask = template.copy(data=fallback_mask)
    return ph, fallback_mask


def speciation(
    ph: ArrayLike, dic_mgc: ArrayLike, k1: ArrayLike, k2: ArrayLike,
) -> tuple[ArrayLike, ArrayLike, ArrayLike]:
    """Return ``([CO2*], [HCO3-], [CO3 2-])`` in mg-C/L (same units as
    the v3 ``dic`` state). alpha0/1/2 * DIC."""
    h = 10.0 ** (-ph)
    d = h * h + k1 * h + k1 * k2
    a0 = h * h / d
    a1 = k1 * h / d
    a2 = k1 * k2 / d
    return a0 * dic_mgc, a1 * dic_mgc, a2 * dic_mgc


def dic_at_co2(
    co2star_mgc: ArrayLike,
    alkalinity_mgcaco3: ArrayLike,
    kw: ArrayLike,
    k1: ArrayLike,
    k2: ArrayLike,
) -> ArrayLike:
    """DIC (mg-C/L) at which dissolved CO2 has a given value.

    With CO2 in equilibrium with the air, this is the DIC that gas exchange
    alone would reach at constant alkalinity. The charge balance

    ``Alk = K1 C / H + 2 K1 K2 C / H**2 + Kw / H - H``

    with ``C = [CO2*]`` is the cubic
    ``H**3 + Alk H**2 - (K1 C + Kw) H - 2 K1 K2 C = 0``, which has one
    positive root. Newton's method starts above the root, where the function
    is convex for ``Alk >= 0``, and approaches it from one side.

    Args:
        co2star_mgc | mg-C/L | dissolved CO2.
        alkalinity_mgcaco3 | mg-CaCO3/L | alkalinity. Values below 0 are taken
            as 0.
        kw, k1, k2 | mol/L scale | constants from ``apparent_constants``.

    Returns:
        mg-C/L | DIC.
    """
    c = co2star_mgc / MG_C_PER_MOL
    alk = np.maximum(alkalinity_mgcaco3, 0.0) / MG_CACO3_PER_EQ
    b = k1 * c + kw
    d = 2.0 * k1 * k2 * c
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.minimum(
            np.sqrt(b) + np.cbrt(d),
            xr.where(alk > 0.0, b / alk + np.sqrt(d / alk), np.inf),
        )
    for _ in range(50):
        step = (((h + alk) * h - b) * h - d) / ((3.0 * h + 2.0 * alk) * h - b)
        h = h - step
        if not np.any(np.asarray(np.abs(step)) > 1.0e-12 * np.asarray(h)):
            break
    return co2star_mgc * (1.0 + k1 / h * (1.0 + k2 / h))


def f_nh3(ph: ArrayLike, t_water_c: ArrayLike) -> ArrayLike:
    """Un-ionized ammonia fraction. pKa(T) = 0.09018 + 2729.92/Tk
    (Emerson et al. 1975; W2 / QUAL2K). f_NH3 = 1/(1+10^(pKa-pH))."""
    tk = t_water_c + 273.15
    pka = 0.09018 + 2729.92 / tk
    return 1.0 / (1.0 + 10.0 ** (pka - ph))
