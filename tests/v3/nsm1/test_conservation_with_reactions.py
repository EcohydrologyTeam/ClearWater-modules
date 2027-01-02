"""Conservation of N and C in the coupled NSM1 demo with active kinetics.

These tests run all 11 processes through ``build_nsm1_demo`` with their default
rates and with the boundary fluxes closed, and check that:

1. Total nitrogen (water column pools plus algal N) is constant.
2. Total carbon (water column pools plus algal C) is constant.
3. No ``clip_negative_state`` events occur.
4. Every state variable stays finite and positive.

The closed-system tests in ``test_conservation_without_reactions.py`` set most
rates to zero, so they do not test the default parameters or the rates passed
between processes. These tests do.

Boundary fluxes that are closed
-------------------------------

* FloatingAlgae: ``vsap=0`` -- no algal settling out of the water column
* BenthicAlgae:  ``Fw=1`` -- all mortality goes to the water column, none
                 to bed POM
* Nitrogen:      ``vson_20=0``, ``rnh4_20=0``, ``vno3_20=0`` -- no OrgN
                 settling, no sediment NH4 release, no sediment NO3 loss
* Phosphorus:    ``vsop=0``, ``vs=0``, ``rpo4_20=0`` -- no OrgP / TIP
                 settling, no sediment P release
* Carbon:        ``vsoc=0``, ``JDIC=0``, ``kah_20_user=0``,
                 ``kaw_20_user=0`` (with options=1) -- no POC settling,
                 no sediment DIC release, no CO2 atmospheric exchange
* CBOD:          ``ksbod_20=0`` (already 0 by default) -- no CBOD
                 settling
* DOX:           ``kah_20_user=0``, ``kaw_20_user=0`` (with options=1),
                 ``SOD_20=0`` -- no atmospheric reaeration, no SOD sink.
                 DOX is not in the totals. It affects carbon only through
                 the oxygen factor on DOC oxidation (DOC to DIC), which
                 conserves carbon.
* N2:            ``kah_20_user=0``, ``kaw_20_user=0`` (with options=1)
                 -- no atmospheric N2 exchange
* POM:           ``vb=0`` -- no burial. Bed POM decay does not reach the
                 water column by default, so POM is outside the totals.
* Pathogen:      no overrides; pathogen does not affect the N or C totals
* Alkalinity:    no overrides; alkalinity has source and sink terms and is
                 not a conserved total here

Units and tolerance
-------------------

The helpers convert algae in ug-Chla/L to mg-N/L or mg-C/L with the ratios
``rna = AWn/AWa`` and ``rca = AWc/AWa``, as ``nitrogen.py`` and ``carbon.py``
do. Fortran NSM1 and CE-QUAL-W2 (``water-quality.f90:1505, 1579``, ``ALG * AN``
with the state in mg-DW/L) have the same form.

Every internal transfer cancels exactly in the equations, so with the
boundaries closed the totals change only by round-off. The tests allow a
relative change of 1e-12 over 100 substeps.

CBOD is in mg-O2/L; 1 mg-CBOD oxidized produces ``1 / roc`` mg-C/L of DIC,
where ``roc = 32/12``. The total-C helper adds ``cbod / roc`` for this.

``test_element_budgets.py`` covers the open cell, with settling, burial, bed
release and gas exchange counted.
"""

from __future__ import annotations

from datetime import datetime, timedelta
from typing import Any

import numpy as np
import pytest
import xarray as xr

from clearwater_modules_v3.examples.nsm1_demo_setup import (
    InMemoryRegistry,
    build_nsm1_demo,
    default_initial_conditions,
)
from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS
from clearwater_modules_v3.parameters.balgae import DEFAULTS as BALGAE_DEFAULTS


# ---------------------------------------------------------------------------
# Stoichiometric ratios for default-instantiated mass bookkeeping
# ---------------------------------------------------------------------------

# Floating-algae stoichiometric ratios. AWn / AWc / AWa carry the
# stoichiometric-unit convention used throughout v3 NSM1 (and the
# Fortran v1 NSM1 / W2 conventions): AWn = 7.2 (mg-N per stoichiometric
# unit), AWc = 40 (mg-C per stoichiometric unit), AWa = 1000 (ug-Chla
# per stoichiometric unit). Converting algae state (in ug-Chla/L) to
# water-column N or C concentration uses the *ratios* ``rna = AWn/AWa``
# and ``rca = AWc/AWa``, NOT ``AWn`` / ``AWc`` directly. The v3 kinetics
# match this:
#
#   nitrogen.py:675     rna = self.floating_algae_nitrogen_weight / self.algal_chlorophyll
#                           = AWn / AWa     (mg-N / ug-Chla)
#   carbon.py:402       rca = self.AWc / self.AWa
#                           = AWc / AWa     (mg-C / ug-Chla)
#
# Cross-check vs CE-QUAL-W2 (water-quality.f90:1505, 1579): W2 stores
# algae in mg-DW/L and uses ``ALG * AN`` (mg-DW/L * mg-N/mg-DW = mg-N/L);
# the NSM1 ug-Chla/L analog reduces to ``Ap * (AWn/AWa) = Ap * rna``.
AP_N_PER_CHLA: float = float(ALGAE_DEFAULTS["AWn"]) / float(ALGAE_DEFAULTS["AWa"])  # mg-N per ug-Chla = rna
AP_C_PER_CHLA: float = float(ALGAE_DEFAULTS["AWc"]) / float(ALGAE_DEFAULTS["AWa"])  # mg-C per ug-Chla = rca

# Constants that convert benthic algae per area to a concentration in the
# water. The factor is ``(BWn / BWd) * Fb / depth`` for nitrogen and
# ``(BWc / BWd) * Fb / depth`` for carbon. Fortran NSM1, v1 and v3 use the
# same factor in the water column flux, ``rnb * Fb * AbGrowth / depth`` with
# ``rnb = BWn / BWd``, so the mass balance closes with ``Fb`` on both sides.
AB_N_PER_GD:   float = float(BALGAE_DEFAULTS["BWn"]) / float(BALGAE_DEFAULTS["BWd"])  # mg-N/mg-D (mass fraction)
AB_C_PER_GD:   float = float(BALGAE_DEFAULTS["BWc"]) / float(BALGAE_DEFAULTS["BWd"])  # mg-C/mg-D (mass fraction)
AB_FB:         float = float(BALGAE_DEFAULTS["Fb"])                                  # active-fraction coupling factor

# CBOD <-> DIC oxidation stoichiometry (mg-O2 / mg-C; v3 carbon.DEFAULTS).
ROC: float = 32.0 / 12.0


# ---------------------------------------------------------------------------
# Closed-system parameter overrides for default-instantiated demo
# ---------------------------------------------------------------------------


def _closed_system_process_parameters() -> dict[str, dict[str, Any]]:
    """Per-Process overrides that disable boundary fluxes for Tier-1.5."""
    return {
        "FloatingAlgae": {
            "vsap": 0.0,                # disable algal settling
        },
        "BenthicAlgae": {
            "Fw": 1.0,                  # disable mortality to bed POM
        },
        "Nitrogen": {
            "vson_20": 0.0,             # disable OrgN settling
            "rnh4_20": 0.0,             # disable sediment NH4 release
            "vno3_20": 0.0,             # disable sediment NO3 denitrification
        },
        "Phosphorus": {
            "vsop": 0.0,                # disable OrgP settling
            "vs":   0.0,                # disable TIP settling
            "rpo4_20": 0.0,             # disable sediment P release
        },
        "Carbon": {
            "vsoc": 0.0,                # disable POC settling
            "JDIC": 0.0,                # disable sediment DIC release (already default)
            "kah_20_user": 0.0,         # disable CO2 hydraulic atm exchange
            "kaw_20_user": 0.0,         # disable CO2 wind atm exchange
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
        },
        "POM": {
            "vb": 0.0,                  # disable POM burial
        },
        "CBOD": {
            "ksbod_20": 0.0,            # already default; explicit for clarity
        },
        "DOX": {
            "kah_20_user": 0.0,         # disable hydraulic reaeration
            "kaw_20_user": 0.0,         # disable wind reaeration
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
            "SOD_20": 0.0,              # disable sediment oxygen demand
        },
        "N2": {
            "kah_20_user": 0.0,         # disable atm N2 hydraulic exchange
            "kaw_20_user": 0.0,         # disable atm N2 wind exchange
            "hydraulic_reaeration_option": 1,
            "wind_reaeration_option": 1,
        },
        "Pathogen":   {},
        "Alkalinity": {},
    }


# ---------------------------------------------------------------------------
# Conservation totals
# ---------------------------------------------------------------------------
# ``build_nsm1_demo`` uses the names ``algae_floating`` and ``benthic_algae``.
# The ``total_n`` and ``total_c`` helpers in conftest use ``ap`` and ``ab``, so
# this module has its own helpers.


def _get(registry: Any, name: str) -> xr.DataArray | None:
    if name not in registry:
        return None
    return registry.get(name)


def _sum_over_cells(da: xr.DataArray) -> float:
    if "cell" in da.dims:
        return float(da.sum(dim="cell").values)
    return float(da.sum().values)


def total_n_active_kinetics(registry: Any) -> float:
    """Total nitrogen across NH4, NO3, OrgN, N2, and algal N.

    All terms are in mg-N/L and are summed over the cells.

    Water column terms:
        ammonium + nitrate + organic_nitrogen + n2

    Floating algae:
        algae_floating [ug-Chla/L] * (AWn/AWa) [mg-N/ug-Chla] = mg-N/L

    Benthic algae (per area to concentration):
        benthic_algae [g-D/m^2] * (BWn/BWd) [mg-N/mg-D] * Fb / depth [m]

    The benthic conversion uses 1 g/m^3 = 1 mg/L, as the water column flux in
    Fortran NSM1, v1 and v3 does (``NH4_AbGrowth = AbUptakeFr_NH4 * rnb * Fb *
    AbGrowth / depth``). ``Fb`` is the fraction of the bed area that exchanges
    with the water column. The rate of change of the benthic term equals the
    water column flux, so growth and uptake conserve total N. CE-QUAL-W2
    (``water-quality.f90:1517, 2342``) uses the same unit identity.
    """
    pieces: list[float] = []
    for name in ("ammonium", "nitrate", "organic_nitrogen", "n2"):
        da = _get(registry, name)
        if da is not None:
            pieces.append(_sum_over_cells(da))

    ap = _get(registry, "algae_floating")
    if ap is not None:
        pieces.append(_sum_over_cells(ap * AP_N_PER_CHLA))
    ab = _get(registry, "benthic_algae")
    if ab is not None:
        depth = _get(registry, "depth")
        if depth is None:
            raise ValueError(
                "total_n_active_kinetics: registry has 'benthic_algae' but "
                "no 'depth'; cannot convert areal benthic-algae N to "
                "volumetric. The Tier-1.5 fixture should provide both."
            )
        pieces.append(_sum_over_cells(ab * AB_N_PER_GD * AB_FB / depth))

    return sum(pieces)


def total_c_active_kinetics(registry: Any) -> float:
    """Total carbon across POC, DOC, DIC, CBOD-as-C, and algal C-equivalents.

    All terms are reported in mg-C/L for consistency with the water-column
    pools, then summed per-cell.

    Water-column terms:
        poc + doc + dic                              (mg-C/L)
        cbod / ROC                                   (mg-O2/L -> mg-C/L)

    Floating algae C (chlorophyll-volumetric):
        algae_floating [ug-Chla/L] * AWc [mg-C/ug-Chla] = mg-C/L

    Benthic algae C (areal -> volumetric, NSM1 convention):
        benthic_algae [g-D/m^2] * (BWc/BWd) [mg-C/mg-D] * Fb / depth [m]

    See ``total_n_active_kinetics`` for the unit-identity and ``Fb``
    coupling rationale; the carbon side uses the same conversion form.
    """
    pieces: list[float] = []
    for name in ("poc", "doc", "dic"):
        da = _get(registry, name)
        if da is not None:
            pieces.append(_sum_over_cells(da))

    cbod = _get(registry, "cbod")
    if cbod is not None:
        pieces.append(_sum_over_cells(cbod / ROC))

    ap = _get(registry, "algae_floating")
    if ap is not None:
        pieces.append(_sum_over_cells(ap * AP_C_PER_CHLA))
    ab = _get(registry, "benthic_algae")
    if ab is not None:
        depth = _get(registry, "depth")
        if depth is None:
            raise ValueError(
                "total_c_active_kinetics: registry has 'benthic_algae' but "
                "no 'depth'; cannot convert areal benthic-algae C to "
                "volumetric. The Tier-1.5 fixture should provide both."
            )
        pieces.append(_sum_over_cells(ab * AB_C_PER_GD * AB_FB / depth))

    return sum(pieces)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="function")
def demo_with_reactions():
    """Build a Tier-1.5 demo with closed-system parameter overrides.

    Returns the ``Nsm1Demo`` handle from ``build_nsm1_demo``. Tests can
    iterate ``demo.step(t)`` to advance the simulation.
    """
    demo = build_nsm1_demo(
        time_step=timedelta(minutes=5),
        n_cells=5,
        process_parameters=_closed_system_process_parameters(),
    )
    return demo


# ---------------------------------------------------------------------------
# Tier-1.5 conservation tests
# ---------------------------------------------------------------------------


def test_total_n_conservation_active_kinetics(demo_with_reactions) -> None:
    """Total nitrogen is conserved across ~12 hours of default kinetics.

    The fixture disables all boundary fluxes (settling, atmospheric
    exchange, sediment release) but leaves every internal kinetic rate at
    its v3 default. Active rates that redistribute N within the closed
    set:

    * Algal growth (``mu_max_20`` = 2.0 1/d): NH4/NO3 -> algal-N
    * Algal respiration (``krp_20`` = 0.10 1/d): algal-N -> NH4
    * Algal mortality (``kdp_20`` = 0.05 1/d): algal-N -> OrgN/POC/DOC
    * Nitrification (``knit_20`` = 0.1 1/d): NH4 -> NO3
    * Denitrification (``kdnit_20`` = 0.05 1/d): NO3 -> N2
    * OrgN hydrolysis (``kon_20`` = 0.1 1/d): OrgN -> NH4

    All of these move N within the total, so it changes only by round-off.
    """
    n_initial = total_n_active_kinetics(demo_with_reactions.registry)

    start = datetime(2026, 1, 1)
    n_steps = 100  # 100 * 5 min = 8.33 h
    current = start
    for _ in range(n_steps):
        demo_with_reactions.step(current)
        current += demo_with_reactions.time_step

    n_final = total_n_active_kinetics(demo_with_reactions.registry)

    np.testing.assert_allclose(
        n_final,
        n_initial,
        rtol=1.0e-12,
        err_msg=(
            "Tier-1.5 active-kinetics total-N conservation failed. "
            f"initial={n_initial!r}, final={n_final!r}, "
            f"absolute drift={(n_final - n_initial)!r} "
            f"(relative drift={(n_final - n_initial) / n_initial:.4e})"
        ),
    )


def test_total_c_conservation_active_kinetics(demo_with_reactions) -> None:
    """Total carbon is conserved across ~12 hours of default kinetics.

    Active rates that redistribute C within the closed set:

    * Algal photosynthesis: DIC -> algal-C
    * Algal respiration: algal-C -> DIC
    * Algal mortality: algal-C -> POC/DOC
    * POC hydrolysis (``kpoc_20`` = 0.005 1/d): POC -> DOC
    * DOC oxidation (``kdoc_20`` = 0.01 1/d): DOC -> DIC
    * CBOD oxidation (``kbod_20`` = 0.12 1/d): CBOD -> DIC. The C total
      includes ``cbod / roc`` to absorb this exchange.
    """
    c_initial = total_c_active_kinetics(demo_with_reactions.registry)

    start = datetime(2026, 1, 1)
    n_steps = 100
    current = start
    for _ in range(n_steps):
        demo_with_reactions.step(current)
        current += demo_with_reactions.time_step

    c_final = total_c_active_kinetics(demo_with_reactions.registry)

    np.testing.assert_allclose(
        c_final,
        c_initial,
        rtol=1.0e-12,
        err_msg=(
            "Tier-1.5 active-kinetics total-C conservation failed. "
            f"initial={c_initial!r}, final={c_final!r}, "
            f"absolute drift={(c_final - c_initial)!r} "
            f"(relative drift={(c_final - c_initial) / c_initial:.4e})"
        ),
    )


def test_no_clip_events_under_active_kinetics(demo_with_reactions) -> None:
    """No clip events occur with default kinetics and closed boundaries.

    With physically reasonable initial conditions and default parameters,
    every state variable stays non-negative. A clip event would mean a step
    that is too long, or a wrong parameter or stoichiometric ratio.
    """
    start = datetime(2026, 1, 1)
    n_steps = 100
    current = start
    for _ in range(n_steps):
        demo_with_reactions.step(current)
        current += demo_with_reactions.time_step

    diagnostics = demo_with_reactions.model.diagnostics
    assert diagnostics.clip_events == {}, (
        f"Clip events fired under default kinetics + closed-system "
        f"boundaries: {diagnostics.clip_events!r}. "
        f"Clip log: {diagnostics.clip_log!r}"
    )


def test_state_variables_finite_and_positive(demo_with_reactions) -> None:
    """Every state variable stays finite and non-negative throughout the run.

    Stronger than the clip-events check: clipping silently zeroes
    negative values, but a NaN or +inf would propagate without firing a
    clip. This test asserts that no kinetic path produces a non-finite
    intermediate.
    """
    start = datetime(2026, 1, 1)
    n_steps = 100
    current = start
    for _ in range(n_steps):
        demo_with_reactions.step(current)
        current += demo_with_reactions.time_step

    state_names = (
        "ammonium", "nitrate", "organic_nitrogen", "n2",
        "tip", "organic_phosphorus",
        "poc", "doc", "dic",
        "pom", "cbod",
        "oxygen_dissolved",
        "alkalinity",
        "algae_floating", "benthic_algae",
        "pathogen",
    )
    failures: list[str] = []
    for name in state_names:
        if name not in demo_with_reactions.registry:
            continue
        da = demo_with_reactions.registry.get(name)
        values = np.asarray(da.values)
        if not np.all(np.isfinite(values)):
            failures.append(f"{name}: contains NaN/inf ({values!r})")
        if np.any(values < 0):
            failures.append(f"{name}: contains negative values ({values!r})")
    assert not failures, (
        "Tier-1.5: state variables failed finite/positive check after "
        f"{n_steps} substeps:\n  " + "\n  ".join(failures)
    )


# ---------------------------------------------------------------------------
# Smoke test: helpers return finite positive totals on the initial state
# ---------------------------------------------------------------------------


def test_total_n_active_kinetics_helper_returns_finite_positive(
    demo_with_reactions,
) -> None:
    """``total_n_active_kinetics`` over the initial state is positive and finite."""
    value = total_n_active_kinetics(demo_with_reactions.registry)
    assert np.isfinite(value)
    assert value > 0.0


def test_total_c_active_kinetics_helper_returns_finite_positive(
    demo_with_reactions,
) -> None:
    """``total_c_active_kinetics`` over the initial state is positive and finite."""
    value = total_c_active_kinetics(demo_with_reactions.registry)
    assert np.isfinite(value)
    assert value > 0.0
