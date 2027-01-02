"""Pathogen reads floating algae from the registry as ``algae_floating``.

Algae shade the water and reduce the loss of pathogens by sunlight. Pathogen
reads ``algae_floating``, the name that FloatingAlgae registers, and uses
``ap`` only if that name is absent. These tests check that:

- ``algae_floating`` changes the light term, with no warning;
- ``ap`` gives the same result as ``algae_floating``;
- ``algae_floating`` is used when both are present;
- with neither name the input is zero and one warning is logged.

More algae give a larger KEXT (utils.light.L), a smaller factor
(1 - exp(-KEXT*d)) / (KEXT*d), and so a smaller
``pathogen_light_death_rate``.
"""
from __future__ import annotations

import logging
from datetime import datetime, timedelta

import numpy as np
import xarray as xr

from clearwater_modules_v3.examples import InMemoryRegistry
from clearwater_modules_v3.processes.pathogen import Pathogen


N = 5
START = datetime(2026, 1, 1, 0, 0, 0)
PATHOGEN_LOGGER = "clearwater_modules_v3.processes.pathogen"


def _da(value) -> xr.DataArray:
    return xr.DataArray(np.full(N, value, dtype=float), dims=["nface"])


def _registry(*, algae_floating=None, ap=None, solar=300.0) -> InMemoryRegistry:
    """Build a registry with the required pathogen forcings plus the
    requested floating-algae name(s). ``Solid`` and ``poc`` are registered
    as zero so the only shading input that varies is the algae, and so
    they emit no missing-input warnings."""
    reg = InMemoryRegistry()
    reg.register("pathogen", _da(1.0e4))
    reg.register("water_temperature", _da(20.0))
    reg.register("depth", _da(1.0))
    reg.register("solar_radiation", _da(solar))
    reg.register("Solid", _da(0.0))
    reg.register("poc", _da(0.0))
    if algae_floating is not None:
        reg.register("algae_floating", _da(algae_floating))
    if ap is not None:
        reg.register("ap", _da(ap))
    return reg


def _light_rate(registry) -> np.ndarray:
    """Run a fresh Pathogen one step against ``registry`` and return the
    cached positive-magnitude light-death rate (pattern-F diagnostic)."""
    p = Pathogen()
    p.run(START, registry)
    return np.asarray(p.pathogen_light_death_rate)


def test_algae_floating_drives_shading_no_warning(caplog):
    """``algae_floating`` is read and shades the light term; no
    missing-input warning; result differs from (is below) zero-algae."""
    with caplog.at_level(logging.WARNING, logger=PATHOGEN_LOGGER):
        rate_bloom = _light_rate(_registry(algae_floating=50.0))
    assert not any(
        "not present" in r.getMessage() for r in caplog.records
    ), "algae_floating present -> must not emit a fallback warning"

    rate_zero = _light_rate(_registry(algae_floating=0.0))
    assert np.all(rate_bloom > 0.0)
    # Shading reduces the light-death magnitude (see module docstring).
    assert np.all(rate_bloom < rate_zero)


def test_ap_gives_same_result():
    """Reading ``ap`` when ``algae_floating`` is absent is
    value-equivalent to reading ``algae_floating`` with the same value."""
    rate_algae = _light_rate(_registry(algae_floating=50.0))
    rate_ap = _light_rate(_registry(ap=50.0))
    np.testing.assert_array_equal(rate_algae, rate_ap)


def test_algae_floating_used_when_both_present():
    """When both names are present, ``algae_floating`` wins over ``ap``."""
    rate_both = _light_rate(_registry(algae_floating=50.0, ap=999.0))
    rate_algae_only = _light_rate(_registry(algae_floating=50.0))
    np.testing.assert_array_equal(rate_both, rate_algae_only)

    # And it must NOT match the result of using ``ap``.
    rate_ap_value = _light_rate(_registry(ap=999.0))
    assert not np.allclose(rate_both, rate_ap_value)


def test_missing_both_treated_as_zero():
    """With neither name present, the algae input is zero, and the
    light term is the same as with an explicit zero."""
    rate_missing = _light_rate(_registry())  # neither algae_floating nor ap
    rate_zero = _light_rate(_registry(algae_floating=0.0))
    np.testing.assert_array_equal(rate_missing, rate_zero)


def test_missing_both_warns_once(caplog):
    """The missing-input warning names ``algae_floating`` and fires
    only once (the one-time latch), even across multiple substeps."""
    reg = _registry()  # neither algae_floating nor ap
    p = Pathogen()
    with caplog.at_level(logging.WARNING, logger=PATHOGEN_LOGGER):
        p.run(START, reg)
        p.run(START, reg)
    algae_warnings = [
        r.getMessage()
        for r in caplog.records
        if "algae_floating" in r.getMessage() and "not present" in r.getMessage()
    ]
    assert len(algae_warnings) == 1
