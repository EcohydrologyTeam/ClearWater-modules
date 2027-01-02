"""Default rates and limitation factors of FloatingAlgae and BenthicAlgae.

- Processes built with default parameters must give the rates of the v1
  functions evaluated with ``ALGAE_DEFAULTS`` and ``BALGAE_DEFAULTS``. This
  shows that the processes read their defaults. The constants come from the
  defaults dictionaries, so the tests stay valid if a default changes.
- FloatingAlgae ``limit_light`` option 1 (half-saturation) equals v1 ``FL``.
- FloatingAlgae ``rate_growth`` option 3 (harmonic mean) is zero only when
  FN == 0 or FP == 0.
- BenthicAlgae ``limit_light`` option 3 (Steele) equals v1 ``FLb`` option 3.
- BenthicAlgae ``limit_nitrogen``, ``limit_phosphorus`` and ``limit_density``
  use ``KsNb``, ``KsPb`` and ``Ksb``, not the FloatingAlgae values.
"""
from datetime import timedelta

import numpy as np
import pytest
import xarray as xr

from clearwater_modules.nsm1 import processes as v1
from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae
from clearwater_modules_v3.parameters.algae import DEFAULTS as ALGAE_DEFAULTS


# ----- Shared fixtures ----------------------------------------------------

@pytest.fixture
def algae_5cell():
    return xr.DataArray(np.array([10.0, 20.0, 30.0, 40.0, 50.0]))


@pytest.fixture
def benthic_5cell():
    return xr.DataArray(np.array([5.0, 10.0, 15.0, 20.0, 25.0]))


@pytest.fixture
def water_temp_5cell():
    return xr.DataArray(np.array([15.0, 18.0, 20.0, 22.0, 25.0]))


@pytest.fixture
def depth_5cell():
    return xr.DataArray(np.array([0.5, 1.0, 1.5, 2.0, 3.0]))


@pytest.fixture
def par_5cell():
    return xr.DataArray(np.array([20.0, 50.0, 100.0, 200.0, 400.0]))


# ----- Default FloatingAlgae rates match v1 -------------------------------

class TestFloatingAlgaeDefaultsAreLiteratureAligned:
    """``FloatingAlgae()`` uses the values in ALGAE_DEFAULTS.

    The reference rates come from the v1 rate functions with the constants in
    ALGAE_DEFAULTS. ``parameters/algae.py`` gives the sources of the values
    (Bowie 1985 EPA/600/3-85/040; QUAL2K v2.11; CE-QUAL-W2 v4.5)."""

    def test_default_respiration_matches_v1(self, algae_5cell, water_temp_5cell):
        fa = FloatingAlgae()
        v2_rate = fa.rate_respiration(algae_5cell, water_temp_5cell)
        krp_tc = v1.krp_tc(
            water_temp_5cell, ALGAE_DEFAULTS["krp_20"], ALGAE_DEFAULTS["krp_theta"]
        )
        v1_rate = v1.ApRespiration(krp_tc, algae_5cell)
        np.testing.assert_allclose(v2_rate.values, v1_rate.values, rtol=1e-6)

    def test_default_death_matches_v1_equation(self, algae_5cell, water_temp_5cell):
        fa = FloatingAlgae()
        v2_rate = fa.rate_death(algae_5cell, water_temp_5cell)
        kdp_tc = v1.kdp_tc(
            water_temp_5cell, ALGAE_DEFAULTS["kdp_20"], ALGAE_DEFAULTS["kdp_theta"]
        )
        v1_rate = v1.ApDeath(kdp_tc, algae_5cell)
        np.testing.assert_allclose(v2_rate.values, v1_rate.values, rtol=1e-6)

    def test_default_settling_matches_v1(self, algae_5cell, depth_5cell):
        fa = FloatingAlgae()
        v2_rate = fa.rate_settling(algae_5cell, depth_5cell)
        v1_rate = v1.ApSettling(ALGAE_DEFAULTS["vsap"], algae_5cell, depth_5cell)
        np.testing.assert_allclose(v2_rate.values, v1_rate.values, rtol=1e-6)

    def test_default_KsN_KsP_match_v3_defaults(self):
        fa = FloatingAlgae()
        # ALGAE_DEFAULTS: KsN=0.04, KsP=0.0012
        assert fa.KsN == 0.04
        assert fa.KsP == 0.0012
        assert fa.nitrogen_michaelis_menton_constant == 0.04
        assert fa.phosphorus_michaelis_menton_constant == 0.0012

    def test_default_growth_rate_uses_default_constants(
        self, algae_5cell, water_temp_5cell
    ):
        fa = FloatingAlgae()
        # All-1 limit factors so the result == mu_max_tc * Ap.
        ones = xr.ones_like(algae_5cell)
        v2_rate = fa.rate_growth(
            algae_5cell, water_temp_5cell, ones, ones, ones
        )
        mu_max_tc_val = v1.mu_max_tc(
            water_temp_5cell,
            ALGAE_DEFAULTS["mu_max_20"],
            ALGAE_DEFAULTS["mu_max_theta"],
        )
        v1_rate = v1.ApGrowth(mu_max_tc_val, algae_5cell)
        np.testing.assert_allclose(v2_rate.values, np.asarray(v1_rate), rtol=1e-6)


# ----- Default BenthicAlgae rates --------------------------------

class TestBenthicAlgaeDefaults:
    """``BenthicAlgae()`` uses the values in BALGAE_DEFAULTS
    (mub_max_20=1.0/mub_max_theta=1.047, kdb_20=0.1/kdb_theta=1.047,
    krb_20=0.1/krb_theta=1.06, KsNb=0.25, KsPb=0.125, Ksb=10.0), not the
    FloatingAlgae values."""

    def test_default_respiration_matches_v1_equation(self, benthic_5cell, water_temp_5cell):
        ba = BenthicAlgae()
        v2_rate = ba.rate_respiration(benthic_5cell, water_temp_5cell)
        # v1 krb_tc(krb_20, TwaterC, krb_theta) with the v3 rate.
        krb_tc = v1.krb_tc(0.1, water_temp_5cell, 1.06)
        v1_rate = v1.AbRespiration(krb_tc, benthic_5cell)
        np.testing.assert_allclose(v2_rate.values, v1_rate.values, rtol=1e-6)

    def test_default_death_matches_v1_equation(self, benthic_5cell, water_temp_5cell):
        ba = BenthicAlgae()
        v2_rate = ba.rate_death(benthic_5cell, water_temp_5cell)
        kdb_tc = v1.kdb_tc(0.1, water_temp_5cell, 1.047)
        v1_rate = v1.AbDeath(kdb_tc, benthic_5cell)
        np.testing.assert_allclose(v2_rate.values, v1_rate.values, rtol=1e-6)

    def test_default_KsNb_KsPb_Ksb_match_v3_defaults(self):
        ba = BenthicAlgae()
        # BALGAE_DEFAULTS: KsNb=0.25, KsPb=0.125, Ksb=10.0
        assert ba.KsNb == 0.25
        assert ba.KsPb == 0.125
        assert ba.Ksb == 10.0
        # And the inherited attribute names mirror the benthic
        # values (not the floating defaults).
        assert ba.nitrogen_michaelis_menton_constant == 0.25
        assert ba.phosphorus_michaelis_menton_constant == 0.125
        assert ba.density_michaelis_menton_constant == 10.0

    def test_default_limit_density_matches_v1_FSb(self, benthic_5cell):
        ba = BenthicAlgae()
        v2_limit = ba.limit_density(algae=benthic_5cell)
        v1_limit = v1.FSb(Ab=benthic_5cell, Ksb=10.0)
        np.testing.assert_allclose(v2_limit.values, np.asarray(v1_limit), rtol=1e-6)

    def test_default_limit_nitrogen_uses_KsNb(self):
        ba = BenthicAlgae()
        ba.use_nitrate = True
        ba.use_ammonium = True
        nh4 = xr.DataArray(np.array([0.05, 0.10, 0.15]))
        no3 = xr.DataArray(np.array([0.10, 0.20, 0.30]))
        v2 = ba.limit_nitrogen(nitrate=no3.copy(deep=True), ammonium=nh4.copy(deep=True))
        v1_ = v1.FNb(use_NH4=True, use_NO3=True, NH4=nh4, NO3=no3, KsNb=0.25)
        np.testing.assert_allclose(np.asarray(v2), np.asarray(v1_), rtol=1e-6)

    def test_default_limit_phosphorus_uses_KsPb(self):
        ba = BenthicAlgae()
        ba.use_phosphate = True
        tip = xr.DataArray(np.array([0.05, 0.10, 0.15]))
        fdp = 0.5
        v2 = ba.limit_phosphorus(concentration=tip, fraction_dissolved=fdp)
        v1_ = v1.FPb(fdp=fdp, TIP=tip, use_TIP=True, KsPb=0.125)
        np.testing.assert_allclose(np.asarray(v2), np.asarray(v1_), rtol=1e-6)

    def test_default_growth_rate_matches_v1_equation(
        self, benthic_5cell, water_temp_5cell
    ):
        ba = BenthicAlgae()
        ones = xr.ones_like(benthic_5cell)
        v2_rate = ba.rate_growth(
            benthic_5cell, water_temp_5cell, ones, ones, ones, ones
        )
        # v1 mub_max_tc with the v3 rate.
        mub_max_tc_val = v1.mub_max_tc(1.0, water_temp_5cell, 1.047)
        v1_rate = v1.AbGrowth(mub_max_tc_val, benthic_5cell)
        np.testing.assert_allclose(v2_rate.values, np.asarray(v1_rate), rtol=1e-6)


# ----- FloatingAlgae limit_light option 1 ---------------------------------

def test_floating_algae_limit_light_option1_matches_v1_FL(
    algae_5cell, depth_5cell, par_5cell
):
    """``(1/(L*d)) * log( (KL+PAR) / (KL+PAR*exp(-Ld)) )``: the whole
    ratio is inside the log."""
    fa = FloatingAlgae()
    fa.use_nitrate = True
    fa.use_ammonium = True
    fa.use_phosphate = True
    fa.light_limitation_option = 1
    # Default values: KL=10.0 (DEFAULTS), light_attenuation_coefficient=1.0.
    v2_limit = fa.limit_light(
        algae=algae_5cell, depth=depth_5cell, surface_light_intensity=par_5cell
    )
    # v1 FL with the same parameters and the same inputs.
    v1_limit = v1.FL(
        Ap=algae_5cell, depth=depth_5cell, PAR=par_5cell,
        light_limitation_option=1, KL=10.0, L=1.0,
    )
    np.testing.assert_allclose(np.asarray(v2_limit), np.asarray(v1_limit), rtol=1e-6)


# ----- FloatingAlgae rate_growth option 3, harmonic mean ------------------

class TestFloatingAlgaeHarmonicGrowthGuard:
    """The harmonic mean is zero when FN == 0 or FP == 0, and not when
    FP == 1."""

    def test_harmonic_mean_FP_one_does_not_zero_growth(
        self, algae_5cell, water_temp_5cell
    ):
        """With FP == 1 (P does not limit growth) growth is not zero."""
        fa = FloatingAlgae(growth_rate_option=3)
        ones = xr.ones_like(algae_5cell)
        half = xr.full_like(algae_5cell, 0.5)
        # FN=0.5, FP=1.0, FL=1.0 -> mu = mu_max_tc * 1 * 2 / (1/0.5 + 1/1) = mu_max_tc * 2/3.
        v2_rate = fa.rate_growth(algae_5cell, water_temp_5cell, ones, half, ones)
        mu_max_tc_val = v1.mu_max_tc(
            water_temp_5cell,
            ALGAE_DEFAULTS["mu_max_20"],
            ALGAE_DEFAULTS["mu_max_theta"],
        )
        v1_mu = v1.mu(
            mu_max_tc=mu_max_tc_val, growth_rate_option=3,
            FL=ones, FP=ones, FN=half,
        )
        v1_rate = v1.ApGrowth(v1_mu, algae_5cell)
        np.testing.assert_allclose(v2_rate.values, np.asarray(v1_rate), rtol=1e-6)
        # And ensure result is non-zero.
        assert (v2_rate.values > 0).all()

    def test_harmonic_mean_FP_zero_zeros_growth(
        self, algae_5cell, water_temp_5cell
    ):
        """When FP==0, growth must zero out (avoids 1/FP division)."""
        fa = FloatingAlgae(growth_rate_option=3)
        ones = xr.ones_like(algae_5cell)
        zeros = xr.zeros_like(algae_5cell)
        # FP==0 case.
        v2_rate = fa.rate_growth(algae_5cell, water_temp_5cell, zeros, ones, ones)
        np.testing.assert_array_equal(v2_rate.values, np.zeros_like(v2_rate.values))


# ----- BenthicAlgae limit_light option 3, Steele --------------------------

def test_benthic_algae_limit_light_option3_steele_matches_v1(
    benthic_5cell, depth_5cell, par_5cell
):
    """The Steele form is ``x * exp(1 - x)`` with ``x = PAR*KEXT/KLb``."""
    ba = BenthicAlgae(light_limitation_option=3)
    ba.use_nitrate = True
    ba.use_ammonium = True
    ba.use_phosphate = True
    v2_limit = ba.limit_light(
        algae=benthic_5cell, depth=depth_5cell, surface_light_intensity=par_5cell
    )
    # v1 FLb with KLb=10 (BALGAE_DEFAULTS), L=1.0 (default).
    v1_limit = v1.FLb(
        Ab=benthic_5cell, depth=depth_5cell, PAR=par_5cell,
        b_light_limitation_option=3, KLb=10.0, L=1.0,
    )
    np.testing.assert_allclose(np.asarray(v2_limit), np.asarray(v1_limit), rtol=1e-6)
