"""Default values of ``vson_20``, ``lambdam`` and ``lambdas``.

Each value must match its source and must be the same in every module that
holds it. See ``parameter_defaults_corrections.md`` Sections 1.8, 1.9 and 2.8.

* ``vson_20`` = 0.01 m/d: Fortran ``modGlobalParam.f90:92`` and v1
  ``GlobalVars.vson``.
* ``lambdam`` = 0.174 L/(mg*m): Fortran ``modGlobalParam.f90:68`` and QUAL2K
  Table 6. The v1 default is 0.0174; the v1 tests set 0.174.
"""
from clearwater_modules_v3.parameters.global_vars import DEFAULTS as GLOBAL_VARS_DEFAULTS
from clearwater_modules_v3.parameters.nitrogen import DEFAULTS as NITROGEN_DEFAULTS


def test_vson_20_matches_fortran_and_v1():
    """``vson_20`` is 0.01 m/d (Fortran modGlobalParam.f90:92, v1
    GlobalVars.vson). See Section 1.8.
    """
    assert NITROGEN_DEFAULTS["vson_20"] == 0.01


def test_vson_20_matches_global_vars_vson():
    """``vson_20`` in the nitrogen parameters equals ``global_vars.vson``."""
    assert NITROGEN_DEFAULTS["vson_20"] == GLOBAL_VARS_DEFAULTS["vson"]


def test_lambdam_matches_fortran_and_qual2k():
    """``lambdam`` is 0.174 L/(mg*m) (Fortran modGlobalParam.f90:68 and
    QUAL2K Table 6). See Section 1.9.
    """
    assert GLOBAL_VARS_DEFAULTS["lambdam"] == 0.174


def test_pathogen_inline_lambdam_matches_global_vars():
    """``_LIGHT_DEFAULTS`` in ``processes/pathogen.py`` equals
    ``global_vars.lambdam``, so a Pathogen built without parameters uses the
    same value.
    """
    from clearwater_modules_v3.processes.pathogen import _LIGHT_DEFAULTS

    assert _LIGHT_DEFAULTS["lambdam"] == GLOBAL_VARS_DEFAULTS["lambdam"]


def test_lambdas_active_in_light_extinction():
    """The term ``lambdas * Solid`` is always part of the light extinction
    (v1 ``shared/processes.py:232``; Fortran ``modGlobalParam.f90``
    ``LightExtCoefficient``), so the default 0.052 must not be zero.
    """
    assert GLOBAL_VARS_DEFAULTS["lambdas"] == 0.052


def test_lambdam_smoke_via_L_utility():
    """End-to-end smoke test: the ``lambdam`` value is consumed by the
    ``utils.light.L`` utility. 0.174 and the v1 default, 0.0174, give clearly
    different extinction coefficients.
    """
    import numpy as np
    import xarray as xr

    from clearwater_modules_v3.utils.light import L

    # 5-cell smoke registry. POC=2 mg/L makes the lambdam term meaningful.
    cells = 5
    lambda0 = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["lambda0"]))
    lambda1 = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["lambda1"]))
    lambda2 = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["lambda2"]))
    lambdas = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["lambdas"]))
    lambdam = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["lambdam"]))
    Solid = xr.DataArray(np.full(cells, 1.0))
    POC = xr.DataArray(np.full(cells, 2.0))
    fcom = xr.DataArray(np.full(cells, GLOBAL_VARS_DEFAULTS["fcom"]))
    Ap = xr.DataArray(np.full(cells, 0.0))
    use_Algae = xr.DataArray(np.full(cells, False))
    use_POC = xr.DataArray(np.full(cells, True))

    extinction = L(
        lambda0=lambda0,
        lambda1=lambda1,
        lambda2=lambda2,
        lambdas=lambdas,
        lambdam=lambdam,
        Solid=Solid,
        POC=POC,
        fcom=fcom,
        Ap=Ap,
        use_Algae=use_Algae,
        use_POC=use_POC,
    )

    # Expected: lambda0 + lambdas*Solid + lambdam * POC / fcom
    #         = 0.2 + 0.052*1.0 + 0.174 * 2.0 / 0.4
    #         = 0.2 + 0.052 + 0.87 = 1.122
    expected = (
        GLOBAL_VARS_DEFAULTS["lambda0"]
        + GLOBAL_VARS_DEFAULTS["lambdas"] * 1.0
        + GLOBAL_VARS_DEFAULTS["lambdam"] * 2.0 / GLOBAL_VARS_DEFAULTS["fcom"]
    )
    np_extinction = np.asarray(extinction)
    np.testing.assert_allclose(np_extinction, np.full(cells, expected), rtol=1e-12)

    # With lambdam = 0.174 the POC term, 0.87, is the largest. With 0.0174 it
    # would be 0.087, and the extinction 0.339.
    assert np_extinction[0] > 0.5
