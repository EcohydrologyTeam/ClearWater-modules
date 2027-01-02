"""List of the registry diagnostics of all 11 processes.

Every name in the list below is in the ``REGISTRY_DIAGNOSTICS`` of exactly one
process, and the processes declare no other names. When a diagnostic is added
or removed, change the list too.
"""

from __future__ import annotations

import pytest

from clearwater_modules_v3.processes import (
    Alkalinity,
    BenthicAlgae,
    CBOD,
    Carbon,
    DOX,
    FloatingAlgae,
    N2,
    Nitrogen,
    POM,
    Pathogen,
    Phosphorus,
)


# Diagnostic names of each process.
DIAGNOSTIC_NAMES: dict[type, set[str]] = {
    FloatingAlgae: {
        "algal_growth_rate",
        "algal_respiration_rate",
        "algal_death_rate",
        "algal_settling_rate",
        "algal_orgn_from_mortality_rate",
        "algal_orgp_from_mortality_rate",
        "algal_poc_from_mortality_rate",
        "algal_doc_from_mortality_rate",
        "algal_pom_from_settling_rate",
        "algal_nh4_uptake_fraction",
        "algal_light_limitation",
        "algal_nutrient_limitation_n",
        "algal_nutrient_limitation_p",
        "algal_carbon_limitation",
    },
    BenthicAlgae: {
        "balgae_growth_rate",
        "balgae_respiration_rate",
        "balgae_death_rate",
        "balgae_orgn_from_mortality_rate",
        "balgae_orgp_from_mortality_rate",
        "balgae_poc_from_mortality_rate",
        "balgae_doc_from_mortality_rate",
        "balgae_nh4_uptake_fraction",
        "balgae_light_limitation",
        "balgae_nutrient_limitation_n",
        "balgae_nutrient_limitation_p",
        "balgae_carbon_limitation",
        "balgae_chlorophyll",
    },
    Nitrogen: {
        "nitrification_flux_rate",
        "denitrification_flux_rate",
        "nh4_from_bed",
        "no3_from_bed_denit",
        "orgn_hydrolysis_rate",
        "orgn_settling_rate",
        "nh4_algal_growth_rate",
        "no3_algal_growth_rate",
        "nh4_algal_resp_rate",
        "nh4_balgae_resp_rate",
    },
    Phosphorus: {
        "orgp_hydrolysis_rate",
        "orgp_settling_rate",
        "tip_settling_rate",
        "dip_from_bed",
        "orgp_algal_mortality_rate",
        "tip_algal_growth_rate",
        "tip_balgae_growth_rate",
    },
    Carbon: {
        "poc_hydrolysis_rate",
        "doc_dic_oxidation_rate",
        "dic_atm_exchange_rate",
        "dic_sed_release_rate",
        "carbon_algal_resp_rate",
        "carbon_balgae_resp_rate",
        "carbon_algal_photo_rate",
        "carbon_balgae_photo_rate",
        "carbon_cbod_oxidation_rate",
    },
    DOX: {
        "dox_sat",
        "atm_reaeration_rate",
        "dox_nitrification_rate",
        "dox_sod_rate",
        "dox_doc_oxidation_rate",
        "dox_cbod_oxidation_rate",
        "dox_algal_photo_rate",
        "dox_algal_resp_rate",
        "dox_balgae_photo_rate",
        "dox_balgae_resp_rate",
        "sod_rate",
    },
    POM: {
        "pom_hydrolysis_rate",
        "pom_settling_rate",
        "pom_algal_mortality_rate",
        "pom_balgae_mortality_rate",
    },
    CBOD: {
        "cbod_oxidation_rate",
        "cbod_settling_rate",
    },
    N2: {
        "n2_atm_exchange_rate",
        "n2_sat",
        "total_dissolved_gas",
        "n2_denit_source_rate",
    },
    Pathogen: {
        "pathogen_natural_death_rate",
        "pathogen_light_death_rate",
        "pathogen_settling_rate",
    },
    Alkalinity: {
        "alk_nitrification_sink_rate",
        "alk_denitrification_source_rate",
        "alk_algal_growth_rate",
        "alk_algal_respiration_rate",
        "alk_balgae_growth_rate",
        "alk_balgae_respiration_rate",
        "alk_orgn_hydrolysis_rate",
    },
}


# ---------------------------------------------------------------------------
# Per-Process completeness
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cls", list(DIAGNOSTIC_NAMES.keys()), ids=lambda c: c.__name__)
def test_process_registry_diagnostics_matches_list(cls) -> None:
    """Each Process's REGISTRY_DIAGNOSTICS equals the list
    entry exactly (same set of names)."""
    expected = DIAGNOSTIC_NAMES[cls]
    actual = set(cls.REGISTRY_DIAGNOSTICS)
    missing = expected - actual
    extra = actual - expected
    assert not missing, (
        f"{cls.__name__}: REGISTRY_DIAGNOSTICS missing names: "
        f"{sorted(missing)}"
    )
    assert not extra, (
        f"{cls.__name__}: REGISTRY_DIAGNOSTICS has names not in the list: "
        f"{sorted(extra)}"
    )


# ---------------------------------------------------------------------------
# Cross-Process global uniqueness
# ---------------------------------------------------------------------------


def test_no_duplicate_names_across_processes() -> None:
    """Each name belongs to one process. With a duplicate, two processes
    would write the same registry variable."""
    name_to_process: dict[str, str] = {}
    duplicates: dict[str, list[str]] = {}

    for cls, names in DIAGNOSTIC_NAMES.items():
        for name in names:
            if name in name_to_process:
                duplicates.setdefault(name, [name_to_process[name]]).append(
                    cls.__name__
                )
            else:
                name_to_process[name] = cls.__name__

    assert not duplicates, (
        f"Names appearing in multiple Processes' "
        f"REGISTRY_DIAGNOSTICS: {duplicates}"
    )


def test_list_covers_all_processes() -> None:
    """The catalog covers all 11 pattern-aligned NSM1 Processes."""
    expected = {
        FloatingAlgae, BenthicAlgae, Nitrogen, Phosphorus, Carbon, DOX,
        POM, CBOD, N2, Pathogen, Alkalinity,
    }
    assert set(DIAGNOSTIC_NAMES.keys()) == expected


def test_catalog_total_name_count_is_expected() -> None:
    """The 11 processes declare 84 names in total."""
    total = sum(len(names) for names in DIAGNOSTIC_NAMES.values())
    expected_total = 84
    assert total == expected_total, (
        f"Total names: {total}, expected {expected_total}. "
        "After an intended change, update expected_total and the list."
    )
