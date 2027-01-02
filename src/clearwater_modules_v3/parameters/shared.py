"""Parameters that more than one NSM1 process holds a copy of.

NSM1 defines each of these values once. In v3 every process keeps its own
copy so that it can run alone. When the copies differ, one process removes
mass at one ratio and another adds it at a different ratio, and the N, P or C
budget no longer closes. ``share_parameters`` gives all processes in a model
the same value.

The reaeration settings in ``REAERATION_PARAMETERS`` are shared in the same way
by DOX, N2 and Carbon, because one formula gives the exchange coefficient of
oxygen, and those of N2 and CO2 are multiples of it
(``utils.reaeration.N2_TO_O2_EXCHANGE`` and ``CO2_TO_O2_EXCHANGE``). To use
different settings for one gas, set ``reaeration_override: True`` in the
parameters of its process. That process then uses only its own values and the
defaults, and the other two share theirs.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from clearwater_modules_v3.model import Model


# Processes that exchange gas with the air, and the settings of that exchange.
REAERATION_PROCESSES: tuple[str, ...] = ("DOX", "N2", "Carbon")
REAERATION_PARAMETERS: tuple[str, ...] = (
    "hydraulic_reaeration_option",
    "wind_reaeration_option",
    "kah_20_user",
    "kaw_20_user",
    "kah_theta",
    "kaw_theta",
    "min_reaeration_ka",
    "min_reaeration_depth",
    "wind_input_height",
    "velocity",
    "flow",
    "topwidth",
    "slope",
    "shear_velocity",
    "wind_speed",
)

# Parameter name -> (process, attribute) pairs that hold a copy. The attribute
# differs from the parameter name only for the older names on Nitrogen.
SHARED_PARAMETERS: dict[str, tuple[tuple[str, str], ...]] = {
    # Floating algae stoichiometric weights (mg-C, mg-N, ug-Chla per unit)
    "AWc": (
        ("FloatingAlgae", "AWc"), ("Carbon", "AWc"), ("DOX", "AWc"),
        ("Alkalinity", "AWc"),
    ),
    "AWn": (
        ("FloatingAlgae", "AWn"),
        ("Nitrogen", "floating_algae_nitrogen_weight"),
    ),
    "AWa": (
        ("FloatingAlgae", "AWa"), ("Carbon", "AWa"), ("DOX", "AWa"),
        ("Alkalinity", "AWa"), ("Nitrogen", "algal_chlorophyll"),
    ),
    # Benthic algae stoichiometric weights (mg-C, mg-N, mg-D per unit)
    "BWc": (
        ("BenthicAlgae", "BWc"), ("Carbon", "BWc"), ("DOX", "BWc"),
        ("Alkalinity", "BWc"),
    ),
    "BWn": (
        ("BenthicAlgae", "BWn"),
        ("Nitrogen", "benthic_algae_nitrogen_weight"),
    ),
    "BWd": (
        ("BenthicAlgae", "BWd"), ("Carbon", "BWd"), ("DOX", "BWd"),
        ("Alkalinity", "BWd"),
    ),
    # Fraction of the bottom available to benthic algae (unitless)
    "Fb": (
        ("BenthicAlgae", "Fb"), ("Carbon", "Fb"), ("DOX", "Fb"),
        ("Alkalinity", "Fb"), ("Phosphorus", "Fb"),
    ),
    # Fraction of benthic mortality released to the water (unitless)
    "Fw": (("BenthicAlgae", "Fw"),),
    # Fraction of algal mortality carbon that becomes POC (unitless)
    "f_pocp": (("FloatingAlgae", "f_pocp"), ("Carbon", "f_pocp")),
    "f_pocb": (("BenthicAlgae", "f_pocb"), ("Carbon", "f_pocb")),
    # Algal preference for ammonium over nitrate (unitless)
    "PN": (("Nitrogen", "PN"), ("FloatingAlgae", "PN")),
    "PNb": (("Nitrogen", "PNb"), ("BenthicAlgae", "PNb")),
    # Oxygen used per carbon oxidized (mg-O2/mg-C)
    "roc": (("Carbon", "roc"), ("DOX", "roc")),
    # POC settling velocity (m/d)
    "vsoc": (("Carbon", "vsoc"), ("POM", "vsoc")),
    # Active sediment layer thickness (m)
    "h2": (("POM", "h2"), ("FloatingAlgae", "h2"), ("BenthicAlgae", "h2")),
    # Carbon fraction of organic matter (mg-C/mg-D)
    "fcom": (
        ("POM", "fcom"), ("FloatingAlgae", "fcom"), ("BenthicAlgae", "fcom"),
        ("Pathogen", "fcom"),
    ),
    # Phosphorus partitioning (L/kg) and suspended solids (mg/L)
    "kdpo4": (
        ("Phosphorus", "kdpo4"), ("FloatingAlgae", "kdpo4"),
        ("BenthicAlgae", "kdpo4"),
    ),
    "Solid": (
        ("Phosphorus", "Solid"), ("FloatingAlgae", "Solid"),
        ("BenthicAlgae", "Solid"), ("Pathogen", "Solid"),
    ),
    # Total inorganic phosphorus is a state (True) or not modeled (False)
    "use_TIP": (
        ("Phosphorus", "use_TIP"), ("FloatingAlgae", "use_TIP"),
        ("BenthicAlgae", "use_TIP"),
    ),
    # Fraction of solar radiation that algae can use (unitless)
    "Fr_PAR": (
        ("FloatingAlgae", "Fr_PAR"), ("BenthicAlgae", "Fr_PAR"),
    ),
    # Light extinction: background (1/m), chlorophyll (1/m per ug-Chla/L and
    # 1/m per (ug-Chla/L)^(2/3)), suspended solids, POM and DOC (L/mg/m)
    **{
        name: tuple(
            (process, name)
            for process in ("FloatingAlgae", "BenthicAlgae", "Pathogen")
        )
        for name in (
            "lambda0", "lambda1", "lambda2", "lambdas", "lambdam", "lambdad",
        )
    },
    # Sediment oxygen demand: g-O2/m2/d, unitless, mg-O2/L
    "SOD_20": (("DOX", "SOD_20"), ("Carbon", "SOD_20")),
    "SOD_theta": (("DOX", "SOD_theta"), ("Carbon", "SOD_theta")),
    "KsSOD": (("DOX", "KsSOD"), ("Carbon", "KsSOD")),
    # Exchange of O2, N2 and CO2 with the air
    **{
        name: tuple((process, name) for process in REAERATION_PROCESSES)
        for name in REAERATION_PARAMETERS
    },
}


def _default_values() -> dict[str, Any]:
    """Return the default of every shared parameter from its own table."""
    from clearwater_modules_v3 import parameters as tables

    sources = (
        tables.ALGAE_DEFAULTS,
        tables.BALGAE_DEFAULTS,
        tables.CARBON_DEFAULTS,
        tables.DOX_DEFAULTS,
        tables.GLOBAL_VARS_DEFAULTS,
        tables.GLOBAL_PARAMETERS_DEFAULTS,
        tables.NITROGEN_DEFAULTS,
        tables.PHOSPHORUS_DEFAULTS,
        tables.POM_DEFAULTS,
    )
    return {
        name: next(table[name] for table in sources if name in table)
        for name in SHARED_PARAMETERS
    }


def share_parameters(model: "Model") -> None:
    """Give every process in ``model`` the same value of each shared parameter.

    A value set by the user on any one process is copied to the other
    processes that hold the parameter. A process counts as set by the user
    when the parameter is in its ``parameters`` dict or its value differs from
    the default. Processes that are not in the model are skipped. A process
    with ``reaeration_override`` True is skipped for the reaeration settings.

    Each NSM1 process calls this from ``init_process``. The first call does
    the work and later calls find equal values.

    Args:
        model: Object with ``has_process(name)`` and ``get_process(name)``.

    Raises:
        ValueError: Two processes were given different values for the same
            parameter.
    """
    if not (hasattr(model, "has_process") and hasattr(model, "get_process")):
        return

    defaults = _default_values()
    for name, holders in SHARED_PARAMETERS.items():
        present = [
            (process_name, model.get_process(process_name), attribute)
            for process_name, attribute in holders
            if model.has_process(process_name)
        ]
        is_reaeration = name in REAERATION_PARAMETERS
        if is_reaeration:
            present = [
                p for p in present
                if not getattr(p[1], "reaeration_override", False)
            ]
        present = [p for p in present if hasattr(p[1], p[2])]

        chosen = None
        given = False
        for process_name, process, attribute in present:
            value = getattr(process, attribute)
            in_parameters = attribute in getattr(process, "user_parameters", {})
            given = given or in_parameters
            if not in_parameters and np.array_equal(value, defaults[name]):
                continue
            if chosen is None:
                chosen = (process_name, value)
            elif not np.array_equal(value, chosen[1]):
                if is_reaeration:
                    raise ValueError(
                        f"Reaeration parameter {name!r} is {chosen[1]!r} on "
                        f"{chosen[0]} and {value!r} on {process_name}. DOX, N2 "
                        "and Carbon share these settings. Set it on one "
                        "process only. If one gas must differ, set "
                        "reaeration_override: True on its process."
                    )
                raise ValueError(
                    f"Parameter {name!r} is {chosen[1]!r} on {chosen[0]} and "
                    f"{value!r} on {process_name}. These processes must use "
                    "the same value or the mass balance does not close. Set "
                    "it on one process only, or set the same value on each."
                )

        if chosen is not None:
            for _, process, attribute in present:
                setattr(process, attribute, chosen[1])
                if given:
                    # Names that a user gave on this or another process.
                    process.__dict__.setdefault(
                        "shared_user_parameters", set()
                    ).add(attribute)


def use_temperature_wind_height(process, model: "Model") -> None:
    """Set ``wind_input_height`` of a gas exchange process.

    The value is that of the ``Temperature`` process when it is in the model,
    so that both read the same wind measurement in the same way. A height that
    the user gave on a gas exchange process takes precedence. Call this after
    ``share_parameters``.

    Args:
        process: ``DOX``, ``N2`` or ``Carbon``.
        model: Object with ``has_process(name)`` and ``get_process(name)``.
    """
    name = "wind_input_height"
    if name in process.user_parameters or name in getattr(
        process, "shared_user_parameters", ()
    ):
        return
    if model.has_process("Temperature"):
        height = getattr(model.get_process("Temperature"), name, 2.0)
        setattr(process, name, float(height))
