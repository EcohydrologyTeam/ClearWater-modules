"""Aquatic Processes Library: water temperature (TSM) and nutrients (NSM1).

Each group of constituents is a ``Process`` class. ``Model`` runs any set of
processes that a YAML configuration lists, alone or with ClearWater-Riverine
transport. ``init_from_file`` builds a ``Model`` from the configuration.
"""

# Distribution version. Hatchling reads it from here (see
# ``[tool.hatch.version]`` in pyproject.toml).
__version__ = "0.5.0"

from clearwater_modules_v3 import parameters
from clearwater_modules_v3 import utils
# The ``examples`` subpackage is not imported here. Use
# ``from clearwater_modules_v3 import examples``.
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.config import init_from_file
from clearwater_modules_v3.processes import (
    Riverine,
    Temperature,
    BenthicAlgae,
    FloatingAlgae,
    Nitrogen,
    Pathogen,
    POM,
    CBOD,
    N2,
    Phosphorus,
    Carbon,
    DOX,
    Alkalinity,
)

__all__ = [
    "Model",
    "init_from_file",
    "Riverine",
    "Temperature",
    "BenthicAlgae",
    "FloatingAlgae",
    "Nitrogen",
    "Pathogen",
    "POM",
    "CBOD",
    "N2",
    "Phosphorus",
    "Carbon",
    "DOX",
    "Alkalinity",
]
