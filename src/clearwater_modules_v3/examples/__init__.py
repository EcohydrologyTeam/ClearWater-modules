"""v3 NSM1 example helpers.

Helper modules that construct runnable v3 NSM1 models without a
configuration file. They build the same set of processes as
``init_from_file`` with ``config/nsm1_default.yml``, but take the initial
conditions and forcings from memory, so no Riverine mesh or CSV file is
needed.
"""

from clearwater_modules_v3.examples.nsm1_demo_setup import (
    InMemoryRegistry,
    build_nsm1_demo,
    default_initial_conditions,
    default_process_parameters,
)

__all__ = [
    "InMemoryRegistry",
    "build_nsm1_demo",
    "default_initial_conditions",
    "default_process_parameters",
]
