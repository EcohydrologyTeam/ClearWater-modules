"""Declared ``variables`` and ``output_variables`` of the NSM1 processes.

``init_from_file`` requires a provider for every name in ``variables``, and the
wet mask applies to the names in ``output_variables``.

1. FloatingAlgae declares ``"algae_floating"``, the name it reads and writes.
2. N2 does not declare ``"total_dissolved_gas"`` as an input, because it only
   writes it.
3. ``output_variables`` lists the states a process writes and not its inputs.
   BenthicAlgae is a subclass of FloatingAlgae and declares its own state,
   ``benthic_algae``.
"""
from __future__ import annotations

from clearwater_modules_v3.processes.floating_algae import FloatingAlgae
from clearwater_modules_v3.processes.benthic_algae import BenthicAlgae
from clearwater_modules_v3.processes.n2 import N2


def test_floating_algae_declares_its_state():
    """variables names the state ``algae_floating`` (read/written
    at runtime), not ``floating_algae``."""
    assert "algae_floating" in FloatingAlgae.variables
    assert "floating_algae" not in FloatingAlgae.variables
    assert FloatingAlgae.output_variables == ["algae_floating"]


def test_n2_excludes_derived_diagnostic_from_inputs():
    """total_dissolved_gas is a write-only derived diagnostic - it belongs
    in REGISTRY_DIAGNOSTICS, not in variables (required inputs)."""
    assert "total_dissolved_gas" not in N2.variables
    assert "total_dissolved_gas" in N2.REGISTRY_DIAGNOSTICS
    assert "n2" in N2.variables
    assert N2.output_variables == ["n2"]


def test_benthic_output_variables_overrides_floating():
    """BenthicAlgae subclasses FloatingAlgae; its written state is
    ``benthic_algae``, so it must NOT inherit FloatingAlgae's
    ``output_variables`` (which would NaN-mask the wrong state on dry cells)."""
    assert BenthicAlgae.output_variables == ["benthic_algae"]
    assert BenthicAlgae.output_variables != FloatingAlgae.output_variables
    assert "benthic_algae" in BenthicAlgae.variables


def test_output_variables_are_states_not_forcings():
    """Each output is also declared as a variable (the process reads its own
    state), and input forcings are never in output_variables (so the wet-mask
    does not NaN-mask forcings)."""
    for cls in (FloatingAlgae, BenthicAlgae, N2):
        for out in cls.output_variables:
            assert out in cls.variables, (
                f"{cls.__name__}: output {out!r} not declared in variables"
            )
    assert "solar_radiation" not in FloatingAlgae.output_variables
    assert "solar_radiation" not in BenthicAlgae.output_variables
    for forcing in ("water_temperature", "depth", "atmospheric_pressure"):
        assert forcing not in N2.output_variables
