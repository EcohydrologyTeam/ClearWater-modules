"""The ``use_SedFlux`` option of ``Nitrogen`` and ``Phosphorus``.

``use_SedFlux=True`` raises ``NotImplementedError``, because sediment fluxes are
outside the scope of the two processes.
"""
import pytest


def test_nitrogen_use_sedflux_true_raises_notimplementederror():
    """Nitrogen(parameters={'use_SedFlux': True}) raises
    NotImplementedError instead of running without the sediment fluxes."""
    from clearwater_modules_v3.processes.nitrogen import Nitrogen

    with pytest.raises(NotImplementedError) as excinfo:
        Nitrogen(parameters={"use_SedFlux": True})
    msg = str(excinfo.value)
    assert "use_SedFlux" in msg
    assert "Section 2.1" in msg


def test_nitrogen_use_sedflux_false_constructs_normally():
    """Nitrogen(parameters={'use_SedFlux': False}) and
    Nitrogen() with no params should both construct without raising
    (only ``True`` raises)."""
    from clearwater_modules_v3.processes.nitrogen import Nitrogen

    Nitrogen(parameters={"use_SedFlux": False})
    Nitrogen()


def test_phosphorus_use_sedflux_true_raises_notimplementederror():
    """Phosphorus(parameters={'use_SedFlux': True}) raises
    NotImplementedError instead of running without the sediment fluxes."""
    from clearwater_modules_v3.processes.phosphorus import Phosphorus

    with pytest.raises(NotImplementedError) as excinfo:
        Phosphorus(parameters={"use_SedFlux": True})
    msg = str(excinfo.value)
    assert "use_SedFlux" in msg
    assert "Section 2.1" in msg


def test_phosphorus_use_sedflux_false_constructs_normally():
    """Phosphorus(parameters={'use_SedFlux': False}) and
    Phosphorus() with no params should both construct without raising."""
    from clearwater_modules_v3.processes.phosphorus import Phosphorus

    Phosphorus(parameters={"use_SedFlux": False})
    Phosphorus()
