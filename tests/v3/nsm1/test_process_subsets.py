"""Processes run without their siblings, whose terms are then zero."""
from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import pytest

from clearwater_data.variables import DataArrayVariable, VariableRegistry
from clearwater_modules_v3.examples import (
    InMemoryRegistry, default_initial_conditions,
)
from clearwater_modules_v3.examples.nsm1_demo_setup import _DemoModel
from clearwater_modules_v3.model import Model
from clearwater_modules_v3.processes import (
    CBOD, DOX, N2, POM, Alkalinity, BenthicAlgae, Carbon, FloatingAlgae,
    Nitrogen, Pathogen, Phosphorus,
)

START = datetime(2026, 1, 1)


def _run(*classes):
    registry = InMemoryRegistry()
    for name, value in default_initial_conditions(n_cells=2).items():
        registry.register(name, value)
    model = _DemoModel([cls() for cls in classes])
    for process in model._processes:
        process.init_process(model, registry)
    for process in model._processes:
        process.run(START, registry)
    return model, registry


@pytest.mark.parametrize(
    "classes",
    [
        (DOX,), (CBOD, DOX), (Nitrogen, CBOD, DOX), (Phosphorus,),
        (FloatingAlgae, Phosphorus), (FloatingAlgae,), (BenthicAlgae,),
        (Nitrogen,), (POM,), (Carbon,), (N2,), (Pathogen,), (Alkalinity,),
    ],
    ids=lambda classes: "+".join(c.__name__ for c in classes),
)
def test_subset_runs_and_stays_finite(classes):
    model, registry = _run(*classes)
    for process in model._processes:
        for name in process.output_variables:
            assert np.isfinite(registry.get(name).values).all()


def test_dox_alone_has_only_air_and_bed_terms():
    model, _ = _run(DOX)
    dox = model.get_process("DOX")
    np.testing.assert_allclose(
        dox.dox_rate, dox.atm_reaeration_rate - dox.dox_sod_rate, rtol=1e-12
    )


def test_cbod_and_dox_without_other_processes():
    model, _ = _run(CBOD, DOX)
    dox = model.get_process("DOX")
    cbod = model.get_process("CBOD")
    np.testing.assert_allclose(
        dox.dox_rate,
        dox.atm_reaeration_rate - dox.dox_sod_rate - cbod.cbod_oxidation_rate,
        rtol=1e-12,
    )


def _init_model(*classes):
    step = timedelta(minutes=5)
    registry = VariableRegistry()
    for name, value in default_initial_conditions(n_cells=2).items():
        registry.register(name, DataArrayVariable(
            value, time_dimension=None, space_dimension="cell"))
    Model(
        processes=[cls(time_step=step) for cls in classes],
        variable_registry=registry, variable_data_sources={},
        start_time=START, end_time=START + step, time_step=step,
        output_variables=[],
    ).init_model()


@pytest.mark.parametrize(
    "reader, source",
    [
        (Nitrogen, FloatingAlgae), (Nitrogen, BenthicAlgae),
        (Alkalinity, FloatingAlgae), (Alkalinity, BenthicAlgae),
        (Alkalinity, Nitrogen),
        (POM, FloatingAlgae), (POM, BenthicAlgae), (N2, Nitrogen),
        (Carbon, FloatingAlgae), (Carbon, BenthicAlgae), (Carbon, POM),
        (Carbon, CBOD),
    ],
    ids=lambda cls: cls.__name__,
)
def test_process_must_follow_the_ones_it_reads(reader, source):
    """The source may be absent, but a later source would supply the rates of
    the previous step."""
    _init_model(reader)
    _init_model(source, reader)
    with pytest.raises(ValueError, match="must be listed before it"):
        _init_model(reader, source)
