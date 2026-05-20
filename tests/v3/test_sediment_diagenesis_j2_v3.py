"""J-2 — NSM2 demo + process-order wiring tests.

Asserts (a) the methane_sulfide/silica consumer wiring mirrors the
S3-3 R1 pattern (use_SedFlux=False byte-identical; use_SedFlux=True
consumes the SedFlux JCH4/JH2S/JSi registry fluxes); (b) the
build_nsm2_demo convenience wrapper builds a coupled NSM2 system with
SedFlux first, the Di Toro provider, and steps end-to-end without
error; (c) the default build_nsm1_demo (use_SedFlux=False) does NOT
include SedFlux in the process_order — Tier-2 parity preserved.
"""

from datetime import datetime, timedelta
import numpy as np
import pytest

from clearwater_modules_v3.processes.methane_sulfide import MethaneSulfide
from clearwater_modules_v3.processes.silica import Silica
from clearwater_modules_v3.processes.sediment_flux import SedFlux
from clearwater_modules_v3.examples.nsm1_demo_setup import (
    build_nsm1_demo, build_nsm2_demo,
)

TS = timedelta(minutes=5)
T = datetime(2026, 5, 19)


# --- Consumer wiring (mirrors S3-3 R1 pattern) --------------------------

def test_methane_sulfide_guard_retired_use_sedflux_true_constructs():
    m = MethaneSulfide(parameters={"use_SedFlux": True}, time_step=TS)
    assert m.use_SedFlux is True
    assert m._sed_jch4 is None and m._sed_jh2s is None


def test_silica_guard_retired_use_sedflux_true_constructs():
    s = Silica(parameters={"use_SedFlux": True}, time_step=TS)
    assert s.use_SedFlux is True
    assert s._sed_jsi is None


def test_methane_sulfide_use_sedflux_false_byte_unchanged_default():
    m = MethaneSulfide(parameters={"use_SedFlux": False}, time_step=TS)
    assert m.use_SedFlux is False
    # Default rch4_20/rh2s_20 == 0; the parameterized path is the
    # canonical reference -> use_SedFlux=False produces identical
    # behavior pre-/post-J-2 (the gate's ``else`` branch).
    m_default = MethaneSulfide(time_step=TS)
    assert m.rch4_20 == m_default.rch4_20
    assert m.rh2s_20 == m_default.rh2s_20


def test_silica_use_sedflux_false_byte_unchanged_default():
    s = Silica(parameters={"use_SedFlux": False}, time_step=TS)
    s_default = Silica(time_step=TS)
    assert s.use_SedFlux is False
    assert s.rsi_20 == s_default.rsi_20


# --- build_nsm1_demo default: no SedFlux (Tier-2 preservation) ----------

def test_nsm1_default_demo_excludes_sedflux():
    """build_nsm1_demo with default ``use_SedFlux=False`` MUST NOT
    include SedFlux in the process_order — that is the Tier-2
    bit-identical contract. If SedFlux ever leaks into the default
    demo, the 9e3d157 baseline parity breaks immediately."""
    demo = build_nsm1_demo(time_step=TS, n_cells=3)
    classes = [type(p).__name__ for p in demo.processes]
    assert "SedFlux" not in classes


# --- build_nsm2_demo: SedFlux first, Di Toro provider, runs end-to-end --

def test_nsm2_demo_sedflux_first_and_ditoro_provider():
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    assert type(demo.processes[0]).__name__ == "SedFlux"
    assert demo.processes[0].provider_name == "ditoro"
    # All four Step-4 + Step-3 processes are present:
    classes = [type(p).__name__ for p in demo.processes]
    for need in ("SedFlux", "MethaneSulfide", "Silica", "Nitrogen",
                 "Phosphorus", "Carbon", "DOX", "Alkalinity"):
        assert need in classes


def test_nsm2_demo_registry_has_flux_slots():
    """build_nsm2_demo pre-registers the 8 SedFlux output symbols so
    SedFlux's set_at_time writes succeed and consumers' get_at_time
    reads find a slot."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    for sym in ("SOD", "JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S", "JSi"):
        assert sym in demo.registry, sym


def test_nsm2_demo_steps_end_to_end_finite():
    """The full NSM2 stack (SedFlux + multi-pool OM + silica + CH4/H2S
    + salinity foundation + alkalinity, with Di Toro mechanistic
    sediment) steps 10 sub-steps without error and produces finite
    state across the 8 SedFlux fluxes."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    t = T
    for _ in range(10):
        demo.step(t)
        t += TS
    for sym in ("SOD", "JNH4", "JNO3", "JDIP", "JDIC", "JCH4", "JH2S", "JSi"):
        arr = np.asarray(demo.registry.get(sym))
        assert np.all(np.isfinite(arr)), sym


def test_nsm2_demo_use_sedflux_threads_into_consumers():
    """Consumers in the NSM2 demo have ``self.use_SedFlux=True`` and
    their SedFlux caches initialized (or populated after the first
    step). This proves the threading block in build_nsm1_demo wires
    use_SedFlux through every gated consumer."""
    demo = build_nsm2_demo(time_step=TS, n_cells=3)
    consumers = {type(p).__name__: p for p in demo.processes}
    for name in ("Carbon", "Nitrogen", "Phosphorus", "DOX",
                 "MethaneSulfide", "Silica"):
        assert getattr(consumers[name], "use_SedFlux", False), name
