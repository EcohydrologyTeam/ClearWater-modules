"""Save the trajectory of the coupled NSM1 demo as a baseline.

Runs the 5-cell v3 NSM1 demo for 4,320 substeps and writes every state
variable at every substep and cell to
``baseline_coupled_trajectory_<label>.nc`` next to this script. An existing
file with the same label is overwritten. ``test_coupled_demo_parity.py`` and
``check_baseline_parity.py`` compare the demo with the baseline.

Usage:
    pixi run --environment dev python tests/v3/nsm1/baseline/capture_baseline_trajectory.py <label>
"""

from __future__ import annotations

import sys
from datetime import datetime, timedelta
from pathlib import Path

# Import clearwater_modules_v3 from this repository and not from another
# installed copy. This file is in tests/v3/nsm1/baseline.
_REPO_ROOT = Path(__file__).resolve().parents[4]
_SRC = _REPO_ROOT / "src"
if _SRC.is_dir() and str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

import numpy as np
import xarray as xr

# 4,320 substeps of 5 min are 15 days of model time.
N_SUBSTEPS = 4320

# The demo is deterministic. The seed is stored in the file so that the
# parity check starts from the same random state.
RNG_SEED = 20260513


def main(label: str) -> Path:
    from clearwater_modules_v3.examples import build_nsm1_demo

    np.random.seed(RNG_SEED)
    demo = build_nsm1_demo()
    start = datetime(2026, 1, 1, 0, 0, 0)

    # Step-by-step capture so we get every substep into the trajectory,
    # not just every snapshot_every. The deep-copy snapshot path costs
    # O(n_vars * n_cells) per substep but is acceptable at 5 cells.
    state_names = sorted(demo.registry.keys())
    n_cells = demo.registry.get(state_names[0]).sizes["cell"]

    traj = {name: np.empty((N_SUBSTEPS + 1, n_cells), dtype=np.float64) for name in state_names}
    for name in state_names:
        traj[name][0] = demo.registry.get(name).values

    t = start
    for i in range(N_SUBSTEPS):
        demo.step(t)
        t += demo.time_step
        for name in state_names:
            traj[name][i + 1] = demo.registry.get(name).values

    # Substep coordinate: 0 .. N_SUBSTEPS (inclusive of IC at index 0)
    substep_index = np.arange(N_SUBSTEPS + 1, dtype=np.int64)

    ds = xr.Dataset(
        data_vars={
            name: (("substep", "cell"), traj[name]) for name in state_names
        },
        coords={
            "substep": substep_index,
            "cell": np.arange(n_cells, dtype=np.int64),
        },
        attrs={
            "label": label,
            "rng_seed": RNG_SEED,
            "n_substeps": N_SUBSTEPS,
            "n_cells": n_cells,
            "time_step_seconds": int(demo.time_step.total_seconds()),
            "start_time_iso": start.isoformat(),
            "scope": "v3 NSM1 coupled demo",
            "purpose": "Reference for the bit-identical parity check",
        },
    )

    out_path = Path(__file__).parent / f"baseline_coupled_trajectory_{label}.nc"
    # Use NETCDF4 with no compression so the values are preserved exactly
    # across reads. Compression with shuffle/zlib is not byte-stable
    # across libnetcdf versions.
    ds.to_netcdf(out_path, format="NETCDF4", engine="netcdf4")
    return out_path


if __name__ == "__main__":
    label = sys.argv[1] if len(sys.argv) > 1 else "unknown"
    out = main(label)
    print(f"Wrote {out}")
