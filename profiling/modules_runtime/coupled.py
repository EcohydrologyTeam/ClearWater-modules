"""Run a coupled Riverine and Temperature model for timing.

Usage:
    python coupled.py CHUNK_SIZE END_DATETIME [MODULES_CONFIG]

CHUNK_SIZE is a pandas timedelta such as "2h", or "None" for a run without
chunks. END_DATETIME is a date and time after the start in MODULES_CONFIG.
MODULES_CONFIG defaults to the Sumwere Creek example in this repository. The
input files stay as they are: the changed settings go into temporary files,
and the output is written to a temporary folder that is deleted at the end.
"""

import sys
import tempfile
from pathlib import Path

import pandas as pd
import yaml

from clearwater_modules_v3.config import init_from_file

EXAMPLE_CONFIG = (
    Path(__file__).resolve().parents[2]
    / "examples" / "data" / "sumwere_creek_coarse" / "modules.yml"
)


def absolute_paths(node, folder: Path) -> None:
    """Make every ``file_path`` in a config block absolute, in place."""
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "file_path":
                node[key] = str(folder / value)
            else:
                absolute_paths(value, folder)
    elif isinstance(node, list):
        for item in node:
            absolute_paths(item, folder)


def set_run(model: dict, chunk_size: str | None, end_datetime: str, folder: str) -> None:
    """Set the end, chunk size and output folder of a ``model`` block."""
    model["end_datetime"] = end_datetime
    model["simulation_directory"] = folder
    model.pop("chunk_time_step", None)
    model.pop("chunk_size", None)
    if chunk_size is not None:
        model["chunk_size"] = chunk_size


def write_configs(
    modules_config: Path, chunk_size: str | None, end_datetime: str, folder: str
) -> Path:
    """Write changed copies of both config files and return the modules one."""
    source = modules_config.resolve().parent
    modules = yaml.safe_load(modules_config.read_text())
    block = next(p["riverine"] for p in modules["processes"] if "riverine" in p)
    riverine = yaml.safe_load((source / block["configuration_path"]).read_text())

    absolute_paths(modules, source)
    absolute_paths(riverine, source)
    hdf = riverine["model"]["hydrodynamic_input"]
    riverine["model"]["hydrodynamic_input"] = str(source / hdf)
    set_run(modules["model"], chunk_size, end_datetime, folder)
    set_run(riverine["model"], chunk_size, end_datetime, folder)

    riverine_path = Path(folder) / "riverine.yml"
    riverine_path.write_text(yaml.safe_dump(riverine))
    block["configuration_path"] = str(riverine_path)
    modules_path = Path(folder) / "modules.yml"
    modules_path.write_text(yaml.safe_dump(modules))
    return modules_path


def main() -> None:
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    chunk_size = None if sys.argv[1] == "None" else sys.argv[1]
    if chunk_size is not None:
        pd.Timedelta(chunk_size)  # raises ValueError if it is not a timedelta
    config = Path(sys.argv[3]) if len(sys.argv) == 4 else EXAMPLE_CONFIG

    with tempfile.TemporaryDirectory() as folder:
        model = init_from_file(write_configs(config, chunk_size, sys.argv[2], folder))
        model.run()
    print(f"Finished: chunk size {chunk_size}, end {sys.argv[2]}")


if __name__ == "__main__":
    main()
