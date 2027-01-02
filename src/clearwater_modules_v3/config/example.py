"""Write out the example configuration file.

From Python::

    from clearwater_modules_v3.config import export_example
    export_example("optional_path/to/directory/or/file.yml")

From the command line::

    python -m clearwater_modules_v3.config.example "optional_path/to/directory/or/file.yml"
"""

import shutil
import sys
from pathlib import Path

_EXAMPLE = Path(__file__).parent / "example_config.yml"


def export_example(path: str | Path | None = None) -> Path:
    """Copy the example configuration to ``path`` and return where it is.

    Args:
        path: A ``.yml`` or ``.yaml`` file, or an existing directory in which
            to write ``example_config.yml``. Default is the current
            directory.

    Raises:
        ValueError: If ``path`` is neither.
    """
    target = Path.cwd() if path is None else Path(path)
    if target.is_dir():
        target = target / "example_config.yml"
    elif target.suffix not in (".yml", ".yaml"):
        raise ValueError(
            f"Expected a .yml or .yaml file or an existing directory; got "
            f"{str(target)!r}."
        )
    shutil.copy(_EXAMPLE, target)
    return target


if __name__ == "__main__":
    print(export_example(*sys.argv[1:2]))
