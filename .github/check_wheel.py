"""Check that the packages import from an installed wheel, not from ``src/``.

Usage: ``PYTHONPATH=<folder> python check_wheel.py <folder>``, where ``<folder>``
is the ``pip install --target`` folder that holds the wheel contents.
"""

import sys
from importlib.metadata import distribution
from pathlib import Path

import clearwater_modules
import clearwater_modules_v2
import clearwater_modules_v3

folder = Path(sys.argv[1]).resolve()
for package in (clearwater_modules, clearwater_modules_v2, clearwater_modules_v3):
    location = Path(package.__file__).resolve()
    if folder not in location.parents:
        sys.exit(f"{package.__name__} was imported from {location}, not {folder}")

config = Path(clearwater_modules_v3.__file__).parent / "config"
for name in ("nsm1_default.yml", "example_config.yml"):
    if not (config / name).is_file():
        sys.exit(f"{name} is missing from the wheel")

version = distribution("clearwater_modules").version
if version != clearwater_modules_v3.__version__:
    sys.exit(f"wheel is {version}, package is {clearwater_modules_v3.__version__}")
print(f"clearwater_modules {version} imports from the wheel")
