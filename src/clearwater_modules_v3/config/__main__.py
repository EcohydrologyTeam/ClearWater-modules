"""``python -m clearwater_modules_v3.config [path]`` writes the example file."""

import sys

from clearwater_modules_v3.config.example import export_example

if __name__ == "__main__":
    print(export_example(*sys.argv[1:2]))
