"""Use the source tree of this repository for the v3 tests.

An installed copy of ``clearwater_modules_v3`` can come from another checkout,
so ``src/`` is put first on ``sys.path``.
"""

from __future__ import annotations

import sys
from pathlib import Path

_SRC = Path(__file__).resolve().parents[2] / "src"

if _SRC.is_dir() and str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))
