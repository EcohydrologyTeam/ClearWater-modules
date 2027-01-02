"""Registries that show some variables with other values than they hold.

Each class wraps a registry and passes everything else through to it, so a
process can use one in place of the registry itself.
"""

from __future__ import annotations

from datetime import datetime
from typing import Any

import numpy as np
import xarray as xr


class RenamedVariables:
    """A registry in which some names refer to another variable.

    ``Model`` uses it when the transport model holds ``volume`` in the units
    of its own input file: with ``{"volume": "volume_si"}`` the processes read
    ``volume_si`` when they ask for ``volume``.
    """

    def __init__(self, registry: Any, names: dict[str, str]) -> None:
        self._base = registry
        self._names = dict(names)

    def __getattr__(self, attribute: str) -> Any:
        return getattr(self._base, attribute)

    def __contains__(self, name: str) -> bool:
        return self._names.get(name, name) in self._base

    def get_variable(self, name: str) -> Any:
        return self._base.get_variable(self._names.get(name, name))

    def get(self, name: str) -> Any:
        return self._base.get(self._names.get(name, name))

    def get_at_time(self, name: str, time: datetime, *args, **kwargs) -> Any:
        return self._base.get_at_time(
            self._names.get(name, name), time, *args, **kwargs
        )

    def set_at_time(self, name: str, time: datetime, value: Any) -> None:
        self._base.set_at_time(self._names.get(name, name), time, value)

    def register(self, name: str, *args, **kwargs) -> None:
        self._base.register(self._names.get(name, name), *args, **kwargs)


class WithoutWater:
    """A registry in which the cells outside a wet mask have no water.

    ``depth`` and ``volume`` are 0 there, which is how a process recognizes a
    cell that it must leave as it is.
    """

    _WATER = ("depth", "volume")

    def __init__(self, registry: Any, wet_mask: Any) -> None:
        self._base = registry
        self._wet_mask = wet_mask

    def __getattr__(self, attribute: str) -> Any:
        return getattr(self._base, attribute)

    def __contains__(self, name: str) -> bool:
        return name in self._base

    def get_at_time(self, name: str, time: datetime, *args, **kwargs) -> Any:
        value = self._base.get_at_time(name, time, *args, **kwargs)
        if name not in self._WATER:
            return value
        if isinstance(value, xr.DataArray) or isinstance(self._wet_mask, xr.DataArray):
            return xr.where(self._wet_mask, value, 0.0)
        return np.where(self._wet_mask, value, 0.0)


__all__ = ["RenamedVariables", "WithoutWater"]
