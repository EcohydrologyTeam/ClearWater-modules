"""Check of parameters that are fractions."""

import numpy as np

from clearwater_data.custom_types import ArrayLike


def check_fraction(process: str, name: str, value: ArrayLike) -> None:
    """Raise ``ValueError`` unless every value is from 0 to 1."""
    values = np.asarray(value, dtype=float)
    if not np.all((values >= 0.0) & (values <= 1.0)):
        raise ValueError(f"{process}: {name} must be from 0 to 1; got {value!r}.")
