"""Switch validation helpers."""

from typing import Any, Callable, Optional

import numpy as np


def check_binary_switches(
    expected_length: Optional[int] = None,
) -> Callable[[Any, Any, Any], None]:
    """Validate a scalar dimensionless quantity or a fixed-length pool switch sequence."""
    shape = () if expected_length is None else (expected_length,)

    def validate(instance, attribute, value):
        name = attribute.name
        if expected_length is None:
            value = value.to("1").m
        elif not isinstance(value, (list, tuple, np.ndarray)):
            raise TypeError(f"{name} must be a sequence of binary switches.")

        values = np.asarray(value)
        if values.shape != shape or not np.isin(values, (0, 1)).all():
            if expected_length is None:
                raise ValueError(f"{name} must be 0 or 1.")
            raise ValueError(
                f"{name} must contain exactly {expected_length} values of 0 or 1."
            )

    return validate
