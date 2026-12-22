"""Switch validation helpers."""

from typing import Any, Callable, Optional

import numpy as np


def check_binary_switches(
    expected_length: Optional[int] = None,
    ordered: bool = False,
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

        if ordered and any(left < right for left, right in zip(value, value[1:])):
            raise ValueError(f"{name}: active pools must precede frozen pools.")

    return validate


def check_blend_method(upper: int) -> Callable[[Any, Any, Any], None]:
    """Validate a dimensionless scalar selecting or blending response functions."""

    def validate(instance, attribute, value):
        method = value.to("1").m
        if np.ndim(method) != 0 or not 0 <= method <= upper:
            raise ValueError(
                f"{attribute.name} must be a scalar between 0 and {upper} inclusive."
            )

    return validate
