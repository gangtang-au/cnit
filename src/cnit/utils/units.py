from typing import Any, Callable
from openscm_units import unit_registry
import attr
import pint


Q = unit_registry.Quantity


def check_units(
    required_unit: str,
) -> Callable[[Any, attr.Attribute, pint.Quantity], None]:
    """Require the documented Pint unit, accepting aliases but no rescaling."""
    expected = unit_registry.Unit(required_unit)

    def validate(instance, attribute, value):
        if value.units == expected:
            return
        if value.dimensionality != expected.dimensionality:
            raise pint.DimensionalityError(
                value.units, expected, extra_msg=f" for {attribute.name}"
            )
        raise ValueError(
            f"{attribute.name} requires units of {required_unit}, got {value.units}. "
            f"Convert the input with .to('{required_unit}') first."
        )

    return validate
