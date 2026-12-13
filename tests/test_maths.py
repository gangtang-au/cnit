import numpy as np
import pytest

from cnit.utils.maths import PackedLinearInterpolator


@pytest.mark.parametrize("size", [0, 1])
def test_interpolation_requires_two_time_points(size):
    with pytest.raises(ValueError, match="at least two"):
        PackedLinearInterpolator(np.arange(size), np.ones(size))
