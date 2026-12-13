import numpy as np
import pytest

from cnit.physics.effects import EffectCO2Calculator
from cnit.utils.units import Q


@pytest.mark.parametrize("method", [0, 2])
def test_unused_rectangular_response_is_skipped(method):
    calc = EffectCO2Calculator(method_CO2_NPP=Q(method, "1"), sns_CO2_log=Q(0, "1"))
    with np.errstate(all="raise"):
        assert calc.calculate_eff_CO2_NPP(calc.CO2ref) == 1


@pytest.mark.parametrize("method", [0.25, 1.75])
def test_co2_blends_use_original_weights(method):
    def response(selection):
        calc = EffectCO2Calculator(method_CO2_NPP=Q(selection, "1"))
        return calc.calculate_eff_CO2_NPP(Q([280, 560], "ppm")).to("1").m

    lower = int(method)
    weight = method - lower
    expected = (1 - weight) * response(lower) + weight * response(lower + 1)
    np.testing.assert_allclose(response(method), expected)
