import numpy as np
import pytest

from cnit.configs.model_config import CarbonNitrogenCycleModelConfig
from cnit.physics.carbon_nitrogen_cycle import CarbonNitrogenCycleModel
from cnit.utils.units import Q


@pytest.mark.parametrize("step_years", [0.5, 1.0, 2.0])
def test_net_fluxes_are_annualised(step_years):
    model = CarbonNitrogenCycleModel.from_config(CarbonNitrogenCycleModelConfig())
    zero_c = Q(np.zeros(3), "GtC/yr")
    zero_n = Q(np.zeros(3), "GtN/yr")
    result = model.run(
        time_axis=Q(1850 + np.arange(3) * step_years, "yr"),
        dT_s=Q(np.zeros(3), "K"),
        CO2_s=Q([280, 290, 300], "ppm"),
        CemsLUnet_s=zero_c,
        CemsLUgrs_s=zero_c,
        NflxAD_s=zero_n,
        NflxFT_s=zero_n,
        NemsLUnet_s=zero_n,
        NemsLUgrs_s=zero_n,
        NemsLUmin_s=zero_n,
    )
    for stock, flux in (("CplsPLS", "CflxNetPLS"), ("NplsPLSM", "NflxNetPLSM")):
        first, last = np.diff(result[stock].values) / step_years
        np.testing.assert_allclose(
            result[flux].values, [first, (first + last) / 2, last]
        )
