"""Check annual carbon transfers between pools."""

from unittest.mock import patch

import numpy as np
import pytest

from cnit.physics.carbon_cycle import (
    CarbonCycleCalculator,
    CarbonCycleModel,
    CarbonTurnoverCalculator,
)
from cnit.utils.maths import solve_linear_pool
from cnit.utils.units import Q


def test_plant_turnover_reaches_litter_and_soil():
    model = CarbonCycleModel(
        CarbonTurnoverCalculator(tau_CplsP=Q(1, "yr")),
        CarbonCycleCalculator(frc_cLP2L=Q(0.7, "1")),
    )
    zero = Q(np.zeros(3), "GtC/yr")
    effects = {
        f"eff_{driver}_c{flux}_s": Q(np.ones(3), "1")
        for driver in ("dT", "N", "LU")
        for flux in ("LP", "LD", "SR")
    }
    # Retain all incoming carbon in the receiving pools.
    effects["eff_dT_cLD_s"] = effects["eff_dT_cSR_s"] = Q(np.zeros(3), "1")
    elapsed = np.array([0, 0.5, 1])
    state = model.run(Q(1850 + elapsed, "yr"), zero, zero, zero, **effects).c_state
    plant = model.CplsP0.to("GtC").m
    released = plant * (1 - np.exp(-elapsed))
    np.testing.assert_allclose(state["CplsP"].m, plant - released)
    np.testing.assert_allclose(state["CplsL"].m, model.CplsL0.m + 0.7 * released)
    np.testing.assert_allclose(state["CplsS"].m, model.CplsS0.m + 0.3 * released)


@pytest.mark.parametrize("switches", [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)])
def test_only_active_carbon_pools_reach_solver(switches):
    model = CarbonCycleModel(
        CarbonTurnoverCalculator(), CarbonCycleCalculator(), switch_Cpls=switches
    )
    zero = Q(np.zeros(3), "GtC/yr")
    effects = {
        f"eff_{driver}_c{flux}_s": Q(np.ones(3), "1")
        for driver in ("dT", "N", "LU")
        for flux in ("LP", "LD", "SR")
    }
    with patch(
        "cnit.physics.carbon_cycle.solve_linear_pool", wraps=solve_linear_pool
    ) as solve:
        result = model.run(Q([1850, 1851, 1852], "yr"), zero, zero, zero, **effects)
    state = result.c_state
    means = result.c_turnover_interval_mean
    assert list(means) == ["CflxLP", "CflxLD", "CflxSR"][: sum(switches)]
    for rate in means.values():
        assert rate.units == Q(1, "GtC/yr").units
        assert rate.shape == (2,) and np.isfinite(rate.m).all()
    assert solve.call_count == sum(switches)
    for active, name in zip(switches, ("CplsP", "CplsL", "CplsS")):
        if not active:
            np.testing.assert_array_equal(state[name].m, getattr(model, name + "0").m)


@pytest.mark.parametrize("switches", [(0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 1)])
def test_carbon_requires_active_upstream_pools(switches):
    with pytest.raises(ValueError, match="active pools must precede"):
        CarbonCycleModel(
            CarbonTurnoverCalculator(), CarbonCycleCalculator(), switch_Cpls=switches
        )
