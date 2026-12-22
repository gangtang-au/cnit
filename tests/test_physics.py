"""Check mass conservation and unit conversion."""

from unittest.mock import patch

import numpy as np
import pint
import pytest

from cnit.physics.carbon_cycle import (
    CarbonCycleCalculator,
    CarbonCycleModel,
    CarbonTurnoverCalculator,
)
from cnit.physics.nitrogen_cycle import (
    NitrogenCycleCalculator,
    NitrogenCycleModel,
    NitrogenTurnoverCalculator,
)
from cnit.utils.maths import calculate_allocation, solve_linear_pool
from cnit.utils.units import Q


def effects(element):
    return {
        f"eff_{driver}_{element.lower()}{flux}_s": Q(np.ones(3), "1")
        for driver in ("dT", "N", "LU")
        for flux in ("LP", "LD", "SR")
    }


@pytest.mark.parametrize("land_use", [-1.2, 0.0, 1.2])
def test_carbon_balance(land_use):
    # Route all litter to soil and suppress soil respiration.
    model = CarbonCycleModel(
        CarbonTurnoverCalculator(), CarbonCycleCalculator(frc_cLD2S=Q(1, "1"))
    )
    modifiers = effects("C")
    modifiers["eff_dT_cSR_s"] = Q(np.zeros(3), "1")
    npp = Q([55.0, 50.0, 60.0], "GtC/yr")
    result = model.run(
        Q([1850, 1850.5, 1851], "yr"),
        npp,
        Q(np.full(3, 2.1), "GtC/yr"),
        Q(np.full(3, land_use), "GtC/yr"),
        **modifiers,
    )
    total = sum(pool.to("GtC").m for pool in result.c_state.values())
    np.testing.assert_allclose(
        np.diff(total) / 0.5,
        np.array([52.5, 55]) - 2.1 - land_use,
        atol=1e-12,
        rtol=1e-12,
    )


def nitrogen_run(model, land_use=0.0):
    # Disable mineral losses to isolate the external nitrogen budget.
    def flux(values):
        return Q(np.broadcast_to(values, (3,)), "GtN/yr")

    return model.run(
        Q([1850, 1850.5, 1851], "yr"),
        NflxPU_s=flux([1.1, 1.3, 1.2]),
        NflxBNF_s=flux([0.15, 0.25, 0.35]),
        NflxAD_s=flux(0.09),
        NflxFT_s=flux(0.04),
        NflxLUgrs_s=flux(land_use),
        NflxLUmin_s=flux(0.01),
        eff_dT_nLSgas_s=Q(np.zeros(3), "1"),
        **effects("N"),
    )


@pytest.mark.parametrize("land_use", [-0.02, 0.0, 0.02])
def test_nitrogen_balance(land_use):
    turnover = NitrogenTurnoverCalculator(frc_nLSgas=Q(1, "1"), tau_NplsL=Q(0.1, "yr"))
    model = NitrogenCycleModel(turnover, NitrogenCycleCalculator())
    result = nitrogen_run(model, land_use)
    total = sum(pool.to("GtN").m for pool in result.n_state.values())
    # Plant uptake and mineralisation must cancel across the four pools.
    np.testing.assert_allclose(
        np.diff(total) / 0.5,
        np.array([0.2, 0.3]) + 0.09 + 0.04 - land_use - 0.01,
        atol=1e-12,
        rtol=1e-12,
    )


def test_mineral_loss():
    turnover = NitrogenTurnoverCalculator(
        tau_NplsM=Q(0.25, "yr"), frc_nLSgas=Q(0.3, "1")
    )
    loss = turnover.calculate_nLS(Q(0.08, "GtN"), Q(1.2, "1"))["NflxLS"]
    np.testing.assert_allclose(
        loss.to("GtN/yr").m, 0.08 / 0.25 * (0.3 * 1.2 + 0.7), rtol=1e-13
    )


@pytest.mark.parametrize("count", range(5))
def test_only_active_nitrogen_pools_reach_solver(count):
    switches = (1,) * count + (0,) * (4 - count)
    model = NitrogenCycleModel(
        NitrogenTurnoverCalculator(), NitrogenCycleCalculator(), switch_Npls=switches
    )
    with patch(
        "cnit.physics.nitrogen_cycle.solve_linear_pool", wraps=solve_linear_pool
    ) as solve:
        result = nitrogen_run(model)
    state = result.n_state
    means = result.n_turnover_interval_mean
    assert list(means) == ["NflxLP", "NflxLD", "NflxSR", "NflxLS"][:count]
    for rate in means.values():
        assert rate.units == Q(1, "GtN/yr").units
        assert rate.shape == (2,) and np.isfinite(rate.m).all()
    assert solve.call_count == count
    for key in ("NplsP", "NplsL", "NplsS", "NplsM")[count:]:
        np.testing.assert_array_equal(state[key].m, getattr(model, key + "0").m)


@pytest.mark.parametrize("switches", [(0, 1, 0, 0), (1, 0, 1, 0), (1, 1, 0, 1)])
def test_nitrogen_requires_active_upstream_pools(switches):
    with pytest.raises(ValueError, match="active pools must precede"):
        NitrogenCycleModel(
            NitrogenTurnoverCalculator(),
            NitrogenCycleCalculator(),
            switch_Npls=switches,
        )


@pytest.mark.parametrize("element", ["C", "N"])
def test_turnover_arrays_use_current_times_in_years(element):
    calc = (
        CarbonTurnoverCalculator() if element == "C" else NitrogenTurnoverCalculator()
    )
    calculate = calc.calculate if element == "C" else calc.calculate_nLPLDSR
    stock = np.array([5.0, 10.0])
    with pytest.raises(ValueError, match="requires units of yr"):
        setattr(calc, f"tau_{element}plsP", Q(365.25, "day"))

    for years in (1, 2):
        setattr(calc, f"tau_{element}plsP", Q(years, "yr"))
        stocks = Q(stock, f"Gt{element}")
        values = calculate(stocks, stocks, stocks, *([Q(1, "1")] * 9))
        assert all(
            value.units == Q(1, f"Gt{element}/yr").units for value in values.values()
        )
        np.testing.assert_allclose(values[f"{element}flxLP"].m, stock / years)


@pytest.mark.parametrize(
    "factory, name",
    [(CarbonCycleCalculator, "frc_NPP2P"), (NitrogenCycleCalculator, "frc_PU2P")],
)
def test_fraction_requires_unscaled_dimensionless_units(factory, name):
    with pytest.raises(ValueError, match=name):
        factory(**{name: Q(50, "percent")})
    calc = factory(**{name: Q(0.5, "1")})
    with pytest.raises(ValueError, match=name):
        setattr(calc, name, Q(25, "percent"))
    setattr(calc, name, Q(25, "percent").to("1"))
    plant, _, _ = calculate_allocation(Q(4, "GtC/yr"), getattr(calc, name), Q(0, "1"))
    assert plant == Q(1, "GtC/yr")
    with pytest.raises(pint.DimensionalityError):
        setattr(calc, name, Q(1, "yr"))
