"""Check mass conservation and unit conversion."""

import numpy as np
import pint
import pytest

from cnit.physics.carbon_cycle import (
    CarbonCycleCalculator,
    CarbonTurnoverCalculator,
)
from cnit.physics.nitrogen_cycle import (
    NitrogenCycleCalculator,
    NitrogenTurnoverCalculator,
)
from cnit.utils.units import Q


@pytest.mark.parametrize("land_use", [-1.2, 0.0, 1.2])
def test_carbon_balance(land_use):
    fractions = dict(
        frc_NPP2P=0.6,
        frc_NPP2L=0.15,
        frc_cLP2L=0.7,
        frc_cLD2S=0.4,
        frc_cLUgrs2P=0.5,
        frc_cLUgrs2L=0.2,
    )
    calc = CarbonCycleCalculator()
    npp, lpr, lp, ld, sr = 55.0, 2.1, 30.0, 20.0, 16.0
    fluxes = (npp, lpr, lp, ld, sr, land_use)
    actual = calc.calculate_dCpls_dt_numeric(*fluxes, **fractions)
    # Internal transfers cancel when the three stocks are summed.
    respiration = ld * (1 - fractions["frc_cLD2S"]) + sr
    np.testing.assert_allclose(
        actual.sum(), npp - lpr - respiration - land_use, atol=1e-13
    )


@pytest.mark.parametrize("land_use", [-0.02, 0.0, 0.02])
def test_nitrogen_balance(land_use):
    fractions = dict(
        frc_PU2P=0.65,
        frc_PU2L=0.2,
        frc_BNF2P=0.5,
        frc_BNF2L=0.1,
        frc_nLP2L=0.8,
        frc_nLD2S=0.35,
        frc_nLUgrs2P=0.7,
        frc_nLUgrs2L=0.15,
    )
    calc = NitrogenCycleCalculator()
    pu, bnf, lp, ld, sr = 1.1, 0.15, 0.6, 0.45, 0.7
    fluxes = (pu, bnf, lp, ld, sr, land_use)
    organic = calc.calculate_dNplsPLS_dt_numeric(*fluxes, **fractions)
    turnover = NitrogenTurnoverCalculator(
        tau_NplsM=Q(0.25, "yr"), frc_nLSgas=Q(0.3, "1")
    )
    loss = turnover.calculate_nLS(Q(0.08, "GtN"), Q(1.2, "1"))["NflxLS"]
    ls = loss.to("GtN/yr").m
    np.testing.assert_allclose(ls, 0.08 / 0.25 * (0.3 * 1.2 + 0.7), rtol=1e-13)

    ad, ft, lu_min = 0.09, 0.04, 0.01
    net_min = ld * (1 - fractions["frc_nLD2S"]) + sr
    mineral_fluxes = (pu, net_min, ls, ad, ft, lu_min)
    (mineral,) = calc.calculate_dNplsM_dt(*(Q(x, "GtN/yr") for x in mineral_fluxes))
    # Uptake and mineralisation are internal to the four-pool system.
    np.testing.assert_allclose(
        organic.sum() + mineral.to("GtN/yr").m,
        bnf + ad + ft - ls - land_use - lu_min,
        atol=1e-13,
    )


@pytest.mark.parametrize("element", ["C", "N"])
def test_turnover_arrays_use_current_times_in_years(element):
    calc = (
        CarbonTurnoverCalculator() if element == "C" else NitrogenTurnoverCalculator()
    )
    calculate = calc.calculate if element == "C" else calc.calculate_nLPLDSR
    stock = np.array([5.0, 10.0])
    for days in (365.25, 730.5):
        setattr(calc, f"tau_{element}plsP", Q(days, "day"))
        stocks = Q(stock, f"Gt{element}").to(f"Mt{element}")
        values = calculate(stocks, stocks, stocks, *([Q(100, "percent")] * 9))
        flux = values[f"{element}flxLP"]
        np.testing.assert_allclose(
            flux.to(f"Gt{element}/yr").m, stock / Q(days, "day").to("yr").m
        )


@pytest.mark.parametrize("element", ["C", "N"])
def test_pool_balance_converts_arrays_and_restores_units(element):
    if element == "C":
        calculate = CarbonCycleCalculator(frc_cLD2S=Q(50, "percent")).calculate_dCpls_dt
        sign = -1
    else:
        calculate = NitrogenCycleCalculator(
            frc_nLD2S=Q(50, "percent")
        ).calculate_dNplsPLS_dt
        sign = 1
    fluxes = np.arange(12.0, dtype=float).reshape(6, 2)
    unit = f"Gt{element}/yr"
    rates = calculate(*(Q(x, unit).to(f"Mt{element}/day") for x in fluxes))
    assert len(rates) == 3
    assert all(rate.units == Q(1, unit).units for rate in rates)
    # LPR removes carbon, while BNF adds nitrogen. Half of LD goes to soil.
    uptake, second_flux, _, ld, sr, land_use = fluxes
    expected = uptake + sign * second_flux - 0.5 * ld - sr - land_use
    np.testing.assert_allclose(sum(rate.m for rate in rates), expected)


@pytest.mark.parametrize(
    "factory, name",
    [(CarbonCycleCalculator, "frc_NPP2P"), (NitrogenCycleCalculator, "frc_PU2P")],
)
def test_fraction_units_are_preserved_and_converted_for_calculation(factory, name):
    calc = factory(**{name: Q(50, "percent")})
    assert getattr(calc, name).units == Q(1, "percent").units
    setattr(calc, name, Q(25, "percent"))
    assert getattr(calc, name).m == 25
    if name == "frc_NPP2P":
        rates = calc.calculate_dCpls_dt(*(Q(x, "GtC/yr") for x in (4, 0, 0, 0, 0, 0)))
        assert rates[0] == Q(1, "GtC/yr")
    else:
        rates = calc.calculate_dNplsPLS_dt(
            *(Q(x, "GtN/yr") for x in (4, 0, 0, 0, 0, 0))
        )
        assert rates[0] == Q(1, "GtN/yr")
    with pytest.raises(pint.DimensionalityError):
        setattr(calc, name, Q(1, "yr"))
