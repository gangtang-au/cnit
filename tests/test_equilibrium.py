import numpy as np
import pytest

from cnit.configs.model_config import CarbonNitrogenCycleModelConfig
from cnit.physics.carbon_nitrogen_cycle import CarbonNitrogenCycleModel
from cnit.utils.units import Q


@pytest.fixture
def equilibrium_forcing():
    config = CarbonNitrogenCycleModelConfig()
    return {
        "dT_s": Q([0.0], "K"),
        "CO2_s": Q([config.CO2ref.to("ppm").m], "ppm"),
        "CemsLUnet_s": Q([0.0], "GtC/yr"),
        "CemsLUgrs_s": Q([0.0], "GtC/yr"),
        "NflxAD_s": Q([0.2], "GtN/yr"),
        "NflxFT_s": Q([0.1], "GtN/yr"),
        "NemsLUnet_s": Q([0.0], "GtN/yr"),
        "NemsLUgrs_s": Q([0.0], "GtN/yr"),
        "NemsLUmin_s": Q([0.0], "GtN/yr"),
    }


@pytest.mark.parametrize("step", [0.25, 1.0, 5.0])
def test_equilibrium_matches_initial_plant_balance(equilibrium_forcing, step):
    config = CarbonNitrogenCycleModelConfig(method_cLU=Q(0, "1"))
    model = CarbonNitrogenCycleModel.from_config(config)
    equilibrium_forcing["CemsLUnet_s"] = Q([2.0], "GtC/yr")
    time_axis = config.time0 + Q(np.arange(3) * step, "yr")
    equilibrium = model.calculate_mdl_eqm0(
        time_step=Q(step, "yr").to("day"), **equilibrium_forcing
    )
    forcing = {name: value * np.ones(3) for name, value in equilibrium_forcing.items()}
    initial = model.run(time_axis=time_axis, **forcing).isel(time=0)
    expected = initial.CflxNPP2P - initial.CflxLPR - initial.CflxLUgrs2P
    np.testing.assert_allclose(
        equilibrium["CflxLP_inverse"].to("GtC/yr").m, expected.item()
    )


def test_equilibrium_initialization_keeps_carbon_and_nitrogen_pools_stable(
    equilibrium_forcing,
):
    config = CarbonNitrogenCycleModelConfig()
    model = CarbonNitrogenCycleModel.from_config(config)
    equilibrium = model.calculate_mdl_eqm0(time_step=Q(1, "yr"), **equilibrium_forcing)

    for pool in ("P", "L", "S"):
        tau = equilibrium[f"tau_Cpls{pool}_inverse"]
        assert np.isfinite(tau.m) and tau.m > 0
        setattr(
            model.mdl_c_cycle.calc_c_turnover,
            f"tau_Cpls{pool}",
            tau,
        )
    for pool in ("P", "L", "S", "M"):
        tau = equilibrium[f"tau_Npls{pool}_inverse"]
        assert np.isfinite(tau.m) and tau.m > 0
        setattr(
            model.mdl_n_cycle.calc_n_turnover,
            f"tau_Npls{pool}",
            tau,
        )

    # Small residuals in balanced fluxes can cause drift over long integrations.
    years = np.arange(1850, 2851)
    result = model.run(
        time_axis=Q(years, "yr"),
        dT_s=Q(np.zeros(years.size), "K"),
        CO2_s=Q(np.full(years.size, config.CO2ref.to("ppm").m), "ppm"),
        CemsLUnet_s=Q(np.zeros(years.size), "GtC/yr"),
        CemsLUgrs_s=Q(np.zeros(years.size), "GtC/yr"),
        NflxAD_s=Q(np.full(years.size, 0.2), "GtN/yr"),
        NflxFT_s=Q(np.full(years.size, 0.1), "GtN/yr"),
        NemsLUnet_s=Q(np.zeros(years.size), "GtN/yr"),
        NemsLUgrs_s=Q(np.zeros(years.size), "GtN/yr"),
        NemsLUmin_s=Q(np.zeros(years.size), "GtN/yr"),
    )

    for pool in ("CplsP", "CplsL", "CplsS", "NplsP", "NplsL", "NplsS", "NplsM"):
        values = result[pool].values
        np.testing.assert_allclose(values, values[0], rtol=1e-5, atol=1e-7)


@pytest.mark.parametrize("effect", [0.0, np.nan])
def test_inverse_litter_turnover_preserves_zero_and_nan(effect):
    model = CarbonNitrogenCycleModel.from_config(CarbonNitrogenCycleModelConfig())
    one = Q(1, "1")
    litter_effect = Q(effect, "1")
    carbon = model.inverse_carbon_turnover(
        CflxNPP=Q(50, "GtC/yr"),
        CflxLPR=Q(0, "GtC/yr"),
        CflxLUgrs=Q(0, "GtC/yr"),
        eff_dT_cLP=one,
        eff_dT_cLD=litter_effect,
        eff_dT_cSR=one,
        eff_N_cLP=one,
        eff_N_cLD=one,
        eff_N_cSR=one,
        eff_LU_cLP=one,
        eff_LU_cLD=one,
        eff_LU_cSR=one,
    )
    nitrogen = model.inverse_nitrogen_turnover(
        NflxPU=Q(1, "GtN/yr"),
        NflxBNF=Q(0.1, "GtN/yr"),
        NflxAD=Q(0.2, "GtN/yr"),
        NflxFT=Q(0, "GtN/yr"),
        NflxLUgrs=Q(0, "GtN/yr"),
        NflxLUmin=Q(0, "GtN/yr"),
        eff_dT_nLP=one,
        eff_dT_nLD=litter_effect,
        eff_dT_nSR=one,
        eff_dT_nLSgas=one,
        eff_N_nLP=one,
        eff_N_nLD=one,
        eff_N_nSR=one,
        eff_LU_nLP=one,
        eff_LU_nLD=one,
        eff_LU_nSR=one,
    )
    np.testing.assert_equal(carbon["tau_CplsL_inverse"].to("yr").m, effect)
    np.testing.assert_equal(nitrogen["tau_NplsL_inverse"].to("yr").m, effect)
