from unittest.mock import patch

import numpy as np
import pytest
import xarray as xr

from cnit.configs.experiment_config import CarbonNitrogenCycleExperimentConfig
from cnit.configs.model_config import CarbonNitrogenCycleModelConfig
from cnit.physics.carbon_nitrogen_cycle import CarbonNitrogenCycleModel
from cnit.utils.units import Q


def _experiment(name, switch_N):
    time_axis = Q([1850, 1851], "yr")
    return CarbonNitrogenCycleExperimentConfig(
        name=name,
        switch_N=Q(switch_N, "1"),
        time_axis=time_axis,
        dT_s=Q(np.zeros(2), "K"),
        CO2_s=Q(np.full(2, 280.0), "ppm"),
        CemsLUnet_s=Q(np.zeros(2), "GtC/yr"),
        CemsLUgrs_s=Q(np.zeros(2), "GtC/yr"),
        NflxAD_s=Q(np.zeros(2), "GtN/yr"),
        NflxFT_s=Q(np.zeros(2), "GtN/yr"),
        NemsLUnet_s=Q(np.zeros(2), "GtN/yr"),
        NemsLUgrs_s=Q(np.zeros(2), "GtN/yr"),
        NemsLUmin_s=Q(np.zeros(2), "GtN/yr"),
    )


@pytest.mark.parametrize("model_switch, disabled_first", [(0, True), (1, False)])
def test_carbon_only_outputs_and_mixed_experiments(model_switch, disabled_first):
    config = CarbonNitrogenCycleModelConfig(switch_N=Q(model_switch, "1"))
    model = CarbonNitrogenCycleModel.from_config(config)
    off, on = _experiment("disabled", 0), _experiment("enabled", 1)
    disabled = model.run_experiments([off])
    assert model.switch_N == Q(model_switch, "1")
    enabled = model.run_experiments([on])
    assert model.switch_N == Q(model_switch, "1")
    nitrogen = {name for name in enabled.data_vars if name.startswith(("Npls", "Nflx"))}
    assert {"NplsM", "NflxPU", "NflxBNF", "NflxPUdef"} <= nitrogen
    assert "NflxPUavail_netMIN" not in nitrogen
    assert set(disabled.data_vars) == set(enabled.data_vars) - nitrogen
    assert np.isfinite(disabled.CflxNPP).all()
    xr.testing.assert_allclose(disabled.CflxNPP, disabled.CflxNPPpot)

    experiments = [off, on] if disabled_first else [on, off]
    mixed = model.run_experiments(experiments)
    assert model.switch_N == Q(model_switch, "1")
    assert mixed.experiment.values.tolist() == [exp.name for exp in experiments]
    xr.testing.assert_identical(mixed.sel(experiment=["enabled"]), enabled)
    carbon_only = mixed.sel(experiment=["disabled"])
    assert carbon_only[list(nitrogen)].to_array().isnull().all()
    xr.testing.assert_identical(carbon_only.drop_vars(nitrogen), disabled)


def test_frozen_nitrogen_retains_initial_pools():
    model = CarbonNitrogenCycleModel.from_config(CarbonNitrogenCycleModelConfig())
    model.mdl_n_cycle.switch_Npls = Q(np.zeros(4), "1")
    frozen = model.run_experiments([_experiment("frozen", 1)])
    for name in ("NplsP", "NplsL", "NplsS", "NplsM"):
        initial = getattr(model.mdl_n_cycle, name + "0")
        np.testing.assert_allclose(frozen[name], initial.to("GtN").m)


def test_frozen_mineral_pool_retains_initial_stock_with_active_organic_pools():
    config = CarbonNitrogenCycleModelConfig(
        NplsM0=Q(2.75, "GtN"), switch_Npls=(1, 1, 1, 0)
    )
    model = CarbonNitrogenCycleModel.from_config(config)
    result = model.run(**_experiment("frozen_mineral", 1).to_input_dict())
    np.testing.assert_allclose(result.NplsM, 2.75)
    np.testing.assert_allclose(result.NplsPLSM, result.NplsPLS + 2.75)
    assert result.NplsP.values[0] != result.NplsP.values[-1]


@pytest.mark.parametrize("time0", [1849, 1851])
@pytest.mark.parametrize("cycle", ["carbon", "nitrogen"])
def test_solver_requires_matching_initial_time(time0, cycle):
    model = CarbonNitrogenCycleModel.from_config(CarbonNitrogenCycleModelConfig())
    # Offset only the selected solver so the other cannot mask a missing check.
    solver = model.mdl_c_cycle if cycle == "carbon" else model.mdl_n_cycle
    solver.time0 = Q(time0, "yr")
    with pytest.raises(
        ValueError, match=f"time_axis must start at time0: 1850 != {time0}"
    ):
        model.run(**_experiment("mismatch", 1).to_input_dict())


@pytest.mark.parametrize("value", [-1, 0.5, 2, np.nan, [1]])
def test_configs_require_scalar_binary_nitrogen_switch(value):
    switch = Q(value, "1")
    with pytest.raises(ValueError, match="switch_N must be 0 or 1"):
        CarbonNitrogenCycleModelConfig(switch_N=switch)
    with pytest.raises(ValueError, match="switch_N must be 0 or 1"):
        _experiment("invalid", value)


@pytest.mark.parametrize("deficit", [np.nan, [np.nan, np.nan]])
def test_disabled_effects_are_neutral_without_exponentials(deficit):
    model = CarbonNitrogenCycleModel.from_config(CarbonNitrogenCycleModelConfig())
    inputs = Q(deficit, "GtN/yr"), Q(0, "1")
    with patch("cnit.physics.effects.np.exp", side_effect=AssertionError):
        npp = model.calc_eff_CN.calculate_eff_N_NPP(*inputs)
        turnover = model.calc_eff_CN.calculate_eff_N_cLPLDSR(*inputs)
    for effect in (npp, *turnover):
        np.testing.assert_array_equal(effect.to("1").m, np.ones(np.shape(deficit)))


def test_carbon_only_equilibrium_skips_nitrogen_land_use():
    model = CarbonNitrogenCycleModel.from_config(
        CarbonNitrogenCycleModelConfig(switch_N=Q(0, "1"))
    )
    inputs = _experiment("off", 0).to_input_dict()
    inputs.pop("time_axis")
    with patch.object(
        type(model.calc_lu), "calculate_NflxLU_series", side_effect=AssertionError
    ):
        equilibrium = model.calculate_mdl_eqm0(time_step=Q(1, "yr"), **inputs)
    assert np.isfinite(equilibrium["tau_CplsP_inverse"].m)
    assert "tau_NplsP_inverse" not in equilibrium


@pytest.mark.parametrize("enabled", [0, 1])
def test_prescribed_uptake_drivers(enabled):
    config = CarbonNitrogenCycleModelConfig(switch_N=Q(enabled, "1"))
    model = CarbonNitrogenCycleModel.from_config(config)
    inputs = dict(
        dT=Q([0.0, 1.2], "K"),
        CO2=Q([280, 410], "ppm"),
        CflxLUrgr=Q([0, 0.2], "GtC/yr"),
        cumsum_CflxLUrgr=Q([0, 1], "GtC"),
        cumsum_CflxLUdfst=Q([0, 2], "GtC"),
        cumsum_CflxLUafst=Q([0, 1], "GtC"),
        cumsum_CflxLUafst_decay=Q([0, 0.5], "GtC"),
        NflxAD=Q([0.01, 0.05], "GtN/yr"),
        NflxFT=Q([0, 0.1], "GtN/yr"),
    )
    drivers = model.calculate_CflxNPPLPR_NflxPUdef(**inputs)
    fluxes = model.calculate_NflxPUBNF(
        inputs["dT"], drivers["CflxNPP"], drivers["NflxPUdef"]
    )
    assert set(fluxes) == {"NflxPU", "NflxBNF"}
    assert drivers.keys().isdisjoint(fluxes)
    combined = model.calculate_CflxNPPLPR_NflxPUBNF(**inputs)
    assert combined.keys() == drivers.keys() | fluxes.keys()
    for name, value in (drivers | fluxes).items():
        np.testing.assert_array_equal(value.m, combined[name].to(value.units).m)
        if name.startswith("Nflx"):
            assert np.isfinite(value.m).all() == bool(enabled)
