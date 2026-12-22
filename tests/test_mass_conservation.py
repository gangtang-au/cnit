"""Check interval budgets for the full CMIP6 runs."""

import numpy as np
import pytest
import xarray as xr

from _cmip6_cases import EXPERIMENTS, FORCING_FILE, PARAMETER_FILE, inputs, model_names
from cnit import CNitModel, CNitModelConfig
from cnit.physics import carbon_cycle, nitrogen_cycle


@pytest.fixture(scope="module")
def forcing():
    with xr.open_dataset(FORCING_FILE) as dataset:
        yield dataset.load()


def check_balance(total, external, losses):
    mean = (external[:-1] + external[1:]) / 2
    residual = np.diff(total) / np.diff(total.time.values) - mean + losses
    assert np.isfinite(residual).all()
    np.testing.assert_allclose(residual, 0, atol=1e-10)
    return np.max(np.abs(residual))


@pytest.mark.parametrize("name", ["default", *model_names()])
@pytest.mark.parametrize("experiment", EXPERIMENTS)
def test_mass_conservation(name, experiment, forcing, monkeypatch):
    config = (
        CNitModelConfig()
        if name == "default"
        else CNitModelConfig.from_parameter_csv(PARAMETER_FILE, model_name=name)
    )
    model = CNitModel.from_config(config)
    # The coupled run returns only timestamp diagnostics. Retain its cycle results.
    results = {}

    def capture(run):
        def record(cycle, **kwargs):
            result = run(cycle, **kwargs)
            results[cycle.__class__] = result
            return result

        return record

    for cycle in (carbon_cycle.CarbonCycleModel, nitrogen_cycle.NitrogenCycleModel):
        monkeypatch.setattr(cycle, "run", capture(cycle.run))

    r = model.run(**inputs(forcing, name, experiment))
    turnover = results[carbon_cycle.CarbonCycleModel].c_turnover_interval_mean
    respiration = turnover["CflxLD"] * (1 - config.frc_cLD2S) + turnover["CflxSR"]
    carbon = check_balance(
        r.CplsP + r.CplsL + r.CplsS,
        (r.CflxNPP - r.CflxLPR - r.CflxLUgrs).values,
        respiration.m_as("GtC/yr"),
    )
    print(name, experiment, "GtC/yr", carbon)
    if config.switch_N.m:
        turnover = results[nitrogen_cycle.NitrogenCycleModel].n_turnover_interval_mean
        nitrogen = check_balance(
            r.NplsP + r.NplsL + r.NplsS + r.NplsM,
            (r.NflxBNF + r.NflxAD + r.NflxFT - r.NflxLUgrs - r.NflxLUmin).values,
            turnover["NflxLS"].m_as("GtN/yr"),
        )
        print(name, experiment, "GtN/yr", nitrogen)
