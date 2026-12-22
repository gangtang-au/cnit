"""Check interval budgets for the full CMIP6 runs."""

from unittest.mock import patch

import numpy as np
import pytest
import xarray as xr

from _cmip6_cases import EXPERIMENTS, FORCING_FILE, PARAMETER_FILE, inputs, model_names
from cnit import CNitModel, CNitModelConfig
from cnit.physics import carbon_cycle, nitrogen_cycle
from cnit.utils.maths import solve_linear_pool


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
def test_mass_conservation(name, experiment, forcing):
    config = (
        CNitModelConfig()
        if name == "default"
        else CNitModelConfig.from_parameter_csv(PARAMETER_FILE, model_name=name)
    )
    model = CNitModel.from_config(config)
    # Capture interval means before diagnostics replace them with point values.
    turnover = []

    def record(*args, **kwargs):
        pool, loss = solve_linear_pool(*args, **kwargs)
        turnover.append(loss)
        return pool, loss

    with (
        patch.object(carbon_cycle, "solve_linear_pool", record),
        patch.object(nitrogen_cycle, "solve_linear_pool", record),
    ):
        r = model.run(**inputs(forcing, name, experiment))

    assert len(turnover) == (7 if config.switch_N.m else 3)
    _, litter_decay, soil_respiration = turnover[:3]
    respiration = litter_decay * (1 - config.frc_cLD2S.m) + soil_respiration
    carbon = check_balance(
        r.CplsP + r.CplsL + r.CplsS,
        (r.CflxNPP - r.CflxLPR - r.CflxLUgrs).values,
        respiration,
    )
    print(name, experiment, "GtC/yr", carbon)
    if config.switch_N.m:
        nitrogen = check_balance(
            r.NplsP + r.NplsL + r.NplsS + r.NplsM,
            (r.NflxBNF + r.NflxAD + r.NflxFT - r.NflxLUgrs - r.NflxLUmin).values,
            turnover[-1],
        )
        print(name, experiment, "GtN/yr", nitrogen)
