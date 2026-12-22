"""Check the pool integrator with annual ACCESS inputs held fixed."""

from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp
import xarray as xr

from _cmip6_cases import FORCING_FILE, PARAMETER_FILE, inputs
from cnit import CNitModel, CNitModelConfig
from cnit.physics import carbon_cycle, nitrogen_cycle
from cnit.utils.maths import solve_linear_pool


def continuous_reference(initial, influx, rate, transfers):
    """Integrate all seven pools simultaneously, restarting at forcing knots."""
    states = [initial]
    for year in range(len(influx) - 1):

        def derivative(t, pools):
            source = (1 - t) * influx[year] + t * influx[year + 1]
            loss = pools * ((1 - t) * rate[year] + t * rate[year + 1])
            return source + transfers @ loss - loss

        solution = solve_ivp(
            derivative, (0, 1), states[-1], method="DOP853", rtol=1e-11, atol=1e-13
        )
        assert solution.success
        states.append(solution.y[:, -1])
    return np.array(states)


def test_access_timestep_convergence():
    name = "ACCESS-ESM1-5"
    config = CNitModelConfig.from_parameter_csv(PARAMETER_FILE, model_name=name)
    model = CNitModel.from_config(config)
    # Record annual rates and external inputs after all environmental effects.
    pools = []

    def record(
        time_step,
        initial_pool,
        tau_eff,
        influx_nonturnover,
        outflux_nonturnover,
        influx_turnover=None,
    ):
        assert time_step == 1
        pools.append(
            (initial_pool, influx_nonturnover, outflux_nonturnover, 1 / tau_eff)
        )
        return solve_linear_pool(
            time_step,
            initial_pool,
            tau_eff,
            influx_nonturnover,
            outflux_nonturnover,
            influx_turnover,
        )

    with (
        xr.open_dataset(FORCING_FILE) as forcing,
        patch.object(carbon_cycle, "solve_linear_pool", record),
        patch.object(nitrogen_cycle, "solve_linear_pool", record),
    ):
        result = model.run(**inputs(forcing, name, "hist_ssp585"))
    names = ["CplsP", "CplsL", "CplsS", "NplsP", "NplsL", "NplsS", "NplsM"]
    initial, influx, outflux, rate = map(np.column_stack, zip(*pools))
    initial = initial.ravel()
    # Rows receive turnover from columns, in the pool order above.
    transfers = np.zeros((7, 7))
    transfers[1, 0] = config.frc_cLP2L.m
    transfers[2, 0] = 1 - transfers[1, 0]
    transfers[2, 1] = config.frc_cLD2S.m
    transfers[4, 3] = config.frc_nLP2L.m
    transfers[5, 3] = 1 - transfers[4, 3]
    transfers[5, 4] = config.frc_nLD2S.m
    transfers[6, 4] = 1 - transfers[5, 4]
    transfers[6, 5] = 1
    reference = continuous_reference(initial, influx - outflux, rate, transfers)
    years = np.arange(len(rate))
    annual = result[names].to_array().values.T
    errors = [np.max(np.abs(annual - reference), axis=0)]
    for steps in (2, 12):
        time = np.arange((len(rate) - 1) * steps + 1) / steps
        turnover = np.zeros((len(time) - 1, len(names)))
        annual = []
        for j, start in enumerate(initial):
            state, turnover[:, j] = solve_linear_pool(
                1 / steps,
                start,
                1 / np.interp(time, years, rate[:, j]),
                np.interp(time, years, influx[:, j]),
                np.interp(time, years, outflux[:, j]),
                turnover @ transfers[j],
            )
            annual.append(state[::steps])
        annual = np.column_stack(annual)
        errors.append(np.max(np.abs(annual - reference), axis=0))
    for pool, error in zip(names, np.array(errors).T):
        print(pool, "annual, half-yearly, monthly maximum absolute differences", error)
        assert error[2] < error[1] < error[0], pool
