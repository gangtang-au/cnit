import numpy as np

from cnit.utils.maths import calculate_allocation, solve_linear_pool
from cnit.utils.units import Q


def test_linear_pool_ramp():
    # X' = t - X with X(0) = 0.
    t = np.array([0.0, 0.5, 1.0])
    result, _ = solve_linear_pool(0.5, 0, np.ones_like(t), 2 * t, t)
    np.testing.assert_allclose(result, t - 1 + np.exp(-t))


def test_linear_pool_single_step_and_broadcasting():
    tau = np.array([[np.inf, 1, 1e12], [np.inf, 2, 1e12], [np.inf, 3, 1e12]])
    influx = np.array([1, 3, 2])[:, None]
    result, turnover = solve_linear_pool(1, 2, tau, influx, 0)
    np.testing.assert_allclose(result[:, 0], [2, 4, 6.5])
    np.testing.assert_allclose(result[:, 2], result[:, 0], rtol=1e-11)
    for i in range(2):
        interval = slice(i, i + 2)
        step, step_turnover = solve_linear_pool(
            1, result[i], tau[interval], influx[interval], 0
        )
        np.testing.assert_array_equal(step, result[interval])
        np.testing.assert_array_equal(step_turnover[0], turnover[i])


def test_linear_pool_gridded_influx_with_shared_turnover():
    influx = np.arange(18.0).reshape(3, 2, 3)
    tau = np.array([1.0, 2.0, 3.0])
    result, _ = solve_linear_pool(0.5, 2, tau[:, None, None], influx, 0)
    for row, col in np.ndindex(influx.shape[1:]):
        expected, _ = solve_linear_pool(0.5, 2, tau, influx[:, row, col], 0)
        np.testing.assert_array_equal(result[:, row, col], expected)


def test_linear_pool_turnover_conserves_mass():
    dt = 0.5
    plant, litterfall = solve_linear_pool(dt, 100, [1, 1, 1], [0, 0, 0], 0)
    litter, loss = solve_linear_pool(
        dt, 0, [np.inf] * 3, [0, 2, 4], 0, influx_turnover=litterfall
    )
    np.testing.assert_allclose(
        litterfall, -np.diff(100 * np.exp(-dt * np.arange(3))) / dt
    )
    np.testing.assert_allclose(plant + litter, [100, 100.5, 102])
    np.testing.assert_allclose(loss, 0, atol=1e-12)


def test_influx_turnover_undergoes_decay():
    pool, turnover = solve_linear_pool(1, 0, [2, 2], [0, 0], 0, influx_turnover=[3])
    expected = 6 * (1 - np.exp(-0.5))
    np.testing.assert_allclose(pool, [0, expected])
    np.testing.assert_allclose(turnover, [3 - expected])


def test_allocation_preserves_flux_and_units():
    flux = Q([10.0, 20.0], "GtC/yr")
    plant, litter, soil = calculate_allocation(flux, 0.2, 0.3)
    np.testing.assert_allclose(plant.to("GtC/yr").m, [2, 4])
    np.testing.assert_allclose(litter.to("GtC/yr").m, [3, 6])
    np.testing.assert_allclose(soil.to("GtC/yr").m, [5, 10])
    np.testing.assert_allclose((plant + litter + soil).m, flux.m)


def test_nonturnover_loss_exceeds_influx():
    pool, turnover = solve_linear_pool(1, 10, [np.inf, np.inf], [1, 2], [3, 6], [1])
    np.testing.assert_allclose(pool, [10, 8])
    np.testing.assert_allclose(turnover, 0)
