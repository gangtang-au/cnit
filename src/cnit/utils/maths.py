"""
Mathematical functions and operations
"""

import numpy as np


def calculate_allocation(flux, frc2P, frc2L):
    """Allocate a flux to plant and litter pools and the remainder to soil."""
    flux2P = flux * frc2P
    flux2L = flux * frc2L
    flux2S = flux - flux2P - flux2L
    return flux2P, flux2L, flux2S


def solve_linear_pool(
    time_step,
    initial_pool,
    tau_eff,
    influx_nonturnover,
    outflux_nonturnover,
    influx_turnover=None,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve dX/dt = influx_nonturnover - outflux_nonturnover + influx_turnover - X / tau_eff.

    Use a fixed positive time_step and positive turnover times tau_eff in
    consistent units. Infinite turnover time represents zero loss.

    influx_nonturnover and outflux_nonturnover are incoming and outgoing
    rates excluding turnover. Both are sampled at each timestamp and
    interpolated linearly. Pass zero if there is no additional outflux.
    influx_turnover is the mean
    incoming turnover from upstream pools, held constant within each interval.
    It defaults to zero.

    Use time-first arrays with matching ranks and broadcastable trailing axes.
    For example, a grid can use (n_time, 1, 1) for tau_eff, (n_time, lat, lon)
    for both non-turnover rates and (n_time - 1, lat, lon) for influx_turnover.

    Return the pool at all n_time timestamps, including the initial value,
    and the mean outgoing turnover rate over each of the n_time - 1 intervals.
    Two samples give one step.

    Each interval uses linear influx and a constant loss rate equal to the
    mean of the two endpoint rates. The fraction of the initial pool that
    survives the interval is exp(-time_step / tau_interval). The retained influx
    has two contributions. The starting influx rate is multiplied by
    coeff_constant (units of time), and the slope of the influx rate is
    multiplied by coeff_linear (units of time squared).
    """
    net_influx = np.subtract(influx_nonturnover, outflux_nonturnover, dtype=float)
    tau = np.asarray(tau_eff)

    # Average the endpoint loss rates for each interval.
    rate = 1.0 / tau
    with np.errstate(divide="ignore"):
        tau_interval = 2.0 / (rate[:-1] + rate[1:])
    decay = time_step / tau_interval
    survival = np.exp(-decay)

    # Taylor expansions avoid cancellation and include the zero-loss limit.
    small = decay <= 1e-4
    tau_regular = np.where(small, 0.0, tau_interval)
    coeff_constant = tau_regular * (1 - survival)
    coeff_linear = tau_regular * (time_step - coeff_constant)
    coeff_constant[small] = time_step * (1 - decay[small] / 2)
    coeff_linear[small] = 0.5 * time_step**2 * (1 - decay[small] / 3)

    # Keep the two contributions separate to preserve the order of addition.
    influx_start = net_influx[:-1]
    influx_mean = 0.5 * (net_influx[:-1] + net_influx[1:])
    if influx_turnover is not None:
        influx_start = influx_start + influx_turnover
        influx_mean = influx_mean + influx_turnover

    influx_constant = influx_start * coeff_constant
    influx_linear = (np.diff(net_influx, axis=0) / time_step) * coeff_linear

    shape = np.broadcast_shapes(np.shape(initial_pool), influx_constant.shape[1:])
    pool = np.empty((len(net_influx), *shape))
    pool[0] = initial_pool
    for i in range(len(net_influx) - 1):
        pool[i + 1] = pool[i] * survival[i] + influx_constant[i] + influx_linear[i]

    # Recover the mean turnover rate from the pool balance.
    pool_change = np.diff(pool, axis=0) / time_step
    turnover = influx_mean - pool_change
    return pool, turnover
