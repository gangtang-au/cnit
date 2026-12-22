"""
Mathematical functions and operations
"""

from typing import Any, List, Union

import numpy as np
import pint

SOLVER_ATOL = 1e-6
SOLVER_RTOL = 1e-3

# Absolute rate threshold for all three organic pools [GtC/yr or GtN/yr].
# Suppress round-off in balanced fluxes before adaptive integration amplifies it.
EQUILIBRIUM_TOL = 1e-12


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
    influx_turnover=None,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve dX/dt = influx_nonturnover + influx_turnover - X / tau_eff.

    Use a fixed positive time_step and positive turnover times tau_eff in
    consistent units. Infinite turnover time represents zero loss.

    influx_nonturnover is the signed net flux from other processes, sampled
    at each timestamp and interpolated linearly. influx_turnover is the mean
    incoming turnover from upstream pools, held constant within each interval.
    It defaults to zero.

    Use time-first arrays with matching ranks and broadcastable trailing axes.
    For example, a grid can use (n_time, 1, 1) for tau_eff, (n_time, lat, lon)
    for influx_nonturnover and (n_time - 1, lat, lon) for influx_turnover.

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
    influx = np.asarray(influx_nonturnover)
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
    influx_start = influx[:-1]
    influx_mean = 0.5 * (influx[:-1] + influx[1:])
    if influx_turnover is not None:
        influx_start = influx_start + influx_turnover
        influx_mean = influx_mean + influx_turnover

    influx_constant = influx_start * coeff_constant
    influx_linear = (np.diff(influx, axis=0) / time_step) * coeff_linear

    shape = np.broadcast_shapes(np.shape(initial_pool), influx_constant.shape[1:])
    pool = np.empty((len(influx), *shape))
    pool[0] = initial_pool
    for i in range(len(influx) - 1):
        pool[i + 1] = pool[i] * survival[i] + influx_constant[i] + influx_linear[i]

    # Recover the mean turnover rate from the pool balance.
    pool_change = np.diff(pool, axis=0) / time_step
    turnover = influx_mean - pool_change
    return pool, turnover


class PackedLinearInterpolator:
    """Fast vectorized linear interpolator for multiple synchronized time series.

    Supports 1D arrays (single series) and 2D arrays (shape [n_series, n_times]).
    Supports both evenly spaced grids (O(1) index calculation) and non-uniform grids.
    """

    def __init__(self, time_values: np.ndarray, data: np.ndarray):
        self.t_eval = np.asarray(time_values, dtype=float)
        self.n_times = len(self.t_eval)
        if self.n_times < 2:
            raise ValueError(
                "PackedLinearInterpolator requires at least two time points."
            )
        self.t0 = self.t_eval[0]
        self.dt = (self.t_eval[-1] - self.t_eval[0]) / (self.n_times - 1)
        self.is_uniform = np.allclose(
            np.diff(self.t_eval), self.dt, rtol=1e-10, atol=1e-12
        )
        self.data = np.asarray(data, dtype=float)

    def __call__(self, t: float) -> Union[float, np.ndarray]:
        if self.is_uniform:
            i = int((t - self.t0) / self.dt)
        else:
            i = np.searchsorted(self.t_eval, t, side="right") - 1

        if i < 0:
            i = 0
        elif i >= self.n_times - 1:
            i = self.n_times - 2

        dt_i = self.t_eval[i + 1] - self.t_eval[i]
        alpha = (t - self.t_eval[i]) / dt_i
        return (1.0 - alpha) * self.data[..., i] + alpha * self.data[..., i + 1]


def _make_packed_numeric_interp(
    series_list: List[Any],
    time_values: np.ndarray,
    units: List[str],
) -> PackedLinearInterpolator:
    """Pack multiple quantity/numeric series into a single PackedLinearInterpolator."""
    data = []
    for s, u in zip(series_list, units):
        if isinstance(s, pint.Quantity):
            data.append(s.to(u).m)
        else:
            data.append(np.asarray(s, dtype=float))
    return PackedLinearInterpolator(time_values, np.vstack(data))


class SolveError(ValueError):
    """
    Exception raised when a model can't be solved

    This could occur because the integration has a runaway effect in it
    """
