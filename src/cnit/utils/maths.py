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


def solve_linear_pool(time_step, initial_pool, net_inflow, tau_eff) -> np.ndarray:
    """Solve dX/dt = net_inflow - X / tau_eff over successive intervals.

    Supply a fixed positive timestep and time-first arrays of inflows and positive
    turnover times in consistent units. Use infinite turnover time for zero
    loss. Supply net_inflow and tau_eff with the same time axis and number
    of dimensions. Their trailing dimensions must broadcast with each other
    and the initial pool. For example, use (time, 1, 1) for turnover times
    shared across an inflow grid of shape (time, lat, lon).

    The trajectory includes the initial value. Two samples give one step.

    Each interval uses linear inflow and a constant loss rate equal to the
    mean of the two endpoint rates. The fraction of the initial pool that
    survives the interval is exp(-time_step / tau_interval). The retained inflow
    has two contributions. The starting inflow rate is multiplied by
    coeff_constant (units of time), and the slope of the inflow rate is
    multiplied by coeff_linear (units of time squared).
    """
    inflow = np.asarray(net_inflow)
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
    inflow_constant = inflow[:-1] * coeff_constant
    inflow_linear = (np.diff(inflow, axis=0) / time_step) * coeff_linear

    shape = np.broadcast_shapes(np.shape(initial_pool), inflow_constant.shape[1:])
    pool = np.empty((len(inflow), *shape))
    pool[0] = initial_pool
    for i in range(len(inflow) - 1):
        pool[i + 1] = pool[i] * survival[i] + inflow_constant[i] + inflow_linear[i]
    return pool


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
