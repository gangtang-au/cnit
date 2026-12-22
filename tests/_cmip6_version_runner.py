"""Run default and calibrated CMIP6 cases against a CNit source tree."""

import json
import os
from statistics import median
from timeit import repeat
from pathlib import Path
import sys

import numpy as np
import xarray as xr

source_path = Path(sys.argv[1])
forcing_path = Path(sys.argv[2])
config_path = Path(sys.argv[3])
output_path = Path(sys.argv[4])
sys.path.insert(0, str(source_path))

from cnit.physics.carbon_nitrogen_cycle import CarbonNitrogenCycleModel  # noqa: E402
from cnit.utils.units import Q  # noqa: E402

from _cmip6_cases import EXPERIMENTS, inputs  # noqa: E402


def _parameters(values):
    return {
        name: (
            Q(value["magnitude"], value["unit"])
            if isinstance(value, dict) and "unit" in value
            else value
        )
        for name, value in values.items()
    }


def benchmark(cases):
    """Time complete simulations with preloaded inputs, excluding comparison I/O."""

    def run(rebuild):
        for params, model, series in cases:
            if rebuild:
                model = CarbonNitrogenCycleModel.from_dict(params)
            for kwargs in series:
                model.run(**kwargs)

    run(True)
    for rebuild in (False, True):
        seconds = median(repeat(lambda: run(rebuild), number=1, repeat=5))
        print(
            f"{source_path} rebuild={rebuild} median batch time = {seconds:.4f} s",
            flush=True,
        )


model_configs = json.loads(config_path.read_text())
forcing = xr.open_dataset(forcing_path)
outputs = {}
cases = []
try:
    for config_name, config_values in model_configs.items():
        params = _parameters(config_values)
        model = CarbonNitrogenCycleModel.from_dict(params)
        series = []
        for experiment_name in EXPERIMENTS:
            run_inputs = inputs(forcing, config_name, experiment_name)
            series.append(run_inputs)
            result = model.run(**run_inputs)
            prefix = f"{config_name}::{experiment_name}::"
            for variable, data_array in result.data_vars.items():
                outputs[f"{prefix}{variable}"] = data_array.values
            outputs[f"{prefix}__time"] = run_inputs["time_axis"].m
        if os.environ.get("CNIT_BENCHMARK") == "1":
            cases.append((params, model, series))
finally:
    forcing.close()

if cases:
    benchmark(cases)

np.savez_compressed(output_path, **outputs)
