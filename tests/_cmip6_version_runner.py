"""Run default and calibrated CMIP6 cases against a CNit source tree."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import xarray as xr

source_path = Path(sys.argv[1])
forcing_path = Path(sys.argv[2])
config_path = Path(sys.argv[3])
output_path = Path(sys.argv[4])
sys.path.insert(0, str(source_path))

from cnit.physics.carbon_nitrogen_cycle import CarbonNitrogenCycleModel  # noqa: E402
from cnit.utils.units import Q  # noqa: E402

# Resolve annual forcing changes accurately in older adaptive solvers.
if "--adaptive-reference" in sys.argv:
    from scipy.integrate import solve_ivp
    from cnit.physics import carbon_cycle, nitrogen_cycle

    def reference_solve(*args, **kwargs):
        kwargs.update(atol=1e-12, rtol=1e-10, max_step=0.1)
        return solve_ivp(*args, **kwargs)

    for module in (carbon_cycle, nitrogen_cycle):
        if hasattr(module, "scipy"):
            module.scipy = SimpleNamespace(
                integrate=SimpleNamespace(solve_ivp=reference_solve)
            )


FORCING_UNITS = {
    "dT": "K",
    "CO2": "ppm",
    "CemsLUnet": "GtC/yr",
    "CemsLUgrs": "GtC/yr",
    "NflxAD": "GtN/yr",
    "NflxFT": "GtN/yr",
    "NemsLUnet": "GtN/yr",
    "NemsLUgrs": "GtN/yr",
    "NemsLUmin": "GtN/yr",
}
EXPERIMENTS = ("1pctCO2", "hist_ssp585")


def _load_model(values):
    params = {
        name: (
            Q(value["magnitude"], value["unit"])
            if isinstance(value, dict) and "unit" in value
            else value
        )
        for name, value in values.items()
    }
    return CarbonNitrogenCycleModel.from_dict(params)


model_configs = json.loads(config_path.read_text())
forcing = xr.open_dataset(forcing_path)
outputs = {}
try:
    for config_name, config_values in model_configs.items():
        model = _load_model(config_values)
        model_name = "ACCESS-ESM1-5" if config_name == "default" else config_name
        for experiment_name in EXPERIMENTS:
            # CESM2 has no temperature forcing after 2014 in hist_ssp585.
            experiment_forcing = forcing.sel(
                model=model_name, experiment=experiment_name
            ).dropna("time", subset=["dT"])
            time = experiment_forcing.time.values
            run_inputs = {
                f"{name}_s": Q(experiment_forcing[name].values, unit)
                for name, unit in FORCING_UNITS.items()
            }
            result = model.run(time_axis=Q(time, "yr"), **run_inputs)
            prefix = f"{config_name}::{experiment_name}::"
            for variable, data_array in result.data_vars.items():
                outputs[f"{prefix}{variable}"] = data_array.values
            outputs[f"{prefix}__time"] = time
finally:
    forcing.close()

np.savez_compressed(output_path, **outputs)
