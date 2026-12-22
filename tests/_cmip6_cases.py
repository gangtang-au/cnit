"""CMIP6 inputs shared by solver tests and benchmarks."""

import csv
from pathlib import Path

from cnit.utils.units import Q

DATA = Path(__file__).resolve().parents[1] / "data"
PARAMETER_FILE = DATA / "CMIP6_best_fitting_parameters.csv"
FORCING_FILE = DATA / "CMIP6_cali_forcing.nc"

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


def model_names():
    with PARAMETER_FILE.open(encoding="utf-8", newline="") as file:
        return csv.DictReader(file).fieldnames[2:]


def inputs(forcing, name, experiment):
    model = "ACCESS-ESM1-5" if name == "default" else name
    # CESM2 has no temperature forcing after 2014 in hist_ssp585.
    data = forcing.sel(model=model, experiment=experiment).dropna("time", subset=["dT"])
    return dict(
        time_axis=Q(data.time.values, "yr"),
        **{
            f"{key}_s": Q(data[key].values, unit) for key, unit in FORCING_UNITS.items()
        },
    )
