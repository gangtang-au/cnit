"""Compare default and calibrated model results with a selected Git baseline."""

import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

from attrs import fields
import numpy as np
import pytest

from cnit.configs.model_config import CarbonNitrogenCycleModelConfig

TEST_DIR = Path(__file__).parent
REPO_ROOT = TEST_DIR.parent
PARAMETER_FILE = REPO_ROOT / "data" / "CMIP6_best_fitting_parameters.csv"
FORCING_FILE = REPO_ROOT / "data" / "CMIP6_cali_forcing.nc"
RUNNER = TEST_DIR / "_cmip6_version_runner.py"
EXPERIMENTS = ("1pctCO2", "hist_ssp585")
KEY_OUTPUTS = (
    "CplsP",
    "CplsL",
    "CplsS",
    "NplsP",
    "NplsL",
    "NplsS",
    "NplsM",
    "CflxNPP",
    "NflxBNF",
    "NflxPU",
)


def _cmip6_model_names():
    with PARAMETER_FILE.open("r", encoding="utf-8", newline="") as csv_file:
        return csv.DictReader(csv_file).fieldnames[2:]


def _serialize_config(config):
    """Convert configured quantities to JSON values for the runner process."""
    values = {}
    for config_field in fields(type(config)):
        value = getattr(config, config_field.name)
        if hasattr(value, "units") and hasattr(value, "magnitude"):
            values[config_field.name] = {
                "magnitude": float(value.magnitude),
                "unit": str(value.units),
            }
        else:
            values[config_field.name] = value
    return values


def _extract_baseline_source(destination, baseline_ref):
    destination.mkdir(parents=True, exist_ok=True)
    archive_path = destination / "baseline.tar"
    with archive_path.open("wb") as archive_file:
        subprocess.run(
            ["git", "archive", baseline_ref, "src/cnit"],
            cwd=REPO_ROOT,
            stdout=archive_file,
            check=True,
        )

    with tarfile.open(archive_path) as archive:
        if hasattr(tarfile, "data_filter"):
            archive.extractall(destination, filter="data")
        else:
            archive.extractall(destination)
    return destination / "src"


def _describe_baseline_ref(baseline_ref):
    """Return the nearest tag and commit description for a baseline ref."""
    return subprocess.run(
        ["git", "describe", "--tags", "--always", baseline_ref],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()


def _run_revision(source, config_path, output_path, adaptive_reference=False):
    command = [
        sys.executable,
        str(RUNNER),
        str(source),
        str(FORCING_FILE),
        str(config_path),
        str(output_path),
    ]
    if adaptive_reference:
        command.append("--adaptive-reference")
    subprocess.run(
        command,
        cwd=REPO_ROOT,
        check=True,
    )


def _print_max_differences(current, baseline, config_names, duration_label):
    """Print maximum absolute and relative differences for selected outputs."""
    differences = {
        name: {
            "max_abs": 0.0,
            "max_rel": 0.0,
            "abs_case": "",
            "rel_case": "",
        }
        for name in KEY_OUTPUTS
    }

    for config_name in config_names:
        for experiment in EXPERIMENTS:
            prefix = f"{config_name}::{experiment}::"
            for name in KEY_OUTPUTS:
                key = f"{prefix}{name}"
                if key not in current.files or key not in baseline.files:
                    continue

                current_values = np.asarray(current[key], dtype=float)
                baseline_values = np.asarray(baseline[key], dtype=float)
                absolute_difference = np.abs(current_values - baseline_values)
                max_abs = float(np.max(absolute_difference))
                metric = differences[name]
                if max_abs > metric["max_abs"]:
                    metric["max_abs"] = max_abs
                    metric["abs_case"] = f"{config_name}::{experiment}"

                nonzero_baseline = baseline_values != 0
                if np.any(nonzero_baseline):
                    relative_difference = absolute_difference[
                        nonzero_baseline
                    ] / np.abs(baseline_values[nonzero_baseline])
                    max_rel = float(np.max(relative_difference))
                    if max_rel > metric["max_rel"]:
                        metric["max_rel"] = max_rel
                        metric["rel_case"] = f"{config_name}::{experiment}"

    print(
        f"\n{duration_label} maximum differences across default and CMIP6 "
        "configurations (relative differences use nonzero baseline values):"
    )
    print(
        f"{'Output':<14} {'Max absolute':>14} {'Case':<32} "
        f"{'Max relative':>14} {'Case':<32}"
    )
    for name, metric in differences.items():
        print(
            f"{name:<14} {metric['max_abs']:>14.6e} "
            f"{metric['abs_case']:<32} {metric['max_rel']:>14.6e} "
            f"{metric['rel_case']:<32}"
        )


# Absolute error limits for annual analytical steps vs tightly integrated
# continuous equations (GtC for pools and GtC/yr for instantaneous fluxes).
CARBON_ATOL = {
    "CplsP": 0.02,
    "CplsL": 0.2,
    "CplsS": 0.04,
    "CplsPLS": 0.2,
    "CflxLP": 0.002,
    "CflxLP2L": 0.002,
    "CflxLP2S": 0.001,
    "CflxLD": 0.15,
    "CflxLD2A": 0.15,
    "CflxLD2S": 0.03,
    "CflxSR": 0.001,
    "CflxRH": 0.15,
    "CflxNetPLS": 0.1,
}


# Legacy mineralisation uses endpoint interpolation. The analytical solver
# transfers the integrated organic losses instead. Units are GtN and GtN/yr.
NITROGEN_ATOL = {
    "NplsP": 0.0005,
    "NplsL": 0.004,
    "NplsS": 0.001,
    "NplsM": 0.008,
    "NplsPLS": 0.004,
    "NplsPLSM": 0.01,
    "NflxLP": 0.0001,
    "NflxLP2L": 0.0001,
    "NflxLP2S": 0.00002,
    "NflxLD": 0.012,
    "NflxLD2M": 0.011,
    "NflxLD2S": 0.002,
    "NflxSR": 0.000005,
    "NflxNetMIN": 0.011,
    "NflxLS": 0.005,
    "NflxNetPLSM": 0.008,
}


def _assert_series_matches(key, current, baseline, atol):
    """Compare both revisions with the supplied absolute tolerance."""
    assert (
        current.shape == baseline.shape
    ), f"{key}: shape changed from {baseline.shape} to {current.shape}"
    assert np.isfinite(current).all(), f"{key}: nonfinite current output"
    assert np.isfinite(baseline).all(), f"{key}: nonfinite baseline output"
    if key.endswith("::__time"):
        np.testing.assert_array_equal(current, baseline, err_msg=key)
    else:
        np.testing.assert_allclose(current, baseline, rtol=1e-9, atol=atol, err_msg=key)


def test_all_configs_match_baseline(tmp_path):
    """Check every output and report differences for selected diagnostics."""
    baseline_ref = os.environ.get("CNIT_BASELINE_REF", "main")
    try:
        baseline_description = _describe_baseline_ref(baseline_ref)
    except subprocess.CalledProcessError as exc:
        pytest.fail(
            f"Could not describe baseline ref {baseline_ref!r}. Ensure the ref "
            "exists locally.\n"
            f"{exc}"
        )

    try:
        baseline_source = _extract_baseline_source(tmp_path / "baseline", baseline_ref)
    except subprocess.CalledProcessError as exc:
        pytest.fail(
            "Could not extract the baseline source. Ensure the baseline ref "
            "exists locally, or set CNIT_BASELINE_REF to an available commit.\n"
            f"{exc}"
        )

    default_config = CarbonNitrogenCycleModelConfig()
    calibrated_configs = {
        model_name: _serialize_config(
            CarbonNitrogenCycleModelConfig.from_parameter_csv(
                PARAMETER_FILE,
                model_name=model_name,
            )
        )
        for model_name in _cmip6_model_names()
    }
    config_path = tmp_path / "configs.json"
    config_path.write_text(
        json.dumps(
            {
                "default": _serialize_config(default_config),
                **calibrated_configs,
            }
        ),
        encoding="utf-8",
    )

    current_output = tmp_path / "current.npz"
    baseline_output = tmp_path / "baseline.npz"
    _run_revision(REPO_ROOT / "src", config_path, current_output)
    tolerances = {}
    for cycle, limits in (("carbon", CARBON_ATOL), ("nitrogen", NITROGEN_ATOL)):
        source = baseline_source / f"cnit/physics/{cycle}_cycle.py"
        if "scipy.integrate.solve_ivp(" in source.read_text():
            tolerances.update(limits)
    _run_revision(
        baseline_source,
        config_path,
        baseline_output,
        adaptive_reference=bool(tolerances),
    )

    with np.load(current_output) as current, np.load(baseline_output) as baseline:
        current_keys = set(current.files)
        baseline_keys = set(baseline.files)
        # Older baselines include nitrogen placeholders for carbon-only models.
        for model, config in calibrated_configs.items():
            if config["switch_N"]["magnitude"] == 0:
                baseline_keys = {
                    key
                    for key in baseline_keys
                    if not (
                        key.startswith(f"{model}::")
                        and key.split("::")[-1].startswith(("Npls", "Nflx"))
                    )
                }
        assert current_keys == baseline_keys, (
            f"Output keys differ: current-only={sorted(current_keys - baseline_keys)}, "
            f"baseline-only={sorted(baseline_keys - current_keys)}"
        )

        for key in sorted(current_keys):
            variable = key.split("::")[-1]
            atol = tolerances.get(variable, 1e-12)
            _assert_series_matches(key, current[key], baseline[key], atol)

        config_names = ("default", *calibrated_configs)
        _print_max_differences(
            current,
            baseline,
            config_names,
            f"Current version vs baseline {baseline_ref} ({baseline_description}) "
            "(same configurations and inputs)",
        )
