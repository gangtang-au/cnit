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
MAX_NORMALIZED_RMSE = 0.10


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


def _run_revision(source, config_path, output_path):
    command = [
        sys.executable,
        str(RUNNER),
        str(source),
        str(FORCING_FILE),
        str(config_path),
        str(output_path),
    ]
    subprocess.run(
        command,
        cwd=REPO_ROOT,
        check=True,
    )


def _report_differences(current, baseline):
    """Summarise output changes across all configurations and experiments."""
    max_abs = {}
    max_rel = {}
    errors = {}
    baseline_keys = set(baseline.files)
    for key in current.files:
        if key not in baseline_keys:
            continue
        case, name = key.rsplit("::", 1)
        if name == "__time":
            np.testing.assert_array_equal(current[key], baseline[key], err_msg=case)
            continue

        values = np.asarray(current[key], dtype=float)
        reference = np.asarray(baseline[key], dtype=float)
        assert values.shape == reference.shape, key
        assert np.isfinite(values).all() and np.isfinite(reference).all(), key
        difference = np.abs(values - reference)
        # Net fluxes can cross zero, so normalise over the full time series.
        peak = np.max(np.abs(reference))
        rmse = np.sqrt(np.mean(difference**2))
        if peak:
            errors[key] = rmse / peak
        else:
            errors[key] = np.inf if rmse > 1e-12 else 0.0

        # Show individual pools and process fluxes in model output order.
        if not name.startswith(("Cflx", "Cpls", "Nflx", "Npls")) or name.endswith(
            ("2P", "2L", "2S", "2A", "2M", "PLS", "PLSM")
        ):
            continue

        absolute = difference.max()
        if name not in max_abs or absolute > max_abs[name][0]:
            max_abs[name] = (absolute, case)

        nonzero = reference != 0
        if nonzero.any():
            relative = (difference[nonzero] / np.abs(reference[nonzero])).max()
            if name not in max_rel or relative > max_rel[name][0]:
                max_rel[name] = (relative, case)

    assert max_abs, "No common model outputs to compare"
    print(
        "Maximum differences across cases (relative differences exclude zero baseline values)"
    )
    print(f"{'Output':<24} {'Max absolute':>14} {'Case':<32} {'Max relative':>14} Case")
    for name in max_abs:
        absolute, abs_case = max_abs[name]
        relative, rel_case = max_rel.get(name, (None, ""))
        rel_text = "N/A" if relative is None else f"{relative:.6e}"
        print(
            f"{name:<24} {absolute:>14.6e} {abs_case if absolute else '':<32} "
            f"{rel_text:>14} {rel_case if relative else ''}"
        )

    failures = [
        f"{key} = {error:.2%}"
        for key, error in errors.items()
        if error > MAX_NORMALIZED_RMSE
    ]
    if failures:
        pytest.fail(
            f"RMSE exceeds {MAX_NORMALIZED_RMSE:.0%} of the absolute baseline peak\n"
            + "\n".join(failures)
        )


def test_compare_model_results(tmp_path, capsys):
    """Run both revisions unchanged and report differences for review."""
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
    _run_revision(baseline_source, config_path, baseline_output)

    with np.load(current_output) as current, np.load(baseline_output) as baseline:
        with capsys.disabled():
            print(f"\nCurrent version vs {baseline_ref} ({baseline_description})")
            _report_differences(current, baseline)
