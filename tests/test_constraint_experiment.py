"""The reproducible constraint experiment must run, and must detect wrong geometry."""

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "validation" / "constraint_experiment.py"
REPORT = ROOT / "validation" / "constraint-experiment-report.json"

TRIALS = 150
SEED = 20260302


@pytest.fixture(scope="module")
def experiment():
    specification = importlib.util.spec_from_file_location("constraint_experiment", SCRIPT)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def report(experiment):
    return experiment.run_experiment(trials=TRIALS, seed=SEED)


def test_declared_estimate_covers_its_held_out_reference_error(experiment, report):
    arm = report["arms"]["declared_estimate"]
    assert experiment.expectations(report) == []
    for direction in ("tangential", "radial"):
        assert arm[direction]["accepted"], arm[direction]
        assert arm[direction]["rms_standardized_error"] == pytest.approx(1.0, abs=0.15)
    assert arm["pre_projection_residual_rms_z"] == pytest.approx(1.0, abs=0.15)
    assert arm["held_by_policy"] == 0
    assert report["reference"]["physically_acquired"] is False


@pytest.mark.parametrize("arm_name", ["wrong_center", "wrong_radius"])
def test_deliberately_wrong_geometry_fails_the_reference_comparison(report, arm_name):
    arm = report["arms"][arm_name]
    assert not arm["radial"]["accepted"]
    assert arm["radial"]["rms_standardized_error"] > 5.0
    assert arm["pre_projection_residual_rms_z"] > 2.0
    # A displaced or resized circle barely moves the candidate along the
    # tangent, so tangential coverage alone cannot detect it.
    assert arm["tangential"]["accepted"]


def test_experiment_is_reproducible_from_its_seed(experiment, report):
    assert experiment.run_experiment(trials=TRIALS, seed=SEED) == report
    assert experiment.run_experiment(trials=TRIALS, seed=SEED + 1) != report


def test_committed_report_records_an_accepted_run():
    stored = json.loads(REPORT.read_text())
    assert stored["schema"] == "gte.constraint-experiment.v1"
    assert stored["operation_id"] == "gte.project-circle.v2"
    assert stored["failed_expectations"] == []
    assert stored["arms"]["declared_estimate"]["radial"]["accepted"]
    assert not stored["arms"]["wrong_center"]["radial"]["accepted"]
    assert not stored["arms"]["wrong_radius"]["radial"]["accepted"]


def test_fixture_is_the_experiment_first_trial(experiment):
    import numpy as np

    fixture = json.loads((ROOT / "examples/circle-uncertain.json").read_text())
    trial = experiment.draw_trial(np.random.default_rng(SEED), experiment.SAMPLES)
    assert experiment.build_request(trial) == fixture
