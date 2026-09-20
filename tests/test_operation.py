from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from geodesic_telemetry import GTERefusal, project_request
from geodesic_telemetry.ciw_adapter import MAX_INPUT_BYTES, parse_json, respond

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def request_data():
    return json.loads((ROOT / "examples/circle.json").read_text())


def test_nominal_preserves_observation_and_all_covariance(request_data):
    original = deepcopy(request_data)
    result = project_request(request_data)
    assert request_data == original
    assert result["reconciliation"]["status"] == "eligible"
    assert result["source_observation_ids"] == original["observations"]["observation_ids"]
    assert result["observed_points_m"] == original["observations"]["points_m"]
    np.testing.assert_allclose(result["projected_points_m"], [[1,0],[0,1]])
    np.testing.assert_allclose(result["diagnostics"]["radial_residual_before_m"], [.01,-.01])
    np.testing.assert_allclose(result["diagnostics"]["radial_residual_after_m"], [0,0])
    assert result["uncertainty"]["input_joint_covariance"] == original["observations"]["covariance"]["matrix"]
    tangent = np.array(result["uncertainty"]["tangent_joint_covariance"])
    np.testing.assert_allclose(tangent[0,1], -.00003/(1.01*.99))
    assert np.linalg.matrix_rank(result["uncertainty"]["ambient_joint_covariance"]) == 2
    np.testing.assert_allclose(result["geodesic_steps"]["signed_arc_m"], [np.pi/2])
    assert project_request(request_data) == result
    # Returned mutable arrays are detached; clients cannot rewrite source evidence.
    result["observed_points_m"][0][0] = 99
    result["constraint"]["center_m"][0] = 99
    assert request_data == original


@pytest.mark.parametrize("cause", ["correction", "linearization"])
def test_policy_holds_preserve_candidate_and_fault_signal(request_data, cause):
    if cause == "correction":
        request_data["policy"]["max_correction_m"] = .001
    else:
        request_data["policy"]["max_linearization_ratio"] = .001
    result = project_request(request_data)
    assert result["reconciliation"]["status"] == "held"
    assert result["reconciliation"]["reasons"] == [f"{cause}_limit_exceeded"]
    assert result["reconciled_points_m"] is None
    assert result["projected_points_m"]
    assert max(result["diagnostics"]["correction_norm_m"]) > .009
    assert result["observed_points_m"] == request_data["observations"]["points_m"]


@pytest.mark.parametrize(("path", "value", "code"), [
    (("observations","unit"), "mm", "input_unit"),
    (("observations","quantity_order"), ["y","x"], "input_order"),
    (("observations","time_s"), [1,0], "input_time"),
    (("observations","time_s"), [0,0], "input_time"),
    (("observations","time_s"), [-1,1], "input_time"),
    (("observations","time_origin"), "2026-01-15T12:00:00", "input_time"),
    (("observations","observation_ids"), ["same","same"], "input_identity"),
    (("observations","points_m"), [[True,0],[0,1]], "input_numeric"),
    (("observations","points_m"), [["1",0],[0,1]], "input_numeric"),
    (("observations","points_m"), [[float('nan'),0],[0,1]], "input_numeric"),
    (("observations","points_m"), [[float('inf'),0],[0,1]], "input_numeric"),
    (("observations","points_m"), [[0,0],[0,1]], "numeric_geometry"),
    (("observations","points_m"), [[1,0]], "input_shape"),
    (("observations","covariance","matrix"), [[1,0],[0,1]], "input_shape"),
    (("observations","covariance","ordering"), "axis-major", "input_order"),
    (("observations","covariance","unit"), "m", "input_unit"),
    (("constraint","coordinate_frame"), "another-plane", "input_frame"),
    (("constraint","kind"), "sphere", "unsupported_geometry"),
    (("constraint","metric"), "mahalanobis", "unsupported_geometry"),
    (("constraint","radius_m"), 0, "input_geometry"),
    (("constraint","radius_m"), -1, "input_geometry"),
    (("constraint","valid_time_s"), [0,1], "constraint_not_valid"),
    (("constraint","valid_time_s"), [.001,2], "constraint_not_valid"),
    (("constraint","valid_time_s"), [1,1], "input_time"),
    (("constraint","geometry_uncertainty"), "unknown", "unsupported_uncertainty"),
    (("policy","max_correction_m"), -1, "input_policy"),
    (("policy","max_linearization_ratio"), 0, "input_policy"),
])
def test_refusal_boundaries(request_data, path, value, code):
    node = request_data
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    with pytest.raises(GTERefusal) as caught:
        project_request(request_data)
    assert caught.value.code == code


def test_unknown_and_missing_fields_refused(request_data):
    request_data["constraint"]["unmodeled_parameter"] = 1
    with pytest.raises(GTERefusal, match="exactly"):
        project_request(request_data)
    del request_data["constraint"]["unmodeled_parameter"]
    del request_data["observations"]["covariance"]
    with pytest.raises(GTERefusal, match="exactly"):
        project_request(request_data)


def test_no_silent_covariance_repair(request_data):
    matrix = request_data["observations"]["covariance"]["matrix"]
    matrix[0][0] = -1
    with pytest.raises(GTERefusal) as caught:
        project_request(request_data)
    assert caught.value.code == "input_covariance"
    matrix[0][0] = .0001
    matrix[0][1] = 1
    with pytest.raises(GTERefusal) as caught:
        project_request(request_data)
    assert caught.value.code == "input_covariance"


def test_antipodal_direction_is_unavailable_not_arbitrary(request_data):
    request_data["observations"]["points_m"] = [[1,0],[-1,0]]
    result = project_request(request_data)
    assert result["geodesic_steps"]["ambiguous"] == [True]
    assert result["geodesic_steps"]["signed_arc_m"] == [None]
    json.dumps(result, allow_nan=False)


def test_single_snapshot_supported(request_data):
    obs = request_data["observations"]
    for name in ("observation_ids", "time_s", "points_m"):
        obs[name] = obs[name][:1]
    obs["covariance"]["matrix"] = [[.0001, .00002], [.00002,.0001]]
    result = project_request(request_data)
    assert result["geodesic_steps"]["signed_arc_m"] == []
    assert np.shape(result["uncertainty"]["tangent_joint_covariance"]) == (1,1)


def test_acquisition_validity_does_not_depend_on_current_time(request_data):
    request_data["observations"]["time_origin"] = "2000-01-01T00:00:00Z"
    assert project_request(request_data)["reconciliation"]["status"] == "eligible"


@pytest.mark.parametrize("payload", [b'{"x":1,"x":2}', b'{"x":NaN}', b'{"x":Infinity}', b'{"x":1e999}', b'\xff'])
def test_unambiguous_json(payload):
    with pytest.raises(GTERefusal):
        parse_json(payload)


def test_bounded_input():
    with pytest.raises(GTERefusal) as caught:
        parse_json(b' '*(MAX_INPUT_BYTES+1))
    assert caught.value.code == "input_limit"


def test_adapter_subprocess_and_standalone_cli(request_data, tmp_path):
    import os
    environment = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    envelope = {"schema":"ciw.adapter-request.v1", "operation_id":"gte.project-circle.v1", "inputs":request_data}
    completed = subprocess.run([sys.executable, "-m", "geodesic_telemetry.ciw_adapter"],
                               input=json.dumps(envelope), text=True, capture_output=True,
                               check=True, env=environment)
    output = json.loads(completed.stdout)
    assert output["status"] == "ok"
    assert output["data"] == project_request(request_data)
    envelope["operation_id"] = "invented.v1"
    assert respond(envelope)["refusal"]["code"] == "operation_unavailable"
    source, target = tmp_path / "request.json", tmp_path / "result.json"
    source.write_text(json.dumps(request_data))
    original = source.read_bytes()
    command = [sys.executable, "-m", "geodesic_telemetry", "project", str(source), "--output", str(target)]
    assert subprocess.run(command, env=environment, capture_output=True).returncode == 0
    assert json.loads(target.read_text()) == output
    assert source.read_bytes() == original
    request_data["constraint"]["valid_time_s"] = [0,1]
    source.write_text(json.dumps(request_data))
    assert subprocess.run(command, env=environment, capture_output=True).returncode == 2
    assert json.loads(target.read_text())["refusal"]["code"] == "constraint_not_valid"


def test_path_cannot_overwrite_its_own_observations(request_data, tmp_path):
    import os
    environment = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    source = tmp_path / "request.json"
    source.write_text(json.dumps(request_data))
    original = source.read_bytes()
    result = subprocess.run([sys.executable, "-m", "geodesic_telemetry", "project", str(source),
                             "--output", str(source)], capture_output=True, env=environment)
    assert result.returncode == 2
    assert source.read_bytes() == original
