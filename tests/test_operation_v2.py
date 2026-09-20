"""Boundary, policy and wrong-constraint tests for `gte.project-circle.v2`."""

from copy import deepcopy
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from geodesic_telemetry import GTERefusal, project_request, project_request_v2
from geodesic_telemetry.ciw_adapter import respond
from geodesic_telemetry.operation_v2 import OPERATION_ID_V2

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def uncertain():
    return json.loads((ROOT / "examples/circle-uncertain.json").read_text())


@pytest.fixture
def exact():
    """The v1 fixture restated as a v2 request with exactly zero geometry uncertainty."""
    request = json.loads((ROOT / "examples/circle.json").read_text())
    samples = len(request["observations"]["time_s"])
    request["schema"] = "gte.circle-request.v2"
    request["constraint"]["geometry_uncertainty"] = {
        "kind": "declared_joint_gaussian",
        "parameter_order": ["center_x", "center_y", "radius"],
        "unit": "m",
        "covariance": {
            "matrix": np.zeros((3, 3)).tolist(),
            "ordering": "geometry:center_x,center_y,radius",
            "unit": "m^2",
            "meaning": "geometry_parameter_covariance",
            "source": "declared exact synthetic circle",
        },
        "estimation_basis": "declared_exact_synthetic",
        "reference": "synthetic declaration, no physical measurement",
    }
    request["observation_geometry_cross_covariance"] = {
        "matrix": np.zeros((2 * samples, 3)).tolist(),
        "ordering": "rows:sample-major:x,y|columns:geometry:center_x,center_y,radius",
        "unit": "m^2",
        "meaning": "observation_geometry_cross_covariance",
        "source": "declared zero against an exact synthetic circle",
    }
    request["policy"]["max_geometry_relative_sigma"] = 0.0
    return request


def test_nominal_retains_every_declared_block_and_detaches_results(uncertain):
    original = deepcopy(uncertain)
    result = project_request_v2(uncertain)
    assert uncertain == original
    assert result["schema"] == "gte.circle-result.v2"
    assert result["reconciliation"]["status"] == "eligible"
    assert result["source_observation_ids"] == original["observations"]["observation_ids"]
    assert result["observed_points_m"] == original["observations"]["points_m"]
    uncertainty = result["uncertainty"]
    assert uncertainty["observation_covariance"] == original["observations"]["covariance"]["matrix"]
    assert (uncertainty["geometry_covariance"]
            == original["constraint"]["geometry_uncertainty"]["covariance"]["matrix"])
    assert (uncertainty["observation_geometry_cross_covariance"]
            == original["observation_geometry_cross_covariance"]["matrix"])
    assert uncertainty["geometry_uncertainty"]["estimation_basis"] == "empirical_estimate"
    assert project_request_v2(uncertain) == result
    json.dumps(result, allow_nan=False)
    result["observed_points_m"][0][0] = 99
    result["constraint"]["center_m"][0] = 99
    assert uncertain == original


def test_exact_geometry_declaration_reproduces_the_v1_result(exact):
    v1_request = json.loads((ROOT / "examples/circle.json").read_text())
    expected, actual = project_request(v1_request), project_request_v2(exact)
    np.testing.assert_allclose(actual["projected_points_m"], expected["projected_points_m"],
                               atol=0, rtol=0)
    np.testing.assert_allclose(actual["uncertainty"]["tangent_joint_covariance"],
                               expected["uncertainty"]["tangent_joint_covariance"], atol=1e-24)
    np.testing.assert_allclose(actual["uncertainty"]["ambient_joint_covariance"],
                               expected["uncertainty"]["ambient_joint_covariance"], atol=1e-24)
    assert actual["geodesic_steps"]["signed_arc_m"] == expected["geodesic_steps"]["signed_arc_m"]
    assert actual["diagnostics"]["jacobians"] == expected["diagnostics"]["jacobians"]
    # With exact geometry the candidate keeps no radial freedom at all.
    np.testing.assert_allclose(actual["uncertainty"]["radial_joint_covariance"], 0.0, atol=1e-30)
    assert actual["self_checks"]["shared_geometry_radial_variance_fraction"] is None
    assert actual["diagnostics"]["geometry_relative_sigma"] == 0.0


def test_declared_geometry_uncertainty_is_the_whole_radial_uncertainty(uncertain):
    result = project_request_v2(uncertain)
    checks, uncertainty = result["self_checks"], result["uncertainty"]
    assert checks["shared_geometry_radial_variance_fraction"] == pytest.approx(1.0, abs=1e-12)
    assert checks["max_tangent_term_decomposition_residual_m2"] < 1e-20
    assert checks["max_radial_term_decomposition_residual_m2"] < 1e-20
    radial = np.array(uncertainty["radial_joint_covariance"])
    assert np.all(np.diag(radial) > 0)
    # The three shared parameters keep every sample correlated.
    assert np.linalg.matrix_rank(radial) <= 3
    samples = len(result["time_s"])
    assert checks["ambient_covariance_rank"] == samples + 3
    np.testing.assert_allclose(
        np.array(uncertainty["radial_covariance_terms"]["observation"]), 0.0, atol=1e-30)


@pytest.mark.parametrize(("path", "value", "code"), [
    (("observations", "unit"), "mm", "input_unit"),
    (("constraint", "geometry_uncertainty"), "fixed_exact", "unsupported_uncertainty"),
    (("constraint", "geometry_uncertainty", "kind"), "sampled", "unsupported_uncertainty"),
    (("constraint", "geometry_uncertainty", "parameter_order"),
     ["radius", "center_x", "center_y"], "input_order"),
    (("constraint", "geometry_uncertainty", "unit"), "mm", "input_unit"),
    (("constraint", "geometry_uncertainty", "estimation_basis"), "assumed", "input_schema"),
    (("constraint", "geometry_uncertainty", "reference"), "  ", "input_schema"),
    (("constraint", "geometry_uncertainty", "covariance", "ordering"),
     "geometry:radius,center_x,center_y", "input_order"),
    (("constraint", "geometry_uncertainty", "covariance", "unit"), "m", "input_unit"),
    (("constraint", "geometry_uncertainty", "covariance", "meaning"),
     "joint_observation_covariance", "input_covariance"),
    (("constraint", "geometry_uncertainty", "covariance", "matrix"),
     [[1e-8, 0], [0, 1e-8]], "input_shape"),
    (("observation_geometry_cross_covariance", "ordering"), "sample-major:x,y", "input_order"),
    (("observation_geometry_cross_covariance", "unit"), "m", "input_unit"),
    (("observation_geometry_cross_covariance", "meaning"),
     "geometry_parameter_covariance", "input_covariance"),
    (("observation_geometry_cross_covariance", "matrix"), [[0.0, 0.0, 0.0]], "input_shape"),
    (("policy", "max_geometry_relative_sigma"), -1, "input_policy"),
    (("policy", "max_correction_m"), -1, "input_policy"),
    (("constraint", "valid_time_s"), [0.0, 1.25], "constraint_not_valid"),
    (("constraint", "radius_m"), 0, "input_geometry"),
    (("schema",), "gte.circle-request.v1", "input_schema"),
])
def test_refusal_boundaries(uncertain, path, value, code):
    node = uncertain
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    with pytest.raises(GTERefusal) as caught:
        project_request_v2(uncertain)
    assert caught.value.code == code


def test_validity_is_half_open_and_evaluated_at_acquisition(uncertain):
    last = uncertain["observations"]["time_s"][-1]
    uncertain["constraint"]["valid_time_s"] = [0.0, last]
    with pytest.raises(GTERefusal) as caught:
        project_request_v2(uncertain)
    assert caught.value.code == "constraint_not_valid"
    uncertain["constraint"]["valid_time_s"] = [0.0, math.nextafter(last, math.inf)]
    assert project_request_v2(uncertain)["reconciliation"]["status"] == "eligible"
    uncertain["observations"]["time_origin"] = "1999-01-01T00:00:00Z"
    assert project_request_v2(uncertain)["reconciliation"]["status"] == "eligible"


def test_estimation_basis_must_agree_with_the_declared_numbers(uncertain, exact):
    with pytest.raises(GTERefusal) as caught:
        uncertain["constraint"]["geometry_uncertainty"]["estimation_basis"] = \
            "declared_exact_synthetic"
        project_request_v2(uncertain)
    assert caught.value.code == "geometry_uncertainty_inconsistent"
    exact["constraint"]["geometry_uncertainty"]["estimation_basis"] = "empirical_estimate"
    with pytest.raises(GTERefusal) as caught:
        project_request_v2(exact)
    assert caught.value.code == "geometry_uncertainty_inconsistent"
    # An exact declaration also refuses a nonzero cross block, and says so as a
    # declaration conflict rather than as a generic covariance failure.
    exact["constraint"]["geometry_uncertainty"]["estimation_basis"] = "declared_exact_synthetic"
    exact["observation_geometry_cross_covariance"]["matrix"][0][0] = 1e-12
    with pytest.raises(GTERefusal) as caught:
        project_request_v2(exact)
    assert caught.value.code == "geometry_uncertainty_inconsistent"


def test_individually_valid_blocks_can_still_be_jointly_impossible(uncertain):
    """The assembled joint matrix is admitted, not the blocks one at a time."""
    observation = np.array(uncertain["observations"]["covariance"]["matrix"])
    geometry = np.array(uncertain["constraint"]["geometry_uncertainty"]["covariance"]["matrix"])
    assert np.linalg.eigvalsh(observation)[0] > 0 and np.linalg.eigvalsh(geometry)[0] > 0
    limit = math.sqrt(observation[0, 0] * geometry[2, 2])
    uncertain["observation_geometry_cross_covariance"]["matrix"][0][2] = 4 * limit
    with pytest.raises(GTERefusal) as caught:
        project_request_v2(uncertain)
    assert caught.value.code == "input_covariance"
    # A correlation the joint matrix can carry is accepted and transported.
    uncertain["observation_geometry_cross_covariance"]["matrix"][0][2] = 0.3 * limit
    result = project_request_v2(uncertain)
    cross = np.array(result["uncertainty"]["radial_covariance_terms"]["cross"])
    assert np.any(np.abs(cross) > 0)


@pytest.mark.parametrize(("field", "value", "reason"), [
    ("max_correction_m", 1e-9, "correction_limit_exceeded"),
    ("max_linearization_ratio", 1e-6, "linearization_limit_exceeded"),
    ("max_geometry_relative_sigma", 1e-9, "geometry_uncertainty_limit_exceeded"),
])
def test_policy_holds_keep_the_candidate_and_the_diagnostics(uncertain, field, value, reason):
    uncertain["policy"][field] = value
    result = project_request_v2(uncertain)
    assert result["reconciliation"]["status"] == "held"
    assert result["reconciliation"]["reasons"] == [reason]
    assert result["reconciled_points_m"] is None
    assert result["projected_points_m"]
    assert result["uncertainty"]["radial_joint_covariance"]
    assert result["observed_points_m"] == uncertain["observations"]["points_m"]


def reference_case(center, radius, *, declared_center=None, declared_radius=None,
                   geometry_sigma=1e-3, angles=(0.2, 1.1, 2.4, 4.0)):
    """Observations taken exactly on a known reference circle, no measurement noise."""
    truth = np.array(center) + radius * np.column_stack(
        (np.cos(angles), np.sin(angles))
    )
    samples = len(angles)
    return truth, {
        "schema": "gte.circle-request.v2",
        "observations": {
            "source_id": "reference-circle-trial",
            "observation_ids": [f"point-{index}" for index in range(samples)],
            "time_origin": "2026-04-01T00:00:00Z",
            "time_s": [float(index) for index in range(samples)],
            "points_m": truth.tolist(),
            "coordinate_frame": "bench-plane",
            "quantity_order": ["x", "y"],
            "unit": "m",
            "covariance": {
                "matrix": (1e-8 * np.eye(2 * samples)).tolist(),
                "ordering": "sample-major:x,y", "unit": "m^2",
                "meaning": "joint_observation_covariance",
                "source": "declared acquisition noise",
            },
        },
        "constraint": {
            "constraint_id": "reference-circle", "version": "2", "kind": "circle",
            "metric": "euclidean", "coordinate_frame": "bench-plane",
            "center_m": list(declared_center if declared_center is not None else center),
            "radius_m": float(declared_radius if declared_radius is not None else radius),
            "valid_time_s": [0.0, 100.0],
            "geometry_uncertainty": {
                "kind": "declared_joint_gaussian",
                "parameter_order": ["center_x", "center_y", "radius"],
                "unit": "m",
                "covariance": {
                    "matrix": (geometry_sigma**2 * np.eye(3)).tolist(),
                    "ordering": "geometry:center_x,center_y,radius", "unit": "m^2",
                    "meaning": "geometry_parameter_covariance",
                    "source": "declared estimate covariance",
                },
                "estimation_basis": "empirical_estimate",
                "reference": "independently declared reference circle for this trial",
            },
        },
        "observation_geometry_cross_covariance": {
            "matrix": np.zeros((2 * samples, 3)).tolist(),
            "ordering": "rows:sample-major:x,y|columns:geometry:center_x,center_y,radius",
            "unit": "m^2", "meaning": "observation_geometry_cross_covariance",
            "source": "declared independent",
        },
        "policy": {"max_correction_m": 1.0, "max_linearization_ratio": 0.5,
                   "max_geometry_relative_sigma": 0.5},
    }


def reference_error(result, truth):
    candidate = np.array(result["projected_points_m"])
    normals = np.array(result["uncertainty"]["normal_bases"])
    sigma = np.sqrt(np.diag(np.array(result["uncertainty"]["radial_joint_covariance"])))
    return np.einsum("ia,ia->i", candidate - truth, normals) / sigma


@pytest.mark.parametrize(("declared_center", "declared_radius"), [
    ((0.02, 0.0), None),
    (None, 1.03),
    ((-0.015, 0.011), 0.985),
])
def test_wrong_declared_geometry_is_visible_only_against_an_independent_reference(
    declared_center, declared_radius
):
    """A zero post-projection residual cannot distinguish right from wrong geometry."""
    truth, request = reference_case(
        (0.0, 0.0), 1.0, declared_center=declared_center, declared_radius=declared_radius
    )
    wrong = project_request_v2(request)
    _, correct_request = reference_case((0.0, 0.0), 1.0)
    correct = project_request_v2(correct_request)
    for result in (wrong, correct):
        np.testing.assert_allclose(result["diagnostics"]["radial_residual_after_m"], 0.0,
                                   atol=1e-15)
    residuals = np.array(wrong["diagnostics"]["normalized_radial_residual"], dtype=float)
    errors = reference_error(wrong, truth)
    assert max(abs(value) for value in correct["diagnostics"]["normalized_radial_residual"]) < 1e-6
    assert np.max(np.abs(reference_error(correct, truth))) < 1e-9
    # A wrong constraint is detected in aggregate. An individual sample can
    # still look consistent, so no per-sample threshold is claimed.
    for scores in (residuals, errors):
        assert math.sqrt(float(np.mean(scores**2))) > 5.0
        assert np.max(np.abs(scores)) > 10.0


def test_excessive_correction_is_held_while_the_geometry_stays_declared():
    truth, request = reference_case((0.0, 0.0), 1.0, declared_radius=1.2)
    request["policy"]["max_correction_m"] = 0.05
    result = project_request_v2(request)
    assert result["reconciliation"]["reasons"] == ["correction_limit_exceeded"]
    assert max(result["diagnostics"]["correction_norm_m"]) == pytest.approx(0.2, abs=1e-12)
    # Holding by policy is not a model check: the residual diagnostic is.
    assert min(abs(value) for value in result["diagnostics"]["normalized_radial_residual"]) > 100


def test_antipodal_arcs_leave_the_arc_covariance_unset(uncertain):
    samples = 2
    uncertain["observations"]["points_m"] = [[0.2624, -0.0071], [-0.2376, -0.0071]]
    uncertain["observations"]["observation_ids"] = ["a", "b"]
    uncertain["observations"]["time_s"] = [0.0, 1.0]
    uncertain["observations"]["covariance"]["matrix"] = (1e-8 * np.eye(4)).tolist()
    uncertain["observation_geometry_cross_covariance"]["matrix"] = \
        np.zeros((2 * samples, 3)).tolist()
    uncertain["constraint"]["center_m"] = [0.0124, -0.0071]
    uncertain["constraint"]["radius_m"] = 0.25
    result = project_request_v2(uncertain)
    assert result["geodesic_steps"]["ambiguous"] == [True]
    assert result["geodesic_steps"]["signed_arc_m"] == [None]
    assert result["geodesic_steps"]["signed_arc_sigma_m"] == [None]
    assert result["uncertainty"]["signed_arc_joint_covariance"] == [[None]]
    json.dumps(result, allow_nan=False)


def test_single_snapshot_has_no_arcs_and_keeps_joint_shapes(uncertain):
    observations = uncertain["observations"]
    for name in ("observation_ids", "time_s", "points_m"):
        observations[name] = observations[name][:1]
    observations["covariance"]["matrix"] = (1e-8 * np.eye(2)).tolist()
    uncertain["observation_geometry_cross_covariance"]["matrix"] = np.zeros((2, 3)).tolist()
    result = project_request_v2(uncertain)
    assert result["geodesic_steps"]["signed_arc_m"] == []
    assert result["uncertainty"]["signed_arc_joint_covariance"] == []
    assert np.shape(result["uncertainty"]["tangent_joint_covariance"]) == (1, 1)
    assert np.shape(result["uncertainty"]["radial_joint_covariance"]) == (1, 1)
    assert np.shape(result["diagnostics"]["geometry_jacobians"]) == (1, 2, 3)


def test_versions_stay_separate_across_the_adapter(uncertain):
    v1_request = json.loads((ROOT / "examples/circle.json").read_text())
    envelope = {"schema": "ciw.adapter-request.v1", "operation_id": OPERATION_ID_V2,
                "inputs": uncertain}
    assert respond(envelope)["data"] == project_request_v2(uncertain)
    envelope["inputs"] = v1_request
    assert respond(envelope)["refusal"]["code"] == "input_schema"
    envelope["operation_id"] = "gte.project-circle.v1"
    assert respond(envelope)["data"] == project_request(v1_request)
    envelope["inputs"] = uncertain
    assert respond(envelope)["refusal"]["code"] == "input_schema"
    envelope["operation_id"] = "gte.project-circle.v3"
    assert respond(envelope)["refusal"]["code"] == "operation_unavailable"


def test_cli_selects_the_operation_from_the_declared_request_schema(tmp_path):
    environment = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    target = tmp_path / "result.json"
    for fixture, schema in (("examples/circle.json", "gte.circle-result.v1"),
                            ("examples/circle-uncertain.json", "gte.circle-result.v2")):
        completed = subprocess.run(
            [sys.executable, "-m", "geodesic_telemetry", "project", str(ROOT / fixture),
             "--output", str(target)],
            capture_output=True, env=environment,
        )
        assert completed.returncode == 0, completed.stderr
        assert json.loads(target.read_text())["data"]["schema"] == schema
