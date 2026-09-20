"""Strict, bounded circle telemetry operation. No hidden clock or mutable state."""
from __future__ import annotations

from copy import deepcopy
from datetime import datetime
import math

import numpy as np

from .geometry import (
    circle_tangent_bases, project_circle, propagate_joint_covariance,
    propagate_tangent_covariance, signed_arc_displacements, validate_covariance,
)

OPERATION_ID = "gte.project-circle.v1"
MAX_SAMPLES = 128


class GTERefusal(ValueError):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code

    def to_dict(self) -> dict:
        return {"code": self.code, "message": str(self)}


def _require(condition: bool, code: str, message: str) -> None:
    if not condition:
        raise GTERefusal(code, message)


def _object(value, fields: set[str], name: str) -> dict:
    _require(isinstance(value, dict) and value.keys() == fields, "input_schema",
             f"{name} must declare exactly {sorted(fields)}")
    return value


def _text(value, name: str) -> str:
    _require(isinstance(value, str) and bool(value.strip()) and len(value) <= 512,
             "input_schema", f"{name} must be a nonempty string (at most 512 characters)")
    return value


def _number(value, name: str) -> float:
    _require(type(value) in (int, float), "input_numeric", f"{name} must be a finite number")
    try:
        valid = math.isfinite(value)
    except OverflowError:
        valid = False
    _require(valid, "input_numeric", f"{name} must be a finite number")
    return float(value)


def _array(value, shape: tuple[int, ...], name: str) -> np.ndarray:
    def check(child, dims):
        _require(isinstance(child, list) and len(child) == dims[0], "input_shape",
                 f"{name} must have shape {shape}")
        if len(dims) == 1:
            for item in child:
                _number(item, name)
        else:
            for item in child:
                check(item, dims[1:])
    check(value, shape)
    return np.array(value, dtype=float)


OBSERVATION_FIELDS = {
    "source_id", "observation_ids", "time_origin", "time_s", "points_m",
    "coordinate_frame", "quantity_order", "unit", "covariance",
}
CONSTRAINT_FIELDS = {
    "constraint_id", "version", "kind", "metric", "coordinate_frame", "center_m",
    "radius_m", "valid_time_s", "geometry_uncertainty",
}


def _validate_observations(value) -> tuple[str, int, np.ndarray, np.ndarray]:
    """Validate the observation record shared by every request version.

    Returns the declared frame, sample count, acquisition times and the
    observation covariance block. That block is checked for shape only here:
    a version that also declares geometry uncertainty must admit the assembled
    joint matrix, because a valid block pair can still be jointly invalid.
    """
    obs = _object(value, OBSERVATION_FIELDS, "observations")
    _text(obs["source_id"], "source_id")
    frame = _text(obs["coordinate_frame"], "coordinate_frame")
    _require(obs["quantity_order"] == ["x", "y"], "input_order", "Quantity order must be [x,y]")
    _require(obs["unit"] == "m", "input_unit", "This operation requires metres")
    _text(obs["time_origin"], "time_origin")
    try:
        epoch = datetime.fromisoformat(obs["time_origin"].replace("Z", "+00:00"))
        _require(epoch.tzinfo is not None and epoch.utcoffset() is not None,
                 "input_time", "time_origin must have an explicit UTC offset")
    except ValueError as exc:
        raise GTERefusal("input_time", "time_origin must be a timezone-aware ISO timestamp") from exc
    times = obs["time_s"]
    _require(isinstance(times, list) and 1 <= len(times) <= MAX_SAMPLES,
             "input_shape", f"Require 1..{MAX_SAMPLES} samples")
    n = len(times)
    time = _array(times, (n,), "time_s")
    _require(time[0] >= 0 and bool(np.all(np.diff(time) > 0)),
             "input_time", "Sample times must be nonnegative and strictly increasing")
    _array(obs["points_m"], (n, 2), "points_m")
    ids = obs["observation_ids"]
    _require(isinstance(ids, list) and len(ids) == n, "input_shape", "Require one ID per observation")
    for identity in ids:
        _text(identity, "observation_id")
    _require(len(set(ids)) == n, "input_identity", "Observation IDs must be unique")
    cov = _object(obs["covariance"], {"matrix", "ordering", "unit", "meaning", "source"}, "covariance")
    _require(cov["ordering"] == "sample-major:x,y", "input_order", "Covariance must use sample-major:x,y")
    _require(cov["unit"] == "m^2", "input_unit", "Covariance unit must be m^2")
    _require(cov["meaning"] == "joint_observation_covariance", "input_covariance",
             "Require an explicitly declared joint observation covariance")
    _text(cov["source"], "covariance.source")
    return frame, n, time, _array(cov["matrix"], (2*n, 2*n), "covariance.matrix")


def _validate_constraint(value, frame: str, time: np.ndarray) -> dict:
    """Validate the declared circle apart from its uncertainty declaration.

    Each request version owns the ``geometry_uncertainty`` rule: v1 accepts the
    ``fixed_exact`` string only, and a later version declares parameters,
    ordering and covariance instead of widening that string.
    """
    con = _object(value, CONSTRAINT_FIELDS, "constraint")
    _text(con["constraint_id"], "constraint_id")
    _text(con["version"], "constraint.version")
    _require(con["kind"] == "circle" and con["metric"] == "euclidean",
             "unsupported_geometry", "Only a circle with declared Euclidean ambient metric is supported")
    _require(con["coordinate_frame"] == frame, "input_frame", "Observation and constraint frames must match")
    _array(con["center_m"], (2,), "center_m")
    _require(_number(con["radius_m"], "radius_m") > 0, "input_geometry", "Radius must be positive")
    start, end = _array(con["valid_time_s"], (2,), "valid_time_s")
    _require(start < end, "input_time", "Constraint validity must be a nonempty half-open interval")
    _require(bool(np.all((time >= start) & (time < end))), "constraint_not_valid",
             "Constraint must be valid at every acquisition time in [from,to)")
    return con


def _validate_correction_policy(policy: dict) -> None:
    """Validate the correction and linearization limits shared by all versions."""
    _require(_number(policy["max_correction_m"], "max_correction_m") >= 0,
             "input_policy", "Correction limit must be nonnegative")
    _require(_number(policy["max_linearization_ratio"], "max_linearization_ratio") > 0,
             "input_policy", "Linearization ratio limit must be positive")


def _admit_covariance(matrix: np.ndarray, dimension: int) -> np.ndarray:
    """Admit a declared covariance without repairing it."""
    try:
        return validate_covariance(matrix, dimension=dimension)
    except (ValueError, np.linalg.LinAlgError) as exc:
        raise GTERefusal("input_covariance", str(exc)) from exc


def validate_request(request: dict) -> dict:
    """Validate and detach inputs without converting units or inferring uncertainty."""
    _object(request, {"schema", "observations", "constraint", "policy"}, "request")
    _require(request["schema"] == "gte.circle-request.v1", "input_schema", "Unsupported request schema")
    frame, n, time, matrix = _validate_observations(request["observations"])
    _admit_covariance(matrix, 2*n)
    con = _validate_constraint(request["constraint"], frame, time)
    _require(con["geometry_uncertainty"] == "fixed_exact", "unsupported_uncertainty",
             "This reference requires fixed exact geometry; uncertain geometry must not be silently discarded")
    policy = _object(request["policy"], {"max_correction_m", "max_linearization_ratio"}, "policy")
    _validate_correction_policy(policy)
    return deepcopy(request)


def project_request(request: dict) -> dict:
    request = validate_request(request)
    obs, con, policy = request["observations"], request["constraint"], request["policy"]
    points, center = np.array(obs["points_m"], dtype=float), np.array(con["center_m"], dtype=float)
    radius, covariance = float(con["radius_m"]), np.array(obs["covariance"]["matrix"], dtype=float)
    try:
        covariance = validate_covariance(covariance, dimension=2*len(points))
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            projected, jacobians = project_circle(points, center, radius)
            bases = circle_tangent_bases(projected, center, radius)
            tangent_cov = propagate_tangent_covariance(covariance, jacobians, bases)
            ambient_cov = propagate_joint_covariance(covariance, jacobians)
            arcs, ambiguous = signed_arc_displacements(projected, center, radius)
            offsets = points-center
            distances = np.hypot(offsets[:, 0], offsets[:, 1])
            residual_before = distances - radius
            projected_offsets = projected-center
            residual_after = np.hypot(projected_offsets[:, 0], projected_offsets[:, 1]) - radius
            corrections = projected-points
            norms = np.hypot(corrections[:, 0], corrections[:, 1])
            ratios = np.array([
                math.sqrt(float(np.linalg.eigvalsh(covariance[2*i:2*i+2, 2*i:2*i+2])[-1])) / distance
                for i, distance in enumerate(distances)
            ])
    except (ValueError, FloatingPointError, np.linalg.LinAlgError, OverflowError) as exc:
        raise GTERefusal("numeric_geometry", str(exc)) from exc
    for array in (projected, jacobians, bases, tangent_cov, ambient_cov,
                  residual_before, residual_after, corrections, norms, ratios):
        _require(bool(np.isfinite(array).all()), "numeric_nonfinite", "Computation produced nonfinite values")
    reasons = []
    if np.any(norms > policy["max_correction_m"]):
        reasons.append("correction_limit_exceeded")
    if np.any(ratios > policy["max_linearization_ratio"]):
        reasons.append("linearization_limit_exceeded")
    eligible = not reasons
    return {
        "schema": "gte.circle-result.v1",
        "method": "euclidean-nearest-circle-projection-v1",
        "source_id": obs["source_id"],
        "source_observation_ids": obs["observation_ids"],
        "time_s": obs["time_s"], "time_origin": obs["time_origin"],
        "coordinate_frame": obs["coordinate_frame"],
        "observed_points_m": obs["points_m"],
        "projected_points_m": projected.tolist(),
        "reconciled_points_m": projected.tolist() if eligible else None,
        "constraint": con, "policy": policy,
        "diagnostics": {
            "radial_residual_before_m": residual_before.tolist(),
            "radial_residual_after_m": residual_after.tolist(),
            "correction_vectors_m": corrections.tolist(), "correction_norm_m": norms.tolist(),
            "jacobians": jacobians.tolist(), "linearization_ratio": ratios.tolist(),
        },
        "uncertainty": {
            "method": "first-order-deterministic-projection",
            "input_joint_covariance": obs["covariance"]["matrix"],
            "tangent_joint_covariance": tangent_cov.tolist(),
            "ambient_joint_covariance": ambient_cov.tolist(),
            "tangent_bases": bases.tolist(), "reference_points_m": projected.tolist(),
            "ordering": "sample-major:arc_length", "ambient_ordering": "sample-major:x,y",
            "unit": "m^2", "coordinate_frame": obs["coordinate_frame"],
            "source": obs["covariance"]["source"], "geometry_uncertainty": "fixed_exact",
            "limitations": ["first_order_local_only", "not_bayesian_posterior",
                            "geometry_treated_as_exact", "ambient_covariance_rank_deficient",
                            "no_physical_accuracy_claim"],
        },
        "geodesic_steps": {
            "signed_arc_m": [None if flag else float(arc) for arc, flag in zip(arcs, ambiguous)],
            "ambiguous": ambiguous.tolist(), "meaning": "shortest_arcs_not_physical_trajectory",
        },
        "reconciliation": {"status": "eligible" if eligible else "held", "reasons": reasons,
                           "scope": "declared_geometric_policy_only"},
        "self_checks": {
            "max_circle_residual_m": float(np.max(np.abs(residual_after))),
            "max_tangent_covariance_asymmetry_m2": float(np.max(np.abs(tangent_cov-tangent_cov.T))),
            "interpretation": "numerical_diagnostics_not_independent_verification",
        },
    }
