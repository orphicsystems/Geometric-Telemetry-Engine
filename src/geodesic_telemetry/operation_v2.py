"""Circle projection under declared uncertain geometry.

``gte.project-circle.v2`` keeps every rule of the v1 reference operation and
replaces one declaration: the circle's center and radius carry an explicitly
declared joint covariance instead of the ``fixed_exact`` string. Geometry
parameters are ordered ``[center_x, center_y, radius]`` in metres. The declared
uncertainty is transported jointly with the observations, so the three shared
geometry parameters stay correlated across every sample. It is a declaration
about the constraint, not a measurement of it, and not a posterior.
"""
from __future__ import annotations

from copy import deepcopy
import math

import numpy as np

from .geometry import (
    GEOMETRY_PARAMETER_ORDER, circle_angular_rows, circle_geometry_jacobians,
    circle_tangent_bases, covariance_term_decomposition, cross_map_covariance,
    directional_rows, joint_offset_covariances, joint_sensitivity,
    propagate_linear_map, radial_residual_rows, signed_arc_displacements,
    signed_arc_rows, validate_covariance,
)
from .operation import (
    GTERefusal, _admit_covariance, _array, _number, _object, _require, _text,
    _validate_constraint, _validate_correction_policy, _validate_observations,
)

OPERATION_ID_V2 = "gte.project-circle.v2"
REQUEST_SCHEMA_V2 = "gte.circle-request.v2"
RESULT_SCHEMA_V2 = "gte.circle-result.v2"

GEOMETRY_ORDERING = "geometry:center_x,center_y,radius"
JOINT_ORDERING = "sample-major:x,y|geometry:center_x,center_y,radius"
CROSS_ORDERING = "rows:sample-major:x,y|columns:geometry:center_x,center_y,radius"
ESTIMATION_BASES = ("declared_exact_synthetic", "empirical_estimate")
UNCERTAINTY_FIELDS = {
    "kind", "parameter_order", "unit", "covariance", "estimation_basis", "reference",
}
COVARIANCE_FIELDS = {"matrix", "ordering", "unit", "meaning", "source"}
POLICY_FIELDS = {
    "max_correction_m", "max_linearization_ratio", "max_geometry_relative_sigma",
}


def assemble_joint_covariance(
    observation: np.ndarray, geometry: np.ndarray, cross: np.ndarray
) -> np.ndarray:
    """Assemble the ``(2N+3)`` joint matrix in the declared joint ordering.

    The observation block, the ``3 x 3`` geometry block and the ``2N x 3``
    cross block are declared separately so that each keeps its own recorded
    source, and are combined here without modification. Admitting the assembled
    matrix is what rejects a pair of individually valid blocks joined by an
    impossible correlation; no block is rescaled to make the joint fit.
    """
    dimension = len(observation)
    joint = np.zeros((dimension + 3, dimension + 3))
    joint[:dimension, :dimension] = observation
    joint[:dimension, dimension:] = cross
    joint[dimension:, :dimension] = cross.T
    joint[dimension:, dimension:] = geometry
    return joint


def _validate_declared_covariance(value, shape: tuple[int, ...], ordering: str,
                                  meaning: str, name: str) -> np.ndarray:
    block = _object(value, COVARIANCE_FIELDS, name)
    _require(block["ordering"] == ordering, "input_order", f"{name} must use {ordering}")
    _require(block["unit"] == "m^2", "input_unit", f"{name} unit must be m^2")
    _require(block["meaning"] == meaning, "input_covariance",
             f"{name} must declare meaning {meaning}")
    _text(block["source"], f"{name}.source")
    return _array(block["matrix"], shape, f"{name}.matrix")


def _validate_geometry_uncertainty(value) -> tuple[dict, np.ndarray]:
    """Validate the declared geometry uncertainty and return its 3x3 block."""
    _require(isinstance(value, dict), "unsupported_uncertainty",
             "This operation requires a declared geometry uncertainty object; "
             "fixed exact geometry remains gte.project-circle.v1")
    declaration = _object(value, UNCERTAINTY_FIELDS, "geometry_uncertainty")
    _require(declaration["kind"] == "declared_joint_gaussian", "unsupported_uncertainty",
             "Only a declared joint Gaussian geometry uncertainty is supported")
    _require(declaration["parameter_order"] == list(GEOMETRY_PARAMETER_ORDER), "input_order",
             f"Geometry parameter order must be {list(GEOMETRY_PARAMETER_ORDER)}")
    _require(declaration["unit"] == "m", "input_unit",
             "Geometry parameters must be declared in metres")
    _require(declaration["estimation_basis"] in ESTIMATION_BASES, "input_schema",
             f"estimation_basis must be one of {sorted(ESTIMATION_BASES)}")
    _text(declaration["reference"], "geometry_uncertainty.reference")
    matrix = _validate_declared_covariance(
        declaration["covariance"], (3, 3), GEOMETRY_ORDERING,
        "geometry_parameter_covariance", "geometry_uncertainty.covariance",
    )
    return declaration, matrix


def validate_request_v2(request: dict) -> dict:
    """Validate a declared uncertain-geometry request and detach every input.

    Nothing is converted, completed or assumed independent. A missing cross
    block is a refusal, not zero correlation; an exactly zero cross block is
    the explicit independence declaration. ``estimation_basis`` must agree with
    the declared numbers, so a deliberately exact synthetic circle cannot be
    presented as an empirical estimate of a physical one, or the reverse.
    """
    _object(request, {"schema", "observations", "constraint",
                      "observation_geometry_cross_covariance", "policy"}, "request")
    _require(request["schema"] == REQUEST_SCHEMA_V2, "input_schema", "Unsupported request schema")
    frame, count, time, observation = _validate_observations(request["observations"])
    constraint = _validate_constraint(request["constraint"], frame, time)
    declaration, geometry = _validate_geometry_uncertainty(constraint["geometry_uncertainty"])
    cross = _validate_declared_covariance(
        request["observation_geometry_cross_covariance"], (2 * count, 3), CROSS_ORDERING,
        "observation_geometry_cross_covariance", "observation_geometry_cross_covariance",
    )
    if declaration["estimation_basis"] == "declared_exact_synthetic":
        _require(not np.any(geometry) and not np.any(cross), "geometry_uncertainty_inconsistent",
                 "A declared exact synthetic circle requires an exactly zero geometry "
                 "covariance and an exactly zero observation/geometry cross-covariance")
    else:
        _require(bool(np.any(np.diag(geometry) > 0)), "geometry_uncertainty_inconsistent",
                 "An empirical geometry estimate must declare nonzero parameter variance; "
                 "declare declared_exact_synthetic for a deliberately exact circle")
    _admit_covariance(assemble_joint_covariance(observation, geometry, cross), 2 * count + 3)
    policy = _object(request["policy"], POLICY_FIELDS, "policy")
    _validate_correction_policy(policy)
    _require(_number(policy["max_geometry_relative_sigma"], "max_geometry_relative_sigma") >= 0,
             "input_policy", "Geometry uncertainty limit must be nonnegative")
    return deepcopy(request)


def _nullable(values) -> list:
    return [None if not math.isfinite(float(value)) else float(value) for value in values]


def _nullable_matrix(matrix) -> list:
    return [_nullable(row) for row in np.asarray(matrix)]


def _shared_fraction(terms, total) -> float | None:
    """Share of a propagated variance carried by the declared geometry.

    ``terms`` is an observation/geometry/cross decomposition of ``total``. The
    geometry term has rank at most three however many samples are collected, so
    this share does not fall as the batch grows.
    """
    trace = float(np.trace(total))
    return float(np.trace(terms[1]) / trace) if trace > 0 else None


def _arc_covariance(joint, observation_jacobians, tangents, arcs, ambiguous, radius):
    """Return adjacent signed arc covariance, unset where the arc is ambiguous.

    An antipodal pair has two equal shortest arcs, so the radius sensitivity of
    that arc has no determined sign. Its row and column stay unset instead of
    taking a branch; the remaining arcs keep their joint block.
    """
    pairs = len(arcs)
    covariance = np.full((pairs, pairs), np.nan)
    retained = ~ambiguous
    if pairs and bool(np.any(retained)):
        rows = signed_arc_rows(
            circle_angular_rows(observation_jacobians, tangents), arcs / radius
        )
        covariance[np.ix_(retained, retained)] = propagate_linear_map(joint, rows[retained])
    return covariance


def project_request_v2(request: dict) -> dict:
    """Project onto a declared circle whose parameters are themselves uncertain."""
    request = validate_request_v2(request)
    observations, constraint = request["observations"], request["constraint"]
    policy, declaration = request["policy"], constraint["geometry_uncertainty"]
    cross_declaration = request["observation_geometry_cross_covariance"]
    count = len(observations["time_s"])
    points = np.array(observations["points_m"], dtype=float)
    center = np.array(constraint["center_m"], dtype=float)
    radius = float(constraint["radius_m"])
    supplied = assemble_joint_covariance(
        np.array(observations["covariance"]["matrix"], dtype=float),
        np.array(declaration["covariance"]["matrix"], dtype=float),
        np.array(cross_declaration["matrix"], dtype=float),
    )
    try:
        joint = validate_covariance(supplied, dimension=2 * count + 3)
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            projected, observation_jacobians, geometry_jacobians = circle_geometry_jacobians(
                points, center, radius
            )
            sensitivity = joint_sensitivity(observation_jacobians, geometry_jacobians)
            tangents = circle_tangent_bases(projected, center, radius)
            # The outward radial unit vector, exactly orthonormal to the tangent used.
            normals = np.column_stack((tangents[:, 1], -tangents[:, 0]))
            tangent_rows = directional_rows(sensitivity, tangents)
            normal_rows = directional_rows(sensitivity, normals)
            tangent_covariance = propagate_linear_map(joint, tangent_rows)
            radial_covariance = propagate_linear_map(joint, normal_rows)
            tangent_radial = cross_map_covariance(joint, tangent_rows, normal_rows)
            ambient_covariance = propagate_linear_map(joint, sensitivity.reshape(2 * count, -1))
            tangent_terms = covariance_term_decomposition(joint, tangent_rows, 2 * count)
            radial_terms = covariance_term_decomposition(joint, normal_rows, 2 * count)
            observation_term, geometry_term, cross_term = tangent_terms
            residual_covariance = propagate_linear_map(joint, radial_residual_rows(normals))
            arcs, ambiguous = signed_arc_displacements(projected, center, radius)
            arc_covariance = _arc_covariance(
                joint, observation_jacobians, tangents, arcs, ambiguous, radius
            )
            offsets = points - center
            distances = np.hypot(offsets[:, 0], offsets[:, 1])
            residual_before = distances - radius
            projected_offsets = projected - center
            residual_after = np.hypot(projected_offsets[:, 0], projected_offsets[:, 1]) - radius
            corrections = projected - points
            norms = np.hypot(corrections[:, 0], corrections[:, 1])
            offset_sigma = np.array([
                math.sqrt(float(np.linalg.eigvalsh(block)[-1]))
                for block in joint_offset_covariances(joint, count)
            ])
            ratios = offset_sigma / distances
            center_sigma = math.sqrt(float(np.linalg.eigvalsh(
                joint[2 * count:2 * count + 2, 2 * count:2 * count + 2])[-1]))
            radius_sigma = math.sqrt(float(joint[2 * count + 2, 2 * count + 2]))
            geometry_relative = max(center_sigma, radius_sigma) / radius
            bilinear = (radius_sigma / radius) * ratios
    except (ValueError, FloatingPointError, np.linalg.LinAlgError, OverflowError) as exc:
        raise GTERefusal("numeric_geometry", str(exc)) from exc
    for array in (projected, observation_jacobians, geometry_jacobians, tangents, normals,
                  tangent_covariance, radial_covariance, tangent_radial, ambient_covariance,
                  *tangent_terms, *radial_terms, residual_covariance,
                  residual_before, residual_after, corrections, norms, ratios,
                  offset_sigma, bilinear):
        _require(bool(np.isfinite(array).all()), "numeric_nonfinite",
                 "Computation produced nonfinite values")
    residual_sigma = np.sqrt(np.diag(residual_covariance))
    normalized = [
        None if not sigma > 0 else float(residual / sigma)
        for residual, sigma in zip(residual_before, residual_sigma)
    ]
    reasons = []
    if np.any(norms > policy["max_correction_m"]):
        reasons.append("correction_limit_exceeded")
    if np.any(ratios > policy["max_linearization_ratio"]):
        reasons.append("linearization_limit_exceeded")
    if geometry_relative > policy["max_geometry_relative_sigma"]:
        reasons.append("geometry_uncertainty_limit_exceeded")
    eligible = not reasons
    observed = [value for value in normalized if value is not None]
    return {
        "schema": RESULT_SCHEMA_V2,
        "method": "euclidean-nearest-circle-projection-uncertain-geometry-v2",
        "source_id": observations["source_id"],
        "source_observation_ids": observations["observation_ids"],
        "time_s": observations["time_s"], "time_origin": observations["time_origin"],
        "coordinate_frame": observations["coordinate_frame"],
        "observed_points_m": observations["points_m"],
        "projected_points_m": projected.tolist(),
        "reconciled_points_m": projected.tolist() if eligible else None,
        "constraint": constraint, "policy": policy,
        "diagnostics": {
            "radial_residual_before_m": residual_before.tolist(),
            "radial_residual_after_m": residual_after.tolist(),
            "normalized_radial_residual": normalized,
            "radial_residual_sigma_m": residual_sigma.tolist(),
            "radial_residual_joint_covariance": residual_covariance.tolist(),
            "correction_vectors_m": corrections.tolist(), "correction_norm_m": norms.tolist(),
            "jacobians": observation_jacobians.tolist(),
            "geometry_jacobians": geometry_jacobians.tolist(),
            "geometry_parameter_order": list(GEOMETRY_PARAMETER_ORDER),
            "offset_sigma_m": offset_sigma.tolist(),
            "linearization_ratio": ratios.tolist(),
            "center_relative_sigma": center_sigma / radius,
            "radius_relative_sigma": radius_sigma / radius,
            "geometry_relative_sigma": geometry_relative,
            "bilinear_ratio": bilinear.tolist(),
            "residual_consistency_meaning":
                "pre_projection_residual_against_declared_model_not_verification",
        },
        "uncertainty": {
            "method": "first-order-joint-observation-geometry-projection",
            "observation_covariance": observations["covariance"]["matrix"],
            "geometry_covariance": declaration["covariance"]["matrix"],
            "observation_geometry_cross_covariance": cross_declaration["matrix"],
            "joint_ordering": JOINT_ORDERING,
            "joint_assembly":
                "joint[:2N,:2N]=observation, joint[:2N,2N:]=cross, "
                "joint[2N:,:2N]=cross.T, joint[2N:,2N:]=geometry",
            "tangent_joint_covariance": tangent_covariance.tolist(),
            "radial_joint_covariance": radial_covariance.tolist(),
            "tangent_radial_cross_covariance": tangent_radial.tolist(),
            "tangent_covariance_terms": {
                "observation": observation_term.tolist(),
                "geometry": geometry_term.tolist(),
                "cross": cross_term.tolist(),
                "meaning": "observation_plus_geometry_plus_cross_equals_tangent_joint_covariance",
            },
            "radial_covariance_terms": {
                "observation": radial_terms[0].tolist(),
                "geometry": radial_terms[1].tolist(),
                "cross": radial_terms[2].tolist(),
                "meaning": "observation_plus_geometry_plus_cross_equals_radial_joint_covariance",
            },
            "ambient_joint_covariance": ambient_covariance.tolist(),
            "signed_arc_joint_covariance": _nullable_matrix(arc_covariance),
            "tangent_bases": tangents.tolist(), "normal_bases": normals.tolist(),
            "reference_points_m": projected.tolist(),
            "ordering": "sample-major:arc_length", "radial_ordering": "sample-major:radial",
            "ambient_ordering": "sample-major:x,y",
            "arc_ordering": "adjacent-pair-major:signed_arc",
            "unit": "m^2", "coordinate_frame": observations["coordinate_frame"],
            "sources": {
                "observations": observations["covariance"]["source"],
                "geometry": declaration["covariance"]["source"],
                "observation_geometry_cross": cross_declaration["source"],
            },
            "geometry_uncertainty": {
                "kind": declaration["kind"],
                "estimation_basis": declaration["estimation_basis"],
                "parameter_order": declaration["parameter_order"],
                "reference": declaration["reference"],
            },
            "limitations": ["first_order_local_only", "not_bayesian_posterior",
                            "geometry_uncertainty_declared_not_validated",
                            "ambient_covariance_retains_normal_direction",
                            "shared_geometry_terms_do_not_average_down",
                            "no_physical_accuracy_claim"],
        },
        "geodesic_steps": {
            "signed_arc_m": [None if flag else float(arc) for arc, flag in zip(arcs, ambiguous)],
            "signed_arc_sigma_m": _nullable(np.sqrt(np.diag(arc_covariance))),
            "ambiguous": ambiguous.tolist(),
            "meaning": "shortest_arcs_not_physical_trajectory",
        },
        "reconciliation": {"status": "eligible" if eligible else "held", "reasons": reasons,
                           "scope": "declared_geometric_policy_only"},
        "self_checks": {
            "max_circle_residual_m": float(np.max(np.abs(residual_after))),
            "max_tangent_covariance_asymmetry_m2":
                float(np.max(np.abs(tangent_covariance - tangent_covariance.T))),
            "max_radial_covariance_asymmetry_m2":
                float(np.max(np.abs(radial_covariance - radial_covariance.T))),
            "max_tangent_term_decomposition_residual_m2": float(np.max(np.abs(
                observation_term + geometry_term + cross_term - tangent_covariance))),
            "shared_geometry_tangent_variance_fraction":
                _shared_fraction(tangent_terms, tangent_covariance),
            "shared_geometry_radial_variance_fraction":
                _shared_fraction(radial_terms, radial_covariance),
            "max_radial_term_decomposition_residual_m2": float(np.max(np.abs(
                radial_terms[0] + radial_terms[1] + radial_terms[2] - radial_covariance))),
            "ambient_covariance_rank": int(np.linalg.matrix_rank(ambient_covariance)),
            "max_absolute_normalized_radial_residual":
                max(abs(value) for value in observed) if observed else None,
            "interpretation": "numerical_diagnostics_not_independent_verification",
        },
    }
