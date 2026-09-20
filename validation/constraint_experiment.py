"""Reproducible constraint experiment for `gte.project-circle.v2`.

The experiment asks one question: when the declared circle is an *estimate*
with its own covariance, does the operation's first-order uncertainty describe
the candidate's error against an independent reference?

The reference here is a declared synthetic circle, not an acquired physical
artefact. Nothing in this repository has measured a bench, a rotary mechanism
or any other physical object; a physical constraint experiment remains
unexercised work. What is genuine is the separation of roles: the geometry is
*estimated* by a least-squares fit to a calibration sample, the reconciled
samples are a disjoint held-out draw, and the comparison uses the reference
circle that neither of them was allowed to see.

Protocol
--------
Per trial, with an independent stream of the seeded generator:

1. Draw ``calibration_samples`` points on the reference circle, perturbed by
   isotropic Gaussian noise of ``calibration_sigma_m``.
2. Fit center and radius by algebraic initialization and Gauss-Newton on the
   geometric distance. Estimate the parameter covariance from the linearized
   normal equations with the fit's own residual variance. This is an empirical
   estimate: it is not told the reference parameters or the true noise scale.
3. Draw a disjoint held-out batch of ``samples`` observations on the reference
   circle with declared observation noise, including a common-mode term shared
   across samples.
4. Declare the observation/geometry cross-covariance as exactly zero. The two
   draws are independent by construction, so this is a stated independence
   declaration rather than a missing term.
5. Run the operation and compare the reconciled candidate with the reference
   point that generated each observation, in the declared local frame.

Residual type and acceptance
----------------------------
The compared quantity is the held-out reference error of the *candidate*,
decomposed as ``(tangential, radial)`` in the declared local frame at each
reference point, standardized by the operation's predicted first-order sigma.
The post-projection radial residual is zero by construction and is never used
as evidence. The pre-projection radial residual is reported separately as a
model-consistency diagnostic.

Reference uncertainty is exactly zero: the reference circle and the generating
angle of each sample are declared, not measured. Samples inside one trial share
the same geometry error and are therefore not independent. The two-sided
acceptance criterion is evaluated on one sample per trial, which gives
independent Bernoulli outcomes, against a normal-approximation interval at the
declared level. Coverage over all samples is reported as a descriptive number
only.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from geodesic_telemetry.operation_v2 import project_request_v2

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "validation" / "constraint-experiment-report.json"
FIXTURE = ROOT / "examples" / "circle-uncertain.json"

REFERENCE_CENTER_M = (0.012400, -0.007100)
REFERENCE_RADIUS_M = 0.250000
CALIBRATION_SAMPLES = 24
CALIBRATION_SIGMA_M = 4.0e-4
OBSERVATION_SIGMA_M = 5.0e-4
COMMON_MODE_SIGMA_M = 2.0e-4
SAMPLES = 6
COVERAGE_LEVEL = 0.95
COVERAGE_Z = 1.959963984540054
ACCEPTANCE_Z = 2.5758293035489004
WRONG_CENTER_OFFSET_M = 3.0e-3
WRONG_RADIUS_OFFSET_M = 2.0e-3
# Each arm declares a center offset and a radius offset against the fitted estimate.
ARMS = {
    "declared_estimate": (0.0, 0.0),
    "wrong_center": (WRONG_CENTER_OFFSET_M, 0.0),
    "wrong_radius": (0.0, WRONG_RADIUS_OFFSET_M),
}


def fit_circle(points: np.ndarray) -> tuple[np.ndarray, float, np.ndarray, float]:
    """Least-squares circle fit returning center, radius, covariance and sigma.

    Algebraic initialization followed by Gauss-Newton on the geometric
    distance. The parameter covariance is ``sigma^2 (A.T A)^-1`` in the order
    ``[center_x, center_y, radius]``, with ``sigma^2`` the fit's own residual
    variance on ``len(points) - 3`` degrees of freedom. The reference geometry
    and the true noise scale are not used.
    """
    design = np.column_stack((2 * points, np.ones(len(points))))
    solution, *_ = np.linalg.lstsq(design, np.sum(points**2, axis=1), rcond=None)
    center = solution[:2]
    radius = math.sqrt(float(solution[2] + center @ center))
    for _ in range(64):
        offsets = points - center
        distances = np.hypot(offsets[:, 0], offsets[:, 1])
        unit = offsets / distances[:, None]
        jacobian = np.column_stack((-unit, -np.ones(len(points))))
        step, *_ = np.linalg.lstsq(jacobian, -(distances - radius), rcond=None)
        center, radius = center + step[:2], radius + step[2]
        if np.max(np.abs(step)) < 1e-15 * max(radius, 1.0):
            break
    offsets = points - center
    distances = np.hypot(offsets[:, 0], offsets[:, 1])
    unit = offsets / distances[:, None]
    jacobian = np.column_stack((-unit, -np.ones(len(points))))
    residuals = distances - radius
    variance = float(residuals @ residuals) / (len(points) - 3)
    covariance = variance * np.linalg.inv(jacobian.T @ jacobian)
    return center, float(radius), 0.5 * (covariance + covariance.T), math.sqrt(variance)


def observation_covariance(samples: int) -> np.ndarray:
    """Independent per-sample noise plus a common mode shared by every sample.

    The common-mode block is what a rigid mount or a shared acquisition offset
    contributes. It keeps real cross-sample correlations in the fixture instead
    of a diagonal matrix that would make the joint transport trivial.
    """
    common = np.tile(np.eye(2), (samples, 1))
    return (OBSERVATION_SIGMA_M**2 * np.eye(2 * samples)
            + COMMON_MODE_SIGMA_M**2 * common @ common.T)


def draw_trial(generator: np.random.Generator, samples: int) -> dict:
    """Draw one calibration fit and one disjoint held-out observation batch."""
    reference_center = np.array(REFERENCE_CENTER_M)
    calibration_angles = generator.uniform(0.0, 2 * math.pi, CALIBRATION_SAMPLES)
    calibration = reference_center + REFERENCE_RADIUS_M * np.column_stack(
        (np.cos(calibration_angles), np.sin(calibration_angles))
    ) + generator.normal(0.0, CALIBRATION_SIGMA_M, (CALIBRATION_SAMPLES, 2))
    center, radius, covariance, sigma = fit_circle(calibration)
    angles = np.sort(generator.uniform(0.0, 2 * math.pi, samples))
    truth = reference_center + REFERENCE_RADIUS_M * np.column_stack(
        (np.cos(angles), np.sin(angles))
    )
    matrix = observation_covariance(samples)
    noise = generator.multivariate_normal(np.zeros(2 * samples), matrix, method="cholesky")
    return {
        "calibration": calibration, "center": center, "radius": radius,
        "geometry_covariance": covariance, "fit_sigma_m": sigma,
        "truth": truth, "points": truth + noise.reshape(samples, 2),
        "observation_covariance": matrix,
    }


def build_request(trial: dict, *, center=None, radius=None, reference: str = "") -> dict:
    """Assemble a `gte.circle-request.v2` from a drawn trial."""
    points = trial["points"]
    samples = len(points)
    declared_center = trial["center"] if center is None else np.asarray(center)
    declared_radius = trial["radius"] if radius is None else float(radius)
    return {
        "schema": "gte.circle-request.v2",
        "observations": {
            "source_id": "synthetic-rotary-bench-reference",
            "observation_ids": [f"holdout-{index}" for index in range(samples)],
            "time_origin": "2026-03-02T09:15:00Z",
            "time_s": [round(0.25 * index, 6) for index in range(samples)],
            "points_m": points.tolist(),
            "coordinate_frame": "bench-plane",
            "quantity_order": ["x", "y"],
            "unit": "m",
            "covariance": {
                "matrix": trial["observation_covariance"].tolist(),
                "ordering": "sample-major:x,y",
                "unit": "m^2",
                "meaning": "joint_observation_covariance",
                "source": (
                    f"declared acquisition model: isotropic {OBSERVATION_SIGMA_M} m per "
                    f"coordinate plus a {COMMON_MODE_SIGMA_M} m common mode shared by all samples"
                ),
            },
        },
        "constraint": {
            "constraint_id": "synthetic-rotary-bench-circle",
            "version": "2",
            "kind": "circle",
            "metric": "euclidean",
            "coordinate_frame": "bench-plane",
            "center_m": declared_center.tolist() if hasattr(declared_center, "tolist")
                        else list(declared_center),
            "radius_m": declared_radius,
            "valid_time_s": [0.0, 60.0],
            "geometry_uncertainty": {
                "kind": "declared_joint_gaussian",
                "parameter_order": ["center_x", "center_y", "radius"],
                "unit": "m",
                "covariance": {
                    "matrix": trial["geometry_covariance"].tolist(),
                    "ordering": "geometry:center_x,center_y,radius",
                    "unit": "m^2",
                    "meaning": "geometry_parameter_covariance",
                    "source": (
                        f"Gauss-Newton geometric circle fit to {CALIBRATION_SAMPLES} calibration "
                        f"points; sigma^2 (A^T A)^-1 with fitted residual sigma "
                        f"{trial['fit_sigma_m']:.6e} m on {CALIBRATION_SAMPLES - 3} degrees of freedom"
                    ),
                },
                "estimation_basis": "empirical_estimate",
                "reference": reference or (
                    "estimated from a calibration draw disjoint from these observations; "
                    "the independent reference circle is declared synthetically in "
                    "validation/constraint_experiment.py and was not measured physically"
                ),
            },
        },
        "observation_geometry_cross_covariance": {
            "matrix": np.zeros((2 * samples, 3)).tolist(),
            "ordering": "rows:sample-major:x,y|columns:geometry:center_x,center_y,radius",
            "unit": "m^2",
            "meaning": "observation_geometry_cross_covariance",
            "source": (
                "declared zero: the calibration draw and the held-out acquisition are "
                "independent by construction in this experiment"
            ),
        },
        "policy": {
            "max_correction_m": 0.01,
            "max_linearization_ratio": 0.05,
            "max_geometry_relative_sigma": 0.02,
        },
    }


def reference_errors(result: dict, trial: dict) -> tuple[np.ndarray, np.ndarray]:
    """Standardized held-out reference errors in the declared local frame."""
    candidate = np.array(result["projected_points_m"])
    tangents = np.array(result["uncertainty"]["tangent_bases"])
    normals = np.array(result["uncertainty"]["normal_bases"])
    deviation = candidate - trial["truth"]
    tangential = np.einsum("ia,ia->i", deviation, tangents)
    radial = np.einsum("ia,ia->i", deviation, normals)
    tangent_sigma = np.sqrt(np.diag(np.array(result["uncertainty"]["tangent_joint_covariance"])))
    radial_sigma = np.sqrt(np.diag(np.array(result["uncertainty"]["radial_joint_covariance"])))
    return tangential / tangent_sigma, radial / radial_sigma


def _coverage(scores: np.ndarray) -> dict:
    inside = np.abs(scores) <= COVERAGE_Z
    fraction = float(np.mean(inside))
    half_width = ACCEPTANCE_Z * math.sqrt(
        COVERAGE_LEVEL * (1 - COVERAGE_LEVEL) / max(len(scores), 1)
    )
    return {
        "trials": int(len(scores)),
        "coverage": fraction,
        "accepted_interval": [COVERAGE_LEVEL - half_width, COVERAGE_LEVEL + half_width],
        "accepted": bool(abs(fraction - COVERAGE_LEVEL) <= half_width),
        "rms_standardized_error": float(np.sqrt(np.mean(scores**2))),
    }


def run_experiment(trials: int = 600, seed: int = 20260302, samples: int = SAMPLES) -> dict:
    """Run the declared and the deliberately wrong constraint arms."""
    generator = np.random.default_rng(seed)
    arms = {name: [] for name in ARMS}
    normalized_residuals = {name: [] for name in ARMS}
    held = {name: 0 for name in ARMS}
    for _ in range(trials):
        trial = draw_trial(generator, samples)
        for arm, (center_offset, radius_offset) in ARMS.items():
            request = build_request(
                trial,
                center=trial["center"] + np.array([center_offset, 0.0]),
                radius=trial["radius"] + radius_offset,
            )
            result = project_request_v2(request)
            if result["reconciliation"]["status"] == "held":
                held[arm] += 1
            arms[arm].append(reference_errors(result, trial))
            normalized_residuals[arm].append(
                np.array(result["diagnostics"]["normalized_radial_residual"], dtype=float)
            )
    report = {
        "schema": "gte.constraint-experiment.v1",
        "operation_id": "gte.project-circle.v2",
        "seed": seed, "trials": trials, "samples_per_trial": samples,
        "reference": {
            "kind": "declared_synthetic_circle",
            "center_m": list(REFERENCE_CENTER_M), "radius_m": REFERENCE_RADIUS_M,
            "reference_uncertainty": "exactly zero; the reference is declared, not measured",
            "physically_acquired": False,
        },
        "acquisition": {
            "calibration_samples": CALIBRATION_SAMPLES,
            "calibration_sigma_m": CALIBRATION_SIGMA_M,
            "observation_sigma_m": OBSERVATION_SIGMA_M,
            "common_mode_sigma_m": COMMON_MODE_SIGMA_M,
            "calibration_holdout_independence": "disjoint draws from the same generator stream",
        },
        "residual_type": "held-out reference error of the reconciled candidate, "
                         "standardized by the predicted first-order sigma",
        "acceptance": {
            "level": COVERAGE_LEVEL, "two_sided_z": COVERAGE_Z,
            "interval_z": ACCEPTANCE_Z,
            "independence_basis": "one sample per trial; samples within a trial share the "
                                  "same geometry error and are not independent",
        },
        "arms": {},
    }
    for arm, batches in arms.items():
        tangential = np.array([batch[0] for batch in batches])
        radial = np.array([batch[1] for batch in batches])
        residual = np.array(normalized_residuals[arm])
        report["arms"][arm] = {
            "declared_center_offset_m": ARMS[arm][0],
            "declared_radius_offset_m": ARMS[arm][1],
            "tangential": _coverage(tangential[:, 0]),
            "radial": _coverage(radial[:, 0]),
            "all_sample_tangential_coverage": float(np.mean(np.abs(tangential) <= COVERAGE_Z)),
            "all_sample_radial_coverage": float(np.mean(np.abs(radial) <= COVERAGE_Z)),
            "pre_projection_residual_rms_z": float(np.sqrt(np.mean(residual**2))),
            "held_by_policy": held[arm],
        }
    return report


def expectations(report: dict) -> list[str]:
    """Return the declared expectations this run failed, if any.

    The declared-estimate arm must cover its held-out reference error at the
    stated level in both local directions. Each deliberately wrong arm must
    fail radial coverage: a constraint experiment that cannot detect a wrong
    constraint has not tested anything.
    """
    failures = []
    declared = report["arms"]["declared_estimate"]
    for direction in ("tangential", "radial"):
        if not declared[direction]["accepted"]:
            failures.append(
                f"declared_estimate {direction} coverage "
                f"{declared[direction]['coverage']:.4f} outside "
                f"{declared[direction]['accepted_interval']}"
            )
    for arm in ("wrong_center", "wrong_radius"):
        if report["arms"][arm]["radial"]["accepted"]:
            failures.append(f"{arm} radial coverage was accepted; the wrong constraint was missed")
    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=600)
    parser.add_argument("--seed", type=int, default=20260302)
    parser.add_argument("--write-fixture", action="store_true")
    parser.add_argument("--write-report", action="store_true")
    arguments = parser.parse_args()
    report = run_experiment(trials=arguments.trials, seed=arguments.seed)
    report["failed_expectations"] = expectations(report)
    print(json.dumps(report, indent=2))
    if arguments.write_report:
        REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if arguments.write_fixture:
        trial = draw_trial(np.random.default_rng(arguments.seed), SAMPLES)
        request = build_request(trial)
        project_request_v2(request)
        FIXTURE.write_text(json.dumps(request, indent=2) + "\n", encoding="utf-8")
    for failure in report["failed_expectations"]:
        print(f"FAILED EXPECTATION: {failure}", file=sys.stderr)
    return 1 if report["failed_expectations"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
