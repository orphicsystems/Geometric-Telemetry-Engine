"""Euclidean reference-circle geometry and first-order covariance transport.

Coordinates have a common, caller-declared length unit. Covariances have that
unit squared. This module does not infer Earth geometry, datum, time, dynamics,
or a measurement uncertainty model. Covariance ordering is sample-major:
``[x_0, y_0, x_1, y_1, ...]``. Tangents point counterclockwise in the supplied
coordinate frame; intrinsic covariance is in local signed arc-length units.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


FloatArray = NDArray[np.float64]


def _finite_array(value: ArrayLike, name: str) -> FloatArray:
    if np.iscomplexobj(value):
        raise ValueError(f"{name} must contain real values")
    try:
        array = np.asarray(value, dtype=np.float64)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must contain real numeric values") from exc
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array


def _nonnegative_scalar(value: float, name: str) -> float:
    array = _finite_array(value, name)
    if array.ndim != 0 or array < 0:
        raise ValueError(f"{name} must be a finite nonnegative scalar")
    return float(array)


def _circle_inputs(
    points: ArrayLike, center: ArrayLike, radius: float
) -> tuple[FloatArray, FloatArray, float, FloatArray, FloatArray]:
    points_array = _finite_array(points, "points")
    center_array = _finite_array(center, "center")
    radius_value = _nonnegative_scalar(radius, "radius")
    if points_array.ndim != 2 or points_array.shape[1] != 2 or not len(points_array):
        raise ValueError("points must have shape (N, 2), with N >= 1")
    if center_array.shape != (2,):
        raise ValueError("center must have shape (2,)")
    if radius_value == 0:
        raise ValueError("radius must be strictly positive")
    with np.errstate(over="ignore", invalid="ignore"):
        offsets = points_array - center_array
        distances = np.hypot(offsets[:, 0], offsets[:, 1])
    if not np.all(np.isfinite(distances)):
        raise ValueError("coordinate distances overflow float64")
    return points_array, center_array, radius_value, offsets, distances


def project_circle(
    points: ArrayLike,
    center: ArrayLike,
    radius: float,
    *,
    origin_atol: float = 1e-12,
    origin_rtol: float = 1e-12,
) -> tuple[FloatArray, FloatArray]:
    """Project N ambient points radially onto a Euclidean circle.

    Returns ``(projected[N,2], jacobians[N,2,2])``. For ``v=y-c``,
    ``d=||v||``, and ``u=v/d``, the map and derivative are
    ``f(y)=c+r*u`` and ``J=(r/d)*(I-u*u.T)``.

    The origin is singular. Reject distances no greater than
    ``origin_atol + origin_rtol*radius`` or eight float64 epsilons times the
    coordinate magnitude, whichever is larger. The absolute tolerance has
    coordinate units; relative tolerance is dimensionless. This also refuses
    unresolved subtraction at large coordinate origins. The Jacobian supports
    local first-order propagation, not a finite-noise accuracy guarantee.
    """
    points_array, center_array, radius_value, offsets, distances = _circle_inputs(
        points, center, radius
    )
    absolute = _nonnegative_scalar(origin_atol, "origin_atol")
    relative = _nonnegative_scalar(origin_rtol, "origin_rtol")
    coordinate_scale = np.maximum(
        np.max(np.abs(points_array), axis=1), np.max(np.abs(center_array))
    )
    with np.errstate(over="ignore", invalid="ignore"):
        configured_threshold = absolute + relative * radius_value
    if not np.isfinite(configured_threshold):
        raise ValueError("origin tolerance overflows float64")
    threshold = np.maximum(
        configured_threshold, 8 * np.finfo(np.float64).eps * coordinate_scale
    )
    if np.any(distances <= threshold):
        raise ValueError("radial projection is undefined or ill-conditioned near the center")
    unit = offsets / distances[:, None]
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        projected = center_array + radius_value * unit
        jacobians = (radius_value / distances)[:, None, None] * (
            np.eye(2)[None, :, :] - unit[:, :, None] * unit[:, None, :]
        )
    if not np.all(np.isfinite(projected)) or not np.all(np.isfinite(jacobians)):
        raise ValueError("projection or Jacobian overflows float64")
    # A sub-resolution radius at a distant origin cannot represent a circle.
    _circle_unit_vectors(projected, center_array, radius_value)
    return projected, jacobians


def validate_covariance(
    covariance: ArrayLike,
    *,
    dimension: int | None = None,
    rtol: float = 1e-10,
    atol: float = 0.0,
) -> FloatArray:
    """Validate finite, symmetric, positive-semidefinite joint covariance.

    Return a symmetric copy, averaging only roundoff-sized asymmetry. No
    independence assumption, diagonalization, eigenvalue clipping, or jitter
    is introduced. Singular matrices are valid. Negative marginal variances
    are always refused, and an exactly zero marginal variance requires an
    exactly zero corresponding row and column.

    Positive-variance coordinates are normalized by their own standard
    deviations before symmetry and PSD checks. A large independent variance
    therefore cannot conceal an invalid small covariance block. Both ``rtol``
    and ``atol`` are dimensionless tolerances in these normalized correlation
    coordinates: ``atol + rtol*max(abs(correlation))``. No marginal variance is
    clipped, even when a tiny negative value might be a transport artifact.
    """
    matrix = _finite_array(covariance, "covariance")
    relative = _nonnegative_scalar(rtol, "rtol")
    absolute = _nonnegative_scalar(atol, "atol")
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not len(matrix):
        raise ValueError("covariance must be a nonempty square matrix")
    if dimension is not None and matrix.shape != (dimension, dimension):
        raise ValueError(f"covariance must have shape ({dimension}, {dimension})")
    diagonal = np.diag(matrix)
    if np.any(diagonal < 0):
        raise ValueError("covariance marginal variances must be nonnegative")
    inactive = diagonal == 0
    if np.any(matrix[inactive, :] != 0) or np.any(matrix[:, inactive] != 0):
        raise ValueError("zero covariance variance requires zero cross-covariances")
    if np.all(inactive):
        return matrix.copy()
    positive = np.ix_(~inactive, ~inactive)
    standard_deviations = np.sqrt(diagonal[~inactive])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        correlation = matrix[positive] / standard_deviations[:, None]
        correlation = correlation / standard_deviations[None, :]
    if not np.all(np.isfinite(correlation)):
        raise ValueError("covariance correlation normalization overflows float64")
    tolerance = absolute + relative * float(np.max(np.abs(correlation)))
    if np.max(np.abs(correlation - correlation.T)) > tolerance:
        raise ValueError("covariance must be symmetric")
    if np.any(np.abs(correlation) > 1.0 + tolerance):
        raise ValueError("covariance must be positive semidefinite: correlation exceeds one")
    try:
        eigenvalues = np.linalg.eigvalsh(0.5 * correlation + 0.5 * correlation.T)
    except np.linalg.LinAlgError as exc:
        raise ValueError("covariance eigendecomposition failed") from exc
    if not np.all(np.isfinite(eigenvalues)):
        raise ValueError("covariance eigendecomposition produced nonfinite values")
    if eigenvalues[0] < -tolerance:
        raise ValueError("covariance must be positive semidefinite")
    # Average symmetrically without overflowing large entries or halving away
    # subnormal diagonal variances. Equal-sign subtraction cannot overflow.
    rows, columns = np.triu_indices(len(matrix), k=1)
    upper, lower = matrix[rows, columns], matrix[columns, rows]
    same_sign = np.signbit(upper) == np.signbit(lower)
    midpoint = np.empty_like(upper)
    midpoint[same_sign] = upper[same_sign] + 0.5 * (lower[same_sign] - upper[same_sign])
    midpoint[~same_sign] = 0.5 * upper[~same_sign] + 0.5 * lower[~same_sign]
    symmetric = matrix.copy()
    symmetric[rows, columns] = midpoint
    symmetric[columns, rows] = midpoint
    return symmetric


def _validated_jacobians(jacobians: ArrayLike) -> FloatArray:
    array = _finite_array(jacobians, "jacobians")
    if array.ndim != 3 or array.shape[1:] != (2, 2) or not len(array):
        raise ValueError("jacobians must have shape (N, 2, 2), with N >= 1")
    return array


def _validated_bases(tangent_bases: ArrayLike, count: int | None = None) -> FloatArray:
    bases = _finite_array(tangent_bases, "tangent_bases")
    if bases.ndim != 2 or bases.shape[1] != 2 or not len(bases):
        raise ValueError("tangent_bases must have shape (N, 2), with N >= 1")
    if count is not None and len(bases) != count:
        raise ValueError("one tangent basis is required per sample")
    norms = np.hypot(bases[:, 0], bases[:, 1])
    if not np.allclose(norms, 1.0, rtol=1e-10, atol=0.0):
        raise ValueError("tangent bases must be unit vectors")
    return bases


def _circle_unit_vectors(
    projected: ArrayLike, center: ArrayLike, radius: float
) -> FloatArray:
    points, center_array, radius_value, offsets, distances = _circle_inputs(
        projected, center, radius
    )
    coordinate_scale = np.maximum(
        np.max(np.abs(points), axis=1), np.max(np.abs(center_array))
    )
    precision_floor = 8 * np.finfo(np.float64).eps * coordinate_scale
    if np.any(distances <= precision_floor):
        raise ValueError("circle radius is not resolved at this coordinate origin")
    tolerance = 1e-10 * radius_value + precision_floor
    if np.any(np.abs(distances - radius_value) > tolerance):
        raise ValueError("projected points must lie on the declared circle")
    return offsets / distances[:, None]


def circle_tangent_bases(
    projected: ArrayLike, center: ArrayLike, radius: float
) -> FloatArray:
    """Return CCW unit tangents ``t_i=(-u_iy,u_ix)`` at reference points."""
    unit = _circle_unit_vectors(projected, center, radius)
    return np.column_stack((-unit[:, 1], unit[:, 0]))


def propagate_joint_covariance(
    covariance: ArrayLike, jacobians: ArrayLike
) -> FloatArray:
    """Return ambient diagnostic covariance ``blockdiag(J) C blockdiag(J).T``.

    All intersample cross-covariances are retained. A circle's normal direction
    is removed to first order, so the ambient result is normally singular.
    Use :func:`propagate_tangent_covariance` for intrinsic uncertainty.
    """
    jac = _validated_jacobians(jacobians)
    count = len(jac)
    matrix = validate_covariance(covariance, dimension=2 * count)
    with np.errstate(over="ignore", invalid="ignore"):
        propagated = np.einsum(
            "iab,ibjc,jdc->iajd", jac, matrix.reshape(count, 2, count, 2), jac,
            optimize=True,
        ).reshape(2 * count, 2 * count)
    return validate_covariance(propagated, dimension=2 * count)


def propagate_tangent_covariance(
    covariance: ArrayLike, jacobians: ArrayLike, tangent_bases: ArrayLike
) -> FloatArray:
    """Return joint local arc-length covariance ``L C L.T`` of shape (N,N).

    Block row ``L_i=t_i.T @ J_i`` uses the caller's recorded unit tangent at
    each projected reference point. For radial circle projection this is
    ``(radius/distance_i)*t_i.T``. This is first-order covariance at those
    reference points, not covariance of unwrapped global angles.
    """
    jac = _validated_jacobians(jacobians)
    count = len(jac)
    bases = _validated_bases(tangent_bases, count)
    matrix = validate_covariance(covariance, dimension=2 * count)
    with np.errstate(over="ignore", invalid="ignore"):
        derivatives = np.einsum("ia,iab->ib", bases, jac)
        propagated = np.einsum(
            "ia,iajb,jb->ij", derivatives, matrix.reshape(count, 2, count, 2),
            derivatives, optimize=True,
        )
    return validate_covariance(propagated, dimension=count)


def embed_tangent_covariance(
    tangent_covariance: ArrayLike, tangent_bases: ArrayLike
) -> FloatArray:
    """Embed intrinsic covariance; ambient block (i,j) is ``t_i C_ij t_j.T``."""
    bases = _validated_bases(tangent_bases)
    count = len(bases)
    matrix = validate_covariance(tangent_covariance, dimension=count)
    with np.errstate(over="ignore", invalid="ignore"):
        embedded = np.einsum(
            "ia,ij,jb->iajb", bases, matrix, bases, optimize=True
        ).reshape(2 * count, 2 * count)
    return validate_covariance(embedded, dimension=2 * count)


def signed_arc_displacements(
    projected: ArrayLike,
    center: ArrayLike,
    radius: float,
    *,
    ambiguity_atol: float = 1e-12,
) -> tuple[FloatArray, NDArray[np.bool_]]:
    """Return shortest signed adjacent arcs and antipodal ambiguity flags.

    Positive arcs travel counterclockwise in the supplied frame. Each arc
    uses ``radius*atan2(cross(u_i,u_j), dot(u_i,u_j))``. Endpoints alone cannot
    reveal winding count or actual traveled distance. Angular separation
    within ``ambiguity_atol`` radians of pi is ambiguous; its arc is NaN and
    its flag is true. One input point yields two empty arrays.
    """
    tolerance = _nonnegative_scalar(ambiguity_atol, "ambiguity_atol")
    if tolerance >= np.pi:
        raise ValueError("ambiguity_atol must be less than pi radians")
    unit = _circle_unit_vectors(projected, center, radius)
    left, right = unit[:-1], unit[1:]
    cross = left[:, 0] * right[:, 1] - left[:, 1] * right[:, 0]
    dot = np.einsum("ij,ij->i", left, right)
    angles = np.arctan2(cross, dot)
    ambiguous = np.pi - np.abs(angles) <= tolerance
    with np.errstate(over="ignore", invalid="ignore"):
        arcs = float(radius) * angles
    if np.any(~np.isfinite(arcs)):
        raise ValueError("arc lengths overflow float64")
    arcs[ambiguous] = np.nan
    return arcs, ambiguous
