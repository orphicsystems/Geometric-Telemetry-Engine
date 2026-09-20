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


GEOMETRY_PARAMETER_ORDER = ("center_x", "center_y", "radius")


def circle_geometry_jacobians(
    points: ArrayLike,
    center: ArrayLike,
    radius: float,
    *,
    origin_atol: float = 1e-12,
    origin_rtol: float = 1e-12,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Project points and return observation and geometry derivatives.

    Returns ``(projected[N,2], observation_jacobians[N,2,2],
    geometry_jacobians[N,2,3])``. Geometry parameters are ordered
    ``[center_x, center_y, radius]`` and carry the coordinate unit. For
    ``p=c+R*u`` the derivative blocks are ``dp/dx=J``, ``dp/dc=I-J`` and
    ``dp/dR=u``. A translated circle moves its candidate by the same
    translation only where the radial projection contributes nothing, so
    ``dp/dc`` is not the identity. Radius enters ``p`` linearly, so ``dp/dR``
    is exact; the remaining blocks are first order in the declared point.
    """
    projected, jacobians = project_circle(
        points, center, radius, origin_atol=origin_atol, origin_rtol=origin_rtol
    )
    unit = _circle_unit_vectors(projected, center, radius)
    with np.errstate(over="ignore", invalid="ignore"):
        geometry = np.concatenate(
            (np.eye(2)[None, :, :] - jacobians, unit[:, :, None]), axis=2
        )
    if not np.all(np.isfinite(geometry)):
        raise ValueError("geometry Jacobian overflows float64")
    return projected, jacobians, geometry


def _validated_geometry_jacobians(geometry_jacobians: ArrayLike, count: int) -> FloatArray:
    array = _finite_array(geometry_jacobians, "geometry_jacobians")
    if array.shape != (count, 2, 3):
        raise ValueError("geometry_jacobians must have shape (N, 2, 3)")
    return array


def joint_sensitivity(
    observation_jacobians: ArrayLike, geometry_jacobians: ArrayLike
) -> FloatArray:
    """Assemble ``dp/d[observations, geometry]`` of shape ``(N, 2, 2N+3)``.

    Column order is sample-major ``x,y`` for the ``2N`` observation
    coordinates followed by ``center_x, center_y, radius``. Observation blocks
    are block diagonal because each candidate depends on its own sample only.
    The three geometry columns are shared by every sample; that shared block is
    what keeps declared geometry uncertainty correlated across the batch
    instead of averaging away like independent measurement noise.
    """
    observation = _validated_jacobians(observation_jacobians)
    count = len(observation)
    geometry = _validated_geometry_jacobians(geometry_jacobians, count)
    sensitivity = np.zeros((count, 2, 2 * count + 3))
    index = np.arange(count)
    block = np.zeros((count, 2, count, 2))
    block[index, :, index, :] = observation
    sensitivity[:, :, : 2 * count] = block.reshape(count, 2, 2 * count)
    sensitivity[:, :, 2 * count :] = geometry
    return sensitivity


def _validated_sensitivity(sensitivity: ArrayLike) -> FloatArray:
    array = _finite_array(sensitivity, "sensitivity")
    if array.ndim != 3 or array.shape[1] != 2 or not len(array):
        raise ValueError("sensitivity must have shape (N, 2, M), with N >= 1")
    if array.shape[2] != 2 * len(array) + 3:
        raise ValueError("sensitivity must have 2N+3 joint parameter columns")
    return array


def directional_rows(sensitivity: ArrayLike, directions: ArrayLike) -> FloatArray:
    """Contract each sample's sensitivity onto a recorded unit direction.

    Returns ``(N, 2N+3)``; row ``i`` is ``directions[i].T @ sensitivity[i]``,
    the first-order response of one scalar local coordinate to every joint
    parameter. Tangent directions give signed arc length and the radial unit
    direction gives the signed distance from the declared circle.
    """
    array = _validated_sensitivity(sensitivity)
    bases = _validated_bases(directions, len(array))
    with np.errstate(over="ignore", invalid="ignore"):
        rows = np.einsum("ia,iab->ib", bases, array, optimize=True)
    if not np.all(np.isfinite(rows)):
        raise ValueError("directional rows overflow float64")
    return rows


def _validated_rows(rows: ArrayLike, name: str = "rows") -> FloatArray:
    array = _finite_array(rows, name)
    if array.ndim != 2 or not array.size:
        raise ValueError(f"{name} must be a nonempty two-dimensional matrix")
    return array


def propagate_linear_map(covariance: ArrayLike, rows: ArrayLike) -> FloatArray:
    """Return the validated first-order image ``rows @ C @ rows.T``.

    ``rows`` is any linear map from the joint parameters to derived
    coordinates; ``covariance`` must match its column count. All supplied
    correlations participate. The result is validated as a covariance, so a
    computation that leaves the positive-semidefinite cone is refused rather
    than repaired.
    """
    array = _validated_rows(rows)
    matrix = validate_covariance(covariance, dimension=array.shape[1])
    with np.errstate(over="ignore", invalid="ignore"):
        propagated = array @ matrix @ array.T
    if not np.all(np.isfinite(propagated)):
        raise ValueError("covariance propagation overflows float64")
    return validate_covariance(propagated, dimension=len(array))


def cross_map_covariance(
    covariance: ArrayLike, left_rows: ArrayLike, right_rows: ArrayLike
) -> FloatArray:
    """Return ``left @ C @ right.T`` between two derived coordinate sets.

    This block is generally not symmetric and is not a covariance on its own.
    It is retained so that correlation between distinct derived coordinates,
    such as arc length and radial distance, stays inspectable.
    """
    left = _validated_rows(left_rows, "left_rows")
    right = _validated_rows(right_rows, "right_rows")
    if left.shape[1] != right.shape[1]:
        raise ValueError("left and right rows must share joint parameter columns")
    matrix = validate_covariance(covariance, dimension=left.shape[1])
    with np.errstate(over="ignore", invalid="ignore"):
        propagated = left @ matrix @ right.T
    if not np.all(np.isfinite(propagated)):
        raise ValueError("cross covariance propagation overflows float64")
    return propagated


def covariance_term_decomposition(
    covariance: ArrayLike, rows: ArrayLike, observation_dimension: int
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Split ``rows @ C @ rows.T`` into observation, geometry and cross parts.

    Returns ``(observation_term, geometry_term, cross_term)`` whose sum is the
    propagated covariance. The observation and geometry terms are separately
    positive semidefinite. The cross term is symmetric but generally indefinite
    and is not a covariance; it is reported because discarding it would
    misstate the declared joint uncertainty. The geometry term has rank at most
    three for any batch size, so it cannot be reduced by collecting more
    samples under the same declared geometry.
    """
    array = _validated_rows(rows)
    split = int(observation_dimension)
    if not 0 <= split <= array.shape[1]:
        raise ValueError("observation_dimension must index inside the joint parameters")
    matrix = validate_covariance(covariance, dimension=array.shape[1])
    observation, geometry = array[:, :split], array[:, split:]
    with np.errstate(over="ignore", invalid="ignore"):
        observation_term = observation @ matrix[:split, :split] @ observation.T
        geometry_term = geometry @ matrix[split:, split:] @ geometry.T
        mixed = observation @ matrix[:split, split:] @ geometry.T
        cross_term = mixed + mixed.T
    for term, name in ((observation_term, "observation"), (geometry_term, "geometry"),
                       (cross_term, "cross")):
        if not np.all(np.isfinite(term)):
            raise ValueError(f"{name} covariance term overflows float64")
    count = len(array)
    return (
        validate_covariance(observation_term, dimension=count),
        validate_covariance(geometry_term, dimension=count),
        cross_term,
    )


def joint_offset_covariances(covariance: ArrayLike, count: int) -> FloatArray:
    """Return each ``(2,2)`` covariance of the offset ``d_i = x_i - center``.

    The offset drives the radial projection, so its uncertainty, not the
    observation uncertainty alone, sets the linearization domain once the
    declared center is uncertain. Center covariance and observation/center
    cross terms are both included with their signs.
    """
    samples = int(count)
    if samples < 1:
        raise ValueError("count must be a positive sample count")
    matrix = validate_covariance(covariance, dimension=2 * samples + 3)
    index = np.arange(samples)
    blocks = matrix[: 2 * samples, : 2 * samples].reshape(samples, 2, samples, 2)
    observation = blocks[index, :, index, :]
    mixed = matrix[: 2 * samples, 2 * samples : 2 * samples + 2].reshape(samples, 2, 2)
    center = matrix[2 * samples : 2 * samples + 2, 2 * samples : 2 * samples + 2]
    with np.errstate(over="ignore", invalid="ignore"):
        offsets = observation - mixed - mixed.transpose(0, 2, 1) + center
    if not np.all(np.isfinite(offsets)):
        raise ValueError("offset covariance overflows float64")
    return offsets


def circle_angular_rows(
    observation_jacobians: ArrayLike, tangent_bases: ArrayLike
) -> FloatArray:
    """Return rows of ``radius * d(theta_i)`` against the joint parameters.

    The angular position of a candidate on the declared circle depends on the
    observation and the declared center, never on the declared radius, and a
    rigid translation of the circle leaves it unchanged. Row ``i`` is therefore
    ``[t_i.T J_i at sample i, -t_i.T J_i at the center, 0 at the radius]``,
    scaled to length units. It differs from the tangent row of the candidate
    itself, which also moves with the center.
    """
    observation = _validated_jacobians(observation_jacobians)
    count = len(observation)
    bases = _validated_bases(tangent_bases, count)
    with np.errstate(over="ignore", invalid="ignore"):
        contracted = np.einsum("ia,iab->ib", bases, observation, optimize=True)
    if not np.all(np.isfinite(contracted)):
        raise ValueError("angular rows overflow float64")
    rows = np.zeros((count, 2 * count + 3))
    index = np.arange(count)
    block = np.zeros((count, count, 2))
    block[index, index, :] = contracted
    rows[:, : 2 * count] = block.reshape(count, 2 * count)
    rows[:, 2 * count : 2 * count + 2] = -contracted
    return rows


def signed_arc_rows(angular_rows: ArrayLike, angles: ArrayLike) -> FloatArray:
    """Return ``(N-1, 2N+3)`` sensitivity rows of adjacent signed arcs.

    For ``arc = radius * angle`` between consecutive candidates, the first-order
    response is ``radius*d(theta_j) - radius*d(theta_i) + angle*d(radius)``.
    The declared radius therefore enters every arc with the same parameter, so
    arcs stay correlated through it. An antipodal pair has no determined angle;
    supply ``nan`` there and mask the resulting row instead of choosing a branch.
    """
    rows = _validated_rows(angular_rows, "angular_rows")
    count = len(rows)
    if rows.shape[1] != 2 * count + 3:
        raise ValueError("angular_rows must have 2N+3 joint parameter columns")
    separations = np.asarray(angles, dtype=np.float64)
    if separations.shape != (count - 1,):
        raise ValueError("one angle is required per adjacent sample pair")
    arcs = rows[1:] - rows[:-1]
    arcs[:, 2 * count + 2] = separations
    return arcs


def radial_residual_rows(normals: ArrayLike) -> FloatArray:
    """Return ``(N, 2N+3)`` rows of the pre-projection radial residual.

    The residual ``||x_i - c|| - R`` responds as ``[u_i.T at sample i,
    -u_i.T at the center, -1 at the radius]``. Unlike the post-projection
    residual, which is zero by construction, this quantity carries the original
    discrepancy between the observation and the declared circle, and its
    propagated covariance states how large that discrepancy should be if the
    declared model and joint covariance are both correct.
    """
    bases = _validated_bases(normals)
    count = len(bases)
    rows = np.zeros((count, 2 * count + 3))
    index = np.arange(count)
    block = np.zeros((count, count, 2))
    block[index, index, :] = bases
    rows[:, : 2 * count] = block.reshape(count, 2 * count)
    rows[:, 2 * count : 2 * count + 2] = -bases
    rows[:, 2 * count + 2] = -1.0
    return rows
