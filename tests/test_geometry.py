"""Independent numerical checks for the declared Euclidean circle kernel."""

import numpy as np
import pytest

from geodesic_telemetry.geometry import (
    circle_tangent_bases,
    embed_tangent_covariance,
    project_circle,
    propagate_joint_covariance,
    propagate_tangent_covariance,
    signed_arc_displacements,
    validate_covariance,
)


def block_diagonal(blocks):
    result = np.zeros((2 * len(blocks), 2 * len(blocks)))
    for index, block in enumerate(blocks):
        result[2 * index : 2 * index + 2, 2 * index : 2 * index + 2] = block
    return result


def test_projection_satisfies_circle_and_finite_difference_jacobian():
    points = np.array([[2.1, 0.7], [-1.5, 2.2], [0.1, -2.0]])
    center = np.array([0.3, -0.2])
    radius = 1.7
    projected, jacobians = project_circle(points, center, radius)
    np.testing.assert_allclose(np.linalg.norm(projected - center, axis=1), radius)
    step = 1e-6
    for axis in range(2):
        perturbation = np.zeros_like(points)
        perturbation[:, axis] = step
        positive, _ = project_circle(points + perturbation, center, radius)
        negative, _ = project_circle(points - perturbation, center, radius)
        numerical = (positive - negative) / (2 * step)
        np.testing.assert_allclose(numerical, jacobians[:, :, axis], atol=3e-10)
    radial = points - center
    np.testing.assert_allclose(np.einsum("ijk,ik->ij", jacobians, radial), 0, atol=1e-15)


def test_projection_and_intrinsic_covariance_respect_rigid_transform():
    points = np.array([[2.0, 1.0], [-1.0, 3.0]])
    center = np.array([0.2, -0.7])
    radius = 2.3
    angle = 0.73
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    translation = np.array([7.1, -3.4])
    projected, jacobians = project_circle(points, center, radius)
    moved, moved_jacobians = project_circle(
        points @ rotation.T + translation, center @ rotation.T + translation, radius
    )
    np.testing.assert_allclose(moved, projected @ rotation.T + translation, atol=2e-15)
    expected_jacobians = np.einsum("ab,ibc,dc->iad", rotation, jacobians, rotation)
    np.testing.assert_allclose(moved_jacobians, expected_jacobians, atol=1e-15)
    factor = np.array([[1, 0, 0, 0], [0.3, 0.8, 0, 0], [0.5, 0.4, 0.7, 0], [0, 0.2, 0.1, 0.9]])
    covariance = factor @ factor.T
    transformed = block_diagonal([rotation, rotation])
    tangent = circle_tangent_bases(projected, center, radius)
    moved_tangent = circle_tangent_bases(moved, center @ rotation.T + translation, radius)
    np.testing.assert_allclose(
        propagate_tangent_covariance(covariance, jacobians, tangent),
        propagate_tangent_covariance(
            transformed @ covariance @ transformed.T, moved_jacobians, moved_tangent
        ),
        atol=1e-15,
    )


def test_full_covariance_keeps_cross_sample_terms_and_tangent_embedding():
    projected, jacobians = project_circle([[2.0, 0.0], [0.0, 4.0]], [0, 0], 2.0)
    bases = circle_tangent_bases(projected, [0, 0], 2.0)
    covariance = np.eye(4)
    covariance[1, 2] = covariance[2, 1] = 0.6
    ambient = propagate_joint_covariance(covariance, jacobians)
    intrinsic = propagate_tangent_covariance(covariance, jacobians, bases)
    full_jacobian = block_diagonal(jacobians)
    np.testing.assert_allclose(ambient, full_jacobian @ covariance @ full_jacobian.T)
    np.testing.assert_allclose(intrinsic, [[1.0, -0.3], [-0.3, 0.25]])
    assert ambient[1, 2] == pytest.approx(0.3)
    np.testing.assert_allclose(embed_tangent_covariance(intrinsic, bases), ambient)
    assert np.linalg.matrix_rank(ambient) == 2
    assert np.linalg.eigvalsh(intrinsic)[0] > 0


def test_first_order_intrinsic_covariance_matches_small_noise_monte_carlo():
    """Compare arc residuals from actual nonlinear projections with L C L.T."""
    random = np.random.default_rng(271828)
    center = np.array([0.2, -0.4])
    radius = 3.0
    means = np.array([[2.0, 1.0], [1.0, -2.0]])
    factor = np.array([[1.0, 0, 0, 0], [0.4, 1.0, 0, 0], [0.5, 0.3, 0.8, 0], [0.2, 0.4, 0.3, 0.9]])
    covariance = 1e-6 * factor @ factor.T
    reference, jacobians = project_circle(means, center, radius)
    tangent = circle_tangent_bases(reference, center, radius)
    predicted = propagate_tangent_covariance(covariance, jacobians, tangent)
    noise = random.multivariate_normal(np.zeros(4), covariance, size=120_000)
    noisy_points = means[None, :, :] + noise.reshape(-1, 2, 2)
    sampled, _ = project_circle(noisy_points.reshape(-1, 2), center, radius)
    sampled_unit = (sampled.reshape(-1, 2, 2) - center) / radius
    reference_unit = (reference - center) / radius
    cross = reference_unit[None, :, 0] * sampled_unit[:, :, 1] - reference_unit[None, :, 1] * sampled_unit[:, :, 0]
    dot = np.einsum("ij,kij->ki", reference_unit, sampled_unit)
    local_arc_errors = radius * np.arctan2(cross, dot)
    measured = np.cov(local_arc_errors, rowvar=False, ddof=1)
    relative_error = np.linalg.norm(measured - predicted) / np.linalg.norm(predicted)
    assert relative_error < 0.015
    np.testing.assert_allclose(np.diag(measured), np.diag(predicted), rtol=0.02)
    assert measured[0, 1] * predicted[0, 1] > 0


def test_signed_arcs_use_shortest_branch_and_flag_antipodal_ambiguity():
    degrees = np.array([170.0, -170.0, -80.0, 100.0])
    radians = np.deg2rad(degrees)
    points = 2 * np.column_stack([np.cos(radians), np.sin(radians)])
    arcs, ambiguous = signed_arc_displacements(points, [0, 0], 2)
    np.testing.assert_allclose(arcs[:2], 2 * np.deg2rad([20.0, 90.0]))
    np.testing.assert_array_equal(ambiguous, [False, False, True])
    assert np.isnan(arcs[2])
    reverse, _ = signed_arc_displacements(points[:3][::-1], [0, 0], 2)
    np.testing.assert_allclose(reverse, -arcs[:2][::-1])
    reflected, _ = signed_arc_displacements(points[:3] * [1, -1], [0, 0], 2)
    np.testing.assert_allclose(reflected, -arcs[:2])


def test_single_point_has_no_adjacent_arc():
    arcs, ambiguous = signed_arc_displacements([[1, 0]], [0, 0], 1)
    assert arcs.shape == ambiguous.shape == (0,)
    assert ambiguous.dtype == np.bool_


@pytest.mark.parametrize("points,center,radius", [
    ([[0, 0]], [0, 0], 1),
    ([[1e-14, 0]], [0, 0], 1),
    ([[1e-4, 0]], [0, 0], 1e9),
    ([[np.nan, 0]], [0, 0], 1),
    ([[1, np.inf]], [0, 0], 1),
    ([[1, 0]], [0, 0], 0),
    ([[1, 0]], [0, 0], -1),
    ([[1, 0]], [0, 0], np.inf),
    ([[1, 0]], [0, np.nan], 1),
    ([[1, 0, 0]], [0, 0], 1),
    ([], [0, 0], 1),
    ([[1, 0]], [0], 1),
    ([[1 + 1j, 0]], [0, 0], 1),
])
def test_invalid_or_singular_projection_is_rejected(points, center, radius):
    with pytest.raises(ValueError):
        project_circle(points, center, radius)


def test_projection_refuses_unresolved_coordinate_subtraction_and_radius():
    with pytest.raises(ValueError, match="near the center"):
        project_circle([[1e9 + 1e-7, 1e9]], [1e9, 1e9], 1)
    with pytest.raises(ValueError, match="not resolved"):
        project_circle([[1e9 + 10, 1e9]], [1e9, 1e9], 1e-9)


@pytest.mark.parametrize("covariance", [
    [[1, 0.2], [0, 1]],
    [[1, 2], [2, 1]],
    [[1e-20, 0], [0, -1e-20]],
    [[1, np.nan], [np.nan, 1]],
    [[1, np.inf], [np.inf, 1]],
    [1, 2],
    [[1, 2, 3], [1, 2, 3]],
    np.empty((0, 0)),
])
def test_covariance_rejects_invalid_inputs(covariance):
    with pytest.raises(ValueError):
        validate_covariance(covariance)


def test_covariance_accepts_rank_deficiency_and_only_symmetrizes_roundoff():
    rank_one = np.outer([1.0, 2.0, -1.0], [1.0, 2.0, -1.0])
    np.testing.assert_array_equal(validate_covariance(rank_one), rank_one)
    np.testing.assert_array_equal(validate_covariance(np.zeros((2, 2))), np.zeros((2, 2)))
    almost_symmetric = np.array([[1, 0.2 + 1e-12], [0.2, 1]])
    normalized = validate_covariance(almost_symmetric)
    np.testing.assert_array_equal(normalized, normalized.T)
    assert normalized[0, 1] == pytest.approx(0.2 + 0.5e-12, abs=1e-16)
    near_psd = np.array([[1.0, 1.0 + 1e-12], [1.0 + 1e-12, 1.0]])
    np.testing.assert_array_equal(validate_covariance(near_psd), near_psd)
    with pytest.raises(ValueError, match="positive semidefinite"):
        validate_covariance(near_psd, rtol=0)
    with pytest.raises(ValueError, match="shape"):
        validate_covariance(np.eye(2), dimension=4)


def test_propagation_validates_shapes_unit_bases_and_overflow():
    with pytest.raises(ValueError):
        propagate_joint_covariance(np.eye(2), np.eye(2))
    with pytest.raises(ValueError):
        propagate_joint_covariance(np.eye(4), np.eye(2)[None])
    with pytest.raises(ValueError, match="unit vectors"):
        propagate_tangent_covariance(np.eye(2), np.eye(2)[None], [[0, 2]])
    with pytest.raises(ValueError, match="per sample"):
        propagate_tangent_covariance(np.eye(2), np.eye(2)[None], [[0, 1], [1, 0]])
    with pytest.raises(ValueError, match="finite"):
        propagate_joint_covariance(np.eye(2), np.eye(2)[None] * 1e308)
    with pytest.raises(ValueError, match="circle"):
        circle_tangent_bases([[2, 0]], [0, 0], 1)
    with pytest.raises(ValueError):
        signed_arc_displacements([[1, 0]], [0, 0], 1, ambiguity_atol=np.pi)


def test_large_covariance_validation_avoids_averaging_overflow():
    matrix = np.eye(2) * 1e308
    np.testing.assert_array_equal(validate_covariance(matrix), matrix)


@pytest.mark.parametrize("small_block", [
    [[-1.0, 0.0], [0.0, -1.0]],
    [[1.0, 2.0], [2.0, 1.0]],
    [[1.0, 0.1], [0.0, 1.0]],
    [[0.0, 1e-30], [1e-30, 1.0]],
])
def test_large_independent_variance_cannot_hide_invalid_small_covariance(small_block):
    covariance = block_diagonal([np.eye(2) * 1e12, np.array(small_block)])
    with pytest.raises(ValueError):
        validate_covariance(covariance)


def test_any_negative_marginal_variance_is_refused_without_clipping():
    with pytest.raises(ValueError, match="nonnegative"):
        validate_covariance(np.diag([1.0, -1e-30]))


def test_covariance_handles_valid_extreme_scales_and_exact_zero_marginal():
    covariance = np.array([[1e300, 0.5, 0], [0.5, 1e-300, 0], [0, 0, 0]])
    np.testing.assert_array_equal(validate_covariance(covariance), covariance)
    smallest_positive = np.nextafter(0.0, 1.0)
    tiny = np.array([[smallest_positive]])
    np.testing.assert_array_equal(validate_covariance(tiny), tiny)


def test_invalid_mixed_scale_covariance_is_refused_before_projection_transport():
    points, jacobians = project_circle([[1e8, 0], [0, 1e8]], [0, 0], 1e8)
    bases = circle_tangent_bases(points, [0, 0], 1e8)
    for block in (np.diag([-1.0, -1.0]), np.array([[1.0, 2.0], [2.0, 1.0]])):
        covariance = block_diagonal([np.eye(2) * 1e12, block])
        with pytest.raises(ValueError):
            propagate_tangent_covariance(covariance, jacobians, bases)
        with pytest.raises(ValueError):
            propagate_joint_covariance(covariance, jacobians)
