"""Independent checks for joint observation/geometry circle transport.

Every Jacobian block is checked against central differences of the same
function it claims to differentiate, and the propagated covariance is compared
with a seeded Monte Carlo experiment that perturbs the observations, the center
and the radius together. One test deliberately leaves the declared small-noise
domain and asserts that the first-order result is wrong there.
"""

import math

import numpy as np
import pytest

from geodesic_telemetry.geometry import (
    circle_angular_rows,
    circle_geometry_jacobians,
    circle_tangent_bases,
    covariance_term_decomposition,
    cross_map_covariance,
    directional_rows,
    joint_offset_covariances,
    joint_sensitivity,
    project_circle,
    propagate_joint_covariance,
    propagate_linear_map,
    propagate_tangent_covariance,
    radial_residual_rows,
    signed_arc_displacements,
    signed_arc_rows,
    validate_covariance,
)

CENTER = np.array([0.3, -0.2])
RADIUS = 1.7
POINTS = np.array([[2.1, 0.7], [-1.5, 2.2], [0.1, -2.0]])


def parameters(points, center, radius):
    return np.concatenate([np.ravel(points), np.ravel(center), [radius]])


def split(vector):
    count = (len(vector) - 3) // 2
    return vector[: 2 * count].reshape(count, 2), vector[2 * count : 2 * count + 2], vector[-1]


def central_difference(function, vector, step=1e-6):
    rows = []
    for index in range(len(vector)):
        shift = np.zeros_like(vector)
        shift[index] = step
        rows.append((function(vector + shift) - function(vector - shift)) / (2 * step))
    return np.column_stack(rows)


def local_frame(points, center, radius):
    projected, observation, geometry = circle_geometry_jacobians(points, center, radius)
    sensitivity = joint_sensitivity(observation, geometry)
    tangents = circle_tangent_bases(projected, center, radius)
    normals = np.column_stack((tangents[:, 1], -tangents[:, 0]))
    return projected, observation, sensitivity, tangents, normals


def random_joint_covariance(count, scale, seed):
    generator = np.random.default_rng(seed)
    factor = generator.normal(size=(2 * count + 3, 2 * count + 3)) * scale
    return validate_covariance(factor @ factor.T)


def circle_points(count, radius, center, *, offset=0.0):
    angles = np.linspace(0.0, 2 * math.pi, count, endpoint=False)
    return center + (radius + offset) * np.column_stack((np.cos(angles), np.sin(angles)))


def test_joint_jacobian_matches_central_differences_in_every_block():
    _, _, sensitivity, _, _ = local_frame(POINTS, CENTER, RADIUS)
    numerical = central_difference(
        lambda vector: project_circle(*split(vector))[0].ravel(),
        parameters(POINTS, CENTER, RADIUS),
    )
    np.testing.assert_allclose(sensitivity.reshape(2 * len(POINTS), -1), numerical, atol=3e-9)


def test_geometry_blocks_are_shared_and_carry_the_declared_parameter_order():
    projected, observation, geometry = circle_geometry_jacobians(POINTS, CENTER, RADIUS)
    unit = (projected - CENTER) / RADIUS
    np.testing.assert_allclose(geometry[:, :, :2], np.eye(2)[None] - observation, atol=1e-15)
    np.testing.assert_allclose(geometry[:, :, 2], unit, atol=1e-15)
    sensitivity = joint_sensitivity(observation, geometry)
    count = len(POINTS)
    for index in range(count):
        other = [column for column in range(2 * count)
                 if column not in (2 * index, 2 * index + 1)]
        # One candidate depends on its own sample only; geometry is shared by all.
        np.testing.assert_array_equal(sensitivity[index][:, other], 0.0)
    np.testing.assert_array_equal(sensitivity[:, :, 2 * count :], geometry)


def test_radius_moves_candidates_radially_and_never_along_the_tangent():
    projected, _, sensitivity, tangents, normals = local_frame(POINTS, CENTER, RADIUS)
    count = len(POINTS)
    tangent_rows = directional_rows(sensitivity, tangents)
    normal_rows = directional_rows(sensitivity, normals)
    # The tangent and the radial direction are orthogonal only to roundoff.
    np.testing.assert_allclose(tangent_rows[:, 2 * count + 2], 0.0, atol=1e-16)
    np.testing.assert_allclose(normal_rows[:, 2 * count + 2], 1.0, atol=1e-15)
    # A candidate already lies on the circle, so observation noise cannot move
    # it radially; only the declared geometry can.
    np.testing.assert_allclose(normal_rows[:, : 2 * count], 0.0, atol=1e-15)
    np.testing.assert_allclose(normal_rows[:, 2 * count : 2 * count + 2],
                               (projected - CENTER) / RADIUS, atol=1e-15)


def test_exact_declared_geometry_reproduces_the_v1_transport():
    projected, observation, sensitivity, tangents, _ = local_frame(POINTS, CENTER, RADIUS)
    count = len(POINTS)
    generator = np.random.default_rng(4242)
    factor = generator.normal(size=(2 * count, 2 * count)) * 0.01
    observation_covariance = validate_covariance(factor @ factor.T)
    joint = np.zeros((2 * count + 3, 2 * count + 3))
    joint[: 2 * count, : 2 * count] = observation_covariance
    np.testing.assert_allclose(
        propagate_linear_map(joint, directional_rows(sensitivity, tangents)),
        propagate_tangent_covariance(observation_covariance, observation, tangents),
        atol=1e-18,
    )
    np.testing.assert_allclose(
        propagate_linear_map(joint, sensitivity.reshape(2 * count, -1)),
        propagate_joint_covariance(observation_covariance, observation),
        atol=1e-18,
    )


def test_shared_geometry_variance_does_not_average_down_with_batch_size():
    """Independent noise shrinks as 1/N; a shared declared parameter does not."""
    radius_variance = 4e-6
    observation_variance = 4e-6
    shrinking, persistent = [], []
    for count in (4, 64):
        points = circle_points(count, RADIUS, CENTER)
        _, _, sensitivity, tangents, normals = local_frame(points, CENTER, RADIUS)
        joint = np.zeros((2 * count + 3, 2 * count + 3))
        joint[2 * count + 2, 2 * count + 2] = radius_variance
        radial = propagate_linear_map(joint, directional_rows(sensitivity, normals))
        persistent.append(float(np.sum(radial)) / count**2)
        independent = np.zeros_like(joint)
        independent[: 2 * count, : 2 * count] = observation_variance * np.eye(2 * count)
        tangent = propagate_linear_map(independent, directional_rows(sensitivity, tangents))
        shrinking.append(float(np.sum(tangent)) / count**2)
    # The declared radius enters every sample identically, so the batch mean
    # keeps the whole variance whatever the batch size.
    np.testing.assert_allclose(persistent, radius_variance, rtol=1e-12)
    assert shrinking[1] == pytest.approx(shrinking[0] * 4 / 64, rel=1e-9)


def test_term_decomposition_sums_and_bounds_the_shared_geometry_rank():
    count = len(POINTS)
    joint = random_joint_covariance(count, 0.012, 5)
    _, _, sensitivity, tangents, normals = local_frame(POINTS, CENTER, RADIUS)
    for directions in (tangents, normals):
        rows = directional_rows(sensitivity, directions)
        total = propagate_linear_map(joint, rows)
        observation, geometry, cross = covariance_term_decomposition(joint, rows, 2 * count)
        np.testing.assert_allclose(observation + geometry + cross, total, atol=1e-18)
        np.testing.assert_allclose(cross, cross.T, atol=1e-20)
        assert np.linalg.matrix_rank(geometry) <= 3
        assert np.linalg.eigvalsh(observation)[0] > -1e-18
        assert np.linalg.eigvalsh(geometry)[0] > -1e-18
    with pytest.raises(ValueError, match="observation_dimension"):
        covariance_term_decomposition(joint, directional_rows(sensitivity, tangents), -1)


def test_uncertain_geometry_makes_the_ambient_covariance_full_rank():
    count = len(POINTS)
    _, _, sensitivity, _, _ = local_frame(POINTS, CENTER, RADIUS)
    ambient_rows = sensitivity.reshape(2 * count, -1)
    exact = np.zeros((2 * count + 3, 2 * count + 3))
    exact[: 2 * count, : 2 * count] = 1e-6 * np.eye(2 * count)
    uncertain = exact.copy()
    uncertain[2 * count :, 2 * count :] = 1e-6 * np.eye(3)
    assert np.linalg.matrix_rank(propagate_linear_map(exact, ambient_rows)) == count
    assert np.linalg.matrix_rank(propagate_linear_map(uncertain, ambient_rows)) == count + 3


def test_rigid_transform_leaves_intrinsic_joint_covariance_unchanged():
    angle = 0.61
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    translation = np.array([-4.2, 8.8])
    count = len(POINTS)
    joint = random_joint_covariance(count, 0.01, 909)
    transform = np.zeros((2 * count + 3, 2 * count + 3))
    for index in range(count + 1):
        transform[2 * index : 2 * index + 2, 2 * index : 2 * index + 2] = rotation
    transform[2 * count + 2, 2 * count + 2] = 1.0
    moved_points = POINTS @ rotation.T + translation
    moved_center = CENTER @ rotation.T + translation
    original = local_frame(POINTS, CENTER, RADIUS)
    moved = local_frame(moved_points, moved_center, RADIUS)
    np.testing.assert_allclose(
        propagate_linear_map(joint, directional_rows(original[2], original[3])),
        propagate_linear_map(transform @ joint @ transform.T,
                             directional_rows(moved[2], moved[3])),
        atol=1e-16,
    )
    np.testing.assert_allclose(
        propagate_linear_map(joint, directional_rows(original[2], original[4])),
        propagate_linear_map(transform @ joint @ transform.T,
                             directional_rows(moved[2], moved[4])),
        atol=1e-16,
    )


def test_angular_arc_and_residual_rows_match_central_differences():
    projected, observation, _, tangents, normals = local_frame(POINTS, CENTER, RADIUS)
    vector = parameters(POINTS, CENTER, RADIUS)
    unit = (projected - CENTER) / RADIUS
    angular = circle_angular_rows(observation, tangents)

    def scaled_angles(value):
        points, center, radius = split(value)
        offsets = points - center
        return RADIUS * np.arctan2(offsets[:, 1], offsets[:, 0])

    numerical = central_difference(scaled_angles, vector)
    # The declared radius does not move a candidate's angular position.
    np.testing.assert_allclose(angular[:, :-1], numerical[:, :-1], atol=3e-9)
    np.testing.assert_array_equal(angular[:, -1], 0.0)

    arcs, ambiguous = signed_arc_displacements(projected, CENTER, RADIUS)
    assert not ambiguous.any()
    rows = signed_arc_rows(angular, arcs / RADIUS)

    def arc_lengths(value):
        points, center, radius = split(value)
        offsets = points - center
        angles = np.arctan2(offsets[:, 1], offsets[:, 0])
        return radius * np.angle(np.exp(1j * np.diff(angles)))

    np.testing.assert_allclose(rows, central_difference(arc_lengths, vector), atol=3e-9)

    def radial_residuals(value):
        points, center, radius = split(value)
        offsets = points - center
        return np.hypot(offsets[:, 0], offsets[:, 1]) - radius

    np.testing.assert_allclose(
        radial_residual_rows(unit), central_difference(radial_residuals, vector), atol=3e-9
    )


def test_offset_covariance_uses_center_variance_and_cross_terms():
    count = len(POINTS)
    joint = random_joint_covariance(count, 0.02, 77)
    offsets = joint_offset_covariances(joint, count)
    center = joint[2 * count : 2 * count + 2, 2 * count : 2 * count + 2]
    for index in range(count):
        sample = slice(2 * index, 2 * index + 2)
        mixed = joint[sample, 2 * count : 2 * count + 2]
        np.testing.assert_allclose(
            offsets[index], joint[sample, sample] - mixed - mixed.T + center, atol=1e-18
        )
    with pytest.raises(ValueError, match="positive sample count"):
        joint_offset_covariances(joint, 0)


def monte_carlo_local_frame(joint, points, center, radius, *, draws, seed):
    """Sample the actual nonlinear projection over all declared parameters."""
    generator = np.random.default_rng(seed)
    count = len(points)
    reference, _, _, tangents, normals = local_frame(points, center, radius)
    noise = generator.multivariate_normal(np.zeros(2 * count + 3), joint, size=draws,
                                          method="cholesky")
    sampled_points = points[None] + noise[:, : 2 * count].reshape(-1, count, 2)
    sampled_center = center + noise[:, 2 * count : 2 * count + 2]
    sampled_radius = radius + noise[:, 2 * count + 2]
    offsets = sampled_points - sampled_center[:, None, :]
    distance = np.hypot(offsets[:, :, 0], offsets[:, :, 1])
    unit = offsets / distance[:, :, None]
    candidate = sampled_center[:, None, :] + sampled_radius[:, None, None] * unit
    deviation = candidate - reference[None]
    tangential = np.einsum("kia,ia->ki", deviation, tangents)
    radial = np.einsum("kia,ia->ki", deviation, normals)
    return tangential, radial


def test_first_order_joint_covariance_matches_small_noise_monte_carlo():
    count = len(POINTS)
    joint = random_joint_covariance(count, 4e-4, 31415)
    _, _, sensitivity, tangents, normals = local_frame(POINTS, CENTER, RADIUS)
    tangent_rows = directional_rows(sensitivity, tangents)
    normal_rows = directional_rows(sensitivity, normals)
    predicted_tangent = propagate_linear_map(joint, tangent_rows)
    predicted_radial = propagate_linear_map(joint, normal_rows)
    predicted_cross = cross_map_covariance(joint, tangent_rows, normal_rows)
    tangential, radial = monte_carlo_local_frame(
        joint, POINTS, CENTER, RADIUS, draws=200_000, seed=2718
    )
    measured = np.cov(np.column_stack((tangential, radial)), rowvar=False, ddof=1)
    for predicted, block in (
        (predicted_tangent, measured[:count, :count]),
        (predicted_radial, measured[count:, count:]),
        (predicted_cross, measured[:count, count:]),
    ):
        relative = np.linalg.norm(block - predicted) / np.linalg.norm(predicted)
        assert relative < 0.02, relative


def test_first_order_arc_covariance_matches_small_noise_monte_carlo():
    count = len(POINTS)
    joint = random_joint_covariance(count, 4e-4, 8191)
    projected, observation, _, tangents, _ = local_frame(POINTS, CENTER, RADIUS)
    arcs, ambiguous = signed_arc_displacements(projected, CENTER, RADIUS)
    assert not ambiguous.any()
    rows = signed_arc_rows(circle_angular_rows(observation, tangents), arcs / RADIUS)
    predicted = propagate_linear_map(joint, rows)
    generator = np.random.default_rng(1729)
    noise = generator.multivariate_normal(np.zeros(2 * count + 3), joint, size=200_000,
                                          method="cholesky")
    sampled_points = POINTS[None] + noise[:, : 2 * count].reshape(-1, count, 2)
    sampled_center = CENTER + noise[:, 2 * count : 2 * count + 2]
    sampled_radius = RADIUS + noise[:, 2 * count + 2]
    offsets = sampled_points - sampled_center[:, None, :]
    angles = np.arctan2(offsets[:, :, 1], offsets[:, :, 0])
    measured = np.cov(
        sampled_radius[:, None] * np.angle(np.exp(1j * np.diff(angles, axis=1))),
        rowvar=False, ddof=1,
    )
    relative = np.linalg.norm(measured - predicted) / np.linalg.norm(predicted)
    assert relative < 0.02, relative


def test_first_order_covariance_is_wrong_outside_the_declared_domain():
    """Report where the approximation fails instead of widening its claim.

    The same construction that agrees within two percent at a linearization
    ratio near 2e-4 is checked at a ratio near 0.3, where the second-order
    term is no longer negligible. The measured disagreement is asserted, so a
    future change that quietly extends the claimed domain fails here.
    """
    count = len(POINTS)
    _, _, sensitivity, tangents, normals = local_frame(POINTS, CENTER, RADIUS)
    distances = np.linalg.norm(POINTS - CENTER, axis=1)
    errors = {}
    for label, scale in (("small", 4e-4), ("large", 0.45)):
        joint = random_joint_covariance(count, scale, 606)
        offsets = joint_offset_covariances(joint, count)
        ratio = float(np.max([
            math.sqrt(float(np.linalg.eigvalsh(block)[-1])) / distance
            for block, distance in zip(offsets, distances)
        ]))
        tangential, radial = monte_carlo_local_frame(
            joint, POINTS, CENTER, RADIUS, draws=120_000, seed=4096
        )
        predicted = propagate_linear_map(joint, directional_rows(sensitivity, normals))
        measured = np.cov(radial, rowvar=False, ddof=1)
        errors[label] = (ratio, np.linalg.norm(measured - predicted) / np.linalg.norm(predicted))
    assert errors["small"][0] < 1e-3 and errors["small"][1] < 0.02
    assert errors["large"][0] > 0.2 and errors["large"][1] > 0.1


@pytest.mark.parametrize("call", [
    lambda: joint_sensitivity(np.eye(2)[None], np.zeros((2, 2, 3))),
    lambda: joint_sensitivity(np.eye(2)[None], np.zeros((1, 2, 2))),
    lambda: directional_rows(np.zeros((2, 2, 5)), np.eye(2)),
    lambda: directional_rows(np.zeros((1, 2, 5)), [[0.0, 2.0]]),
    lambda: propagate_linear_map(np.eye(4), np.zeros((0, 4))),
    lambda: propagate_linear_map(np.eye(4), np.ones((2, 3))),
    lambda: cross_map_covariance(np.eye(4), np.ones((2, 4)), np.ones((2, 3))),
    lambda: signed_arc_rows(np.zeros((2, 7)), [0.0, 0.0]),
    lambda: signed_arc_rows(np.zeros((2, 5)), [0.0]),
    lambda: radial_residual_rows([[3.0, 0.0]]),
    lambda: circle_angular_rows(np.eye(2)[None], [[1.0, 0.0], [0.0, 1.0]]),
    lambda: circle_geometry_jacobians([[0.0, 0.0]], [0, 0], 1.0),
])
def test_invalid_joint_inputs_are_rejected(call):
    with pytest.raises(ValueError):
        call()
