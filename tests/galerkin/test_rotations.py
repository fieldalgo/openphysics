# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._rotations: finite-rotation helpers (quaternions, rotation vectors, matrices, the tangent operator).

References are independent of the module where one exists: scipy.linalg.expm of the skew matrix for the exponential
map, the plain matrix product for composition, and a fourth-order central difference of the exponential map for the
tangent operator. Tolerances are a few units of rounding (eps = 2.2e-16) scaled by the size of the quantity, as
stated at each check.
"""
import numpy as np
import pytest
import scipy.linalg as sl

from galerkin import _rotations as rot

EPS = np.finfo(float).eps


def _axes(count, seed):
    n = np.random.default_rng(seed).normal(size=(count, 3))
    return n / np.linalg.norm(n, axis=1, keepdims=True)


def _vectors(count=200, seed=11):
    """Seeded rotation vectors with angles uniform in (0, π)."""
    angle = np.random.default_rng(seed + 1).uniform(0.0, np.pi, count)
    return _axes(count, seed) * angle[:, None]


def _matrix(theta):
    return rot.matrix_from_quaternion(rot.quaternion_from_rotation_vector(theta))


def _axial(s):
    return 0.5 * np.stack([s[..., 2, 1] - s[..., 1, 2], s[..., 0, 2] - s[..., 2, 0], s[..., 1, 0] - s[..., 0, 1]], -1)


# ------------------------------------------------------------------------------------- exp and log maps

def test_exp_log_round_trip_on_random_vectors():
    # θ has |θ| ≤ π; each of exp and log commits a few roundings of size eps |θ|, so 8 eps π bounds the round trip
    theta = _vectors()
    back = rot.rotation_vector_from_quaternion(rot.quaternion_from_rotation_vector(theta))
    assert np.max(np.abs(back - theta)) <= 8 * EPS * np.pi


@pytest.mark.parametrize("angle", [1e-12, 0.99e-4, 1.01e-4, 1.0, np.pi - 1e-9])
def test_exp_log_round_trip_near_zero_and_pi_and_either_sign(angle):
    # relative to |θ|: the series near 0 and atan2 near π keep the error at rounding, 8 eps relative; -q is the same
    # rotation and must give the same θ
    theta = _axes(50, 3) * angle
    q = rot.quaternion_from_rotation_vector(theta)
    for sign in (1.0, -1.0):
        back = rot.rotation_vector_from_quaternion(sign * q)
        assert np.max(np.abs(back - theta)) <= 8 * EPS * angle


def test_exp_of_zero_and_log_of_identity():
    assert np.array_equal(rot.quaternion_from_rotation_vector(np.zeros(3)), [1.0, 0.0, 0.0, 0.0])
    assert np.array_equal(rot.rotation_vector_from_quaternion([1.0, 0.0, 0.0, 0.0]), np.zeros(3))
    assert np.array_equal(rot.rotation_vector_from_quaternion([-1.0, 0.0, 0.0, 0.0]), np.zeros(3))


def test_log_angle_is_in_zero_to_pi_for_any_rotation_vector():
    # rotation vectors up to 3 full turns map back to the same rotation with angle ≤ π (matrices agree to 16 eps:
    # the angles reach 6π, so the inputs of sin and cos carry rounding up to about 6π eps)
    theta = _axes(100, 5) * np.random.default_rng(6).uniform(0.0, 6 * np.pi, 100)[:, None]
    back = rot.rotation_vector_from_quaternion(rot.quaternion_from_rotation_vector(theta))
    assert np.all(np.linalg.norm(back, axis=1) <= np.pi * (1 + 2 * EPS))
    assert np.max(np.abs(_matrix(back) - _matrix(theta))) <= 16 * EPS * 6 * np.pi


def test_exp_matches_the_matrix_exponential():
    # expm of a skew matrix with norm ≤ π is accurate to a few eps; entries are ≤ 1, so 32 eps absolute
    theta = _vectors(40, 21)
    expected = np.array([sl.expm(rot.skew(t)) for t in theta])
    assert np.max(np.abs(_matrix(theta) - expected)) <= 32 * EPS


# ------------------------------------------------------------------------------------- matrices

def test_matrix_and_quaternion_round_trip():
    # Shepperd's method divides by the largest of 4w², 4x², 4y², 4z² (≥ 1/4), so each component is a few roundings
    # away; 8 eps absolute on components of size ≤ 1. The quaternion comes back with w ≥ 0.
    q = rot.quaternion_from_rotation_vector(_vectors(300, 31))
    q[::2] *= -1.0
    back = rot.quaternion_from_matrix(rot.matrix_from_quaternion(q))
    assert np.all(back[:, 0] >= 0.0)
    assert np.max(np.abs(back - np.where(q[:, :1] < 0, -q, q))) <= 8 * EPS
    # each of the four branches: identity (trace) and half turns about x, y and z (one diagonal entry largest)
    for theta in ([0.0, 0.0, 0.0], [np.pi, 0, 0], [0, np.pi, 0], [0, 0, np.pi], [0.1, 3.0, -0.2]):
        r = _matrix(np.array(theta, float))
        assert np.max(np.abs(rot.matrix_from_quaternion(rot.quaternion_from_matrix(r)) - r)) <= 8 * EPS


def test_matrices_are_orthogonal_with_unit_determinant():
    # RᵀR - I and det R - 1 are sums of a few products of entries ≤ 1: 8 eps
    r = _matrix(_vectors(300, 41))
    assert np.max(np.abs(np.einsum("nki,nkj->nij", r, r) - np.eye(3))) <= 8 * EPS
    assert np.max(np.abs(np.linalg.det(r) - 1.0)) <= 8 * EPS


def test_composition_matches_the_matrix_product():
    # R(p q) = R(p) R(q): each side is a few roundings of entries ≤ 1 (16 eps); the inverse gives Rᵀ
    p = rot.quaternion_from_rotation_vector(_vectors(100, 51))
    q = rot.quaternion_from_rotation_vector(_vectors(100, 52))
    product = rot.matrix_from_quaternion(rot.quaternion_multiply(p, q))
    assert np.max(np.abs(product - rot.matrix_from_quaternion(p) @ rot.matrix_from_quaternion(q))) <= 16 * EPS
    assert np.max(np.abs(rot.matrix_from_quaternion(rot.quaternion_inverse(p))
                         - np.swapaxes(rot.matrix_from_quaternion(p), -1, -2))) <= 8 * EPS


def test_relative_rotation_between_two_triads():
    # R_b = R_a exp(skew(θ)) with θ in the axes of a, angle ≤ π (16 eps on entries ≤ 1)
    q_a = rot.quaternion_from_rotation_vector(_vectors(100, 61) * 2.0)
    q_b = rot.quaternion_from_rotation_vector(_vectors(100, 62) * 2.0)
    theta = rot.relative_rotation(q_a, q_b)
    assert np.all(np.linalg.norm(theta, axis=1) <= np.pi * (1 + 2 * EPS))
    r_a, r_b = rot.matrix_from_quaternion(q_a), rot.matrix_from_quaternion(q_b)
    assert np.max(np.abs(r_a @ _matrix(theta) - r_b)) <= 16 * EPS
    assert np.max(np.abs(rot.relative_rotation(q_a, q_a))) <= 4 * EPS


def test_skew_is_the_cross_product():
    u, v = _vectors(20, 71), _vectors(20, 72)
    assert np.max(np.abs(np.einsum("nij,nj->ni", rot.skew(u), v) - np.cross(u, v))) <= 4 * EPS * np.pi ** 2


# ------------------------------------------------------------------------------------- multiplicative update

def test_full_turn_in_64_multiplicative_steps_returns_the_identity():
    # 64 updates of 2π/64 each about a fixed axis; each step adds a few roundings (≈ 64 · 4 eps ≈ 6e-14 at worst,
    # the random-walk sum is smaller): the registered 1e-13 on the matrix and on q = ±(1, 0, 0, 0)
    for axis in _axes(5, 81):
        q0 = np.array([1.0, 0.0, 0.0, 0.0])
        q = q0
        for _ in range(64):
            q = rot.update_quaternion(q, axis * (2 * np.pi / 64))
        assert np.max(np.abs(rot.matrix_from_quaternion(q) - np.eye(3))) <= 1e-13
        assert np.max(np.abs(np.abs(q) - q0)) <= 1e-13


def test_update_is_a_left_multiplication_by_the_spin():
    # global-axes spin: R(new) = exp(skew(spin)) R(old), 16 eps on entries ≤ 1
    q = rot.quaternion_from_rotation_vector(_vectors(50, 91))
    spin = _vectors(50, 92)
    new = rot.update_quaternion(q, spin)
    assert np.max(np.abs(np.linalg.norm(new, axis=1) - 1.0)) <= 2 * EPS
    assert np.max(np.abs(rot.matrix_from_quaternion(new) - _matrix(spin) @ rot.matrix_from_quaternion(q))) <= 16 * EPS


# ------------------------------------------------------------------------------------- tangent operator

def _spin_difference(theta, h=1e-3):
    """Columns δw_j of the spin exp(skew(θ + h e_j)) exp(skew(θ))ᵀ per unit h, by a fourth-order central difference."""
    r0 = _matrix(theta)
    columns = []
    for j in range(3):
        e = np.zeros(3)
        e[j] = h
        d = (-_matrix(theta + 2 * e) + 8 * _matrix(theta + e) - 8 * _matrix(theta - e) + _matrix(theta - 2 * e))
        columns.append(_axial(d @ r0.T) / (12 * h))
    return np.stack(columns, axis=-1)


@pytest.mark.parametrize("theta", list(_vectors(12, 101))
                         + [a * _axes(1, 102)[0] for a in (1e-9, 1.0 - 1e-6, 1.0 + 1e-6, np.pi - 1e-9, 5.0)])
def test_tangent_against_a_central_difference_of_exp(theta):
    # fourth-order stencil with h = 1e-3: truncation ≈ h⁴ |d⁵R| / 30 ≈ 1e-13 and rounding ≈ eps/h ≈ 2e-13; measured
    # ≤ 1.1e-12 over these angles, so 1e-10 (below any wrong coefficient, which is ≥ 1e-4 here)
    assert np.max(np.abs(_spin_difference(theta) - rot.tangent(theta))) <= 1e-10


def test_tangent_times_its_inverse_is_the_identity():
    # entries of T and T⁻¹ are ≤ about 3 for |θ| ≤ π: 16 eps absolute
    theta = np.concatenate([_vectors(200, 111), _axes(4, 112) * np.array([[1e-12], [0.999999], [1.000001],
                                                                          [np.pi - 1e-9]])])
    product = rot.tangent(theta) @ rot.tangent_inverse(theta)
    assert np.max(np.abs(product - np.eye(3))) <= 16 * EPS
    assert np.array_equal(rot.tangent(np.zeros(3)), np.eye(3))
    assert np.array_equal(rot.tangent_inverse(np.zeros(3)), np.eye(3))


def test_tangent_series_and_closed_forms_meet_at_the_switch():
    # the series (below |θ| = 1) and the closed forms (above) against the textbook closed forms evaluated in the
    # test at the same θ, on both sides of the switch: at |θ| ≈ 1 the closed forms lose at most a few eps to
    # cancellation, so 16 eps on entries ≤ 1
    axis = _axes(1, 121)[0]
    for a in (0.5, 1.0 - 1e-12, 1.0 + 1e-12, 2.0):
        s = rot.skew(axis * a)
        s2 = s @ s
        t = np.eye(3) + (1 - np.cos(a)) / a ** 2 * s + (a - np.sin(a)) / a ** 3 * s2
        t_inv = np.eye(3) - 0.5 * s + (1 - 0.5 * a / np.tan(0.5 * a)) / a ** 2 * s2
        assert np.max(np.abs(rot.tangent(axis * a) - t)) <= 16 * EPS
        assert np.max(np.abs(rot.tangent_inverse(axis * a) - t_inv)) <= 16 * EPS


# ------------------------------------------------------------------------------------- shapes and errors

def test_single_values_and_stacks_give_the_same_results():
    theta = _vectors(6, 131).reshape(2, 3, 3)
    q = rot.quaternion_from_rotation_vector(theta)
    assert q.shape == (2, 3, 4)
    for i in range(2):
        for j in range(3):
            single = rot.quaternion_from_rotation_vector(theta[i, j])
            assert np.array_equal(single, q[i, j])
            assert np.array_equal(rot.rotation_vector_from_quaternion(single),
                                  rot.rotation_vector_from_quaternion(q)[i, j])
            assert np.array_equal(rot.matrix_from_quaternion(single), rot.matrix_from_quaternion(q)[i, j])
            assert np.array_equal(rot.tangent(theta[i, j]), rot.tangent(theta)[i, j])
            assert np.array_equal(rot.tangent_inverse(theta[i, j]), rot.tangent_inverse(theta)[i, j])
    r = rot.matrix_from_quaternion(q)
    assert rot.quaternion_from_matrix(r).shape == (2, 3, 4)
    assert rot.skew(theta).shape == (2, 3, 3, 3)
    assert rot.update_quaternion(q, theta).shape == (2, 3, 4)
    assert rot.relative_rotation(q, q[::-1]).shape == (2, 3, 3)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_non_finite_input_is_refused(bad):
    vector = np.array([[0.1, 0.2, 0.3], [0.0, bad, 0.0]])
    quaternion = np.array([[1.0, 0.0, 0.0, 0.0], [bad, 0.0, 0.0, 0.0]])
    matrix = np.stack([np.eye(3), np.eye(3)])
    matrix[1, 2, 2] = bad
    vector_functions = (rot.quaternion_from_rotation_vector, rot.skew, rot.tangent, rot.tangent_inverse)
    for f in vector_functions:
        with pytest.raises(ValueError, match="finite"):
            f(vector)
    for f in (rot.rotation_vector_from_quaternion, rot.matrix_from_quaternion, rot.quaternion_inverse):
        with pytest.raises(ValueError, match="finite"):
            f(quaternion)
    with pytest.raises(ValueError, match="finite"):
        rot.quaternion_multiply(quaternion, quaternion)
    with pytest.raises(ValueError, match="finite"):
        rot.quaternion_from_matrix(matrix)
    with pytest.raises(ValueError, match="finite"):
        rot.update_quaternion(quaternion, np.zeros((2, 3)))
    with pytest.raises(ValueError, match="finite"):
        rot.update_quaternion(np.array([1.0, 0, 0, 0]), vector)
    with pytest.raises(ValueError, match="finite"):
        rot.relative_rotation(quaternion, np.array([1.0, 0, 0, 0]))


def test_wrong_shapes_and_non_rotations_are_refused():
    with pytest.raises(ValueError, match="trailing shape"):
        rot.quaternion_from_rotation_vector([1.0, 2.0])
    with pytest.raises(ValueError, match="trailing shape"):
        rot.matrix_from_quaternion(1.0)
    with pytest.raises(ValueError, match="unit quaternion"):
        rot.rotation_vector_from_quaternion([2.0, 0.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="rotation"):
        rot.quaternion_from_matrix(2.0 * np.eye(3))
    with pytest.raises(ValueError, match="rotation"):
        rot.quaternion_from_matrix(np.diag([1.0, 1.0, -1.0]))
    with pytest.raises(ValueError, match="2π"):
        rot.tangent_inverse([2 * np.pi, 0.0, 0.0])
