# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The spectral split's closed-form 2x2 positive part equals the einsum form it replaced.

S1a of the speed registration: eps+ and its derivative agree with the earlier implementation (kept verbatim
below) to 1e-12 relative, on random strains of every sign pattern and on the cases where the derivative is at
risk: nearly equal eigenvalues, the sign boundary, zero strain and exactly equal eigenvalues.
"""
import numpy as np
import pytest

from galerkin.phase_field_fracture2d import _UNIT_TENSORS, _positive_part, _tensor, _voigt_stress, energy_density

TOLERANCE = 1e-12


def _einsum_positive_part(strain):
    """The implementation before the closed form (galerkin.phase_field_fracture2d, 2026-12-22)."""
    eps = _tensor(strain)
    m = (strain[:, 0] + strain[:, 1]) / 2
    r = np.hypot((strain[:, 0] - strain[:, 1]) / 2, strain[:, 2] / 2)
    e1, e2 = m + r, m - r
    plus = np.zeros_like(eps)
    deriv = np.zeros((len(strain), 3, 3))
    both_pos = e2 >= 0
    plus[both_pos] = eps[both_pos]
    deriv[both_pos] = np.diag([1.0, 1.0, 0.5])
    mixed = (e1 > 0) & (e2 < 0)
    if np.any(mixed):
        em, e1m, e2m, rm = eps[mixed], e1[mixed], e2[mixed], r[mixed]
        p1 = (em - e2m[:, None, None] * np.eye(2)) / (2 * rm)[:, None, None]
        p2 = np.eye(2) - p1
        plus[mixed] = e1m[:, None, None] * p1
        ratio = e1m / (2 * rm)
        for j in range(3):
            de = _UNIT_TENSORS[j]
            d_plus = (np.einsum("tij,jk,tkl->til", p1, de, p1)
                      + ratio[:, None, None] * (np.einsum("tij,jk,tkl->til", p1, de, p2)
                                                + np.einsum("tij,jk,tkl->til", p2, de, p1)))
            deriv[mixed, :, j] = _voigt_stress(d_plus)
    return plus, deriv


def _strain_from_eigen(e1, e2, angle):
    """Engineering strains [exx, eyy, gamma_xy] with eigenvalues e1, e2 and principal angle."""
    c, s = np.cos(angle), np.sin(angle)
    exx = e1 * c ** 2 + e2 * s ** 2
    eyy = e1 * s ** 2 + e2 * c ** 2
    exy = (e1 - e2) * c * s
    return np.column_stack([exx, eyy, 2 * exy])


def _assert_equal(strain):
    plus, deriv = _positive_part(strain)
    plus0, deriv0 = _einsum_positive_part(strain)
    scale = np.maximum(np.abs(strain).max(axis=1), np.finfo(float).tiny)
    plus_error = np.abs(plus - plus0).max(axis=(1, 2)) / scale
    deriv_error = np.abs(deriv - deriv0).max(axis=(1, 2)) / np.maximum(np.abs(deriv0).max(axis=(1, 2)), 1.0)
    assert plus_error.max() <= TOLERANCE, plus_error.max()
    assert deriv_error.max() <= TOLERANCE, deriv_error.max()
    return plus_error.max(), deriv_error.max()


def test_s1a_random_strains_of_every_sign_pattern():
    rng = np.random.default_rng(20261222)
    n = 1_000_000
    magnitude = 10.0 ** rng.uniform(-6, -2, n)
    strain = rng.uniform(-1, 1, (n, 3)) * magnitude[:, None]
    e1, e2 = rng.uniform(-1, 1, (2, n)) * magnitude
    rotated = _strain_from_eigen(np.maximum(e1, e2), np.minimum(e1, e2), rng.uniform(0, np.pi, n))
    _assert_equal(np.vstack([strain, rotated]))


@pytest.mark.parametrize("gap", [1e-4, 1e-8, 1e-12])
def test_s1a_nearly_equal_eigenvalues(gap):
    # r / |m| = gap: mixed signs need |m| < r, so these sit on either side of the mixed set
    rng = np.random.default_rng(7)
    angle = rng.uniform(0, np.pi, 2000)
    for m in (1e-3, -1e-3):
        r = gap * abs(m)
        _assert_equal(_strain_from_eigen(np.full(2000, m + r), np.full(2000, m - r), angle))
    # mixed signs with nearly equal magnitude of e1 and -e2 (m small against r)
    r = 1e-3
    for m in (gap * r, -gap * r):
        _assert_equal(_strain_from_eigen(np.full(2000, m + r), np.full(2000, m - r), angle))


@pytest.mark.parametrize("ratio", [1e-14, -1e-14])
def test_s1a_the_sign_boundary(ratio):
    rng = np.random.default_rng(11)
    e1 = 10.0 ** rng.uniform(-6, -2, 2000)
    _assert_equal(_strain_from_eigen(e1, ratio * e1, rng.uniform(0, np.pi, 2000)))
    _assert_equal(_strain_from_eigen(-ratio * e1, -e1, rng.uniform(0, np.pi, 2000)))


def test_s1a_zero_strain_and_equal_eigenvalues():
    zero = np.zeros((5, 3))
    _assert_equal(zero)
    plus, deriv = _positive_part(zero)
    assert np.all(plus == 0) and np.array_equal(deriv, np.broadcast_to(np.diag([1.0, 1.0, 0.5]), (5, 3, 3)))
    equal = np.array([[1e-3, 1e-3, 0.0], [-1e-3, -1e-3, 0.0], [2e-7, 2e-7, 0.0]])
    _assert_equal(equal)


def test_s1a_the_energy_density_tangent_still_matches_finite_differences():
    rng = np.random.default_rng(3)
    strain = _strain_from_eigen(rng.uniform(0.2, 1, 200) * 1e-3, -rng.uniform(0.2, 1, 200) * 1e-3,
                                rng.uniform(0, np.pi, 200))
    args = dict(youngs_modulus=210e9, poisson_ratio=0.3, plane="strain", split="spectral")
    _, _, sp, sm, cp, cm = energy_density(strain, **args)
    h = 1e-9
    for j in range(3):
        step = np.zeros(3)
        step[j] = h
        plus = energy_density(strain + step, tangent=False, **args)
        minus = energy_density(strain - step, tangent=False, **args)
        fd_p = (plus[2] - minus[2]) / (2 * h)
        fd_m = (plus[3] - minus[3]) / (2 * h)
        assert np.abs(fd_p - cp[:, :, j]).max() <= 1e-5 * np.abs(cp).max()
        assert np.abs(fd_m - cm[:, :, j]).max() <= 1e-5 * np.abs(cm).max()
