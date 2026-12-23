# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The closed-form symmetric 2x2 matrix functions of the log-conformation stress (galerkin._log_conformation):
exp, exp(-A) - I, log and the Frechet derivatives of exp and log, against SciPy's expm and logm, the Taylor series,
an exact construction from eigenvalues, and central differences. Equal and nearly equal eigenvalues (spread 1e-9 of
the scale) are included: the closed forms are smooth through equal eigenvalues.

The bounds were set when the tests were written, after the functions were checked once against the same
references (measured: exp 6e-14, round trip 4e-15, derivatives 5e-10 at scale 1).
"""
import numpy as np
import pytest
import scipy.linalg as sl

from galerkin import _log_conformation as lc

SCALES = [1e-9, 1e-3, 0.3, 1.0]


def _symmetric(rng, n, scale):
    M = rng.normal(size=(n, 2, 2)) * scale
    return 0.5 * (M + M.transpose(0, 2, 1))


def _cases(scale, seed=1):
    rng = np.random.default_rng(seed)
    A = _symmetric(rng, 120, scale)
    A[:30] = np.eye(2) * rng.normal(size=(30, 1, 1)) * scale + _symmetric(rng, 30, 1e-9 * scale)   # nearly equal
    A[30:40] = np.eye(2) * rng.normal(size=(10, 1, 1)) * scale                                      # equal
    return A, _symmetric(rng, 120, 1.0)


def _relative(X, Y, floor=0.0):
    return float(np.max(np.abs(X - Y) / np.maximum(np.max(np.abs(Y), axis=(-2, -1)), floor)[..., None, None]))


@pytest.mark.parametrize("scale", SCALES, ids=str)
def test_exp_matches_scipy(scale):
    A, _ = _cases(scale)
    assert _relative(lc.expm(A), np.array([sl.expm(a) for a in A])) <= 1e-12


@pytest.mark.parametrize("scale", SCALES, ids=str)
def test_exp_minus_one_has_no_cancellation(scale):
    A, _ = _cases(scale)
    got = lc.expm1_negative(A)
    if scale < 1e-2:          # the Taylor series to fifth order is exact to rounding at these scales
        A2 = A @ A
        ref = -A + A2 / 2 - A2 @ A / 6 + A2 @ A2 / 24 - A2 @ A2 @ A / 120
        assert float(np.max(np.abs(got - ref) / np.max(np.abs(A), axis=(1, 2))[:, None, None])) <= 1e-13
    else:
        ref = np.array([sl.expm(-a) for a in A]) - np.eye(2)
        assert _relative(got, ref, floor=1.0) <= 1e-12


@pytest.mark.parametrize("scale", SCALES, ids=str)
def test_log_inverts_exp(scale):
    A, _ = _cases(scale)
    assert float(np.max(np.abs(lc.logm(lc.expm(A)) - A))) <= 1e-13 * max(scale, 1.0)


def test_log_of_widely_spread_eigenvalues():
    rng = np.random.default_rng(2)
    theta = rng.uniform(0, np.pi, 100)
    lam = 10.0 ** rng.uniform(-3, 3, (100, 2))
    c, s = np.cos(theta), np.sin(theta)
    Q = np.stack([np.stack([c, -s], -1), np.stack([s, c], -1)], -2)
    C = Q @ (lam[:, :, None] * np.eye(2)) @ Q.transpose(0, 2, 1)
    exact = Q @ (np.log(lam)[:, :, None] * np.eye(2)) @ Q.transpose(0, 2, 1)
    assert _relative(lc.logm(C), exact) <= 1e-11


@pytest.mark.parametrize("scale", SCALES, ids=str)
@pytest.mark.parametrize("function", ["exp", "log"])
def test_frechet_derivative_against_central_differences(scale, function):
    A, H = _cases(scale)
    if function == "exp":
        f, df, X, unit = lc.expm, lc.expm_derivative, A, np.ones((len(A), 1, 1))
    else:
        X = lc.expm(A)
        f, df, unit = lc.logm, lc.logm_derivative, np.min(np.linalg.eigvalsh(X), axis=1)[:, None, None]
    exact = df(X, H)
    best = np.full(len(X), np.inf)
    for k in range(3, 10):
        t = 10.0 ** -k * unit
        central = (f(X + t * H) - f(X - t * H)) / (2 * t)
        best = np.minimum(best, np.max(np.abs(central - exact), axis=(1, 2)) / np.max(np.abs(exact), axis=(1, 2)))
    assert float(best.max()) <= 1e-6


def test_shapes_broadcast():
    A, H = _cases(0.3)
    grid = A[:12].reshape(3, 4, 2, 2)
    assert lc.expm(grid).shape == (3, 4, 2, 2)
    assert np.array_equal(lc.expm(grid).reshape(12, 2, 2), lc.expm(A[:12]))
    assert lc.logm_derivative(lc.expm(grid), H[:12].reshape(3, 4, 2, 2)).shape == (3, 4, 2, 2)


@pytest.mark.parametrize("bad", [np.array([[1.0, 0.0], [0.0, -1e-3]]), np.array([[1.0, 2.0], [2.0, 1.0]]),
                                 np.array([[np.nan, 0.0], [0.0, 1.0]]), np.zeros((2, 2))],
                         ids=["negative", "indefinite", "nan", "zero"])
def test_log_refuses_matrices_that_are_not_positive_definite(bad):
    with pytest.raises(ValueError, match="logm"):
        lc.logm(bad)
    with pytest.raises(ValueError, match="logm_derivative"):
        lc.logm_derivative(bad, np.eye(2))


@pytest.mark.parametrize("scale", SCALES + [3.0], ids=str)
def test_log_derivative_at_exp_against_the_eigen_decomposition(scale):
    """D log(e^P)[H] written in P against Q (F o (Q^T H Q)) Q^T from numpy's eigh (added with the solver)."""
    A, H = _cases(scale)
    w, Q = np.linalg.eigh(A)
    lam = np.exp(w)
    F = np.empty_like(A)
    F[:, 0, 0], F[:, 1, 1] = 1 / lam[:, 0], 1 / lam[:, 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        off = np.where(np.abs(w[:, 0] - w[:, 1]) > 1e-6 * max(scale, 1.0),
                       (w[:, 0] - w[:, 1]) / (lam[:, 0] - lam[:, 1]), np.exp(-0.5 * (w[:, 0] + w[:, 1])))
    F[:, 0, 1] = F[:, 1, 0] = off
    exact = Q @ (F * (np.swapaxes(Q, 1, 2) @ H @ Q)) @ np.swapaxes(Q, 1, 2)
    got = lc.log_derivative_at_exp(A, H)
    near = np.abs(w[:, 0] - w[:, 1]) <= 1e-6 * max(scale, 1.0)      # the eigh reference is only O(spread) there
    tol = np.where(near, 1e-6, 1e-12)
    err = np.max(np.abs(got - exact), axis=(1, 2)) / np.max(np.abs(exact), axis=(1, 2))
    assert np.all(err <= tol), float(err.max())


@pytest.mark.parametrize("scale", SCALES, ids=str)
def test_complex_steps_are_exact_derivatives(scale):
    """The functions accept complex arguments (q written for r^2, series branch on the real part): a complex step
    of exp gives its Frechet derivative to rounding, also through equal eigenvalues."""
    A, H = _cases(scale)
    step = 1e-30
    got = lc.expm(A + 1j * step * H).imag / step
    exact = lc.expm_derivative(A, H)
    assert _relative(got, exact, floor=1e-300) <= 1e-13
    X = lc.Exponential(A + 1j * step * H)
    parts = np.stack(X.minus_identity3(), -1).imag / step
    ref = np.stack([exact[:, 0, 0], exact[:, 0, 1], exact[:, 1, 1]], -1)
    assert float(np.max(np.abs(parts - ref) / np.max(np.abs(ref), axis=1, keepdims=True))) <= 1e-13
