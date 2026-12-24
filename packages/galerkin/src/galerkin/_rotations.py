# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Finite rotations: unit quaternions, rotation vectors, rotation matrices and the tangent operator.

Package-private, NumPy only. A quaternion is (w, x, y, z), scalar first, with the Hamilton product, and stands for
the rotation matrix R(q) with R(q) v = q v q*; so R(p q) = R(p) R(q). q and -q are the same rotation. A rotation
vector θ (rad) is the axis times the angle: R = exp(skew(θ)). A spin δw is an incremental rotation vector in global
(spatial) axes, applied on the left: R ← exp(skew(δw)) R.

Every function takes one value or a stack of them along leading axes: a quaternion has shape (..., 4), a vector
(..., 3) and a matrix (..., 3, 3). Non-finite input, a wrong trailing shape, a quaternion that is not of unit norm
(within 1e-6) and a matrix that is not a rotation (within 1e-6) raise ValueError.

Near the angles where the closed forms are 0/0 (θ → 0) the functions use Taylor series, so they stay accurate to
rounding there; the log map works from atan2, so it is accurate up to and at the angle π.
"""
import math

import numpy as np

__all__ = ["quaternion_multiply", "quaternion_inverse", "quaternion_from_rotation_vector",
           "rotation_vector_from_quaternion", "matrix_from_quaternion", "quaternion_from_matrix",
           "update_quaternion", "relative_rotation", "skew", "tangent", "tangent_inverse"]

#: tolerated deviation of |q| from 1 and of RᵀR from I before an input is refused
_UNIT = 1e-6

#: below this argument sin(x)/x and x/sin(x) use their series to x^4 (the next term is below 1e-26)
_SINC_SERIES = 1e-4

#: below this angle the tangent coefficients use their series (truncation below 1e-17 relative); above it the
#: closed forms lose at most a few rounding units to cancellation
_TANGENT_SERIES = 1.0

# (a - sin a)/a^3 = sum_k (-1)^k a^(2k)/(2k+3)!
_C2 = tuple((-1) ** k / math.factorial(2 * k + 3) for k in range(10))
# (1 - (a/2) cot(a/2))/a^2 = sum_{n>=1} |B_2n| a^(2n-2)/(2n)!, Bernoulli numbers B_2 ... B_24
_BERNOULLI = (1 / 6, 1 / 30, 1 / 42, 1 / 30, 5 / 66, 691 / 2730, 7 / 6, 3617 / 510, 43867 / 798, 174611 / 330,
              854513 / 138, 236364091 / 2730)
_C3 = tuple(b / math.factorial(2 * n + 2) for n, b in enumerate(_BERNOULLI))


# ------------------------------------------------------------------------------------- input checks

def _array(value, name, tail):
    a = np.asarray(value, dtype=float)
    if a.ndim < len(tail) or a.shape[a.ndim - len(tail):] != tail:
        raise ValueError(f"{name} must have trailing shape {tail} (got shape {a.shape})")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    return a


def _vector(value, name):
    return _array(value, name, (3,))


def _quaternion(value, name, unit=True):
    q = _array(value, name, (4,))
    if unit:
        norm = np.linalg.norm(q, axis=-1)
        if np.any(np.abs(norm - 1.0) > _UNIT):
            raise ValueError(f"{name} must be a unit quaternion (|q| = 1 within {_UNIT:g})")
        q = q / norm[..., None]
    return q


def _horner(coefficients, x):
    out = np.full_like(x, coefficients[-1])
    for c in coefficients[-2::-1]:
        out = out * x + c
    return out


def _sinc(x):
    """sin(x)/x for x >= 0."""
    small = x < _SINC_SERIES
    safe = np.where(small, 1.0, x)
    x2 = x * x
    return np.where(small, 1.0 - x2 / 6.0 + x2 * x2 / 120.0, np.sin(safe) / safe)


# ------------------------------------------------------------------------------------- quaternions

def quaternion_multiply(p, q):
    """Hamilton product p q, the rotation R(p) R(q)."""
    p = _quaternion(p, "p", unit=False)
    q = _quaternion(q, "q", unit=False)
    pw, pv = p[..., :1], p[..., 1:]
    qw, qv = q[..., :1], q[..., 1:]
    w = pw * qw - np.sum(pv * qv, axis=-1, keepdims=True)
    v = pw * qv + qw * pv + np.cross(pv, qv)
    return np.concatenate([w, v], axis=-1)


def quaternion_inverse(q):
    """The inverse of a unit quaternion, its conjugate q* = (w, -x, -y, -z): the rotation R(q)ᵀ.

    (Named for what it does: the package's convention scan reserves the word for complex conjugation.)"""
    q = _quaternion(q, "q")
    return q * np.array([1.0, -1.0, -1.0, -1.0])


def quaternion_from_rotation_vector(rotation_vector):
    """The exponential map: q = (cos(a/2), sin(a/2) θ/a), a = |θ|, for a rotation vector θ of any length."""
    theta = _vector(rotation_vector, "rotation_vector")
    half = 0.5 * np.linalg.norm(theta, axis=-1)
    w = np.cos(half)
    v = 0.5 * _sinc(half)[..., None] * theta
    return np.concatenate([w[..., None], v], axis=-1)


def rotation_vector_from_quaternion(q):
    """The log map: the rotation vector θ with angle |θ| in [0, π] and R(q) = exp(skew(θ)).

    q and -q give the same θ (the sign is taken so that w >= 0). At exactly π both ±θ are the rotation; the one with
    the sign of q's vector part (after w >= 0) is returned."""
    q = _quaternion(q, "q")
    q = np.where(q[..., :1] < 0.0, -q, q)
    w, v = q[..., 0], q[..., 1:]
    s = np.linalg.norm(v, axis=-1)
    half = np.arctan2(s, w)                              # a/2 in [0, π/2]
    # θ = (a / sin(a/2)) v = 2 (h / sin h) v with h = a/2; sin h = s / |q| = s after normalisation
    small = half < _SINC_SERIES
    safe_s = np.where(small, 1.0, s)
    h2 = half * half
    factor = np.where(small, 2.0 * (1.0 + h2 / 6.0 + 7.0 * h2 * h2 / 360.0), 2.0 * half / safe_s)
    return factor[..., None] * v


def matrix_from_quaternion(q):
    """Rotation matrix R(q)."""
    q = _quaternion(q, "q")
    w, x, y, z = np.moveaxis(q, -1, 0)
    r = np.empty(q.shape[:-1] + (3, 3))
    r[..., 0, 0] = 1.0 - 2.0 * (y * y + z * z)
    r[..., 0, 1] = 2.0 * (x * y - w * z)
    r[..., 0, 2] = 2.0 * (x * z + w * y)
    r[..., 1, 0] = 2.0 * (x * y + w * z)
    r[..., 1, 1] = 1.0 - 2.0 * (x * x + z * z)
    r[..., 1, 2] = 2.0 * (y * z - w * x)
    r[..., 2, 0] = 2.0 * (x * z - w * y)
    r[..., 2, 1] = 2.0 * (y * z + w * x)
    r[..., 2, 2] = 1.0 - 2.0 * (x * x + y * y)
    return r


def quaternion_from_matrix(matrix):
    """Unit quaternion of a rotation matrix by Shepperd's method (w >= 0).

    Of 4w², 4x², 4y², 4z² the largest is formed from the trace or a diagonal entry, and the other three components
    from off-diagonal sums and differences divided by it, so no small number is divided by."""
    r = _array(matrix, "matrix", (3, 3))
    gram = np.einsum("...ki,...kj->...ij", r, r) - np.eye(3)
    if np.any(np.max(np.abs(gram), axis=(-2, -1)) > _UNIT) or np.any(np.linalg.det(r) <= 0.0):
        raise ValueError(f"matrix must be a rotation (orthogonal within {_UNIT:g}, det = +1)")
    r00, r11, r22 = r[..., 0, 0], r[..., 1, 1], r[..., 2, 2]
    d = np.stack([r00 + r11 + r22, r00, r11, r22], axis=-1)
    case = np.argmax(d, axis=-1)
    a21, a02, a10 = r[..., 2, 1] - r[..., 1, 2], r[..., 0, 2] - r[..., 2, 0], r[..., 1, 0] - r[..., 0, 1]
    s01, s02, s12 = r[..., 0, 1] + r[..., 1, 0], r[..., 0, 2] + r[..., 2, 0], r[..., 1, 2] + r[..., 2, 1]
    # 4 * (the largest component)^2, then each column holds 4 * that component times (w, x, y, z)
    big = np.stack([1.0 + d[..., 0], 1.0 + 2.0 * r00 - d[..., 0], 1.0 + 2.0 * r11 - d[..., 0],
                    1.0 + 2.0 * r22 - d[..., 0]], axis=-1)
    big = np.take_along_axis(big, case[..., None], axis=-1)[..., 0]
    rows = np.stack([np.stack([big, a21, a02, a10], -1),
                     np.stack([a21, big, s01, s02], -1),
                     np.stack([a02, s01, big, s12], -1),
                     np.stack([a10, s02, s12, big], -1)], axis=-2)
    q = np.take_along_axis(rows, case[..., None, None], axis=-2)[..., 0, :]
    q = q / (2.0 * np.sqrt(big))[..., None]
    q = np.where(q[..., :1] < 0.0, -q, q)
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def update_quaternion(q, spin):
    """The multiplicative update q ← exp(spin/2) q for a spin in global axes, renormalised to |q| = 1."""
    q = _quaternion(q, "q")
    dq = quaternion_from_rotation_vector(_vector(spin, "spin"))
    out = quaternion_multiply(dq, q)
    return out / np.linalg.norm(out, axis=-1, keepdims=True)


def relative_rotation(q_a, q_b):
    """Rotation vector θ, in the axes of triad a, of triad b relative to a: R(q_b) = R(q_a) exp(skew(θ)).

    It is the log map of q_a* q_b, so its angle is in [0, π]."""
    q_a = _quaternion(q_a, "q_a")
    q_b = _quaternion(q_b, "q_b")
    return rotation_vector_from_quaternion(quaternion_multiply(quaternion_inverse(q_a), q_b))


# ------------------------------------------------------------------------------------- tangent operator

def skew(vector):
    """The skew matrix S(v) with S(v) u = v × u."""
    v = _vector(vector, "vector")
    x, y, z = np.moveaxis(v, -1, 0)
    o = np.zeros_like(x)
    return np.stack([np.stack([o, -z, y], -1), np.stack([z, o, -x], -1), np.stack([-y, x, o], -1)], axis=-2)


def _tangent_terms(theta):
    a = np.linalg.norm(theta, axis=-1)
    s = skew(theta)
    return a, s, np.einsum("...ij,...jk->...ik", s, s)


def tangent(rotation_vector):
    """T(θ) with δw = T(θ) δθ: the spin (global axes) of the rotation exp(skew(θ + δθ)) exp(skew(θ))ᵀ to first order.

    T = I + ((1 - cos a)/a²) S + ((a - sin a)/a³) S², S = skew(θ), a = |θ|; T(0) = I."""
    theta = _vector(rotation_vector, "rotation_vector")
    a, s, s2 = _tangent_terms(theta)
    c1 = 0.5 * _sinc(0.5 * a) ** 2                       # (1 - cos a)/a² = (sin(a/2)/(a/2))²/2, no cancellation
    small = a < _TANGENT_SERIES
    safe = np.where(small, 1.0, a)
    c2 = np.where(small, _horner(_C2, a * a), (safe - np.sin(safe)) / safe ** 3)
    return np.eye(3) + c1[..., None, None] * s + c2[..., None, None] * s2


def tangent_inverse(rotation_vector):
    """T(θ)⁻¹, mapping a spin to the rotation-vector increment: δθ = T(θ)⁻¹ δw.

    T⁻¹ = I - S/2 + ((1 - (a/2) cot(a/2))/a²) S². T is singular at a = 2π; the inverse is given for |θ| < 2π."""
    theta = _vector(rotation_vector, "rotation_vector")
    a, s, s2 = _tangent_terms(theta)
    if np.any(a >= 2.0 * np.pi):
        raise ValueError("tangent_inverse needs |rotation_vector| < 2π (T is singular at 2π)")
    small = a < _TANGENT_SERIES
    safe = np.where(small, 1.0, a)
    half = 0.5 * safe
    c3 = np.where(small, _horner(_C3, a * a), (1.0 - half * np.cos(half) / np.sin(half)) / safe ** 2)
    return np.eye(3) - 0.5 * s + c3[..., None, None] * s2
