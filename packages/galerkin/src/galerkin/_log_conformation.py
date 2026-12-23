# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private matrix functions of symmetric 2x2 matrices, in closed form, for the log-conformation stress of
galerkin.viscoelastic_flow2d.

Arrays hold symmetric 2x2 matrices in their last two axes, shape (..., 2, 2). For A = [[a, b], [b, d]] with mean
m = (a + d) / 2, B = A - m I and q = ((a - d) / 2)^2 + b^2 (B^2 = q I; the eigenvalues are m +- sqrt(q)) a scalar
function f acts as

    f(A) = (f(m + r) + f(m - r)) / 2 I + D(m, r) B,     D = (f(m + r) - f(m - r)) / (2 r),   r = sqrt(q),

D the divided difference of f over the two eigenvalues. Both coefficients are even in r, so every function here is
written in q, not r: e^m cosh(r) and e^m sinh(r)/r for exp, atanh(r/m)/r for log, each with its power series in q
below a fixed threshold. Nothing divides by r and nothing takes |.|, so the functions are smooth (analytic) through
equal eigenvalues (q = 0) and accept complex arguments: complex-step derivatives of them are exact to rounding (the
series branch is chosen on the real part of q). The Frechet derivatives follow the Daleckii–Krein formula; they are
evaluated without eigenvectors as derivatives of the closed forms above (exact, also at q = 0).

``log_derivative_at_exp(P, H)`` is D log(C)[H] at C = exp(P), written in P itself (no det(C), which cancels when the
eigenvalues of C are far apart): with the spectral projectors (I +- B/r)/2 of P,

    D log(e^P)[H] = e^-m [ (cosh r + r/sinh r)/2 H + (cosh r - r/sinh r)/(2 q) B H B - sinh(r)/r (B H + H B)/2 ].

NumPy only; no loops over matrices.
"""
import numpy as np

_Q_SERIES = 1.0         # below this real part of q (r < 1) the sinh/cosh functions use their series in q
_X2_SERIES = 0.25       # below this (r/m)^2 the atanh ratio uses its series
_TERMS = 14             # at most this many sinh/cosh series terms in q (truncation below 1e-28 at q = 1)
_ATANH_TERMS = 32       # atanh series terms in x^2 (truncation below 1e-19 at x^2 = 1/4)


def _array(A):
    """A as a float array, or complex if it is complex (complex-step evaluation)."""
    A = np.asarray(A)
    return A if np.iscomplexobj(A) else np.asarray(A, dtype=float)


def _parts(A):
    """(m, q, B): the mean, the squared half-spread and B = A - m I of symmetric 2x2 matrices (..., 2, 2)."""
    a, b, d = A[..., 0, 0], 0.5 * (A[..., 0, 1] + A[..., 1, 0]), A[..., 1, 1]
    m = 0.5 * (a + d)
    h = 0.5 * (a - d)
    q = h * h + b * b
    B = np.empty_like(A)
    B[..., 0, 0], B[..., 1, 1] = h, -h
    B[..., 0, 1] = B[..., 1, 0] = b
    return m, q, B


def _root(q, small):
    """sqrt(q) where not small (1 elsewhere, unused)."""
    return np.sqrt(np.where(small, 1.0, q))


def _terms(qs):
    """The number of series terms for |q| <= max |qs| (< _Q_SERIES): q^K / K! below 1e-19."""
    top = float(np.max(np.abs(qs))) if qs.size else 0.0
    k, term = 1, top
    while term > 1e-19 and k < _TERMS:
        k += 1
        term *= top / ((2 * k - 1) * (2 * k))
    return k


def _sinh_parts(q):
    """(cosh r, sinh(r)/r, d(sinh(r)/r)/dq, (sinh(r)/r - 1)/q, cosh r - 1) as functions of q = r^2, smooth at
    q = 0 (Horner sums of the series below _Q_SERIES; the closed forms above, where they do not cancel)."""
    small = np.real(q) < _Q_SERIES
    qs = np.where(small, q, 0.0)
    K = _terms(qs[small]) if np.any(small) else 1
    # cosh = sum q^k/(2k)!, sinhc = sum q^k/(2k+1)!, g = sum q^k/(2k+3)!, dsinhc = sum (k+1) q^k/(2k+3)!,
    # (cosh - 1)/q = sum q^k/(2k+2)!
    cosh_s = np.full_like(qs, 1.0 / _factorial(2 * K))
    sinhc_s = np.full_like(qs, 1.0 / _factorial(2 * K + 1))
    g_s = np.full_like(qs, 1.0 / _factorial(2 * K + 3))
    d_s = np.full_like(qs, (K + 1) / _factorial(2 * K + 3))
    c_s = np.full_like(qs, 1.0 / _factorial(2 * K + 2))
    for k in range(K - 1, -1, -1):
        cosh_s = cosh_s * qs + 1.0 / _factorial(2 * k)
        sinhc_s = sinhc_s * qs + 1.0 / _factorial(2 * k + 1)
        g_s = g_s * qs + 1.0 / _factorial(2 * k + 3)
        d_s = d_s * qs + (k + 1) / _factorial(2 * k + 3)
        c_s = c_s * qs + 1.0 / _factorial(2 * k + 2)
    if np.all(small):
        return cosh_s, sinhc_s, d_s, g_s, c_s * qs
    r = _root(q, small)
    ql = np.where(small, 1.0, q)
    cosh_l, sinh_l = np.cosh(r), np.sinh(r)
    sinhc_l = sinh_l / r
    return (np.where(small, cosh_s, cosh_l), np.where(small, sinhc_s, sinhc_l),
            np.where(small, d_s, (cosh_l - sinhc_l) / (2 * ql)), np.where(small, g_s, (sinhc_l - 1) / ql),
            np.where(small, c_s * qs, 2.0 * np.sinh(0.5 * r) ** 2))


_FACTORIALS = [1.0]
for _k in range(1, 2 * _TERMS + 8):
    _FACTORIALS.append(_FACTORIALS[-1] * _k)


def _factorial(n):
    return _FACTORIALS[n]


def _atanh_parts(x2):
    """atanh(x)/x and d(atanh(x)/x)/d(x^2) on the series branch (x^2 < _X2_SERIES), as functions of x^2."""
    small = np.real(x2) < _X2_SERIES
    xs = np.where(small, x2, 0.0)
    s, ds, power = np.ones_like(xs), np.zeros_like(xs), np.ones_like(xs)       # power = x^(2k - 2)
    for k in range(1, _ATANH_TERMS):
        ds = ds + k * power / (2 * k + 1)
        power = power * xs
        s = s + power / (2 * k + 1)
    return small, s, ds


def _identity_like(A):
    eye = np.zeros_like(A)
    eye[..., 0, 0] = eye[..., 1, 1] = 1.0
    return eye


def expm(A):
    """exp(A) of symmetric 2x2 matrices: e^m (cosh(r) I + sinh(r)/r (A - m I))."""
    A = _array(A)
    m, q, B = _parts(A)
    cosh, sinhc, _, _, cosh_minus_1 = _sinh_parts(q)
    e = np.exp(m)
    return (e * cosh)[..., None, None] * _identity_like(A) + (e * sinhc)[..., None, None] * B


def expm1_negative(A):
    """exp(-A) - I of symmetric 2x2 matrices, accurate when A is small (no cancellation):
    (e^-m cosh(r) - 1) I - e^-m sinh(r)/r (A - m I), with e^-m cosh(r) - 1 = expm1(-m) cosh(r) + (cosh(r) - 1)."""
    A = _array(A)
    m, q, B = _parts(A)
    cosh, sinhc, _, _, cosh_minus_1 = _sinh_parts(q)
    diag = np.expm1(-m) * cosh + cosh_minus_1
    return diag[..., None, None] * _identity_like(A) - (np.exp(-m) * sinhc)[..., None, None] * B


def _spd(C, name):
    """(m, q, B, det) of symmetric positive definite 2x2 matrices; det = a d - b^2 directly (not m^2 - q, which
    cancels when the eigenvalues are far apart). Refuses matrices that are not finite and positive definite (judged
    on the real part)."""
    if not np.all(np.isfinite(C)):
        raise ValueError(f"{name}: every matrix must be finite")
    m, q, B = _parts(C)
    b = 0.5 * (C[..., 0, 1] + C[..., 1, 0])
    det = C[..., 0, 0] * C[..., 1, 1] - b * b
    if not (np.all(np.real(m) > 0) and np.all(np.real(det) > 0)):
        raise ValueError(f"{name}: every matrix must be symmetric positive definite")
    return m, q, B, det


def _log_parts(m, q, det):
    """(half_log_det, s, ds, x2) for log: x2 = q / m^2, s = atanh(x)/x, ds = d s / d(x^2), with atanh(x) =
    log(m + r) - log(det) / 2 on the closed-form branch (exact also as x -> 1)."""
    x2 = q / m ** 2
    small, s, ds = _atanh_parts(x2)
    r = _root(q, small)
    x = r / m
    xl = np.where(small, 0.75, x)
    atanh = np.log(m + r) - 0.5 * np.log(det)
    one_minus_x2 = det / m ** 2
    s = np.where(small, s, atanh / xl)
    ds = np.where(small, ds, 0.5 * (xl / one_minus_x2 - atanh) / xl ** 3)
    return 0.5 * np.log(det), s, ds, x2


def logm(C):
    """log(C) of symmetric positive definite 2x2 matrices: log(det C) / 2 I + atanh(r / m) / r (C - m I).
    Refuses matrices that are not finite and positive definite."""
    C = _array(C)
    m, q, B, det = _spd(C, "logm")
    half_log_det, s, _, _ = _log_parts(m, q, det)
    return half_log_det[..., None, None] * _identity_like(C) + (s / m)[..., None, None] * B


def _dot(B, dB):
    """(B : dB) / 2 = r dr for the traceless parts B, dB."""
    return 0.5 * np.sum(B * dB, axis=(-2, -1))


def expm_derivative(A, H):
    """The Frechet derivative of exp at symmetric A in the symmetric direction H, (..., 2, 2) each."""
    A, H = _array(A), _array(H)
    m, q, B = _parts(A)
    dm, _, dB = _parts(H)
    dq = 2.0 * _dot(B, dB)                                         # dq = 2 r dr = B : dB
    cosh, sinhc, dsinhc, _, _ = _sinh_parts(q)
    e = np.exp(m)
    eye = _identity_like(A)
    # d cosh(r) / dq = sinh(r) / (2 r)
    d_diag = e * (cosh * dm + 0.5 * sinhc * dq)
    d_coef = e * (sinhc * dm + dsinhc * dq)
    return d_diag[..., None, None] * eye + d_coef[..., None, None] * B + (e * sinhc)[..., None, None] * dB


def logm_derivative(C, H):
    """The Frechet derivative of log at symmetric positive definite C in the symmetric direction H."""
    C, H = _array(C), _array(H)
    m, q, B, det = _spd(C, "logm_derivative")
    dm, _, dB = _parts(H)
    rdr = _dot(B, dB)
    _, s, ds, x2 = _log_parts(m, q, det)
    eye = _identity_like(C)
    # half log det = log(m^2 - r^2) / 2: its derivative is (m dm - r dr) / det
    d_diag = (m * dm - rdr) / det
    # coef = s(x2) / m with x2 = q / m^2: d coef = ds dx2 / m - s dm / m^2, dx2 = 2 r dr / m^2 - 2 x2 dm / m
    dx2 = 2.0 * rdr / m ** 2 - 2.0 * x2 * dm / m
    d_coef = ds * dx2 / m - s * dm / m ** 2
    return d_diag[..., None, None] * eye + d_coef[..., None, None] * B + (s / m)[..., None, None] * dB


class Exponential:
    """exp(P), exp(P) - I, exp(-P) - I and D log(e^P)[H] of symmetric P (..., 2, 2), from one evaluation of the
    series in q (complex-safe)."""

    def __init__(self, P):
        P = _array(P)
        self.P = P
        self.m, self.q, self.B = _parts(P)
        self.cosh, self.sinhc, _, _, self.cosh_minus_1 = _sinh_parts(self.q)
        self.eye = _identity_like(P)
        self._g4 = None

    def exp(self):
        e = np.exp(self.m)
        return (e * self.cosh)[..., None, None] * self.eye + (e * self.sinhc)[..., None, None] * self.B

    def minus_identity(self):
        """exp(P) - I without cancellation: (expm1(m) cosh r + (cosh r - 1)) I + e^m sinh(r)/r B."""
        diag = np.expm1(self.m) * self.cosh + self.cosh_minus_1
        return diag[..., None, None] * self.eye + (np.exp(self.m) * self.sinhc)[..., None, None] * self.B

    def negative_minus_identity(self):
        """exp(-P) - I without cancellation."""
        diag = np.expm1(-self.m) * self.cosh + self.cosh_minus_1
        return diag[..., None, None] * self.eye - (np.exp(-self.m) * self.sinhc)[..., None, None] * self.B

    def coefficients(self):
        """(e^-m, a, k, sinh(r)/r) of D log(e^P)[H] = e^-m [a H + k B H B - sinh(r)/r (B H + H B) / 2]."""
        if self._g4 is None:
            _, _, _, self._g4, _ = _sinh_parts(4.0 * self.q)
        return np.exp(-self.m), 0.5 * (self.cosh + 1.0 / self.sinhc), 2.0 * self._g4 / self.sinhc, self.sinhc

    def exp3(self):
        """The components (xx, xy, yy) of exp(P), each (...)."""
        e = np.exp(self.m)
        d, o = e * self.cosh, e * self.sinhc
        h, b = self.B[..., 0, 0], self.B[..., 0, 1]
        return d + o * h, o * b, d - o * h

    def minus_identity3(self):
        """The components of exp(P) - I (no cancellation)."""
        d = np.expm1(self.m) * self.cosh + self.cosh_minus_1
        o = np.exp(self.m) * self.sinhc
        h, b = self.B[..., 0, 0], self.B[..., 0, 1]
        return d + o * h, o * b, d - o * h

    def negative_minus_identity3(self):
        """The components of exp(-P) - I (no cancellation)."""
        d = np.expm1(-self.m) * self.cosh + self.cosh_minus_1
        o = -np.exp(-self.m) * self.sinhc
        h, b = self.B[..., 0, 0], self.B[..., 0, 1]
        return d + o * h, o * b, d - o * h

    def log_derivative3(self, x, y, z):
        """The components of D log(e^P)[H] for the symmetric H = [[x, y], [y, z]] (each (...))."""
        e, a, k, s = self.coefficients()
        h, b = self.B[..., 0, 0], self.B[..., 0, 1]
        hb, h2, b2 = h * b, h * h, b * b
        out_x = e * (a * x + k * (h2 * x + 2 * hb * y + b2 * z) - s * (h * x + b * y))
        out_y = e * (a * y + k * (hb * (x - z) + (b2 - h2) * y) - 0.5 * s * b * (x + z))
        out_z = e * (a * z + k * (b2 * x - 2 * hb * y + h2 * z) - s * (b * y - h * z))
        return out_x, out_y, out_z

    def log_derivative(self, H):
        """D log(C)[H] at C = exp(P) (module docstring)."""
        # (cosh r - r/sinh r) / (2 q) = (sinh(2r)/(2r) - 1) / (2 q sinh(r)/r) = 2 g(4q) / (sinh(r)/r)
        H = _array(H)
        x, y, z = self.log_derivative3(H[..., 0, 0], 0.5 * (H[..., 0, 1] + H[..., 1, 0]), H[..., 1, 1])
        out = np.empty(np.broadcast(x, y, z).shape + (2, 2), dtype=np.result_type(x, y, z))
        out[..., 0, 0], out[..., 1, 1] = x, z
        out[..., 0, 1] = out[..., 1, 0] = y
        return out


def log_derivative_at_exp(P, H):
    """D log(C)[H] at C = exp(P), P symmetric (..., 2, 2), H symmetric (..., 2, 2): written in P (module docstring),
    smooth through equal eigenvalues of P and complex-safe."""
    return Exponential(P).log_derivative(H)
