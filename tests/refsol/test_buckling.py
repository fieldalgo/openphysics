# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.buckling against criteria fixed before the results.

(a) governing equations: the modes are rebuilt here in mpmath (50 digits) from the general solution of the coupled
    equations, with only the critical force taken from refsol; fourth-order central differences (h = L/2000, plates
    a/2000 and b/2000) of the original equations leave a residual <= 1e-7 of the largest term; refsol's double mode
    matches the mpmath mode within 1e-12.
(b) boundary conditions: at refsol's critical force the mpmath boundary matrix (A, B, Q/P, w0) has
    sigma_min/sigma_max <= 1e-12; the mpmath mode meets each condition within 1e-12.
(c) classic values within 1e-13.
(d) shear: an independent Chebyshev collocation eigen solve (N = 40 and 60) within 1e-10 (self-convergence 1e-11);
    the Euler limit; Haringx - Engesser = c1 x^2 P_E (1 + O(x)), c1 = 1 for the closed-form ends and
    1 + 2/z0^2 for clamped-pinned.
(e) refusals.
"""
from __future__ import annotations

import math

import numpy as np
import pytest
import scipy.linalg

from refsol import buckling as bk

PI = math.pi
KINDS = ("pinned-pinned", "clamped-free", "clamped-clamped", "clamped-pinned")
Z_EULER = {"pinned-pinned": PI, "clamped-free": PI / 2, "clamped-clamped": 2 * PI,
           "clamped-pinned": 4.49340945790906417530788092728032208221558387229}
Z0_SQUARED = 20.190728556426629974523073765370854735874
C1_CLAMPED_PINNED = 1.0990553656551144


def _approx(expected, rel=None, abs=None):
    """pytest.approx without its default absolute tolerance (1e-12): purely relative unless abs is given."""
    if abs is None:
        return pytest.approx(expected, rel=1e-6 if rel is None else rel, abs=0.0)
    return pytest.approx(expected, rel=rel, abs=abs)


def _mp():
    import mpmath
    return mpmath


@pytest.fixture(autouse=True)
def _fifty_digits():
    """Every mpmath reference here works at 50 digits, whatever global precision earlier tests left."""
    import mpmath
    with mpmath.workdps(50):
        yield


# A column in SI: E = 200 GPa, nu = 0.3 rectangle 20 mm x 30 mm (weak axis), L = 1 m.
E, NU, L = 200e9, 0.3, 1.0
G_MOD = E / (2 * (1 + NU))
B_SEC, H_SEC = 0.02, 0.03
AREA, I_SEC = B_SEC * H_SEC, H_SEC * B_SEC ** 3 / 12
KAPPA = 10 * (1 + NU) / (12 + 11 * NU)


def _shear_kwargs(shear_scale=1.0, **kw):
    base = dict(youngs_modulus=E, shear_modulus=G_MOD * shear_scale, second_moment_of_area=I_SEC,
                cross_section_area=AREA, shear_correction_factor=KAPPA, length=L)
    base.update(kw)
    return base


# ---- the independent mpmath modes ---------------------------------------------------------------------------------

class MpColumn:
    """General solution in mpmath: psi = A sin(mu x) + B cos(mu x) - q, q = Q/P,
    w = (A (1 - cos)/mu + B sin/mu - q x (1 - P/Gt))/(1 - eps) + w0; shear None is Euler (psi = w')."""

    def __init__(self, p, ei, length, shear, model):
        mp = _mp()
        self.mp = mp
        self.p, self.ei, self.length = mp.mpf(p), mp.mpf(ei), mp.mpf(length)
        if shear is None:
            self.gt = None
            self.eps = mp.mpf(0)
        else:
            self.gt = mp.mpf(shear) + (self.p if model == "haringx" else 0)
            self.eps = self.p / self.gt
        self.mu = mp.sqrt(self.p / (self.ei * (1 - self.eps)))

    def basis(self, x):
        """psi, psi', w at x for each unknown (A, B, q, w0/L): rows of 4 coefficients."""
        mp, mu, L = self.mp, self.mu, self.length
        s, c = mp.sin(mu * x), mp.cos(mu * x)
        pg = 0 if self.gt is None else self.p / self.gt
        psi = [s, c, -1, 0]
        dpsi = [mu * c * L, -mu * s * L, 0, 0]                       # psi' L
        w = [(1 - c) / (mu * L) / (1 - self.eps), s / (mu * L) / (1 - self.eps),
             -x / L * (1 - pg) / (1 - self.eps), 1]                  # w / L
        return psi, dpsi, w

    def boundary_matrix(self, kind):
        L = self.length
        rows = []
        p0, d0, w0 = self.basis(0)
        pL, dL, wL = self.basis(L)
        rows.append(w0)
        rows.append(d0 if kind == "pinned-pinned" else p0)            # x = 0
        if kind == "clamped-free":
            rows.append(dL)
            rows.append([0, 0, 1, 0])                                # Q = 0
        else:
            rows.append(wL)
            rows.append(pL if kind == "clamped-clamped" else dL)
        return self.mp.matrix(rows)

    def null(self, kind):
        mp = self.mp
        m = self.boundary_matrix(kind)
        u, s, v = mp.svd_r(m)
        coef = [v[3, j] for j in range(4)]
        return coef, s[3] / s[0]

    def fields(self, coef, x):
        psi, dpsi, w = self.basis(x)
        return (sum(c * b for c, b in zip(coef, w)) * self.length, sum(c * b for c, b in zip(coef, psi)),
                sum(c * b for c, b in zip(coef, dpsi)) / self.length)


def _stencil(f, x, h, order):
    if order == 1:
        return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)
    if order == 2:
        return (-f(x + 2 * h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) - f(x - 2 * h)) / (12 * h * h)
    return (-f(x + 3 * h) + 12 * f(x + 2 * h) - 39 * f(x + h) + 56 * f(x) - 39 * f(x - h) + 12 * f(x - 2 * h)
            - f(x - 3 * h)) / (6 * h ** 4)


def _cases():
    for kind in KINDS:
        yield kind, None, None
        for model in ("engesser", "haringx"):
            for scale in (1.0, 0.01):
                yield kind, model, scale


def _critical(kind, model, scale):
    if model is None:
        return bk.euler_column(youngs_modulus=E, second_moment_of_area=I_SEC, length=L, kind=kind).critical_force
    return bk.shear_column(**_shear_kwargs(scale, kind=kind, shear_model=model)).critical_force


@pytest.mark.parametrize("kind, model, scale", list(_cases()))
def test_a_b_columns(kind, model, scale):
    mp = _mp()
    p = _critical(kind, model, scale)
    shear = None if model is None else KAPPA * G_MOD * scale * AREA
    col = MpColumn(p, E * I_SEC, L, shear, model)
    coef, ratio = col.null(kind)
    assert ratio <= 1e-12, ratio                                      # (b) P is an eigenvalue of the boundary matrix
    h = mp.mpf(L) / 2000
    ei, P = col.ei, col.p
    w = lambda t: col.fields(coef, t)[0]
    psi = lambda t: col.fields(coef, t)[1]
    sums, scales = {}, {}
    for frac in ("0.13", "0.31", "0.5", "0.66", "0.87"):
        x = mp.mpf(frac) * L
        if model is None:
            d4, d2, d1 = _stencil(w, x, h, 4), _stencil(w, x, h, 2), _stencil(w, x, h, 1)
            eqs = {"euler": [ei * d4, P * d2], "slope": [d1, -psi(x)]}  # psi is w' for Euler
        else:
            gt = col.gt
            w1, w2 = _stencil(w, x, h, 1), _stencil(w, x, h, 2)
            p1, p2 = _stencil(psi, x, h, 1), _stencil(psi, x, h, 2)
            eqs = {"moment": [ei * p2, gt * w1, -gt * psi(x)], "shear": [gt * w2, -gt * p1, -P * w2]}
        for name, terms in eqs.items():
            sums.setdefault(name, []).append(abs(sum(terms)))
            scales[name] = max([scales.get(name, 0)] + [abs(t) for t in terms])
    # each equation's residual relative to its largest term over the sample points
    worst = max(max(v) / scales[k] for k, v in sums.items())
    print(f"(a) {kind} {model} {scale}: FD residual {float(worst):.1e}, boundary sigma ratio {float(ratio):.1e}")
    assert worst <= 1e-7, worst
    # (b) the boundary conditions of the mpmath mode, relative to its largest deflection
    xs = [mp.mpf(i) / 400 * L for i in range(401)]
    wmax = max(abs(col.fields(coef, t)[0]) for t in xs)
    w0, psi0, dpsi0 = col.fields(coef, mp.mpf(0))
    wl, psil, dpsil = col.fields(coef, mp.mpf(L))
    checks = [w0, wl] if kind != "clamped-free" else [w0]
    checks += [dpsi0 * L] if kind == "pinned-pinned" else [psi0 * L]
    if kind in ("pinned-pinned", "clamped-pinned"):
        checks.append(dpsil * L)
    if kind == "clamped-clamped":
        checks.append(psil * L)
    if kind == "clamped-free":
        checks.append(dpsil * L)
        checks.append(coef[2] * L)                                    # Q/P (times L) at the free end
    assert max(abs(c) for c in checks) / wmax <= 1e-12
    # refsol's double mode against the mpmath mode, up to the normalization
    xd = np.linspace(0.0, L, 201)
    if model is None:
        mode = bk.euler_column_mode(xd, length=L, kind=kind)
    else:
        mode = bk.shear_column_mode(xd, **_shear_kwargs(scale, kind=kind, shear_model=model))
    ref = np.array([[float(v) for v in col.fields(coef, mp.mpf(float(t)))[:2]] for t in xd])
    ref[:, 1] *= L
    s = float(np.dot(mode[:, 0], ref[:, 0]) / np.dot(ref[:, 0], ref[:, 0]))
    assert np.max(np.abs(mode - s * ref)) <= 1e-12
    dense = bk.euler_column_mode(np.linspace(0, L, 20001), length=L, kind=kind) if model is None else \
        bk.shear_column_mode(np.linspace(0, L, 20001), **_shear_kwargs(scale, kind=kind, shear_model=model))
    assert 1.0 - 1e-6 <= dense[:, 0].max() <= 1.0 + 1e-15 and dense[:, 0].min() >= -1.0 - 1e-15


@pytest.mark.parametrize("ab, beta", [((1.0, 1.0), 0.0), ((2.0 ** 0.5, 1.0), 0.0), ((3.0, 1.0), 0.5),
                                      ((0.6, 1.0), -0.4), ((1.0, 1.0), 1.0)])
def test_a_plate(ab, beta):
    mp = _mp()
    t, nu = 0.01, 0.3
    r = bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=nu, thickness=t, length=ab, load_ratio=beta)
    a, b = (mp.mpf(v) for v in ab)
    m, n = r.half_wave_count
    d = mp.mpf(E) * mp.mpf(t) ** 3 / (12 * (1 - mp.mpf(nu) ** 2))
    nx = mp.mpf(r.critical_force_per_length)
    ny = beta * nx
    w = lambda x, y: mp.sin(m * mp.pi * x / a) * mp.sin(n * mp.pi * y / b)
    hx, hy = a / 2000, b / 2000
    sums, scale = [], 0
    for fx, fy in (("0.23", "0.41"), ("0.5", "0.5"), ("0.71", "0.17")):
        x, y = mp.mpf(fx) * a, mp.mpf(fy) * b
        wxx = _stencil(lambda s: w(s, y), x, hx, 2)
        wyy = _stencil(lambda s: w(x, s), y, hy, 2)
        wxxxx = _stencil(lambda s: w(s, y), x, hx, 4)
        wyyyy = _stencil(lambda s: w(x, s), y, hy, 4)
        wxxyy = _stencil(lambda s: _stencil(lambda u: w(u, s), x, hx, 2), y, hy, 2)
        terms = [d * wxxxx, 2 * d * wxxyy, d * wyyyy, nx * wxx, ny * wyy]
        sums.append(abs(sum(terms)))
        scale = max([scale] + [abs(v) for v in terms])
    worst = max(sums) / scale                     # relative to the largest term over the sample points
    print(f"(a) plate {ab} beta {beta}: FD residual {float(worst):.1e}, (m, n) = {r.half_wave_count}")
    assert worst <= 1e-7
    pts = np.array([[0.2 * ab[0], 0.3 * ab[1]], [0.5 * ab[0], 0.5 * ab[1]], [0.0, 0.4 * ab[1]]])
    got = bk.plate_mode(pts, length=ab, half_wave_count=r.half_wave_count)
    want = [float(w(mp.mpf(float(p[0])), mp.mpf(float(p[1])))) for p in pts]
    assert np.max(np.abs(got - want)) <= 1e-12


# ---- (c) classic values ---------------------------------------------------------------------------------------

def test_c_euler_factors_and_z0():
    mp = _mp()
    z0 = mp.findroot(lambda z: mp.tan(z) - z, 4.4934)
    assert abs(float(z0) - Z_EULER["clamped-pinned"]) <= 1e-15 and abs(bk.Z0 / float(z0) - 1) <= 1e-15
    assert abs(float(z0 ** 2) - Z0_SQUARED) <= 1e-13 * Z0_SQUARED
    for kind, factor in zip(KINDS, (PI ** 2, PI ** 2 / 4, 4 * PI ** 2, Z0_SQUARED)):
        r = bk.euler_column(youngs_modulus=E, second_moment_of_area=I_SEC, length=L, kind=kind)
        assert r.critical_force == _approx(factor * E * I_SEC / L ** 2, rel=1e-13)
        assert r.mode_symmetry == ("symmetric" if kind == "clamped-clamped" else None)


def _k(ab, beta=0.0):
    return bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.3, thickness=0.01, length=ab,
                                     load_ratio=beta)


def test_c_bryan_table():
    for ratio in (1.0, 2.0, 3.0):
        r = _k((ratio, 1.0))
        assert r.plate_buckling_coefficient == _approx(4.0, rel=1e-13) and r.half_wave_count == (int(ratio), 1)
    assert _k((0.5, 1.0)).plate_buckling_coefficient == _approx(6.25, rel=1e-13)
    assert _k((2.0 ** 0.5, 1.0)).plate_buckling_coefficient == _approx(4.5, rel=1e-13)
    for m in (1, 2, 3):
        ratio = math.sqrt(m * (m + 1))
        k_m = (m / ratio + ratio / m) ** 2
        k_m1 = ((m + 1) / ratio + ratio / (m + 1)) ** 2
        assert k_m == _approx(k_m1, rel=1e-13)
        assert _k((ratio, 1.0)).plate_buckling_coefficient == _approx(k_m, rel=1e-13)
    square = _k((1.0, 1.0), 1.0)
    assert square.plate_buckling_coefficient == _approx(2.0, rel=1e-13) and square.half_wave_count == (1, 1)
    d = E * 0.01 ** 3 / (12 * (1 - 0.09))
    assert _k((1.5, 1.0)).critical_force_per_length == _approx(
        _k((1.5, 1.0)).plate_buckling_coefficient * PI ** 2 * d, rel=1e-13)


def test_c_cowper():
    assert bk.cowper_shear_correction(poisson_ratio=0.3, kind="rectangle") == _approx(13.0 / 15.3, rel=1e-15)
    assert bk.cowper_shear_correction(poisson_ratio=0.3, kind="circle") == _approx(7.8 / 8.8, rel=1e-15)
    assert bk.cowper_shear_correction(poisson_ratio=0.0, kind="rectangle") == _approx(10.0 / 12.0, rel=1e-15)


# ---- (d) shear ----------------------------------------------------------------------------------------------

def _cheb(n, mp=None):
    """Chebyshev points and differentiation matrix (Trefethen), in double or, with mp, in mpmath."""
    if mp is None:
        x = np.cos(np.pi * np.arange(n + 1) / n)
        c = np.ones(n + 1)
        c[0] = c[-1] = 2.0
        c *= (-1.0) ** np.arange(n + 1)
        dx = x[:, None] - x[None, :]
        d = np.outer(c, 1.0 / c) / (dx + np.eye(n + 1))
        d -= np.diag(d.sum(axis=1))
        return d
    x = [mp.cos(mp.pi * j / n) for j in range(n + 1)]
    c = [(2 if j in (0, n) else 1) * (-1) ** j for j in range(n + 1)]
    d = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j:
                d[i, j] = mp.mpf(c[i]) / c[j] / (x[i] - x[j])
        d[i, i] = -sum(d[i, j] for j in range(n + 1) if j != i)
    return d


def _collocation(kind, model, x_ratio, n, mp=None):
    """A, B with A v = P B v for the coupled equations on s in [0, 1] (EI = L = 1, G = P_E/x), boundary rows
    in place of the equations at the ends. Unknowns v = (w at the n + 1 points, psi at the n + 1 points)."""
    num = (lambda v: v) if mp is None else mp.mpf
    pe = num(Z_EULER[kind]) ** 2 if mp is not None else Z_EULER[kind] ** 2
    g = pe / num(x_ratio)
    d = _cheb(n, mp)
    m = n + 1
    if mp is None:
        d1 = -2.0 * d
        d2 = d1 @ d1
        eye = np.eye(m)
        a, bmat = np.zeros((2 * m, 2 * m)), np.zeros((2 * m, 2 * m))
    else:
        d1 = d * (-2)
        d2 = d1 * d1
        eye = mp.eye(m)
        a, bmat = mp.matrix(2 * m, 2 * m), mp.matrix(2 * m, 2 * m)
    for i in range(m):
        for j in range(m):
            a[i, j] = g * d1[i, j]                              # moment: EI psi'' + G (w' - psi) [+ P (w' - psi)]
            a[i, m + j] = d2[i, j] - g * eye[i, j]
            a[m + i, j] = g * d2[i, j]                          # shear: G w'' - G psi' [- P w'' or - P psi']
            a[m + i, m + j] = -g * d1[i, j]
            if model == "engesser":
                bmat[m + i, j] = d2[i, j]
            else:
                bmat[i, j] = -d1[i, j]
                bmat[i, m + j] = eye[i, j]
                bmat[m + i, m + j] = d1[i, j]
    i0, i1 = 0, n                                               # s = 0 and s = 1

    def put(k, w=None, psi=None, bw=None, bpsi=None):
        for j in range(m):
            a[k, j] = w[j] if w is not None else 0
            a[k, m + j] = psi[j] if psi is not None else 0
            bmat[k, j] = bw[j] if bw is not None else 0
            bmat[k, m + j] = bpsi[j] if bpsi is not None else 0

    row = lambda mat, i: [mat[i, j] for j in range(m)]
    e0, e1, d10, d11 = row(eye, i0), row(eye, i1), row(d1, i0), row(d1, i1)
    put(i0, w=e0)
    put(m + i0, psi=d10 if kind == "pinned-pinned" else e0)
    if kind == "clamped-free":
        put(i1, psi=d11)
        qa_w, qa_psi = [g * v for v in d11], [-g * v for v in e1]       # Q = G (w' - psi) - P w' [Haringx: - P psi]
        if model == "engesser":
            put(m + i1, w=qa_w, psi=qa_psi, bw=d11)
        else:
            put(m + i1, w=qa_w, psi=qa_psi, bpsi=e1)
    else:
        put(i1, w=e1)
        put(m + i1, psi=e1 if kind == "clamped-clamped" else d11)
    return a, bmat, pe


def _spectral(kind, model, x_ratio, n):
    """Lowest P/P_E by Chebyshev collocation: the double QZ eigenpair refined against the collocation matrices
    built in 50 digits (mixed-precision iterative refinement of the bordered eigen system), so the result is free
    of the double rounding of D^2."""
    a, b, pe = _collocation(kind, model, x_ratio, n)
    vals, vecs = scipy.linalg.eig(a, b)
    ok = np.isfinite(vals) & (np.abs(vals.imag) <= 1e-6 * np.abs(vals.real)) & (vals.real > 0)
    k = np.flatnonzero(ok)[np.argmin(vals.real[ok])]
    lam0, v0 = vals[k].real, vecs[:, k].real
    mp = _mp()
    am, bm, pem = _collocation(kind, model, x_ratio, n, mp)
    size = am.rows
    kmax = int(np.argmax(np.abs(v0)))
    v0 = v0 / v0[kmax]                                          # normalization v[kmax] = 1
    v = mp.matrix([mp.mpf(float(t)) for t in v0])
    lam = mp.mpf(float(lam0))
    # bordered system [A - lam B, -B v; c^T, 0], factored once in double; the residual is evaluated in mpmath
    # (mixed-precision iterative refinement), so the converged eigenvalue carries the mpmath residual's accuracy
    jac = np.zeros((size + 1, size + 1))
    jac[:size, :size] = a - lam0 * b
    jac[:size, size] = -(b @ v0)
    jac[size, kmax] = 1.0
    lu = scipy.linalg.lu_factor(jac)
    for _ in range(40):
        r = am * v - lam * (bm * v)
        res = np.array([float(r[i]) for i in range(size)] + [float(v[kmax] - 1)])
        step = scipy.linalg.lu_solve(lu, -res)
        for i in range(size):
            v[i] += mp.mpf(float(step[i]))
        lam += mp.mpf(float(step[size]))
        if abs(step[size]) <= 1e-22 * abs(float(lam)):
            break
    else:
        raise AssertionError("refinement did not converge")
    return float(lam / pem)


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("model", ["engesser", "haringx"])
@pytest.mark.parametrize("x_ratio", [1e-2, 0.1, 0.5])
def test_d_spectral(kind, model, x_ratio):
    pe = Z_EULER[kind] ** 2 * E * I_SEC / L ** 2
    shear = pe / x_ratio
    kw = _shear_kwargs(shear_modulus=shear / (KAPPA * AREA), kind=kind, shear_model=model)
    got = bk.shear_column(**kw).critical_force / pe
    lo, hi = _spectral(kind, model, x_ratio, 40), _spectral(kind, model, x_ratio, 60)
    print(f"(d) {kind} {model} x={x_ratio}: refsol {got!r} spectral {hi!r} diff {abs(got / hi - 1):.1e} "
          f"self {abs(lo / hi - 1):.1e}")
    assert abs(lo / hi - 1.0) <= 1e-11
    assert got == _approx(hi, rel=1e-10)


@pytest.mark.parametrize("kind", KINDS)
def test_d_euler_limit_and_symmetry(kind):
    pe = Z_EULER[kind] ** 2 * E * I_SEC / L ** 2
    for model in ("engesser", "haringx"):
        r = bk.shear_column(**_shear_kwargs(shear_modulus=1e8 * pe / (KAPPA * AREA), kind=kind, shear_model=model))
        assert abs(r.critical_force / pe - 1.0) <= 2e-8
        for x in (1e-3, 0.1, 1.0, 10.0):
            s = bk.shear_column(**_shear_kwargs(shear_modulus=pe / x / (KAPPA * AREA), kind=kind, shear_model=model))
            assert s.mode_symmetry == ("symmetric" if kind == "clamped-clamped" else None)


@pytest.mark.parametrize("kind", KINDS)
def test_d_haringx_minus_engesser(kind):
    pe = Z_EULER[kind] ** 2 * E * I_SEC / L ** 2
    c1, k = (C1_CLAMPED_PINNED, 10.0) if kind == "clamped-pinned" else (1.0, 5.0)
    out = []
    for x in (1e-2, 1e-3, 1e-4):
        kw = _shear_kwargs(shear_modulus=pe / x / (KAPPA * AREA), kind=kind)
        ph = bk.shear_column(**kw, shear_model="haringx").critical_force
        pg = bk.shear_column(**kw, shear_model="engesser").critical_force
        ratio = (ph - pg) / (pe * x * x)
        out.append((x, ratio))
        assert ph > pg
        assert abs(ratio - c1) <= k * x, (x, ratio)
    print(f"(d) {kind}: (P_H - P_Eng)/(P_E x^2) = {out}")


def test_report_engine_shear_corrections():
    # report only (not a criterion): the shear corrections of three square-ish columns with L/b = 40 (the engine's
    # benchmark geometry), Engesser with Cowper's rectangle factor; nu = 0.3 is an assumed value
    b = 0.01
    length = 40 * b
    kappa = bk.cowper_shear_correction(poisson_ratio=0.3, kind="rectangle")
    gmod = E / 2.6
    lines = []
    for label, kind, width in (("cantilever b x b", "clamped-free", b), ("clamped-clamped b x b", "clamped-clamped", b),
                               ("pinned-pinned b x 1.5b", "pinned-pinned", 1.5 * b)):
        i_weak, area = width * b ** 3 / 12, width * b
        pe = bk.euler_column(youngs_modulus=E, second_moment_of_area=i_weak, length=length, kind=kind).critical_force
        pg = bk.shear_column(youngs_modulus=E, shear_modulus=gmod, second_moment_of_area=i_weak,
                             cross_section_area=area, shear_correction_factor=kappa, length=length, kind=kind,
                             shear_model="engesser").critical_force
        lines.append(f"{label}: P_E/(kappa G A) = {pe / (kappa * gmod * area):.3e}, 1 - P/P_E = {1 - pg / pe:.3e}")
    print("report:", "; ".join(lines))


# ---- (e) refusals ------------------------------------------------------------------------------------------

@pytest.mark.parametrize("call", [
    lambda: bk.euler_column(youngs_modulus=0.0, second_moment_of_area=1e-8, length=1.0, kind="pinned-pinned"),
    lambda: bk.euler_column(youngs_modulus=E, second_moment_of_area=-1e-8, length=1.0, kind="pinned-pinned"),
    lambda: bk.euler_column(youngs_modulus=E, second_moment_of_area=1e-8, length=float("nan"), kind="pinned-pinned"),
    lambda: bk.euler_column(youngs_modulus=E, second_moment_of_area=1e-8, length=1.0, kind="free-free"),
    lambda: bk.euler_column(youngs_modulus=True, second_moment_of_area=1e-8, length=1.0, kind="pinned-pinned"),
    lambda: bk.shear_column(**_shear_kwargs(kind="pinned-pinned", shear_model="timoshenko")),
    lambda: bk.shear_column(**_shear_kwargs(kind="pinned-pinned", shear_model="engesser", shear_correction_factor=0.0)),
    lambda: bk.shear_column(**_shear_kwargs(kind="pinned-pinned", shear_model="engesser", cross_section_area=-1.0)),
    lambda: bk.shear_column(**_shear_kwargs(0.0, kind="pinned-pinned", shear_model="engesser")),
    lambda: bk.cowper_shear_correction(poisson_ratio=0.5, kind="rectangle"),
    lambda: bk.cowper_shear_correction(poisson_ratio=-1.0, kind="circle"),
    lambda: bk.cowper_shear_correction(poisson_ratio=0.3, kind="tube"),
    lambda: bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.3, thickness=0.0, length=(1.0, 1.0)),
    lambda: bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.3, thickness=0.01, length=(1.0, -1.0)),
    lambda: bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.6, thickness=0.01, length=(1.0, 1.0)),
    lambda: bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.3, thickness=0.01, length=(1.0, 1.0),
                                      load_ratio=float("inf")),
    lambda: bk.euler_column_mode([0.0, 1.5], length=1.0, kind="pinned-pinned"),
    lambda: bk.plate_mode([[0.1, 0.1]], length=(1.0, 1.0), half_wave_count=(0, 1)),
    lambda: bk.plate_mode([[0.1, 0.1]], length=(1.0, 1.0), half_wave_count=(1.5, 1)),
])
def test_e_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: bk.euler_column(youngs_modulus="200 GPa", second_moment_of_area=1e-8, length=1.0, kind="pinned-pinned"),
    lambda: bk.shear_column(**_shear_kwargs(kind="pinned-pinned", shear_model="engesser", length="1 m")),
    lambda: bk.cowper_shear_correction(poisson_ratio="0.3", kind="rectangle"),
    lambda: bk.plate_simply_supported(youngs_modulus=E, poisson_ratio=0.3, thickness="10 mm", length=(1.0, 1.0)),
])
def test_e_text_is_refused(call):
    with pytest.raises(TypeError):
        call()
