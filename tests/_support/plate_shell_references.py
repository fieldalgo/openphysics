# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""References of the plate and shell frequencies and load factors, written without the solver's code.

Shear diaphragm cylinders (Navier), simply supported plates and cross-ply laminates (Navier), clamped and
sheared plates (a Legendre Ritz solution of the Reissner-Mindlin functional) and closed spheres (spherical
harmonics). The cylinder has the curvature measure and the drilling term of a shell made of flat facets with
a continuous rotation vector, in the limit of small facets. Frequencies are angular; load factors multiply
the given membrane force (negative: compression).
"""
import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import eigh


def _angular(k, m, count=None):
    theta = eigh(m, k, eigvals_only=True)[::-1]                         # m may be singular, k is not
    w = 1.0 / np.sqrt(theta[theta > 1e-14 * theta[0]])
    return w if count is None else w[:count]


def _factor(k, g):
    """The smallest positive load factor of (k + factor g)."""
    theta = eigh(-g, k, eigvals_only=True)[-1]
    return 1.0 / theta if theta > 0 else np.inf


def _isotropic(e, nu, h, kappa):
    c = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    return e * h / (1 - nu ** 2) * c, e * h ** 3 / (12 * (1 - nu ** 2)) * c, e / (2 * (1 + nu)) * h


# -- cylinder with shear diaphragms: u_x = U cos ax cos qy, u_y = V sin ax sin qy, w = W sin ax cos qy ----------

def cylinder(m, n, *, e=1.0, nu=0.3, h, radius=1.0, length, rho=1.0, kappa=5 / 6, axial=0.0, hoop=0.0):
    """(K, M, K_sigma) of the (m, n) mode: U, V, W, beta_x, beta_y and the drilling rotation."""
    a, q = m * np.pi / length, n / radius
    am, dm, gh = _isotropic(e, nu, h, kappa)
    strain = np.array([[-a, 0, 0, 0, 0, 0], [0, q, 1 / radius, 0, 0, 0], [-q, a, 0, 0, 0, 0]], float)
    curvature = np.array([[0, 0, 0, -a, 0, 0], [0, 0, 0, 0, q, 0], [0, 0, 0, -q, a, -1 / radius]], float)
    shear = np.array([[0, 0, a, -1, 0, 0], [0, -1 / radius, -q, 0, -1, 0]], float)
    drill = np.array([[-q / 2, -a / 2, 0, 0, 0, 1]], float)
    k = strain.T @ am @ strain + curvature.T @ dm @ curvature + gh * (kappa * shear.T @ shear + drill.T @ drill)
    mass = rho * h * np.diag([1, 1, 1, h * h / 12, h * h / 12, 0])
    # surface gradient of the displacement vector along y: (u_x,y), (u_y,y + w/R), (w,y - u_y/R)
    along = np.array([[-q, 0, 0, 0, 0, 0], [0, q, 1 / radius, 0, 0, 0], [0, -1 / radius, -q, 0, 0, 0]], float)
    return k, mass, axial * a * a * np.diag([1.0, 1, 1, 0, 0, 0]) + hoop * along.T @ along


def cylinder_modes(ms, ns, **section):
    """Ascending [(angular frequency, m, n)] over the given half waves and circumferential wave numbers."""
    return sorted((float(_angular(*cylinder(m, n, **section)[:2])[0]), m, n) for m in ms for n in ns)


def cylinder_factors(ms, ns, **section):
    out = []
    for m in ms:
        for n in ns:
            k, _, g = cylinder(m, n, **section)
            out.append((float(_factor(k, g)), m, n))
    return sorted(out)


# -- simply supported plates (SS-1) ------------------------------------------------------------------------------

def plate(m, n, *, a_mat=None, b_mat=None, d_mat, s_mat, i0, i1=0.0, i2, size=(1.0, 1.0), force=(0.0, 0.0)):
    """(K, M, K_sigma) in U cos sin, V sin cos, W sin sin, B_x cos sin, B_y sin cos (A, B, D without 16, 26 terms).
    Without a_mat only W, B_x, B_y."""
    al, be = m * np.pi / size[0], n * np.pi / size[1]
    grad = np.array([[-al, 0], [0, -be], [be, al]], float)
    shear = np.array([[al, -1, 0], [be, 0, -1]], float)
    k = np.zeros((5, 5))
    k[3:, 3:] = grad.T @ d_mat @ grad
    k[2:, 2:] += shear.T @ s_mat @ shear
    if a_mat is not None:
        k[:2, :2] = grad.T @ a_mat @ grad
        k[:2, 3:] = -grad.T @ b_mat @ grad
        k[3:, :2] = k[:2, 3:].T
    mass = np.diag([i0, i0, i0, i2, i2]).astype(float)
    mass[[0, 1, 3, 4], [3, 4, 0, 1]] = -i1
    load = force[0] * al ** 2 + force[1] * be ** 2
    g = np.diag([load, load, load, 0, 0]) if a_mat is not None else np.diag([0, 0, load, 0, 0])
    keep = slice(0, 5) if a_mat is not None else slice(2, 5)
    return k[keep, keep], mass[keep, keep], g[keep, keep]


def isotropic_plate(m, n, *, e=1.0, nu=0.3, h, rho=1.0, kappa=5 / 6, size=(1.0, 1.0), force=(0.0, 0.0)):
    _, d, gh = _isotropic(e, nu, h, kappa)
    return plate(m, n, d_mat=d, s_mat=kappa * gh * np.eye(2), i0=rho * h, i2=rho * h ** 3 / 12, size=size, force=force)


def plate_modes(function, count, orders=9, **section):
    """The lowest ``count`` angular frequencies over (m, n) up to ``orders`` half waves, every branch."""
    w = [_angular(*function(m, n, **section)[:2]) for m in range(1, orders) for n in range(1, orders)]
    if "a_mat" in section:                          # in-plane shear modes u_x(y) and u_y(x): only (U, B_x) or (V, B_y)
        for i in range(1, orders):
            for (m, n), keep in (((0, i), [0, 3]), ((i, 0), [1, 4])):
                k, mass, _ = function(m, n, **section)
                w.append(_angular(k[np.ix_(keep, keep)], mass[np.ix_(keep, keep)]))
    return np.sort(np.concatenate(w))[:count]


def plate_factor(function, orders=9, **section):
    """(smallest positive load factor, m, n)."""
    out = []
    for m in range(1, orders):
        for n in range(1, orders):
            k, _, g = function(m, n, **section)
            out.append((float(_factor(k, g)), m, n))
    return min(out)


# -- unit square, Legendre Ritz ----------------------------------------------------------------------------------

def ritz_square(*, h, clamped, load=None, pressure=None, order=16, e=1.0, nu=0.3, rho=1.0, kappa=5 / 6, count=4):
    """Angular frequencies (load None) or positive load factors of N = load [N_x, N_y, N_xy] of a square plate with
    all edges clamped or hard simply supported; with a uniform ``pressure``, its static deflection at the centre."""
    x, w = legendre.leggauss(order + 6)
    basis = [legendre.Legendre.basis(i) for i in range(order + 1)]
    p, dp = np.array([b(x) for b in basis]), np.array([b.deriv()(x) for b in basis])
    s = 1 - x ** 2
    zero = (p[:-1] * s, 2 * (dp[:-1] * s - 2 * x * p[:-1]))              # vanish at the ends; d/dx on (0, 1)
    free = (p, 2 * dp)
    ws = (zero, zero)
    bx, by = (ws, ws) if clamped else ((free, zero), (zero, free))

    def form(a, da, b, db):
        return np.kron((a[0][da[0]] * w) @ b[0][db[0]].T, (a[1][da[1]] * w) @ b[1][db[1]].T) / 4

    o, dx, dy = (0, 0), (1, 0), (0, 1)
    _, dm, gh = _isotropic(e, nu, h, kappa)
    d, g, sh = dm[0, 0], dm[2, 2], kappa * gh
    ww = sh * (form(ws, dx, ws, dx) + form(ws, dy, ws, dy))
    wx, wy = -sh * form(ws, dx, bx, o), -sh * form(ws, dy, by, o)
    xx = d * form(bx, dx, bx, dx) + g * form(bx, dy, bx, dy) + sh * form(bx, o, bx, o)
    yy = d * form(by, dy, by, dy) + g * form(by, dx, by, dx) + sh * form(by, o, by, o)
    xy = nu * d * form(bx, dx, by, dy) + g * form(bx, dy, by, dx)
    k = np.block([[ww, wx, wy], [wx.T, xx, xy], [wy.T, xy.T, yy]])
    n1, n2 = len(ww), len(ww) + len(xx)
    if pressure is not None:
        mean, middle = (zero[0] * w).sum(1) / 2, np.array([b(0.0) for b in basis[:-1]])
        force = np.zeros(len(k))
        force[:n1] = pressure * np.kron(mean, mean)
        return float(np.linalg.solve(k, force)[:n1] @ np.kron(middle, middle))
    other = np.zeros_like(k)
    if load is None:
        other[:n1, :n1] = rho * h * form(ws, o, ws, o)
        other[n1:n2, n1:n2] = rho * h ** 3 / 12 * form(bx, o, bx, o)
        other[n2:, n2:] = rho * h ** 3 / 12 * form(by, o, by, o)
        return _angular(k, other, count)
    other[:n1, :n1] = -(load[0] * form(ws, dx, ws, dx) + load[1] * form(ws, dy, ws, dy)
                        + load[2] * (form(ws, dx, ws, dy) + form(ws, dy, ws, dx)))
    return 1.0 / eigh(other, k, eigvals_only=True)[::-1][:count]


# -- closed sphere, spheroidal modes u = U grad Y, w = W Y, beta = B grad Y ------------------------------------------

def sphere_mode(n, *, e=1.0, nu=0.3, h, radius=1.0, rho=1.0, kappa=5 / 6):
    """The lowest angular frequency of degree n (2 n + 1 fold on the closed sphere)."""
    am, dm, gh = _isotropic(e, nu, h, kappa)
    c = n * (n + 1.0)
    grad = (1 - nu) * (c * c - c) + nu * c * c                          # int (1-nu) |sym grad v|^2 + nu (div v)^2
    k = np.zeros((3, 3))
    k[:2, :2] = am[0, 0] * np.array([[grad, -(1 + nu) * c], [-(1 + nu) * c, 2 * (1 + nu)]]) / radius ** 2
    k[2, 2] = dm[0, 0] * grad / radius ** 2
    shear = np.array([[-1 / radius, 1 / radius, -1.0]])
    k += kappa * gh * c * shear.T @ shear
    return float(_angular(k, rho * h * np.diag([c, 1.0, c * h * h / 12]))[0])


def pressed_plate(function, pressure, terms=199, **section):
    """The static deflection at the centre of a simply supported plate under a uniform pressure (Navier series)."""
    out = 0.0
    for m in range(1, terms + 1, 2):
        for n in range(1, terms + 1, 2):
            k = function(m, n, **section)[0]
            row = len(k) - 3                                                     # W, whether or not U and V are kept
            force = np.zeros(len(k))
            force[row] = 16 * pressure / (np.pi ** 2 * m * n)
            out += np.linalg.solve(k, force)[row] * np.sin(m * np.pi / 2) * np.sin(n * np.pi / 2)
    return out
