# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Effective properties of periodic two-dimensional composites; no engine imports.

Reference values for unit-cell homogenization (conductivity and plane elasticity), each an
exact result, a rigorous bound or a converged series:

- laminates (layers stacked along x, interfaces x = const): conductivity in series along the
  stacking normal and in parallel along the layers; plane stiffness from the continuity of
  (sigma_xx, sigma_xy) and eps_yy across the interfaces. Exact for any layer thicknesses.
- the two-phase checkerboard: K = sqrt(k1 k2) I (J. B. Keller, J. Math. Phys. 5, 548-549 (1964),
  doi:10.1063/1.1704146; A. M. Dykhne, Sov. Phys. JETP 32, 63-65 (1971)). Exact.
- circular inclusions of radius ``radius`` centred in a square cell of side ``length``
  (area fraction f = pi radius^2 / length^2):
  - the Wiener and two-dimensional Hashin-Shtrikman conductivity bounds (Z. Hashin and
    S. Shtrikman, J. Appl. Phys. 33, 3125-3131 (1962), doi:10.1063/1.1728579, in their
    two-dimensional form);
  - the Rayleigh multipole solution for the square array (Lord Rayleigh, Phil. Mag. 34, 481-502
    (1892), doi:10.1080/14786449208620364), with the square-lattice sums from the Weierstrass
    recursion (G_4 = Gamma(1/4)^8 / (960 pi^2), G_6 = 0) and S_2 = pi (the convention in which the
    applied field is the cell mean); odd multipoles up to order 41, checked against order 61;
  - the closed approximant of W. T. Perrins, D. R. McKenzie and R. C. McPhedran, Proc. R. Soc.
    Lond. A 369, 207-225 (1979), doi:10.1098/rspa.1979.0160, for the self-check;
  - the Voigt and Reuss plane-stiffness bounds (arithmetic means of D and of D^-1);
  - Hill's exact plane stiffness when both phases share the shear modulus mu (R. Hill, J. Mech.
    Phys. Solids 11, 357-372 (1963), doi:10.1016/0022-5096(63)90036-X): the fluctuation is the
    gradient of a potential, so C* = lambda* I (x) I + 2 mu I4 with
    lambda* = <lambda / (lambda + 2 mu)> / <1 / (lambda + 2 mu)> for any microstructure
    (plane stress: lambda replaced by 2 lambda mu / (lambda + 2 mu)).

Three dimensions (the ``_3d`` functions): laminates stacked along x, with the continuous components
(sigma_xx, sigma_xz, sigma_xy) and (eps_yy, eps_zz, gamma_yz); a cube inclusion of side ``length[1]``
in a cubic cell of side ``length[0]`` for the Wiener, Voigt/Reuss and equal-shear values. 3D stiffness
matrices act on Voigt [eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy] (engineering shear).

SI units: W/(m K), Pa, m. Stiffness matrices act on Voigt [eps_xx, eps_yy, gamma_xy]
(gamma_xy = 2 eps_xy), as galerkin.elasticity.constitutive_matrix. A two-phase quantity is a pair
(matrix, inclusion) for the circular-inclusion functions and (phase 1, phase 2) for the
checkerboard; laminate quantities hold one value per layer, in stacking order. Keyword-only
registry names; a str for a quantity raises TypeError.
"""
from math import comb, gamma, pi

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["laminate_conductivity", "laminate_plane_stiffness", "checkerboard_conductivity",
           "circle_area_fraction", "wiener_conductivity_bounds", "hashin_shtrikman_conductivity_bounds",
           "rayleigh_square_array_conductivity", "perrins_square_array_conductivity",
           "plane_constitutive", "voigt_reuss_plane_stiffness", "equal_shear_plane_stiffness",
           "laminate_conductivity_3d", "isotropic_stiffness_3d", "laminate_stiffness_3d", "cube_volume_fraction",
           "wiener_conductivity_bounds_3d", "voigt_reuss_stiffness_3d", "equal_shear_stiffness_3d"]

PLANES = ("strain", "stress")


def _positive(values, name):
    v = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(v)) or np.any(v <= 0):
        raise ValueError(f"{name} must be finite and positive")
    return v


def _layers(thickness, *quantities):
    t = _positive(thickness, "thickness")
    if t.ndim != 1 or len(t) < 1:
        raise ValueError("thickness must hold one value per layer")
    out = [t / t.sum()]
    for name, q in quantities:
        v = np.asarray(q, dtype=float)
        if v.shape != t.shape or not np.all(np.isfinite(v)):
            raise ValueError(f"{name} must hold one finite value per layer")
        out.append(v)
    return out


def laminate_conductivity(*, thermal_conductivity, thickness):
    """(2, 2) effective conductivity of layers stacked along x: diag(1/<1/k>, <k>), W/(m K)."""
    refuse_text(thermal_conductivity=thermal_conductivity, thickness=thickness)
    f, k = _layers(thickness, ("thermal_conductivity", thermal_conductivity))
    _positive(k, "thermal_conductivity")
    return np.diag([1.0 / np.sum(f / k), np.sum(f * k)])


def plane_constitutive(*, youngs_modulus, poisson_ratio, plane):
    """(3, 3) isotropic plane stiffness on [eps_xx, eps_yy, gamma_xy], Pa (scalars)."""
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    lam, mu = _lame(float(youngs_modulus), float(poisson_ratio), plane)
    return np.array([[lam + 2 * mu, lam, 0.0], [lam, lam + 2 * mu, 0.0], [0.0, 0.0, mu]])


def _lame(e, nu, plane):
    if plane not in PLANES:
        raise ValueError("plane must be 'strain' or 'stress'")
    if not (np.isfinite(e) and e > 0 and -1.0 < nu < 0.5):
        raise ValueError("require youngs_modulus > 0 and -1 < poisson_ratio < 0.5")
    mu = e / (2 * (1 + nu))
    lam = e * nu / ((1 + nu) * (1 - 2 * nu))
    if plane == "stress":
        lam = 2 * lam * mu / (lam + 2 * mu)
    return lam, mu


def laminate_plane_stiffness(*, youngs_modulus, poisson_ratio, thickness, plane):
    """(3, 3) effective plane stiffness of isotropic layers stacked along x, Pa.

    n = (xx, xy) components (traction on the interfaces, continuous), t = yy (continuous strain):
    sigma_n = <D_nn^-1>^-1 (E_n + <D_nn^-1 D_nt> E_t), sigma_t = <D_tn eps_n + D_tt E_t>.
    """
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness)
    f, e, nu = _layers(thickness, ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio))
    n, t = [0, 2], [1]
    inv_nn = np.zeros((2, 2))
    inv_nt = np.zeros((2, 1))
    ds = []
    for fi, ei, nui in zip(f, e, nu):
        d = plane_constitutive(youngs_modulus=ei, poisson_ratio=nui, plane=plane)
        a = np.linalg.inv(d[np.ix_(n, n)])
        inv_nn += fi * a
        inv_nt += fi * a @ d[np.ix_(n, t)]
        ds.append(d)
    a_n = np.linalg.inv(inv_nn)                     # sigma_n = a_n (E_n + inv_nt E_t)
    c = np.zeros((3, 3))
    c[np.ix_(n, n)] = a_n
    c[np.ix_(n, t)] = a_n @ inv_nt
    # eps_n in layer i = D_nn^-1 (sigma_n - D_nt E_t); sigma_t = D_tn eps_n + D_tt E_t, averaged
    for fi, d in zip(f, ds):
        a = np.linalg.inv(d[np.ix_(n, n)])
        dtn, dnt, dtt = d[np.ix_(t, n)], d[np.ix_(n, t)], d[np.ix_(t, t)]
        c[np.ix_(t, n)] += fi * dtn @ a @ a_n
        c[np.ix_(t, t)] += fi * (dtn @ a @ (a_n @ inv_nt - dnt) + dtt)
    return c


def checkerboard_conductivity(*, thermal_conductivity):
    """(2, 2) effective conductivity of the two-phase checkerboard, sqrt(k1 k2) I, W/(m K)."""
    refuse_text(thermal_conductivity=thermal_conductivity)
    k1, k2 = _positive(pair(thermal_conductivity, "thermal_conductivity"), "thermal_conductivity")
    return np.sqrt(k1 * k2) * np.eye(2)


def circle_area_fraction(*, radius, length):
    """pi radius^2 / length^2 for a circle centred in a square cell; radius < length / 2."""
    refuse_text(radius=radius, length=length)
    r, a = float(_positive(radius, "radius")), float(_positive(length, "length"))
    if not r < a / 2:
        raise ValueError("the circle must lie inside the cell: radius < length / 2")
    return pi * r * r / (a * a)


def _phases(thermal_conductivity, radius, length):
    refuse_text(thermal_conductivity=thermal_conductivity)
    km, ki = _positive(pair(thermal_conductivity, "thermal_conductivity"), "thermal_conductivity")
    return float(km), float(ki), circle_area_fraction(radius=radius, length=length)


def wiener_conductivity_bounds(*, thermal_conductivity, radius, length):
    """(lower, upper) = (1/<1/k>, <k>), W/(m K)."""
    km, ki, f = _phases(thermal_conductivity, radius, length)
    return 1.0 / ((1 - f) / km + f / ki), (1 - f) * km + f * ki


def hashin_shtrikman_conductivity_bounds(*, thermal_conductivity, radius, length):
    """(lower, upper) two-dimensional Hashin-Shtrikman bounds for an isotropic two-phase medium, W/(m K).

    k_HS(a <- b) = k_a + f_b / (1/(k_b - k_a) + f_a/(2 k_a)); the bound built on the smaller
    conductivity is the lower one. Equal phases give the phase value.
    """
    km, ki, f = _phases(thermal_conductivity, radius, length)
    if km == ki:
        return km, km

    def hs(ka, fa, kb, fb):
        return ka + fb / (1.0 / (kb - ka) + fa / (2.0 * ka))
    a, b = hs(km, 1 - f, ki, f), hs(ki, f, km, 1 - f)
    return min(a, b), max(a, b)


def _lattice_sums(n_max):
    """Square-lattice sums G_{2k} = sum' p^{-2k} over p = i + j*1j (unit period), k >= 2, to n_max."""
    g = {4: gamma(0.25) ** 8 / (960 * pi ** 2)}
    c = {2: 3 * g[4], 3: 0.0}                            # c_k = (2k-1) G_{2k}; G_6 = 0 (square)
    g[6] = 0.0
    for k in range(4, n_max // 2 + 1):
        c[k] = 3.0 / ((2 * k + 1) * (k - 3)) * sum(c[m] * c[k - m] for m in range(2, k - 1))
        g[2 * k] = c[k] / (2 * k - 1)
    return g


def _rayleigh(f, beta, order):
    """K / k_m of the square array; unknowns b_l = B_l a^-l keep the system well scaled."""
    a = np.sqrt(f / pi)                                  # radius in a cell of unit area
    ls = list(range(1, order + 1, 2))
    g = _lattice_sums(2 * order + 2)
    g[2] = pi
    m_ = np.zeros((len(ls), len(ls)))
    for i, m in enumerate(ls):
        m_[i, i] -= 1.0 / beta
        for j, l in enumerate(ls):
            m_[i, j] += comb(l + m - 1, m) * g.get(l + m, 0.0) * a ** (l + m)
    rhs = np.zeros(len(ls))
    rhs[0] = a
    b = np.linalg.solve(m_, rhs)
    return 1.0 - 2.0 * pi * a * b[0]


def rayleigh_square_array_conductivity(*, thermal_conductivity, radius, length):
    """Effective conductivity (scalar, W/(m K)) of a square array of circular cylinders, Rayleigh's method.

    The multipole system -B_m / (beta a^{2m}) + sum_l C(l+m-1, m) S_{l+m} B_l = delta_{m1}
    (odd l, m; beta = (k_i - k_m)/(k_i + k_m); a the radius in a cell of unit area) gives
    K / k_m = 1 - 2 pi B_1. Each row m is multiplied by a^m and solved for b_l = B_l a^-l. Solved with odd orders up to 41 and up to 61; ValueError when they differ by
    more than 1e-12 relative (circles close to touching).
    """
    km, ki, f = _phases(thermal_conductivity, radius, length)
    if km == ki:
        return km
    beta = (ki - km) / (ki + km)
    a, b = _rayleigh(f, beta, 41), _rayleigh(f, beta, 61)
    if abs(a - b) > 1e-12 * abs(b):
        raise ValueError(f"Rayleigh series not converged at f = {f}: {a} against {b}")
    return km * b


def perrins_square_array_conductivity(*, thermal_conductivity, radius, length):
    """Perrins-McKenzie-McPhedran (1979) closed approximant for the square array, W/(m K)."""
    km, ki, f = _phases(thermal_conductivity, radius, length)
    if km == ki:
        return km
    t = (km + ki) / (km - ki)
    return km * (1 - 2 * f / (t + f - 0.305827 * f ** 4 * t / (t * t - 1.402958 * f ** 8) - 0.013362 * f ** 8))


def _two_phase_elastic(youngs_modulus, poisson_ratio, radius, length):
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    e = pair(youngs_modulus, "youngs_modulus")
    nu = pair(poisson_ratio, "poisson_ratio")
    return e, nu, circle_area_fraction(radius=radius, length=length)


def voigt_reuss_plane_stiffness(*, youngs_modulus, poisson_ratio, radius, length, plane):
    """(reuss, voigt): <D^-1>^-1 and <D> (3, 3), Pa, for matrix/inclusion pairs."""
    e, nu, f = _two_phase_elastic(youngs_modulus, poisson_ratio, radius, length)
    dm, di = (plane_constitutive(youngs_modulus=e[i], poisson_ratio=nu[i], plane=plane) for i in (0, 1))
    voigt = (1 - f) * dm + f * di
    reuss = np.linalg.inv((1 - f) * np.linalg.inv(dm) + f * np.linalg.inv(di))
    return reuss, voigt


def equal_shear_plane_stiffness(*, youngs_modulus, poisson_ratio, radius, length, plane):
    """(3, 3) exact plane stiffness when both phases share the shear modulus (Hill), Pa.

    ValueError when the two shear moduli differ by more than 1e-12 relative.
    """
    e, nu, f = _two_phase_elastic(youngs_modulus, poisson_ratio, radius, length)
    (lm, mm), (li, mi) = (_lame(float(e[i]), float(nu[i]), plane) for i in (0, 1))
    if abs(mm - mi) > 1e-12 * max(mm, mi):
        raise ValueError("the two phases must share the shear modulus")
    mu = mm
    w = np.array([1 - f, f])
    lam = np.array([lm, li])
    lam_star = np.sum(w * lam / (lam + 2 * mu)) / np.sum(w / (lam + 2 * mu))
    return np.array([[lam_star + 2 * mu, lam_star, 0.0], [lam_star, lam_star + 2 * mu, 0.0], [0.0, 0.0, mu]])


# ----------------------------------------------------------------------------- three dimensions

def laminate_conductivity_3d(*, thermal_conductivity, thickness):
    """(3, 3) effective conductivity of layers stacked along x: diag(1/<1/k>, <k>, <k>), W/(m K)."""
    k2 = laminate_conductivity(thermal_conductivity=thermal_conductivity, thickness=thickness)
    return np.diag([k2[0, 0], k2[1, 1], k2[1, 1]])


def isotropic_stiffness_3d(*, youngs_modulus, poisson_ratio):
    """(6, 6) isotropic stiffness on [eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy], Pa (scalars)."""
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    e, nu = float(youngs_modulus), float(poisson_ratio)
    if not (np.isfinite(e) and e > 0 and -1.0 < nu < 0.5):
        raise ValueError("require youngs_modulus > 0 and -1 < poisson_ratio < 0.5")
    lam, mu = e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))
    return _lame_stiffness_3d(lam, mu)


def _lame_stiffness_3d(lam, mu):
    c = np.zeros((6, 6))
    c[:3, :3] = lam
    c[range(3), range(3)] += 2 * mu
    c[range(3, 6), range(3, 6)] = mu
    return c


def _laminate(ds, f, n, t):
    """Effective stiffness of layers with continuous stress components n and strain components t."""
    size = len(n) + len(t)
    inv_nn = np.zeros((len(n), len(n)))
    inv_nt = np.zeros((len(n), len(t)))
    for fi, d in zip(f, ds):
        a = np.linalg.inv(d[np.ix_(n, n)])
        inv_nn += fi * a
        inv_nt += fi * a @ d[np.ix_(n, t)]
    a_n = np.linalg.inv(inv_nn)
    c = np.zeros((size, size))
    c[np.ix_(n, n)] = a_n
    c[np.ix_(n, t)] = a_n @ inv_nt
    for fi, d in zip(f, ds):
        a = np.linalg.inv(d[np.ix_(n, n)])
        dtn, dnt, dtt = d[np.ix_(t, n)], d[np.ix_(n, t)], d[np.ix_(t, t)]
        c[np.ix_(t, n)] += fi * dtn @ a @ a_n
        c[np.ix_(t, t)] += fi * (dtn @ a @ (a_n @ inv_nt - dnt) + dtt)
    return c


def laminate_stiffness_3d(*, youngs_modulus, poisson_ratio, thickness):
    """(6, 6) effective stiffness of isotropic layers stacked along x, Pa.

    Continuous across the interfaces: the tractions (sigma_xx, sigma_xz, sigma_xy) and the in-plane strains
    (eps_yy, eps_zz, gamma_yz); the same algebra as laminate_plane_stiffness.
    """
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness)
    f, e, nu = _layers(thickness, ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio))
    ds = [isotropic_stiffness_3d(youngs_modulus=ei, poisson_ratio=nui) for ei, nui in zip(e, nu)]
    return _laminate(ds, f, [0, 4, 5], [1, 2, 3])


def cube_volume_fraction(*, length):
    """(length[1] / length[0])^3: a cube inclusion of side length[1] in a cubic cell of side length[0]."""
    refuse_text(length=length)
    cell, side = (float(v) for v in _positive(pair(length, "length"), "length"))
    if not side < cell:
        raise ValueError("the inclusion must lie inside the cell: length[1] < length[0]")
    return (side / cell) ** 3


def wiener_conductivity_bounds_3d(*, thermal_conductivity, length):
    """(lower, upper) = (1/<1/k>, <k>) for a cube inclusion (matrix, inclusion pair), W/(m K)."""
    refuse_text(thermal_conductivity=thermal_conductivity)
    km, ki = _positive(pair(thermal_conductivity, "thermal_conductivity"), "thermal_conductivity")
    f = cube_volume_fraction(length=length)
    return 1.0 / ((1 - f) / km + f / ki), (1 - f) * km + f * ki


def _two_phase_3d(youngs_modulus, poisson_ratio, length):
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    e, nu = pair(youngs_modulus, "youngs_modulus"), pair(poisson_ratio, "poisson_ratio")
    ds = [isotropic_stiffness_3d(youngs_modulus=e[i], poisson_ratio=nu[i]) for i in (0, 1)]
    return ds, cube_volume_fraction(length=length)


def voigt_reuss_stiffness_3d(*, youngs_modulus, poisson_ratio, length):
    """(reuss, voigt): <D^-1>^-1 and <D> (6, 6), Pa, for a cube inclusion (matrix, inclusion pairs)."""
    (dm, di), f = _two_phase_3d(youngs_modulus, poisson_ratio, length)
    return np.linalg.inv((1 - f) * np.linalg.inv(dm) + f * np.linalg.inv(di)), (1 - f) * dm + f * di


def equal_shear_stiffness_3d(*, youngs_modulus, poisson_ratio, length):
    """(6, 6) exact stiffness when both phases share the shear modulus (Hill), Pa; any microstructure.

    lambda* = <lambda / (lambda + 2 mu)> / <1 / (lambda + 2 mu)>, C* = lambda* I (x) I + 2 mu I4.
    ValueError when the two shear moduli differ by more than 1e-12 relative.
    """
    (dm, di), f = _two_phase_3d(youngs_modulus, poisson_ratio, length)
    mm, mi = dm[3, 3], di[3, 3]
    if abs(mm - mi) > 1e-12 * max(mm, mi):
        raise ValueError("the two phases must share the shear modulus")
    lam = np.array([dm[0, 1], di[0, 1]])
    w = np.array([1 - f, f])
    lam_star = np.sum(w * lam / (lam + 2 * mm)) / np.sum(w / (lam + 2 * mm))
    return _lame_stiffness_3d(lam_star, mm)
