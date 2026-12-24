# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent reference for impact ionisation in a one-sided abrupt p+n junction (no solver code).

The field comes from the 1D Poisson equation with each carrier in equilibrium with its own side's contact (flat
quasi-Fermi levels), solved by ``scipy.integrate.solve_bvp`` on the two sides of the junction mapped onto [0, 1]. On
that field: Chynoweth's ``alpha = a exp(-b / E)``, the multiplication ``M(x)`` of a pair born at x (electrons move to
+x), the SRH generation of the depleted region, the long-diode diffusion currents of the neutral sides, the
generation-weighted ``I / I_0`` and the breakdown voltage where the ionisation integral reaches 1.
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import e, epsilon_0, k
from scipy.integrate import cumulative_trapezoid, solve_bvp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.optimize import brentq


@dataclass(frozen=True)
class Junction:
    n_a: float = 1e25                 # p+ side (m^-3)
    n_d: float = 1e22                 # n side (m^-3)
    ni: float = 1e16
    eps_r: float = 11.7
    temperature: float = 300.0
    mu_n: float = 0.14
    mu_p: float = 0.045
    tau: float = 1e-7                 # both carriers; SRH with traps at midgap
    p_side: float = 0.2e-6            # the p+ side's length in the field solve (m)
    n_side: float = 8e-6              # the n side's length in the field solve (m)
    coefficients: tuple = (7.03e7, 1.231e8, 1.582e8, 2.036e8)   # a_n (1/m), b_n (V/m), a_p, b_p


def thermal_voltage(j):
    return k * j.temperature / e


def field(j, volts, points=8001, tol=1e-6):
    """(x, psi, E) with x from the junction (p side negative), for the anode (p side) at ``volts`` against the
    cathode at 0 V. Carriers: n with the n side's level 0, p with the p side's level ``volts``. Solved in u = psi / V_T
    with the charge in units of N_D."""
    vt, eps = thermal_voltage(j), j.eps_r * epsilon_0
    u_p = volts / vt + np.arcsinh(-j.n_a / (2 * j.ni))
    u_n = np.arcsinh(j.n_d / (2 * j.ni))
    v = volts / vt
    scale = e * j.n_d / (eps * vt)                       # 1/m^2

    def charge(u, doping):                               # in units of N_D
        n = j.ni / j.n_d * np.exp(np.clip(u, -700, 700))
        p = j.ni / j.n_d * np.exp(np.clip(v - u, -700, 700))
        return p - n + doping / j.n_d

    def rhs(s, y):
        return np.vstack([y[1], -scale * j.p_side ** 2 * charge(y[0], -j.n_a),
                          y[3], -scale * j.n_side ** 2 * charge(y[2], j.n_d)])

    def bc(a, b):
        return np.array([a[0] - a[2], -a[1] / j.p_side - a[3] / j.n_side, b[0] - u_p, b[2] - u_n])

    width = np.sqrt(2 * eps * vt * (u_n - u_p) / (e * j.n_d))
    edge = min(width / j.n_side, 0.95)
    s = np.unique(np.concatenate([np.linspace(0, 1, 2001), np.linspace(max(edge - 0.05, 0), min(edge + 0.05, 1), 2001),
                                  np.geomspace(1e-6, 0.05, 2001)]))
    guess = np.zeros((4, len(s)))
    xn = s * j.n_side
    inside = xn < width
    u_j = u_p + 1e-3 / vt
    guess[2] = np.where(inside, u_n - (u_n - u_j) * (1 - xn / width) ** 2, u_n)
    guess[3] = np.where(inside, 2 * (u_n - u_j) * (1 - xn / width) / width * j.n_side, 0.0)
    guess[0] = u_p + (u_j - u_p) * np.exp(-s * 200)
    guess[1] = np.gradient(guess[0], s)
    sol = solve_bvp(rhs, bc, s, guess, tol=tol, max_nodes=2000000)
    if not sol.success:
        raise RuntimeError(f"the field solve did not converge at {volts} V: {sol.message}")
    s_fine = np.unique(np.concatenate([np.linspace(0, 1, points), sol.x]))
    yp, yn = sol.sol(s_fine)[0:2], sol.sol(s_fine)[2:4]
    x = np.concatenate([-(s_fine[::-1] * j.p_side), s_fine[1:] * j.n_side])
    psi = vt * np.concatenate([yp[0][::-1], yn[0][1:]])
    dpsi = vt * np.concatenate([(-yp[1] / j.p_side)[::-1], (yn[1] / j.n_side)[1:]])
    return x, psi, np.abs(dpsi)


def alphas(j, E):
    a_n, b_n, a_p, b_p = j.coefficients
    with np.errstate(divide="ignore", over="ignore"):
        return (np.where(E > 0, a_n * np.exp(-b_n / np.where(E > 0, E, 1.0)), 0.0),
                np.where(E > 0, a_p * np.exp(-b_p / np.where(E > 0, E, 1.0)), 0.0))


def multiplication(j, x, E):
    """(M(x) for a pair born at x, the breakdown denominator D). Electrons move to +x and holes to -x; with
    phi(x) = int_0^x (alpha_n - alpha_p), the currents dJ_n/dx = (alpha_n - alpha_p) J_n + alpha_p J + G give
    J = [J_p(W) + e^phi(W) (J_n(0) + int G e^-phi)] / D, D = 1 - e^phi(W) int_0^W alpha_p e^-phi, so a pair born at x
    is multiplied by M(x) = e^(phi(W) - phi(x)) / D (amendment 1, post hoc: the registered form had the exponent's
    sign reversed, which the equal-coefficient check cannot see; alpha_p = 0 gives M_n = e^int alpha_n)."""
    an, ap = alphas(j, E)
    phi = cumulative_trapezoid(an - ap, x, initial=0.0)
    denominator = 1.0 - np.exp(phi[-1]) * np.trapezoid(ap * np.exp(-phi), x)
    return np.exp(phi[-1] - phi) / denominator, 1.0 - denominator


def currents(j, volts, x, psi):
    """(G(x) of the depleted region, J_n into the p+ side, J_p into the n side), particles per m^3 s and per m^2 s."""
    vt = thermal_voltage(j)
    n = j.ni * np.exp(psi / vt)
    p = j.ni * np.exp((volts - psi) / vt)
    generation = (j.ni ** 2 - n * p) / (j.tau * (n + j.ni) + j.tau * (p + j.ni))
    depleted = (n < 0.1 * j.n_d) & (p < 0.1 * j.n_a) & (n * p < 0.5 * j.ni ** 2)
    d_n, d_p = j.mu_n * vt, j.mu_p * vt
    factor = 1.0 - np.exp(volts / vt)
    j_n = j.ni ** 2 / j.n_a * np.sqrt(d_n / j.tau) * factor
    j_p = j.ni ** 2 / j.n_d * np.sqrt(d_p / j.tau) * factor
    return np.where(depleted, generation, 0.0), j_n, j_p


def current_ratio(j, volts):
    """The generation-weighted I / I_0 at ``volts`` (reverse: negative) and the diffusion share of I_0."""
    x, psi, E = field(j, volts)
    M, _ = multiplication(j, x, E)
    G, j_n, j_p = currents(j, volts, x, psi)
    base = np.trapezoid(G, x) + j_n + j_p
    multiplied = np.trapezoid(G * M, x) + j_n * M[0] + j_p * M[-1]
    return multiplied / base, (j_n + j_p) / base


def ionisation_integral(j, volts):
    x, _, E = field(j, volts)
    return multiplication(j, x, E)[1]


def breakdown_voltage(j, low=-5.0, high=-100.0):
    return brentq(lambda v: ionisation_integral(j, v) - 1.0, low, high, xtol=1e-6)


def bias_for(j, target, low=-5.0, high=None):
    """The reverse bias where the reference I / I_0 is ``target`` (below breakdown)."""
    high = high if high is not None else breakdown_voltage(j) * 0.9999
    return brentq(lambda v: current_ratio(j, v)[0] - target, low, high, xtol=1e-6)


# ---- a graded junction (the held-out breakdown case) -------------------------------------------------------------

@dataclass(frozen=True)
class GradedJunction(Junction):
    """A Gaussian p+ diffusion into a uniform n side: N_A(x) = n_a exp(-(x / spread)^2) from the anode at x = 0,
    N_D = n_d everywhere. The junction is where N_A = N_D. The field solve runs over [0, length]."""
    spread: float = 0.1e-6
    length: float = 8e-6

    def net(self, x):
        return self.n_d - self.n_a * np.exp(-(np.asarray(x) / self.spread) ** 2)

    @property
    def junction(self):
        return self.spread * np.sqrt(np.log(self.n_a / self.n_d))


def graded_grid(j, points=40001):
    """A grid on [0, length], fine (0.2 nm) to 1 um past the junction, then geometric."""
    fine = np.linspace(0.0, j.junction + 1e-6, int((j.junction + 1e-6) / 0.2e-9) + 1)
    coarse = j.junction + 1e-6 + np.cumsum(np.geomspace(0.2e-9, 2e-8, points // 4))
    x = np.concatenate([fine, coarse[coarse < j.length], [j.length]])
    return x


def graded_field(j, volts, x=None):
    """(x, psi, E) of the graded junction (x from the anode), each carrier at its own contact's level (holes at
    ``volts``, electrons at 0 V): the 1D Poisson equation alone, in u = psi / V_T, by three-point differences on
    ``graded_grid`` and damped Newton (steps of at most 1 in u), ramped from 0 V in 1 V steps. E from the centred
    difference."""
    x = graded_grid(j) if x is None else x
    vt, eps = thermal_voltage(j), j.eps_r * epsilon_0
    c = e / (eps * vt)
    h = np.diff(x)
    hm = np.r_[h[0], h]
    hp = np.r_[h, h[-1]]
    vol = (hm + hp) / 2
    net = j.net(x)
    u = np.arcsinh(net / (2 * j.ni))
    steps = np.linspace(0.0, volts, int(np.ceil(abs(volts))) + 1)[1:] if volts else [0.0]
    for v in steps:
        w = v / vt
        u[0] = w + np.arcsinh(net[0] / (2 * j.ni))
        u[-1] = np.arcsinh(net[-1] / (2 * j.ni))
        for _ in range(200):
            n = j.ni * np.exp(u)
            p = j.ni * np.exp(w - u)
            lap = np.zeros_like(u)
            lap[1:-1] = (u[2:] - u[1:-1]) / h[1:] - (u[1:-1] - u[:-2]) / h[:-1]
            f = lap + c * vol * (p - n + net)
            f[0] = f[-1] = 0.0
            diag = np.zeros_like(u)
            diag[1:-1] = -1 / h[1:] - 1 / h[:-1] - c * vol[1:-1] * (p[1:-1] + n[1:-1])
            diag[0] = diag[-1] = 1.0
            upper = np.r_[0.0, 1 / h[1:]]
            lower = np.r_[1 / h[:-1], 0.0]
            ab = np.zeros((3, len(u)))
            ab[0, 1:] = upper
            ab[1] = diag
            ab[2, :-1] = lower
            du = solve_banded((1, 1), ab, -f)
            du = np.clip(du, -1.0, 1.0)
            u += du
            if np.max(np.abs(du)) < 1e-12:
                break
        else:
            raise RuntimeError(f"the graded field did not converge at {v} V")
    psi = vt * u
    return x, psi, np.abs(np.gradient(psi, x))


def graded_current_ratio(j, volts):
    """I / I_0 of the graded junction: SRH generation where both carriers are below a tenth of |N| and n p below
    half of ni^2, weighted by M; the neutral sides' diffusion is left out (its share is about 1e-5 on the abrupt
    junction). Returns (I / I_0, M(0), ionisation integral)."""
    x, psi, E = graded_field(j, volts)
    M, integral = multiplication(j, x, E)
    vt = thermal_voltage(j)
    n = j.ni * np.exp(psi / vt)
    p = j.ni * np.exp((volts - psi) / vt)
    generation = (j.ni ** 2 - n * p) / (j.tau * (n + j.ni) + j.tau * (p + j.ni))
    net = np.abs(j.net(x))
    depleted = (n < 0.1 * net) & (p < 0.1 * net) & (n * p < 0.5 * j.ni ** 2)
    G = np.where(depleted, generation, 0.0)
    return np.trapezoid(G * M, x) / np.trapezoid(G, x), M[0], integral


def graded_breakdown_voltage(j, low=-5.0, high=-120.0):
    return brentq(lambda v: multiplication(j, *graded_field(j, v)[::2])[1] - 1.0, low, high, xtol=1e-6)


# ---- a strip whose edges cross the field at 45 degrees (amendment 2, R2) -------------------------------------------

def diagonal_strip(length, d):
    """A strip [0, length] x [0, 2 d] of right isosceles triangles whose legs run at +-45 deg to x and whose
    hypotenuses run along x (their box coupling is 0), so every edge that carries current crosses an x-directed field
    at 45 deg. Two half columns of axis-aligned triangles close the ends. Boundary tags left and right."""
    from galerkin.mesh import Mesh
    m = int(round(length / d))
    if m % 2:
        m += 1
    pts, index = [], {}

    def node(i, j):
        if (i, j) not in index:
            index[(i, j)] = len(pts)
            pts.append((i * length / m, j * d))
        return index[(i, j)]
    tris = []
    for i in range(0, m, 2):                       # bottom row: (i,0) (i+2,0) (i+1,1); top row likewise
        tris.append((node(i, 0), node(i + 2, 0), node(i + 1, 1)))
        tris.append((node(i + 1, 1), node(i + 2, 2), node(i, 2)))
    for i in range(1, m - 1, 2):                   # the middle diamonds' halves: (i,1) (i+1,0) (i+2,1) and above
        tris.append((node(i, 1), node(i + 1, 0), node(i + 2, 1)))
        tris.append((node(i, 1), node(i + 2, 1), node(i + 1, 2)))
    # the ends: (0,0) (1,1) (0,1) and (0,1) (1,1) (0,2); at m likewise
    tris += [(node(0, 0), node(1, 1), node(0, 1)), (node(0, 1), node(1, 1), node(0, 2)),
             (node(m, 0), node(m, 1), node(m - 1, 1)), (node(m, 1), node(m, 2), node(m - 1, 1))]
    nodes = np.array(pts)
    tris = np.array(tris)
    a, b, c = nodes[tris[:, 0]], nodes[tris[:, 1]], nodes[tris[:, 2]]
    cross = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
    tris[cross < 0] = tris[cross < 0][:, [0, 2, 1]]
    left = np.flatnonzero(np.isclose(nodes[:, 0], 0.0))
    right = np.flatnonzero(np.isclose(nodes[:, 0], length))
    return Mesh(nodes, tris, {"left": left, "right": right})


# ---- a cylindrical junction (amendment 2's held-out case; the rounded-junction piece) ------------------------------

@dataclass(frozen=True)
class CylindricalJunction(Junction):
    """A radial graded p+ region: N_A(r) = n_a exp(-(r / spread)^2), N_D = n_d, for r in [inner, outer]; the anode
    is the inner arc, the cathode the outer one. The junction radius is where N_A = N_D."""
    spread: float = 1e-6 / np.sqrt(np.log(1e3))
    inner: float = 0.5e-6
    outer: float = 9e-6

    def net(self, r):
        return self.n_d - self.n_a * np.exp(-(np.asarray(r) / self.spread) ** 2)

    @property
    def junction(self):
        return self.spread * np.sqrt(np.log(self.n_a / self.n_d))


def radial_grid(j, h=0.5e-9):
    """r from inner to outer: h through the junction and 3 um past it, then geometric."""
    fine = np.arange(j.inner, j.junction + 3e-6, h)
    coarse = fine[-1] + np.cumsum(np.geomspace(h, 5e-8, 4000))
    return np.concatenate([fine, coarse[coarse < j.outer], [j.outer]])


def radial_field(j, volts, r=None):
    """(r, psi, E) of the cylindrical junction: ``(1/r)(r u')' = -c (p - n + N)`` by conservative three-point
    differences on ``radial_grid``, damped Newton (steps of at most 1 in u), ramped from 0 V in 1 V steps; each
    carrier at its contact's level (holes at ``volts`` on the anode, electrons at 0 V)."""
    r = radial_grid(j) if r is None else r
    vt, eps = thermal_voltage(j), j.eps_r * epsilon_0
    c = e / (eps * vt)
    h = np.diff(r)
    rm = (r[1:] + r[:-1]) / 2                                    # r at the faces
    vol = np.zeros_like(r)
    vol[1:-1] = (rm[1:] ** 2 - rm[:-1] ** 2) / 2                 # int r dr over each cell
    net = j.net(r)
    u = np.arcsinh(net / (2 * j.ni))
    steps = np.linspace(0.0, volts, int(np.ceil(abs(volts))) + 1)[1:] if volts else [0.0]
    for v in steps:
        w = v / vt
        u[0] = w + np.arcsinh(net[0] / (2 * j.ni))
        u[-1] = np.arcsinh(net[-1] / (2 * j.ni))
        for _ in range(200):
            n = j.ni * np.exp(u)
            p = j.ni * np.exp(w - u)
            flux = rm * np.diff(u) / h
            f = np.zeros_like(u)
            f[1:-1] = flux[1:] - flux[:-1] + c * vol[1:-1] * (p[1:-1] - n[1:-1] + net[1:-1])
            ab = np.zeros((3, len(u)))
            ab[1, 1:-1] = -rm[1:] / h[1:] - rm[:-1] / h[:-1] - c * vol[1:-1] * (p[1:-1] + n[1:-1])
            ab[1, 0] = ab[1, -1] = 1.0
            ab[0, 2:] = rm[1:] / h[1:]
            ab[2, :-2] = rm[:-1] / h[:-1]
            du = np.clip(solve_banded((1, 1), ab, -f), -1.0, 1.0)
            u += du
            if np.max(np.abs(du)) < 1e-12:
                break
        else:
            raise RuntimeError(f"the radial field did not converge at {v} V")
    psi = vt * u
    return r, psi, np.abs(np.gradient(psi, r))


def radial_current_ratio(j, volts):
    """I / I_0 of the cylindrical junction: the depleted region's SRH generation weighted by r (the area of a
    ring) and by M along r (``multiplication``: d(r J)/dr has the 1D form); the neutral sides' diffusion is left
    out. Returns (I / I_0, ionisation integral)."""
    r, psi, E = radial_field(j, volts)
    M, integral = multiplication(j, r, E)
    vt = thermal_voltage(j)
    n = j.ni * np.exp(psi / vt)
    p = j.ni * np.exp((volts - psi) / vt)
    generation = (j.ni ** 2 - n * p) / (j.tau * (n + j.ni) + j.tau * (p + j.ni))
    net = np.abs(j.net(r))
    G = np.where((n < 0.1 * net) & (p < 0.1 * net) & (n * p < 0.5 * j.ni ** 2), generation, 0.0) * r
    return np.trapezoid(G * M, r) / np.trapezoid(G, r), integral


def radial_breakdown_voltage(j, low=-5.0, high=-60.0):
    return brentq(lambda v: multiplication(j, *radial_field(j, v)[::2])[1] - 1.0, low, high, xtol=1e-6)


def quarter_annulus_mesh(inner, outer, h_fine, band, seed=0, jitter=0.15):
    """An unstructured Delaunay mesh of the quarter annulus inner <= r <= outer, 0 <= theta <= pi/2: rings of
    points (spacing h_fine for r in ``band``, growing geometrically outside it), each ring's points jittered in
    angle and radius by ``jitter`` of the spacing (not the boundary rings or the two straight sides), then scipy's
    Delaunay triangulation; triangles whose centroid is inside the inner arc are removed. Tags: anode (the inner
    arc), cathode (the outer arc)."""
    from scipy.spatial import Delaunay
    from galerkin.mesh import Mesh
    rng = np.random.default_rng(seed)
    radii = [inner]
    while radii[-1] < outer:
        r = radii[-1]
        if band[0] <= r <= band[1]:
            step = h_fine
        else:
            gap = band[0] - r if r < band[0] else r - band[1]
            step = h_fine * (1.0 + gap / (5 * h_fine)) ** 0.8
        radii.append(min(r + step, outer))
    radii = np.array(radii)
    pts, tag = [], []
    for k, r in enumerate(radii):
        dr = (radii[min(k + 1, len(radii) - 1)] - radii[max(k - 1, 0)]) / 2
        count = max(int(np.ceil(np.pi / 2 * r / dr)), 2)
        theta = np.linspace(0.0, np.pi / 2, count + 1)
        rr = np.full_like(theta, r)
        if 0 < k < len(radii) - 1:
            theta[1:-1] += jitter * (np.pi / 2 / count) * rng.uniform(-1, 1, count - 1)
            rr[1:-1] += jitter * dr * rng.uniform(-1, 1, count - 1)
        pts.append(np.column_stack([rr * np.cos(theta), rr * np.sin(theta)]))
        tag.append(np.full(len(theta), 0 if k == 0 else (2 if k == len(radii) - 1 else 1)))
    nodes = np.concatenate(pts)
    tag = np.concatenate(tag)
    tri = Delaunay(nodes).simplices
    centroid = nodes[tri].mean(axis=1)
    rc = np.hypot(centroid[:, 0], centroid[:, 1])
    tri = tri[rc > inner]
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    cross = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
    tri[cross < 0] = tri[cross < 0][:, [0, 2, 1]]
    return Mesh(nodes, tri, {"anode": np.flatnonzero(tag == 0), "cathode": np.flatnonzero(tag == 2)})


# ---- amendment 3: the transistor of M1 and M3, and M3's comparison --------------------------------------------------

def transistor_mesh(first=0.5e-9, tox=5e-9, channel=1e-6, sd=0.3e-6, depth=0.15e-6, height=1.0e-6):
    """The review's n-MOS of amendment 3 (M1): a tensor grid, oxide (tox, 1 nm cells) on top of the silicon (cells of
    ``first`` at the interface, growing by 1.15 to 50 nm, ``height`` deep); x cells of 5 nm at the channel's ends,
    growing to 25 nm. Tags: source and drain on the side faces of the n+ regions (``depth`` deep), body below, gate
    on the oxide over the channel. Regions oxide, si. Returns (mesh, n+ indicator f(x, y))."""
    from galerkin.mesh import Mesh
    width = 2 * sd + channel
    xs, xd = sd, sd + channel
    x = [0.0]
    while x[-1] < width:
        near = min(abs(x[-1] - xs), abs(x[-1] - xd))
        x.append(min(x[-1] + min(5e-9 + 0.1 * near, 25e-9), width))
    si, step = [0.0], first
    while si[-1] > -height:
        si.append(max(si[-1] - step, -height))
        step = min(step * 1.15, 50e-9)
    x, y = np.array(x), np.unique(np.concatenate([np.linspace(0.0, tox, 6), si]))
    nx, ny = len(x), len(y)
    X, Y = np.meshgrid(x, y, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    idx = np.arange(nx * ny).reshape(ny, nx)
    a, b, c, d = idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel(), idx[1:, :-1].ravel()
    tri = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    regions = np.where(nodes[tri].mean(axis=1)[:, 1] > 0, 0, 1)
    Xn, Yn = nodes.T
    tags = {"source": np.flatnonzero((Xn == 0) & (Yn <= 0) & (Yn >= -depth)),
            "drain": np.flatnonzero((Xn == x[-1]) & (Yn <= 0) & (Yn >= -depth)),
            "body": np.flatnonzero(Yn == y[0]),
            "gate": np.flatnonzero((Yn == y[-1]) & (Xn >= xs) & (Xn <= xd))}
    mesh = Mesh(nodes, tri, tags, regions=regions, region_names=["oxide", "si"])
    return mesh, (lambda x, y: ((x < xs) | (x > xd)) & (y > -depth))


def generation_jacobian_check(problem, state, h=1e-6):
    """M3's comparison (amendment 3, a post hoc method): the generation's own Jacobian (with ionisation minus
    without) against Richardson-extrapolated central differences of the residual's generation part (steps h, h/2),
    per block (psi, delta_n, delta_p). Returns {(row block, column block): (error, scale)}, scale the block's largest
    difference entry; a block whose scale is within 100 times the differences' rounding floor is None (unresolved)."""
    import scipy.sparse as sp
    saved = problem.ii
    jac, fixed = problem.jacobian(state)
    problem.ii = None
    jac0, _ = problem.jacobian(state)
    problem.ii = saved
    A = (sp.csc_matrix((jac.values, (jac.rows, jac.cols)), shape=jac.shape)
         - sp.csc_matrix((jac0.values, (jac0.rows, jac0.cols)), shape=jac0.shape)).tocsc()
    N, Ns, s = problem.N, problem.Ns, problem.d.semi_nodes

    def generation(t):
        r = problem.stacked_residual(t)
        problem.ii = None
        r0 = problem.stacked_residual(t)
        problem.ii = saved
        r = r - r0
        r[fixed] = 0
        return r

    which = np.zeros(jac.shape[0], dtype=int)
    which[N:N + Ns], which[N + Ns:] = 1, 2
    err, scale = np.zeros((3, 3)), np.zeros((3, 3))
    for col in np.flatnonzero(~fixed):
        def central(step):
            out = np.zeros(jac.shape[0])
            for sign in (1, -1):
                t = state.copy()
                target = t.psi if col < N else (t.delta_n if col < N + Ns else t.delta_p)
                target[col if col < N else s[(col - N) % Ns]] += sign * step
                out += sign * generation(t) / (2 * step)
            return out
        num = (4 * central(h / 2) - central(h)) / 3
        ana = A[:, col].toarray().ravel()
        for rb in range(3):
            m = (which == rb) & ~fixed
            if m.any():
                err[rb, which[col]] = max(err[rb, which[col]], np.abs(ana[m] - num[m]).max())
                scale[rb, which[col]] = max(scale[rb, which[col]], np.abs(num[m]).max())
    floor = 2.2e-16 * np.abs(generation(state)).max() / (h / 2)
    return {(rb, cb): (None if scale[rb, cb] <= 100 * floor else (err[rb, cb], scale[rb, cb]))
            for rb in range(3) for cb in range(3)}
