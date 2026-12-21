# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Manufactured solutions and error norms for the galerkin.rans tests (written before results).

The Spalart–Allmaras model is typed here again from the publications (Spalart and Allmaras, La Recherche
Aerospatiale 1, 1994; Allmaras, Johnson and Spalart, ICCFD7-1902, 2012: SA-neg, noft2, S-tilde limiting),
independently of galerkin.rans, and differentiated by sympy to give the manufactured sources.
"""
import numpy as np
import sympy as s
from scipy import special

import stokes_cases

from galerkin import _p2_geometry as p2
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.core.quadrature import triangle_symmetric_rule

NU = 0.01
RHO = 1.0
x, y = s.symbols("x y", real=True)

# the model constants
CB1, SIGMA, CB2, KAPPA = s.Rational(1355, 10000), s.Rational(2, 3), s.Rational(622, 1000), s.Rational(41, 100)
CW2, CW3, CV1, CV2, CV3, CT3, CN1 = (s.Rational(3, 10), 2, s.Rational(71, 10), s.Rational(7, 10),
                                     s.Rational(9, 10), s.Rational(6, 5), 16)
CW1 = CB1 / KAPPA ** 2 + (1 + CB2) / SIGMA


def _model(nt, S, d, nu):
    """(P - D, f_n, mu_t / rho) of SA-neg noft2 as sympy Piecewise expressions."""
    chi = nt / nu
    fv1 = chi ** 3 / (chi ** 3 + CV1 ** 3)
    fv2 = 1 - chi / (1 + chi * fv1)
    sbar = nt * fv2 / (KAPPA ** 2 * d ** 2)
    stilde = s.Piecewise((S + sbar, sbar >= -CV2 * S),
                         (S + S * (CV2 ** 2 * S + CV3 * sbar) / ((CV3 - 2 * CV2) * S - sbar), True))
    r = s.Min(nt / (stilde * KAPPA ** 2 * d ** 2), 10)
    g = r + CW2 * (r ** 6 - r)
    fw = g * ((1 + CW3 ** 6) / (g ** 6 + CW3 ** 6)) ** s.Rational(1, 6)
    pos = nt >= 0
    source = s.Piecewise((CB1 * stilde * nt - CW1 * fw * (nt / d) ** 2, pos),
                         (CB1 * (1 - CT3) * S * nt + CW1 * (nt / d) ** 2, True))
    fn = s.Piecewise((1, pos), ((CN1 + chi ** 3) / (CN1 - chi ** 3), True))
    nut = s.Piecewise((nt * fv1, pos), (0, True))
    return source, fn, nut, sbar, stilde, r


def manufactured(case):
    """Callables (velocity, pressure, nt, body force, nt source, wall distance) and checks for case "a" or "b".

    Stream function psi = y + 8 y^2 + 0.1 sin(pi x) sin(pi y): u = dpsi/dy, v = -dpsi/dx (divergence free); the
    vorticity -lap psi = -16 + 0.2 pi^2 sin sin lies in [-16, -14], so S = |omega| is smooth. p = 0.1 cos(pi x)
    cos(pi y) (mean zero). d = y + 0.1. Case a: nt = nu (19 + cos(pi x) sin(pi y + 0.3)) in [18 nu, 20 nu], where
    f_v2 is near 0 so the S-tilde limiter is inactive and r < 10. Case b: nt = nu (1.5 - 3 sin(pi x) sin(pi y)),
    1.5 nu on the boundary and negative in the middle: it changes sign along a curve inside the domain.
    """
    nu = s.Rational(1, 100)
    psi = y + 8 * y ** 2 + s.Rational(1, 10) * s.sin(s.pi * x) * s.sin(s.pi * y)
    u, v = s.diff(psi, y), -s.diff(psi, x)
    p = s.Rational(1, 10) * s.cos(s.pi * x) * s.cos(s.pi * y)
    if case == "a":
        nt = nu * (19 + s.cos(s.pi * x) * s.sin(s.pi * y + s.Rational(3, 10)))
    else:
        nt = nu * (s.Rational(3, 2) - 3 * s.sin(s.pi * x) * s.sin(s.pi * y))
    d = y + s.Rational(1, 10)
    return _fields(u, v, p, nt, d, nu)                                 # omega < 0 everywhere


def _fields(u, v, p, nt, d, nu):
    """Numerical callables of the exact fields and of the forcing and SA source that make them a solution of the
    typed model (omega = dv/dx - du/dy must be negative in the domain, so S = -omega)."""
    omega = s.diff(v, x) - s.diff(u, y)
    S = -omega
    source, fn, nut, sbar, stilde, _r = _model(nt, S, d, nu)
    mu_eff = RHO * (nu + nut)
    vel = (u, v)
    grads = [[s.diff(c, var) for var in (x, y)] for c in vel]
    f = []
    for c in range(2):
        conv = RHO * (u * grads[c][0] + v * grads[c][1])
        visc = sum(s.diff(mu_eff * (grads[c][dd] + grads[dd][c]), var) for dd, var in enumerate((x, y)))
        f.append(conv - visc + s.diff(p, (x, y)[c]))
    gnt = (s.diff(nt, x), s.diff(nt, y))
    diffusion = (s.diff((nu + nt * fn) * gnt[0], x) + s.diff((nu + nt * fn) * gnt[1], y)
                 + CB2 * (gnt[0] ** 2 + gnt[1] ** 2)) / SIGMA
    sa = u * gnt[0] + v * gnt[1] - source - diffusion
    mods = [{"Min": np.minimum, "Max": np.maximum, "erf": special.erf}, "numpy"]
    lam = lambda e: s.lambdify((x, y), e, modules=mods)          # noqa: E731
    fu, fv, fp, fnt, ff0, ff1, fsa, fd = (lam(e) for e in (u, v, p, nt, f[0], f[1], sa, d))
    fsbar, fr = lam(sbar - (-CV2 * S)), lam(nt / (stilde * KAPPA ** 2 * d ** 2))

    def bcast(fun):
        return lambda X, Y: np.broadcast_to(np.asarray(fun(X, Y), dtype=float), np.shape(X)).astype(float)

    fu, fv, fp, fnt, ff0, ff1, fsa, fd = map(bcast, (fu, fv, fp, fnt, ff0, ff1, fsa, fd))
    return dict(
        velocity=lambda X, Y: np.stack([fu(X, Y), fv(X, Y)], axis=-1),
        pressure=fp, nt=fnt, force=lambda X, Y: np.stack([ff0(X, Y), ff1(X, Y)], axis=-1), source=fsa,
        distance=fd, limiter_margin=bcast(fsbar), r=bcast(fr), omega=bcast(lam(omega)))


def l2_errors(result, exact, mesh):
    """L2 errors of u, v, nt (P2) and p (P1) by the 12-point rule, and the L2 norms of the exact fields."""
    space = p2.space(mesh)
    _grad, area, _b, _w, _pts = p2.affine_geometry(mesh)
    bary, weights = triangle_symmetric_rule(6)
    tri = np.asarray(mesh.triangles)
    pts = np.einsum("qa,tad->tqd", bary, np.asarray(mesh.nodes)[tri])
    W = area[:, None] * weights[None, :]
    N = p2.basis(bary)
    X, Y = pts[..., 0], pts[..., 1]
    cells = space.cells
    uh = np.einsum("qi,tic->tqc", N, result.velocity[cells])
    nth = np.einsum("qi,ti->tq", N, result.spalart_allmaras_working_variable[cells])
    ph = np.einsum("qa,ta->tq", bary, result.pressure[tri])
    ue, nte, pe = exact["velocity"](X, Y), exact["nt"](X, Y), exact["pressure"](X, Y)
    ph = ph - np.sum(W * ph) / np.sum(W)
    pe = pe - np.sum(W * pe) / np.sum(W)

    def norm(a):
        return float(np.sqrt(np.sum(W * a ** 2)))
    return {"u": norm(uh[..., 0] - ue[..., 0]), "v": norm(uh[..., 1] - ue[..., 1]), "nt": norm(nth - nte),
            "p": norm(ph - pe)}


def all_walls(exact):
    """Dirichlet data for the unit square: every side carries the exact velocity and nt."""
    sides = ("bottom", "top", "left", "right")
    return {k: exact["velocity"] for k in sides}, {k: exact["nt"] for k in sides}


# ----------------------------------------------------------------------------- the zero-pressure-gradient flat plate

def _geometric(first, length, n):
    """n spacings growing geometrically from ``first`` that sum to ``length`` (ratio found by bisection)."""
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        total = first * (r ** n - 1) / (r - 1)
        lo, hi = (r, hi) if total < length else (lo, r)
    r = 0.5 * (lo + hi)
    steps = first * r ** np.arange(n)
    return np.concatenate([[0.0], np.cumsum(steps / steps.sum() * length)])


#: the finest mesh M3: cells upstream, on the plate, across; first spacings normal to and along the plate
PLATE_M3 = dict(upstream=32, plate=96, normal=64, first_y=2e-6, first_x=2e-4)
PLATE_X0, PLATE_LENGTH, PLATE_HEIGHT = -0.33, 2.0, 1.0


def plate_lines(level):
    """(x lines, y lines) of mesh M<level> (1, 2 or 3): M3's lines, every 2^(3 - level)-th."""
    m = PLATE_M3
    xp = _geometric(m["first_x"], PLATE_LENGTH, m["plate"])
    xu = -_geometric(m["first_x"], -PLATE_X0, m["upstream"])[::-1]
    xs = np.concatenate([xu[:-1], xp])
    ys = _geometric(m["first_y"], PLATE_HEIGHT, m["normal"])
    step = 2 ** (3 - level)
    return xs[::step], ys[::step]


def plate_mesh(level):
    """Structured triangles on [-0.33, 2] x [0, 1] (each cell split along alternating diagonals); boundary edge tags
    inflow (x = -0.33), symmetry (y = 0, x < 0), plate (y = 0, x >= 0), top (y = 1), outflow (x = 2)."""
    from galerkin.mesh import Mesh
    xs, ys = plate_lines(level)
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (i * (ny + 1) + j).ravel()
    n10, n01, n11 = n00 + ny + 1, n00 + 1, n00 + ny + 2
    flip = ((i + j) % 2).ravel().astype(bool)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    node = lambda a, b: a * (ny + 1) + b                                        # noqa: E731
    lead = int(np.argmin(np.abs(xs)))
    edges = {"inflow": np.array([[node(0, b), node(0, b + 1)] for b in range(ny)]),
             "outflow": np.array([[node(nx, b), node(nx, b + 1)] for b in range(ny)]),
             "top": np.array([[node(a, ny), node(a + 1, ny)] for a in range(nx)]),
             "symmetry": np.array([[node(a, 0), node(a + 1, 0)] for a in range(lead)]),
             "plate": np.array([[node(a, 0), node(a + 1, 0)] for a in range(lead, nx)])}
    boundary = {k: np.unique(v) for k, v in edges.items()}
    return Mesh(nodes, np.concatenate([t1, t2]), boundary, edges)


def plate_conditions(nu):
    """Keyword arguments of solve_rans_spalart_allmaras_2d for the flat plate with U = 1, rho = 1."""
    return dict(mass_density=1.0, dynamic_viscosity=nu, wall_tags=("plate",),
                prescribed_velocity={"inflow": (1.0, 0.0), "symmetry": (None, 0.0)},
                prescribed_spalart_allmaras_working_variable={"inflow": 3 * nu}, initial_velocity=(1.0, 0.0), characteristic_velocity=1.0)


# ----------------------------------------------------------------------------- flat-plate profiles

def wall_value(result, tag, x):
    """The skin-friction coefficient and the wall shear stress at x, linear between the wall edge midpoints."""
    xs = result.wall_points[tag][:, 0]
    order = np.argsort(xs)
    return (float(np.interp(x, xs[order], result.skin_friction_coefficient[tag][order])),
            float(np.interp(x, xs[order], result.wall_shear_stress[tag][order])))


def profile(result, x, level, nu, sub=8):
    """(y, u, nu_t / nu) on the vertical line at x: every y line of mesh ``level`` with ``sub`` points between lines."""
    _xs, ys = plate_lines(level)
    y = np.unique(np.concatenate([np.linspace(a, b, sub + 1) for a, b in zip(ys[:-1], ys[1:])]))
    y = np.clip(y, 0.0, PLATE_HEIGHT * (1 - 1e-12))
    fields = result.evaluate(np.column_stack([np.full_like(y, x), y]))
    nt = fields["spalart_allmaras_working_variable"]
    chi = nt / nu
    fv1 = np.where(nt >= 0, chi ** 3 / (chi ** 3 + 7.1 ** 3), 0.0)
    return y, fields["velocity"][:, 0], np.where(nt >= 0, chi * fv1, 0.0)


def boundary_layer(result, x, level, nu):
    """(edge velocity U_e, momentum thickness theta, delta_99) at x; U_e is the largest velocity of the profile."""
    y, u, _nut = profile(result, x, level, nu)
    ue = float(np.max(u))
    s = u / ue
    theta = float(np.trapezoid(s * (1 - s), y))
    k = int(np.argmax(s >= 0.99))
    d99 = float(np.interp(0.99, s[k - 1:k + 1], y[k - 1:k + 1])) if k > 0 else float(y[0])
    return ue, theta, d99


def boundary_layer_to_edge(result, x, level, nu):
    """Post hoc (2026-12-21, after the judged run): as boundary_layer, but theta integrates only up to the height
    where the profile reaches U_e. boundary_layer integrates over the whole domain height, where a slow variation
    of the outer velocity (1.0018 to 1.0000 across the 1 m domain on M3) adds to theta."""
    y, u, _nut = profile(result, x, level, nu)
    k_e = int(np.argmax(u))
    ue = float(u[k_e])
    s = u[:k_e + 1] / ue
    theta = float(np.trapezoid(s * (1 - s), y[:k_e + 1]))
    k = int(np.argmax(s >= 0.99))
    d99 = float(np.interp(0.99, s[k - 1:k + 1], y[k - 1:k + 1])) if k > 0 else float(y[0])
    return ue, theta, d99


def coles_fernholz(re_theta):
    """c_f = 2 [(1/0.384) ln Re_theta + 4.127]^-2 (Nagib, Chauhan and Monkewitz 2007)."""
    return 2.0 / ((1 / 0.384) * np.log(re_theta) + 4.127) ** 2


# ----------------------------------------------------------------------------- manufactured-solution runs

def solve_mms(case, n):
    exact = manufactured(case)
    mesh = stokes_cases.box_mesh(1.0, 1.0, n, n)
    velocity, nt = all_walls(exact)
    result = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=RHO, dynamic_viscosity=NU, wall_tags=(), prescribed_velocity=velocity,
        prescribed_spalart_allmaras_working_variable=nt, body_force_density=exact["force"], spalart_allmaras_source=exact["source"],
        wall_distance=exact["distance"])
    return result, exact, mesh


def orders(case, meshes=(8, 16, 32)):
    errors = []
    for n in meshes:
        result, exact, mesh = solve_mms(case, n)
        assert result.residual_history[-1] <= 1e-8
        errors.append(l2_errors(result, exact, mesh))
    return errors, {k: np.log2(errors[-2][k] / errors[-1][k]) for k in errors[0]}


# ----------------------------------------------------------------------------- MS1 (Eca et al. 2007)

def ms1():
    """MS1 of Eca, Hoekstra, Hay and Pelletier (Int. J. Numer. Meth. Fluids 54, 2007) as stated by Rumsey and
    Thomas (NASA NTRS 20080046869, 2008, eqs. 7-10): on 0.5 <= x <= 1, 0 <= y <= 0.5 with U_ref = 1, rho = 1 and
    nu = 1e-6, eta = sigma y/x, eta_nu = sigma_nu y/x, sigma = 4, sigma_nu = 2.5 sigma:
    u = erf(eta), v = (1 - exp(-eta^2))/(sigma sqrt(pi)), p = 0.5 ln(2x - x^2 + 0.25) ln(4y^3 - 3y^2 + 1.25),
    nt = 1e3 nu sqrt(2) eta_nu exp(0.5 - eta_nu^2). The wall is y = 0 (d = y). The exact drag
    int tau_w dx / (rho U_ref^2 / 2) over 0.5 <= x <= 1 is 16 ln(2) nu / sqrt(pi)."""
    nu = s.Rational(1, 10 ** 6)
    sigma = 4
    eta, eta_nu = sigma * y / x, s.Rational(5, 2) * sigma * y / x
    u = s.erf(eta)
    v = (1 - s.exp(-eta ** 2)) / (sigma * s.sqrt(s.pi))
    p = s.Rational(1, 2) * s.log(2 * x - x ** 2 + s.Rational(1, 4)) * s.log(4 * y ** 3 - 3 * y ** 2 + s.Rational(5, 4))
    nt = 1000 * nu * s.sqrt(2) * eta_nu * s.exp(s.Rational(1, 2) - eta_nu ** 2)
    out = _fields(u, v, p, nt, y, nu)
    out["drag"] = 16 * np.log(2.0) * 1e-6 / np.sqrt(np.pi)
    out["viscosity"] = 1e-6
    return out


#: the finest MS1 mesh: 32 x 64 cells, uniform in x, first spacing 5e-4 normal to the wall y = 0
MS1_FINEST, MS1_FIRST_Y = 32, 5e-4


def ms1_mesh(n):
    """n x 2n cells on [0.5, 1] x [0, 0.5], nested: the y lines are every (32/n)-th line of the finest geometric
    distribution; alternating diagonals; tags bottom (the wall), top, left, right."""
    from galerkin.mesh import Mesh
    ys = _geometric(MS1_FIRST_Y, 0.5, 2 * MS1_FINEST)[::MS1_FINEST // n]
    xs = np.linspace(0.5, 1.0, n + 1)
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    n00 = (i * (ny + 1) + j).ravel()
    n10, n01, n11 = n00 + ny + 1, n00 + 1, n00 + ny + 2
    flip = ((i + j) % 2).ravel().astype(bool)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    node = lambda a, b: a * (ny + 1) + b                                        # noqa: E731
    edges = {"bottom": np.array([[node(a, 0), node(a + 1, 0)] for a in range(nx)]),
             "top": np.array([[node(a, ny), node(a + 1, ny)] for a in range(nx)]),
             "left": np.array([[node(0, b), node(0, b + 1)] for b in range(ny)]),
             "right": np.array([[node(nx, b), node(nx, b + 1)] for b in range(ny)])}
    return Mesh(nodes, np.concatenate([t1, t2]), {k: np.unique(v) for k, v in edges.items()}, edges)


def solve_ms1(n, exact=None, start="zero", velocity_scale=1.0):
    """MS1 on ms1_mesh(n). start "zero": the Stokes velocity and nt = 0 (amendment 1, the start of the judged V4/V5);
    "exact": the exact velocity (times velocity_scale) and nt (amendment 2, the CI regression test)."""
    exact = exact or ms1()
    mesh = ms1_mesh(n)
    sides = ("top", "left", "right")
    result = solve_rans_spalart_allmaras_2d(
        mesh, mass_density=1.0, dynamic_viscosity=exact["viscosity"], wall_tags=("bottom",),
        prescribed_velocity={k: exact["velocity"] for k in sides},
        prescribed_spalart_allmaras_working_variable={k: exact["nt"] for k in sides},
        body_force_density=exact["force"], spalart_allmaras_source=exact["source"], characteristic_velocity=1.0,
        **_ms1_start(exact, start, velocity_scale))
    return result, exact, mesh


def _ms1_start(exact, start, velocity_scale):
    if start == "zero":
        return {"initial_spalart_allmaras_working_variable": 0.0}
    if start == "exact":
        return {"initial_velocity": lambda X, Y: velocity_scale * exact["velocity"](X, Y),
                "initial_spalart_allmaras_working_variable": exact["nt"]}
    raise ValueError(f"unknown MS1 start {start!r}")


def wall_drag(result, tag="bottom"):
    """int tau_w dx / (rho U^2 / 2) over the wall: tau_w is linear along each edge, so the midpoint rule is exact."""
    pts, tau = result.wall_points[tag], result.wall_shear_stress[tag]
    mesh = result.mesh
    e = np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes)
    length = np.linalg.norm(nodes[e[:, 1]] - nodes[e[:, 0]], axis=1)
    return float(np.sum(tau * length) / 0.5)
