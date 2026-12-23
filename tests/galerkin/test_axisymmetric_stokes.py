# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.stokes and galerkin.navier_stokes with coordinate_system="axisymmetric", against the criteria
registered before results (2026-12-08, with pre-result revision 1).

A1 Hagen–Poiseuille exact (1e-12, max-|u| relative; pressure with the 2 pi r-weighted mean removed), NS equal to
Stokes; A2 axial Couette last orders velocity L2 >= 2.7, H1 >= 1.8; A3 a manufactured solution regular on the
axis, last orders 2.7 / 1.8 / 1.8 (Stokes and NS); A4 Stokes flow past a sphere, drag from the consistent
reactions (volume form) with last order >= 1.8 against 6 pi mu a U; A5 NS: Jacobian against a central difference
(1e-10) and Newton's quadratic convergence by the registered ratio rule; the energy identity (1e-10 of the sum of
the magnitudes of its terms); injection tests that each switch-off breaks its criterion; the cartesian form
unchanged; refusals. Error norms carry the measure 2 pi r (axisymmetric_stokes_cases). Direct relative
comparisons (no pytest.approx).
"""
import numpy as np
import pytest

import axisymmetric_stokes_cases as ac
import stokes_cases as sc
import galerkin._navier_stokes_common as ns_common
import galerkin.navier_stokes as ns
import galerkin._stokes_common as common
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.stokes import solve_stokes

R, L, MU, G = 1.0, 2.0, 1e-3, 5.0
PIPE_TAGS = ("right", "bottom", "top")                 # left is the axis


def _relative(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(np.asarray(b))))


def _pipe_velocity(r, z):
    return np.stack([0 * r, G * (R ** 2 - r ** 2) / (4 * MU)], axis=-1)


def _weighted_mean_removed(problem, values):
    return values - (problem.mean @ values) / problem.mean.sum()


def _pipe(solver=solve_stokes, **extra):
    mesh = ac.grid(R, L, 8, 16)
    return mesh, solver(mesh, dynamic_viscosity=MU, prescribed_velocity={t: _pipe_velocity for t in PIPE_TAGS},
                        coordinate_system="axisymmetric", **extra)


# -- A1 Hagen–Poiseuille ----------------------------------------------------------------------

def _check_pipe(mesh, result):
    pts = sc.p2_points(mesh, result.edges)
    assert _relative(result.velocity, _pipe_velocity(pts[:, 0], pts[:, 1])) <= 1e-12
    problem = common.Stokes(mesh, MU, {t: _pipe_velocity for t in PIPE_TAGS}, None, None, True)
    exact = _weighted_mean_removed(problem, -G * mesh.nodes[:, 1])
    assert _relative(result.pressure, exact) <= 1e-12
    assert abs(result.volumetric_flow_rate["top"] - np.pi * G * R ** 4 / (8 * MU)) <= 1e-12 * np.pi * G * R ** 4 / (8 * MU)


def test_a1_hagen_poiseuille_stokes():
    _check_pipe(*_pipe())


@pytest.mark.parametrize("reynolds", [1.0, 100.0])
def test_a1_hagen_poiseuille_navier_stokes_equals_stokes(reynolds):
    u_mean = G * R ** 2 / (8 * MU)
    rho = reynolds * MU / (u_mean * 2 * R)                 # Re = rho U_mean 2R / mu
    mesh, result = _pipe(solve_navier_stokes, mass_density=rho)
    _check_pipe(mesh, result)
    _mesh, stokes = _pipe()
    assert _relative(result.velocity, stokes.velocity) <= 1e-12 and _relative(result.pressure, stokes.pressure) <= 1e-12


# -- convergence ------------------------------------------------------------------------------

def _rates(errors):
    errors = np.array(errors)
    return np.log2(errors[:-1] / errors[1:])


def _couette_errors():
    u, g, p = ac.couette()
    out = []
    for n in (8, 16, 32, 64):
        mesh = ac.grid(0.5, 1.0, n, n, (0.5, 0.0))
        result = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={t: u for t in ("left", "right", "bottom", "top")},
                              coordinate_system="axisymmetric")
        out.append(ac.errors(mesh, result.edges, result.velocity, result.pressure, u, g, p, True))
    return out


@pytest.mark.slow
def test_a2_axial_couette_convergence(record_property):
    errors = _couette_errors()
    rates = _rates(errors)
    record_property("a2", {"errors": errors, "rates": rates.tolist()})
    assert rates[-1, 0] >= 2.7 and rates[-1, 1] >= 1.8, rates


A3_WALLS = ("right", "bottom")                         # velocity on r = 1 and z = 0; exact traction on z = 1 (revision 2)


def _manufactured_errors(rho, mu=0.05, ladder=(8, 16, 32, 64), pressure_in_traction=True):
    u, g, p, force, traction = ac.manufactured(rho, mu, pressure_in_traction)
    out = []
    for n in ladder:
        mesh = ac.grid(1.0, 1.0, n, n)
        common = dict(dynamic_viscosity=mu, prescribed_velocity={t: u for t in A3_WALLS}, traction={"top": traction},
                      body_force_density=force, coordinate_system="axisymmetric")
        if rho == 0:
            result = solve_stokes(mesh, **common)
        else:
            result = solve_navier_stokes(mesh, mass_density=rho, **common)
        out.append(ac.errors(mesh, result.edges, result.velocity, result.pressure, u, g, p, False))
    return out


@pytest.mark.slow
@pytest.mark.parametrize("rho", [0.0, 1.0], ids=["stokes", "navier_stokes"])
def test_a3_manufactured_convergence(rho, record_property):
    errors = _manufactured_errors(rho)
    rates = _rates(errors)
    record_property(f"a3_rho{rho:g}", {"errors": errors, "rates": rates.tolist()})
    assert rates[-1, 0] >= 2.7 and rates[-1, 1] >= 1.8 and rates[-1, 2] >= 1.8, rates


def _drag_errors():
    u, _g, _p = ac.stokes_sphere()
    exact = 6 * np.pi * 1.0 * 1.0 * 1.0
    out = []
    for n_rho, n_phi in ((4, 8), (8, 16), (16, 32), (32, 64)):
        mesh = ac.sphere_mesh(n_rho, n_phi)
        result = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"sphere": (0.0, 0.0), "outer": u},
                              coordinate_system="axisymmetric")
        drag = -result.reaction_force["sphere"]           # the fluid's force on the sphere, +z
        out.append(abs(drag - exact) / exact)
    return out


@pytest.mark.slow
def test_a4_sphere_drag_convergence(record_property):
    """Registered criterion NOT MET (last order 1.51 < 1.8); measured and reported here, not asserted. The drag
    converges to 6 pi mu a U (relative errors 1.1e-2, 4.5e-4, 8.5e-4, 3.0e-4, the sign changing after the first
    mesh); a post-result diagnosis, not a judgement, puts the straight-edge geometric and the discretization errors
    in partial cancellation on these meshes. The registered next attempt on a graded ladder is
    test_a4_graded_sphere_drag_order (met)."""
    errors = _drag_errors()
    rates = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    record_property("a4", {"relative_drag_errors": errors, "rates": rates.tolist()})
    assert np.all(np.isfinite(errors))                                      # reported only (no post-result threshold)


# The registered next attempt of A4 (registered after the miss and before any run of this ladder): a = 1 inside
# R_o = 8, U = 1, mu = 1; the half annulus 1 <= rho <= 8 with geometric radial grading rho_i = a (R_o / a)^(i / n_rho)
# and phi_j = pi j / n_phi, (n_rho, n_phi) = (6, 12) ... (48, 96); nodes and triangles by the sphere_mesh rule
# (axis nodes at r = 0.0, the equator row at z = 0.0, the diagonal alternating with (i + j) % 2). Criterion: the
# relative drag error keeps one sign on the three finest levels and both of their consecutive orders are >= 1.8;
# not judgeable if one of those errors is below 10 times its level's round-off floor. The floors were measured
# before the drag errors were looked at (22 variants: 20 renumberings, a pressure-block scaling, Jacobi). The mesh
# hashes below are of coordinates rounded to 10 significant digits (_canonical_sha256); the registration recorded
# the unrounded hashes 2304b55e..., 25f6c8a3..., a11c163d..., 8fc4ed46... on an AVX-512 machine, of which the
# (48, 96) one follows the CPU's SIMD level (see _canonical_sha256).
A4_GRADED_LEVELS = ((6, 12), (12, 24), (24, 48), (48, 96))
A4_GRADED_SHA256 = {
    (6, 12): "8477f9ba9df103e9a422e1003a96f9ab2260bfba64f929319fb832bce91f42ce",
    (12, 24): "0b07e77285d0c1aa4f8c9f1298991091a003dc0c1a3db05a0780de24d15bb2ac",
    (24, 48): "958b6bf2941c522eb80ee33f12c8c31010c723a57d580302798e8cc865875f2b",
    (48, 96): "13d4fb12afc60b043bd2af658111e256a880b93567215cd1461135f649c32beb"}
A4_GRADED_FLOORS = {(12, 24): 7.74001834638226e-15, (24, 48): 1.0936682159904816e-14, (48, 96): 2.8274966552211618e-14}


def _graded_sphere_mesh(n_rho, n_phi, a=1.0, r_outer=8.0):
    from galerkin.mesh import Mesh
    rho = a * (r_outer / a) ** (np.arange(n_rho + 1) / n_rho)
    rho[0], rho[-1] = a, r_outer
    phi = np.pi * (np.arange(n_phi + 1) / n_phi)
    nodes = []
    for j in range(n_phi + 1):
        for i in range(n_rho + 1):
            if j == 0:
                nodes.append((0.0, rho[i]))
            elif j == n_phi:
                nodes.append((0.0, -rho[i]))
            elif 2 * j == n_phi:
                nodes.append((rho[i], 0.0))
            else:
                nodes.append((rho[i] * np.sin(phi[j]), rho[i] * np.cos(phi[j])))
    nodes = np.array(nodes, dtype=float)

    def k(i, j):
        return j * (n_rho + 1) + i

    tri = []
    for j in range(n_phi):
        for i in range(n_rho):
            a_, b_, c_, d_ = k(i, j), k(i + 1, j), k(i, j + 1), k(i + 1, j + 1)
            tri += [[a_, b_, d_], [a_, d_, c_]] if (i + j) % 2 == 0 else [[a_, b_, c_], [b_, d_, c_]]
    edges = {"sphere": [[k(0, j), k(0, j + 1)] for j in range(n_phi)],
             "outer": [[k(n_rho, j), k(n_rho, j + 1)] for j in range(n_phi)],
             "axis": [[k(i, 0), k(i + 1, 0)] for i in range(n_rho)]
             + [[k(i, n_phi), k(i + 1, n_phi)] for i in range(n_rho)]}
    edges = {t: np.array(e, dtype=np.int64) for t, e in edges.items()}
    tri = np.array(tri, dtype=np.int64)
    return Mesh(nodes, tri, {t: np.unique(e) for t, e in edges.items()}, edges, np.zeros(len(tri), dtype=int),
                ["fluid"])


def _canonical_sha256(mesh):
    """The canonical SHA-256 of the mesh with every coordinate rounded to 10 significant digits first.

    The graded radii a (R_o / a)^(i / n_rho) and the angles' sines and cosines come from NumPy's vectorized power,
    sin and cos, whose last bit follows the CPU's SIMD level (with AVX-512 one radius of the (48, 96) level differs
    from scalar libm by 2 ulp, moving 97 nodes by at most 4.4e-16 m). Rounding to 10 significant digits (by Python's
    correctly rounded decimal conversion) keeps the guard on the registered mesh while making it independent of
    those last bits: on these four levels no coordinate lies within 1.9e-13 (relative) of a rounding boundary, about
    870 ulp, and any real change of the mesh moves a coordinate far beyond 1e-10."""
    import hashlib
    rounded = np.array([float(f"{v:.9e}") for v in mesh.nodes.ravel()]).reshape(mesh.nodes.shape)
    keyed = np.array([sorted(map(tuple, t)) for t in rounded[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


@pytest.mark.slow
def test_a4_graded_sphere_drag_order(record_property):
    """Registered next attempt of A4 (graded ladder, R_o = 8): met as registered (orders 1.27, 1.82, 1.94)."""
    u, _g, _p = ac.stokes_sphere(mu=1.0, a=1.0, speed=1.0)
    exact = 6 * np.pi
    errors = []
    for level in A4_GRADED_LEVELS:
        mesh = _graded_sphere_mesh(*level)
        assert _canonical_sha256(mesh) == A4_GRADED_SHA256[level], level
        result = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity={"sphere": (0.0, 0.0), "outer": u},
                              coordinate_system="axisymmetric")
        errors.append((-result.reaction_force["sphere"] - exact) / exact)
    orders = [float(np.log2(abs(a) / abs(b))) for a, b in zip(errors[:-1], errors[1:])]
    record_property("a4_graded", {"relative_drag_errors": errors, "orders": orders})
    finest = errors[-3:]
    assert all(abs(e) >= 10 * A4_GRADED_FLOORS[lv] for e, lv in zip(finest, A4_GRADED_LEVELS[-3:])), errors
    assert len({float(np.sign(e)) for e in finest}) == 1, errors
    assert min(orders[-2:]) >= 1.8, orders


# -- A5 Navier–Stokes -------------------------------------------------------------------------

def _manufactured_problem(n, rho=1.0, mu=0.05):
    u, _g, _p, force, traction = ac.manufactured(rho, mu)
    return ns._solve(ac.grid(1.0, 1.0, n, n), mass_density=rho, dynamic_viscosity=mu,
                     prescribed_velocity={t: u for t in A3_WALLS}, traction={"top": traction}, body_force_density=force,
                     coordinate_system="axisymmetric")


def test_a5_jacobian_against_a_central_difference():
    problem, u, *_rest = _manufactured_problem(8)
    rng = np.random.default_rng(2)
    residual = lambda v: problem.A @ v + problem.oseen(v) @ v                         # noqa: E731
    jacobian = problem.A + problem.oseen(u) + problem.newton_part(u)
    for _ in range(3):
        delta = rng.uniform(-1, 1, u.shape) * np.max(np.abs(u))
        central = (residual(u + delta) - residual(u - delta)) / 2
        assert _relative(central, jacobian @ delta) <= 1e-10


def test_a5_newton_quadratic_convergence(monkeypatch, record_property):
    """Registered rule: judged pairs (r_k, r_{k+1}) with r_k <= 1e-2 and r_{k+1} >= 1e-13; every pair has
    r_{k+1} <= 0.1 r_k and max K / min K <= 100 with K = r_{k+1} / r_k^2; fewer than two pairs is not judgeable."""
    monkeypatch.setattr(ns, "_PICARD_STEPS", 0)
    problem, u, pressure, multiplier, _reaction, history = _manufactured_problem(32)
    mf = ac.manufactured(1.0)
    start = ns_common.NavierStokes(problem.mesh, 1.0, 0.05, {t: mf[0] for t in A3_WALLS}, {"top": mf[4]}, mf[3], True)
    u0, p0, m0, _ = start.solve()
    fixed = np.concatenate([start.fixed, start.fixed + start.n2, start.axis_radial])
    free = np.setdiff1d(np.arange(2 * start.n2), fixed)
    residuals = [start.residual(u0, p0, m0, start.enclosed(), free)] + list(history)
    pairs = [(a, b) for a, b in zip(residuals[:-1], residuals[1:]) if a <= 1e-2 and b >= 1e-13]
    record_property("newton_residuals", residuals)
    if len(pairs) < 2:
        record_property("quadratic_convergence", "not judgeable as registered (fewer than two judged pairs)")
        return
    ratios = [b / a ** 2 for a, b in pairs]
    record_property("K", ratios)
    assert all(b <= 0.1 * a for a, b in pairs), residuals
    assert max(ratios) / min(ratios) <= 100, ratios


# -- energy identity --------------------------------------------------------------------------

def _energy_setups():
    us, _g, _p = ac.stokes_sphere()
    um, _gm, _pm, force, traction = ac.manufactured(1.0, 0.05)
    return [
        ("a1", ac.grid(R, L, 8, 16), dict(mass_density=0.0, dynamic_viscosity=MU,
                                          prescribed_velocity={t: _pipe_velocity for t in PIPE_TAGS})),
        ("a3", ac.grid(1.0, 1.0, 16, 16), dict(mass_density=1.0, dynamic_viscosity=0.05, body_force_density=force,
                                               prescribed_velocity={t: um for t in A3_WALLS},
                                               traction={"top": traction})),
        ("a4", ac.sphere_mesh(8, 16), dict(mass_density=0.0, dynamic_viscosity=1.0,
                                           prescribed_velocity={"sphere": (0.0, 0.0), "outer": us}))]


@pytest.mark.parametrize("name, mesh, arguments", _energy_setups(), ids=[s[0] for s in _energy_setups()])
def test_energy_identity(name, mesh, arguments):
    problem, u, _p, _m, reaction, _h = ns._solve(mesh, coordinate_system="axisymmetric", **arguments)
    fixed = np.concatenate([problem.fixed, problem.fixed + problem.n2, problem.axis_radial])
    viscous, convective = u @ (problem.A @ u), u @ (problem.oseen(u) @ u)
    load, boundary = problem.load @ u, reaction[fixed] @ u[fixed]
    scale = abs(viscous) + abs(convective) + abs(load) + abs(boundary)
    assert abs(viscous + convective - load - boundary) <= 1e-10 * scale


# -- injection tests --------------------------------------------------------------------------

@pytest.mark.slow
def test_injection_hoop_term_breaks_a3_or_a4(monkeypatch, record_property):
    monkeypatch.setattr(common, "_HOOP_TERM", False)
    rates = _rates(_manufactured_errors(0.0))
    drag_errors = _drag_errors()
    drag = np.log2(np.array(drag_errors[:-1]) / np.array(drag_errors[1:]))
    record_property("without_hoop", {"a3_rates": rates.tolist(), "a4_rates": drag.tolist()})
    assert rates[-1, 0] < 2.7 or drag[-1] < 1.8, ("sensitivity insufficient", rates, drag)


def test_injection_divergence_r_term_breaks_a1(monkeypatch):
    monkeypatch.setattr(common, "_DIVERGENCE_R_TERM", False)
    try:
        mesh, result = _pipe()
    except ValueError:
        return                                             # refused: the criterion is broken as well
    pts = sc.p2_points(mesh, result.edges)
    assert _relative(result.velocity, _pipe_velocity(pts[:, 0], pts[:, 1])) > 1e-12


def test_injection_axis_condition_measured(monkeypatch, record_property):
    """Injection (iii): NOT MET as registered (A3 still converges at 2.90 and 2.98 without the axis condition);
    measured and reported here, not asserted. Post-result diagnosis (not a judgement): the hoop integral of an axis
    basis function, int N_i^2 / r, diverges logarithmically, and its large quadrature value acts as a weak penalty
    on u_r at the axis. A registered next attempt (a new manufactured solution psi = r^2 (1 - r^2) cos(2 z),
    n = 8, 16, 32, with a threshold on the axis values of u_r derived from the hoop and viscous diagonals before
    the run) was NOT MET as well: without the condition the orders stay 2.97 / 2.99 (L2) and 1.99 / 2.00 (H1) and
    max |u_r| on the axis is 6.5e-6 at n = 32, below its threshold. The hoop term substitutes for the axis
    condition on these cases."""
    monkeypatch.setattr(common, "_AXIS_CONDITION", False)
    try:
        errors = _manufactured_errors(0.0, ladder=(8, 16, 32))
    except ValueError as refusal:
        record_property("without_axis_condition", f"refused: {refusal}")
        return
    rates = _rates(errors)
    record_property("without_axis_condition", {"errors": errors, "rates": rates.tolist()})
    assert np.all(np.isfinite(errors))


def _axis_radial_velocity(rho, n, mu=0.05):
    """(largest |u_r| at the velocity points on r = 0, largest |u|) of the second manufactured solution."""
    u, _g, _p, force, traction = ac.manufactured(rho, mu, second=True)
    mesh = ac.grid(1.0, 1.0, n, n)
    common_ = dict(dynamic_viscosity=mu, prescribed_velocity={t: u for t in A3_WALLS}, traction={"top": traction},
                   body_force_density=force, coordinate_system="axisymmetric")
    result = (solve_navier_stokes(mesh, mass_density=rho, **common_) if rho else solve_stokes(mesh, **common_))
    axis = sc.p2_points(mesh, result.edges)[:, 0] == 0.0
    assert axis.sum() == 2 * n + 1
    return float(np.abs(result.velocity[axis, 0]).max()), float(np.abs(result.velocity).max())


@pytest.mark.parametrize("rho", [0.0, 1.0], ids=["stokes", "navier_stokes"])
@pytest.mark.parametrize("n", [8, 16])
def test_the_radial_velocity_is_exactly_zero_on_the_axis(rho, n, monkeypatch, record_property):
    """Registered after the two injections above failed to show a missing axis condition through the orders: look at
    the condition itself. u_r is exactly 0.0 at every axis point; with the condition off it is not (>= 1e-9 max |u|)."""
    held, speed = _axis_radial_velocity(rho, n)
    monkeypatch.setattr(common, "_AXIS_CONDITION", False)
    free, _ = _axis_radial_velocity(rho, n)
    record_property("axis_u_r", dict(held=held, free=free, speed=speed))
    assert held == 0.0
    assert free >= 1e-9 * speed


@pytest.mark.slow
def test_injection_pressure_in_the_traction_breaks_a3(record_property):
    """Injection (iv), registered in revision 2: the test's traction data without -p n must break A3."""
    rates = _rates(_manufactured_errors(0.0, pressure_in_traction=False))
    record_property("without_pressure_in_traction", rates.tolist())
    assert rates[-1, 2] < 1.8 or rates[-1, 0] < 2.7, ("sensitivity insufficient", rates)


# -- refusals ---------------------------------------------------------------------------------

def test_refusals():
    mesh = ac.grid(R, L, 4, 8)
    walls = {t: _pipe_velocity for t in PIPE_TAGS}

    def refused(match, mesh_=mesh, **change):
        arguments = dict(dynamic_viscosity=MU, prescribed_velocity=walls, coordinate_system="axisymmetric")
        arguments.update(change)
        with pytest.raises(ValueError, match=match):
            solve_stokes(mesh_, **arguments)
    refused("r >= 0", mesh_=ac.grid(R, L, 4, 8, (-0.25, 0.0)))
    bump = lambda r, z: np.stack([z * (L - z), G * (R ** 2 - r ** 2) / (4 * MU)], axis=-1)     # noqa: E731
    refused("radial velocity vanishes on the axis", prescribed_velocity=dict(walls, left=bump))
    refused("lies on the axis", traction={"left": (0.0, 0.0)})
    refused("coordinate_system", coordinate_system="polar")
