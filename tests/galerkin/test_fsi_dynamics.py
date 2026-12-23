# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d, code verification (checks registered 2026-12-22).

- E2: the manufactured motion u = sin(2 pi t) / 20 (X^2 + X Y, Y^2 - X) on the unit square (E = 1, nu = 0.3,
  rho = 1), prescribed on the whole boundary, the body force rho u'' - Div P from the St. Venant–Kirchhoff model typed
  here (sympy); P2, n = 4, which holds u exactly, so the error is the time error: the displacement max error at
  t = 1 falls at order >= 1.8 over dt = 1/20, 1/40, 1/80 (Newmark average acceleration).
- I: input refusals naming the argument.
"""
import numpy as np
import pytest
import sympy as s

from galerkin.fsi import solve_st_venant_kirchhoff_dynamic_2d
from galerkin.mesh import rectangle_mesh

X, Y, T = s.symbols("X Y t", real=True)
SIDES = ("left", "right", "bottom", "top")


def _motion(E=1.0, nu=0.3, rho=1.0):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    g = s.sin(2 * s.pi * T) / 20
    ux, uy = g * (X ** 2 + X * Y), g * (Y ** 2 - X)
    F = s.Matrix([[1 + s.diff(ux, X), s.diff(ux, Y)], [s.diff(uy, X), 1 + s.diff(uy, Y)]])
    Eg = (F.T * F - s.eye(2)) / 2
    P = F * (lam * Eg.trace() * s.eye(2) + 2 * mu * Eg)
    b = [rho * s.diff((ux, uy)[c], T, 2) - (s.diff(P[c, 0], X) + s.diff(P[c, 1], Y)) for c in range(2)]
    vec = lambda e: (lambda x, y, t: np.stack(np.broadcast_arrays(*s.lambdify((X, Y, T), e, "numpy")(x, y, t)),  # noqa: E731
                                              -1).astype(float))
    return vec([ux, uy]), vec([s.diff(ux, T), s.diff(uy, T)]), vec(b)


def _dofs(mesh, edges):
    nodes = np.asarray(mesh.nodes)
    e = np.asarray(edges)
    return np.concatenate([nodes, 0.5 * (nodes[e[:, 0]] + nodes[e[:, 1]])])


def test_e2_manufactured_motion_time_order(record_property):
    U, V, B = _motion()
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    pts = None
    errors = []
    for n in (20, 40, 80):
        if pts is None:
            probe = solve_st_venant_kirchhoff_dynamic_2d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0,
                                                         time=np.array([0.0, 1.0]),
                                                         prescribed_displacement={k: (0.0, 0.0) for k in SIDES})
            pts = _dofs(mesh, probe.edges)
        r = solve_st_venant_kirchhoff_dynamic_2d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0,
                                                 time=np.arange(n + 1) / n, prescribed_displacement={k: U for k in SIDES},
                                                 body_force_density=B, initial_velocity=V(pts[:, 0], pts[:, 1], 0.0))
        errors.append(float(np.max(np.abs(np.asarray(r.displacement)[-1] - U(pts[:, 0], pts[:, 1], 1.0)))))
    order = float(np.log2(errors[1] / errors[2]))
    record_property("errors", errors)
    record_property("order", order)
    assert errors[0] > errors[1] > errors[2], errors
    assert order >= 1.8, (errors, order)


BASE = dict(youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0, time=np.linspace(0.0, 1.0, 3),
            prescribed_displacement={"left": (0.0, 0.0)})


@pytest.mark.parametrize("change, error, words", [
    ({"time": np.array([0.0, 0.1, 0.3])}, ValueError, "uniformly spaced"),
    ({"time": np.array([0.0])}, ValueError, "time must be"),
    ({"mass_density": 0.0}, ValueError, "mass_density must be finite and > 0"),
    ({"mass_density": "1000"}, TypeError, "mass_density"),
    ({"prescribed_displacement": {}}, ValueError, "prescribed_displacement must map"),
    ({"prescribed_displacement": {"nowhere": (0.0, 0.0)}}, ValueError, "'nowhere'"),
    ({"initial_velocity": np.zeros((3, 2))}, ValueError, "initial_velocity must be a finite"),
    ({"body_force_density": "gravity"}, TypeError, "body_force_density"),
    ({"force_per_depth": np.zeros((2, 2))}, ValueError, "force_per_depth must be a finite"),
    ({"force_per_depth": "1 N"}, TypeError, "force_per_depth"),
])

def test_i_refusals(change, error, words):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(error) as err:
        solve_st_venant_kirchhoff_dynamic_2d(mesh, **dict(BASE, **change))
    assert words in str(err.value)


def test_i_nodal_and_body_loads_agree():
    """A uniform body force and the same force as nodal loads give the same motion (to rounding)."""
    mesh = rectangle_mesh(1.0, 0.2, 4, 2)
    base = dict(BASE, time=np.linspace(0.0, 0.2, 5))
    body = solve_st_venant_kirchhoff_dynamic_2d(mesh, **base, body_force_density=(0.0, -0.05))
    probe = solve_st_venant_kirchhoff_dynamic_2d(mesh, **dict(base, time=np.array([0.0, 0.1])))
    nodes = np.asarray(mesh.nodes)
    e = np.asarray(probe.edges)
    from galerkin import _p2_geometry as p2
    from galerkin.core.quadrature import triangle_symmetric_rule
    space = p2.space(mesh)
    _g, area, _b, _w, _p = p2.affine_geometry(mesh)
    bary, weights = triangle_symmetric_rule(6)
    load = np.zeros((len(nodes) + len(e), 2))
    np.add.at(load[:, 1], space.cells, np.einsum("tq,qi->ti", area[:, None] * weights[None, :], p2.basis(bary)) * -0.05)
    nodal = solve_st_venant_kirchhoff_dynamic_2d(mesh, **base, force_per_depth=load)
    assert np.allclose(np.asarray(nodal.displacement), np.asarray(body.displacement), rtol=1e-9, atol=1e-15)

def test_i_ramp_constant_before_the_start_starts_at_rest():
    """A prescribed ramp, zero for t <= 0 and 0.01 t^2 after (zero slope at the start), evaluated by central
    differences that reach before time[0]: the start velocity is the stencil's error across the kink, h / 300 with
    h = dt / 100 (1.7e-6 m/s here, against the ramp's 1e-2 m/s at the end), and the held displacement follows the
    ramp."""
    mesh = rectangle_mesh(1.0, 0.2, 4, 2)
    ramp = lambda X, Y, t: np.stack(np.broadcast_arrays(0.0 * X, 0.0 * X + (0.01 * t * t if t > 0 else 0.0)), -1)  # noqa: E731
    r = solve_st_venant_kirchhoff_dynamic_2d(mesh, **dict(BASE, time=np.linspace(0.0, 0.5, 11),
                                                          prescribed_displacement={"left": ramp}))
    assert np.max(np.abs(np.asarray(r.velocity)[0])) <= 2e-6
    u = np.asarray(r.displacement)
    nodes = np.asarray(mesh.nodes)
    left = np.nonzero(np.isclose(nodes[:, 0], 0.0))[0]
    assert np.allclose(u[-1, left, 1], 0.01 * 0.25, rtol=1e-12)

@pytest.mark.parametrize("spectral_radius", [None, 1.0, 0.0])
def test_a_small_load_moves_the_solid(spectral_radius):
    """A cantilever loaded suddenly by 1e-4 of its weight and by loads down to 1e-20 of that: the same motion per load.

    The load was below the rounding level at which Newton stops, so the solve accepted its start and the solid
    never moved."""
    def motion(scale):
        r = solve_st_venant_kirchhoff_dynamic_2d(
            rectangle_mesh(1.0, 0.1, 10, 2), youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
            time=np.linspace(0, 2e-2, 9), prescribed_displacement={"left": (0.0, 0.0)},
            body_force_density=(0.0, -7850 * 9.81 * 1e-4 * scale),
            **({} if spectral_radius is None else {"spectral_radius": spectral_radius}))
        return np.asarray(r.displacement) / scale, np.asarray(r.strain_energy) / scale ** 2

    (u, energy), largest = motion(1.0), 0.0
    for scale in (1e-3, 1e-8, 1e-20):
        v, w = motion(scale)
        largest = max(largest, np.max(np.abs(v - u)) / np.max(np.abs(u)), np.max(np.abs(w - energy)) / np.max(energy))
    assert np.max(np.abs(u)) > 0 and largest <= 1e-6, largest


def test_a_small_load_moves_the_solid():
    """A cantilever loaded suddenly by 1e-4 of its weight and by loads down to 1e-20 of that: the same motion per load.

    The load was below the rounding level at which Newton stops, so the solve accepted its start and the solid
    never moved."""
    def motion(scale):
        r = solve_st_venant_kirchhoff_dynamic_2d(
            rectangle_mesh(1.0, 0.1, 10, 2), youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
            time=np.linspace(0, 2e-2, 9), prescribed_displacement={"left": (0.0, 0.0)},
            body_force_density=(0.0, -7850 * 9.81 * 1e-4 * scale))
        return np.asarray(r.displacement) / scale, np.asarray(r.strain_energy) / scale ** 2

    (u, energy), largest = motion(1.0), 0.0
    for scale in (1e-3, 1e-8, 1e-20):
        v, w = motion(scale)
        largest = max(largest, np.max(np.abs(v - u)) / np.max(np.abs(u)), np.max(np.abs(w - energy)) / np.max(energy))
    assert np.max(np.abs(u)) > 0 and largest <= 1e-6, largest


def test_i_rest_stays_at_rest():
    """No load and a rest start leave the bar at rest: both energies are zero at every instant."""
    mesh = rectangle_mesh(1.0, 0.2, 4, 2)
    r = solve_st_venant_kirchhoff_dynamic_2d(mesh, **dict(BASE, time=np.linspace(0.0, 0.1, 6)))
    assert np.all(np.asarray(r.kinetic_energy) == 0.0) and np.all(np.asarray(r.strain_energy) == 0.0)


@pytest.mark.parametrize("spectral_radius", [None, 1.0, 0.8])
def test_small_load_moves_the_solid(spectral_radius):
    """A load whose residual at the start guess lies below the rounding floor must still be solved: a steel strip
    100 x 0.1 mm under 0.03 Pa, suddenly applied, reaches twice the static Euler-Bernoulli tip deflection at half the
    first period (an earlier version accepted the start guess and returned exactly zero)."""
    L, t, E, nu, rho, q = 0.1, 1e-4, 2e11, 0.3, 7850.0, 0.03
    mesh = rectangle_mesh(L, t, 20, 1)
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    w_static = q * L ** 4 / (8 * D)
    period = 2 * np.pi / (1.8751 ** 2 * np.sqrt(D / (rho * t * L ** 4)))
    r = solve_st_venant_kirchhoff_dynamic_2d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                             time=np.arange(21) * (period / 2) / 20,
                                             prescribed_displacement={"left": (0.0, 0.0)},
                                             body_force_density=(0.0, -q / t), spectral_radius=spectral_radius)
    tip = r.evaluate([(L, t / 2)])[-1, 0, 1]
    assert abs(tip / (-2 * w_static) - 1) <= 0.02, tip
