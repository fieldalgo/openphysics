# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes on a moving mesh (mesh_displacement), code verification (checks registered
2026-12-22).

The mesh moves by d(X, Y, t) = amplitude * g(t) * (b(X, Y), sin(2 pi X) sin(pi Y)), b = sin(pi X) sin(pi Y) (1 + X/2)
on the unit square (scaled to other boxes), zero on the boundary; its gradient has rank 2, so element areas change
nonlinearly.

- A1 geometric conservation law: r_K = (3|K|^{n+1} - 4|K|^n + |K|^{n-1}) / (2 dt) - int_{K^{n+1}} div w, with the
  solver's mesh velocity w. (a) g = t: |r_K| <= 1e-12 max|K| / (1 s) on every BDF2 step (the backward-Euler first step
  is recorded); (b) g = sin(2 pi t), dt = 1/20, 1/40, 1/80: max |r_K| over the BDF2 steps falls at order >= 1.8.
- A2 uniform flow (1, 0.5) prescribed everywhere on a moving 2 x 1 channel mesh: the velocity stays uniform and the
  pressure constant to 1e-10 (this does not see the mesh velocity: (u - w) . grad u = 0 for a uniform u).
- A3 a manufactured flow exact in space (u quadratic, divergence free; p linear) on a moving mesh, body force from the
  Eulerian equations: the velocity error at t = 1 falls at order >= 1.8 in dt (BDF2); the spatial error is zero.
- N2: two runs of A2 are bit-identical. I: refusals of mesh_displacement.
"""
import hashlib

import numpy as np
import pytest
import sympy as s

import stokes_cases as sc
from galerkin.transient_navier_stokes import solve_transient_navier_stokes

SIDES = ("left", "right", "bottom", "top")


def _field(X, Y, L=1.0, H=1.0):
    b = np.sin(np.pi * X / L) * np.sin(np.pi * Y / H) * (1 + 0.5 * X / L)
    return np.stack([b, np.sin(2 * np.pi * X / L) * np.sin(np.pi * Y / H)], axis=-1)


def _zero(X, Y):
    return np.zeros(np.shape(X) + (2,))


def _areas(x, tri):
    p0, p1, p2 = x[:, tri[:, 0]], x[:, tri[:, 1]], x[:, tri[:, 2]]
    return 0.5 * ((p1[..., 0] - p0[..., 0]) * (p2[..., 1] - p0[..., 1])
                  - (p2[..., 0] - p0[..., 0]) * (p1[..., 1] - p0[..., 1]))


def _div(x, w, tri):
    P, W = x[:, tri], w[:, tri]                                             # (S+1, T, 3, 2)
    J = np.stack([P[:, :, 1] - P[:, :, 0], P[:, :, 2] - P[:, :, 0]], axis=-1)
    dW = np.stack([W[:, :, 1] - W[:, :, 0], W[:, :, 2] - W[:, :, 0]], axis=-1)
    G = dW @ np.linalg.inv(J)
    return G[..., 0, 0] + G[..., 1, 1]


def _gcl(n, g):
    mesh = sc.box_mesh(1.0, 1.0, 8, 8)
    dt = 1.0 / n
    r = solve_transient_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0, time=np.arange(n + 1) * dt,
                                      initial_velocity=_zero, prescribed_velocity={k: (0.0, 0.0) for k in SIDES},
                                      mesh_displacement=lambda X, Y, t: 0.08 * g(t) * _field(X, Y))
    tri = np.asarray(mesh.triangles)
    x, w = np.asarray(r.node_coordinates), np.asarray(r.mesh_velocity)
    A, D = _areas(x, tri), _div(x, w, tri)
    first = (A[1] - A[0]) / dt - A[1] * D[1]
    bdf2 = (3 * A[2:] - 4 * A[1:-1] + A[:-2]) / (2 * dt) - A[2:] * D[2:]
    return float(np.max(np.abs(first))), float(np.max(np.abs(bdf2))), float(np.max(A))


def test_a1a_linear_motion_conserves_areas_exactly(record_property):
    first, bdf2, area = _gcl(20, lambda t: t)
    record_property("first_step", first)
    record_property("bdf2", bdf2)
    assert bdf2 <= 1e-12 * area, (bdf2, area)


def test_a1b_sine_motion_area_residual_order(record_property):
    res = [_gcl(n, lambda t: np.sin(2 * np.pi * t))[1] for n in (20, 40, 80)]
    order = float(np.log2(res[1] / res[2]))
    record_property("residuals", res)
    record_property("order", order)
    assert order >= 1.8, (res, order)


def _uniform():
    mesh = sc.box_mesh(2.0, 1.0, 8, 4)
    return solve_transient_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=0.01, time=np.arange(21) * 0.05,
        initial_velocity=lambda X, Y: np.broadcast_to([1.0, 0.5], np.shape(X) + (2,)),
        prescribed_velocity={k: (1.0, 0.5) for k in SIDES},
        mesh_displacement=lambda X, Y, t: 0.05 * np.sin(2 * np.pi * t) * _field(X, Y, 2.0, 1.0))


def test_a2_uniform_flow_stays_uniform(record_property):
    r = _uniform()
    v, p = np.asarray(r.velocity), np.asarray(r.pressure)
    dv, dp = float(np.max(np.abs(v - np.array([1.0, 0.5])))), float(np.max(p.max(axis=1) - p.min(axis=1)))
    record_property("velocity", dv)
    record_property("pressure_range", dp)
    assert dv <= 1e-10 and dp <= 1e-10, (dv, dp)


def _manufactured():
    x, y, t = s.symbols("x y t", real=True)
    a, b, c = s.cos(2 * s.pi * t), s.sin(2 * s.pi * t), s.cos(s.pi * t)
    u = s.Matrix([a * (y ** 2 + x), b * x ** 2 - a * y])                     # divergence free
    p = c * (x - y)
    rho, mu = 1.0, 0.1
    conv = s.Matrix([u[0] * s.diff(u[i], x) + u[1] * s.diff(u[i], y) for i in range(2)])
    lap = s.Matrix([s.diff(u[i], x, 2) + s.diff(u[i], y, 2) for i in range(2)])
    f = rho * (u.diff(t) + conv) - mu * lap + s.Matrix([s.diff(p, x), s.diff(p, y)])
    vec = lambda g: (lambda X, Y, T: np.stack(np.broadcast_arrays(*g(X, Y, T)), -1).astype(float))   # noqa: E731
    return rho, mu, vec(s.lambdify((x, y, t), list(u), "numpy")), vec(s.lambdify((x, y, t), list(f), "numpy"))


def a3_errors(steps=(10, 20, 40), displacement=None):
    rho, mu, U, F = _manufactured()
    mesh = sc.box_mesh(1.0, 1.0, 4, 4)
    d = displacement or (lambda X, Y, t: 0.08 * np.sin(2 * np.pi * t) * _field(X, Y))
    errors = []
    for n in steps:
        r = solve_transient_navier_stokes(mesh, mass_density=rho, dynamic_viscosity=mu, time=np.arange(n + 1) / n,
                                          initial_velocity=lambda X, Y: U(X, Y, 0.0),
                                          prescribed_velocity={k: U for k in SIDES}, body_force_density=F,
                                          mesh_displacement=d)
        xk, e = np.asarray(r.node_coordinates)[-1], np.asarray(r.edges)
        pts = np.concatenate([xk, 0.5 * (xk[e[:, 0]] + xk[e[:, 1]])])
        errors.append(float(np.max(np.abs(np.asarray(r.velocity)[-1] - U(pts[:, 0], pts[:, 1], 1.0)))))
    return errors


def test_a3_manufactured_flow_time_order(record_property):
    errors = a3_errors()
    order = float(np.log2(errors[1] / errors[2]))
    record_property("errors", errors)
    record_property("order", order)
    assert errors[0] > errors[1] > errors[2], errors
    assert order >= 1.8, (errors, order)


def test_n2_moving_mesh_runs_are_bit_identical():
    digest = lambda r: hashlib.sha256(np.asarray(r.velocity).tobytes() + np.asarray(r.pressure).tobytes()).hexdigest()  # noqa: E731
    assert digest(_uniform()) == digest(_uniform())


@pytest.mark.parametrize("displacement, words", [
    (np.zeros((3, 5, 2)), "mesh_displacement must be an (3, 25, 2) array"),
    (lambda X, Y, t: np.full(np.shape(X) + (2,), np.nan), "mesh_displacement must be finite"),
    (lambda X, Y, t: 2.0 * t * _field(X, Y), "inverts or collapses triangle"),
])
def test_i_mesh_displacement_refusals(displacement, words):
    mesh = sc.box_mesh(1.0, 1.0, 4, 4)
    with pytest.raises(ValueError) as err:
        solve_transient_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0, time=np.arange(3) * 0.5,
                                      initial_velocity=_zero, prescribed_velocity={k: (0.0, 0.0) for k in SIDES},
                                      mesh_displacement=displacement)
    assert words in str(err.value)


def test_i_mesh_displacement_text_is_refused():
    mesh = sc.box_mesh(1.0, 1.0, 4, 4)
    with pytest.raises(TypeError):
        solve_transient_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0, time=np.arange(3) * 0.5,
                                      initial_velocity=_zero, prescribed_velocity={k: (0.0, 0.0) for k in SIDES},
                                      mesh_displacement="0.1")
