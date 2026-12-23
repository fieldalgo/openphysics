# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes against the criteria registered before results (2026-12-07).

Taylor–Green vortex on [0, pi]^2 (rho = 1, nu = 0.1, T = 1, exact time-dependent velocity on the whole
boundary, zero-mean pressure):
1. spatial orders with dt tied to h (dt = T / round(8 (n/8)^(3/2)), n = 8 ... 64): last orders velocity L2
   >= 2.8, H1 >= 1.8, pressure L2 >= 1.8 at the final time;
2. time orders on n = 32 by Richardson differences ||u_dt - u_dt/2|| at the final time (dt = T/8 ... T/128):
   last order >= 1.8 for velocity and pressure; the errors against the exact solution are reported only;
3. a steady cavity solution stays within 1e-9 over 10 steps (Newton counts recorded);
4. the Jacobian against a central difference (1e-10) and every step's residual <= 1e-10;
5. refusals.
Comparisons are direct and relative (no pytest.approx).
"""
import os

import numpy as np
import pytest

import navier_stokes_cases as nc
import stokes_cases as sc
import galerkin.transient_navier_stokes as tns
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.transient_navier_stokes import (TransientNavierStokesConvergenceError, _solve,
                                              solve_transient_navier_stokes)

NU, T = 0.1, 1.0
ORDER_GATES = os.environ.get("OPENPHYSICS_NAVIER_STOKES_ORDER_GATES") == "1"
WALLS = nc.WALLS


def taylor_green(t):
    decay_u, decay_p = np.exp(-2 * NU * t), np.exp(-4 * NU * t)

    def u(x, y):
        return np.stack([-np.cos(x) * np.sin(y), np.sin(x) * np.cos(y)], axis=-1) * decay_u

    def grad(x, y):
        return np.stack([np.stack([np.sin(x) * np.sin(y), -np.cos(x) * np.cos(y)], -1),
                         np.stack([np.cos(x) * np.cos(y), -np.sin(x) * np.sin(y)], -1)], -2) * decay_u

    def p(x, y):
        return -0.25 * (np.cos(2 * x) + np.cos(2 * y)) * decay_p
    return u, grad, p


def boundary(x, y, t):
    return taylor_green(t)[0](x, y)


def _run(n, steps):
    mesh = sc.box_mesh(np.pi, np.pi, n, n)
    result = solve_transient_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=NU, time=np.linspace(0.0, T, steps + 1),
        initial_velocity=taylor_green(0.0)[0], prescribed_velocity={t: boundary for t in WALLS})
    assert max(result.newton_residuals) <= 1e-10
    return mesh, result


def _relative(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(np.asarray(b))))


# Registered criterion 1 takes about seven minutes on one core (n = 64 with 181 steps is almost all of it), so it is
# defined only with OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1: the main-only job galerkin-order-gates runs it on
# main pushes and manual dispatch, inside the required tests gate; the pull request parts do not define it.
if ORDER_GATES:
    @pytest.mark.slow
    def test_spatial_orders_with_dt_tied_to_h(record_property):
        errors = []
        for n in (8, 16, 32, 64):
            steps = round(8 * (n / 8) ** 1.5)
            mesh, result = _run(n, steps)
            u, grad, p = taylor_green(T)
            errors.append(nc.errors(mesh, result.edges, result.velocity[-1], result.pressure[-1], u, grad, p, True))
        rates = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
        record_property("spatial", {"steps": [round(8 * (n / 8) ** 1.5) for n in (8, 16, 32, 64)], "errors": errors,
                                    "rates": rates.tolist()})
        assert rates[-1, 0] >= 2.8 and rates[-1, 1] >= 1.8 and rates[-1, 2] >= 1.8, rates


@pytest.mark.slow
def test_time_orders_by_richardson_differences(record_property):
    zero_u = lambda x, y: np.zeros(np.shape(x) + (2,))                                  # noqa: E731
    zero_g = lambda x, y: np.zeros(np.shape(x) + (2, 2))                                # noqa: E731
    zero_p = lambda x, y: np.zeros(np.shape(x))                                         # noqa: E731
    runs = [_run(32, steps) for steps in (8, 16, 32, 64, 128)]
    mesh = runs[0][0]
    finals = [(r.velocity[-1], r.pressure[-1]) for _m, r in runs]
    diffs = [nc.errors(mesh, runs[0][1].edges, a[0] - b[0], a[1] - b[1], zero_u, zero_g, zero_p, True)
             for a, b in zip(finals[:-1], finals[1:])]
    diffs = np.array(diffs)[:, [0, 2]]                                                   # velocity L2, pressure L2
    rates = np.log2(diffs[:-1] / diffs[1:])
    u, grad, p = taylor_green(T)
    exact = [nc.errors(mesh, r.edges, r.velocity[-1], r.pressure[-1], u, grad, p, True) for _m, r in runs]
    record_property("time", {"differences": diffs.tolist(), "rates": rates.tolist(),
                             "errors_against_exact (reported only)": exact})
    assert rates[-1, 0] >= 1.8 and rates[-1, 1] >= 1.8, rates


def _lid(x, y, t=None):
    return np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)


def test_steady_cavity_is_preserved(record_property):
    mesh = sc.box_mesh(1.0, 1.0, 16, 16)
    walls = {"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": _lid}
    steady = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.01,
                                 prescribed_velocity={k: (v if not callable(v) else (lambda x, y: _lid(x, y)))
                                                      for k, v in walls.items()})
    problem, _t, velocities, pressures, finals, counts = _solve(
        mesh, mass_density=1.0, dynamic_viscosity=0.01, time=np.linspace(0.0, 1.0, 11),
        initial_velocity=np.asarray(steady.velocity), prescribed_velocity=walls)
    record_property("newton_counts", counts)
    assert min(counts) >= 1
    final = np.stack([velocities[-1, :problem.n2], velocities[-1, problem.n2:]], axis=-1)
    assert _relative(final, steady.velocity) <= 1e-9 and _relative(pressures[-1], steady.pressure) <= 1e-9


def test_jacobian_against_a_central_difference():
    mesh = sc.box_mesh(np.pi, np.pi, 8, 8)
    problem, _t, velocities, _p, finals, _c = _solve(
        mesh, mass_density=1.0, dynamic_viscosity=NU, time=np.linspace(0.0, 0.5, 4),
        initial_velocity=taylor_green(0.0)[0], prescribed_velocity={t: boundary for t in WALLS})
    assert max(finals) <= 1e-10
    u = velocities[-1]
    coefficient = 1.5 / (0.5 / 3)
    residual = lambda v: coefficient * (problem.M @ v) + problem.A @ v + problem.oseen(v) @ v       # noqa: E731
    jacobian = coefficient * problem.M + problem.A + problem.oseen(u) + problem.newton_part(u)
    rng = np.random.default_rng(1)
    for _ in range(3):
        delta = rng.uniform(-1, 1, u.shape) * np.max(np.abs(u))
        central = (residual(u + delta) - residual(u - delta)) / 2
        assert _relative(central, jacobian @ delta) <= 1e-10


def test_refusals(monkeypatch):
    mesh = sc.box_mesh(np.pi, np.pi, 4, 4)
    base = dict(mass_density=1.0, dynamic_viscosity=NU, time=np.linspace(0.0, 1.0, 3),
                initial_velocity=taylor_green(0.0)[0], prescribed_velocity={t: boundary for t in WALLS})

    def refused(error, match, **change):
        with pytest.raises(error, match=match):
            solve_transient_navier_stokes(mesh, **dict(base, **change))
    refused(ValueError, "uniformly spaced", time=np.array([0.0, 0.1, 0.3]))
    refused(ValueError, "strictly increasing", time=np.array([0.0, 0.0, 0.1]))
    refused(ValueError, "at least two", time=np.array([0.0]))
    refused(ValueError, "initial_velocity", initial_velocity=np.zeros((3, 2)))
    refused(ValueError, "initial_velocity", initial_velocity=np.full((len(mesh.nodes) + 56, 2), np.nan))
    refused(ValueError, ">= 0", mass_density=-1.0)
    refused(TypeError, "SI numbers only", dynamic_viscosity="0.1 Pa s")
    refused(ValueError, "element_order", element_order=1)
    monkeypatch.setattr(tns, "_NEWTON_STEPS", 1)
    monkeypatch.setattr(tns, "_TOLERANCE", 1e-30)
    with pytest.raises(TransientNavierStokesConvergenceError, match="time step 1") as info:
        solve_transient_navier_stokes(mesh, **base)
    assert info.value.time_index == 1 and len(info.value.history) == 1
