# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes3d against the criteria registered before results (2026-12-15).

TB: the time-dependent Beltrami flow of Ethier and Steinman (1994) on [-1, 1]^3, a = pi/4, d = pi/2,
u = U(x) exp(-nu d^2 t), p = -rho |U|^2/2 exp(-2 nu d^2 t), f = 0, rho = 10, mu = 1, T = 1; exact velocity on
x0, x1, y0, y1, z0 (as one tag "walls", the same components and values) and the exact traction on z1.
W1 spatial orders with dt = T / round(4 (n/2)^(3/2)) (n = 2, 4 reported here; the pair 4 -> 8 gates 2.8 / 1.8
/ 1.8 with OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES=1); W3 a steady solution stays within 1e-9 over 10 steps;
W4 rho = 0 is galerkin.stokes3d at every instant (1e-12); W5 the step Jacobian against a central difference
(1e-10) and every step's residual <= 1e-10; W6 weak divergence (1e-12), refusals, read-only results; W7 the
wall force against the exact -int sigma n over the five walls (reported here; the pair 4 -> 8 gates 1.8 with
the switch). The time orders (W2) are in test_transient_navier_stokes3d_time.py; the scikit-fem comparison (W8)
has its own file. Comparisons are direct and relative.
"""
import os
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
import pytest

import test_navier_stokes3d as steady
import test_stokes3d as cases
from galerkin import _stokes3d_common as common
from galerkin import transient_navier_stokes3d as tns3d
from galerkin.mesh3d import Mesh3D
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import solve_stokes_3d
from galerkin.transient_navier_stokes3d import (TransientNavierStokes3DConvergenceError,
                                                solve_transient_navier_stokes_3d)

ORDER_GATES = os.environ.get("OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES") == "1"
RHO, MU, T = 10.0, 1.0, 1.0
LAMBDA = MU/RHO*steady.D_ES**2                                 # nu d^2
WALLS = steady.B_WALLS


def tb_velocity(x, t):
    return steady.beltrami_velocity(x)*np.exp(-LAMBDA*t)


def tb_gradient(x, t):
    return steady.beltrami_gradient(x)*np.exp(-LAMBDA*t)


def tb_pressure(x, t, rho=RHO):
    return -rho*np.sum(steady.beltrami_velocity(x)**2, axis=1)/2*np.exp(-2*LAMBDA*t)


def tb_stress(x, t, rho=RHO):
    g = tb_gradient(x, t)
    return -tb_pressure(x, t, rho)[:, None, None]*np.eye(3) + MU*(g + g.swapaxes(1, 2))


def tb_traction_z1(x, t):
    return tb_stress(x, t)[:, :, 2]


def tb_mesh(n):
    """The Beltrami mesh of the steady tests with its five walls as one tag "walls" (a face takes one tag), and z1."""
    mesh = steady.beltrami_mesh(n)
    faces = {"walls": np.vstack([np.asarray(mesh.tagged_faces[tag]) for tag in WALLS]), "z1": mesh.tagged_faces["z1"]}
    return Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=faces)


def tb_steps(n):
    return round(4*(n/2)**1.5)


@lru_cache(maxsize=None)
def run_tb(n, steps):
    return solve_transient_navier_stokes_3d(
        tb_mesh(n), mass_density=RHO, dynamic_viscosity=MU, time=np.linspace(0.0, T, steps + 1),
        initial_velocity=steady.beltrami_velocity, prescribed_velocity={"walls": tb_velocity},
        traction={"z1": tb_traction_z1})


def tb_errors(result):
    """Relative L2 velocity, H1 velocity and L2 pressure errors at T."""
    final = SimpleNamespace(mesh=result.mesh, velocity=result.velocity[-1], pressure=result.pressure[-1])
    (eu, eg, ep), (nu, ng, np_) = cases.errors(final, lambda x: tb_velocity(x, T), lambda x: tb_gradient(x, T),
                                               lambda x: tb_pressure(x, T))
    return eu/nu, eg/ng, ep/np_


def exact_wall_force():
    """-int sigma n over the five walls at T, by 12 x 12 Gauss-Legendre per face."""
    s, w = np.polynomial.legendre.leggauss(12)
    A, B = np.meshgrid(s, s, indexing="ij")
    W = np.outer(w, w).ravel()
    total = np.zeros(3)
    for axis, side, tag in ((0, -1, "x0"), (0, 1, "x1"), (1, -1, "y0"), (1, 1, "y1"), (2, -1, "z0")):
        others = [k for k in range(3) if k != axis]
        x = np.zeros((len(W), 3))
        x[:, axis] = side
        x[:, others[0]], x[:, others[1]] = A.ravel(), B.ravel()
        normal = np.zeros(3)
        normal[axis] = side
        total -= np.einsum("q,qij,j->i", W, tb_stress(x, T), normal)
    return total


def wall_force_error(result):
    exact = exact_wall_force()
    return float(np.linalg.norm(result.wall_force["walls"][-1] - exact)/np.linalg.norm(exact))


# -- W1, W7: spatial orders and the wall force ----------------------------------------------------------------

def _w1_w7(levels, record_property, label):
    rows = []
    for n in levels:
        result = run_tb(n, tb_steps(n))
        assert max(result.newton_residuals) <= 1e-10
        rows.append((n, tb_steps(n), *tb_errors(result), wall_force_error(result), result.iteration_count))
    errs = np.array([r[2:6] for r in rows])
    rates = cases.orders(errs).tolist() if len(rows) > 1 else []
    record_property(label, {"rows": rows, "orders": rates})
    return np.array(rates)


def test_w1_w7_coarse_pair_reported(record_property):
    # Registered: n = 2 -> 4 is reported only; the gates apply to 4 -> 8 (OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES).
    rates = _w1_w7((2, 4), record_property, "w1_w7_n2_n4")
    assert rates.shape == (1, 4) and np.all(np.isfinite(rates))


if ORDER_GATES:
    @pytest.mark.slow
    def test_w1_w7_orders_on_the_pair_4_to_8(record_property):
        # The registered gates on the pair 4 -> 8: velocity L2 >= 2.8, H1 >= 1.8, pressure L2 >= 1.8 (W1) and the
        # wall-force error >= 1.8 (W7).
        rates = _w1_w7((2, 4, 8), record_property, "w1_w7_n2_n4_n8")
        last = rates[-1]
        assert last[0] >= 2.8 and last[1] >= 1.8 and last[2] >= 1.8, rates
        assert last[3] >= 1.8, rates


# -- W3: a steady solution stays put ---------------------------------------------------------------------------

def test_w3_steady_solution_is_preserved(record_property):
    velocity, gradient, pressure, force, traction_z1 = steady.beltrami(RHO)
    mesh = steady.beltrami_mesh(4)
    walls = {tag: velocity for tag in WALLS}
    start = solve_navier_stokes_3d(mesh, mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=walls,
                                   traction={"z1": traction_z1}, body_force_density=force)
    result = solve_transient_navier_stokes_3d(
        mesh, mass_density=RHO, dynamic_viscosity=MU, time=np.linspace(0.0, 1.0, 11),
        initial_velocity=np.array(start.velocity),
        prescribed_velocity={tag: (lambda x, t: velocity(x)) for tag in WALLS},
        traction={"z1": lambda x, t: traction_z1(x)}, body_force_density=lambda x, t: force(x))
    du = max(steady._max_rel(v, start.velocity) for v in result.velocity[1:])
    dp = max(steady._max_rel(p, start.pressure) for p in result.pressure)
    record_property("w3", {"velocity": du, "pressure": dp, "newton": result.iteration_count})
    assert du <= 1e-9 and dp <= 1e-9, (du, dp)


# -- W4: rho = 0 is Stokes at every instant --------------------------------------------------------------------

def test_w4_zero_density_is_stokes_at_every_instant(record_property):
    mesh = tb_mesh(2)
    time = np.linspace(0.0, 0.5, 6)
    result = solve_transient_navier_stokes_3d(
        mesh, mass_density=0.0, dynamic_viscosity=MU, time=time, initial_velocity=steady.beltrami_velocity,
        prescribed_velocity={"walls": tb_velocity}, traction={"z1": tb_traction_z1})
    worst = 0.0
    for k, t in enumerate(time[1:]):
        stokes = solve_stokes_3d(mesh, dynamic_viscosity=MU,
                                 prescribed_velocity={"walls": lambda x, t=t: tb_velocity(x, t)},
                                 traction={"z1": lambda x, t=t: tb_traction_z1(x, t)})
        worst = max(worst, steady._max_rel(result.velocity[k + 1], stokes.velocity),
                    steady._max_rel(result.pressure[k], stokes.pressure))
    record_property("w4", worst)
    assert worst <= 1e-12, worst


# -- W5: Newton -------------------------------------------------------------------------------------------------

def test_w5_step_jacobian_matches_central_differences(record_property):
    mesh = common.quadratic(tb_mesh(2), "test")
    density = np.full(mesh.linear_mesh.num_tets, RHO)
    problem = tns3d._Transient(mesh, density, MU, {"walls": tb_velocity}, {"z1": tb_traction_z1}, None, 0.0)
    dt = T/4
    problem.at_time(2*dt)
    s, pr, M = problem.setup, problem.system.problem, problem.M
    u0 = tb_velocity(mesh.nodes, 0.0).ravel()
    u1 = tb_velocity(mesh.nodes, dt).ravel()
    coefficient, history = 1.5/dt, M @ (2.0*u1 - 0.5*u0)/dt
    rng = np.random.default_rng(31)
    p = tb_pressure(mesh.linear_mesh.nodes, 2*dt)
    states = [(2.0*u1 - u0, p),
              (rng.standard_normal(len(u0))*np.max(np.abs(u0)), rng.standard_normal(len(p))*np.max(np.abs(p)))]
    worst = 0.0
    for u, pressure in states:
        system = problem.system
        J = coefficient*M + pr.A + system.oseen(u) + system.newton_part(u)
        for _ in range(3):
            du = np.zeros_like(u)
            du[s.free] = rng.standard_normal(len(s.free))
            eps = np.max(np.abs(u))/np.max(np.abs(du))
            plus, _ = problem.momentum(u + eps*du, pressure, coefficient, history)
            minus, _ = problem.momentum(u - eps*du, pressure, coefficient, history)
            diff = ((plus - minus)/(2*eps) - J @ du)[s.free]
            bound = np.max((abs(J) @ np.abs(du))[s.free]) + max(np.max(np.abs(plus)), np.max(np.abs(minus)))/eps
            worst = max(worst, float(np.max(np.abs(diff))/bound))
    record_property("w5a", worst)
    assert worst <= 1e-10, worst


def test_w5_every_step_converges_and_takes_a_solve():
    result = run_tb(2, tb_steps(2))
    assert len(result.newton_residuals) == len(result.time) - 1
    assert max(result.newton_residuals) <= 1e-10
    assert result.iteration_count >= len(result.newton_residuals)


# -- W6: structure ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("n", [2, 4])
def test_w6_weak_divergence_every_step(n, record_property):
    result = run_tb(n, tb_steps(n))
    problem = common.Problem(result.mesh, np.full(result.mesh.linear_mesh.num_tets, MU))
    worst = 0.0
    for v in result.velocity[1:]:
        u = v.ravel()
        worst = max(worst, float(np.max(np.abs(problem.B @ u))/np.max(abs(problem.B) @ np.abs(u))))
    record_property(f"w6_div_n{n}", worst)
    assert worst <= 1e-12, worst


def test_w6_result_surface_is_read_only():
    result = run_tb(2, tb_steps(2))
    assert result.velocity.shape == (len(result.time), result.mesh.num_nodes, 3)
    assert result.pressure.shape == (len(result.time) - 1, result.mesh.linear_mesh.num_nodes)
    assert result.wall_force["walls"].shape == (len(result.time) - 1, 3) and set(result.wall_force) == {"walls"}
    for array in (result.time, result.velocity, result.pressure, result.wall_force["walls"]):
        with pytest.raises(ValueError):
            array[...] = 0.0
    with pytest.raises(TypeError):
        result.wall_force["walls"] = None


def _kwargs(**changes):
    base = dict(mass_density=RHO, dynamic_viscosity=MU, time=np.linspace(0.0, 0.5, 3),
                initial_velocity=steady.beltrami_velocity, prescribed_velocity={"walls": tb_velocity},
                traction={"z1": tb_traction_z1})
    base.update(changes)
    return base


@pytest.mark.parametrize("changes,match", [
    (dict(time=np.array([0.0, 0.1, 0.3])), "uniformly spaced"),
    (dict(time=np.array([0.0, 0.2, 0.1])), "strictly increasing"),
    (dict(time=np.array([0.0])), "at least two"),
    (dict(time="0 1"), "text"),
    (dict(initial_velocity=np.zeros((3, 3))), "initial_velocity"),
    (dict(initial_velocity=lambda x: np.full((len(x), 3), np.nan)), "finite"),
    (dict(mass_density=-1.0), "mass_density"),
    (dict(mass_density="10"), "text"),
    (dict(element_order=1), "element_order"),
])
def test_w6_refusals(changes, match):
    with pytest.raises((ValueError, TypeError), match=match):
        solve_transient_navier_stokes_3d(tb_mesh(2), **_kwargs(**changes))


def test_w6_size_limit(monkeypatch):
    monkeypatch.setattr(tns3d, "MAX_UNKNOWNS", 10)
    with pytest.raises(ValueError, match="direct-solve limit"):
        solve_transient_navier_stokes_3d(tb_mesh(2), **_kwargs())


def test_w6_newton_failure_names_the_step(monkeypatch):
    monkeypatch.setattr(tns3d, "_NEWTON_STEPS", 1)
    monkeypatch.setattr(tns3d, "_TOLERANCE", 1e-300)
    with pytest.raises(TransientNavierStokes3DConvergenceError) as info:
        solve_transient_navier_stokes_3d(tb_mesh(2), **_kwargs())
    assert info.value.time_index == 1 and len(info.value.history) == 1


def test_w6_a_quadratic_mesh_is_taken_as_is():
    quad = QuadraticMesh3D(tb_mesh(2))
    result = solve_transient_navier_stokes_3d(quad, **_kwargs())
    assert result.mesh is quad
