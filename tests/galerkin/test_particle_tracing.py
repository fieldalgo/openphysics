# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.particle_tracing against closed forms and independent ODE solves.

The checks are the registered P2 to P12 and P14 to P16; P1 is in test_mesh_walk.py and P13 (VTK, PlasmaPy) in
test_reference_particle_tracing.py. Thresholds were fixed before the code was written."""
import warnings

import numpy as np
import pytest
from scipy.constants import speed_of_light
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from galerkin.coupling.transfer3d import interpolate_points
from galerkin.electrostatics3d import solve_electrostatics_3d
from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets
from galerkin import particle_tracing as P
from galerkin._mesh_walk import MeshWalk
from galerkin.particle_tracing import ParticleField, trace_charged_particles_3d, trace_drag_particles_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D


def cube(n=3, half=1.0, jitter=0.2, seed=1):
    """[-half, half]^3 with its interior nodes moved."""
    box = box_mesh(2 * half, 2 * half, 2 * half, n, n, n)
    nodes = box.nodes - half
    inner = np.all(np.abs(nodes) < half * (1 - 1e-9), axis=1)
    nodes[inner] += np.random.default_rng(seed).uniform(-1, 1, (inner.sum(), 3)) * jitter * 2 * half / n
    mesh = Mesh3D(nodes, box.tets.copy(), box.boundary, regions=box.regions, region_names=box.region_names)
    mesh.tagged_faces = tag_faces_by_node_sets(mesh, box.boundary)
    return mesh


def orders(errors, ratio=2.0):
    errors = np.asarray(errors)
    return np.log(errors[:-1] / errors[1:]) / np.log(ratio)


def charge(mesh, x, v, time, steps, **fields):
    """Unit charge and mass."""
    return trace_charged_particles_3d(mesh, position=np.atleast_2d(x), initial_velocity=v, particle_charge=1.0,
                                      particle_mass=1.0, time=time, steps_per_interval=steps, **fields)


def sphere(mesh, x, v, time, steps, tau, velocity, *, settling=None, **more):
    """Unit fluid; a particle 1000 times denser, sized for the relaxation time tau; gravity along -z for the
    given Stokes settling speed."""
    d = np.sqrt(18.0 * tau / 1000.0)
    g = None if settling is None else (0.0, 0.0, -settling / tau / (1 - 1e-3))
    options = dict(drag_law="stokes", mass_density=1.0, particle_density=1000.0) | more
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="the particle Reynolds number")
        return trace_drag_particles_3d(mesh, position=np.atleast_2d(x), initial_velocity=v, particle_diameter=d,
                                       advection_velocity=velocity, dynamic_viscosity=1.0, time=time,
                                       gravitational_acceleration=g, steps_per_interval=steps, **options)


# ---- P2: field evaluation ------------------------------------------------------------------------------------

def test_fields_are_evaluated_as_their_elements_define_them():
    mesh = cube()
    quadratic = QuadraticMesh3D(mesh)
    walk = MeshWalk(mesh)
    rng = np.random.default_rng(2)
    x = rng.uniform(-1, 1, (5000, 3))
    tet, zero = walk.locate(x), np.zeros(len(x))
    a, b = rng.normal(size=(3, 3)), rng.normal(size=(3, 3, 3))

    def linear(p):
        return 0.3 + p @ a

    def square(p):
        return linear(p) + np.einsum("pi,ijk,pj->pk", p, b, p)

    def value(field, t=zero):
        return P._Field(field, "f", walk, None, (0.0, 1.0)).at(walk, tet, x, t)
    for nodal, exact in ((linear(mesh.nodes), linear(x)), (square(quadratic.nodes), square(x))):
        assert np.abs(value(nodal) - exact).max() <= 1e-12 * np.abs(exact).max()
    wild = rng.normal(size=(mesh.num_nodes, 3))
    ours, theirs = value(wild), interpolate_points(mesh, wild, x).values
    assert np.abs(ours - theirs).max() <= 1e-12 * np.abs(theirs).max()
    cellwise = rng.normal(size=(mesh.num_tets, 3))
    np.testing.assert_array_equal(value(cellwise), cellwise[tet])
    np.testing.assert_array_equal(value((1.0, 2.0, 3.0)), np.tile([1.0, 2.0, 3.0], (len(x), 1)))
    # linear in time between samples
    t = rng.uniform(0, 1, len(x))
    sampled = ParticleField(np.stack([linear(mesh.nodes) * s for s in (1.0, 3.0, -1.0)]), "vertex",
                            time=[0.0, 0.25, 1.0])
    scale = np.interp(t, [0.0, 0.25, 1.0], [1.0, 3.0, -1.0])[:, None]
    assert np.abs(value(sampled, t) - scale * linear(x)).max() <= 1e-12 * np.abs(linear(x)).max() * 3


# ---- P3, P4: uniform fields -----------------------------------------------------------------------------------

def test_cyclotron_motion_over_a_thousand_turns():
    mesh, turns, steps = cube(2), 1000, 20
    dt = 2 * np.pi / steps
    r = charge(mesh, [0, 0.5, 0.0], [0.5, 0, 0], np.linspace(0, 2 * np.pi * turns, turns + 1), steps,
               magnetic_flux_density=(0, 0, 1.0))
    radius = np.linalg.norm(r.position[:, 0, :2], axis=1)
    speed2 = (r.velocity[:, 0] ** 2).sum(1)
    assert np.abs(radius / 0.5 - 1).max() <= 1e-11
    assert np.abs(speed2 / 0.25 - 1).max() <= 1e-11
    angle = 2 * np.arctan(dt / 2) * steps * np.arange(turns + 1)
    phase = np.linalg.norm(r.velocity[:, 0, :2] / 0.5 - np.column_stack([np.cos(angle), -np.sin(angle)]), axis=1)
    assert phase.max() <= 1e-10
    assert r.status[0] == "completed"
    assert r.step_resolution[0] == pytest.approx(dt, rel=1e-14)
    assert r.step_velocity_change[0] == 0
    pushed = charge(mesh, [0, 0.5, 0], [0.5, 0, 0], [0, 0.4], 8, electric_field=(0, 0.3, 0.4))
    assert pushed.step_velocity_change[0] == pytest.approx(0.5 * 0.05, rel=1e-14)               # |E| dt with q/m = 1
    errors = [np.linalg.norm(charge(mesh, [0, 0.5, 0], [0.5, 0, 0], [0, 5.0], n, magnetic_flux_density=(0, 0, 1.0))
                             .position[-1, 0] - 0.5 * np.array([np.sin(5.0), np.cos(5.0), 0])) for n in (50, 100, 200)]
    assert orders(errors).min() >= 1.9


def test_e_cross_b_drift():
    e, b = np.array([0.03, 0.02, 0.0]), np.array([0, 0, 2.0])
    drift = np.cross(e, b) / (b @ b)
    r = charge(cube(), [0, 0, 0], drift, [0, 50.0], 137, electric_field=e, magnetic_flux_density=b)
    assert np.linalg.norm(r.velocity[-1, 0] - drift) <= 1e-12 * np.linalg.norm(drift)
    assert np.linalg.norm(r.position[-1, 0] / 50.0 - drift) <= 1e-12 * np.linalg.norm(drift)


# ---- P5, P6: fields that vary -----------------------------------------------------------------------------------

def test_penning_trap_on_the_mesh():
    """phi = w^2/2 (z^2 - (x^2 + y^2)/2) and a uniform B: E is linear, so P1 holds it exactly."""
    mesh, w2 = cube(), 0.1
    field = w2 * mesh.nodes * np.array([0.5, 0.5, -1.0])
    x0, v0 = np.array([0.3, 0.0, 0.2]), np.array([0.0, 0.2, 0.1])
    plus, minus = (0.5 * (1 + s * np.sqrt(1 - 2 * w2)) for s in (1, -1))

    def exact(t):
        # u = x + i y obeys u'' = -i u' + w2 u / 2, so u = A exp(-i plus t) + B exp(-i minus t)
        u, du = x0[0] + 1j * x0[1], v0[0] + 1j * v0[1]
        a = (1j * du - minus * u) / (plus - minus)
        path = a * np.exp(-1j * plus * t) + (u - a) * np.exp(-1j * minus * t)
        wz = np.sqrt(w2)
        return np.array([path.real, path.imag, x0[2] * np.cos(wz * t) + v0[2] / wz * np.sin(wz * t)])
    errors = [np.linalg.norm(charge(mesh, x0, v0, [0, 50.0], n, electric_field=field,
                                    magnetic_flux_density=(0, 0, 1.0)).position[-1, 0] - exact(50.0))
              for n in (250, 500, 1000, 2000)]
    assert orders(errors).min() >= 1.9
    r = charge(mesh, x0, v0, np.linspace(0, 2000.0, 4001), 2, electric_field=field, magnetic_flux_density=(0, 0, 1.0))
    p, v = r.position[:, 0], r.velocity[:, 0]
    energy = 0.5 * (v ** 2).sum(1) + 0.5 * w2 * (p[:, 2] ** 2 - 0.5 * (p[:, 0] ** 2 + p[:, 1] ** 2))
    deviation = np.abs(energy - energy[0])
    assert deviation[-400:].max() <= 1.1 * deviation[:401].max()


def gradient_b(p, t):
    return np.column_stack([np.zeros((len(p), 2)), 1 + 0.4 * p[:, 0]])


def gradient_b_errors():
    x0, v0 = np.array([-0.4, 0.3, 0]), np.array([0, 0.2, 0.01])
    ref = solve_ivp(lambda t, y: np.r_[y[3:], np.cross(y[3:], gradient_b(y[None, :3], 0)[0])], (0, 40.0),
                    np.r_[x0, v0], method="DOP853", rtol=1e-13, atol=1e-14).y[:3, -1]
    runs = [charge(cube(), x0, v0, [0, 40.0], n, magnetic_flux_density=gradient_b) for n in (400, 800, 1600)]
    assert all(r.status[0] == "completed" for r in runs)
    return [np.linalg.norm(r.position[-1, 0] - ref) for r in runs], runs, np.linalg.norm(v0)


def test_gradient_b_drift():
    errors, runs, speed = gradient_b_errors()
    assert orders(errors).min() >= 1.9
    for r in runs:
        assert abs(np.linalg.norm(r.velocity[-1, 0]) / speed - 1) <= 1e-11


# ---- P7, P8, P9: drag ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ratio", [0.05, 1.0, 40.0], ids=["fine", "tau", "stiff"])
def test_stokes_relaxation_is_exact_in_a_uniform_flow(ratio):
    tau, u, v0 = 0.05, np.array([0.3, -0.1, 0.0]), np.array([-0.2, 0.1, 0.1])
    settle = np.array([0, 0, -0.2])
    t = np.linspace(0, 2.0, 11)
    steps = max(1, round(0.2 / (ratio * tau)))
    if ratio == 40.0:
        t = np.array([0, 2.0])
        steps = 1
    r = sphere(cube(), [-0.5, 0, 0.5], v0, t, steps, tau, u, settling=0.2)
    end, decay = u + settle, np.exp(-t / tau)[:, None]
    v = end + decay * (v0 - end)
    x = np.array([-0.5, 0, 0.5]) + end * t[:, None] + tau * (1 - decay) * (v0 - end)
    assert np.abs(r.velocity[:, 0] - v).max() <= 1e-11 * np.linalg.norm(end)
    assert np.abs(r.position[:, 0] - x).max() <= 1e-11
    assert np.linalg.norm(r.velocity[-1, 0] - end) <= 1e-11 * np.linalg.norm(end)       # the terminal velocity


SN = dict(particle_diameter=1e-3, particle_density=2500.0, dynamic_viscosity=1e-3, mass_density=1000.0,
          gravitational_acceleration=(0, 0, -9.81), advection_velocity=(0.0, 0.0, 0.0), drag_law="schiller_naumann")


def schiller_naumann_terminal():
    """The settling speed from the force balance, written with C_D and solved by bisection."""
    d, rp, mu, rf, g = 1e-3, 2500.0, 1e-3, 1000.0, 9.81

    def balance(w):
        re = rf * w * d / mu
        drag = 24 / re * (1 + 0.15 * re ** 0.687) * 0.5 * rf * w * w * np.pi * d * d / 4
        return drag - (rp - rf) * g * np.pi * d ** 3 / 6
    return brentq(balance, 1e-6, 10.0, xtol=1e-16, rtol=1e-15)


@pytest.mark.filterwarnings("ignore:particle_density is only")
def test_schiller_naumann_settling():
    mesh, w = cube(), schiller_naumann_terminal()
    r = trace_drag_particles_3d(mesh, position=[[0, 0, 0.9]], initial_velocity=(0, 0, 0), time=[0, 5.0],
                                steps_per_interval=500, **SN)
    assert abs(-r.velocity[-1, 0, 2] / w - 1) <= 1e-10
    assert r.maximum_reynolds_number[0] == pytest.approx(w * 1000.0, rel=1e-9)
    # resolved steps, a sideways flow that varies in space, against an independent ODE solve
    k0 = 18e-3 / (2500.0 * 1e-6)

    def flow(p, t):
        return np.column_stack([0.1 * np.sin(20 * p[:, 2]), np.zeros(len(p)), 0.02 * np.cos(9 * p[:, 0])])

    def rhs(t, y):
        slip = flow(y[None, :3], 0)[0] - y[3:]
        re = np.linalg.norm(slip) * 1000.0
        return np.r_[y[3:], k0 * (1 + 0.15 * re ** 0.687) * slip + [0, 0, -9.81 * (1 - 0.4)]]
    ref = solve_ivp(rhs, (0, 1.0), [0, 0, 0.5, 0, 0, 0], method="DOP853", rtol=1e-12, atol=1e-14).y[:3, -1]
    errors = []
    for n in (200, 400, 800):
        r = trace_drag_particles_3d(mesh, position=[[0, 0, 0.5]], initial_velocity=(0, 0, 0), time=[0, 1.0],
                                    steps_per_interval=n, **(SN | {"advection_velocity": flow}))
        assert r.step_resolution[0] >= 4.0                                                # dt <= tau / 4
        errors.append(np.linalg.norm(r.position[-1, 0] - ref))
    assert orders(errors).min() >= 1.8


def poiseuille(nodes):
    return np.column_stack([1.0 - nodes[:, 2] ** 2, np.zeros((len(nodes), 2))])


def poiseuille_errors(steps_per_tau):
    """Settling at 0.5 through u = 1 - z^2 held by P2; tau from the coarsest step."""
    quadratic, T = QuadraticMesh3D(cube()), 1.5
    out = []
    counts = (10, 20, 40, 80) if steps_per_tau < 1 else (40, 80, 160, 320)
    tau = steps_per_tau * T / counts[0]
    s = 0.5
    ref = solve_ivp(lambda t, y: [y[1], (1 - (0.6 - s * t) ** 2 - y[1]) / tau], (0, T), [-0.9, 0.0], method="Radau",
                    rtol=1e-12, atol=1e-14).y[0, -1]
    for n in counts:
        r = sphere(quadratic, [-0.9, 0, 0.6], (0, 0, -s), [0, T], n, tau, poiseuille(quadratic.nodes), settling=s)
        out.append(abs(r.position[-1, 0, 0] - ref))
        assert r.position[-1, 0, 2] == pytest.approx(0.6 - s * T, abs=1e-11)
    return out


@pytest.mark.parametrize("steps_per_tau", [10.0, 1e-3], ids=["resolved", "stiff"])
def test_settling_through_poiseuille_flow(steps_per_tau):
    assert orders(poiseuille_errors(steps_per_tau)).min() >= 1.8


# ---- P10: fields from galerkin's solvers ----------------------------------------------------------------------------

def test_time_of_flight_between_solved_plates():
    """An electron between plates 1 cm and 100 V apart, from rest."""
    gap, volts, q, m = 0.01, 100.0, -1.602176634e-19, 9.1093837e-31
    mesh = box_mesh(gap, gap, gap, 4, 3, 3)
    field = solve_electrostatics_3d(mesh, relative_permittivity=1.0,
                                    conductors={"anode": (mesh.boundary["x1"], volts)}, ground=mesh.boundary["x0"])
    flight, speed = gap * np.sqrt(2 * m / (-q * volts)), np.sqrt(-2 * q * volts / m)
    start = 1e-9 * gap                                               # from rest there: v^2 = 2 a (gap - start)
    r = trace_charged_particles_3d(mesh, position=[[start, 0.4 * gap, 0.6 * gap]], initial_velocity=(0, 0, 0),
                                   particle_charge=q, particle_mass=m, time=[0, 1.5 * flight],
                                   steps_per_interval=2000, electric_field=field.electric_field,
                                   wall_actions={"x1": "stop"})
    assert (r.status[0], r.wall_tag[0]) == ("stopped", "x1")
    assert r.end_time[0] == pytest.approx(flight * np.sqrt(1 - 1e-9), rel=1e-6)
    assert np.linalg.norm(r.velocity[-1, 0]) == pytest.approx(speed * np.sqrt(1 - 1e-9), rel=1e-6)


def test_settling_through_a_solved_channel_flow():
    """solve_navier_stokes_3d's plane Poiseuille flow against the same path in the exact P2 field."""
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    mesh = box_mesh(1.0, 0.5, 1.0, 3, 2, 3)

    def profile(p):
        return np.column_stack([4 * p[:, 2] * (1 - p[:, 2]), np.zeros((len(p), 2))])

    def end_traction(pressure, sign):                                # sigma n of the parallel flow, n = (sign, 0, 0)
        return lambda p: np.column_stack([np.full(len(p), -sign * pressure), np.zeros(len(p)),
                                          sign * 4 * (1 - 2 * p[:, 2])])
    slip, still = (None, 0.0, None), (0.0, 0.0, 0.0)
    flow = solve_navier_stokes_3d(mesh, dynamic_viscosity=1.0, mass_density=1.0,
                                  prescribed_velocity={"z0": still, "z1": still, "y0": slip, "y1": slip},
                                  traction={"x0": end_traction(8.0, -1), "x1": end_traction(0.0, 1)})
    paths = [sphere(m, [0.1, 0.25, 0.9], (0, 0, -0.5), [0, 1.0], 100, 0.02, u, settling=0.5).position[-1, 0]
             for m, u in ((flow.mesh, flow.velocity), (flow.mesh, profile(flow.mesh.nodes)))]
    assert paths[0][0] > 0.4
    assert np.linalg.norm(paths[0] - paths[1]) <= 1e-8 * np.linalg.norm(paths[1])


# ---- P11: mesh convergence ---------------------------------------------------------------------------------------------

def test_elementwise_fields_converge_with_the_mesh():
    """phi = 0.3 sin(1.5 x) sinh(1.5 z) at the nodes, its gradient per tetrahedron, on four halvings."""
    x0, v0, T, k = np.array([-0.7, 0.05, -0.3]), np.array([0.8, 0.1, 0.35]), 1.5, 1.5

    def field(p):
        return -0.3 * k * np.array([np.cos(k * p[0]) * np.sinh(k * p[2]), 0, np.sin(k * p[0]) * np.cosh(k * p[2])])
    ref = solve_ivp(lambda t, y: np.r_[y[3:], field(y[:3])], (0, T), np.r_[x0, v0], method="DOP853", rtol=1e-12,
                    atol=1e-13).y[:3, -1]
    starts = np.random.default_rng(4).uniform(-0.1, 0.1, (40, 3))
    refs = [solve_ivp(lambda t, y: np.r_[y[3:], field(y[:3])], (0, T), np.r_[x0 + s, v0], method="DOP853", rtol=1e-11,
                      atol=1e-12).y[:3, -1] for s in starts]
    errors, time_errors = [], []
    for n in (3, 6, 12, 24):
        mesh = cube(n, jitter=0.15)
        phi = 0.3 * np.sin(k * mesh.nodes[:, 0]) * np.sinh(k * mesh.nodes[:, 2])
        gradient = MeshWalk(mesh).gradient
        cellwise = -np.einsum("tik,ti->tk", gradient, phi[mesh.tets])
        ends = []
        for steps in ((400, 800) if n < 24 else (1000, 2000)):
            r = charge(mesh, x0 + starts, v0, [0, T], steps, electric_field=cellwise)
            assert np.all(r.status == "completed")
            ends.append(r.position[-1])
        errors.append(np.sqrt(((ends[1] - refs) ** 2).sum(1).mean()))
        time_errors.append(np.sqrt(((ends[1] - ends[0]) ** 2).sum(1).mean()))
    assert np.linalg.norm(ref - x0) > 0.5
    assert np.all(np.array(time_errors) <= 0.1 * np.array(errors)), (time_errors, errors)
    assert orders(errors).min() >= 0.9, errors


# ---- P12: walls ------------------------------------------------------------------------------------------------------------

def test_mirror_reflections_unfold_to_a_straight_line():
    x0, v, T = np.array([0.1, -0.3, 0.4]), np.array([1.3, 0.9, -1.1]), 100.0
    r = charge(cube(), x0, v, np.linspace(0, T, 51), 7, default_wall_action="reflect")
    line = x0 + v * r.time[:, None] + 1.0
    fold = 1.0 - np.abs(line % 4.0 - 2.0)
    assert r.reflection_count[0] >= 100
    assert np.abs(r.position[:, 0] - fold).max() <= 1e-10
    assert np.abs(np.linalg.norm(r.velocity[:, 0], axis=1) / np.linalg.norm(v) - 1).max() <= 1e-12


def test_each_wall_does_what_its_tag_says():
    r = charge(cube(), np.zeros((3, 3)), np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]]), [0, 0.5, 1.7], 5,
               wall_actions={"x1": "stop", "y1": "reflect"})
    assert r.status.tolist() == ["stopped", "completed", "escaped"]
    assert r.wall_tag.tolist() == ["x1", "", "z1"]
    np.testing.assert_allclose(r.end_time, [1.0, 1.7, 1.0], rtol=1e-14)
    np.testing.assert_allclose(r.position[-1], [[1, 0, 0], [0, 0.3, 0], [0, 0, 1]], atol=1e-14)
    np.testing.assert_allclose(r.velocity[-1], [[1, 0, 0], [0, -1, 0], [0, 0, 1]], atol=1e-14)
    assert r.reflection_count.tolist() == [0, 1, 0]


def test_regions_do_not_stop_particles():
    box = box_mesh(1.0, 1.0, 1.0, 4, 2, 2)
    side = (box.nodes[box.tets].mean(1)[:, 0] > 0.5).astype(int)
    mesh = Mesh3D(box.nodes, box.tets, regions=side, region_names=["left", "right"], tagged_faces=box.tagged_faces)
    r = charge(mesh, [0.1, 0.3, 0.4], (1.0, 0, 0), [0, 0.7], 1)
    assert r.status[0] == "completed" and r.position[-1, 0, 0] == pytest.approx(0.8, abs=1e-14)
    assert mesh.regions[r.final_tetrahedron[0]] == 1


# ---- P14: the checks can fail ----------------------------------------------------------------------------------------------

def test_wrong_physics_fails_the_checks(monkeypatch):
    # the sign of the charge: the thousand-turn phase
    r = trace_charged_particles_3d(cube(2), position=[[0, 0.5, 0]], initial_velocity=(0.5, 0, 0), particle_charge=-1.0,
                                   particle_mass=1.0, time=[0, 1.0], steps_per_interval=100,
                                   magnetic_flux_density=(0, 0, 1.0))
    assert np.linalg.norm(r.position[-1, 0] - 0.5 * np.array([np.sin(1), np.cos(1), 0])) > 0.1
    # no buoyancy: the settling speed
    w = schiller_naumann_terminal()
    r = trace_drag_particles_3d(cube(), position=[[0, 0, 0.9]], initial_velocity=(0, 0, 0), time=[0, 3.0],
                                steps_per_interval=300, **(SN | {"mass_density": 1e-6}))
    assert abs(-r.velocity[-1, 0, 2] / w - 1) > 0.1
    # fields read where the step starts: first order in the field gradient
    at = P._Field.at
    last = {}

    def stale(self, walk, tet, points, time):
        before = last.get("x", points)
        last["x"] = points.copy()
        return at(self, walk, tet, before, time)
    monkeypatch.setattr(P._Field, "at", stale)
    errors = []
    for n in (400, 800, 1600):
        last.clear()
        errors.append(charge(cube(), [-0.4, 0.3, 0], (0, 0.2, 0.01), [0, 40.0], n,
                             magnetic_flux_density=gradient_b).position[-1, 0])
    steps = [np.linalg.norm(a - b) for a, b in zip(errors, errors[1:])]
    assert orders(steps)[0] < 1.5


# ---- P15: a particle's path is its own ----------------------------------------------------------------------------------------

@pytest.mark.filterwarnings("ignore:.*met walls more than")
def test_paths_do_not_depend_on_the_other_particles():
    mesh = cube()
    quadratic = QuadraticMesh3D(mesh)
    rng = np.random.default_rng(6)
    x, v = rng.uniform(-0.9, 0.9, (53, 3)), rng.normal(size=(53, 3))
    e, b, u = rng.normal(size=(mesh.num_nodes, 3)), rng.normal(size=(mesh.num_tets, 3)), rng.normal(
        size=(quadratic.num_nodes, 3)) * 0.2
    order = rng.permutation(53)

    def charged(ids):
        return charge(mesh, x[ids], v[ids], [0, 1.0, 2.0], 30, electric_field=e, magnetic_flux_density=b,
                      wall_actions={"x0": "reflect", "z1": "reflect", "y0": "stop"})

    def drag(ids):
        return sphere(quadratic, x[ids], v[ids], [0, 1.0, 2.0], 30, 0.1, u, settling=0.3, drag_law="schiller_naumann",
                      default_wall_action="reflect")
    for run in (charged, drag):
        whole = run(np.arange(53))
        assert len(set(whole.status)) > 1 or whole.reflection_count.max() > 0
        for part in [order, *np.array_split(order, 9), [7]]:
            some = run(part)
            for name in ("position", "velocity"):
                np.testing.assert_array_equal(getattr(some, name), getattr(whole, name)[:, part])
            for name in ("status", "end_time", "wall_tag", "reflection_count", "final_tetrahedron", "step_resolution",
                         "maximum_reynolds_number", "step_velocity_change"):
                np.testing.assert_array_equal(getattr(some, name), getattr(whole, name)[part])


# ---- P16: refusals, warnings and named endings -----------------------------------------------------------------------------------

def test_refusals():
    mesh = cube()
    good = dict(position=[[0, 0, 0.0]], initial_velocity=(0.1, 0, 0), particle_charge=1.0, particle_mass=1.0,
                time=[0, 1.0])
    sampled = ParticleField(np.zeros((2, mesh.num_nodes, 3)), "vertex", time=[0.0, 0.5])
    for change, message in (
            (dict(position=[[0, 0, 0.0], [0, 0, 1.2]]), "outside the mesh; the first is 1"),
            (dict(particle_mass=0.0), "particle_mass must be greater than 0"),
            (dict(particle_mass=[1.0, 1.0]), "one per particle"),
            (dict(time=[0.0]), "increasing times"), (dict(time=[0.0, 0.0]), "increasing times"),
            (dict(steps_per_interval=0), "positive integer"),
            (dict(electric_field=np.zeros((7, 3))), "has 7 rows"),
            (dict(electric_field=np.zeros((4, 2))), "three constants"),
            (dict(electric_field=lambda p, t: np.zeros(3)), "must return shape"),
            (dict(electric_field=sampled), "does not cover the traced interval"),
            (dict(electric_field=ParticleField(np.zeros((5, 3)), "vertex")), "has 5 rows"),
            (dict(wall_actions={"top": "stop"}), "unknown face tag"), (dict(wall_actions={"x0": "stick"}), "'escape' or 'stop'"),
            (dict(default_wall_action="absorb"), "default_wall_action"),
            (dict(initial_velocity=(0.11 * speed_of_light, 0, 0)), "not relativistic")):
        with pytest.raises(ValueError, match=message):
            trace_charged_particles_3d(mesh, **(good | change))
    fine = dict(position=[[0, 0, 0.0]], initial_velocity=(0, 0, 0), particle_diameter=1e-5, particle_density=2000.0,
                advection_velocity=(0, 0, 0), dynamic_viscosity=1e-3, mass_density=1.0, time=[0, 1.0])
    for change, message in (
            (dict(particle_diameter=0.0), "particle_diameter must be"), (dict(particle_density=-1.0), "particle_density"),
            (dict(magnetic_flux_density=(0, 0, 1.0)), "with drag is not supported"),
            (dict(particle_charge=1.0), "go together"), (dict(drag_law="newton"), "drag_law"),
            (dict(particle_density=0.5), "added mass"),
            (dict(gravitational_acceleration=9.81), "shape"), (dict(dynamic_viscosity=0.0), "dynamic_viscosity")):
        with pytest.raises(ValueError, match=message):
            trace_drag_particles_3d(mesh, **(fine | change))
    with pytest.raises(ValueError, match="name the location"):
        two = Mesh3D(np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.0]]),
                     np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))
        walk = MeshWalk(two)
        walk.mesh = type("Same", (), {"tets": np.zeros((5, 4), int), "num_nodes": 5})
        P._Field(np.zeros((5, 3)), "electric_field", walk, None, (0, 1))
    for bad, message in ((dict(values=np.zeros((3, 3)), location="face"), "location"),
                         (dict(values=np.zeros((3, 3)), location="vertex", time=[0, 1.0]), "shape"),
                         (dict(values=np.zeros((2, 3, 3)), location="vertex", time=[1.0, 0]), "increasing")):
        with pytest.raises(ValueError, match=message):
            ParticleField(**bad)


def test_warnings_of_the_drag_model():
    mesh = cube()
    base = dict(position=[[0, 0, 0.0]], initial_velocity=(0, 0, 0), particle_diameter=1e-3, advection_velocity=(0, 0, 0),
                dynamic_viscosity=1e-3, mass_density=1000.0, time=[0, 0.01], steps_per_interval=5)
    with pytest.warns(RuntimeWarning, match="only 2 times mass_density: the added mass, 25 %"):
        trace_drag_particles_3d(mesh, particle_density=2000.0, **base)
    for law, speed, number in (("stokes", 1e-3, "0.1"), ("schiller_naumann", 2.0, "1000")):
        with pytest.warns(RuntimeWarning, match=f"above {number}, where the '{law}'"):
            r = trace_drag_particles_3d(mesh, particle_density=2e4, drag_law=law, **(base | dict(
                initial_velocity=(speed, 0, 0))))
        assert r.maximum_reynolds_number[0] == pytest.approx(speed * 1000, rel=1e-12)


def test_particles_that_cannot_go_on_are_named(monkeypatch):
    """A sliver between two mirrors, crossed far more than 100 times a step, and a walk that fails."""
    thin = box_mesh(1.0, 1.0, 1e-3, 2, 2, 1)
    with pytest.warns(RuntimeWarning, match="1 particle.s. met walls more than 100 times"):
        r = charge(thin, np.array([[0.5, 0.4, 4e-4], [0.5, 0.4, 4e-4]]), np.array([[0, 0, 1.0], [0.1, 0, 0]]), [0, 1.0], 2,
                   default_wall_action="reflect")
    assert r.status.tolist() == ["reflection_limit", "completed"]
    assert 0 < r.end_time[0] < 0.5 and np.all(np.isfinite(r.position))
    with pytest.warns(RuntimeWarning, match="met walls more than 100 times"):
        r = sphere(thin, [0.5, 0.4, 4e-4], (0, 0, 1.0), [0, 1.0], 1, 10.0, (0, 0, 0), default_wall_action="reflect")
    assert r.status[0] == "reflection_limit"
    advance = MeshWalk.advance

    def fails(self, tet, points, displacement):
        state, tet, fraction, wall = advance(self, tet, points, displacement)
        state[points[:, 0] > 0.3] = P.LOST
        return state, tet, fraction, wall
    monkeypatch.setattr(MeshWalk, "advance", fails)
    with pytest.warns(RuntimeWarning, match="could not be followed"):
        r = charge(cube(), np.array([[0, 0, 0], [0.0, 0, 0.1]]), np.array([[1.0, 0, 0], [0, 0.2, 0]]), [0, 0.9], 9)
    assert r.status.tolist() == ["lost", "completed"] and r.end_time[0] < 0.5


def test_a_charge_that_gets_too_fast_is_ended_alone():
    """From rest in a uniform field the limit is passed at 0.1 c m / (q E); a slower one goes on, unchanged."""
    field, steps, end = 1e15, 160, 4e-8
    dt, reached = end / steps, 0.1 * speed_of_light / field
    common = dict(particle_mass=1.0, time=np.linspace(0, end, 5), steps_per_interval=steps // 4,
                  electric_field=(field, 0, 0))
    x, v = np.array([[-0.5, 0, 0], [-0.5, 0.1, 0]]), np.array([[0, 0, 0], [1e6, 0, 0.0]])
    with pytest.warns(RuntimeWarning, match="1 particle.s. passed a tenth of the speed of light"):
        r = trace_charged_particles_3d(cube(), position=x, initial_velocity=v, particle_charge=[1.0, 0.1], **common)
    assert r.status.tolist() == ["speed_limit", "completed"]
    t = r.end_time[0]
    assert reached - dt <= t <= reached
    assert 0.1 * speed_of_light - field * dt <= r.velocity[-1, 0, 0] <= 0.1 * speed_of_light
    assert r.velocity[-1, 0, 0] == pytest.approx(field * t, rel=1e-12)          # the state is the one at end_time
    assert r.position[-1, 0, 0] == pytest.approx(-0.5 + 0.5 * field * t * t, abs=1e-12)
    alone = trace_charged_particles_3d(cube(), position=x[1:], initial_velocity=v[1:], particle_charge=0.1, **common)
    np.testing.assert_array_equal(r.position[:, 1], alone.position[:, 0])
    np.testing.assert_array_equal(r.velocity[:, 1], alone.velocity[:, 0])


def test_a_particle_in_a_corner_does_not_hang():
    r = charge(cube(), [0.9, 0.9, 0.9], (1.0, 1.0, 1.0), [0, 0.5], 1, default_wall_action="reflect")
    np.testing.assert_allclose(r.position[-1, 0], [0.6, 0.6, 0.6], atol=1e-13)
    np.testing.assert_allclose(r.velocity[-1, 0], [-1.0, -1.0, -1.0], atol=1e-13)


def test_the_electric_force_adds_to_drag():
    """An electrostatic precipitator: the drift q E tau / m across a uniform stream."""
    mesh, d, rho = cube(), 1e-5, 2000.0
    m, tau = rho * np.pi * d ** 3 / 6, rho * d * d / (18 * 1.8e-5)
    q, e = 1e-15, 1e5
    r = trace_drag_particles_3d(mesh, position=[[-0.9, 0, 0]], initial_velocity=(0, 0, 0), particle_diameter=d,
                                particle_density=rho, advection_velocity=(1.0, 0, 0), dynamic_viscosity=1.8e-5, mass_density=1e-9,
                                particle_charge=q, electric_field=(0, 0, e), time=[0, 1.0], drag_law="stokes")
    np.testing.assert_allclose(r.velocity[-1, 0], [1.0, 0, q * e * tau / m], rtol=1e-12, atol=1e-15)


def test_the_result_is_read_only_and_names_its_units():
    r = charge(cube(), [0, 0, 0], (0.1, 0, 0), [0, 1.0], 1)
    assert dict(r.units) == {"time": "s", "position": "m", "velocity": "m/s", "half_step_change": "m"}
    for name in ("time", "position", "velocity", "status", "end_time", "wall_tag"):
        with pytest.raises(ValueError):
            getattr(r, name)[...] = 0
