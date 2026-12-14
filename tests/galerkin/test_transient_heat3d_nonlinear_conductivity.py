# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 3D heat conduction with a temperature-dependent conductivity k(T) (galerkin.transient_heat3d).

c dT/dt - div(k(T) grad T) = Q with c constant: consistent P1 capacity, backward Euler, k on each tetrahedron's
mean nodal temperature, every interval solved by Newton's method on the exact tangent from the previous state
(galerkin._heat_newton, galerkin._transient_model3d).

Gates registered 2026-12-07 before the results, every mesh
refined in all directions together. The 3D transient solve takes constant Dirichlet values only, so 2D T1's
travelling solution has no 3D counterpart; X1 takes its place.
- X1 Kirchhoff steady limit: linear k = 10 (1 + 2e-3 (T - 300 K)), box_mesh(1, 0.2, 0.2, 10m, 2m, 2m), m = 1, 2, 4,
  300 / 600 K, 300 K initially, c 1e6, 50 fixed intervals to 20 L^2 c / k0 (2e6 s; the slowest mode falls by about
  (1/(1 + dt lambda))^50 = 0.2^50): the last state against the Kirchhoff solution, m = 4 <= 2e-5 dT (300 K),
  log2(e2/e4) >= 1.8. The thresholds are twice the steady 3D gate M1's known numbers (order 1.93 from m = 2 to 4,
  2.3e-6 at m = 8): the transient must reach the steady discrete solution.
- X2 space order: unit cube n = 4, 8, 16, T = 300 + (50 + 0.05 t) sin(pi x) sin(pi y) sin(pi z), exponential k,
  c 1e6, 300 K on every face, 0 - 1000 s, dt 100 s, Q = c dT/dt - k'|grad T|^2 - k lap T on the tetrahedron
  centroids. The solver samples a source callback at each interval's midpoint; the test's callback returns
  Q(midpoint + dt/2) = Q(t_(i+1)) (a test construction, dt fixed): the solution is linear in t, so backward Euler's
  truncation error vanishes on it and only the spatial error remains. n = 16 <= 1e-2 dT (100 K),
  log2(e8/e16) >= 1.8.
- X3 time order (n = 8, the solver's midpoint sampling): registered, not met, recorded in the docs, not tested here.
- X4 constant k bit for bit (the SHA-256 of the temperature and the six rate histories of a single-region case
  with convection and inward flux, a high-contrast region table and a thermal contact, against the constant-k integrator before this change); a
  constant model against constant k (X5's case): <= 1e-12 relative, <= 3 corrections per interval (the first
  correction solves the linear system exactly; the shared stopping rule may take up to two more at the rounding
  floor; evidence before the results: 2D transient T4, the 2D transient record, and steady 3D M7).
- X5 scikit-fem on the same discretization (test_crosscheck_skfem_transient_heat3d_nonlinear_k.py).
- X6 <= 6 corrections per interval on X2 (n = 16) and X5 (2 - 3 Newton steps from the previous state plus up to
  two at the floor; the same evidence); quadratic on X5 only (crosscheck file).
- X7 without a derivative (X5 without the flux): <= 12 corrections per interval, <= 1e-9 of the span from the
  derivative path.
- X8 steady limit against solve_steady_heat_3d: exponential k bar box_mesh(1, 0.2, 0.2, 10, 2, 2), 300 / 600 K, and
  300 K with convection h 20 W/(m^2 K) to 280 K on x1 and Q 5e3 W/m^3, 50 intervals to 20 L^2 c / k0: relative
  <= 1e-8.
- X9 the 3D transient tests unchanged and the X4 SHA-256 unchanged.

Results (2026-12-07, Linux): X1 9.0e-6, order 1.93; X2 1.07e-3, orders 1.86, 1.80; X4 SHA-256 unchanged, the
constant model 1.9e-16 with at most 3 corrections; X5 7.4e-14 and 2.3e-14 with the flux; X6 at most 5 corrections,
quadratic constants at most 4.3e-3; X7 9.2e-15, 5 corrections; X8 3.8e-16 and 1.0e-15. Registered, not met (not asserted
here): X3, orders 0.28, 0.74 < 0.9 (d = 0.087, 0.072, 0.043 K). Here run the gates that passed.
"""

import math

import numpy as np
import pytest
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import HeatNewtonError, solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

K0, B, T0, C = 10.0, 2e-3, 300.0, 1e6
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 900.0),
                                  derivative=lambda t: np.full_like(t, K0*B))
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))


def corrections(result):
    return max(len(h)-1 for h in result.newton_residuals)


def held(fixed, n):
    initial = np.full(n, T0)
    for node, value in fixed.items():
        initial[node] = value
    return initial


# ----------------------------------------------------------------------------- X1, X8

def test_x1_the_kirchhoff_steady_limit():
    errors = []
    for m in (1, 2, 4):
        mesh = box_mesh(1.0, 0.2, 0.2, 10*m, 2*m, 2*m)
        x = mesh.nodes[:, 0]
        fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
        result = solve_transient_heat_3d(mesh, thermal_conductivity=LINEAR, volumetric_heat_capacity=C,
                                         time=np.linspace(0.0, 2e6, 51), initial_temperature=held(fixed, mesh.num_nodes),
                                         prescribed_temperature=fixed)
        kirchhoff = K0*(300.0+B*300.0**2/2)*x
        exact = T0+(-1+np.sqrt(1+2*B*kirchhoff/K0))/B
        errors.append(float(np.max(np.abs(result.temperature[-1]-exact)))/300.0)
    assert errors[-1] <= 2e-5, errors
    assert math.log2(errors[1]/errors[2]) >= 1.8, errors


@pytest.mark.parametrize("convective", [False, True], ids=["fixed ends", "convection and source"])
def test_x8_the_steady_limit_is_the_steady_solve(convective):
    mesh = box_mesh(1.0, 0.2, 0.2, 10, 2, 2)
    x = mesh.nodes[:, 0]
    fixed = {int(i): 300.0 for i in np.flatnonzero(x == 0)}
    kw = {}
    if convective:
        kw = dict(convection={"x1": (20.0, 280.0)}, heat_source_density=5e3)
    else:
        fixed.update({int(i): 600.0 for i in np.flatnonzero(x == 1.0)})
    transient = solve_transient_heat_3d(mesh, thermal_conductivity=EXPONENTIAL, volumetric_heat_capacity=C,
                                        time=np.linspace(0.0, 2e6, 51), initial_temperature=held(fixed, mesh.num_nodes),
                                        prescribed_temperature=fixed, **kw)
    steady = solve_steady_heat_3d(mesh, thermal_conductivity=EXPONENTIAL, prescribed_temperature=fixed, **kw).temperature
    assert np.max(np.abs(transient.temperature[-1]-steady)) <= 1e-8*np.max(np.abs(steady))


# ----------------------------------------------------------------------------- X2

def manufactured_cube(n, times, amplitude, rate, shift):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    cx, cy, cz = mesh.nodes[mesh.tets].mean(axis=1).T
    sx, sy, sz = np.sin(np.pi*cx), np.sin(np.pi*cy), np.sin(np.pi*cz)

    def source(midpoint):
        t = midpoint+shift
        a, s = amplitude(t), sx*sy*sz
        temp = T0+a*s
        gradient2 = (a*np.pi)**2*((np.cos(np.pi*cx)*sy*sz)**2+(sx*np.cos(np.pi*cy)*sz)**2+(sx*sy*np.cos(np.pi*cz))**2)
        k = K0*np.exp(B*(temp-T0))
        return C*rate(t)*s-B*k*gradient2+k*3*np.pi**2*a*s

    x, y, z = mesh.nodes.T

    def exact(t):
        return T0+amplitude(t)*np.sin(np.pi*x)*np.sin(np.pi*y)*np.sin(np.pi*z)

    boundary = np.flatnonzero(np.any((mesh.nodes == 0) | (mesh.nodes == 1.0), axis=1))
    result = solve_transient_heat_3d(mesh, thermal_conductivity=EXPONENTIAL, volumetric_heat_capacity=C, time=times,
                                     initial_temperature=exact(times[0]),
                                     prescribed_temperature={int(i): T0 for i in boundary}, heat_source_density=source)
    return result, exact


def test_x2_space_order_and_x6_corrections():
    step = 100.0
    errors = []
    for n in (4, 8, 16):
        result, exact = manufactured_cube(n, np.arange(0.0, 1001.0, step), lambda t: 50+0.05*t, lambda t: 0.05,
                                          step/2)
        errors.append(float(np.max(np.abs(result.temperature[-1]-exact(1000.0))))/100.0)
        if n == 16:
            assert corrections(result) <= 6
    assert errors[-1] <= 1e-2, errors
    assert math.log2(errors[1]/errors[2]) >= 1.8, errors


# ----------------------------------------------------------------------------- X4, X7

def x5_case(model, **extra):
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    fixed = {int(i): T0 for i in np.unique(mesh.tagged_faces["x0"])}
    return solve_transient_heat_3d(mesh, thermal_conductivity=model, volumetric_heat_capacity=C,
                                   time=np.arange(0.0, 1001.0, 100.0), initial_temperature=np.full(mesh.num_nodes, T0),
                                   prescribed_temperature=fixed, heat_source_density=5e3,
                                   convection={"x1": (20.0, 280.0)}, **extra)


def test_x4_a_constant_model_is_the_constant_solve():
    constant = ThermalConductivityModel(lambda t: np.full_like(t, K0), (200.0, 900.0),
                                        derivative=lambda t: np.zeros_like(t))
    model, plain = x5_case(constant), x5_case(K0)
    assert np.max(np.abs(model.temperature-plain.temperature)) <= 1e-12*np.max(np.abs(plain.temperature))
    assert corrections(model) <= 3
    assert plain.thermal_conductivity is None and plain.newton_residuals is None


def test_x7_the_finite_difference_tangent():
    without = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0))
    exact, differenced = x5_case(EXPONENTIAL), x5_case(without)
    assert corrections(differenced) <= 12
    span = float(exact.temperature.max()-exact.temperature.min())
    assert np.max(np.abs(differenced.temperature-exact.temperature)) <= 1e-9*span


def test_the_result_carries_k_on_the_tetrahedra():
    result = x5_case(EXPONENTIAL)
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    mean = result.temperature[:, mesh.tets].mean(axis=2)
    np.testing.assert_allclose(result.thermal_conductivity, K0*np.exp(B*(mean-T0)), rtol=1e-15)
    assert not result.thermal_conductivity.flags.writeable
    assert len(result.newton_residuals) == 10 and result.units["thermal_conductivity"] == "W/(m K)"


def test_a_region_table_mixes_a_model_and_a_constant():
    mesh = box_mesh(1.0, 0.2, 0.2, 8, 2, 2)
    mesh.regions = (mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5).astype(int)
    mesh.region_names = ["a", "b"]
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    result = solve_transient_heat_3d(mesh, thermal_conductivity={"a": EXPONENTIAL, "b": 25.0},
                                     volumetric_heat_capacity=C, time=[0.0, 1e4, 2e4],
                                     initial_temperature=held(fixed, mesh.num_nodes), prescribed_temperature=fixed)
    k = result.thermal_conductivity
    assert np.all(k[:, mesh.regions == 1] == 25.0) and np.all(k[1:, mesh.regions == 0] >= K0)


# ----------------------------------------------------------------------------- refusals

def bar(model, initial=300.0, **kw):
    mesh = box_mesh(1.0, 0.2, 0.2, 4, 1, 1)
    x = mesh.nodes[:, 0]
    fixed = {int(i): 300.0 for i in np.flatnonzero((x == 0) | (x == 1.0))}
    start = np.full(mesh.num_nodes, initial)
    start[list(fixed)] = 300.0
    return solve_transient_heat_3d(mesh, thermal_conductivity=model, volumetric_heat_capacity=C,
                                   time=[0.0, 100.0, 200.0], initial_temperature=start, prescribed_temperature=fixed, **kw)


def test_an_initial_temperature_outside_the_range_is_refused():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (250.0, 500.0))
    with pytest.raises(ValueError, match="initial_temperature: thermal conductivity model 'all'"):
        bar(narrow, initial=550.0)


def test_a_prescribed_temperature_outside_the_range_is_refused():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (350.0, 500.0))
    with pytest.raises(ValueError, match=r"prescribed_temperature 300\.0 K at node \d+ lies outside the range"):
        bar(narrow)


def test_an_interval_whose_newton_fails_names_it():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (299.0, 450.0))
    with pytest.raises(HeatNewtonError, match="interval 0"):
        bar(narrow, heat_source_density=1e9)


def test_a_model_with_thermal_contact_is_refused():
    slab = box_mesh(1.0, 0.25, 0.25, 2, 1, 1)
    faces = {"left_" + t: f for t, f in slab.tagged_faces.items()}
    faces.update({"right_" + t: f + slab.num_nodes for t, f in slab.tagged_faces.items()})
    mesh = Mesh3D(np.vstack([slab.nodes, slab.nodes + [1, 0, 0]]), np.vstack([slab.tets, slab.tets + slab.num_nodes]),
                  regions=np.repeat([0, 1], slab.num_tets), region_names=["left", "right"], tagged_faces=faces)
    with pytest.raises(ValueError, match="not supported with thermal contact"):
        solve_transient_heat_3d(mesh, thermal_conductivity={"left": LINEAR, "right": 4.0}, volumetric_heat_capacity=C,
                                time=[0.0, 1.0], initial_temperature=np.full(mesh.num_nodes, 300.0),
                                thermal_contact_conductance={("left_x1", "right_x0"): 1.0})
