# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.porous_flow: steady and transient Darcy flow (gates D1-D6 and the Darcy part of SH of the 2D
poroelasticity registration, written 2026-12-22 before any solver code, with its amendment 1).

D1 two layers in series and in parallel (exact piecewise-linear pressure, flow rates in closed form); D2 an
anisotropic rotated permeability with gravity, manufactured solution, P1 and P2 orders; D3 hydrostatic; D4 1D
pressure diffusion against its series and time orders on a manufactured pressure inside the P1 space; D5 equality
with galerkin.transient_heat (same discretization); D6 the balance of every solve; SH the sum over tags equals the
total when all four corners are shared between tags of different kinds.
"""
import math

import numpy as np
import pytest
import sympy as sy

from galerkin import _p2_geometry as p2
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
from galerkin.transient_heat import solve_transient_heat

MU = 1e-3
TAGS = ("left", "right", "bottom", "top")


def layered(nx, ny, length, height, across):
    """rectangle_mesh with regions "a"/"b" split at the middle of x (across=True) or of y."""
    m = rectangle_mesh(length, height, nx, ny)
    c = m.nodes[m.triangles].mean(axis=1)
    regions = (c[:, 0] > length / 2) if across else (c[:, 1] > height / 2)
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions.astype(int), ["a", "b"])


def dof_points(mesh, result):
    if result.element_order == 1:
        return mesh.nodes
    return np.concatenate([mesh.nodes, mesh.nodes[np.asarray(result.edges)].mean(axis=1)])


def errors(mesh, result, exact, gradient):
    """L2 and H1-seminorm errors of a P1/P2 pressure by the quadrature of galerkin._p2_geometry."""
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    p = np.asarray(result.pore_pressure)
    if result.element_order == 1:
        local = p[mesh.triangles]
        value = np.einsum("qa,ta->tq", bary, local)
        g = np.einsum("tad,ta->td", grad, local)[:, None, :]
    else:
        local = p[p2.space(mesh).cells]
        value = np.einsum("qi,ti->tq", p2.basis(bary), local)
        g = np.einsum("tqid,ti->tqd", p2.basis_gradients(grad, bary), local)
    w = area[:, None] * weights
    x, y = points[..., 0], points[..., 1]
    ex = exact(x, y)
    gx, gy = gradient(x, y)
    return math.sqrt(np.sum(w * (value - ex) ** 2)), math.sqrt(np.sum(w * ((g[..., 0] - gx) ** 2 + (g[..., 1] - gy) ** 2)))


def assert_balanced(result):
    assert abs(result.balance_residual) <= 1e-10, result.balance_residual                     # D6


# -- D1 ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_d1_two_layers_in_series(order):
    k1, k2, dp = 1e-12, 1e-14, 1e5
    mesh = layered(8, 8, 1.0, 0.25, across=True)
    r = solve_darcy(mesh, permeability={"a": k1, "b": k2}, dynamic_viscosity=MU,
                    prescribed_pore_pressure={"left": dp, "right": 0.0}, element_order=order)
    assert_balanced(r)
    q = dp / (MU * (0.5 / k1 + 0.5 / k2))                       # Darcy velocity along x
    x = dof_points(mesh, r)[:, 0]
    interface = dp - q * MU * 0.5 / k1
    exact = np.where(x <= 0.5, dp - q * MU * x / k1, interface - q * MU * (x - 0.5) / k2)
    assert np.max(np.abs(r.pore_pressure - exact)) <= 1e-12 * dp
    flows = r.outward_volumetric_flow_rate_per_depth
    assert abs(flows["right"] / (q * 0.25) - 1) <= 1e-12 and abs(flows["left"] / (-q * 0.25) - 1) <= 1e-12


@pytest.mark.parametrize("order", [1, 2])
def test_d1_two_layers_in_parallel(order):
    k1, k2, dp, L, h = 1e-12, 1e-14, 1e5, 1.0, 0.25
    mesh = layered(8, 8, L, h, across=False)
    r = solve_darcy(mesh, permeability={"a": k1, "b": k2}, dynamic_viscosity=MU,
                    prescribed_pore_pressure={"left": dp, "right": 0.0}, element_order=order)
    assert_balanced(r)
    x = dof_points(mesh, r)[:, 0]
    assert np.max(np.abs(r.pore_pressure - dp * (1 - x / L))) <= 1e-12 * dp
    exact = (k1 + k2) * (h / 2) * dp / (MU * L)
    assert abs(r.outward_volumetric_flow_rate_per_depth["right"] / exact - 1) <= 1e-12


# -- D2 ---------------------------------------------------------------------------------------------------------

ANGLE = math.radians(30.0)
ROTATION = np.array([[math.cos(ANGLE), -math.sin(ANGLE)], [math.sin(ANGLE), math.cos(ANGLE)]])
KAPPA = ROTATION @ np.diag([1e-12, 1e-13]) @ ROTATION.T
RHO, G = 1000.0, np.array([0.0, -9.81])


def anisotropic_case():
    X, Y = sy.symbols("x y")
    p = 1e4 * (sy.sin(sy.pi * X) * sy.cos(2 * sy.pi * Y) + X * Y)
    mob = KAPPA / MU
    flux = [-(mob[i, 0] * sy.diff(p, X) + mob[i, 1] * sy.diff(p, Y)) + (mob[i, :] @ (RHO * G)) for i in (0, 1)]
    Q = sy.diff(flux[0], X) + sy.diff(flux[1], Y)
    f = lambda e: sy.lambdify((X, Y), e, "numpy")                               # noqa: E731
    return f(p), f(sy.diff(p, X)), f(sy.diff(p, Y)), f(Q)


@pytest.mark.parametrize("order,l2,h1", [(1, 1.9, 0.95), (2, 2.9, 1.9)])
def test_d2_anisotropic_gravity_manufactured_orders(order, l2, h1):
    p, px, py, Q = anisotropic_case()
    out = []
    for n in (8, 16, 32, 64):
        mesh = rectangle_mesh(1.0, 1.0, n, n)
        r = solve_darcy(mesh, permeability=KAPPA, dynamic_viscosity=MU,
                        prescribed_pore_pressure={t: (lambda pts: p(pts[:, 0], pts[:, 1])) for t in TAGS},
                        fluid_source_density=lambda pts: np.broadcast_to(Q(pts[:, 0], pts[:, 1]), len(pts)),
                        fluid_mass_density=RHO, gravitational_acceleration=G, element_order=order)
        assert_balanced(r)
        out.append(errors(mesh, r, p, lambda x, y: (np.broadcast_to(px(x, y), x.shape),
                                                    np.broadcast_to(py(x, y), x.shape))))
    out = np.array(out)
    rates = np.log2(out[-2] / out[-1])
    assert rates[0] >= l2 and rates[1] >= h1, (rates, out)


# -- D3 ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_d3_hydrostatic(order):
    H, top = 0.25, 1e5
    mesh = rectangle_mesh(1.0, H, 8, 4)
    r = solve_darcy(mesh, permeability=KAPPA, dynamic_viscosity=MU, prescribed_pore_pressure={"top": top},
                    fluid_mass_density=RHO, gravitational_acceleration=G, element_order=order)
    y = dof_points(mesh, r)[:, 1]
    assert np.max(np.abs(r.pore_pressure - (top + RHO * 9.81 * (H - y)))) <= 1e-12 * RHO * 9.81 * H
    assert np.max(np.abs(r.darcy_velocity)) <= 1e-12 * np.max(np.abs(KAPPA / MU)) * RHO * 9.81


# -- D4 ---------------------------------------------------------------------------------------------------------

def diffusion_series(xi, t, H, p0, c, terms=2000):
    m = (2 * np.arange(terms) + 1) * np.pi / 2
    return np.sum((2 * p0 / m * np.exp(-m**2 * c * t / H**2))[:, None] * np.sin(np.outer(m, xi / H)), axis=0)


@pytest.mark.parametrize("order,bounds", [(1, (3e-3, 1.5e-3)), (2, (5e-5, 5e-6))])
def test_d4_pressure_diffusion_series(order, bounds):
    S, kappa, H, p_init = 2e-8, 1e-13, 1.0, 1e4
    c = kappa / MU / S
    mesh = rectangle_mesh(2 * H / 32, H, 2, 32)
    T = 0.2 * H**2 / c
    times = np.linspace(0.0, T, 401)
    probe = solve_darcy(mesh, permeability=kappa, dynamic_viscosity=MU, prescribed_pore_pressure={"top": 0.0},
                        element_order=order)
    pts = dof_points(mesh, probe)
    p0 = np.where(np.isclose(pts[:, 1], H), 0.0, p_init)
    r = solve_transient_darcy(mesh, permeability=kappa, dynamic_viscosity=MU, storage_coefficient=S, time=times,
                              initial_pore_pressure=p0, prescribed_pore_pressure={"top": 0.0}, element_order=order)
    assert np.max(np.abs(r.fluid_balance_residual)) <= 1e-10                                    # D6
    for tv, bound in zip((0.05, 0.2), bounds):
        k = int(np.argmin(np.abs(times - tv * H**2 / c)))
        exact = diffusion_series(H - pts[:, 1], times[k], H, p_init, c)
        assert np.max(np.abs(r.pore_pressure[k] - exact)) <= bound * p_init, (tv, k)


def linear_case():
    p = lambda x, y, t: (1 + x + 2 * y) * np.sin(t + 0.5)                       # noqa: E731
    q = lambda x, y, t: (1 + x + 2 * y) * np.cos(t + 0.5)                       # S dp/dt; lap p = 0, noqa: E731
    return p, q


@pytest.mark.parametrize("scheme,bound", [("backward_euler", 0.9), ("bdf2", 1.8)])
def test_d4_time_orders_inside_the_p1_space(scheme, bound):
    p, q = linear_case()
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    out = []
    for steps in (10, 20, 40, 80, 160):
        times = np.linspace(0.0, 1.0, steps + 1)
        r = solve_transient_darcy(
            mesh, permeability=1.0, dynamic_viscosity=1.0, storage_coefficient=1.0, time=times,
            initial_pore_pressure=p(mesh.nodes[:, 0], mesh.nodes[:, 1], 0.0),
            prescribed_pore_pressure={t: (lambda pts, tt: p(pts[:, 0], pts[:, 1], tt)) for t in TAGS},
            fluid_source_density=lambda pts, tt: q(pts[:, 0], pts[:, 1], tt), time_integration=scheme)
        assert np.max(np.abs(r.fluid_balance_residual)) <= 1e-10
        out.append(np.max(np.abs(r.pore_pressure[-1] - p(mesh.nodes[:, 0], mesh.nodes[:, 1], 1.0))))
    rate = math.log2(out[-2] / out[-1])
    assert rate >= bound, (rate, out)


# -- D5 ---------------------------------------------------------------------------------------------------------

def test_d5_backward_euler_equals_transient_heat():
    mesh = rectangle_mesh(1.0, 0.5, 8, 4)
    times = np.linspace(0.0, 10.0, 11)
    left = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    p0 = np.zeros(len(mesh.nodes))
    p0[left] = 1.0
    d = solve_transient_darcy(mesh, permeability=2e-12, dynamic_viscosity=MU, storage_coefficient=3e-9, time=times,
                              initial_pore_pressure=p0, prescribed_pore_pressure={"left": 1.0},
                              fluid_source_density=1e-10, time_integration="backward_euler")
    h = solve_transient_heat(mesh, thermal_conductivity=2e-9, volumetric_heat_capacity=3e-9, time=times,
                             initial_temperature=p0, prescribed_temperature={int(i): 1.0 for i in left},
                             heat_source_density=1e-10)
    assert np.max(np.abs(d.pore_pressure - np.asarray(h.temperature))) <= 1e-12


# -- SH (Darcy) ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("scheme", ["backward_euler", "bdf2"])
def test_sh_shared_corners_sum_to_the_total(order, scheme):
    # left and right prescribed, bottom and top given inward fluxes: all four corners join a pressure tag and a
    # flux tag.
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    times = np.linspace(0.0, 30.0, 4)
    r = solve_transient_darcy(mesh, permeability=KAPPA, dynamic_viscosity=MU, storage_coefficient=1e-9, time=times,
                              initial_pore_pressure=0.0, prescribed_pore_pressure={"left": 2e3, "right": 0.0},
                              inward_volumetric_flux={"bottom": 3e-9, "top": -1e-9}, fluid_source_density=2e-10,
                              fluid_mass_density=RHO, gravitational_acceleration=G, element_order=order,
                              time_integration=scheme)
    Z = r.fluid_volume_per_depth
    for n in range(1, len(times)):
        dt = times[n] - times[n - 1]
        a0, a1, a2 = (1.5, -2.0, 0.5) if (scheme == "bdf2" and n >= 2) else (1.0, -1.0, 0.0)
        total = -(a0 * Z[n] + a1 * Z[n - 1] + a2 * Z[max(n - 2, 0)]) / dt + r.fluid_source_rate_per_depth[n]
        summed = sum(v[n] for v in r.outward_volumetric_flow_rate_per_depth.values())
        scale = max(abs(total), max(abs(v[n]) for v in r.outward_volumetric_flow_rate_per_depth.values()))
        assert abs(summed - total) <= 1e-12 * scale, (n, summed, total)
    steady = solve_darcy(mesh, permeability=KAPPA, dynamic_viscosity=MU,
                         prescribed_pore_pressure={"left": 2e3, "right": 0.0},
                         inward_volumetric_flux={"bottom": 3e-9, "top": -1e-9}, fluid_source_density=2e-10,
                         fluid_mass_density=RHO, gravitational_acceleration=G, element_order=order)
    flows = steady.outward_volumetric_flow_rate_per_depth
    assert abs(sum(flows.values()) - steady.fluid_source_rate_per_depth) <= 1e-12 * max(abs(v) for v in flows.values())
    assert flows["bottom"] == pytest.approx(-3e-9, rel=1e-12, abs=0)
    assert flows["top"] == pytest.approx(1e-9, rel=1e-12, abs=0)


# -- refusals ---------------------------------------------------------------------------------------------------

def test_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    base = dict(permeability=1e-12, dynamic_viscosity=MU, prescribed_pore_pressure={"left": 0.0})
    with pytest.raises(TypeError):
        solve_darcy(mesh, **{**base, "permeability": "1e-12 m^2"})
    with pytest.raises(ValueError, match="positive definite"):
        solve_darcy(mesh, **{**base, "permeability": [[1e-12, 0.0], [0.0, -1e-13]]})
    with pytest.raises(ValueError, match="symmetric"):
        solve_darcy(mesh, **{**base, "permeability": [[1e-12, 1e-13], [0.0, 1e-12]]})
    with pytest.raises(ValueError, match="both"):
        solve_darcy(mesh, **{**base, "inward_volumetric_flux": {"left": 1.0}})
    with pytest.raises(ValueError, match="together"):
        solve_darcy(mesh, **base, fluid_mass_density=1000.0)
    with pytest.raises(ValueError, match="at least one"):
        solve_darcy(mesh, **{**base, "prescribed_pore_pressure": {}})
    with pytest.raises(ValueError, match="not a tag"):
        solve_darcy(mesh, **{**base, "prescribed_pore_pressure": {"nowhere": 0.0}})
    with pytest.raises(ValueError, match="element_order"):
        solve_darcy(mesh, **base, element_order=3)
    with pytest.raises(ValueError, match="uniform"):
        solve_transient_darcy(mesh, **base, storage_coefficient=1e-9, time=[0.0, 1.0, 3.0], initial_pore_pressure=0.0)
    with pytest.raises(ValueError, match="increasing"):
        solve_transient_darcy(mesh, **base, storage_coefficient=1e-9, time=[0.0, 0.0], initial_pore_pressure=0.0,
                              time_integration="backward_euler")
    with pytest.raises(ValueError, match="storage_coefficient"):
        solve_transient_darcy(mesh, **base, storage_coefficient=-1.0, time=[0.0, 1.0], initial_pore_pressure=0.0)
    with pytest.raises(ValueError, match="prescribe a pressure"):
        solve_transient_darcy(mesh, permeability=1e-12, dynamic_viscosity=MU, storage_coefficient=0.0,
                              time=[0.0, 1.0], initial_pore_pressure=0.0, prescribed_pore_pressure={},
                              inward_volumetric_flux={"left": 1.0})


# -- factor cache and shared values (review) -----------------------------------------------------------------------

def test_tiny_graded_steps_equal_the_scaled_problem():
    # Steps of 1e-16 and 3e-16 s get their own factors: the same problem in time scaled by 1e16 (permeability
    # scaled by 1e-16, so (a0/dt) S M + H scales as a whole) gives the same pressures.
    mesh = rectangle_mesh(1.0, 0.5, 6, 3)
    kw = dict(dynamic_viscosity=MU, storage_coefficient=2e-8, initial_pore_pressure=1e4,
              prescribed_pore_pressure={"left": 0.0}, time_integration="backward_euler")
    small = solve_transient_darcy(mesh, permeability=1e3, time=[0.0, 1e-16, 4e-16, 5e-16], **kw)   # c dt ~ h^2
    scaled = solve_transient_darcy(mesh, permeability=1e-13, time=[0.0, 1.0, 4.0, 5.0], **kw)
    assert np.max(np.abs(small.pore_pressure - scaled.pore_pressure)) <= 1e-12 * 1e4
    assert not np.allclose(small.pore_pressure[2], small.pore_pressure[1], rtol=1e-6)


def test_shared_corner_values_are_compared_relatively():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="two different"):
        solve_darcy(mesh, permeability=1e-12, dynamic_viscosity=MU,
                    prescribed_pore_pressure={"left": 1.0e-9, "bottom": 1.0005e-9})
    r = solve_darcy(mesh, permeability=1e-12, dynamic_viscosity=MU,
                    prescribed_pore_pressure={"left": 1.0e-9, "bottom": 1.0e-9 * (1 + 1e-14)})
    assert np.all(np.isfinite(r.pore_pressure))
