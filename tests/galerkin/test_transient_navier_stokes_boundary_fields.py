# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The boundary fields of the transient Navier–Stokes results (registered 2026-12-22 with the simcase transient
flow kinds, amendment 1): 2D wall_force_per_depth and volumetric_flow_rate_per_depth, 3D volumetric_flow_rate.

E1 the 2D wall force against the exact -int sigma n ds of the Taylor–Green vortex, order >= 1.8 (16 -> 32);
E2a the flow rates against the exact fluxes, order >= 2.8 (Taylor–Green 16 -> 32; Beltrami 4 -> 8);
E2b a velocity linear in x (in the P2 space) gives every side's exact flux to 1e-12;
E4 a dof shared by tags counts in each: the per-tag sum minus the shared dofs' reactions equals the total.

Post hoc, added 2026-12-22 after the moving-mesh (ALE) path joined the 2D engine, before the comparison ran:
E5 without a body force, wall_force_per_depth equals galerkin.fsi.fluid_boundary_force_history (an independent
element-residual evaluation) on the same tags within 1e-10 of the largest force, on a fixed and on a moving mesh;
on the moving mesh the flow rates of the four sides (u . n on the moved mesh) sum to zero within 1e-10 m^2/s
(every side carries about none here: a weak check that the moved-mesh fluxes are defined).
"""
import math

import numpy as np
import pytest

import navier_stokes_cases as nc
import stokes_cases as sc
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

NU, T = 0.1, 1.0
WALLS = nc.WALLS
NORMALS = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}


def taylor_green(t):
    du, dp = math.exp(-2 * NU * t), math.exp(-4 * NU * t)

    def u(x, y):
        return np.stack([-np.cos(x) * np.sin(y), np.sin(x) * np.cos(y)], axis=-1) * du

    def grad(x, y):                                      # grad[..., i, j] = d u_i / d x_j
        return np.stack([np.stack([np.sin(x) * np.sin(y), -np.cos(x) * np.cos(y)], -1),
                         np.stack([np.cos(x) * np.cos(y), -np.sin(x) * np.sin(y)], -1)], -2) * du

    def p(x, y):
        return -0.25 * (np.cos(2 * x) + np.cos(2 * y)) * dp
    return u, grad, p


def side_points(tag, s):
    L = np.pi
    return {"left": (0 * s, s), "right": (L + 0 * s, s), "bottom": (s, 0 * s), "top": (s, L + 0 * s)}[tag]


def exact_wall_force(tag, t, rho=1.0, mu=NU):
    """-int sigma n ds over a side of [0, pi]^2, sigma = -p I + mu (grad u + grad u^T), by 40-point Gauss."""
    g, w = np.polynomial.legendre.leggauss(40)
    s, w = 0.5 * np.pi * (g + 1), 0.5 * np.pi * w
    x, y = side_points(tag, s)
    _u, grad, p = taylor_green(t)
    G = grad(x, y)
    sigma = -p(x, y)[:, None, None] * np.eye(2) + mu * (G + np.swapaxes(G, -1, -2))
    n = np.array(NORMALS[tag])
    return -np.einsum("k,kij,j->i", w, sigma, n)


def exact_flux(tag, t):
    g, w = np.polynomial.legendre.leggauss(40)
    s, w = 0.5 * np.pi * (g + 1), 0.5 * np.pi * w
    x, y = side_points(tag, s)
    return float(np.sum(w * (taylor_green(t)[0](x, y) @ np.array(NORMALS[tag]))))


def boundary(x, y, t):
    return taylor_green(t)[0](x, y)


def run_tg(n, steps, prescribed=None, mesh=None):
    mesh = sc.box_mesh(np.pi, np.pi, n, n) if mesh is None else mesh
    return mesh, solve_transient_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=NU, time=np.linspace(0.0, T, steps + 1),
        initial_velocity=taylor_green(0.0)[0], prescribed_velocity=prescribed or {t: boundary for t in WALLS})


@pytest.fixture(scope="module")
def tg_pair():
    return {n: run_tg(n, round(8 * (n / 8) ** 1.5))[1] for n in (16, 32)}


def test_e1_2d_wall_force_against_the_exact_traction(tg_pair, record_property):
    errors = {}
    for n, r in tg_pair.items():
        exact = np.array([exact_wall_force(tag, T) for tag in WALLS])
        got = np.array([r.wall_force_per_depth[tag][-1] for tag in WALLS])
        errors[n] = float(np.max(np.abs(got - exact)) / np.max(np.abs(exact)))
        assert set(r.wall_force_per_depth) == set(WALLS) and r.wall_force_per_depth["left"].shape == (len(r.time) - 1, 2)
    order = math.log2(errors[16] / errors[32])
    record_property("e1", (errors, order))
    assert order >= 1.8, (errors, order)


def test_e2a_2d_flow_rates_against_the_exact_fluxes(tg_pair, record_property):
    errors = {}
    for n, r in tg_pair.items():
        exact = np.array([[exact_flux(tag, t) for tag in WALLS] for t in r.time])
        got = np.array([r.volumetric_flow_rate_per_depth[tag] for tag in WALLS]).T
        errors[n] = float(np.max(np.abs(got - exact)) / np.max(np.abs(exact)))
    order = math.log2(errors[16] / errors[32])
    record_property("e2a_2d", (errors, order))
    assert order >= 2.8, (errors, order)


def test_e2b_2d_linear_velocity_gives_exact_fluxes():
    a, b = 0.3, 0.7
    mesh = sc.box_mesh(2.0, 1.0, 8, 4)

    def linear(x, y, t):
        return np.stack([a + b * x, -b * y], axis=-1)
    r = solve_transient_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.1, time=[0.0, 0.1, 0.2],
                                      initial_velocity=lambda x, y: linear(x, y, 0.0),
                                      prescribed_velocity={t: linear for t in WALLS})
    exact = {"left": -a * 1.0, "right": (a + 2 * b) * 1.0, "bottom": 0.0, "top": -b * 1.0 * 2.0}
    scale = max(abs(v) for v in exact.values())
    for tag, value in exact.items():
        assert np.max(np.abs(r.volumetric_flow_rate_per_depth[tag] - value)) <= 1e-12 * scale, tag


def test_e4_a_shared_dof_counts_in_each_tag():
    """Sides plus a node tag per corner: sum(sides) - sum(corners) = the force of one tag holding every wall."""
    mesh = sc.box_mesh(np.pi, np.pi, 8, 8)
    corners = {f"c{i}": np.array([k]) for i, k in enumerate(
        int(np.argmin(np.hypot(mesh.nodes[:, 0] - x, mesh.nodes[:, 1] - y))) for x, y in
        ((0, 0), (np.pi, 0), (0, np.pi), (np.pi, np.pi)))}
    every = np.vstack([np.asarray(mesh.boundary_edges[t]) for t in WALLS])
    tagged = Mesh(mesh.nodes, mesh.triangles, {**mesh.boundary, **corners},
                  {**mesh.boundary_edges, "all": every}, mesh.regions, mesh.region_names)
    _m, split = run_tg(8, 4, {**{t: boundary for t in WALLS}, **{c: boundary for c in corners}}, tagged)
    _m, whole = run_tg(8, 4, {"all": boundary}, tagged)
    sides = sum(split.wall_force_per_depth[t] for t in WALLS)
    shared = sum(split.wall_force_per_depth[c] for c in corners)          # each corner is in two sides
    total = whole.wall_force_per_depth["all"]
    # The whole boundary's force vanishes here by symmetry (about 1e-15 N/m), so the identity is measured against
    # the summed magnitudes of its terms.
    scale = sum(np.abs(split.wall_force_per_depth[t]) for t in [*WALLS, *corners]) + np.abs(total)
    assert np.max(np.abs(sides - shared - total) / np.max(scale)) <= 1e-12


# -- 3D ------------------------------------------------------------------------------------------------------------

def test_e2b_3d_linear_velocity_gives_exact_fluxes():
    import test_navier_stokes3d as steady
    import test_stokes3d as cases
    a, b = 0.3, 0.7
    cube = steady.beltrami_mesh(2)
    mesh = cases.split_locked(cube, [t for t, f in cube.tagged_faces.items() if len(f)])

    def linear(points, t):
        x, y, z = points[:, 0], points[:, 1], points[:, 2]
        return np.stack([a + b * x, -0.5 * b * y, -0.5 * b * z], axis=-1)
    tags = [t for t, f in mesh.tagged_faces.items() if len(f)]
    r = solve_transient_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.1, time=[0.0, 0.1, 0.2],
                                         initial_velocity=lambda p: linear(p, 0.0),
                                         prescribed_velocity={t: linear for t in tags})
    nodes = np.asarray(mesh.nodes)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    area = {0: (hi[1] - lo[1]) * (hi[2] - lo[2]), 1: (hi[0] - lo[0]) * (hi[2] - lo[2]),
            2: (hi[0] - lo[0]) * (hi[1] - lo[1])}
    total = 0.0
    for tag in tags:
        faces = np.asarray(mesh.tagged_faces[tag])
        centre = nodes[faces[:, :3]].mean(axis=(0, 1))
        axis = int(np.argmax(np.abs(centre - (lo + hi) / 2) / (hi - lo)))
        side = 1.0 if centre[axis] > (lo[axis] + hi[axis]) / 2 else -1.0
        coord = hi[axis] if side > 0 else lo[axis]
        mid = (lo + hi) / 2
        point = mid.copy()
        point[axis] = coord
        exact = side * linear(point[None], 0.0)[0, axis] * area[axis]        # u . n is linear: its mean is at the centre
        scale = (abs(a) + abs(b) * float(np.max(np.abs(nodes)))) * max(area.values())
        assert np.max(np.abs(r.volumetric_flow_rate[tag] - exact)) <= 1e-12 * scale, (tag, r.volumetric_flow_rate[tag], exact)
        total += exact
    assert abs(total) <= 1e-12


@pytest.mark.slow
def test_e2a_3d_flow_rates_against_the_exact_fluxes(record_property):
    import test_transient_navier_stokes3d as t3
    g, w = np.polynomial.legendre.leggauss(16)
    A, B = np.meshgrid(g, g, indexing="ij")
    W = np.outer(w, w)

    def face_flux(axis, value, sign, t):
        pts = np.zeros(A.shape + (3,))
        others = [k for k in range(3) if k != axis]
        pts[..., axis], pts[..., others[0]], pts[..., others[1]] = value, A, B
        u = t3.tb_velocity(pts.reshape(-1, 3), t).reshape(A.shape + (3,))
        return float(np.sum(W * sign * u[..., axis]))
    faces = {"x0": (0, -1.0, -1.0), "x1": (0, 1.0, 1.0), "y0": (1, -1.0, -1.0), "y1": (1, 1.0, 1.0),
             "z0": (2, -1.0, -1.0), "z1": (2, 1.0, 1.0)}
    errors = {}
    for n in (3, 6):                                   # the order is 4.0 from 2 cells on; the registered pair was 4 and 8
        r = t3.run_tb(n, t3.tb_steps(n))
        walls = np.array([sum(face_flux(*faces[f], t) for f in t3.WALLS) for t in r.time])
        z1 = np.array([face_flux(*faces["z1"], t) for t in r.time])
        got = np.stack([r.volumetric_flow_rate["walls"], r.volumetric_flow_rate["z1"]])
        exact = np.stack([walls, z1])
        errors[n] = float(np.max(np.abs(got - exact)) / np.max(np.abs(exact)))
    signed = ((got - exact) * np.sign(exact)).ravel()          # of the finer mesh; a positive one is a flow that is too large
    signed = float(signed[np.argmax(np.abs(signed))] / np.max(np.abs(exact)))
    order = math.log2(errors[3] / errors[6])
    record_property("e2a_3d", (errors, order))
    assert order >= 2.8, (errors, order)
    # post hoc (2026-12-24, not the gate): the order alone lets flow rates 9e-5 too large pass, 3e-5 from 4 and 8 cells; with this, 6e-7
    assert abs(signed / 6.0703e-5 - 1) <= 0.01, (signed, errors)


def _lid(x, y, t):
    x = np.asarray(x, dtype=float)
    out = np.zeros(np.broadcast(x, np.asarray(y)).shape + (2,))
    out[..., 0] = 16 * x ** 2 * (1 - x) ** 2 * min(1.0, 4 * t)      # zero at the corners: one value per node
    return out


def _bubble(X, Y, t):
    b = np.sin(np.pi * X) * np.sin(np.pi * Y)
    return 0.06 * np.sin(2 * np.pi * t) * np.stack([b * (1 + 0.5 * X), np.sin(2 * np.pi * X) * np.sin(np.pi * Y)], -1)


@pytest.mark.parametrize("moving", [False, True])
def test_e5_wall_force_equals_the_fsi_force_history(moving, record_property):
    from galerkin.fsi import fluid_boundary_force_history
    mesh = sc.box_mesh(1.0, 1.0, 8, 8)
    zero = (0.0, 0.0)
    r = solve_transient_navier_stokes(
        mesh, mass_density=2.0, dynamic_viscosity=0.05, time=np.arange(11) * 0.05,
        initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
        prescribed_velocity={"top": _lid, "left": zero, "right": zero, "bottom": zero},
        mesh_displacement=_bubble if moving else None)
    assert (r.node_coordinates is not None) == moving
    worst, largest = 0.0, 0.0
    for tag in ("top", "left", "right", "bottom"):
        own = np.asarray(r.wall_force_per_depth[tag])
        other = fluid_boundary_force_history(r, (tag,), mass_density=2.0, dynamic_viscosity=0.05)
        worst = max(worst, float(np.max(np.abs(own - other))))
        largest = max(largest, float(np.max(np.abs(other))))
    record_property("e5", (worst, largest))
    assert largest > 0 and worst <= 1e-10 * largest, (worst, largest)
    flows = np.array([r.volumetric_flow_rate_per_depth[t] for t in ("top", "left", "right", "bottom")])
    assert float(np.max(np.abs(flows.sum(axis=0)))) <= 1e-10
