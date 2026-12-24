# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.poroelasticity: plane-strain Biot consolidation on Taylor-Hood triangles (gates T1-T3, M1-M3, B1-B6, SH,
G1 and G2 of the 2D poroelasticity registration, written 2026-12-22 before any solver code, with its amendment 1).

Terzaghi's column and Mandel's problem against refsol.poroelasticity; manufactured solutions for the orders in
space and time and for the undrained (inf-sup) limit; the reductions to transient Darcy flow and to P2 elasticity;
the fluid and force balances of every step; the sum over tags when every corner is shared; determinism.
"""
import functools
import hashlib
import math
import subprocess
import sys

import numpy as np
import pytest
import sympy as sy

from galerkin import _p2_geometry as p2
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.poroelasticity import solve_poroelasticity
from galerkin.porous_flow import solve_transient_darcy
from refsol.poroelasticity import mandel, terzaghi_consolidation

TAGS = ("left", "right", "bottom", "top")

# -- Terzaghi ----------------------------------------------------------------------------------------------------

TZ = dict(youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8,
          permeability=1e-13, dynamic_viscosity=1e-3)
H, SIGMA = 1.0, 1e4
TZ_REF = terzaghi_consolidation([[0.0, 0.5]], time=0.0, length=H, traction=(0.0, -SIGMA), **TZ)
TC = H**2 / TZ_REF.consolidation_coefficient
P0 = TZ_REF.initial_pore_pressure


def column(ny, steps, T, scheme="bdf2", **material):
    mesh = rectangle_mesh(2 * H / ny, H, 2, ny)
    r = solve_poroelasticity(mesh, **{**TZ, **material}, time=np.linspace(0.0, T, steps + 1),
                             time_integration=scheme,
                             prescribed_displacement={("left", 0): 0.0, ("right", 0): 0.0, ("bottom", 0): 0.0,
                                                      ("bottom", 1): 0.0},
                             prescribed_pore_pressure={"top": 0.0}, traction={"top": (0.0, -SIGMA)})
    assert_balanced(r)
    return mesh, r


def assert_balanced(r):
    assert np.max(np.abs(r.fluid_balance_residual)) <= 1e-10, np.max(np.abs(r.fluid_balance_residual))     # B6
    assert np.max(np.abs(r.force_balance_residual)) <= 1e-10, np.max(np.abs(r.force_balance_residual))


def terzaghi_errors(mesh, r, at=(0.01, 0.1, 0.5)):
    top = np.flatnonzero(np.isclose(mesh.nodes[:, 1], H))
    out = {}
    for tv in at:
        k = int(np.argmin(np.abs(r.time - tv * TC)))
        ex = terzaghi_consolidation(mesh.nodes, time=r.time[k], length=H, traction=(0.0, -SIGMA), **TZ)
        settlement = -np.mean(r.displacement[k][top, 1])
        out[tv] = (np.max(np.abs(r.pore_pressure[k] - ex.pore_pressure)) / P0,
                   abs(settlement / ex.settlement - 1))
    return out


@pytest.fixture(scope="module")
def terzaghi_space():
    return {ny: terzaghi_errors(*column(ny, 2000, 0.5 * TC)) for ny in (16, 32)}


def test_t1_terzaghi_space(terzaghi_space):
    e16, e32 = terzaghi_space[16], terzaghi_space[32]
    assert e32[0.01][0] <= 5e-3 and e32[0.1][0] <= 1e-3 and e32[0.5][0] <= 1e-3, e32
    for tv in (0.1, 0.5):
        assert math.log2(e16[tv][0] / e32[tv][0]) >= 1.8, (tv, e16[tv], e32[tv])
    assert e32[0.01][1] <= 2e-3 and e32[0.1][1] <= 5e-4 and e32[0.5][1] <= 5e-4, e32


def test_t2_terzaghi_time():
    be = {steps: terzaghi_errors(*column(32, steps, 0.5 * TC, "backward_euler"), at=(0.5,))[0.5][0]
          for steps in (200, 400)}
    assert math.log2(be[200] / be[400]) >= 0.9, be
    bdf2 = terzaghi_errors(*column(32, 400, 0.5 * TC, "bdf2"), at=(0.5,))[0.5][0]
    assert bdf2 <= 3e-4, bdf2


def test_t3_terzaghi_drained_limit():
    mesh, r = column(16, 400, 20 * TC, "backward_euler")
    top = np.flatnonzero(np.isclose(mesh.nodes[:, 1], H))
    G, lam = 1e7 / 2.5, 1e7 * 0.25 / (1.25 * 0.5)
    drained = SIGMA * H / (lam + 2 * G)
    assert abs(-np.mean(r.displacement[-1][top, 1]) / drained - 1) <= 1e-5
    assert np.max(np.abs(r.pore_pressure[-1])) <= 1e-5 * P0


def test_b6_plain_difference_under_bdf2():
    # Amendment 1: under BDF2 the plain difference of the stored fluid volume differs from the closed balance by
    # (Z^{n+1} - 2 Z^n + Z^{n-1}) / (2 dt), at steps 3 onward to 1e-9.
    mesh, r = column(16, 50, 0.5 * TC, "bdf2")
    Z, t = r.fluid_volume_per_depth, r.time
    out = np.array([v for v in r.outward_volumetric_flow_rate_per_depth.values()]).sum(axis=0)
    for n in range(3, len(t)):
        dt = t[n] - t[n - 1]
        plain = (Z[n] - Z[n - 1]) / dt + out[n] - r.fluid_source_rate_per_depth[n]
        second = (Z[n] - 2 * Z[n - 1] + Z[n - 2]) / (2 * dt)
        assert abs(plain / -second - 1) <= 1e-9, (n, plain, second)


# -- Mandel ------------------------------------------------------------------------------------------------------

MD = dict(youngs_modulus=1e7, poisson_ratio=0.2, biot_coefficient=1.0, storage_coefficient=1e-9,
          permeability=1e-13, dynamic_viscosity=1e-3)
F, A = 1e4, 1.0
MD_REF = mandel([[0.0, 0.0]], time=0.0, length=(A, A), force_per_depth=(0.0, -F), **MD)
MC = A**2 / MD_REF.consolidation_coefficient


@functools.lru_cache(maxsize=None)                      # every node of the plate asks at the same times
def plate(t):
    return float(mandel([[0.0, A]], time=t, length=(A, A), force_per_depth=(0.0, -F), **MD).displacement[0, 1])


@pytest.fixture(scope="module")
def mandel_runs():
    out = {}
    for n in (16, 32):
        mesh = rectangle_mesh(A, A, n, n)
        r = solve_poroelasticity(mesh, **MD, time=np.linspace(0.0, MC, 401),
                                 prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0,
                                                          ("top", 1): lambda t: plate(t)},
                                 prescribed_pore_pressure={"right": 0.0})
        assert_balanced(r)
        out[n] = (mesh, r)
    return out


def test_m1_mandel_pressure_on_the_symmetry_line(mandel_runs):
    for n, bound in ((16, 6e-3), (32, 2e-3)):
        mesh, r = mandel_runs[n]
        line = np.flatnonzero(np.isclose(mesh.nodes[:, 1], 0.0))
        for tv in (0.05, 0.1, 0.5):
            k = int(np.argmin(np.abs(r.time - tv * MC)))
            ex = mandel(mesh.nodes[line], time=r.time[k], length=(A, A), force_per_depth=(0.0, -F), **MD)
            err = np.max(np.abs(r.pore_pressure[k, line] - ex.pore_pressure)) / MD_REF.initial_pore_pressure
            assert err <= bound, (n, tv, err)


def test_m2_mandel_cryer_peak(mandel_runs):
    mesh, r = mandel_runs[32]
    centre = int(np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0) & np.isclose(mesh.nodes[:, 1], 0.0))[0])
    history = r.pore_pressure[:, centre] / MD_REF.initial_pore_pressure
    k = int(np.argmax(history))
    assert history[k] > 1.05 and abs(history[k] / 1.10595 - 1) <= 2e-3, history[k]
    assert abs(r.time[k] / MC / 0.0725 - 1) <= 0.05, r.time[k] / MC


def test_m3_mandel_plate_force(mandel_runs):
    mesh, r = mandel_runs[32]
    force = r.reaction_force_per_depth["top"][:, 1] / -F
    assert abs(force[-1] - 1) <= 1e-3, force[-1]
    # Reported every step (amendment 1), not gated: the first steps show the load jump.
    assert np.all(np.isfinite(force[1:]))


# -- manufactured --------------------------------------------------------------------------------------------------

X, Y, T = sy.symbols("x y t")
MS = dict(youngs_modulus=1.0, poisson_ratio=0.3, biot_coefficient=0.8, storage_coefficient=0.5, permeability=1.0,
          dynamic_viscosity=1.0)


def manufactured(ux, uy, p, material):
    E, nu, alpha, S = (material[k] for k in ("youngs_modulus", "poisson_ratio", "biot_coefficient",
                                              "storage_coefficient"))
    mob = material["permeability"] / material["dynamic_viscosity"]
    lam, G = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    exx, eyy, exy = sy.diff(ux, X), sy.diff(uy, Y), (sy.diff(ux, Y) + sy.diff(uy, X)) / 2
    tr = exx + eyy
    sxx, syy, sxy = lam * tr + 2 * G * exx - alpha * p, lam * tr + 2 * G * eyy - alpha * p, 2 * G * exy
    fx = -(sy.diff(sxx, X) + sy.diff(sxy, Y))
    fy = -(sy.diff(sxy, X) + sy.diff(syy, Y))
    Q = sy.diff(alpha * tr + S * p, T) - mob * (sy.diff(p, X, 2) + sy.diff(p, Y, 2))
    lam_ = lambda e: sy.lambdify((X, Y, T), e, "numpy")                          # noqa: E731
    return lam_(ux), lam_(uy), lam_(p), lam_(fx), lam_(fy), lam_(Q)


def broadcast(fn, pts, t):
    return np.broadcast_to(np.asarray(fn(pts[:, 0], pts[:, 1], t), dtype=float), (len(pts),)).copy()


def solve_manufactured(n, steps, Tend, scheme, fields, material=MS, mesh=None):
    ux, uy, p, fx, fy, Q = manufactured(*fields, material)
    mesh = rectangle_mesh(1.0, 1.0, n, n) if mesh is None else mesh
    space = p2.space(mesh)
    dofs = np.concatenate([mesh.nodes, mesh.nodes[space.edges].mean(axis=1)])
    u0 = np.column_stack([broadcast(ux, dofs, 0.0), broadcast(uy, dofs, 0.0)])
    prescribed = {}
    for tag in TAGS:
        prescribed[(tag, 0)] = lambda pts, t: broadcast(ux, pts, t)
        prescribed[(tag, 1)] = lambda pts, t: broadcast(uy, pts, t)
    r = solve_poroelasticity(
        mesh, **material, time=np.linspace(0.0, Tend, steps + 1), time_integration=scheme,
        prescribed_displacement=prescribed,
        prescribed_pore_pressure={tag: (lambda pts, t: broadcast(p, pts, t)) for tag in TAGS},
        body_force_density=lambda pts, t: np.column_stack([broadcast(fx, pts, t), broadcast(fy, pts, t)]),
        fluid_source_density=lambda pts, t: broadcast(Q, pts, t),
        initial_displacement=u0, initial_pore_pressure=broadcast(p, mesh.nodes, 0.0))
    assert_balanced(r)
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    w = area[:, None] * weights
    uq = np.einsum("qi,tic->tqc", p2.basis(bary), r.displacement[-1][space.cells])
    pq = np.einsum("qa,ta->tq", bary, r.pore_pressure[-1][mesh.triangles])
    x, y = points[..., 0], points[..., 1]
    ue = np.stack([np.broadcast_to(ux(x, y, Tend), x.shape), np.broadcast_to(uy(x, y, Tend), x.shape)], -1)
    pe = np.broadcast_to(p(x, y, Tend), x.shape)
    nodal_u = np.max(np.abs(r.displacement[-1] - np.column_stack([broadcast(ux, dofs, Tend),
                                                                   broadcast(uy, dofs, Tend)])))
    nodal_p = np.max(np.abs(r.pore_pressure[-1] - broadcast(p, mesh.nodes, Tend)))
    return dict(u_l2=math.sqrt(np.sum(w[..., None] * (uq - ue) ** 2)), p_l2=math.sqrt(np.sum(w * (pq - pe) ** 2)),
                u_nodal=nodal_u, p_nodal=nodal_p)


def rates(results, key):
    return [math.log2(results[i][key] / results[i + 1][key]) for i in range(len(results) - 1)]


@pytest.mark.slow
def test_b1_space_orders():
    fields = (sy.sin(sy.pi * X) * sy.cos(sy.pi * Y) * (1 + T), sy.cos(sy.pi * X) * sy.sin(2 * sy.pi * Y) * (1 + T),
              sy.sin(2 * sy.pi * X) * sy.sin(sy.pi * Y) * (1 + T))
    out = [solve_manufactured(n, 4, 0.5, "bdf2", fields) for n in (8, 16, 32, 64)]
    assert rates(out, "p_l2")[-1] >= 1.9 and rates(out, "u_l2")[-1] >= 1.9, (rates(out, "p_l2"), rates(out, "u_l2"))


TIME_FIELDS = ((X**2 + X * Y) * sy.exp(-T), (Y**2 - X) * sy.cos(T), (1 + X + 2 * Y) * sy.sin(T + 0.5))


@pytest.mark.parametrize("scheme,bound", [("backward_euler", 0.9), ("bdf2", 1.8)])
def test_b2_time_orders(scheme, bound):
    steps = (10, 20, 40, 80, 160) if scheme == "bdf2" else (10, 20, 40, 80)
    out = [solve_manufactured(4, k, 1.0, scheme, TIME_FIELDS) for k in steps]
    assert rates(out, "u_nodal")[-1] >= bound and rates(out, "p_nodal")[-1] >= bound, (
        rates(out, "u_nodal"), rates(out, "p_nodal"))


UNDRAINED_FIELDS = (sy.sin(sy.pi * X) ** 2 * sy.sin(2 * sy.pi * Y) * (1 + T),
                    -sy.sin(2 * sy.pi * X) * sy.sin(sy.pi * Y) ** 2 * (1 + T),
                    sy.cos(sy.pi * X) * sy.cos(sy.pi * Y) * (1 + T))
UNDRAINED = {**MS, "storage_coefficient": 0.0, "biot_coefficient": 1.0}


def test_b3_undrained_inf_sup():
    out = [solve_manufactured(n, 1, 1e-10, "backward_euler", UNDRAINED_FIELDS, UNDRAINED) for n in (8, 16, 32)]
    assert out[-1]["p_l2"] <= 1e-3 and rates(out, "p_l2")[-1] >= 1.9 and rates(out, "u_l2")[-1] >= 2.8, (
        out, rates(out, "p_l2"), rates(out, "u_l2"))


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_the_undrained_balance_does_not_rest_on_the_order_of_the_sums(seed):
    """B3 at n = 32 with its nodes and triangles renumbered at random, bound B6. In B3's own order the rounding of the
    last step's storage, over dt = 1e-10, cancelled on some machines only: macOS on ARM read 3.6e-9."""
    base, rng = rectangle_mesh(1.0, 1.0, 32, 32), np.random.default_rng(seed)
    order = rng.permutation(base.num_nodes)
    new = np.argsort(order)
    turned = np.array([np.roll(t, k) for t, k in zip(new[base.triangles], rng.integers(0, 3, base.num_triangles))])
    mesh = Mesh(base.nodes[order], turned[rng.permutation(base.num_triangles)],
                {tag: new[nodes] for tag, nodes in base.boundary.items()},
                {tag: new[edges] for tag, edges in base.boundary_edges.items()})
    solve_manufactured(32, 1, 1e-10, "backward_euler", UNDRAINED_FIELDS, UNDRAINED, mesh=mesh)      # asserts B6


def test_b4_undrained_terzaghi_away_from_the_drained_face():
    mesh = rectangle_mesh(2 * H / 16, H, 2, 16)
    r = solve_poroelasticity(mesh, **{**TZ, "storage_coefficient": 0.0}, time=np.array([0.0, 1e-8 * TC]),
                             prescribed_displacement={("left", 0): 0.0, ("right", 0): 0.0, ("bottom", 0): 0.0,
                                                      ("bottom", 1): 0.0},
                             prescribed_pore_pressure={"top": 0.0}, traction={"top": (0.0, -SIGMA)})
    away = mesh.nodes[:, 1] < H - 2 * H / 16 - 1e-12
    assert np.max(np.abs(r.pore_pressure[1][away] - SIGMA)) / SIGMA <= 0.1


# -- reductions --------------------------------------------------------------------------------------------------

def test_b5_fixed_skeleton_is_transient_darcy():
    mesh = rectangle_mesh(1.0, 0.5, 6, 3)
    times = np.linspace(0.0, 50.0, 6)
    fixed = {(tag, c): 0.0 for tag in TAGS for c in (0, 1)}
    # With alpha = 0 the pressure does not load the skeleton, which stays at rest under its held boundary.
    r = solve_poroelasticity(mesh, **{**TZ, "biot_coefficient": 0.0}, time=times, prescribed_displacement=fixed,
                             prescribed_pore_pressure={"left": 1e3}, inward_volumetric_flux={"right": 1e-9},
                             fluid_source_density=1e-10)
    d = solve_transient_darcy(mesh, permeability=TZ["permeability"], dynamic_viscosity=TZ["dynamic_viscosity"],
                              storage_coefficient=TZ["storage_coefficient"], time=times, initial_pore_pressure=0.0,
                              prescribed_pore_pressure={"left": 1e3}, inward_volumetric_flux={"right": 1e-9},
                              fluid_source_density=1e-10)
    assert np.max(np.abs(r.pore_pressure - d.pore_pressure)) <= 1e-12 * 1e3
    assert np.max(np.abs(r.displacement)) == 0.0


def test_b5_alpha_zero_is_p2_elasticity():
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    r = solve_poroelasticity(mesh, youngs_modulus=1e7, poisson_ratio=0.3, biot_coefficient=0.0,
                             storage_coefficient=1e-9, permeability=1e-12, dynamic_viscosity=1e-3,
                             time=np.linspace(0.0, 10.0, 6), prescribed_displacement={("bottom", 0): 0.0,
                                                                                    ("bottom", 1): 0.0},
                             prescribed_pore_pressure={"top": 0.0}, traction={"top": (1e3, -1e4)},
                             body_force_density=(0.0, -2e4), time_integration="backward_euler")
    el = solve_elasticity(mesh, youngs_modulus=1e7, poisson_ratio=0.3, plane="strain",
                          prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0},
                          traction={"top": np.array([1e3, -1e4])}, body_force_density=(0.0, -2e4), element_order=2)
    u = np.asarray(el.displacement)
    assert np.max(np.abs(r.displacement[-1][:len(u)] - u)) <= 1e-12 * np.max(np.abs(u))


# -- SH (Biot) -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("scheme", ["backward_euler", "bdf2"])
def test_sh_shared_corners(scheme):
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    times = np.linspace(0.0, 300.0, 4)
    r = solve_poroelasticity(
        mesh, **TZ, time=times, time_integration=scheme,
        prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 0.0},
        prescribed_pore_pressure={"left": 2e3, "right": 0.0},
        inward_volumetric_flux={"bottom": 3e-9, "top": -1e-9},
        traction={"right": (-2e3, 1e3), "top": (0.0, -1e4)}, body_force_density=(0.0, -1.5e4),
        fluid_source_density=2e-10)
    Z = r.fluid_volume_per_depth
    flows = r.outward_volumetric_flow_rate_per_depth
    for n in range(1, len(times)):
        dt = times[n] - times[n - 1]
        a0, a1, a2 = (1.5, -2.0, 0.5) if (scheme == "bdf2" and n >= 2) else (1.0, -1.0, 0.0)
        total = -(a0 * Z[n] + a1 * Z[n - 1] + a2 * Z[max(n - 2, 0)]) / dt + r.fluid_source_rate_per_depth[n]
        summed = sum(v[n] for v in flows.values())
        assert abs(summed - total) <= 1e-12 * max(abs(total), max(abs(v[n]) for v in flows.values())), n
        forces = ([v[n] for v in r.reaction_force_per_depth.values()]
                  + [v[n] for v in r.applied_force_per_depth.values()] + [r.applied_body_force_per_depth[n]])
        assert np.max(np.abs(np.sum(forces, axis=0))) <= 1e-12 * np.max(np.sum(np.abs(forces), axis=0)), n
    assert flows["bottom"][1] == pytest.approx(-3e-9, rel=1e-12)


# -- G1, G2 --------------------------------------------------------------------------------------------------------

def _digest():
    mesh, r = column(8, 20, 0.2 * TC)
    h = hashlib.sha256()
    for name in ("displacement", "pore_pressure", "total_stress", "darcy_velocity", "fluid_balance_residual"):
        h.update(np.ascontiguousarray(getattr(r, name)).tobytes())
    return h.hexdigest()


def test_g1_determinism():
    first, second = _digest(), _digest()
    script = ("import sys; sys.path.insert(0, %r); import test_poroelasticity as t; print(t._digest())"
              % str(__import__("pathlib").Path(__file__).parent))
    fresh = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True).stdout.strip()
    assert first == second == fresh


def test_g2_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    base = dict(**TZ, time=[0.0, 1.0], prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0},
                prescribed_pore_pressure={"top": 0.0})
    with pytest.raises(ValueError, match="plane"):
        solve_poroelasticity(mesh, **base, plane="stress")
    with pytest.raises(TypeError):
        solve_poroelasticity(mesh, **{**base, "youngs_modulus": "10 MPa"})
    with pytest.raises(ValueError, match="biot_coefficient"):
        solve_poroelasticity(mesh, **{**base, "biot_coefficient": 1.2})
    with pytest.raises(ValueError, match="storage_coefficient"):
        solve_poroelasticity(mesh, **{**base, "storage_coefficient": -1.0})
    with pytest.raises(ValueError, match="poisson_ratio"):
        solve_poroelasticity(mesh, **{**base, "poisson_ratio": 0.5})
    with pytest.raises(ValueError, match="uniform"):
        solve_poroelasticity(mesh, **{**base, "time": [0.0, 1.0, 3.0]})
    with pytest.raises(ValueError, match="both"):
        solve_poroelasticity(mesh, **base, inward_volumetric_flux={"top": 1e-9})
    with pytest.raises(ValueError, match="traction"):
        solve_poroelasticity(mesh, **base, traction={"bottom": (0.0, -1.0)})
    with pytest.raises(ValueError, match="singular"):
        solve_poroelasticity(mesh, **{**base, "prescribed_displacement": {("bottom", 1): 0.0}})
    with pytest.raises(ValueError, match="prescribed_displacement"):
        solve_poroelasticity(mesh, **{**base, "prescribed_displacement": {("bottom", 2): 0.0}})
    with pytest.raises(ValueError, match="positive definite"):
        solve_poroelasticity(mesh, **{**base, "permeability": [[1e-12, 0.0], [0.0, 0.0]]})
    with pytest.raises(ValueError, match="two different"):
        solve_poroelasticity(mesh, **{**base, "prescribed_pore_pressure": {"top": 0.0, "left": 1.0}})


def test_tiny_graded_steps_equal_the_scaled_problem():
    # Review: the factor cache keys dt relatively; 1e-16 and 3e-16 s steps against time scaled by 1e16
    # (permeability scaled by 1e-16).
    mesh = rectangle_mesh(2 * H / 8, H, 2, 8)
    kw = dict(youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8,
              dynamic_viscosity=1e-3, time_integration="backward_euler",
              prescribed_displacement={("left", 0): 0.0, ("right", 0): 0.0, ("bottom", 0): 0.0, ("bottom", 1): 0.0},
              prescribed_pore_pressure={"top": 0.0}, traction={"top": (0.0, -SIGMA)})
    small = solve_poroelasticity(mesh, permeability=1e3, time=[0.0, 1e-16, 4e-16, 5e-16], **kw)   # c dt ~ h^2
    scaled = solve_poroelasticity(mesh, permeability=1e-13, time=[0.0, 1.0, 4.0, 5.0], **kw)
    assert not np.allclose(small.pore_pressure[2], small.pore_pressure[1], rtol=1e-6)
    assert np.max(np.abs(small.pore_pressure - scaled.pore_pressure)) <= 1e-12 * SIGMA
    assert np.max(np.abs(small.displacement - scaled.displacement)) <= 1e-12 * np.max(np.abs(scaled.displacement))


def test_shared_displacement_values_are_compared_relatively():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="two different"):
        solve_poroelasticity(mesh, **TZ, time=[0.0, 1.0], prescribed_pore_pressure={"top": 0.0},
                             prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 1.0e-9,
                                                      ("left", 0): 0.0, ("left", 1): 1.0005e-9})
