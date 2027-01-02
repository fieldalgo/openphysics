# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The force of a solved 3D flow on a wall (``galerkin.kernels.wall_force_3d``) and its use as the load of a solid
(``NodalLoad``), against closed forms. The thresholds were registered before the code."""
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin import _fluid_load3d as fluid_load
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.kernels import NodalLoad, wall_force_3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes3d import solve_stokes_3d

MU, RHO, G = 1e-3, 1000.0, 9.81
L, W, H = 4e-3, 2e-3, 1e-3
SPEED = 0.05                                     # the largest speed between the plates: Re = 50


def moment(mesh, force):
    return np.cross(np.asarray(mesh.nodes)[force.vertices], force.force).sum(axis=0)


def plates(model, outlet_pressure=7.0):
    """Developed flow between plates at z = 0 and z = H: what was solved, its arguments and the pressure of x."""
    mesh = box_mesh(L, W, H, 6, 3, 4, diagonals="alternating")
    gradient = 8 * MU * SPEED / H**2

    def velocity(x):
        z = x[:, 2] / H
        return np.column_stack([4 * SPEED * z * (1 - z), 0 * z, 0 * z])

    def outflow(x):
        return np.column_stack([np.full(len(x), -outlet_pressure), 0 * x[:, 0], MU * 4 * SPEED / H * (1 - 2 * x[:, 2] / H)])
    given = dict(dynamic_viscosity=MU, traction={"x1": outflow},
                 prescribed_velocity={"x0": velocity, "y0": (None, 0.0, None), "y1": (None, 0.0, None),
                                      "z0": (0.0, 0.0, 0.0), "z1": (0.0, 0.0, 0.0)})
    if model is solve_navier_stokes_3d:
        given["mass_density"] = RHO
    return model(mesh, **given), given, gradient, outlet_pressure


@pytest.mark.parametrize("model", [solve_stokes_3d, solve_navier_stokes_3d])
@pytest.mark.parametrize("wall, out", [("z0", -1.0), ("z1", 1.0)])
def test_p3_the_force_of_developed_flow_between_plates(model, wall, out):
    """P3: pressure and friction of plane Poiseuille flow on each plate, and the moment of the pressure."""
    flow, given, gradient, outlet = plates(model)
    found = wall_force_3d(flow, wall, **given)
    push, drag = (outlet + gradient * L / 2) * L * W, 4 * MU * SPEED / H * L * W
    assert np.allclose(found.force.sum(axis=0), [drag, 0.0, out * push], rtol=0, atol=1e-9 * push)
    assert np.allclose(found.pressure_force.sum(axis=0), [0.0, 0.0, out * push], rtol=0, atol=1e-9 * push)
    assert abs(found.force[:, 0].sum() / drag - 1) < 1e-9
    about_y = -out * W * (outlet * L**2 / 2 + gradient * L**3 / 6) + drag * (0.0 if wall == "z0" else H)
    assert abs(moment(flow.mesh.linear_mesh, found)[1] - about_y) < 1e-9 * push * L


def test_two_fluids_and_an_outlet_held_across_the_flow():
    """Two layers of different viscosity between plates, and an outlet that holds the velocity across it and gives the traction
    along it: each plate's drag is the closed form's, whose walls share nodes with both the inlet and the outlet."""
    from galerkin.mesh3d import Mesh3D
    mesh = box_mesh(L, W, H, 6, 3, 4, diagonals="alternating")
    upper = np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1)[:, 2] > H / 2
    mesh = Mesh3D(np.array(mesh.nodes), np.array(mesh.tets), regions=upper.astype(int), region_names=["thin", "thick"],
                  tagged_faces=mesh.tagged_faces)
    mu, gradient, outlet = {"thin": MU, "thick": 3 * MU}, 4e3, 7.0            # Pa s, Pa/m, Pa
    a = gradient * H / 2 * (1 / mu["thin"] + 3 / mu["thick"]) / (1 / mu["thin"] + 1 / mu["thick"]) / 2     # the shear stress at z = 0

    def velocity(x):
        z = x[:, 2]
        low = (a * z - gradient * z**2 / 2) / mu["thin"]
        high = (a * (z - H) - gradient * (z**2 - H**2) / 2) / mu["thick"]
        return np.column_stack([np.where(z <= H / 2, low, high), 0 * z, 0 * z])
    given = dict(dynamic_viscosity=mu, traction={"x1": (-outlet, 0.0, 0.0)},
                 prescribed_velocity={"x0": velocity, "x1": (None, 0.0, 0.0), "y0": (None, 0.0, None), "y1": (None, 0.0, None),
                                      "z0": (0.0, 0.0, 0.0), "z1": (0.0, 0.0, 0.0)})
    flow = solve_stokes_3d(mesh, **given)
    push = (outlet + gradient * L / 2) * L * W
    for wall, out, shear in (("z0", -1.0, a), ("z1", 1.0, gradient * H - a)):
        found = wall_force_3d(flow, wall, **given)
        assert np.allclose(found.force.sum(axis=0), [shear * L * W, 0.0, out * push], rtol=0, atol=1e-9 * push)
        assert abs(found.force[:, 0].sum() / (shear * L * W) - 1) < 1e-9
        # an error at the inlet and its opposite at the outlet leave the sum as it is, but not the moment
        about_y = -out * W * (outlet * L**2 / 2 + gradient * L**3 / 6) + shear * L * W * (0.0 if wall == "z0" else H)
        assert abs(moment(flow.mesh.linear_mesh, found)[1] - about_y) < 1e-9 * push * L


def still():
    """Water at rest under gravity in a box, open at the top."""
    mesh = box_mesh(L, W, H, 5, 3, 4)
    given = dict(dynamic_viscosity=MU, body_force_density=(0.0, 0.0, -RHO * G), traction={"z1": (0.0, 0.0, 0.0)},
                 prescribed_velocity={t: (0.0, 0.0, 0.0) for t in ("x0", "x1", "y0", "y1", "z0")})
    return given, mesh


def split_corners(mesh, held):
    """``mesh`` with every tetrahedron whose four vertices are held split at its centroid."""
    from galerkin.mesh3d import Mesh3D
    on = np.zeros(mesh.num_nodes, dtype=bool)
    for tag in held:
        on[np.asarray(mesh.tagged_faces[tag]).ravel()] = True
    nodes, tets = [*np.asarray(mesh.nodes)], []
    for t in np.asarray(mesh.tets):
        if on[t].all():
            nodes.append(np.asarray(mesh.nodes)[t].mean(axis=0))
            tets += [[len(nodes) - 1 if i == j else t[i] for i in range(4)] for j in range(4)]
        else:
            tets.append(list(t))
    return Mesh3D(np.array(nodes), np.array(tets), tagged_faces={k: np.array(v) for k, v in mesh.tagged_faces.items()})


@pytest.mark.parametrize("wall, normal, area, mean_depth", [("z0", (0, 0, -1), L * W, H), ("x1", (1, 0, 0), W * H, H / 2)])
def test_p2_water_at_rest_presses_by_its_depth(wall, normal, area, mean_depth):
    """P2: the floor and a side wall; each node's force is that of p = rho g (H - z) as a surface load of a solid."""
    given, mesh = still()
    flow = solve_stokes_3d(split_corners(mesh, given["prescribed_velocity"]), **given)
    found = wall_force_3d(flow, wall, **given)
    total = RHO * G * mean_depth * area
    assert np.allclose(found.force.sum(axis=0), total * np.array(normal), rtol=0, atol=1e-9 * total)
    # the same wall as the face of a solid: its load by galerkin's own rule for a traction that varies
    solid = box_mesh(L, W, H, 5, 3, 4)
    held = {(int(n), c): 0.0 for n in solid.boundary["x0"] for c in range(3)}
    opposite = solve_elasticity_3d(solid, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held,
                                   traction={wall: lambda x, n: RHO * G * (H - x[:, 2:3]) * n})
    nodal = np.zeros((solid.num_nodes, 3))
    nodal[found.vertices] = found.force
    mine = solve_elasticity_3d(solid, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held,
                               traction={wall: NodalLoad(nodal)})
    size = np.abs(opposite.displacement).max()
    assert size > 0 and np.abs(mine.displacement - opposite.displacement).max() < 1e-9 * size
    assert np.allclose(mine.reaction_force.sum(axis=0), -nodal.sum(axis=0), rtol=0, atol=1e-8 * total)


@pytest.mark.parametrize("case", ["the weight of water", "flow between plates"])
def test_t8_the_force_at_ten_node_faces_is_the_load_of_the_same_traction(case):
    """Each node's share, corners and midpoints, against galerkin's rule for a traction that varies over ten-node faces."""
    from galerkin._quadratic_bulk3d import applied_load
    if case == "the weight of water":
        given, mesh = still()
        mesh, wall = split_corners(mesh, given["prescribed_velocity"]), "x1"
        flow = solve_stokes_3d(mesh, **given)

        def traction(x, n):                                       # on the solid behind the wall, by the normal out of the water
            return RHO * G * (H - x[:, 2:3]) * n
    else:
        (flow, given, gradient, outlet), wall = plates(solve_navier_stokes_3d), "z0"

        def traction(x, n):
            return (outlet + gradient * (L - x[:, :1])) * n + np.array([4 * MU * SPEED / H, 0.0, 0.0])
    found, mesh = wall_force_3d(flow, wall, **given), flow.mesh
    want = applied_load(mesh, np.abs(mesh.linear_mesh.volumes()), None, {wall: traction})
    mine = np.zeros_like(want)
    mine[found.vertices] = found.corner_force
    index = {tuple(sorted(e)): mesh.linear_mesh.num_nodes + k for k, e in enumerate(np.asarray(mesh.edges).tolist())}
    mine[[index[tuple(sorted(e))] for e in found.ends.tolist()]] = found.midpoint_force
    assert np.abs(mine - want).max() <= 1e-9 * np.abs(want).max()


def test_a_nodal_load_acts_on_its_faces_only():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    held = {(int(n), c): 0.0 for n in mesh.boundary["z0"] for c in range(3)}
    for force in (np.ones((mesh.num_nodes, 3)), np.ones((3, 3)), np.full((mesh.num_nodes, 3), np.nan)):
        with pytest.raises(ValueError, match="a nodal load must be finite"):
            solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=held,
                                traction={"z1": NodalLoad(force)})


# -- P5: a block on the floor of a duct, a real flow driven by a pressure difference ---------------------------

BLOCK_MU, BLOCK_RHO, PUSH = 1e-3, 1000.0, 0.4                     # Pa over 6 mm: a largest Reynolds number of about 25


def block_in_duct(n):
    """Water through a duct 6 x 2 x 2 mm over a block 2 x 2 x 1 mm on its floor, ``n`` cells to a millimetre."""
    from galerkin.conjugate_heat3d import region_submesh_3d
    from galerkin.mesh3d import Mesh3D
    mesh = box_mesh(6e-3, 2e-3, 2e-3, 6 * n, 2 * n, 2 * n, diagonals="alternating")
    centre = np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1)
    solid = (centre[:, 0] > 2e-3) & (centre[:, 0] < 4e-3) & (centre[:, 2] < 1e-3)
    both = Mesh3D(mesh.nodes, mesh.tets, regions=solid.astype(int), region_names=["water", "block"], tagged_faces=mesh.tagged_faces)
    fluid = region_submesh_3d(both, "water")
    still_walls = ("interface", "y0", "y1", "z0", "z1")
    given = dict(dynamic_viscosity=BLOCK_MU, mass_density=BLOCK_RHO, body_force_density=(0.0, 0.0, -50.0),
                 prescribed_velocity={t: (0.0, 0.0, 0.0) for t in still_walls},
                 traction={"x0": (PUSH, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
    return solve_navier_stokes_3d(split_corners(fluid, still_walls), **given), given


def momentum_out(flow, rho):
    """int rho u (u . n) dS over the whole border of the fluid, by a rule of its own (degree 6, exact here)."""
    from galerkin._elasticity3d import outward_normals, triangle_symmetric_rule
    from galerkin._stokes3d_common import tri6_basis
    mesh = flow.mesh
    linear = mesh.linear_mesh
    border = np.asarray(mesh.lift_faces(linear.outward_boundary_faces()))
    bary, weight = triangle_symmetric_rule(6)
    p = np.asarray(linear.nodes)[border[:, :3]]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
    u = np.einsum("qa,fac->fqc", tri6_basis(bary), np.asarray(flow.velocity)[border])
    normal = outward_normals(np.asarray(linear.nodes), np.asarray(linear.tets), border[:, :3])
    return rho * np.einsum("f,q,fqc,fqd,fd->c", area, weight, u, u, normal)


def applied(flow, given):
    """The sum of the given tractions and of the body force on the fluid."""
    linear = flow.mesh.linear_mesh
    p = np.asarray(linear.nodes)
    total = np.abs(linear.volumes()).sum() * np.array(given["body_force_density"])
    for tag, t in given["traction"].items():
        f = p[np.asarray(linear.tagged_faces[tag])]
        total = total + np.linalg.norm(np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]), axis=1).sum() / 2 * np.array(t)
    return total


def test_p5a_the_forces_on_all_walls_are_the_momentum_balance():
    """P5a: the force on every wall together is what is applied to the water less the momentum it carries out. The flow's
    equations hold the momentum in the form rho (u . grad) u, so its divergence, not zero in a discrete flow, is counted."""
    flow, given = block_in_duct(2)
    found = total_on_walls(flow, given)
    want = applied(flow, given) - carried(flow, BLOCK_RHO)
    scale = max(np.abs(applied(flow, given)).max(), np.abs(found).max())
    assert np.abs(found - want).max() <= 1e-9 * scale


def total_on_walls(flow, given):
    """The whole wall as one face tag: no face beside it has a prescribed velocity."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    from galerkin.mesh3d import Mesh3D
    linear = flow.mesh.linear_mesh
    tagged = {t: np.array(f) for t, f in linear.tagged_faces.items() if t not in given["prescribed_velocity"]}
    tagged["walls"] = np.concatenate([np.asarray(linear.tagged_faces[t]) for t in given["prescribed_velocity"]])
    mesh = QuadraticMesh3D(Mesh3D(np.array(linear.nodes), np.array(linear.tets), tagged_faces=tagged))
    same = SimpleNamespace(mesh=mesh, velocity=flow.velocity, pressure=flow.pressure)       # the same flow with the other tag
    return wall_force_3d(same, "walls", **{**given, "prescribed_velocity": {"walls": (0.0, 0.0, 0.0)}}).force.sum(axis=0)


def carried(flow, rho):
    """int rho (u . grad) u dV by a rule of its own, exact for the P2 velocity (degree 5)."""
    from galerkin import _stokes3d_adapter as adapter
    from galerkin._stokes3d_common import duffy
    bary, weight = duffy(4)
    values, deriv = adapter.tet10_basis(bary)
    gradients, volumes = adapter.geometry(flow.mesh.linear_mesh)
    local = np.asarray(flow.velocity)[flow.mesh.tets]
    u = np.einsum("qn,tnc->tqc", values, local)
    du = np.einsum("qnk,tkj,tnc->tqcj", deriv, gradients, local)
    return rho * np.einsum("q,t,tqj,tqcj->c", weight, 6 * volumes, u, du)


@pytest.mark.slow
def test_p5b_the_force_on_the_block_is_the_balance_of_the_other_faces():
    """P5b: the force on the block against the balance of the stresses integrated over every other face."""
    from galerkin._fsi3d_common import wall_share
    gaps = []
    for n in (2, 3, 4):
        flow, given = block_in_duct(n)
        force = wall_force_3d(flow, "interface", **given).force.sum(axis=0)
        mesh = flow.mesh
        others = np.concatenate([np.asarray(f) for t, f in mesh.tagged_faces.items() if t != "interface"])
        stress = wall_share(mesh, np.asarray(flow.velocity), np.asarray(flow.pressure), BLOCK_MU, others,
                            np.ones((len(others), 3), dtype=bool)).sum(axis=0)
        volume = np.abs(mesh.linear_mesh.volumes()).sum()
        want = stress + volume * np.array(given["body_force_density"]) - momentum_out(flow, BLOCK_RHO)
        gaps.append(np.abs(force - want).max() / np.abs(force).max())
        print("P5b", n, force, want, gaps[-1], np.abs(flow.velocity).max(), (force[0] - want[0]) / force[0])
    assert gaps[0] > gaps[1] > gaps[2]
    assert gaps[2] <= 0.02


# -- P12: damaged on purpose -----------------------------------------------------------------------------------

def no_viscosity(patch):
    original = fluid_load.common.Problem

    def made(*args):
        problem = original(*args)
        problem.A = 0.0 * problem.A
        return problem
    patch.setattr(fluid_load, "common", SimpleNamespace(Problem=made, viscosity=fluid_load.common.viscosity))


def share_left_in(patch):
    patch.setattr(fluid_load._shared, "wall_share", lambda mesh, *rest: np.zeros((mesh.num_nodes, 3)))


def midpoints_dropped(patch):
    patch.setattr(fluid_load, "_to_vertices", lambda mesh, nodal: nodal[:mesh.linear_mesh.num_nodes])


@pytest.mark.parametrize("damage", [no_viscosity, share_left_in, midpoints_dropped])
def test_p12_a_damaged_force_is_caught(damage, monkeypatch):
    damage(monkeypatch)
    with pytest.raises(AssertionError):
        test_p3_the_force_of_developed_flow_between_plates(solve_stokes_3d, "z0", -1.0)
