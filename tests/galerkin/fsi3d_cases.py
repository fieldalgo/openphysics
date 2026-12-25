# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and cases for the galerkin.fsi3d tests (written before results).

- ``slab``: a 2D FSI1 mesh of fsi_cases extruded one layer by ``meshine.extrude`` and converted by
  ``galerkin.from_mesher`` (tags z0 and z1 on the front and back).
- ``plate_in_duct``: Richter's elastic plate in a duct, half domain (Th. Richter, CMAME 223-224 (2012) 28-42): duct
  (0, 1.5) x (0, 0.4) x (-0.4, 0), plate (0.4, 0.5) x (0, 0.2) x (-0.2, 0) clamped to the floor, symmetry on z = 0;
  structured hexahedra split into six tetrahedra (Kuhn), graded on each axis.
"""
from itertools import permutations

import numpy as np

import fsi_cases as fc
from galerkin import from_mesher
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D

DEPTH = 0.05
RHO, MU = 1000.0, 1.0                        # FSI1 fluid
FSI1_YOUNGS, FSI1_NU = fc.lame_to_youngs(0.5e6, 0.4), 0.4
RICHTER_RHO, RICHTER_MU = 1000.0, 1.0        # nu_f = 1e-3
RICHTER_YOUNGS, RICHTER_NU = fc.lame_to_youngs(5e5, 0.4), 0.4
RICHTER_POINT_A = (0.45, 0.15, -0.15)
RICHTER_REFERENCE = {"ux_A": 5.998e-5, "drag": 1.3325}   # the verification study's extrapolation (peak 0.2 m/s)


def slab(mesh2d, depth=DEPTH):
    """The 2D mesh extruded one layer of ``depth`` by meshine.extrude, as a galerkin Mesh3D."""
    from meshine import extrude
    from meshine.mesh import TriMesh
    footprint = TriMesh(np.asarray(mesh2d.nodes, dtype=float), np.asarray(mesh2d.triangles, dtype=np.int64),
                        np.asarray(mesh2d.regions, dtype=np.int64), list(mesh2d.region_names),
                        {k: np.asarray(v, dtype=np.int64) for k, v in mesh2d.boundary_edges.items()})
    return from_mesher(extrude(footprint, [0.0, depth]))


def slab_flow_conditions(mean_velocity):
    """FSI1's inflow, walls and cylinder in 3D, slip (u_z = 0) on the front and back."""
    profile = fc.inflow(mean_velocity)

    def inflow(points):
        u = np.asarray(profile(points[:, 0], points[:, 1]))[..., 0]
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "cylinder": (0.0, 0.0, 0.0),
            "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


SLAB_SOLID_SUPPORTS = {"cylinder": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


def kuhn_grid(xs, ys, zs):
    """(nodes, tets) of the tensor grid xs x ys x zs, every cell split into six tetrahedra (Kuhn)."""
    xs, ys, zs = (np.asarray(a, dtype=float) for a in (xs, ys, zs))
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    cells = nx * ny * nz
    tets = np.empty((6 * cells, 4), dtype=np.int64)
    for p, order in enumerate(permutations(range(3))):
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        for v, d in enumerate(step):
            tets[p * cells:(p + 1) * cells, v] = nid(I + d[0], J + d[1], K + d[2])
    return nodes, tets


def _orient(nodes, tets):
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    tets = tets.copy()
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    return tets


def _split_locked(nodes, tets, regions, fluid, locked):
    """Split every fluid tetrahedron whose four vertices are all ``locked`` (fully prescribed velocity) into four
    around its centroid: Taylor-Hood needs a vertex off that boundary. Faces are unchanged."""
    bad = np.flatnonzero((regions == fluid) & locked[tets].all(axis=1))
    if not len(bad):
        return nodes, tets, regions
    c = len(nodes) + np.arange(len(bad))
    t = tets[bad]
    new = np.concatenate([np.column_stack([t[:, 1], t[:, 2], t[:, 3], c]), np.column_stack([t[:, 0], t[:, 3], t[:, 2], c]),
                          np.column_stack([t[:, 0], t[:, 1], t[:, 3], c]), np.column_stack([t[:, 0], t[:, 2], t[:, 1], c])])
    keep = np.setdiff1d(np.arange(len(tets)), bad)
    nodes = np.vstack([nodes, nodes[t].mean(axis=1)])
    return nodes, np.concatenate([tets[keep], new]), np.concatenate([regions[keep], np.full(len(new), fluid)])


def tagged_box_mesh(xs, ys, zs, solid_box, plane_tags, full_tags):
    """A Mesh3D of the tensor grid with regions "fluid" and "solid" (cells inside ``solid_box`` ((x0, x1), (y0, y1),
    (z0, z1))) and every exterior face tagged by the plane it lies on: ``plane_tags`` {(axis, value): tag}.
    ``full_tags`` are the tags with a fully prescribed fluid velocity (with the interface, for the split)."""
    nodes, tets = kuhn_grid(xs, ys, zs)
    centre = nodes[tets].mean(axis=1)
    (x0, x1), (y0, y1), (z0, z1) = solid_box
    inside = ((centre[:, 0] > x0) & (centre[:, 0] < x1) & (centre[:, 1] > y0) & (centre[:, 1] < y1)
              & (centre[:, 2] > z0) & (centre[:, 2] < z1))
    regions = inside.astype(np.int64)                       # 0 fluid, 1 solid
    tets = _orient(nodes, tets)
    probe = Mesh3D(nodes, tets)
    faces = probe.outward_boundary_faces()
    tagged = {}
    for (axis, value), tag in plane_tags.items():
        on = np.all(np.abs(nodes[faces][:, :, axis] - value) <= 1e-12, axis=1)
        tagged.setdefault(tag, []).append(faces[on])
    tagged = {k: np.concatenate(v) for k, v in tagged.items()}
    locked = np.zeros(len(nodes), dtype=bool)
    for tag in full_tags:
        locked[tagged[tag].ravel()] = True
    shared = np.intersect1d(np.unique(tets[regions == 0]), np.unique(tets[regions == 1]))
    locked[shared] = True
    nodes, tets, regions = _split_locked(nodes, tets, regions, 0, locked)
    tets = _orient(nodes, tets)
    return Mesh3D(nodes, tets, regions=regions, region_names=["fluid", "solid"], tagged_faces=tagged)


def graded(lo, hi, fine_lo, fine_hi, fine, coarse):
    """Grid lines from lo to hi with spacing ``fine`` in [fine_lo, fine_hi] and ``coarse`` outside."""
    pieces = []
    if fine_lo > lo:
        pieces.append(np.linspace(lo, fine_lo, int(round((fine_lo - lo) / coarse)) + 1))
    pieces.append(np.linspace(fine_lo, fine_hi, int(round((fine_hi - fine_lo) / fine)) + 1))
    if hi > fine_hi:
        pieces.append(np.linspace(fine_hi, hi, int(round((hi - fine_hi) / coarse)) + 1))
    return np.unique(np.round(np.concatenate(pieces), 12))


def plate_in_duct(level):
    """Richter's half duct at level 1 (spacing 0.05 for x in [0.3, 0.7], y <= 0.3, z >= -0.3, 0.1 elsewhere) or a
    level halving it."""
    h = 0.05 / 2 ** (level - 1)
    H = 0.1 / 2 ** (level - 1)
    xs = graded(0.0, 1.5, 0.3, 0.7, h, H)
    ys = graded(0.0, 0.4, 0.0, 0.3, h, H)
    zs = graded(-0.4, 0.0, -0.3, 0.0, h, H)
    tags = {(0, 0.0): "inflow", (0, 1.5): "outflow", (1, 0.0): "wall", (1, 0.4): "wall", (2, -0.4): "wall",
            (2, 0.0): "symmetry"}
    return tagged_box_mesh(xs, ys, zs, ((0.4, 0.5), (0.0, 0.2), (-0.2, 0.0)), tags, ("inflow", "wall"))


def richter_flow_conditions(peak):
    """Bi-parabolic inflow peak y (0.4 - y) (0.4^2 - z^2) / (0.2^2 0.4^2) on the half z <= 0; walls no-slip;
    symmetry u_z = 0 on z = 0; the outflow traction free."""
    def inflow(points):
        y, z = points[:, 1], points[:, 2]
        u = peak * y * (0.4 - y) * (0.4 ** 2 - z ** 2) / (0.2 ** 2 * 0.4 ** 2)
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "symmetry": (None, None, 0.0)}


RICHTER_SOLID_SUPPORTS = {"wall": (0.0, 0.0, 0.0), "symmetry": (None, None, 0.0)}


def vertex_at(mesh, point):
    """The vertex of a (Quadratic)Mesh3D at ``point`` (within 1e-9 m)."""
    nodes = np.asarray(mesh.nodes)
    k = int(np.argmin(np.linalg.norm(nodes - np.asarray(point), axis=1)))
    if np.linalg.norm(nodes[k] - np.asarray(point)) > 1e-9:
        raise ValueError(f"no vertex at {point}")
    return k


def small_channel(nx=6, ny=3, nz=2):
    """A small duct (0, 0.6) x (0, 0.3) x (0, 0.1) with a solid block (0.2, 0.3) x (0, 0.1) x (0, 0.1) on its floor,
    for quick tests: tags inflow, outflow, wall (floor and ceiling), side (z = 0 and z = 0.1)."""
    xs = np.linspace(0.0, 0.6, nx + 1)
    ys = np.linspace(0.0, 0.3, ny + 1)
    zs = np.linspace(0.0, 0.1, nz + 1)
    tags = {(0, 0.0): "inflow", (0, 0.6): "outflow", (1, 0.0): "wall", (1, 0.3): "wall", (2, 0.0): "side",
            (2, 0.1): "side"}
    return tagged_box_mesh(xs, ys, zs, ((0.2, 0.3), (0.0, 0.1), (0.0, 0.1)), tags, ("inflow", "wall"))


def small_channel_conditions(mean=0.01):
    def inflow(points):
        y = points[:, 1]
        u = 6 * mean * y * (0.3 - y) / 0.3 ** 2
        return np.column_stack([u, np.zeros(len(points)), np.zeros(len(points))])
    return {"inflow": inflow, "wall": (0.0, 0.0, 0.0), "side": (None, None, 0.0)}


# ----------------------------------------------------------------------------- the slab gates (S, F, T)

def fsi1_2d(mesh2d):
    """u_x(A), u_y(A), drag and lift (per metre) of solve_fsi_steady_2d on the 2D mesh (FSI1)."""
    from galerkin.fsi import fluid_boundary_force, solve_fsi_steady_2d
    r = solve_fsi_steady_2d(mesh2d, mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=fc.flow_conditions(0.2),
                            youngs_modulus=FSI1_YOUNGS, poisson_ratio=FSI1_NU, prescribed_displacement={"cylinder": (0.0, 0.0)})
    a = r.solid.evaluate([fc.POINT_A])[0]
    f = fluid_boundary_force(r.flow, ("cylinder", "interface"), mass_density=RHO, dynamic_viscosity=MU)
    return {"ux_A": float(a[0]), "uy_A": float(a[1]), "drag": float(f[0]), "lift": float(f[1]),
            "iterations": len(r.coupling_history)}


def balance_checks(result, prescribed_velocity, supports, rho, mu, forces_on):
    """F1, F2, F3, F4 and T at a converged coupled state (relative numbers, see the registration)."""
    from galerkin import _navier_stokes3d_common as ns_common
    from galerkin import _stokes3d_common as common
    from galerkin import _fsi3d_common, fsi3d
    out = {}
    total = np.asarray(result.fluid_interface_force).sum(axis=0)
    out["F1"] = float(np.max(np.abs(np.asarray(result.interface_force).sum(axis=0) - total)) / np.linalg.norm(total))
    # F2: the solid's internal force equals the applied load on its free interface components, and the reactions
    # balance the total load, relative to the load norm
    solid_q = result.solid_mesh
    held = _fsi3d_common.solid_constraints(solid_q, supports)
    iface = np.unique(solid_q.tagged_faces["interface"])
    free = np.ones((solid_q.num_nodes, 3), dtype=bool)
    for (node, comp) in held:
        free[node, comp] = False
    residual = np.asarray(result.solid.residual_force)
    load = np.asarray(result.solid.applied_force)
    load_norm = float(np.linalg.norm(load))
    out["F2_interface"] = float(np.linalg.norm(residual[iface][free[iface]]) / load_norm)
    out["F2_reactions"] = float(np.linalg.norm(np.asarray(result.solid.reaction_force).sum(axis=0) + load.sum(axis=0))
                                / load_norm)
    # F3: the flow solver's own normalized residual at the coupled state
    flow = result.flow
    bc = dict(prescribed_velocity, interface=(0.0, 0.0, 0.0))
    setup = common.Setup(flow.mesh, mu, bc, None, None)
    system = ns_common.System(setup, ns_common.density(flow.mesh, rho))
    u = np.asarray(flow.velocity).ravel()
    out["F3"] = float(system.residual(u, np.asarray(flow.pressure), 0.0))
    # F4: the residual forces of every prescribed row sum to the convective integral, relative to the drag
    residual_f, convective = fsi3d._momentum_residual(flow.mesh, flow.velocity, flow.pressure, rho, mu)
    rows = residual_f.ravel()[setup.keys]
    sums = np.array([rows[setup.keys % 3 == i].sum() for i in range(3)])
    drag = fsi3d.fluid_boundary_force_3d(flow, forces_on, mass_density=rho, dynamic_viscosity=mu)[0]
    out["F4"] = float(np.max(np.abs(sums - convective)) / abs(drag))
    # the transfer: each fluid interface node and the solid node it loads lie at the same place
    fluid_q = QuadraticMesh3D(result.fluid_mesh)
    iface = _fsi3d_common.Interface(fluid_q, np.asarray(result.fluid_node_map), np.asarray(result.solid_node_map), solid_q)
    gap = np.linalg.norm(np.asarray(fluid_q.nodes)[iface.nodes] - np.asarray(solid_q.nodes)[iface.solid_nodes], axis=1)
    out["node_gap"] = float(np.max(gap))
    return out


def run_slab(mesh2d, *, depth=DEPTH, supports=None, reference=None, **kw):
    """The slab of ``mesh2d`` (S): the 3D coupled FSI1 against solve_fsi_steady_2d on the same footprint. Returns
    the 3D and 2D quantities, their relative differences, max |u_z| / max |u| of the fluid and the balance checks."""
    from galerkin import fsi3d
    supports = SLAB_SOLID_SUPPORTS if supports is None else supports
    mesh = slab(mesh2d, depth)
    bc = slab_flow_conditions(0.2)
    result = fsi3d.solve_fsi_steady_3d(mesh, mass_density=RHO, dynamic_viscosity=MU, prescribed_velocity=bc,
                                       youngs_modulus=FSI1_YOUNGS, poisson_ratio=FSI1_NU,
                                       prescribed_displacement=supports, **kw)
    solid_q = result.solid_mesh
    disp = np.asarray(result.solid.displacement)
    front = disp[vertex_at(solid_q, (fc.POINT_A[0], fc.POINT_A[1], 0.0))]
    back = disp[vertex_at(solid_q, (fc.POINT_A[0], fc.POINT_A[1], depth))]
    force = fsi3d.fluid_boundary_force_3d(result.flow, ("cylinder", "interface"), mass_density=RHO,
                                          dynamic_viscosity=MU) / depth
    v = np.asarray(result.flow.velocity)
    q3 = {"ux_A": float((front[0] + back[0]) / 2), "uy_A": float((front[1] + back[1]) / 2), "drag": float(force[0]),
          "lift": float(force[1]), "ux_A_front": float(front[0]), "ux_A_back": float(back[0]),
          "uy_A_front": float(front[1]), "uy_A_back": float(back[1]), "force_z_per_depth": float(force[2]),
          "uz_ratio": float(np.max(np.abs(v[:, 2])) / np.max(np.linalg.norm(v, axis=1))),
          "iterations": len(result.coupling_history), "history": list(result.coupling_history),
          "unknowns": int(3 * result.flow.mesh.num_nodes + result.flow.mesh.linear_mesh.num_nodes)}
    q2 = fsi1_2d(mesh2d) if reference is None else reference
    diff = {k: abs(q3[k] / q2[k] - 1) for k in ("ux_A", "uy_A", "drag", "lift")}
    checks = balance_checks(result, bc, supports, RHO, MU, ("cylinder", "interface"))
    return {"3d": q3, "2d": q2, "relative_difference": diff, "checks": checks}


# ----------------------------------------------------------------------------- the plate gates (B, F, R)

def fixed_point_change(result, mesh, **kw):
    """B-soft's fixed-point check: from the converged solid interface displacement, one more fluid solve on its
    mesh and one more solid solve; the relative change of the interface displacement."""
    from galerkin import fsi3d
    problem, _rest = fsi3d._prepare(mesh, **kw)
    d = np.asarray(result.solid.displacement)[problem.interface.solid_vertices]
    _flow, _f, _load, _s, out = problem.evaluate(d, result.flow, 0, [])
    return float(np.linalg.norm(out - d) / np.linalg.norm(out))


def largest_green_lagrange_strain(solid_result):
    H = np.asarray(solid_result.deformation_gradient) - np.eye(3)
    E = (H + np.swapaxes(H, -1, -2) + np.swapaxes(H, -1, -2) @ H) / 2
    return float(np.max(np.abs(np.linalg.eigvalsh(E))))


def run_plate(level, *, peak=0.2, youngs=RICHTER_YOUNGS, shear_scale=1.0, solver="direct", fixed_point=False,
              mesh=None, **kw):
    """Richter's plate (B) at ``level``: u_x(A) and the drag on the plate of the half domain, with the balance
    checks. ``shear_scale`` scales mu_s (B-soft: 1/100), keeping nu_s."""
    from galerkin import fsi3d
    mesh = plate_in_duct(level) if mesh is None else mesh
    bc = richter_flow_conditions(peak)
    args = dict(mass_density=RICHTER_RHO, dynamic_viscosity=RICHTER_MU, prescribed_velocity=bc,
                youngs_modulus=youngs * shear_scale, poisson_ratio=RICHTER_NU,
                prescribed_displacement=RICHTER_SOLID_SUPPORTS, solver=solver, **kw)
    result = fsi3d.solve_fsi_steady_3d(mesh, **args)
    disp = np.asarray(result.solid.displacement)
    a = disp[vertex_at(result.solid_mesh, RICHTER_POINT_A)]
    force = fsi3d.fluid_boundary_force_3d(result.flow, "interface", mass_density=RICHTER_RHO,
                                          dynamic_viscosity=RICHTER_MU)
    out = {"ux_A": float(a[0]), "u_A": [float(x) for x in a], "drag": float(force[0]),
           "force": [float(x) for x in force], "iterations": len(result.coupling_history),
           "history": list(result.coupling_history), "max_displacement": float(np.max(np.linalg.norm(disp, axis=1))),
           "max_displacement_per_thickness": float(np.max(np.linalg.norm(disp, axis=1)) / 0.1),
           "largest_green_lagrange_strain": largest_green_lagrange_strain(result.solid),
           "unknowns": int(3 * result.flow.mesh.num_nodes + result.flow.mesh.linear_mesh.num_nodes),
           "solver": solver}
    out["checks"] = balance_checks(result, bc, RICHTER_SOLID_SUPPORTS, RICHTER_RHO, RICHTER_MU, ("interface",))
    if fixed_point:
        out["fixed_point_change"] = fixed_point_change(result, mesh, **args)
    return out, result


def rigid_plate_force(level, peak=0.2, solver="direct"):
    """The force on the undeformed plate from solve_navier_stokes_3d on the fluid region (R)."""
    from galerkin import fsi3d
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    fluid, _fmap = fsi3d.region_submesh_3d(plate_in_duct(level), "fluid")
    bc = dict(richter_flow_conditions(peak), interface=(0.0, 0.0, 0.0))
    flow = solve_navier_stokes_3d(fluid, mass_density=RICHTER_RHO, dynamic_viscosity=RICHTER_MU,
                                  prescribed_velocity=bc, solver=solver)
    return fsi3d.fluid_boundary_force_3d(flow, "interface", mass_density=RICHTER_RHO, dynamic_viscosity=RICHTER_MU)


# ----------------------------------------------------------------------------- amendment 3: pressure-loaded cases

def pressure_cube(n=2):
    """Gate P: a unit solid cube (n^3 Kuhn cells) under a fluid box (0, 1)^2 x (1, 1.5); tags x0, x1, y0, y1 on the
    sides (both regions), bottom (z = 0, solid) and top (z = 1.5, fluid)."""
    xs = np.linspace(0.0, 1.0, n + 1)
    zs = np.concatenate([np.linspace(0.0, 1.0, n + 1), 1.0 + 0.5 * np.arange(1, max(1, n // 2) + 1) / max(1, n // 2)])
    tags = {(0, 0.0): "x0", (0, 1.0): "x1", (1, 0.0): "y0", (1, 1.0): "y1", (2, 0.0): "bottom", (2, 1.5): "top"}
    return tagged_box_mesh(xs, xs, zs, ((0.0, 1.0), (0.0, 1.0), (0.0, 1.0)), tags, ())


PRESSURE_SIDES = {"x0": (0.0, None, None), "x1": (0.0, None, None), "y0": (None, 0.0, None), "y1": (None, 0.0, None)}


def pressure_cube_closed_form(youngs, nu, p):
    """a - 1 of F = diag(1, 1, a) with a (lambda + 2 mu)(a^2 - 1)/2 = -p (St. Venant-Kirchhoff, confined)."""
    from scipy.optimize import brentq
    lam, mu = youngs * nu / ((1 + nu) * (1 - 2 * nu)), youngs / (2 * (1 + nu))
    a = brentq(lambda a: a * (lam + 2 * mu) * (a * a - 1) / 2 + p, 0.5, 1.0, xtol=1e-16, rtol=4 * np.finfo(float).eps)
    return a - 1.0


def run_pressure_cube(nu, *, n=2, youngs=1e6, p=10.0, **kw):
    """Gate P: (worst relative error of the interface vertices' u_z against the closed form, the result)."""
    from galerkin import fsi3d
    mesh = pressure_cube(n)
    result = fsi3d.solve_fsi_steady_3d(
        mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=PRESSURE_SIDES,
        traction={"top": (0.0, 0.0, -p)}, youngs_modulus=youngs, poisson_ratio=nu,
        prescribed_displacement=dict(PRESSURE_SIDES, bottom=(None, None, 0.0)), **kw)
    exact = pressure_cube_closed_form(youngs, nu, p)
    nv = result.solid_mesh.linear_mesh.num_nodes
    top = np.asarray(result.interface_nodes)
    top = top[top < nv]
    uz = np.asarray(result.solid.displacement)[top, 2]
    return float(np.max(np.abs(uz / exact - 1))), result


def compliant_layer_2d(nx=28, ny_fluid=4, ny_solid=2, length=1.0, height=0.1, thickness=0.1):
    """Gate C: a channel length x height over a solid layer of ``thickness``, structured right triangles; tags inflow,
    outflow, wall (top), base (solid bottom) and ends (solid sides)."""
    xs = np.linspace(0.0, length, nx + 1)
    ys = np.concatenate([np.linspace(-thickness, 0.0, ny_solid + 1), np.linspace(0.0, height, ny_fluid + 1)[1:]])
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nyp = len(ys)
    nid = lambda i, j: i * nyp + j                                                 # noqa: E731
    tri, reg = [], []
    for i in range(nx):
        for j in range(nyp - 1):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            tri += [[a, b, c], [a, c, d]]
            reg += [0 if ys[j] >= 0.0 else 1] * 2
    tri, reg = np.array(tri), np.array(reg)
    edges = {"inflow": [], "outflow": [], "wall": [], "base": [], "ends": []}
    for j in range(nyp - 1):
        side = "inflow" if ys[j] >= 0.0 else "ends"
        edges[side].append([nid(0, j), nid(0, j + 1)])
        edges["outflow" if side == "inflow" else "ends"].append([nid(nx, j), nid(nx, j + 1)])
    for i in range(nx):
        edges["wall"].append([nid(i, nyp - 1), nid(i + 1, nyp - 1)])
        edges["base"].append([nid(i, 0), nid(i + 1, 0)])
    return fc._galerkin_mesh(nodes, tri, reg, ["fluid", "solid"], {k: np.array(v) for k, v in edges.items()})


def _channel_profile(mean, height):
    return lambda y: 6.0 * mean * y * (height - y) / height ** 2


def run_compliant_layer(*, mean=0.01, youngs=1e4, nu=0.3, **kw):
    """Gate C: the slab of the compliant layer against solve_fsi_steady_2d on the same section; u_y at x = 0.5 on the
    interface, the largest |u_y| on the interface and the mean inflow pressure of both, and their differences."""
    from galerkin import fsi3d
    from galerkin.fsi import solve_fsi_steady_2d
    m2 = compliant_layer_2d()
    prof = _channel_profile(mean, 0.1)
    r2 = solve_fsi_steady_2d(m2, mass_density=1.0, dynamic_viscosity=1.0,
                             prescribed_velocity={"inflow": lambda x, y: np.stack([prof(y), 0 * y], axis=-1),
                                                  "wall": (0.0, 0.0)},
                             youngs_modulus=youngs, poisson_ratio=nu,
                             prescribed_displacement={"base": (0.0, 0.0), "ends": (0.0, 0.0)})
    mesh = slab(m2)
    bc = {"inflow": lambda pts: np.column_stack([prof(pts[:, 1]), 0 * pts[:, 1], 0 * pts[:, 1]]),
          "wall": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    r3 = fsi3d.solve_fsi_steady_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                                   youngs_modulus=youngs, poisson_ratio=nu,
                                   prescribed_displacement={"base": (0.0, 0.0, 0.0), "ends": (0.0, 0.0, 0.0),
                                                            "z0": (None, None, 0.0), "z1": (None, None, 0.0)}, **kw)
    # 2D: interface vertices of the solid (y = 0)
    s2 = r2.solid.mesh
    x2 = np.asarray(s2.nodes)
    on2 = np.flatnonzero(np.abs(x2[:, 1]) < 1e-12)
    u2 = np.asarray(r2.solid.displacement)[on2]
    mid2 = float(u2[np.argmin(np.abs(x2[on2, 0] - 0.5)), 1])
    f2 = r2.flow
    xf2 = np.asarray(f2.mesh.nodes)
    p2 = float(np.mean(np.asarray(f2.pressure)[np.abs(xf2[:, 0]) < 1e-12]))
    # 3D: the mean of the front and back interface vertices
    s3 = r3.solid_mesh
    x3 = np.asarray(s3.nodes)[:s3.linear_mesh.num_nodes]
    on3 = np.flatnonzero(np.abs(x3[:, 1]) < 1e-12)
    u3 = np.asarray(r3.solid.displacement)[on3]
    mid3 = float(np.mean(u3[np.abs(x3[on3, 0] - 0.5) < 1e-12, 1]))
    xf3 = np.asarray(r3.flow.mesh.linear_mesh.nodes)
    p3 = float(np.mean(np.asarray(r3.flow.pressure)[np.abs(xf3[:, 0]) < 1e-12]))
    q2 = {"uy_mid": mid2, "uy_max": float(np.max(np.abs(u2[:, 1]))), "inflow_pressure": p2}
    q3 = {"uy_mid": mid3, "uy_max": float(np.max(np.abs(u3[:, 1]))), "inflow_pressure": p3,
          "iterations": len(r3.coupling_history)}
    diff = {k: abs(q3[k] / q2[k] - 1) for k in ("uy_mid", "uy_max", "inflow_pressure")}
    return {"3d": q3, "2d": q2, "relative_difference": diff}


# ----------------------------------------------------------------------------- interface edge nodes (A, B, Q)

def plug_3d(n=2, scale=1.0):
    """Gate A: a fluid box (0, 3) x (0, 1) x (0, 3) (y up) over a solid plug (1, 2) x (-1, 0) x (1, 2) in its floor, the
    plug's top flush with the floor; n Kuhn cells per metre, every length times ``scale``. Tags: top (fluid, y = 1),
    floor (fluid, y = 0), side (fluid), plug_x and plug_z (the plug's sides normal to x and z), base (y = -1). The
    interface is the plug's top, and its boundary edges are shared with the fluid floor."""
    xs = np.linspace(0.0, 3.0, 3 * n + 1)
    ys = np.linspace(-1.0, 1.0, 2 * n + 1)
    nodes, tets = kuhn_grid(xs, ys, xs)
    c = nodes[tets].mean(axis=1)
    fluid = c[:, 1] > 0
    plug = (c[:, 1] < 0) & (c[:, 0] > 1) & (c[:, 0] < 2) & (c[:, 2] > 1) & (c[:, 2] < 2)
    keep = fluid | plug
    tets, regions = tets[keep], (~fluid[keep]).astype(np.int64)
    used = np.unique(tets)
    new = -np.ones(len(nodes), dtype=np.int64)
    new[used] = np.arange(len(used))
    nodes, tets = nodes[used], new[tets]
    tets = _orient(nodes, tets)
    locked = np.zeros(len(nodes), dtype=bool)
    locked[np.unique(tets[regions == 1])] = True                       # interface (and plug) vertices
    locked |= (np.abs(nodes[:, 1]) < 1e-12) | (np.abs(nodes[:, 0]) < 1e-12) | (np.abs(nodes[:, 0] - 3) < 1e-12) \
        | (np.abs(nodes[:, 2]) < 1e-12) | (np.abs(nodes[:, 2] - 3) < 1e-12)
    nodes, tets, regions = _split_locked(nodes, tets, regions, 0, locked)
    tets = _orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    p = nodes[faces]
    tag = np.empty(len(faces), dtype=object)
    on = lambda axis, value: np.all(np.abs(p[:, :, axis] - value) <= 1e-12, axis=1)   # noqa: E731
    below = np.all(p[:, :, 1] <= 1e-12, axis=1)
    tag[on(1, 1.0)] = "top"
    tag[on(1, 0.0)] = "floor"
    tag[on(1, -1.0)] = "base"
    tag[~below & (on(0, 0.0) | on(0, 3.0) | on(2, 0.0) | on(2, 3.0))] = "side"
    tag[below & ~on(1, 0.0) & ~on(1, -1.0) & (on(0, 1.0) | on(0, 2.0))] = "plug_x"
    tag[below & ~on(1, 0.0) & ~on(1, -1.0) & (on(2, 1.0) | on(2, 2.0))] = "plug_z"
    if any(t is None for t in tag):
        raise RuntimeError("an untagged exterior face")
    tagged = {t: faces[tag == t] for t in ("top", "floor", "side", "base", "plug_x", "plug_z")}
    return Mesh3D(nodes * scale, tets, regions=regions, region_names=["fluid", "solid"], tagged_faces=tagged)


PLUG_FLOW = {"floor": (0.0, 0.0, 0.0), "side": (0.0, 0.0, 0.0)}
PLUG_SUPPORTS = {"plug_x": (0.0, None, None), "plug_z": (None, None, 0.0), "base": (None, 0.0, None)}


def run_plug_3d(n=2, *, p=10.0, youngs=1e6, nu=0.3, scale=1.0, **kw):
    """Gate A: the load ratio -sum F_y / (p A), the interface vertices' u_y over the closed form (mean, edge max) and
    their worst relative error."""
    from galerkin import fsi3d
    mesh = plug_3d(n, scale)
    result = fsi3d.solve_fsi_steady_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=PLUG_FLOW,
                                       traction={"top": (0.0, -p, 0.0)}, youngs_modulus=youngs, poisson_ratio=nu,
                                       prescribed_displacement=PLUG_SUPPORTS, **kw)
    exact = pressure_cube_closed_form(youngs, nu, p) * scale
    solid_q = result.solid_mesh
    nv = solid_q.linear_mesh.num_nodes
    top = np.asarray(result.interface_nodes)
    top = top[top < nv]
    x = np.asarray(solid_q.nodes)[top] / scale
    edge = (np.abs(x[:, 0] - 1) < 1e-9) | (np.abs(x[:, 0] - 2) < 1e-9) | (np.abs(x[:, 2] - 1) < 1e-9) \
        | (np.abs(x[:, 2] - 2) < 1e-9)
    ratio = np.asarray(result.solid.displacement)[top, 1] / exact
    load = -float(np.asarray(result.interface_force)[:, 1].sum()) / (p * scale ** 2)
    return {"load_ratio": load, "mean_uy_ratio": float(ratio.mean()), "edge_max_uy_ratio": float(ratio[edge].max()),
            "worst_uy_error": float(np.max(np.abs(ratio - 1))), "iterations": len(result.coupling_history)}, result


def lubrication_layer(nx_points=2001, *, mean=0.01, mu=1.0, height=0.1, thickness=0.1, length=1.0, youngs=1e4,
                      nu=0.3):
    """1D lubrication over a layer in confined compression: dp/dx = -12 mu q / h^3, h = H + p t / M, p(L) = 0,
    M = lambda + 2 mu_s; returns (x, u_y = -p t / M)."""
    from scipy.integrate import solve_ivp
    lam, mus = youngs * nu / ((1 + nu) * (1 - 2 * nu)), youngs / (2 * (1 + nu))
    m = lam + 2 * mus
    q = mean * height
    x = np.linspace(length, 0.0, nx_points)
    sol = solve_ivp(lambda _x, p: -12 * mu * q / (height + p * thickness / m) ** 3, (length, 0.0), [0.0], t_eval=x,
                    rtol=1e-12, atol=1e-14)
    return x[::-1], -sol.y[0][::-1] * thickness / m


def run_roller_layer_3d(nx=28, *, ends=(0.0, None, None), outflow=None, youngs=1e4, **kw):
    """Gate B: gate C's slab with the layer's ends on rollers; max |u_y| of the interface vertices over the
    lubrication value at x = 0, u_y at x = 0.5 over lubrication, and the result."""
    from galerkin import fsi3d
    m2 = compliant_layer_2d(nx=nx)
    base = _channel_profile(0.01, 0.1)
    prof = lambda y: np.maximum(base(y), 0.0)          # noqa: E731  (zero below the floor, where the edge moves)
    bc = {"inflow": lambda pts: np.column_stack([prof(pts[:, 1]), 0 * pts[:, 1], 0 * pts[:, 1]]),
          "wall": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    if outflow is not None:
        bc["outflow"] = outflow
    supports = {"base": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    if ends is not None:
        supports["ends"] = ends
    result = fsi3d.solve_fsi_steady_3d(slab(m2), mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=bc,
                                       youngs_modulus=youngs, poisson_ratio=0.3, prescribed_displacement=supports, **kw)
    xl, ul = lubrication_layer(youngs=youngs)
    s3 = result.solid_mesh
    x3 = np.asarray(s3.nodes)[:s3.linear_mesh.num_nodes]
    on = np.flatnonzero(np.abs(x3[:, 1]) < 1e-12)
    u = np.asarray(result.solid.displacement)[on]
    mid = float(np.mean(u[np.abs(x3[on, 0] - 0.5) < 1e-12, 1]))
    return {"max_uy_ratio": float(np.max(np.abs(u[:, 1])) / abs(ul[0])),
            "mid_uy_ratio": mid / float(np.interp(0.5, xl, ul)),
            "inflow_pressure": float(np.mean(np.asarray(result.flow.pressure)[
                np.abs(np.asarray(result.flow.mesh.linear_mesh.nodes)[:, 0]) < 1e-12])),
            "iterations": len(result.coupling_history)}, result


def couette_poiseuille_channel(n=4):
    """Gate Q: a duct (0, 1) x (0, 0.25) x (0, 0.25) over a solid floor (0, 1) x (-0.25, 0) x (0, 0.25); tags inflow,
    outflow, lid (y = 0.25), z0, z1 (both regions), ends (the solid's x faces), base."""
    xs = np.linspace(0.0, 1.0, 4 * n + 1)
    ys = np.linspace(-0.25, 0.25, 2 * n + 1)
    zs = np.linspace(0.0, 0.25, n + 1)
    nodes, tets = kuhn_grid(xs, ys, zs)
    regions = (nodes[tets].mean(axis=1)[:, 1] < 0).astype(np.int64)
    tets = _orient(nodes, tets)
    locked = (np.abs(nodes[:, 1]) < 1e-12) | (np.abs(nodes[:, 1] - 0.25) < 1e-12) | (np.abs(nodes[:, 0]) < 1e-12)
    nodes, tets, regions = _split_locked(nodes, tets, regions, 0, locked)
    tets = _orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    p = nodes[faces]
    on = lambda axis, value: np.all(np.abs(p[:, :, axis] - value) <= 1e-12, axis=1)   # noqa: E731
    up = np.all(p[:, :, 1] >= -1e-12, axis=1)
    tagged = {"inflow": faces[on(0, 0.0) & up], "outflow": faces[on(0, 1.0) & up], "lid": faces[on(1, 0.25)],
              "z0": faces[on(2, 0.0)], "z1": faces[on(2, 0.25)], "ends": faces[(on(0, 0.0) | on(0, 1.0)) & ~up],
              "base": faces[on(1, -0.25)]}
    return Mesh3D(nodes, tets, regions=regions, region_names=["fluid", "solid"], tagged_faces=tagged)


#: gate Q: the duct's lid speed (m/s), the Poiseuille amplitude G (1/(m s)) and the fluid
Q_LID, Q_G, Q_RHO, Q_MU, Q_H = 0.1, 2.0, 1000.0, 0.01, 0.25


def q_velocity(points):
    y = points[:, 1]
    return np.column_stack([Q_LID * y / Q_H + Q_G * y * (Q_H - y), 0 * y, 0 * y])


def q_pressure(x):
    return 2 * Q_MU * Q_G * (1.0 - x)


def couette_poiseuille_load(n=2):
    """Gate Q: the fluid's interface P2 forces of the coupling for the exact Couette + Poiseuille flow of the duct
    against the consistent load of its exact traction on the interface (mu u'(0), -p(x), 0); (worst error over the
    largest exact nodal load at all interface nodes, the same at the nodes on no other face)."""
    from galerkin import fsi3d
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    mesh = couette_poiseuille_channel(n)

    def outflow(points):
        y = points[:, 1]
        return np.column_stack([0 * y, Q_MU * (Q_LID / Q_H + Q_G * (Q_H - 2 * y)), 0 * y])
    bc = {"inflow": q_velocity, "lid": (Q_LID, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    traction = {"outflow": outflow}
    problem, _rest = fsi3d._prepare(mesh, mass_density=Q_RHO, dynamic_viscosity=Q_MU, prescribed_velocity=bc,
                                    traction=traction, youngs_modulus=1e6, poisson_ratio=0.3,
                                    prescribed_displacement={"base": (0.0, 0.0, 0.0)})
    flow = solve_navier_stokes_3d(problem.fluid, mass_density=Q_RHO,
                                  dynamic_viscosity=Q_MU, prescribed_velocity=problem.velocity_bc, traction=traction)
    force = problem.fluid_force(flow, traction)
    fluid_q = QuadraticMesh3D(problem.fluid)
    wet = {"interface": lambda pts: np.column_stack([np.full(len(pts), Q_MU * (Q_LID / Q_H + Q_G * Q_H)),
                                                     -q_pressure(pts[:, 0]), 0 * pts[:, 0]])}
    exact = fsi3d._traction_load(fluid_q, wet)[problem.interface.nodes]
    scale = float(np.max(np.abs(exact)))
    err = np.max(np.abs(force - exact), axis=1) / scale
    nodes = problem.interface.nodes
    others = np.zeros(fluid_q.num_nodes, dtype=bool)
    for tag, faces in fluid_q.tagged_faces.items():
        if tag != "interface":
            others[np.asarray(faces).ravel()] = True
    inner = ~others[nodes]
    flow_error = float(np.max(np.abs(np.asarray(flow.velocity) - q_velocity(np.asarray(fluid_q.nodes)))))
    return {"worst_error": float(err.max()), "inner_error": float(err[inner].max()),
            "edge_error": float(err[~inner].max()), "flow_error": flow_error, "edge_nodes": int((~inner).sum())}


# ----------------------------------------------------------------------------- thin solids (locking)

def cell_length_over_thickness(nodes, tets):
    """Per tetrahedron: the square root of the ratio of the middle to the smallest eigenvalue of the second moment of
    its vertices about their centroid (fsi3d's measure of a thin cell; about h/t for the Kuhn cells of h x h x t)."""
    p = np.asarray(nodes, dtype=float)[np.asarray(tets)]
    c = p - p.mean(axis=1, keepdims=True)
    lam = np.linalg.eigvalsh(np.einsum("tki,tkj->tij", c, c))
    return np.sqrt(lam[:, 1] / lam[:, 0])


def clamped_plate(thickness, n, *, youngs=1e9, nu=0.3):
    """A clamped square plate L = 1 m of one layer of P2 tetrahedra (n x n x 1 Kuhn cells) under a uniform pressure
    q on its top (Kirchhoff centre deflection 1e-3 t): the centre deflection (mean of the top and bottom vertices) over
    Kirchhoff's 0.00126 q L^4 / D, h/t and the largest cell length over thickness of fsi3d's warning."""
    from galerkin.hyperelasticity3d import StVenantKirchhoff, solve_hyperelastic_3d
    xs = np.linspace(0.0, 1.0, n + 1)
    nodes, tets = kuhn_grid(xs, xs, [0.0, thickness])
    tets = _orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    p = nodes[faces]
    top = np.all(np.abs(p[:, :, 2] - thickness) < 1e-12, axis=1)
    side = np.all(np.abs(p[:, :, 0]) < 1e-12, axis=1) | np.all(np.abs(p[:, :, 0] - 1) < 1e-12, axis=1) \
        | np.all(np.abs(p[:, :, 1]) < 1e-12, axis=1) | np.all(np.abs(p[:, :, 1] - 1) < 1e-12, axis=1)
    mesh = Mesh3D(nodes, tets, tagged_faces={"top": faces[top], "side": faces[side], "bottom": faces[~top & ~side]})
    qmesh = QuadraticMesh3D(mesh)
    d = youngs * thickness ** 3 / (12 * (1 - nu ** 2))
    kirchhoff = 1e-3 * thickness
    q = kirchhoff * d / 0.00126
    held = {(int(k), c): 0.0 for k in np.unique(qmesh.tagged_faces["side"]) for c in range(3)}
    r = solve_hyperelastic_3d(qmesh, youngs_modulus=youngs, poisson_ratio=nu, prescribed_displacement=held,
                              model=StVenantKirchhoff(), traction={"top": (0.0, 0.0, -q)}, load_steps=1)
    centre = [vertex_at(qmesh, (0.5, 0.5, 0.0)), vertex_at(qmesh, (0.5, 0.5, thickness))]
    w = -float(np.mean(np.asarray(r.displacement)[centre, 2]))
    return {"thickness": thickness, "n": n, "h_over_t": 1.0 / n / thickness, "ratio": w / kirchhoff,
            "cell_ratio": float(np.max(cell_length_over_thickness(nodes, tets)))}


def thin_solid_channel():
    """The small duct with a solid 0.1 x 0.01 x 0.1 on its floor, cells 0.1 x 0.01 x 0.05 (cell length over thickness
    about 5 to 10)."""
    xs = np.linspace(0.0, 0.6, 7)
    ys = np.array([0.0, 0.01, 0.1, 0.2, 0.3])
    zs = np.linspace(0.0, 0.1, 3)
    tags = {(0, 0.0): "inflow", (0, 0.6): "outflow", (1, 0.0): "wall", (1, 0.3): "wall", (2, 0.0): "side",
            (2, 0.1): "side"}
    return tagged_box_mesh(xs, ys, zs, ((0.2, 0.3), (0.0, 0.01), (0.0, 0.1)), tags, ("inflow", "wall"))


def unpaired_channel():
    """The small duct with the nodes of the block's downstream face (x = 0.3) doubled for the solid: that face and the
    faces of the block's top next to it are not shared; both sides of them carry the tag "wet"."""
    mesh = small_channel()
    nodes, tets, regions = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets), np.asarray(mesh.regions)
    on = np.flatnonzero((np.abs(nodes[:, 0] - 0.3) < 1e-12) & (nodes[:, 1] <= 0.1 + 1e-12))
    new = len(nodes) + np.arange(len(on))
    remap = np.arange(len(nodes))
    remap[on] = new
    tets = tets.copy()
    tets[regions == 1] = remap[tets[regions == 1]]
    nodes = np.vstack([nodes, nodes[on]])
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    p = nodes[faces]
    tag = np.full(len(faces), "wet", dtype=object)
    for (axis, value), name in {(0, 0.0): "inflow", (0, 0.6): "outflow", (1, 0.0): "wall", (1, 0.3): "wall",
                                (2, 0.0): "side", (2, 0.1): "side"}.items():
        tag[np.all(np.abs(p[:, :, axis] - value) <= 1e-12, axis=1)] = name
    tagged = {t: faces[tag == t] for t in set(tag.tolist())}
    return Mesh3D(nodes, tets, regions=regions, region_names=["fluid", "solid"], tagged_faces=tagged)
