# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases for the galerkin.fsi3d_transient tests (written before results).

- ``plug_column``: an elastic block (rho_s 1, E 1e3, nu 0.3, l = 0.1 m) clamped at its back, on rollers, pushing a
  fluid column (rho_f 1, L = 10 m) in a 1 x 1 m slip-walled duct with a traction-free outlet. The continuum
  solution is one-dimensional and undamped: (k l) tan(k l) = rho_s l / (rho_f L), f = 5.82967548 Hz.
- ``reduced_scheme``: the same time scheme on one degree of freedom (the block a spring M/l with a third of its mass
  at the face, the column's inertia through BDF2 of the BDF2 interface velocity, generalized-alpha with the fluid
  force mixed at n+1-alpha_f, consistent start).
- ``r6_box``: a wetted solid whose four sides are free next to no-slip walls and zero-velocity inlets, loaded by a
  uniform outlet pressure through the fluid at rest.
- ``cantilever``: a 1 x 0.1 x 0.1 m P2 cantilever of 10 x 2 x 2 Kuhn cells clamped at x = 0.
- ``still_plate``: a plate 1 x 0.1 m, 0.1 thick (one cell layer, 6 x 1 cells), under a fluid layer 0.5 m high (three
  layers), every side on rollers (the fluid slips there, the solid's normal displacement is zero), the fluid's top
  without data; E 1e4, nu 0.3, rho_f 1, mu 1e-4. ``still_plate_static`` is its discrete static shape in its first
  bending shape cos(pi x) (amplitude about 1e-4 m), ``still_plate_formula`` the thin-plate shape with its thickness
  strain (smooth, but not a static shape of the discretization); ``run_driven_plate`` the same plate held at both
  ends under a slip lid, pushed from rest by a traction on x = 0. Added with the stiffness-norm start on the tie and
  the energy check.
"""
import numpy as np
from scipy.optimize import brentq

import fsi3d_cases as c3
from galerkin import _fsi3d_common, fsi3d, fsi3d_transient as ft
from galerkin.hyperelasticity3d import StVenantKirchhoff, solve_hyperelastic_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

RHO_S, YOUNGS, NU, BLOCK = 1.0, 1.0e3, 0.3, 0.1
RHO_F, MU_F, COLUMN = 1.0, 0.047, 10.0
PRESSURE = 0.01
LAMBDA = YOUNGS * NU / ((1 + NU) * (1 - 2 * NU))
SHEAR = YOUNGS / (2 * (1 + NU))
CONSTRAINED = LAMBDA + 2 * SHEAR
CLOSED_FORM_HZ = 5.82967548
PLUG_FLOW = {"y0": (None, 0.0, None), "y1": (None, 0.0, None), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
PLUG_SUPPORTS = {"back": (0.0, 0.0, 0.0), "y0": (None, 0.0, None), "y1": (None, 0.0, None),
                 "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


def closed_form_hz():
    ratio = RHO_S * BLOCK / (RHO_F * COLUMN)
    kl = brentq(lambda x: x * np.tan(x) - ratio, 1e-6, 1.5)
    return kl * np.sqrt(CONSTRAINED / RHO_S) / BLOCK / (2 * np.pi)


def plug_column(level=1):
    """Mesh h1 (level 1): 4 cells in x over the solid, 10 over the fluid, 1 x 1 across; h2: 2 x 2 across, 20 over
    the fluid. Tags: back (x = -0.1), outlet (x = 10), y0, y1, z0, z1."""
    across = np.linspace(0.0, 1.0, level + 1)
    xs = np.concatenate([np.linspace(-BLOCK, 0.0, 5), np.linspace(0.0, COLUMN, 10 * level + 1)[1:]])
    tags = {(0, -BLOCK): "back", (0, COLUMN): "outlet", (1, 0.0): "y0", (1, 1.0): "y1", (2, 0.0): "z0",
            (2, 1.0): "z1"}
    return c3.tagged_box_mesh(xs, across, across, ((-BLOCK, 0.0), (-1.0, 2.0), (-1.0, 2.0)), tags, [])


def solid_quadratic(mesh):
    sub, _map = fsi3d.region_submesh_3d(mesh, "solid")
    return QuadraticMesh3D(sub)


def static_start(mesh, pressure=PRESSURE):
    """The solid's static displacement (N+E, 3) under the uniform pressure on its face x = 0 (a dead load)."""
    solid_q = solid_quadratic(mesh)
    held = _fsi3d_common.solid_constraints(solid_q, PLUG_SUPPORTS)
    result = solve_hyperelastic_3d(solid_q, youngs_modulus=YOUNGS, poisson_ratio=NU, prescribed_displacement=held,
                                   model=StVenantKirchhoff(), traction={"interface": (-pressure, 0.0, 0.0)},
                                   load_steps=1, relative_tolerance=1e-12)
    return np.asarray(result.displacement)


def run_plug(dt, steps, *, level=1, tied=False, start=None, **kw):
    mesh = plug_column(level)
    start = static_start(mesh) if start is None else start
    options = dict(coupling="iqn-ils", spectral_radius=0.8, consistent_start=True, restarts=2,
                   relative_tolerance=1e-6)
    options.update(kw)
    return ft.solve_transient_fsi_3d(mesh, mass_density=RHO_F, dynamic_viscosity=MU_F, prescribed_velocity=PLUG_FLOW,
                                     youngs_modulus=YOUNGS, poisson_ratio=NU, solid_mass_density=RHO_S,
                                     prescribed_displacement=PLUG_SUPPORTS, time=dt * np.arange(steps + 1),
                                     initial_displacement=start, straight_interface=tied, **options)


def face_nodes(result):
    """The solid's P2 nodes on the face x = 0."""
    x = np.asarray(result.solid_mesh.nodes)
    return np.flatnonzero(np.abs(x[:, 0]) < 1e-12)


def face_mean_x(result):
    """(S+1,) the mean x-displacement of the face's P2 nodes at every instant."""
    return np.asarray(result.solid_displacement)[:, face_nodes(result), 0].mean(axis=1)


def reduced_scheme(dt, steps, rho_inf=0.8):
    """(steps+1,) the face displacement over its start of the one-degree-of-freedom scheme, and its energy over E(0)."""
    am, af = (2 * rho_inf - 1) / (rho_inf + 1), rho_inf / (rho_inf + 1)
    g, b = 0.5 - am + af, 0.25 * (1 - am + af) ** 2
    K, ms, ma = CONSTRAINED / BLOCK, RHO_S * BLOCK / 3, RHO_F * COLUMN
    d, v, a, w, F, en = [1.0], 0.0, -K / (ma + ms), [0.0], [ma * K / (ma + ms)], [1.0]
    for k in range(steps):
        first = k == 0

        def pieces(d1):
            a1 = (d1 - d[-1] - dt * v - dt * dt * (0.5 - b) * a) / (b * dt * dt)
            v1 = v + dt * ((1 - g) * a + g * a1)
            w1 = (d1 - d[-1]) / dt if first else (3 * d1 - 4 * d[-1] + d[-2]) / (2 * dt)
            F1 = -ma * ((w1 - w[-1]) / dt if first else (3 * w1 - 4 * w[-1] + w[-2]) / (2 * dt))
            r = ms * ((1 - am) * a1 + am * a) + K * ((1 - af) * d1 + af * d[-1]) - ((1 - af) * F1 + af * F[-1])
            return r, a1, v1, w1, F1
        r0, r1 = pieces(0.0)[0], pieces(1.0)[0]
        d1 = -r0 / (r1 - r0)
        _, a, v, w1, F1 = pieces(d1)
        d.append(d1)
        w.append(w1)
        F.append(F1)
        en.append(d1 ** 2 + (ms * v ** 2 + ma * w1 ** 2) / K)
    return np.array(d), np.array(en)


def first_maxima_frequency(signal, dt):
    """1 / (t2 - t1) of the first two maxima of ``signal``, each refined by a parabola (the 2D M rule)."""
    s = np.asarray(signal)
    idx = [i for i in range(1, len(s) - 1) if s[i] >= s[i - 1] and s[i] > s[i + 1]]
    tm = [i * dt + 0.5 * dt * (s[i - 1] - s[i + 1]) / (s[i - 1] - 2 * s[i] + s[i + 1]) for i in idx[:2]]
    return 1.0 / (tm[1] - tm[0])


def coupled_energy(result):
    """(S+1,) E = 1/2 v^T M_s v + W_SVK(u) + 1/2 int rho_f |u_f|^2."""
    return (np.asarray(result.solid_kinetic_energy) + np.asarray(result.solid_strain_energy)
            + np.asarray(result.fluid_kinetic_energy))


def r6_box():
    """R6-s: solid (-0.1, 0) x (0, 1)^2 of 2 x 2 x 2 cells, fluid (0, 2) x (0, 1)^2 of 4 x 2 x 2; tags back, outlet,
    wall (y = 0, 1) and inlet (z = 0, 1)."""
    across = np.linspace(0.0, 1.0, 3)
    xs = np.concatenate([np.linspace(-0.1, 0.0, 3), np.linspace(0.0, 2.0, 5)[1:]])
    tags = {(0, -0.1): "back", (0, 2.0): "outlet", (1, 0.0): "wall", (1, 1.0): "wall", (2, 0.0): "inlet",
            (2, 1.0): "inlet"}
    return c3.tagged_box_mesh(xs, across, across, ((-0.1, 0.0), (-1.0, 2.0), (-1.0, 2.0)), tags, ["wall", "inlet"])


def r6_exact_load(mesh_fluid_nodes, fluid_interface_nodes, fluid_q, pressure):
    """The consistent P2 load (M, 3) of the uniform pressure on the face x = 0 at the fluid's interface nodes."""
    faces = np.asarray(fluid_q.tagged_faces["interface"])
    nodes = np.asarray(fluid_q.nodes)
    p = nodes[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    load = np.zeros((fluid_q.num_nodes, 3))
    np.add.at(load[:, 0], faces[:, 3:], np.repeat(-pressure * area / 3, 3).reshape(-1, 3))
    return load[fluid_interface_nodes]


def cantilever():
    """The P2 cantilever and its clamp {tag: displacement}: 1 x 0.1 x 0.1 m, 10 x 2 x 2 Kuhn cells."""
    from galerkin.mesh3d import Mesh3D
    nodes, tets = c3.kuhn_grid(np.linspace(0, 1, 11), np.linspace(0, 0.1, 3), np.linspace(0, 0.1, 3))
    tets = c3._orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    at = np.all(np.abs(nodes[faces][:, :, 0]) < 1e-12, axis=1)
    tagged = {"clamp": faces[at], "free": faces[~at]}
    return QuadraticMesh3D(Mesh3D(nodes, tets, tagged_faces=tagged)), {"clamp": (0.0, 0.0, 0.0)}


# --- the plate under still fluid (added with the stiffness-norm start on the tie) -----------------------------------
STILL = dict(length=1.0, plate=0.1, fluid=0.5, width=0.1, youngs=1e4, nu=0.3, rho_f=1.0, mu=1e-4)
STILL_FLOW = {"fx0": (0.0, None, None), "fx1": (0.0, None, None), "fy0": (None, 0.0, None), "fy1": (None, 0.0, None)}
STILL_SUPPORTS = {"sx0": (0.0, None, None), "sx1": (0.0, None, None), "sy0": (None, 0.0, None),
                  "sy1": (None, 0.0, None)}


def still_plate(cells=6, layers=1):
    """(Mesh3D with regions "solid" (z < 0.1) and "fluid", the solid region's QuadraticMesh3D): ``cells`` x 1 cells,
    ``layers`` solid layers (6 and 1 by default) and three fluid layers; a box face is tagged "s<name>" on the solid
    and "f<name>" on the fluid."""
    from galerkin.mesh3d import Mesh3D, box_mesh
    hs, hf = STILL["plate"], STILL["fluid"]
    box = box_mesh(STILL["length"], STILL["width"], hs + hf, cells, 1, layers + 3)
    z = np.concatenate([np.linspace(0, hs, layers + 1), hs + np.linspace(0, hf, 4)[1:]])
    nodes = np.asarray(box.nodes, dtype=float).copy()
    nodes[:, 2] = z[np.rint(nodes[:, 2] / (hs + hf) * (layers + 3)).astype(int)]
    tags = {}
    for name, faces in box.tagged_faces.items():
        faces = np.asarray(faces)
        upper = nodes[faces].mean(axis=1)[:, 2] > hs
        for prefix, keep in (("f", upper), ("s", ~upper)):
            if keep.any():
                tags[prefix + name] = faces[keep]
    regions = (nodes[box.tets].mean(axis=1)[:, 2] > hs).astype(int)
    mesh = Mesh3D(nodes, box.tets, tagged_faces=tags, regions=regions, region_names=["solid", "fluid"])
    solid, _map = fsi3d.region_submesh_3d(mesh, "solid")
    return mesh, QuadraticMesh3D(solid)


def _still_stepper(solid_q, rho_s, tied=False, mesh=None):
    held = _fsi3d_common.solid_constraints(solid_q, STILL_SUPPORTS)
    tie = None
    if tied:
        problem = ft._problem(mesh, prescribed_velocity=STILL_FLOW, youngs_modulus=STILL["youngs"],
                              poisson_ratio=STILL["nu"], mass_density=STILL["rho_f"], dynamic_viscosity=STILL["mu"],
                              prescribed_displacement=STILL_SUPPORTS, fluid_region="fluid", solid_region="solid",
                              coupling="iqn-ils", relative_tolerance=1e-6, iteration_limit=100,
                              mesh_stiffness="volume", traction=None)
        tie = (problem.interface.solid_midpoints, problem.interface.solid_vertices[problem.interface.ends])
    return ft._Dynamics(solid_q, STILL["youngs"], STILL["nu"], rho_s, 1.0, held, None, None, tie=tie)


def still_plate_static(solid_q, amplitude=1e-4):
    """The discrete static shape (N2, 3) under a cos(pi x) pressure on the plate's bottom, by the stepper's K0 (with
    1e-3 M_r for the free vertical shift, the mean vertical displacement of the bottom then removed)."""
    from scipy.sparse.linalg import splu
    s = _still_stepper(solid_q, 10.0)
    x = np.asarray(solid_q.nodes)
    area = np.zeros(len(x))
    for f in np.asarray(solid_q.tagged_faces["sz0"]):
        area[f[3:]] += np.linalg.norm(np.cross(x[f[1]] - x[f[0]], x[f[2]] - x[f[0]])) / 6
    load = np.zeros_like(x)
    load[:, 2] = area * np.cos(np.pi * x[:, 0])
    load[:, 2] -= area * load[:, 2].sum() / area.sum()
    u = (s.P @ splu((s.PT @ s.K0 @ s.P + 1e-3 * s.Mr).tocsc()).solve(s.PT @ load.ravel())).reshape(-1, 3)
    u[:, 2] -= np.average(u[:, 2], weights=area)
    return u * (amplitude / still_plate_amplitude(solid_q, u))


def still_plate_formula(solid_q, amplitude=1e-4):
    """The thin-plate shape w = A cos(pi x) with u_x = A pi sin(pi x) z and the thickness strain (z from mid-plane)."""
    x = np.asarray(solid_q.nodes)
    k, nu, z = np.pi, STILL["nu"], x[:, 2] - STILL["plate"] / 2
    u = np.zeros_like(x)
    u[:, 2] = amplitude * np.cos(k * x[:, 0]) * (1 - nu / (1 - nu) * k * k * z ** 2 / 2)
    u[:, 0] = amplitude * k * np.sin(k * x[:, 0]) * z
    return u


def still_plate_amplitude(solid_q, displacement):
    """2 mean(u_z cos(pi x)) over the solid's P2 nodes, for one displacement (N2, 3) or a series (S, N2, 3)."""
    c = np.cos(np.pi * np.asarray(solid_q.nodes)[:, 0])
    return 2 * np.mean(np.asarray(displacement)[..., 2] * c, axis=-1)


DRIVEN_FLOW = {"fy0": (None, 0.0, None), "fy1": (None, 0.0, None), "fz1": (None, None, 0.0)}
DRIVEN_SUPPORTS = {"sx0": (0.0, 0.0, 0.0), "sx1": (0.0, 0.0, 0.0), "sy0": (None, 0.0, None), "sy1": (None, 0.0, None)}


def run_driven_plate(mesh, dt, steps, *, push=1e-3, **kw):
    """The plate held at both ends, at rest, the fluid under a slip lid (mu 1e-3), pushed by a traction (push, 0, 0) Pa
    on x = 0 from time 0, x = 1 open; generalized-alpha 0.8."""
    def traction(points, t):
        return np.stack([np.full(len(points), push), 0 * points[:, 0], 0 * points[:, 0]], axis=1)
    return ft.solve_transient_fsi_3d(mesh, mass_density=STILL["rho_f"], dynamic_viscosity=1e-3,
                                     prescribed_velocity=DRIVEN_FLOW, traction={"fx0": traction},
                                     youngs_modulus=STILL["youngs"], poisson_ratio=STILL["nu"], solid_mass_density=10.0,
                                     prescribed_displacement=DRIVEN_SUPPORTS, time=dt * np.arange(steps + 1),
                                     spectral_radius=0.8, **kw)


def run_still_plate(mesh, start, steps, *, dt=0.02, rho_s=10.0, **kw):
    return ft.solve_transient_fsi_3d(mesh, mass_density=STILL["rho_f"], dynamic_viscosity=STILL["mu"],
                                     prescribed_velocity=STILL_FLOW, youngs_modulus=STILL["youngs"],
                                     poisson_ratio=STILL["nu"], solid_mass_density=rho_s,
                                     prescribed_displacement=STILL_SUPPORTS, time=dt * np.arange(steps + 1),
                                     initial_displacement=start, **kw)


INFLOW_FLOW = {"fy0": (None, 0.0, None), "fy1": (None, 0.0, None), "fz1": (None, None, 0.0)}


def run_inflow_plate(mesh, dt, steps, *, speed=1.0, mu=0.01, ramp=0.1, youngs=1e7, rho_s=1000.0, profile="sine", **kw):
    """The plate held at both ends under a channel: from rest, an inflow on x = 0 rising to ``speed`` over ``ramp`` s
    (a half sine across the fluid layer, "uniform", or "reverse": the half sine times cos(2 pi t)), slip sides and lid, x = 1 open; generalized-alpha 0.8."""
    hs, hf = STILL["plate"], STILL["fluid"]

    def inflow(points, t):
        z = (points[:, 2] - hs) / hf
        shape = np.minimum(1.0, 10 * z) if profile == "plug" else np.sin(np.pi * z)
        u = speed * shape * (min(1.0, t / ramp) if ramp > 0 else 1.0)
        if profile == "reverse":                         # falls from the ramp and reverses at t = 0.25 s
            u = u * np.cos(2 * np.pi * t)
        return np.stack([u, 0 * u, 0 * u], axis=1)
    return ft.solve_transient_fsi_3d(mesh, mass_density=STILL["rho_f"], dynamic_viscosity=mu,
                                     prescribed_velocity={"fx0": inflow, **INFLOW_FLOW}, youngs_modulus=youngs,
                                     poisson_ratio=STILL["nu"], solid_mass_density=rho_s,
                                     prescribed_displacement=DRIVEN_SUPPORTS, time=dt * np.arange(steps + 1),
                                     spectral_radius=0.8, **kw)


def excess_without_inflow(result):
    """The largest energy excess of a run with the inflow term left out (the balance before it was added)."""
    t = np.asarray(result.time)

    def cumulative(f):
        f = np.asarray(f, dtype=float)
        return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))])
    e = coupled_energy(result)
    load = cumulative(result.load_power)
    gained = e - e[0] + cumulative(result.viscous_dissipation) + cumulative(result.outflow_kinetic_flux) - load
    reference = np.maximum(e[0], cumulative(np.abs(result.load_power)))
    return float(np.max(np.where(reference > 0, gained / np.where(reference > 0, reference, 1.0), 0.0)))
