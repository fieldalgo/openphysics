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
