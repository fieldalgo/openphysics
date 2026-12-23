# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and measures of the stabilised P1/P1 registration (criteria S1-S17) shared by the slow tests of
test_navier_stokes3d_p1.py and studies/navier_stokes3d_p1p1.py, for both elements (p1: element_order=1, th:
Taylor-Hood).

- M (manufactured) and B (Beltrami) of test_navier_stokes3d.py, with the registered errors (relative velocity L2,
  velocity H1 seminorm and pressure L2 on the collapsed 5 x 5 x 5 rule);
- D, the square duct of test_stokes3d.py (b = 1, fully developed, closed-form tractions at inlet and outlet);
- 3D-1Z, Schaefer-Turek's channel with a cylinder on published_benchmark_cases.st3_mesh;
- the registered lid-driven cube: speed 1 on the face y = 1 along x, zero on the lid's edges (the walls own those
  vertices), rho = 1, mu = 1 / Re, on the split_locked box (so that both elements use the same mesh);
- the S16 rescaling (lengths, density and speed times factors, the viscosity keeping Re).
"""
import numpy as np

import published_benchmark_cases as published
import test_navier_stokes3d as ns_cases
import test_stokes3d as cases
from galerkin import _stokes3d_adapter as adapter
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import _duffy

POINTS, WEIGHTS = _duffy(5)
CUBE_FACES = ("x0", "x1", "y0", "y1", "z0", "z1")
ORDER = {"p1": 1, "th": 2}


def errors(result, velocity, gradient, pressure):
    """Relative velocity L2, velocity H1-seminorm and pressure L2 errors of a P1/P1 or Taylor-Hood result."""
    mesh = result.mesh
    linear = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
    grads, volumes = adapter.geometry(linear)
    points = np.einsum("qk,tkd->tqd", POINTS, linear.nodes[linear.tets]).reshape(-1, 3)
    w = (WEIGHTS[None, :]*6*volumes[:, None]).ravel()
    if isinstance(mesh, QuadraticMesh3D):
        values, deriv = adapter.tet10_basis(POINTS)
        u_h = np.einsum("qn,tnd->tqd", values, result.velocity[mesh.tets]).reshape(-1, 3)
        g_h = np.einsum("qnk,tki,tnd->tqdi", deriv, grads, result.velocity[mesh.tets]).reshape(-1, 3, 3)
    else:
        u_h = np.einsum("qk,tkd->tqd", POINTS, result.velocity[mesh.tets]).reshape(-1, 3)
        g_h = np.repeat(np.einsum("tki,tkd->tdi", grads, result.velocity[mesh.tets]), len(WEIGHTS), axis=0)
    p_h = np.einsum("qk,tk->tq", POINTS, result.pressure[linear.tets]).ravel()
    u, g, p = velocity(points), gradient(points), pressure(points)

    def norm(a):
        return np.sqrt(np.sum(w*np.sum(a.reshape(len(w), -1)**2, axis=1)))

    return norm(u_h - u)/norm(u), norm(g_h - g)/norm(g), norm(p_h - p)/norm(p)


def unknowns(result):
    mesh = result.mesh
    if isinstance(mesh, QuadraticMesh3D):
        return 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    return 4*mesh.num_nodes


# -- cases: (mesh, keyword arguments, extra) ---------------------------------------------------------------

def manufactured(n, rho):
    velocity, gradient, pressure, force, traction_z1 = ns_cases.manufactured_ns(rho)
    kwargs = dict(mass_density=rho, dynamic_viscosity=1.0,
                  prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                  traction={"z1": traction_z1}, body_force_density=force)
    return cases.cube(n), kwargs, (velocity, gradient, pressure)


def beltrami(n, rho):
    velocity, gradient, pressure, force, traction_z1 = ns_cases.beltrami(rho)
    kwargs = dict(mass_density=rho, dynamic_viscosity=1.0,
                  prescribed_velocity={tag: velocity for tag in ns_cases.B_WALLS},
                  traction={"z1": traction_z1}, body_force_density=force)
    return ns_cases.beltrami_mesh(n), kwargs, (velocity, gradient, pressure)


def duct(n, rho=1.0):
    """The square duct (b = 1) of test_stokes3d.py: length L = 2, mu = 1, unit pressure gradient."""
    kwargs = dict(mass_density=rho, dynamic_viscosity=cases.MU, prescribed_velocity=cases.DUCT_WALLS,
                  traction=cases.duct_traction(1.0))
    return cases.duct_mesh(n, 1.0), kwargs, cases.duct_exact(1.0)


def st3(m):
    """Schaefer-Turek 3D-1Z (Re 20); extra: the vertices of the two pressure points."""
    mesh, front, rear = published.st3_mesh(m)
    kwargs = dict(mass_density=1.0, dynamic_viscosity=published.ST3_MU,
                  prescribed_velocity={"inlet": published._st3_inflow, "walls": (0.0, 0.0, 0.0),
                                       "cylinder": (0.0, 0.0, 0.0)})
    return mesh, kwargs, (front, rear)


def lid_speed(x):
    """The registered lid: 1 along x inside the face y = 1, 0 on its edges (where the walls hold 0)."""
    inside = (x[:, 0] > 0.0) & (x[:, 0] < 1.0) & (x[:, 2] > 0.0) & (x[:, 2] < 1.0)
    return np.column_stack([inside.astype(float), 0*x[:, 0], 0*x[:, 0]])


def cavity(reynolds, n):
    walls = {tag: lid_speed if tag == "y1" else (0.0, 0.0, 0.0) for tag in CUBE_FACES}
    mesh = cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), CUBE_FACES)
    return mesh, dict(mass_density=1.0, dynamic_viscosity=1.0/reynolds, prescribed_velocity=walls), None


def scaled(mesh, kwargs, length, density, speed):
    """The same problem with lengths times ``length``, density times ``density`` and speeds times ``speed``, the
    viscosity keeping Re: pressure and traction scale as density speed^2, the body force as that over length."""
    stress = density*speed**2

    def velocity_of(value):
        if callable(value):
            return lambda x: speed*np.asarray(value(x/length))
        return tuple(None if v is None else speed*v for v in value)

    out = dict(kwargs, mass_density=kwargs["mass_density"]*density,
               dynamic_viscosity=kwargs["dynamic_viscosity"]*density*speed*length,
               prescribed_velocity={t: velocity_of(v) for t, v in kwargs["prescribed_velocity"].items()})
    if kwargs.get("traction"):
        out["traction"] = {t: (lambda v: (lambda x: stress*np.asarray(v(x/length))) if callable(v)
                               else tuple(stress*np.asarray(v)))(v) for t, v in kwargs["traction"].items()}
    if kwargs.get("body_force_density") is not None:
        body = kwargs["body_force_density"]
        out["body_force_density"] = lambda x: stress/length*np.asarray(body(x/length))
    moved = Mesh3D(mesh.nodes*length, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                   tagged_faces=mesh.tagged_faces)
    return moved, out


# -- measures ------------------------------------------------------------------------------------------------

def velocity_at(result, points):
    """The velocity (P, 3) of a result at points inside its mesh, from a tetrahedron that contains each."""
    mesh = result.mesh
    quadratic = isinstance(mesh, QuadraticMesh3D)
    linear = mesh.linear_mesh if quadratic else mesh
    corners = linear.nodes[linear.tets]
    inverse = np.linalg.inv(np.swapaxes(corners[:, 1:] - corners[:, :1], 1, 2))
    out = []
    for p in np.asarray(points, dtype=float):
        st = np.einsum("tij,tj->ti", inverse, p - corners[:, 0])
        lam = np.column_stack([1 - st.sum(axis=1), st])
        t = int(np.argmax(lam.min(axis=1)))
        if lam[t].min() < -1e-10:
            raise ValueError(f"point {p} is outside the mesh")
        if quadratic:
            out.append(ns3d._tet10_values(lam[t][None, :])[0] @ result.velocity[mesh.tets[t]])
        else:
            out.append(lam[t] @ result.velocity[linear.tets[t]])
    return np.array(out)


def section_parts(result, axis, offset):
    """(net, positive, negative): the flow rate through the plane x[axis] = offset and the sums of the positive and
    of the negative contributions of its section triangles (each triangle's exact integral counted by its sign)."""
    mesh = result.mesh
    quadratic = isinstance(mesh, QuadraticMesh3D)
    linear = mesh.linear_mesh if quadratic else mesh
    owner, bary = ns3d._cut_triangles(linear.nodes[linear.tets, axis] - offset)
    corners = np.einsum("kvc,kcd->kvd", bary, linear.nodes[linear.tets[owner]])
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)/2
    midpoints = ((bary[:, [0, 1, 2]] + bary[:, [1, 2, 0]])/2).reshape(-1, 4)
    values = ns3d._tet10_values(midpoints) if quadratic else midpoints
    local = result.velocity[mesh.tets[owner], axis]
    flux = area*np.einsum("kqn,kn->kq", values.reshape(len(owner), 3, -1), local).mean(axis=1)
    return float(flux.sum()), float(flux[flux > 0].sum()), float(flux[flux < 0].sum())


def sign_changes(values, reference):
    """The number of sign changes of values - reference along a profile (exact zeros skipped)."""
    d = np.asarray(values) - np.asarray(reference)
    s = np.sign(d[d != 0])
    return int(np.count_nonzero(s[1:] != s[:-1]))
