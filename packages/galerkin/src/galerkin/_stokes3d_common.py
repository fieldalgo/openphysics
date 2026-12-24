# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D Taylor-Hood Stokes system behind galerkin.stokes3d and galerkin.navier_stokes3d: quadrature, the
viscous and divergence matrices, loads, prescribed velocities, the shared input checks and the boundary summaries.

Package-private: both solvers import it so that neither reads the other's private names. Moved unchanged from
galerkin.stokes3d.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from . import _pressure_error, _stokes3d_adapter as adapter
from ._public import refuse_text
from ._stokes_common import rounded_mesh_hint
from ._tetra_materials import region_property
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES


def duffy(order):
    """Collapsed Gauss-Legendre rule on the unit tetrahedron: barycentric points (Q, 4) and weights (sum 1/6)."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1)/2, w/2
    a, b, c = np.meshgrid(g, g, g, indexing="ij")
    wa, wb, wc = np.meshgrid(w, w, w, indexing="ij")
    x = a
    y = (1 - a)*b
    z = (1 - a)*(1 - b)*c
    weight = (wa*wb*wc*(1 - a)**2*(1 - b)).ravel()
    bary = np.column_stack([1 - x.ravel() - y.ravel() - z.ravel(), x.ravel(), y.ravel(), z.ravel()])
    return bary, weight


def duffy2(order):
    """Collapsed Gauss-Legendre rule on the unit triangle: barycentric points (Q, 3) and weights (sum 1/2)."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1)/2, w/2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    x, y = a, (1 - a)*b
    weight = (wa*wb*(1 - a)).ravel()
    return np.column_stack([1 - x.ravel() - y.ravel(), x.ravel(), y.ravel()]), weight


VOLUME_POINTS, VOLUME_WEIGHTS = duffy(5)          # degree >= 7 with the Jacobian: loads and errors
GAUSS2 = (1 - 1/np.sqrt(5))/4 + np.eye(4)/np.sqrt(5)  # degree 2: the divergence coupling
FACE_POINTS, FACE_WEIGHTS = duffy2(6)


def tri6_basis(bary):
    """P2 values on a triangle (corners then edges 01, 12, 20) at barycentric points (Q, 3)."""
    start, end = TET10_EDGES[:3].T
    return np.column_stack((bary*(2*bary - 1), 4*bary[:, start]*bary[:, end]))


def field(value, points, name):
    """(Q, 3) values of a constant 3-vector or a callable of (Q, 3) points."""
    if callable(value):
        read = np.array(points, copy=True)
        read.setflags(write=False)
        out = np.asarray(value(read), dtype=float)
        out = np.broadcast_to(out, (len(points), 3)) if out.shape == (3,) else out
    else:
        out = np.broadcast_to(np.asarray(value, dtype=float), (len(points), 3))
    if out.shape != (len(points), 3) or not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must give finite (3,) vectors (or (n, 3) values of a callable)")
    return out


class Problem:
    def __init__(self, mesh, viscosity):
        self.mesh = mesh
        linear = mesh.linear_mesh
        self.nv, self.n2 = linear.num_nodes, mesh.num_nodes
        pairs = linear.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
        graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(self.nv,)*2)
        if connected_components(graph, directed=False)[0] != 1:
            raise ValueError("the mesh must be connected")
        self.gradients, self.volumes = adapter.geometry(linear)
        self.viscosity = viscosity
        self.A = adapter.viscous_matrix(mesh, self.gradients, self.volumes, viscosity)
        self.B = self._divergence()
        self.mean = np.bincount(linear.tets.ravel(), weights=np.repeat(self.volumes/4, 4), minlength=self.nv)

    def _divergence(self):
        """B[a, 3 n + i] = -int lambda_a d_i phi_n (P1 pressure rows, node-major velocity columns)."""
        tets = self.mesh.tets
        _, deriv = adapter.tet10_basis(GAUSS2)                                   # (4, 10, 4)
        grad = np.einsum("qnk,tki->tqni", deriv, self.gradients)                 # (T, 4, 10, 3)
        local = -np.einsum("q,qa,tqni,t->tani", np.full(4, 0.25), GAUSS2, grad, self.volumes)
        rows = np.broadcast_to(self.mesh.linear_mesh.tets[:, :, None, None], local.shape)
        cols = 3*tets[:, None, :, None] + np.arange(3)[None, None, None, :]
        cols = np.broadcast_to(cols, local.shape)
        return sp.csr_matrix((local.ravel(), (rows.ravel(), cols.ravel())), shape=(self.nv, 3*self.n2))

    def body_load(self, body):
        if body is None:
            return np.zeros(3*self.n2)
        values, _ = adapter.tet10_basis(VOLUME_POINTS)                           # (Q, 10)
        points = np.einsum("qk,tkd->tqd", VOLUME_POINTS, self.mesh.linear_mesh.nodes[self.mesh.linear_mesh.tets])
        force = field(body, points.reshape(-1, 3), "body_force_density").reshape(points.shape)
        local = np.einsum("q,qn,tqd,t->tnd", VOLUME_WEIGHTS, values, force, 6*self.volumes)
        out = np.zeros((self.n2, 3))
        np.add.at(out, self.mesh.tets, local)
        return out.ravel()

    def face_rule(self, faces):
        """Quadrature points (F, Q, 3), P2 values (Q, 6), area weights (F, Q) and unit normals (F, 3)."""
        nodes = self.mesh.nodes
        corners = nodes[faces[:, :3]]
        cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        area2 = np.linalg.norm(cross, axis=1)
        points = np.einsum("qk,fkd->fqd", FACE_POINTS, corners)
        return points, tri6_basis(FACE_POINTS), area2[:, None]*FACE_WEIGHTS[None, :], cross/area2[:, None]

    def traction_load(self, traction):
        out = np.zeros((self.n2, 3))
        if traction is None:
            return out.ravel()
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map exterior face tags to tractions (Pa)")
        for tag, value in traction.items():
            faces = self._faces(tag, "traction")
            points, values, weights, _ = self.face_rule(faces)
            t = field(value, points.reshape(-1, 3), f"traction on {tag!r}").reshape(points.shape)
            np.add.at(out, faces, np.einsum("fq,qn,fqd->fnd", weights, values, t))
        return out.ravel()

    def _faces(self, tag, name):
        if tag not in self.mesh.tagged_faces or not len(self.mesh.tagged_faces[tag]):
            raise ValueError(f"{name} tag {tag!r} is not a nonempty exterior face tag of the mesh")
        return np.asarray(self.mesh.tagged_faces[tag])

    def prescribe(self, prescribed):
        held = {}
        if prescribed is None:
            return held
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_velocity must map exterior face tags to velocities (m/s)")
        nodes = self.mesh.nodes
        for tag, value in prescribed.items():
            dofs = np.unique(self._faces(tag, "prescribed_velocity"))
            if callable(value):
                values = field(value, nodes[dofs], f"prescribed_velocity on {tag!r}")
                mask = np.ones(3, dtype=bool)
            else:
                if isinstance(value, (str, bytes)) or np.ndim(value) != 1 or len(value) != 3:
                    raise ValueError(f"prescribed_velocity on {tag!r} must be three components (None leaves one free)")
                mask = np.array([v is not None for v in value])
                if not mask.any():
                    raise ValueError(f"prescribed_velocity on {tag!r} leaves every component free")
                values = np.broadcast_to(np.array([0.0 if v is None else float(v) for v in value]), (len(dofs), 3))
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"prescribed_velocity on {tag!r} must be finite")
            scale = max(float(np.max(np.abs(values))), np.finfo(float).tiny)
            for dof, row in zip(dofs.tolist(), values):
                for i in np.flatnonzero(mask).tolist():
                    key = 3*dof + i
                    if key in held:
                        if abs(held[key] - row[i]) > 1e-12*max(scale, abs(held[key])):
                            raise ValueError(f"prescribed_velocity gives node {dof} (at {nodes[dof]}) two values of "
                                             f"component {i}")
                    else:
                        held[key] = float(row[i])
        return held

    def symmetry_planes(self, tags, held, taken):
        """(F, 6) P2 faces of the symmetry planes ``tags``; the velocity through them is added to ``held`` as zero.

        ``taken`` {argument name: {tag: value}} are the other velocity conditions, whose faces may not lie on a plane.
        """
        name = "velocity_symmetry"
        if not isinstance(tags, (tuple, list)) or not all(isinstance(tag, str) for tag in tags):
            raise ValueError(f"{name} must be a tuple of exterior face tags")
        if not len(tags):
            return np.zeros((0, 6), dtype=int)
        others = {argument: {tuple(face) for tag in (listed if isinstance(listed, Mapping) else ())
                             for face in np.sort(self._faces(tag, argument)[:, :3], axis=1).tolist()}
                  for argument, listed in taken.items()}
        scale, planes = max(map(abs, held.values()), default=0.0), []
        for tag in tags:
            faces = self._faces(tag, name)
            for argument, rows in others.items():
                if not rows.isdisjoint(map(tuple, np.sort(faces[:, :3], axis=1).tolist())):
                    raise ValueError(f"{name} {tag!r} has a face with a condition of {argument}: a symmetry plane has "
                                     "zero normal velocity and no tangential traction")
            normal = np.abs(self.face_rule(faces)[3])
            axis = np.argmax(normal, axis=1)
            if np.any(normal.max(axis=1) < 1-1e-12):
                raise ValueError(f"{name} {tag!r} must lie on planes normal to x, y or z")
            for node, i in {(node, i) for face, i in zip(faces.tolist(), axis.tolist()) for node in face}:
                if abs(held.get(3*node+i, 0.0)) > 1e-12*scale:
                    raise ValueError(f"prescribed_velocity crosses the symmetry plane {tag!r} at node {node} "
                                     f"(at {self.mesh.nodes[node]})")
                held[3*node+i] = 0.0
            planes.append(faces)
        return np.concatenate(planes)


def viscosity(mesh, value):
    refuse_text("dynamic_viscosity", value)
    linear = mesh.linear_mesh
    try:
        mu = region_property(linear, value, "dynamic_viscosity", positive=True)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    if not np.all(np.isfinite(mu)):
        raise ValueError("dynamic_viscosity must be finite")
    return mu


def boundary_flux(problem, faces, u):
    """(int u . n dS, int |u . n| dS) over P2 faces."""
    _, values, weights, normal = problem.face_rule(faces)
    vel = np.einsum("qn,fnd->fqd", values, u.reshape(-1, 3)[faces])
    un = np.einsum("fqd,fd->fq", vel, normal)
    return float(np.sum(weights*un)), float(np.sum(weights*np.abs(un)))


def net_flux(problem, faces, u):
    """The flux (m^3/s) of prescribed velocities through the whole boundary, or 0.0 if it is only rounding: within 1e-10 of
    int |u . n|, or within 4 eps times the root of the sum of squares over the faces of |u| |x| (longest edge). The
    second is what rounded coordinates let through a face that slides along itself, where int |u . n| is itself
    rounding (galerkin._stokes_common.Stokes.rounding_flux is the same in 2D)."""
    flux, scale = boundary_flux(problem, faces, u)
    if abs(flux) <= 1e-10*max(scale, np.finfo(float).tiny):
        return 0.0
    corners = problem.mesh.nodes[faces[:, :3]]
    speed = np.linalg.norm(u.reshape(-1, 3)[faces], axis=2).max(axis=1)
    reach = np.linalg.norm(corners, axis=2).max(axis=1)
    size = np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2).max(axis=1)
    return flux if abs(flux) > 4*np.finfo(float).eps*float(np.linalg.norm(speed*reach*size)) else 0.0


def net_flux_hint(problem, faces, u, flux):
    """galerkin._stokes_common.rounded_mesh_hint for the whole boundary's faces."""
    _, _, weights, _ = problem.face_rule(faces)
    speed = np.linalg.norm(u.reshape(-1, 3)[faces], axis=2).max(axis=1)
    return rounded_mesh_hint(flux, float(np.sum(speed*weights.sum(axis=1))))


def wall_shear(problem, faces, velocity, pressure):
    """Tangential part of -sigma n at each face centroid, from the tetrahedron that owns the face."""
    mesh = problem.mesh
    if not len(faces):
        return np.empty((0, 3))
    tets = np.asarray(mesh.linear_mesh.tets)
    vertices = np.asarray(faces)[:, :3]
    corners = mesh.nodes[vertices]
    cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals = cross/np.linalg.norm(cross, axis=1)[:, None]

    # the tetrahedra at the faces' nodes, and which of their faces is the asked one; a node off the faces has the last number
    own = np.unique(vertices)
    number = np.full(mesh.linear_mesh.num_nodes, len(own), dtype=np.int64)
    number[own] = np.arange(len(own))

    def key(triangles):
        a, b, c = np.sort(number[triangles], axis=1).T
        return (a*(len(own) + 1) + b)*(len(own) + 1) + c
    near = np.flatnonzero(np.sum(number[tets] < len(own), axis=1) >= 3)
    owned = np.concatenate([key(np.delete(tets[near], skip, axis=1)) for skip in range(4)])
    order = np.argsort(owned, kind="stable")
    wanted = key(vertices)
    at = np.searchsorted(owned[order], wanted, side="right") - 1
    if np.any(at < 0) or np.any(owned[order[np.maximum(at, 0)]] != wanted):
        raise KeyError("a face of no tetrahedron")
    skip, t = np.divmod(order[at], len(near))
    t = near[t]
    _, deriv = adapter.tet10_basis((1 - np.eye(4))/3)                                    # at the centroid of each face
    grad = np.matmul(deriv[skip], problem.gradients[t])                                  # (F, 10, 3)
    gradient = np.matmul(np.swapaxes(velocity[mesh.tets[t]], 1, 2), grad)                # du_i/dx_j
    p = np.mean(pressure[vertices], axis=1)
    stress = -p[:, None, None]*np.eye(3) + problem.viscosity[t][:, None, None]*(gradient + np.swapaxes(gradient, 1, 2))
    traction = -np.matmul(stress, normals[:, :, None])[:, :, 0]
    return traction - np.sum(traction*normals, axis=1)[:, None]*normals


def quadratic(mesh, caller):
    """The QuadraticMesh3D of a Mesh3D (lifted) or a QuadraticMesh3D; anything else is refused."""
    if isinstance(mesh, Mesh3D):
        return QuadraticMesh3D(mesh)
    if not isinstance(mesh, QuadraticMesh3D):
        raise TypeError(f"{caller} takes a galerkin.Mesh3D or a galerkin.QuadraticMesh3D")
    return mesh


TANGENTIAL_PART = 1e-3            # a free component c with |n_c| up to this lies in the face (as galerkin.rans)


def normal_velocity_held(mesh, keys, n2):
    """Whether the normal velocity is held on every exterior face: at each face's P2 nodes every component with a
    part |n_c| > TANGENTIAL_PART along the face normal n is prescribed. No traction then fixes the pressure, which
    needs the zero-mean gauge: slip walls (the normal component held, the tangential ones free) on every face as
    much as velocity prescribed everywhere. Until 2026-12-23 only the second counted, so a box with slip walls on
    every face had a pressure of arbitrary level."""
    linear = mesh.linear_mesh
    corners = linear.outward_boundary_faces()
    lifted = mesh.lift_faces(corners)
    nodes = np.asarray(linear.nodes, dtype=float)
    normal = np.cross(nodes[corners[:, 1]] - nodes[corners[:, 0]], nodes[corners[:, 2]] - nodes[corners[:, 0]])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    held = np.zeros(3 * n2, dtype=bool)
    held[keys] = True
    held = held.reshape(n2, 3)
    needed = np.abs(normal) > TANGENTIAL_PART                                     # (F, 3)
    return bool(np.all(held[lifted] | ~needed[:, None, :]))


class Setup:
    """The assembled Stokes problem with its prescribed velocities: ``u`` holds the prescribed values (zero
    elsewhere), ``keys`` the prescribed and ``free`` the free velocity components (node-major), ``enclosed`` whether
    the normal velocity is held on the whole boundary (zero-mean pressure; ``normal_velocity_held``), ``load`` the
    body and traction load, ``planes`` (F, 6) the faces on symmetry planes."""

    def __init__(self, mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
                 velocity_symmetry=()):
        problem = Problem(mesh, viscosity(mesh, dynamic_viscosity))
        held = problem.prescribe(prescribed_velocity)
        self.planes = problem.symmetry_planes(velocity_symmetry, held, {"prescribed_velocity": prescribed_velocity,
                                                                        "traction": traction})
        keys = np.array(sorted(held), dtype=int)
        counts = np.bincount(keys//3, minlength=problem.n2) if len(keys) else np.zeros(problem.n2, dtype=int)
        full = counts == 3
        linear_tets = mesh.linear_mesh.tets
        locked = np.flatnonzero(full[linear_tets].all(axis=1))
        if len(locked):
            raise ValueError(f"tetrahedron {int(locked[0])} has all four vertices on the fully prescribed velocity "
                             f"boundary ({len(locked)} such): a local loss of inf-sup stability; refine the mesh")
        load = problem.body_load(body_force_density) + problem.traction_load(traction)
        u = np.zeros(3*problem.n2)
        u[keys] = [held[k] for k in keys.tolist()]
        free = np.setdiff1d(np.arange(3*problem.n2), keys)
        exterior = mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces())
        if len({tuple(face) for face in np.sort(self.planes[:, :3], axis=1).tolist()}) == len(exterior):
            raise ValueError("velocity_symmetry covers the whole boundary: nothing holds the flow")
        enclosed = normal_velocity_held(mesh, keys, problem.n2)
        if enclosed:
            flux = net_flux(problem, exterior, u)
            if flux:
                raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                                 f"(it carries {flux:.3e} m^3/s): incompressible flow has nowhere to go"
                                 + net_flux_hint(problem, exterior, u, flux))
        self.problem, self.keys, self.u, self.free, self.enclosed, self.load = problem, keys, u, free, enclosed, load


def pressure_error(solver, problem, u, pressure, errors, stacklevel=2):
    """The estimated pressure error at the vertices (read-only) from the estimates ``errors`` (velocity, pressure), or None
    without one, after the warning they may call for."""
    if not errors:
        return None
    pressures = [dp for _du, dp in errors]
    mesh = problem.mesh
    _, deriv = adapter.tet10_basis(GAUSS2)
    grad = np.einsum("qnk,tki->tqni", deriv, problem.gradients)
    local = u.reshape(-1, 3)[mesh.tets]
    scales = _pressure_error.element_scales(local, np.einsum("tqni,tnc->tqci", grad, local), problem.viscosity)
    linear = mesh.linear_mesh
    found = _pressure_error.findings(pressure, pressures, linear.tets, linear.nodes, problem.volumes, *scales,
                                     *_pressure_error.regions_of(linear, len(linear.tets)))
    _pressure_error.warn(solver, found, stacklevel=stacklevel + 1)
    error = np.array(_pressure_error.largest(pressures))
    error.setflags(write=False)
    return error


def summaries(problem, mesh, u, pressure):
    """The velocity (n, 3), the flow rate and wall shear stress of every nonempty face tag, and the viscous
    dissipation u . A u."""
    velocity = u.reshape(-1, 3)
    flow, shear = {}, {}
    for tag, faces in mesh.tagged_faces.items():
        if len(faces):
            flow[tag], _ = boundary_flux(problem, np.asarray(faces), u)
            shear[tag] = wall_shear(problem, np.asarray(faces), velocity, pressure)
    return velocity, flow, shear, float(u @ (problem.A @ u))
