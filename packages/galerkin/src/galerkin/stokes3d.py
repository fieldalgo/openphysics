# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra.

Solves

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

on a conforming straight-sided tetrahedral mesh in metres, for the velocity u (m/s) and the pressure p (Pa),
as galerkin.stokes does in 2D. The symmetric-gradient form makes the natural condition the physical traction
sigma n = (-p I + 2 mu eps(u)) n. Velocity components are prescribed per face tag; a component given as None
stays free (its traction component natural), which gives slip walls on axis-aligned faces. With every
component prescribed on the whole boundary the pressure has a zero mean (one Lagrange multiplier) and a
non-zero net boundary flux is refused; any natural component fixes the pressure otherwise.

Taylor-Hood P2-P1 is the only element: equal-order P1-P1 fails the discrete inf-sup condition and is
refused, and so is a tetrahedron whose four vertices all carry a fully prescribed velocity (a local loss of
inf-sup stability). The P2 space is galerkin.QuadraticMesh3D's. The saddle-point system is solved by sparse
LU, refused above 300,000 unknowns. See docs/packages/galerkin/stokes3d.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from . import _stokes3d_adapter as adapter
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES

__all__ = ["Stokes3DResult", "solve_stokes_3d"]

MAX_UNKNOWNS = 300_000
MAX_ITERATIVE_UNKNOWNS = 3_000_000
_ORDERING = "COLAMD"
_REFINEMENT_STEPS = 2


def _duffy(order):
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


def _duffy2(order):
    """Collapsed Gauss-Legendre rule on the unit triangle: barycentric points (Q, 3) and weights (sum 1/2)."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1)/2, w/2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    x, y = a, (1 - a)*b
    weight = (wa*wb*(1 - a)).ravel()
    return np.column_stack([1 - x.ravel() - y.ravel(), x.ravel(), y.ravel()]), weight


_VOLUME_POINTS, _VOLUME_WEIGHTS = _duffy(5)          # degree >= 7 with the Jacobian: loads and errors
_GAUSS2 = (1 - 1/np.sqrt(5))/4 + np.eye(4)/np.sqrt(5)  # degree 2: the divergence coupling
_FACE_POINTS, _FACE_WEIGHTS = _duffy2(6)


def tri6_basis(bary):
    """P2 values on a triangle (corners then edges 01, 12, 20) at barycentric points (Q, 3)."""
    start, end = TET10_EDGES[:3].T
    return np.column_stack((bary*(2*bary - 1), 4*bary[:, start]*bary[:, end]))


@dataclass(frozen=True, eq=False)
class Stokes3DResult(ResultSurface):
    """A 3D Stokes solution.

    velocity (N + E, 3) m/s at the P2 nodes of ``mesh`` (vertices, then edge midpoints in the order of
    ``edges``); edges (E, 2), the vertex pairs of those midpoints; pressure (N,) Pa at the vertices;
    volumetric_flow_rate {tag: m^3/s}, the outward flux int u . n dS through each face tag;
    wall_shear_stress {tag: (F_tag, 3) Pa}, the tangential part of the traction -sigma n that the fluid exerts
    on the wall (n the fluid's outward normal) at the centroid of each face of the tag, in the order of
    mesh.tagged_faces[tag]; viscous_dissipation, int 2 mu eps(u):eps(u) in W. Arrays are read-only.
    """

    mesh: QuadraticMesh3D
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s",
                              "wall_shear_stress": "Pa", "viscous_dissipation": "W"})


def _field(value, points, name):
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


class _Problem:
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
        _, deriv = adapter.tet10_basis(_GAUSS2)                                   # (4, 10, 4)
        grad = np.einsum("qnk,tki->tqni", deriv, self.gradients)                 # (T, 4, 10, 3)
        local = -np.einsum("q,qa,tqni,t->tani", np.full(4, 0.25), _GAUSS2, grad, self.volumes)
        rows = np.broadcast_to(self.mesh.linear_mesh.tets[:, :, None, None], local.shape)
        cols = 3*tets[:, None, :, None] + np.arange(3)[None, None, None, :]
        cols = np.broadcast_to(cols, local.shape)
        return sp.csr_matrix((local.ravel(), (rows.ravel(), cols.ravel())), shape=(self.nv, 3*self.n2))

    def body_load(self, body):
        if body is None:
            return np.zeros(3*self.n2)
        values, _ = adapter.tet10_basis(_VOLUME_POINTS)                           # (Q, 10)
        points = np.einsum("qk,tkd->tqd", _VOLUME_POINTS, self.mesh.linear_mesh.nodes[self.mesh.linear_mesh.tets])
        force = _field(body, points.reshape(-1, 3), "body_force_density").reshape(points.shape)
        local = np.einsum("q,qn,tqd,t->tnd", _VOLUME_WEIGHTS, values, force, 6*self.volumes)
        out = np.zeros((self.n2, 3))
        np.add.at(out, self.mesh.tets, local)
        return out.ravel()

    def face_rule(self, faces):
        """Quadrature points (F, Q, 3), P2 values (Q, 6), area weights (F, Q) and unit normals (F, 3)."""
        nodes = self.mesh.nodes
        corners = nodes[faces[:, :3]]
        cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        area2 = np.linalg.norm(cross, axis=1)
        points = np.einsum("qk,fkd->fqd", _FACE_POINTS, corners)
        return points, tri6_basis(_FACE_POINTS), area2[:, None]*_FACE_WEIGHTS[None, :], cross/area2[:, None]

    def traction_load(self, traction):
        out = np.zeros((self.n2, 3))
        if traction is None:
            return out.ravel()
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map exterior face tags to tractions (Pa)")
        for tag, value in traction.items():
            faces = self._faces(tag, "traction")
            points, values, weights, _ = self.face_rule(faces)
            t = _field(value, points.reshape(-1, 3), f"traction on {tag!r}").reshape(points.shape)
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
                values = _field(value, nodes[dofs], f"prescribed_velocity on {tag!r}")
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


def _viscosity(mesh, value):
    refuse_text("dynamic_viscosity", value)
    linear = mesh.linear_mesh
    try:
        mu = region_property(linear, value, "dynamic_viscosity", positive=True)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    if not np.all(np.isfinite(mu)):
        raise ValueError("dynamic_viscosity must be finite")
    return mu


def solve_stokes_3d(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
                    element_order=2, solver="direct", relative_tolerance=1e-10) -> Stokes3DResult:
    """Steady Stokes flow on a Mesh3D (lifted to P2) or a QuadraticMesh3D, in SI.

    dynamic_viscosity: mu > 0 in Pa s, or {region: mu}.
    prescribed_velocity: {exterior face tag: (ux, uy, uz) in m/s, a component None to leave it free, or a
        callable of the (n, 3) node points returning (n, 3)}; it fixes every P2 node of the tag's faces.
    traction: {exterior face tag: (3,) Pa or a callable of (n, 3) points}; faces without data are stress free.
    body_force_density: (3,) N/m^3 or a callable of (n, 3) points.
    element_order: 2 (Taylor-Hood); anything else is refused.
    solver: "direct" (sparse LU, the default) or "minres" (block-preconditioned MINRES, for systems whose direct
        factor does not fit in memory; up to 3,000,000 unknowns). relative_tolerance: MINRES's stopping tolerance
        (0 < value < 1); the result is accepted when the recomputed residual ||b - K x|| <= 10 relative_tolerance
        ||b||, refused otherwise. Ignored by "direct".

    Returns a Stokes3DResult. Refuses: P1-P1, a tetrahedron whose four vertices carry a fully prescribed
    velocity, a non-zero net flux with every component prescribed on the whole boundary, more than 300,000
    unknowns (direct), a disconnected mesh, and text for a quantity (TypeError).
    """
    for name, value in (("dynamic_viscosity", dynamic_viscosity), ("prescribed_velocity", prescribed_velocity),
                        ("traction", traction), ("body_force_density", body_force_density)):
        if not callable(value):
            refuse_text(name, value)
    if element_order != 2 or isinstance(element_order, bool):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure): equal-order P1-P1 "
                         "fails the discrete inf-sup condition")
    if solver not in ("direct", "minres"):
        raise ValueError(f"solver must be 'direct' or 'minres', not {solver!r}")
    refuse_text("relative_tolerance", relative_tolerance)
    tolerance = float(relative_tolerance)
    if not 0 < tolerance < 1:
        raise ValueError("relative_tolerance must lie strictly between 0 and 1")
    if isinstance(mesh, Mesh3D):
        mesh = QuadraticMesh3D(mesh)
    elif not isinstance(mesh, QuadraticMesh3D):
        raise TypeError("solve_stokes_3d takes a galerkin.Mesh3D or a galerkin.QuadraticMesh3D")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "minres" and unknowns > MAX_ITERATIVE_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the iterative-solve limit of "
                         f"{MAX_ITERATIVE_UNKNOWNS}")
    problem = _Problem(mesh, _viscosity(mesh, dynamic_viscosity))
    held = problem.prescribe(prescribed_velocity)
    full = np.zeros(problem.n2, dtype=bool)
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
    exterior = np.unique(mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces()))
    enclosed = bool(np.all(full[exterior]))
    if enclosed:
        flux, scale = _boundary_flux(problem, mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces()), u)
        if abs(flux) > 1e-10*max(scale, np.finfo(float).tiny):
            raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                             f"(it carries {flux:.3e} m^3/s): incompressible flow has nowhere to go")
    A, B = problem.A, problem.B
    blocks = [[A[free][:, free], B[:, free].T], [B[:, free], None]]
    rhs = [(load - A @ u)[free], -(B @ u)]
    if solver == "minres":
        return _finish(problem, mesh, u, free, *_iterate(problem, mesh, blocks, rhs, free, enclosed, tolerance))
    if enclosed:
        c = sp.csr_matrix(problem.mean[None, :])
        blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
        rhs.append(np.zeros(1))
    system = sp.bmat(blocks, format="csc")
    b = np.concatenate(rhs)
    lu = splu(system, permc_spec=_ORDERING)
    x = lu.solve(b)
    for _ in range(_REFINEMENT_STEPS):
        x += lu.solve(b - system @ x)
    residual = system @ x - b
    scale = max(np.max(abs(system) @ np.abs(x) + np.abs(b)), np.finfo(float).tiny)
    if not np.all(np.isfinite(x)) or np.max(np.abs(residual)) > 1e-10*scale:
        raise ValueError("Stokes solve failed the normalized residual tolerance (singular or ill-conditioned)")
    u[free] = x[:len(free)]
    pressure = x[len(free):len(free) + problem.nv]
    velocity = u.reshape(-1, 3)
    flow, shear = {}, {}
    for tag, faces in mesh.tagged_faces.items():
        if len(faces):
            flow[tag], _ = _boundary_flux(problem, np.asarray(faces), u)
            shear[tag] = _wall_shear(problem, np.asarray(faces), velocity, pressure)
    dissipation = float(u @ (A @ u))
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return Stokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow), MappingProxyType(shear),
                          dissipation)


def _boundary_flux(problem, faces, u):
    """(int u . n dS, int |u . n| dS) over P2 faces."""
    _, values, weights, normal = problem.face_rule(faces)
    vel = np.einsum("qn,fnd->fqd", values, u.reshape(-1, 3)[faces])
    un = np.einsum("fqd,fd->fq", vel, normal)
    return float(np.sum(weights*un)), float(np.sum(weights*np.abs(un)))


def _wall_shear(problem, faces, velocity, pressure):
    """Tangential part of -sigma n at each face centroid, from the tetrahedron that owns the face."""
    mesh = problem.mesh
    tets = mesh.linear_mesh.tets
    owner = {}
    for t, tet in enumerate(tets):
        for skip in range(4):
            owner[tuple(sorted(np.delete(tet, skip).tolist()))] = t
    out = np.empty((len(faces), 3))
    corners = mesh.nodes[faces[:, :3]]
    cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals = cross/np.linalg.norm(cross, axis=1)[:, None]
    for f, face in enumerate(faces):
        t = owner[tuple(sorted(face[:3].tolist()))]
        bary = np.zeros((1, 4))
        for k, vertex in enumerate(tets[t]):
            if vertex in face[:3]:
                bary[0, k] = 1/3
        _, deriv = adapter.tet10_basis(bary)
        grad = deriv[0] @ problem.gradients[t]                                    # (10, 3)
        gradient = velocity[mesh.tets[t]].T @ grad                               # du_i/dx_j
        p = float(np.mean(pressure[[v for v in face[:3]]]))
        stress = -p*np.eye(3) + problem.viscosity[t]*(gradient + gradient.T)
        traction = -(stress @ normals[f])
        out[f] = traction - (traction @ normals[f])*normals[f]
    return out


def _iterate(problem, mesh, blocks, rhs, free, enclosed, tolerance):
    """MINRES on the saddle-point system; the zero-mean pressure shift when enclosed."""
    from . import _stokes3d_iterative as iterative
    system = sp.bmat(blocks, format="csr")
    b = np.concatenate(rhs)
    _, deriv = adapter.tet10_basis(_GAUSS2)
    stiffness = iterative.scalar_stiffness(mesh, problem.gradients, problem.volumes, problem.viscosity, deriv)
    lumped = np.bincount(mesh.linear_mesh.tets.ravel(), weights=np.repeat(problem.volumes/(4*problem.viscosity), 4),
                         minlength=problem.nv)
    x, iterations, residual, _ = iterative.solve(system, b, free, problem.n2, stiffness, lumped, tolerance)
    if not np.all(np.isfinite(x)) or residual > 10*tolerance:
        raise ValueError(f"MINRES stopped after {iterations} iterations at a relative residual of {residual:.3e}, "
                         f"above 10 relative_tolerance ({10*tolerance:.1e})")
    pressure = x[len(free):]
    if enclosed:
        pressure = pressure - (problem.mean @ pressure)/np.sum(problem.mean)
    return x[:len(free)], pressure


def _finish(problem, mesh, u, free, velocity_free, pressure):
    u[free] = velocity_free
    velocity = u.reshape(-1, 3)
    flow, shear = {}, {}
    for tag, faces in mesh.tagged_faces.items():
        if len(faces):
            flow[tag], _ = _boundary_flux(problem, np.asarray(faces), u)
            shear[tag] = _wall_shear(problem, np.asarray(faces), velocity, pressure)
    dissipation = float(u @ (problem.A @ u))
    pressure = np.array(pressure)
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return Stokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow), MappingProxyType(shear),
                          dissipation)
