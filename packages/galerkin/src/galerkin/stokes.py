# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady Stokes flow on Taylor–Hood (P2 velocity, P1 pressure) triangles.

Solves, per metre of depth,

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

on a conforming triangle mesh in metres, for the velocity u (m/s) and the pressure p (Pa). The
symmetric-gradient form makes the natural boundary condition the physical traction
``sigma n = (-p I + 2 mu eps(u)) n``: a stress-free boundary is zero traction and a pressure
outlet is ``-p_out n``. Velocity is prescribed on Dirichlet tags; when no traction boundary is
the velocity is prescribed on the whole boundary the pressure is fixed by a zero mean (one
Lagrange multiplier); any natural (traction or stress-free) boundary fixes it otherwise. mu is a positive real
constant or a region table. See docs/packages/galerkin/stokes.md.

Taylor–Hood P2–P1 is the only element: an equal-order P1–P1 pair fails the discrete inf-sup
condition and is refused, and so is a triangle whose three vertices all carry prescribed
velocity (a local loss of inf-sup stability that leaves a spurious pressure mode). The P2 space,
its basis and the exact 6x6 product quadrature are those of galerkin's quadratic electrostatics.
NumPy only; the saddle-point system is solved by sparse LU.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["AxisymmetricStokesResult", "StokesResult", "solve_stokes"]

_EDGE_POINTS, _EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
_EDGE_POINTS, _EDGE_WEIGHTS = (_EDGE_POINTS + 1) / 2, _EDGE_WEIGHTS / 2
# axisymmetric (r, z) form: the hoop term 2 mu u_r v_r / r^2 (times the weight 2 pi r) is integrated by a 12 x 12
# Gauss-Duffy rule collapsed at each triangle's vertex of smallest r (registered: the 6 x 6 rule differs from 12 x 12
# by up to 4.3e-7, 12 x 12 from 24 x 24 by <= 1.1e-14). The three switches exist for the registered injection tests
# (each must break a criterion when turned off); they are always on otherwise.
_HOOP_RULE = 12
_HOOP_TERM = True               # the hoop term of the viscous form
_DIVERGENCE_R_TERM = True       # the -int q v_r term of b(v, q) (from d_r(r v_r) / r with the weight r)
_AXIS_CONDITION = True          # u_r = 0 at every velocity dof on the axis r = 0
_ORDERING = "COLAMD"            # SuperLU column ordering of the saddle-point system
_REFINEMENT_STEPS = 2           # iterative-refinement steps after the LU solve


@dataclass(frozen=True)
class StokesResult(ResultSurface):
    """A planar Stokes solution per metre of depth.

    Fields: velocity (N + E, 2) in m/s at the P2 degrees of freedom: the N mesh nodes, then
    the midpoint of every mesh edge in the order of ``edges``; edges (E, 2), the node pairs
    (low, high) of those midpoints; pressure (N,) in Pa at the nodes;
    volumetric_flow_rate_per_depth, {tag: m^2/s} the outward flux ``int u . n ds`` through every
    boundary edge tag; wall_shear_stress, {tag: (E_tag,) Pa} the shear the fluid exerts on the
    wall, the component of the wall traction ``-sigma n`` (n the fluid's outward normal) along each
    edge as listed in ``mesh.boundary_edges[tag]`` (from its first node to its second), at the
    edge midpoints in that order: with edges listed in +x, +mu du/dy on a lower wall and
    -mu du/dy on an upper one (the drag along +x);
    viscous_dissipation_per_depth, ``int 2 mu eps(u):eps(u)`` in W/m. Arrays are read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    viscous_dissipation_per_depth: float

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate_per_depth": "m^2/s", "wall_shear_stress": "Pa",
        "viscous_dissipation_per_depth": "W/m"})


@dataclass(frozen=True)
class AxisymmetricStokesResult(ResultSurface):
    """An axisymmetric Stokes solution over the full revolution, in (r, z) coordinates.

    Fields: velocity (N + E, 2) in m/s, (u_r, u_z) at the P2 degrees of freedom (the N nodes, then the midpoints
    of ``edges``); edges (E, 2); pressure (N,) in Pa at the nodes; volumetric_flow_rate {tag: m^3/s}, the outward
    flux ``int u . n 2 pi r ds`` through every boundary edge tag; wall_shear_stress {tag: (E_tag,) Pa}, as in
    StokesResult (the meridional component along each listed edge); viscous_dissipation, ``int 2 mu eps:eps 2 pi r``
    in W, the hoop strain u_r / r included; reaction_force {tag: N}, the axial (z) component of the consistent
    reaction at the tag's prescribed degrees of freedom summed over the revolution: the force the boundary exerts on
    the fluid, so the fluid's drag on a body held by that tag is its negative. Arrays are read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    reaction_force: dict

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "flow rates, powers and forces"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s", "wall_shear_stress": "Pa",
        "viscous_dissipation": "W", "reaction_force": "N"})


_COORDINATE_SYSTEMS = ("cartesian", "axisymmetric")


def _coordinate_system(value):
    if value not in _COORDINATE_SYSTEMS:
        raise ValueError(f"coordinate_system must be one of {_COORDINATE_SYSTEMS}, got {value!r}")
    return value == "axisymmetric"


# -- element integrals -----------------------------------------------------------------------

def _element_arrays(mesh, space):
    """Velocity gradient basis (T,Q,6,2), weights (T,Q), P1 values (Q,3), points (T,Q,2), P2 values (Q,6)."""
    grad, area, bary, weights, points = _p2._geometry(mesh)
    return _p2._basis_gradients(grad, bary), area[:, None] * weights[None, :], bary, points, _p2._basis(bary)


def _vector_field(value, x, y, name):
    """A constant 2-vector or a callback (x, y) -> (..., 2), evaluated at the points, as (..., 2) floats."""
    raw = value(x, y) if callable(value) else value
    if is_live(raw):
        raise TypeError(f"{name}: galerkin.stokes takes NumPy values only")
    array = np.asarray(raw)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real (two components)")
    array = np.broadcast_to(array.astype(float), np.shape(x) + (2,))
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


class _Stokes:
    def __init__(self, mesh, viscosity, prescribed, traction, force, axisymmetric=False):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        p, t, _area, _boundary, components, _labels = triangle_geometry(mesh)
        if components != 1:
            raise ValueError("the mesh must be connected")
        self.mesh, self.t = mesh, t
        self.space = _p2.space(mesh)
        n1, n2 = len(p), self.space.size
        self.n1, self.n2 = n1, n2
        mu = region_property(mesh, viscosity, "dynamic_viscosity", positive=True)
        self.mu = np.broadcast_to(np.asarray(mu, dtype=float), (len(t),)).copy()
        self.coords = np.concatenate([p, 0.5 * (p[self.space.edges[:, 0]] + p[self.space.edges[:, 1]])])
        self.axisymmetric = bool(axisymmetric)
        if self.axisymmetric and np.any(p[:, 0] < 0):
            raise ValueError("coordinate_system='axisymmetric' takes (r, z) coordinates with r >= 0; a node has r < 0")
        self.on_axis = (self.coords[:, 0] == 0.0) if self.axisymmetric else np.zeros(len(self.coords), dtype=bool)
        self._exterior()
        self.fixed = self._dirichlet(prescribed)
        self.traction = self._traction_tags(traction)
        self._assemble(force)

    # boundary -------------------------------------------------------------------------------
    def _exterior(self):
        """Exterior edges with the owning triangle's counterclockwise orientation."""
        t = self.t
        local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        key = np.sort(local, axis=1)
        _uniq, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        once = counts[inverse.ravel()] == 1
        self.exterior = local[once]                       # (B, 2) oriented a -> b, domain on the left
        self.exterior_key = {tuple(sorted(e)): tuple(e) for e in self.exterior.tolist()}

    def _edge_dof(self, a, b):
        return self.space.edge_dof[(min(a, b), max(a, b))]

    def _tag_edges(self, tag, name):
        mesh = self.mesh
        if tag in mesh.boundary_edges:
            edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            oriented = []
            for a, b in edges.tolist():
                key = (min(a, b), max(a, b))
                if key not in self.exterior_key:
                    raise ValueError(f"{name} tag {tag!r} holds an edge ({a}, {b}) that is not on the exterior boundary")
                oriented.append(self.exterior_key[key])
            return np.array(oriented, dtype=int).reshape(-1, 2)
        if tag in mesh.boundary:
            nodes = set(np.asarray(mesh.boundary[tag], dtype=int).tolist())
            return np.array([e for e in self.exterior.tolist() if e[0] in nodes and e[1] in nodes],
                            dtype=int).reshape(-1, 2)
        raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges or mesh.boundary")

    def _dirichlet(self, prescribed):
        held = {}
        if prescribed is None:
            prescribed = {}
        if not isinstance(prescribed, Mapping):
            raise ValueError("prescribed_velocity must map boundary tags to velocities (m/s)")
        for tag, value in prescribed.items():
            dofs = set()
            if tag in self.mesh.boundary and tag not in self.mesh.boundary_edges:
                dofs.update(np.asarray(self.mesh.boundary[tag], dtype=int).tolist())
            for a, b in self._tag_edges(tag, "prescribed_velocity").tolist():
                dofs.update((a, b, self._edge_dof(a, b)))
            dofs = np.array(sorted(dofs), dtype=int)
            if not len(dofs):
                raise ValueError(f"prescribed_velocity tag {tag!r} has no nodes")
            values = _vector_field(value, self.coords[dofs, 0], self.coords[dofs, 1], f"prescribed_velocity[{tag!r}]")
            speed = float(np.max(np.abs(values))) if len(values) else 0.0
            for dof, v in zip(dofs.tolist(), values):
                if dof in held:
                    # a point on two tags (a corner): the values must agree to 1e-12 of the larger of the two
                    # and of this tag's largest boundary speed; the first value is kept
                    scale = max(np.max(np.abs(held[dof])), np.max(np.abs(v)), speed)
                    if np.max(np.abs(held[dof] - v)) > 1e-12 * scale:
                        raise ValueError(f"prescribed_velocity gives degree of freedom {dof} (at {self.coords[dof]}) "
                                         "two different values")
                    continue
                held[dof] = v
        vertex_held = np.zeros(self.n1, dtype=bool)
        vertex_held[[d for d in held if d < self.n1]] = True
        if np.any(vertex_held[self.t].all(axis=1)):
            bad = int(np.flatnonzero(vertex_held[self.t].all(axis=1))[0])
            raise ValueError(f"triangle {bad} has all three vertices on the prescribed-velocity boundary: "
                             "Taylor–Hood loses inf-sup stability there (a spurious pressure mode); split or "
                             "flip it so every triangle has a vertex off that boundary")
        self.held = held
        self.axis_radial = np.zeros(0, dtype=int)
        if self.axisymmetric:
            for dof, v in held.items():
                if self.on_axis[dof] and abs(v[0]) > 1e-12 * max(np.max(np.abs(v)), np.finfo(float).tiny):
                    raise ValueError(f"prescribed_velocity gives u_r = {v[0]:.3e} on the axis at {self.coords[dof]}: "
                                     "the radial velocity vanishes on the axis r = 0")
            if _AXIS_CONDITION:
                self.axis_radial = np.array([d for d in np.flatnonzero(self.on_axis).tolist() if d not in held],
                                            dtype=int)
        return np.array(sorted(held), dtype=int)

    def _traction_tags(self, traction):
        if traction is None:
            return {}
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map boundary tags to tractions (Pa)")
        out = {}
        for tag, value in traction.items():
            edges = self._tag_edges(tag, "traction")
            if self.axisymmetric and np.any(self.on_axis[edges[:, 0]] & self.on_axis[edges[:, 1]]):
                raise ValueError(f"traction tag {tag!r} lies on the axis r = 0, which is not a boundary of the "
                                 "axisymmetric body")
            if not len(edges):
                raise ValueError(f"traction tag {tag!r} has no exterior edges")
            out[tag] = (edges, value)
        return out

    # assembly -------------------------------------------------------------------------------
    def _assemble(self, force):
        t, space = self.t, self.space
        gradients, weights, p1, points, p2 = _element_arrays(self.mesh, space)
        if self.axisymmetric:
            weights = weights * (2 * np.pi * points[..., 0])          # the measure 2 pi r dr dz
        self.gradients, self.weights, self.p1_values, self.points, self.p2_values = gradients, weights, p1, points, p2
        mu = self.mu
        # 2 mu eps(u):eps(v) = mu (grad u : grad v + grad u : grad v^T); blocks (c, d) of the 12 x 12 element matrix
        gg = np.einsum("tq,tqid,tqjd->tij", weights, gradients, gradients)
        blocks = {}
        for c in range(2):
            for d in range(2):
                cross = np.einsum("tq,tqi,tqj->tij", weights, gradients[..., d], gradients[..., c])
                blocks[c, d] = mu[:, None, None] * ((gg if c == d else 0.0) + cross)
        cells = space.cells
        rows, cols, vals = [], [], []
        for (c, d), block in blocks.items():
            rows.append((np.repeat(cells, 6, axis=1) + c * self.n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * self.n2).ravel())
            vals.append(block.ravel())
        if self.axisymmetric and _HOOP_TERM:
            rows.append((np.repeat(cells, 6, axis=1)).ravel())
            cols.append((np.tile(cells, (1, 6))).ravel())
            vals.append(self._hoop().ravel())
        n_u = 2 * self.n2
        self.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (n_u, n_u))
        # B[q, (d, i)] = -int psi_q dphi_i/dx_d
        brows, bcols, bvals = [], [], []
        for d in range(2):
            block = -np.einsum("tq,qa,tqi->tai", weights, p1, gradients[..., d])
            brows.append(np.repeat(t, 6, axis=1).ravel())
            bcols.append((np.tile(cells, (1, 3)) + d * self.n2).ravel())
            bvals.append(block.ravel())
        if self.axisymmetric and _DIVERGENCE_R_TERM:          # -int q v_r 2 pi dr dz: the weight r of (1/r) d_r(r v_r)
            plain = weights / (2 * np.pi * points[..., 0]) * 2 * np.pi
            block = -np.einsum("tq,qa,qi->tai", plain, p1, p2)
            brows.append(np.repeat(t, 6, axis=1).ravel())
            bcols.append(np.tile(cells, (1, 3)).ravel())
            bvals.append(block.ravel())
        self.B = sp.csr_matrix((np.concatenate(bvals), (np.concatenate(brows), np.concatenate(bcols))), (self.n1, n_u))
        if self.axisymmetric:                                  # int psi_q 2 pi r: not a third of the weighted area
            self.mean = np.bincount(t.ravel(), weights=np.einsum("tq,qa->ta", weights, p1).ravel(), minlength=self.n1)
        else:
            self.mean = np.bincount(t.ravel(), weights=np.repeat(weights.sum(axis=1) / 3.0, 3), minlength=self.n1)
        # loads
        load = np.zeros(n_u)
        if force is not None:
            f = _vector_field(force, points[..., 0], points[..., 1], "body_force_density")    # (T, Q, 2)
            for d in range(2):
                local = np.einsum("tq,qi,tq->ti", weights, p2, f[..., d])
                load += np.bincount((cells + d * self.n2).ravel(), weights=local.ravel(), minlength=n_u)
        for tag, (edges, value) in self.traction.items():
            load += self._edge_load(edges, value, f"traction[{tag!r}]")
        self.load = load

    def _hoop_rule(self):
        """The hoop rule's barycentrics (T, Q, 3) on the triangle's local vertices, the reference weights (Q,) and
        twice the areas (T,). Each triangle's vertices are sorted by (r, z) ascending (r first, ties by smaller z)
        into v0, v1, v2; with s, t the 12-point Gauss-Legendre nodes on [0, 1] (s outer, t inner), the point is
        (1 - s) v0 + s (1 - t) v1 + s t v2 and the weight w_s w_t s (times 2A): a Duffy rule collapsed at v0."""
        g, w = np.polynomial.legendre.leggauss(_HOOP_RULE)
        g, w = (g + 1) / 2, w / 2
        s_, t_ = np.meshgrid(g, g, indexing="ij")
        ws, wt = np.meshgrid(w, w, indexing="ij")
        s_, t_ = s_.ravel(), t_.ravel()
        weight = (ws * wt).ravel() * s_                                    # Duffy Jacobian factor s (times 2 area)
        rotated = np.stack([1 - s_, s_ * (1 - t_), s_ * t_], axis=1)      # barycentrics on (v0, v1, v2)
        tri = np.asarray(self.mesh.triangles)
        p = self.mesh.nodes[tri]                                           # (T, 3, 2)
        order = np.lexsort((p[:, :, 1], p[:, :, 0]), axis=1)               # local index of v0, v1, v2
        bary = np.zeros((len(tri), len(weight), 3))
        for k in range(3):
            np.put_along_axis(bary, np.broadcast_to(order[:, None, k:k + 1], (len(tri), len(weight), 1)),
                              rotated[None, :, k:k + 1].repeat(len(tri), axis=0), axis=2)
        d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        area2 = np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
        return bary, weight, area2

    def _hoop(self):
        """(T, 6, 6) element matrices of the hoop term 2 mu int N_i N_j / r^2 2 pi r dr dz = 4 pi mu int N_i N_j / r,
        by the Gauss-Duffy rule of _hoop_rule."""
        bary, weight, area2 = self._hoop_rule()
        p = self.mesh.nodes[np.asarray(self.mesh.triangles)]
        r = np.einsum("tqa,ta->tq", bary, p[:, :, 0])
        values = _p2._basis(bary.reshape(-1, 3)).reshape(len(p), len(weight), 6)
        wq = 4 * np.pi * self.mu[:, None] * area2[:, None] * weight[None, :] / r
        return np.einsum("tq,tqi,tqj->tij", wq, values, values)

    def _edge_measure(self, pts):
        """The boundary measure at edge points (B, S, 2): 1, or 2 pi r in the axisymmetric form."""
        return 2 * np.pi * pts[..., 0] if self.axisymmetric else np.ones(pts.shape[:-1])

    def _edge_basis(self, edges):
        """Edge dofs (B, 3) [a, b, mid], P2 trace values (S, 3), physical points (B, S, 2), lengths (B,), normals (B, 2)."""
        p = self.mesh.nodes
        a, b = p[edges[:, 0]], p[edges[:, 1]]
        s = _EDGE_POINTS
        values = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)
        pts = a[:, None, :] + s[None, :, None] * (b - a)[:, None, :]
        length = np.linalg.norm(b - a, axis=1)
        tangent = (b - a) / length[:, None]
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)       # outward: domain on the left of a -> b
        dofs = np.stack([edges[:, 0], edges[:, 1], [self._edge_dof(x, y) for x, y in edges.tolist()]], axis=1)
        return dofs, values, pts, length, normal

    def _edge_load(self, edges, value, name):
        dofs, values, pts, length, _normal = self._edge_basis(edges)
        tr = _vector_field(value, pts[..., 0], pts[..., 1], name)        # (B, S, 2)
        out = np.zeros(2 * self.n2)
        for d in range(2):
            if self.axisymmetric:
                local = np.einsum("s,si,bs,b->bi", _EDGE_WEIGHTS, values, tr[..., d] * self._edge_measure(pts), length)
            else:
                local = np.einsum("s,si,bs,b->bi", _EDGE_WEIGHTS, values, tr[..., d], length)
            out += np.bincount((dofs + d * self.n2).ravel(), weights=local.ravel(), minlength=2 * self.n2)
        return out

    # solve ----------------------------------------------------------------------------------
    def solve(self, matrix=None, load=None):
        """The velocity, pressure, mean-pressure multiplier and reactions; ``matrix`` and ``load`` replace the
        velocity block A and the load (galerkin.navier_stokes passes its linearized ones)."""
        n_u, n1 = 2 * self.n2, self.n1
        fixed_u = np.concatenate([self.fixed, self.fixed + self.n2, self.axis_radial])   # axis: u_r = 0 only
        u = np.zeros(n_u)
        if len(self.fixed):
            values = np.array([self.held[d] for d in self.fixed.tolist()])
            u[self.fixed], u[self.fixed + self.n2] = values[:, 0], values[:, 1]
        free = np.setdiff1d(np.arange(n_u), fixed_u)
        gauge = self.enclosed()
        if gauge:
            flux = self.boundary_flux(u)
            scale = self.boundary_flux(u, absolute=True)
            if abs(flux) > 1e-12 * max(scale, np.finfo(float).tiny):
                raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                                 f"(it carries {flux:.3e} m^2/s): incompressible flow has nowhere to go")
        A, B = (self.A if matrix is None else matrix), self.B
        load = self.load if load is None else load
        rhs_u = (load - A @ u)[free]
        rhs_p = -(B @ u)
        blocks = [[A[free][:, free], B[:, free].T], [B[:, free], None]]
        rhs = [rhs_u, rhs_p]
        if gauge:
            c = sp.csr_matrix(self.mean[None, :])
            blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
            rhs.append(np.zeros(1))
        system = sp.bmat(blocks, format="csc")
        b = np.concatenate(rhs)
        lu = splu(system, permc_spec=_ORDERING)
        x = lu.solve(b)
        for _ in range(_REFINEMENT_STEPS):          # iterative refinement: removes the fill-reducing ordering's
            x += lu.solve(b - system @ x)           # round-off spread from the pressure (measured after results)
        residual = system @ x - b
        scale = max(np.max(abs(system) @ np.abs(x) + np.abs(b)), np.finfo(float).tiny)
        if not np.all(np.isfinite(x)) or np.max(np.abs(residual)) > 1e-10 * scale:
            raise ValueError("Stokes solve failed the normalized residual tolerance (singular or ill-conditioned)")
        u[free] = x[:len(free)]
        pressure = x[len(free):len(free) + n1]
        multiplier = float(x[-1]) if gauge else 0.0
        reaction = A @ u + B.T @ pressure - load             # consistent forces at the held dofs (N/m)
        return u, pressure, multiplier, reaction

    def enclosed(self):
        """Whether the velocity is prescribed on every exterior edge (nodes and midpoint): no natural
        boundary fixes the pressure, so its mean is set to zero."""
        held = self.held
        return all((a in held and b in held and self._edge_dof(a, b) in held)
                   or (self.on_axis[a] and self.on_axis[b])            # the axis is not a boundary of the body
                   for a, b in self.exterior.tolist())

    def boundary_flux(self, u, edges=None, absolute=False):
        """int u . n ds over the given (all exterior) edges, exact for P2 u."""
        edges = self.exterior if edges is None else edges
        dofs, values, pts, length, normal = self._edge_basis(edges)
        un = sum(np.einsum("si,bi->bs", values, u[dofs + d * self.n2]) * normal[:, d, None] for d in range(2))
        if self.axisymmetric:
            un = un * self._edge_measure(pts)
        if absolute:
            un = np.abs(un)
        return float(np.einsum("s,bs,b->", _EDGE_WEIGHTS, un, length))

    def wall_shear(self, u, edges, listed=None):
        """The shear the fluid exerts on the wall, (-sigma n) . t, at each edge midpoint, t the unit tangent of
        the edge as listed (``listed`` (E, 2); default: the counterclockwise orientation of ``edges``), from the
        owning triangle's P2 gradient (the pressure has no tangential part)."""
        dofs, _values, _pts, _length, normal = self._edge_basis(edges)
        owner = {}
        for k, tri in enumerate(self.t.tolist()):
            for x, y in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                owner[(x, y)] = k
        grad, _area, _bary, _w, _pts2 = _p2._geometry(self.mesh)
        out = []
        for (a, b), n in zip(edges.tolist(), normal):
            k = owner[(a, b)]
            tri = self.t[k].tolist()
            bary = np.zeros((1, 3))
            bary[0, tri.index(a)] = bary[0, tri.index(b)] = 0.5
            g = _p2._basis_gradients(grad[k:k + 1], bary)[0, 0]          # (6, 2)
            cell = self.space.cells[k]
            du = np.stack([g.T @ u[cell + c * self.n2] for c in range(2)])  # du_c/dx_d
            strain = 0.5 * (du + du.T)
            s = np.array([-n[1], n[0]])                 # the counterclockwise tangent of the edge (a -> b)
            out.append(-2 * self.mu[k] * s @ strain @ n)
        out = np.array(out)
        if listed is not None:                          # +1 where the listed direction is the counterclockwise one
            out = out * np.where(np.asarray(listed)[:, 0] == edges[:, 0], 1.0, -1.0)
        return out

    def dissipation(self, u):
        return float(u @ (self.A @ u))


def _refuse(**values):
    for name, value in values.items():
        if callable(value):
            continue
        refuse_text(name, value)
        items = value.values() if isinstance(value, Mapping) else (value,)
        if any(is_live(v) for v in items):
            raise TypeError(f"{name}: galerkin.stokes takes NumPy values only")


def _solve(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
           element_order=2, coordinate_system="cartesian"):
    """The solve and its raw outputs: (problem, velocity, pressure, mean-pressure multiplier, reactions)."""
    _refuse(dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity, traction=traction,
            body_force_density=body_force_density)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    axisymmetric = _coordinate_system(coordinate_system)
    problem = _Stokes(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density, axisymmetric)
    return (problem, *problem.solve())


def solve_stokes(mesh, *, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
                 element_order=2, coordinate_system="cartesian"):
    """Solve 2D steady Stokes flow on Taylor–Hood triangles, per metre of depth, in SI.

    dynamic_viscosity: mu in Pa s, a positive real scalar or an exact region table.
    prescribed_velocity: {tag: velocity} in m/s on tags of mesh.boundary_edges (their nodes and
        edge midpoints) or mesh.boundary (the nodes, and the midpoints of exterior edges between
        two of them): a constant (u_x, u_y) or a callback (x, y) -> (..., 2) evaluated at those
        points. A point on two tags keeps its first value; values that differ by more than 1e-12 of
        the larger of the two (or of the tag's largest boundary speed) are refused.
    traction: {tag: traction} in Pa on exterior boundary tags, sigma n with n outward: a constant
        or a callback (x, y) -> (..., 2). Zero is a stress-free boundary, -p_out n a pressure
        outlet. Boundaries in neither mapping are stress-free as well.
    body_force_density: f in N/m^3, a constant 2-vector or a callback (x, y) -> (..., 2).
    element_order: 2, Taylor–Hood (the only element offered).
    coordinate_system: "cartesian" (planar, per metre of depth; a StokesResult) or "axisymmetric": the mesh
        is the (r, z) half plane, r >= 0, the velocity (u_r, u_z) without swirl, the measure 2 pi r and the
        hoop strain u_r / r included, u_r = 0 imposed on every degree of freedom on the axis r = 0 (which is
        not a boundary: no traction there); an AxisymmetricStokesResult over the full revolution.

    With velocity prescribed on the whole boundary (the axis aside) the pressure has zero mean (int p = 0,
    with the measure of the coordinate system) and the prescribed velocity must carry zero net flux.
    """
    problem, u, pressure, _multiplier, reaction = _solve(
        mesh, dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity, traction=traction,
        body_force_density=body_force_density, element_order=element_order, coordinate_system=coordinate_system)
    snapshot, flow, shear = _boundary_summaries(problem, mesh, u)
    if problem.axisymmetric:
        return AxisymmetricStokesResult(
            snapshot, readonly_copy(np.stack([u[:problem.n2], u[problem.n2:]], axis=1)),
            readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear, problem.dissipation(u),
            _axial_reactions(problem, mesh, reaction))
    return StokesResult(snapshot, readonly_copy(np.stack([u[:problem.n2], u[problem.n2:]], axis=1)),
                        readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear,
                        problem.dissipation(u))


def _axial_reactions(problem, mesh, reaction):
    """{tag: N}: the axial reaction summed over each prescribed edge tag's held degrees of freedom."""
    out = {}
    held = set(problem.held)
    for tag in mesh.boundary_edges:
        edges = problem._tag_edges(tag, "boundary_edges")
        dofs = {d for a, b in edges.tolist() for d in (a, b, problem._edge_dof(a, b)) if d in held}
        if dofs:
            out[tag] = float(np.sum(reaction[np.array(sorted(dofs)) + problem.n2]))
    return out


def _boundary_summaries(problem, mesh, u):
    """A snapshot of the mesh, the outward flow rate and the wall shear per boundary edge tag."""
    flow, shear = {}, {}
    for tag in mesh.boundary_edges:
        edges = problem._tag_edges(tag, "boundary_edges")
        if len(edges):
            flow[tag] = problem.boundary_flux(u, edges)
            listed = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            shear[tag] = readonly_copy(problem.wall_shear(u, edges, listed))
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    return snapshot, flow, shear
