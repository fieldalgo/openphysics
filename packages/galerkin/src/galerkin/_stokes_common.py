# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D Taylor–Hood Stokes system behind galerkin.stokes and galerkin.navier_stokes: element
integrals, the saddle-point assembly and solve, the input checks and the boundary flow and wall-shear
summaries.

Package-private: galerkin.stokes and the solvers that build on the same system import these names so
that none reads another module's private helpers. Moved unchanged from galerkin.stokes.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp

from . import _electrostatics_p2 as _p2, _pressure_error, _saddle_point
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._saddle_point import refuse_free_motion
from ._public import refuse_text
from ._shared_edges import refuse_dropped, refuse_shared_edges

EDGE_POINTS, EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
EDGE_POINTS, EDGE_WEIGHTS = (EDGE_POINTS + 1) / 2, EDGE_WEIGHTS / 2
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


# -- element integrals -----------------------------------------------------------------------

def _element_arrays(mesh, space):
    """Velocity gradient basis (T,Q,6,2), weights (T,Q), P1 values (Q,3), points (T,Q,2), P2 values (Q,6)."""
    grad, area, bary, weights, points = _p2.affine_geometry(mesh)
    return _p2.basis_gradients(grad, bary), area[:, None] * weights[None, :], bary, points, _p2.basis(bary)


def vector_field(value, x, y, name):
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


def rounded_mesh_hint(flux, swept):
    """The end of the net-flux refusal when ``flux`` is at most 1e-6 of ``swept``, int |u| over the boundary: so little beside
    moving walls is most often a mesh file whose coordinates were rounded (galerkin._stokes3d_common uses it too)."""
    if abs(flux) > 1e-6 * swept:
        return ""
    return (". If the walls only slide along themselves, the mesh coordinates may have been rounded: write them with 17 "
            "digits, or put the boundary nodes back on their line or plane")


class Stokes:
    #: whether ``solve`` keeps its factors for ``error``; they are released before the next solve computes its own
    keep_factors = False
    #: the flow's name in a refusal of its linear solve
    solver = "Stokes"
    #: the largest speed of the states a time step starts from, set by the transient solves
    earlier_speed = 0.0

    def __init__(self, mesh, viscosity, prescribed, traction, force, axisymmetric=False):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        p, t, _area, _boundary, components, _labels = triangle_geometry(mesh)
        if components != 1:
            raise ValueError("the mesh must be connected")
        self.mesh, self.t = mesh, t
        self.factors, self.last_matrix = [], None                                    # of the last solve, see error()
        self.defect = self.estimate = self.terms = None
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
        refuse_shared_edges(lambda tag: self.traction[tag][0], "traction", tuple(self.traction))
        refuse_dropped(lambda tag: self.tag_edges(tag, "boundary"), "traction", tuple(self.traction), "prescribed_velocity", tuple(prescribed or ()))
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

    def tag_edges(self, tag, name):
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
        largest = 0.0           # the largest prescribed speed of the tags so far, this one included
        for tag, value in prescribed.items():
            dofs = set()
            if tag in self.mesh.boundary and tag not in self.mesh.boundary_edges:
                dofs.update(np.asarray(self.mesh.boundary[tag], dtype=int).tolist())
            for a, b in self.tag_edges(tag, "prescribed_velocity").tolist():
                dofs.update((a, b, self._edge_dof(a, b)))
            dofs = np.array(sorted(dofs), dtype=int)
            if not len(dofs):
                raise ValueError(f"prescribed_velocity tag {tag!r} has no nodes")
            values = vector_field(value, self.coords[dofs, 0], self.coords[dofs, 1], f"prescribed_velocity[{tag!r}]")
            largest = max(largest, float(np.max(np.abs(values))) if len(values) else 0.0)
            for dof, v in zip(dofs.tolist(), values):
                if dof in held:
                    # a point on two tags (a corner): the values must agree to 1e-12 of the largest prescribed
                    # speed of the tags so far (this one included), whichever tag is given last; the first value
                    # is kept
                    scale = max(np.max(np.abs(held[dof])), np.max(np.abs(v)), largest)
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
            edges = self.tag_edges(tag, "traction")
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
        weighted = gradients * weights[..., None, None]                          # (T, Q, 6, 2)
        per = [np.matmul(np.swapaxes(weighted[..., d], 1, 2), gradients[..., c]) for d in range(2) for c in range(2)]
        part = {(d, c): per[2 * d + c] for d in range(2) for c in range(2)}     # sum_q w_q dN_i/dx_d dN_j/dx_c
        gg = part[0, 0] + part[1, 1]
        blocks = {}
        for c in range(2):
            for d in range(2):
                blocks[c, d] = mu[:, None, None] * ((gg if c == d else 0.0) + part[d, c])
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
            block = -np.matmul(np.swapaxes(weights[..., None] * p1[None], 1, 2), gradients[..., d])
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
        self.aspect = _saddle_point.thinness(self.B, [slice(self.n2), slice(self.n2, None)])
        self.elimination = None                                # of its systems, which share a pattern
        if self.axisymmetric:                                  # int psi_q 2 pi r: not a third of the weighted area
            self.mean = np.bincount(t.ravel(), weights=np.einsum("tq,qa->ta", weights, p1).ravel(), minlength=self.n1)
        else:
            self.mean = np.bincount(t.ravel(), weights=np.repeat(weights.sum(axis=1) / 3.0, 3), minlength=self.n1)
        # loads
        load = np.zeros(n_u)
        if force is not None:
            f = vector_field(force, points[..., 0], points[..., 1], "body_force_density")    # (T, Q, 2)
            for d in range(2):
                local = np.matmul(weights * f[..., d], p2)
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
        values = _p2.basis(bary.reshape(-1, 3)).reshape(len(p), len(weight), 6)
        wq = 4 * np.pi * self.mu[:, None] * area2[:, None] * weight[None, :] / r
        return np.einsum("tq,tqi,tqj->tij", wq, values, values)

    def _edge_measure(self, pts):
        """The boundary measure at edge points (B, S, 2): 1, or 2 pi r in the axisymmetric form."""
        return 2 * np.pi * pts[..., 0] if self.axisymmetric else np.ones(pts.shape[:-1])

    def _edge_basis(self, edges):
        """Edge dofs (B, 3) [a, b, mid], P2 trace values (S, 3), physical points (B, S, 2), lengths (B,), normals (B, 2)."""
        p = self.mesh.nodes
        a, b = p[edges[:, 0]], p[edges[:, 1]]
        s = EDGE_POINTS
        values = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)
        pts = a[:, None, :] + s[None, :, None] * (b - a)[:, None, :]
        length = np.linalg.norm(b - a, axis=1)
        tangent = (b - a) / length[:, None]
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)       # outward: domain on the left of a -> b
        dofs = np.stack([edges[:, 0], edges[:, 1], [self._edge_dof(x, y) for x, y in edges.tolist()]], axis=1)
        return dofs, values, pts, length, normal

    def _edge_load(self, edges, value, name):
        dofs, values, pts, length, _normal = self._edge_basis(edges)
        tr = vector_field(value, pts[..., 0], pts[..., 1], name)        # (B, S, 2)
        out = np.zeros(2 * self.n2)
        for d in range(2):
            if self.axisymmetric:
                local = np.einsum("s,si,bs,b->bi", EDGE_WEIGHTS, values, tr[..., d] * self._edge_measure(pts), length)
            else:
                local = np.einsum("s,si,bs,b->bi", EDGE_WEIGHTS, values, tr[..., d], length)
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
        self.free = free = np.setdiff1d(np.arange(n_u), fixed_u)
        gauge = self.enclosed()
        if gauge:
            flux = self.boundary_flux(u)
            scale = self.boundary_flux(u, absolute=True)
            if abs(flux) > 1e-12 * max(scale, np.finfo(float).tiny) and abs(flux) > self.rounding_flux(u):
                raise ValueError("with velocity prescribed on the whole boundary it must carry zero net flux "
                                 f"(it carries {flux:.3e} m^2/s): incompressible flow has nowhere to go"
                                 + rounded_mesh_hint(flux, self.swept(u)))
        A, B = (self.A if matrix is None else matrix), self.B
        self.factors.clear()                                 # the last solve's, before the next are computed
        self.defect = self.estimate = self.terms = None
        load = self.load if load is None else load
        rhs_u = (load - A @ u)[free]
        rhs_p = -(B @ u)
        if self.elimination is None:
            nodes = np.concatenate([free % self.n2, np.arange(1 if gauge else 0, self.n1)])
            self.elimination = _saddle_point.Elimination(self.coords[nodes], nodes, np.arange(len(nodes)) >= len(free))
        u[free], pressure, multiplier = _saddle_point.solve(A[free][:, free], B[:, free], self.mean if gauge else None,
                                                            rhs_u, rhs_p, self.aspect, _ORDERING,
                                                            _REFINEMENT_STEPS, held=u,
                                                            keep=self.factors if self.keep_factors else None, solver=self.solver,
                                                            speed=self.earlier_speed, elimination=self.elimination)
        self.last_matrix = A if self.keep_factors else None
        reaction = A @ u + B.T @ pressure - load             # consistent forces at the held dofs (N/m)
        return u, pressure, multiplier, reaction

    def error(self):
        """The estimated errors (velocity, pressure) of the solution, computed minus exact, or None: of the last
        ``solve``, or of the state whose nonlinear residual was evaluated last (``defect``)."""
        if self.estimate is None and self.factors:
            estimate = self.factors[-1].error(self.defect)
            if estimate is not None:
                self.estimate = self._everywhere(estimate)
        return self.estimate

    def _everywhere(self, estimate):
        du = np.zeros(2 * self.n2)
        du[self.free] = estimate[0]
        return du, estimate[1]

    def errors(self):
        """``error`` and the samples of the rounding of the same state ([] without an estimate)."""
        first = self.error()
        return [] if first is None else [first, *self.rounding()]

    def rounding(self):
        """What roundings of the usual size do to the solution of the same state: [(velocity, pressure)]."""
        return [self._everywhere(sample) for sample in self.factors[-1].samples(self.terms)]

    @property
    def at_rest(self):
        """Whether the last solve accepted its answer as a fluid at rest."""
        return bool(self.factors) and self.factors[-1].at_rest

    def pressure_error(self, solver, u, pressure, reaction=None, viscosity=None, stacklevel=2):
        """The estimated pressure error at the nodes (read-only) or None, after the warning it may call for.
        ``viscosity`` is mu at the quadrature points where it is not the element's."""
        errors = self.errors()
        if not errors:
            return None
        pressures = [dp for _du, dp in errors]
        cells = self.space.cells
        local = np.stack([u[:self.n2][cells], u[self.n2:][cells]], axis=-1)
        if viscosity is None:             # the strain is linear in the element, so its largest entries are at the vertices
            corners = _p2.basis_gradients(_p2.barycentric_gradients(self.mesh)[0], np.eye(3))
        else:
            corners = self.gradients
        gradient = np.einsum("tqid,tic->tqcd", corners, local)
        scales = _pressure_error.element_scales(local, gradient, self.mu if viscosity is None else viscosity)
        found = _pressure_error.findings(pressure, pressures, self.t, self.mesh.nodes, self.weights.sum(axis=1), *scales,
                                         *_pressure_error.regions_of(self.mesh, len(self.t)))
        forces = []
        if self.axisymmetric and reaction is not None:
            size = self.axial_reactions(abs(self.last_matrix) @ np.abs(u) + abs(self.B.T) @ np.abs(pressure)
                                        + np.abs(self.load))                          # the terms a reaction is left of
            wrong = [self.axial_reactions(self.last_matrix @ du + self.B.T @ dp) for du, dp in errors]
            forces = [(f"reaction_force[{str(tag)!r}]", value, max((w[tag] for w in wrong), key=abs), size[tag])
                      for tag, value in self.axial_reactions(reaction).items()]
        _pressure_error.warn(solver, found, _pressure_error.uncertain_forces(forces), stacklevel=stacklevel + 1)
        return readonly_copy(_pressure_error.largest(pressures))

    def refuse_free_motion(self):
        """ValueError when the held velocities do not make a steady flow unique."""
        refuse_free_motion(np.repeat(self.coords[self.fixed], 2, axis=0), np.tile([0, 1], len(self.fixed)),
                           self.axisymmetric)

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
        return float(np.einsum("s,bs,b->", EDGE_WEIGHTS, un, length))

    def swept(self, u):
        """int |u| ds with the largest speed of each exterior edge: the flux if every wall's motion went through it."""
        dofs, _values, pts, length, _normal = self._edge_basis(self.exterior)
        speed = np.hypot(u[dofs], u[dofs + self.n2]).max(axis=1)
        return float(np.sum(speed * length * self._edge_measure(pts).max(axis=1)))

    def rounding_flux(self, u):
        """A flux that rounded coordinates alone can make: along a wall that slides along itself, int |u . n| is itself
        rounding and no scale for the net flux. A coordinate off by eps |x| turns its edge and lets eps |u| |x|
        through; the edges' errors do not add up in one direction, so their squares are summed. Tangential data reach
        0.6 of eps times that root on meshes of 6 to 40 cells per side; the factor is 4."""
        dofs, _values, pts, _length, _normal = self._edge_basis(self.exterior)
        speed = np.hypot(u[dofs], u[dofs + self.n2]).max(axis=1)
        reach = np.linalg.norm(self.mesh.nodes[self.exterior], axis=2).max(axis=1)
        return 4 * np.finfo(float).eps * float(np.linalg.norm(speed * reach * self._edge_measure(pts).max(axis=1)))

    def wall_shear(self, u, edges, listed=None):
        """The shear the fluid exerts on the wall, (-sigma n) . t, at each edge midpoint, t the unit tangent of
        the edge as listed (``listed`` (E, 2); default: the counterclockwise orientation of ``edges``), from the
        owning triangle's P2 gradient (the pressure has no tangential part)."""
        dofs, _values, _pts, _length, normal = self._edge_basis(edges)
        owner = {}
        for k, tri in enumerate(self.t.tolist()):
            for x, y in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                owner[(x, y)] = k
        grad, _area, _bary, _w, _pts2 = _p2.affine_geometry(self.mesh)
        out = []
        for (a, b), n in zip(edges.tolist(), normal):
            k = owner[(a, b)]
            tri = self.t[k].tolist()
            bary = np.zeros((1, 3))
            bary[0, tri.index(a)] = bary[0, tri.index(b)] = 0.5
            g = _p2.basis_gradients(grad[k:k + 1], bary)[0, 0]          # (6, 2)
            cell = self.space.cells[k]
            du = np.stack([g.T @ u[cell + c * self.n2] for c in range(2)])  # du_c/dx_d
            strain = 0.5 * (du + du.T)
            s = np.array([-n[1], n[0]])                 # the counterclockwise tangent of the edge (a -> b)
            out.append(-2 * self.mu[k] * s @ strain @ n)
        out = np.array(out)
        if listed is not None:                          # +1 where the listed direction is the counterclockwise one
            out = out * np.where(np.asarray(listed)[:, 0] == edges[:, 0], 1.0, -1.0)
        return out

    def axial_reactions(self, reaction):
        """{tag: N}: the axial reaction summed over each prescribed edge tag's held degrees of freedom."""
        out = {}
        held = set(self.held)
        for tag in self.mesh.boundary_edges:
            edges = self.tag_edges(tag, "boundary_edges")
            dofs = {d for a, b in edges.tolist() for d in (a, b, self._edge_dof(a, b)) if d in held}
            if dofs:
                out[tag] = float(np.sum(reaction[np.array(sorted(dofs)) + self.n2]))
        return out

    def dissipation(self, u):
        return float(u @ (self.A @ u))


def refuse(**values):
    for name, value in values.items():
        if callable(value):
            continue
        refuse_text(name, value)
        items = value.values() if isinstance(value, Mapping) else (value,)
        if any(is_live(v) for v in items):
            raise TypeError(f"{name}: galerkin.stokes takes NumPy values only")


def boundary_summaries(problem, mesh, u):
    """({tag: m^2/s} outward flow, {tag: (E_tag,) Pa} wall shear) on every boundary edge tag with exterior edges."""
    flow, shear = {}, {}
    for tag in mesh.boundary_edges:
        edges = problem.tag_edges(tag, "boundary_edges")
        if len(edges):
            flow[tag] = problem.boundary_flux(u, edges)
            listed = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            shear[tag] = readonly_copy(problem.wall_shear(u, edges, listed))
    return flow, shear
