# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The electric part and the coupled solve of steady inductionless MHD flow, in 2D and 3D (package-private).

The flow is the Taylor-Hood Navier-Stokes system of ``_navier_stokes_common`` or ``_navier_stokes3d_common``. The
current density is linear in each cell with a continuous normal component (BDM1) and the potential constant:

    (J/sigma, K) - (phi, div K) + <trace, K . n> - (u x B, K) = (source, K),   (div J, q) = 0,   sum <J . n, m> = 0,

with the potential's trace linear on each face. J and phi are eliminated cell by cell, J = L (G u + source - N trace).
Since (J x B) . v = -J . (v x B), the force puts + (J, v x B) = G' J on the left of the momentum equation, the
negative transpose of the term in Ohm's law. **The charge equation is multiplied by -1**, which makes the electric part
symmetric and positive semidefinite in the velocity and the trace together.
"""
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy.sparse import block_array, coo_array, csr_array
from scipy.sparse.linalg import splu

from ._public import refuse_text
from .core.checks import finite_scalar, real_array, refuse_live
from .core.quadrature import triangle_product_rule

__all__ = ["Electrode", "FaceTable", "FlowSystem", "MhdConvergenceError", "PotentialTrace", "SpanwiseField",
           "face_table", "power_imbalance", "read_electrodes", "solve_coupled"]

PICARD_STEPS = 5
PICARD_UPDATE = 1e-2
NEWTON_STEPS = 25
TOLERANCE = 1e-12
STAGNATION = (5, 0.9)
REFINEMENT_STEPS = 2


class MhdConvergenceError(RuntimeError):
    """The coupled iteration did not reach its tolerance; ``history`` has the normalized residual of every step."""

    def __init__(self, reason, history):
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(float(r) for r in history)


# -- faces and electrodes -----------------------------------------------------------------------------------------

@dataclass(frozen=True)
class FaceTable:
    """``vertices`` (F, d) sorted nodes; ``cell_faces`` (T, d+1), face k opposite vertex k; ``exterior`` (F,) bool;
    ``owner`` (F,) one cell of each face; ``lookup`` {sorted nodes: face}, of the exterior faces."""

    vertices: np.ndarray
    cell_faces: np.ndarray
    exterior: np.ndarray
    owner: np.ndarray
    lookup: dict


def face_table(cells):
    count = cells.shape[1]
    local = np.stack([np.sort(np.delete(cells, k, axis=1), axis=1) for k in range(count)], axis=1)
    vertices, inverse, uses = np.unique(local.reshape(-1, count-1), axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.reshape(-1, count)
    owner = np.empty(len(vertices), dtype=int)
    owner[inverse] = np.arange(len(cells))[:, None]
    exterior = uses == 1
    lookup = {tuple(vertices[f].tolist()): int(f) for f in np.flatnonzero(exterior)}
    return FaceTable(vertices, inverse, exterior, owner, lookup)


@dataclass(frozen=True)
class Electrode:
    """A perfect conductor: ``label``, its ``faces``, and its potential in V, a number, a callback of the nodes, or
    None where it floats without net current."""

    label: object
    faces: np.ndarray
    potential: object


def read_electrodes(prescribed, floating, faces_of):
    """The electrodes of {tag: potential} and of groups of tags; ``faces_of(tag, name)`` finds the exterior faces."""
    name = "prescribed_electric_potential"
    refuse_text(name, prescribed)
    if prescribed is not None and not isinstance(prescribed, Mapping):
        raise ValueError(f"{name} must map boundary tags to potentials in V")
    if isinstance(floating, str) or not isinstance(floating, (list, tuple)):
        raise ValueError("floating_electrodes must be a tuple of tuples of boundary tags")
    out, owner = [], {}

    def claim(tags, argument):
        found = np.unique(np.concatenate([faces_of(tag, argument) for tag in tags]))
        for face in found.tolist():
            if face in owner:
                raise ValueError(f"the electrodes {owner[face]!r} and {tags!r} share a face")
            owner[face] = tags
        return found

    for tag, value in (prescribed or {}).items():
        if not callable(value):
            refuse_live(value, name)
            value = finite_scalar(value, f"{name}[{tag!r}]")
        out.append(Electrode(tag, claim((tag,), name), value))
    for group in floating:
        if isinstance(group, str) or not isinstance(group, (list, tuple)) or not group or not all(
                isinstance(tag, str) for tag in group):
            raise ValueError("each group of floating_electrodes must be a nonempty tuple of boundary tags")
        out.append(Electrode(tuple(group), claim(tuple(group), "floating_electrodes"), None))
    return out


# -- the electric part --------------------------------------------------------------------------------------------

def _matrix(values, rows, columns, shape):
    r = np.broadcast_to(rows[:, :, None], values.shape)
    c = np.broadcast_to(columns[:, None, :], values.shape)
    return coo_array((values.ravel(), (r.ravel(), c.ravel())), shape=shape).tocsr()


def _face_rule(d):
    """Barycentric points (Q, d) and weights (sum 1) on an edge (d = 2) or a triangle (d = 3), exact to degree 9."""
    if d == 3:
        return triangle_product_rule()
    s, w = np.polynomial.legendre.leggauss(6)
    return np.column_stack([(1-s)/2, (1+s)/2]), w/2


class PotentialTrace:
    """The current in the cells and the potential's trace on the faces: a field out of the plane in 2D, any in 3D.

    ``cross`` (T, Q, d, d) turns a velocity into u x B; ``basis`` (Q, n) are the velocity's shape functions,
    ``barycentric`` (Q, d+1) and ``weights`` (T, Q) the rule, ``dofs`` (T, n, d) the velocity unknowns.
    The matrices ``uu`` and ``ut`` are the force on the velocity rows, ``tu`` and ``tt`` the charge equation times -1.
    """

    def __init__(self, nodes, cells, gradients, measure, faces, *, conductivity, cross, basis, barycentric, weights,
                 dofs, size, electrodes, source=None):
        d = cells.shape[1]-1
        self.dimension, self.cells, self.faces, self.measure = d, cells, faces, measure
        self.size, self.trace_size = size, d*len(faces.vertices)
        self.electrodes, self.nodes, self.conductivity = electrodes, nodes, conductivity
        self.dofs = dofs.reshape(len(cells), -1)
        eye = np.eye(d)
        # local current unknowns: (vertex, component)
        mass = (1+np.eye(d+1))/((d+1)*(d+2))
        inverse = np.kron(np.linalg.inv(mass), eye)[None]*(conductivity/measure)[:, None, None]
        divergence = (measure[:, None, None]*gradients).reshape(len(cells), -1)
        lifted = np.einsum("tij,tj->ti", inverse, divergence)
        self._schur = np.einsum("ti,ti->t", divergence, lifted)
        self._lifted = lifted
        self.response = inverse-lifted[:, :, None]*lifted[:, None, :]/self._schur[:, None, None]
        self.mass = np.kron(mass, eye)[None]*(measure/conductivity)[:, None, None]
        self.divergence = divergence
        # <trace, K . n>: face k is opposite vertex k, with |F| n = -d |T| grad lambda_k
        normal = -d*measure[:, None, None]*gradients
        self.area_normal = normal
        jump = np.zeros((len(cells), d+1, d, d+1, d))
        trace_dofs = np.empty((len(cells), d+1, d), dtype=int)
        order = np.argsort(np.argsort(cells, axis=1), axis=1)
        for k in range(d+1):
            others = [a for a in range(d+1) if a != k]
            place = order[:, others]-(order[:, others] > order[:, [k]])       # place among the face's sorted nodes
            trace_dofs[:, k] = d*faces.cell_faces[:, [k]]+place
            for i, a in enumerate(others):
                for j in range(d):
                    jump[:, a, :, k, j] = normal[:, k]*(1+(i == j))/(d*(d+1))
        self.jump = jump.reshape(len(cells), (d+1)*d, (d+1)*d)
        self.trace_dofs = trace_dofs.reshape(len(cells), -1)
        self.emf = np.einsum("tq,qa,tqcd,qn->tacnd", weights, barycentric, cross, basis, optimize=True).reshape(
            len(cells), (d+1)*d, -1)
        self.source = np.zeros(self.response.shape[:2]) if source is None else np.einsum(
            "tq,qa,tqc->tac", weights, barycentric, source).reshape(len(cells), -1)
        driven = self.response@self.emf
        blocked = self.response@self.jump
        self.uu = _matrix(np.swapaxes(self.emf, 1, 2)@driven, self.dofs, self.dofs, (size, size))
        self.ut = _matrix(-np.swapaxes(self.emf, 1, 2)@blocked, self.dofs, self.trace_dofs, (size, self.trace_size))
        self.tu = self.ut.T.tocsr()
        self.tt = _matrix(np.swapaxes(self.jump, 1, 2)@blocked, self.trace_dofs, self.trace_dofs, (self.trace_size,)*2)
        push = np.einsum("tij,tj->ti", self.response, self.source)
        self.load_u = -np.bincount(self.dofs.ravel(), np.einsum("tij,ti->tj", self.emf, push).ravel(), size)
        self.load_t = np.bincount(self.trace_dofs.ravel(), np.einsum("tij,ti->tj", self.jump, push).ravel(),
                                  self.trace_size)
        self._conditions()

    def face_dofs(self, faces):
        return (self.dimension*faces[:, None]+np.arange(self.dimension)).ravel()

    def _conditions(self):
        index = np.zeros(self.trace_size, dtype=int)
        self.given = np.zeros(self.trace_size)
        grounded, groups = False, []
        for electrode in self.electrodes:
            dofs = self.face_dofs(electrode.faces)
            if electrode.potential is None:
                groups.append(dofs)
                continue
            value = electrode.potential
            if callable(value):
                value = self._project(value, electrode.faces)
            index[dofs], self.given[dofs], grounded = -1, value, True
        if not grounded:                                # only differences of the potential matter: hold one unknown
            index[groups.pop(0) if groups else 0] = -1
        for dofs in groups:
            index[dofs[1:]] = -2
        free = index == 0
        index[free] = np.arange(np.count_nonzero(free))
        for dofs in groups:
            index[dofs] = index[dofs[0]]
        self.index, self.grounded = index, grounded

    def _project(self, value, faces):
        """The trace unknowns of a callback: its L2 projection on each face.

        Interpolation at the vertices would leave an error of one sign on a face, and with it a second-order error
        in the current and the velocity; the projection's error has no mean and no moment.
        """
        d = self.dimension
        points, weights = _face_rule(d)                                              # (Q, d) barycentric, sum 1
        corners = self.nodes[self.faces.vertices[faces]]
        places = np.einsum("qa,fac->fqc", points, corners)
        sampled = real_array(value(places.reshape(-1, d).copy()), "prescribed_electric_potential callback")
        if sampled.shape != (places.shape[0]*places.shape[1],):
            raise ValueError("a prescribed_electric_potential callback must give one value per point (n, d)")
        moments = np.einsum("q,qa,fq->fa", weights, points, sampled.reshape(places.shape[:2]))
        mass = (1+np.eye(d))/(d*(d+1))
        return np.linalg.solve(mass, moments.T).T.ravel()

    def _drive(self, u, trace):
        return (np.einsum("tij,tj->ti", self.emf, u[self.dofs])+self.source
                - np.einsum("tij,tj->ti", self.jump, trace[self.trace_dofs]))

    def current(self, u, trace):
        """(T, d+1, d) current density at the cells' vertices, A/m^2."""
        return np.einsum("tij,tj->ti", self.response, self._drive(u, trace)).reshape(
            len(self.cells), self.dimension+1, self.dimension)

    def potential(self, u, trace):
        """(T,) V, the mean potential of each cell, up to the constant of ``trace``."""
        return -np.einsum("ti,ti->t", self._lifted, self._drive(u, trace))/self._schur

    def joule(self, current):
        j = current.reshape(len(self.cells), -1)
        return float(np.einsum("ti,tij,tj->", j, self.mass, j))

    def impressed(self, current):
        """Power of the impressed field, int source . J."""
        return float(np.sum(self.source*current.reshape(len(self.cells), -1)))

    def outward(self, current):
        """(T, d+1, d) the integral of J . n over each face of each cell against the trace's shape functions."""
        return np.einsum("tij,ti->tj", self.jump, current.reshape(len(self.cells), -1)).reshape(
            len(self.cells), self.dimension+1, self.dimension)

    def imbalance(self, current, emf):
        """The largest net current of a cell over sigma ``emf`` times the largest face, ``emf`` = max|u| max|B|."""
        scale = float(self.conductivity.max()*emf*np.max(np.linalg.norm(self.area_normal, axis=2)))
        net = float(np.max(abs(self.outward(current).sum(axis=(1, 2)))))
        return net/scale if scale > 0 else 0.0

    def electrode_currents(self, current, trace):
        """{label: current into the fluid} and the power that the prescribed potentials supply."""
        flux = np.bincount(self.trace_dofs.ravel(), self.outward(current).ravel(), self.trace_size)
        currents, power = {}, 0.0
        for electrode in self.electrodes:
            dofs = self.face_dofs(electrode.faces)
            currents[electrode.label] = float(-flux[dofs].sum())
            if electrode.potential is not None:
                power -= float(flux[dofs]@trace[dofs])
        return currents, power


class SpanwiseField:
    """2D with the field in the plane: the current flows out of the plane, J = sigma (E + (u x B)_z), with one number E.

    ``cross`` (T, Q, 2) turns a velocity into (u x B)_z. ``electric_field`` is E in V/m, or None for no net current.
    """

    trace_size = 1

    def __init__(self, *, conductivity, cross, basis, weights, dofs, size, electric_field):
        self.dofs, self.size = dofs.reshape(len(dofs), -1), size
        self.measure, self.weights = weights, weights*conductivity[:, None]
        self.conductivity = conductivity
        self.emf = np.einsum("tqd,qn->tqnd", cross, basis).reshape(*weights.shape, -1)
        self.uu = _matrix(np.einsum("tq,tqi,tqj->tij", self.weights, self.emf, self.emf, optimize=True),
                          self.dofs, self.dofs, (size, size))
        column = np.bincount(self.dofs.ravel(), np.einsum("tq,tqi->ti", self.weights, self.emf).ravel(), size)
        self.ut, self.tu = csr_array(column[:, None]), csr_array(column[None])
        self.tt = csr_array([[float(self.weights.sum())]])
        self.load_u, self.load_t = np.zeros(size), np.zeros(1)
        self.given = np.array([0.0 if electric_field is None else electric_field])
        self.index = np.array([0 if electric_field is None else -1])

    def current(self, u, trace):
        """(T, Q) A/m^2 out of the plane at the quadrature points."""
        return self.conductivity[:, None]*(trace[0]+np.einsum("tqi,ti->tq", self.emf, u[self.dofs]))

    def joule(self, current):
        resistivity = np.divide(1.0, self.conductivity, out=np.zeros(len(self.conductivity)),
                                where=self.conductivity > 0)
        return float(np.sum(self.measure*resistivity[:, None]*current**2))

    def net(self, current):
        """A, the current through the whole plane."""
        return float(np.sum(self.measure*current))


# -- the coupled solve --------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class FlowSystem:
    """What the solve needs of a Taylor-Hood system.

    ``viscous`` and ``divergence`` matrices, the ``load``, the start ``values`` with the prescribed velocities, the
    ``free`` velocity unknowns, the pressure's mean weights ``mean`` when the flow is ``enclosed``, and the convection
    ``oseen(u)`` and its Newton part ``newton(u)`` (None without inertia).
    """

    viscous: object
    divergence: object
    load: np.ndarray
    values: np.ndarray
    free: np.ndarray
    mean: np.ndarray
    enclosed: bool
    oseen: object
    newton: object


def _bordered(system, continuity, gauge, field):
    """A solver of ``system`` that keeps its dense rows and columns out of the factorization, where they fill it.

    ``gauge`` is the row of the pressure's zero mean, or None. The constant pressure and the sum of the ``continuity``
    rows are the null vectors of the rest: the gauge unknown follows from that sum, one pressure is held at zero and the
    mean is subtracted. With ``field`` the last unknown, the spanwise electric field, is eliminated by its column.
    """
    size = system.shape[0]
    dense = [k for k in (gauge, size-1 if field else None) if k is not None]
    keep = np.setdiff1d(np.arange(size), dense+([] if gauge is None else [continuity.start]))
    try:
        factor = splu(system[keep][:, keep]) if dense else splu(system)
    except RuntimeError as exc:
        raise ValueError(f"the coupled flow and current system is singular: {exc}") from exc
    if not dense:
        return factor.solve
    mean = None if gauge is None else system[[gauge]].toarray()[0, continuity]

    def inner(right):
        """The solution without the spanwise field."""
        right, x = right.copy(), np.zeros(size)
        if gauge is not None:
            x[gauge] = right[continuity].sum()/mean.sum()
            right[continuity] -= x[gauge]*mean
        x[keep] = factor.solve(right[keep])
        if gauge is not None:
            x[continuity] += (right[gauge]-mean@x[continuity])/mean.sum()
        return x

    if not field:
        return inner
    column, row = system[:, [size-1]].toarray()[:, 0], system[[size-1]].toarray()[0]
    corner, column[-1], row[-1] = column[-1], 0.0, 0.0
    response = inner(column)
    pivot = corner-row@response
    if not abs(pivot) > 1e-13*(abs(corner)+abs(row)@abs(response)):                     # rounding is all that is left
        raise ValueError("the coupled flow and current system is singular: nothing sets the spanwise electric field")

    def solve(right):
        x = inner(np.append(right[:-1], 0.0))
        value = (right[-1]-row@x)/pivot
        x -= value*response
        x[-1] = value
        return x
    return solve


class _Coupled:
    def __init__(self, flow, electric):
        self.flow, self.electric = flow, electric
        index = electric.index
        rows = np.flatnonzero(index >= 0)
        self.traces = int(index.max(initial=-1))+1
        self.reduce = coo_array((np.ones(len(rows)), (rows, index[rows])), shape=(len(index), self.traces)).tocsr()
        self.linear = (flow.viscous+electric.uu).tocsr()

    def residual(self, u, p, gauge, trace, convection, load=None):
        """The residuals of momentum, continuity, gauge and charge, and the largest of them over its own scale."""
        f, e = self.flow, self.electric
        load = f.load if load is None else load
        B = f.divergence
        operator = self.linear if convection is None else self.linear+convection
        momentum = operator@u+B.T@p+e.ut@trace-load-e.load_u
        size = abs(operator)@abs(u)+abs(B.T)@abs(p)+abs(e.ut)@abs(trace)+abs(load)+abs(e.load_u)
        mass = B@u+(gauge*f.mean if f.enclosed else 0.0)
        charge = self.reduce.T@(e.tu@u+e.tt@trace-e.load_t)
        charges = self.reduce.T@(abs(e.tu)@abs(u)+abs(e.tt)@abs(trace)+abs(e.load_t))
        norm = 0.0
        for r, s in ((momentum[f.free], size[f.free]), (mass, abs(B)@abs(u)), (charge, charges)):
            bound = float(np.max(s, initial=0.0))
            if bound > 0:
                norm = max(norm, float(np.max(abs(r), initial=0.0))/bound)
        return norm

    def solve(self, matrix, load):
        f, e = self.flow, self.electric
        B, free, u, given = f.divergence, f.free, f.values.copy(), e.given
        blocks = [[matrix[free][:, free], B[:, free].T, None, (e.ut@self.reduce)[free]],
                  [B[:, free], None, None, None], [None, None, None, None],
                  [(self.reduce.T@e.tu)[:, free], None, None, self.reduce.T@e.tt@self.reduce]]
        right = [(load+e.load_u-matrix@u-e.ut@given)[free], -(B@u), np.zeros(0),
                 self.reduce.T@(e.load_t-e.tu@u-e.tt@given)]
        if f.enclosed:
            blocks[1][2], blocks[2][1], right[2] = csr_array(f.mean[:, None]), csr_array(f.mean[None]), np.zeros(1)
        keep = [i for i in range(4) if len(right[i])]
        system = block_array([[blocks[i][j] for j in keep] for i in keep], format="csc")
        right = np.concatenate([right[i] for i in keep])
        rows = len(free)
        gauge_row = rows+B.shape[0] if f.enclosed else None
        solve = _bordered(system, slice(rows, rows+B.shape[0]), gauge_row,
                          isinstance(e, SpanwiseField) and self.traces == 1)
        x = solve(right)
        for _ in range(REFINEMENT_STEPS):
            x += solve(right-system@x)
        if not np.all(np.isfinite(x)):
            raise ValueError("the coupled flow and current system is singular or ill-conditioned")
        a, b = len(free), len(free)+B.shape[0]
        u[free] = x[:a]
        gauge = float(x[b]) if f.enclosed else 0.0
        return u, x[a:b], gauge, self.reduce@x[b+int(f.enclosed):]+given


def power_imbalance(flow, electric, u, p, trace, joule, supplied):
    """The gap of the power balance over its largest term.

    The boundary forces, prescribed velocities included, and the loads do the work that viscosity, the currents and
    the convection of kinetic energy take, less what the electrodes supply.
    """
    convection = 0*u if flow.oseen is None else flow.oseen(u)@u
    viscous = float(u@(flow.viscous@u))
    force = flow.viscous@u+convection+flow.divergence.T@p+electric.uu@u+electric.ut@trace-electric.load_u
    held = np.ones(len(u), dtype=bool)
    held[flow.free] = False
    work = float(u@flow.load)+float(u[held]@(force-flow.load)[held])
    terms = (work, supplied, -viscous, -joule, -float(u@convection))
    largest = max(map(abs, terms))
    return abs(sum(terms))/largest if largest > 0 else 0.0


def _rounding(residual):
    return (f"the direct solve of the last linear system left a normalized residual of {residual:.3e}, above the "
            f"tolerance {TOLERANCE:g}: rounding, not a flow rate that is too high, stops it here; it "
            "depends on the magnetic field and the mesh")


def solve_coupled(flow, electric, *, initial_velocity=None):
    """Picard, then Newton, on velocity, pressure and trace together: (u, p, trace, history).

    The current is part of every linear system. A force taken from the last step's current would diverge at
    large interaction parameters.
    """
    coupled = _Coupled(flow, electric)
    history = []
    if initial_velocity is None:
        u, p, gauge, trace = coupled.solve(coupled.linear, flow.load)
        if flow.oseen is None:
            history.append(coupled.residual(u, p, gauge, trace, None))
            if history[-1] > TOLERANCE:
                raise MhdConvergenceError(f"the flow without inertia is linear, and {_rounding(history[-1])}", history)
            return u, p, trace, history
    else:
        u = initial_velocity
    for step in range(PICARD_STEPS):
        convection = flow.oseen(u)
        new, p, gauge, trace = coupled.solve(coupled.linear+convection, flow.load)
        update = np.max(abs(new-u))/max(np.max(abs(new)), np.finfo(float).tiny)
        u = new
        history.append(coupled.residual(u, p, gauge, trace, flow.oseen(u)))
        if history[-1] <= TOLERANCE:
            return u, p, trace, history
        if update < PICARD_UPDATE:
            break
    slow = 0
    for step in range(NEWTON_STEPS):
        convection = flow.oseen(u)
        tangent, load = convection+flow.newton(u), flow.load+convection@u
        u, p, gauge, trace = coupled.solve(coupled.linear+tangent, load)
        history.append(coupled.residual(u, p, gauge, trace, flow.oseen(u)))
        if history[-1] <= TOLERANCE:
            return u, p, trace, history
        slow = slow+1 if not history[-1] <= STAGNATION[1]*history[-2] else 0
        if slow >= STAGNATION[0]:
            break
    linear = coupled.residual(u, p, gauge, trace, tangent, load)
    raise MhdConvergenceError(
        f"no convergence in {len(history)} steps (normalized residual {history[-1]:.3e}, tolerance {TOLERANCE:g}); "
        + ("start from the solution at a lower flow rate through initial_velocity" if linear <= TOLERANCE else
           _rounding(linear)), history)
