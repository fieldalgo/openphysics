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

A thin conducting wall of sheet conductance S takes the current J . n up and carries it along itself:
int S grad_s psi . grad_s psi' = int J . n psi' for a surface potential psi that is quadratic and continuous over all
walls, round corners too. J . n is linear on a face, so the trace there is the L2 projection of psi on linear functions.
"""
from collections.abc import Mapping
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.sparse import block_array, coo_array, csr_array, diags_array, eye_array, kron
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackError, LinearOperator, eigs
from .core.eigen import arpack_rng, arpack_search
from .core.solve import splu

from ._mhd_ordering import PIVOTING, PIVOTING_LIMIT, REFINEMENTS, RESIDUAL, row_residual
from ._public import refuse_text
from .core.checks import finite_scalar, real_array, refuse_live
from .core.quadrature import triangle_product_rule

__all__ = ["Electrode", "FaceTable", "FlowSystem", "MhdConvergenceError", "MhdSteadyStatesWarning", "MhdWallWarning", "PotentialTrace",
           "SpanwiseField", "Wall", "WallSurface", "face_table", "power_imbalance", "read_electrodes", "read_walls",
           "solve_coupled", "velocity_mass", "wall_scale",
           "warn_steady_states", "warn_walls"]

PICARD_STEPS = 5
PICARD_UPDATE = 1e-2
NEWTON_STEPS = 25
TOLERANCE = 1e-12
STAGNATION = (5, 0.9)
REFINEMENT_STEPS = 2
#: the last correction of the velocity over the velocity, above which rounding has taken a motion that a weak current alone resists:
#: the answer is then wrong by up to some 25 times as much
LOST = 3e-4
#: viscous and magnetic forces below this many times the loads are the rounding of a liquid at rest: a motion that a weak current alone
#: resists would make them larger by the inverse of its resistance, 1e8 and more
AT_REST = 1.0
#: S/(sigma L), L the body's extent, above which a wall between electrodes loses its charge balance to rounding: it
#: passes 1e-9 of the largest face current at about 1e10, and the solve fails at 1e12
MAX_JOINING_RATIO = 1e8
#: S/(sigma L) below which a thin wall insulates: its equation would be lost in rounding
MIN_WALL_RATIO = 1e-10


class MhdConvergenceError(RuntimeError):
    """The coupled iteration did not reach its tolerance; ``history`` has the normalized residual of every step."""

    def __init__(self, reason, history):
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(float(r) for r in history)


class MhdSteadyStatesWarning(UserWarning):
    """A flow with inertia that a current alone holds may have further steady states, or the one returned is not stable.
    ``unstable`` tells that a small disturbance of it grows in time; no other state is then sought. ``other_velocity`` is the
    largest velocity component (m/s) of another one that was found, None where none was sought or a start did not converge."""

    other_velocity, unstable = None, False


class MhdWallWarning(UserWarning):
    """A thin wall that joins electrodes conducts so well that rounding spoils its balance; ``tag`` names it."""

    def __init__(self, message, tag=None):
        super().__init__(message)
        self.tag = tag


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


@dataclass(frozen=True)
class Wall:
    """A thin conducting wall: its ``tag``, ``faces`` and sheet conductance in S, wall conductivity times thickness."""

    tag: str
    faces: np.ndarray
    conductance: float


def wall_scale(nodes, cells, conductivity):
    """S, the largest conductivity times the extent of the body: a wall's sheet conductance is compared with it."""
    return float(np.max(conductivity))*float(np.max(np.ptp(nodes[np.unique(cells)], axis=0)))


def read_walls(conductance, electrodes, faces_of, scale):
    """The walls of {tag: sheet conductance}; one of 0, or below MIN_WALL_RATIO ``scale``, insulates and is left out."""
    name = "wall_sheet_conductance"
    refuse_text(name, conductance)
    if conductance is not None and not isinstance(conductance, Mapping):
        raise ValueError(f"{name} must map boundary tags to sheet conductances in S")
    owner = {face: electrode.label for electrode in electrodes for face in electrode.faces.tolist()}
    out = []
    for tag, value in (conductance or {}).items():
        refuse_live(value, name)
        value = finite_scalar(value, f"{name}[{tag!r}]")
        if value < 0:
            raise ValueError(f"{name}[{tag!r}] must be >= 0")
        faces = np.unique(faces_of(tag, name))
        for face in faces.tolist():
            if face in owner:
                raise ValueError(f"{name}: {tag!r} shares a face with {owner[face]!r}, which has another electrical "
                                 "condition")
            owner[face] = tag
        if value > 0 and value >= MIN_WALL_RATIO*scale:
            out.append(Wall(tag, faces, value))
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


def _surface_shapes(points):
    """(Q, n) quadratic shape functions, vertices first, at barycentric (Q, d) points of an edge or a triangle."""
    pairs = ((0, 1),) if points.shape[1] == 2 else ((0, 1), (1, 2), (2, 0))
    return np.column_stack([points*(2*points-1), *(4*points[:, i]*points[:, j] for i, j in pairs)])


def _surface_slopes(points):
    """(Q, n, d) derivatives of ``_surface_shapes`` with respect to the barycentric coordinates."""
    count, d = points.shape
    pairs = ((0, 1),) if d == 2 else ((0, 1), (1, 2), (2, 0))
    out = np.zeros((count, d+len(pairs), d))
    for i in range(d):
        out[:, i, i] = 4*points[:, i]-1
    for k, (i, j) in enumerate(pairs):
        out[:, d+k, i], out[:, d+k, j] = 4*points[:, j], 4*points[:, i]
    return out


def _sampled(value, points):
    """(n,) V of a number or a callback at (n, d) points."""
    if not callable(value):
        return np.full(len(points), float(value))
    out = real_array(value(points.copy()), "prescribed_electric_potential callback")
    if out.shape != (len(points),):
        raise ValueError("a prescribed_electric_potential callback must give one value per point (n, d)")
    return out


class WallSurface:
    """The quadratic, continuous surface potential of the thin walls.

    ``faces`` (W,), ``dofs`` (W, n) surface unknowns of each face, its vertices then its edge midpoints, ``points``
    (S, d) their places, ``stiffness`` (S, S) int S grad_s psi . grad_s psi', ``projection`` (d, n) from the surface
    unknowns of a face to the trace unknowns of its sorted vertices.
    """

    def __init__(self, nodes, table, walls):
        self.walls = walls
        self.faces = np.concatenate([wall.faces for wall in walls])
        self.conductance = np.concatenate([np.full(len(wall.faces), wall.conductance) for wall in walls])
        corners = table.vertices[self.faces]
        d = corners.shape[1]
        self.vertices, places = np.unique(corners, return_inverse=True)
        places = places.reshape(corners.shape)
        pairs = [(0, 1)] if d == 2 else [(0, 1), (1, 2), (2, 0)]
        ends = np.sort(np.stack([corners[:, pair] for pair in pairs], axis=1), axis=2)
        self.edges, middle = np.unique(ends.reshape(-1, 2), axis=0, return_inverse=True)
        self.dofs = np.column_stack([places, len(self.vertices)+middle.reshape(len(corners), -1)])
        self.points = np.concatenate([nodes[self.vertices], nodes[self.edges].mean(axis=1)])
        self.size = len(self.points)
        rule, weights = _face_rule(d)
        moments = np.einsum("q,qa,qn->an", weights, rule, _surface_shapes(rule))
        self.projection = np.linalg.solve((1+np.eye(d))/(d*(d+1)), moments)
        x = nodes[corners]
        spans = x[:, 1:]-x[:, :1]                                                       # (W, d-1, d)
        gram = np.einsum("wai,wbi->wab", spans, spans)
        inner = np.einsum("wab,wbi->wai", np.linalg.inv(gram), spans)
        self.gradients = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)     # of the barycentrics
        self.area = np.sqrt(np.linalg.det(gram))/(d-1)
        slopes = np.einsum("qna,wai->wqni", _surface_slopes(rule), self.gradients)
        self._weights, self._slopes = self.area[:, None]*weights, slopes
        local = np.einsum("w,wq,wqni,wqmi->wnm", self.conductance, self._weights, slopes, slopes, optimize=True)
        self.stiffness = _matrix(local, self.dofs, self.dofs, (self.size, self.size))
        links = _matrix(np.ones((len(corners), 1, self.dofs.shape[1])), self.dofs[:, :1], self.dofs, (self.size,)*2)
        self.patch = connected_components(links, directed=False)[1]   # (S,) the connected wall of each unknown
        self._middle = np.einsum("na,wai->wni", _surface_slopes(np.full((1, d), 1/d))[0], self.gradients)

    def spread(self, trace_size, d):
        """(trace unknowns, surface unknowns) the trace on the wall faces."""
        rows = d*self.faces[:, None]+np.arange(d)
        return _matrix(np.broadcast_to(self.projection, (len(self.faces), *self.projection.shape)), rows, self.dofs,
                       (trace_size, self.size))

    def _differences(self, potential):
        local = potential[self.dofs]
        return local-local[:, :1]                              # a constant carries no current, not even by rounding

    def drops(self, potential):
        """The gradients of ``potential``, scaled so that the sum of the squares is ``joule``."""
        slope = np.einsum("wqni,wn->wqi", self._slopes, self._differences(potential))
        return (np.sqrt(self.conductance[:, None]*self._weights)[..., None]*slope).ravel()

    def joule(self, potential):
        slope = np.einsum("wqni,wn->wqi", self._slopes, self._differences(potential))
        return float(np.sum(self.conductance[:, None]*self._weights*np.sum(slope**2, axis=-1)))

    def heat(self, potential):
        """{tag: W/m^(d-1)} the Joule heat of each thin wall over its size: the mean over the wall."""
        slope = np.einsum("wqni,wn->wqi", self._slopes, self._differences(potential))
        power = np.sum(self.conductance[:, None]*self._weights*np.sum(slope**2, axis=-1), axis=1)
        ends = np.cumsum([len(wall.faces) for wall in self.walls])[:-1]
        return {wall.tag: float(a.sum()/b.sum()) for wall, a, b in zip(
            self.walls, np.split(power, ends), np.split(self.area, ends), strict=True)}

    def current(self, potential):
        """(W, d) A/m the sheet current at the middle of each face, which is its mean."""
        return -self.conductance[:, None]*np.einsum("wni,wn->wi", self._middle, self._differences(potential))

    def on(self, vertices, edges):
        """The surface unknowns at the given nodes and at the midpoints of the given (sorted) node pairs."""
        found = np.flatnonzero(np.isin(self.vertices, vertices))
        if not len(edges):
            return found
        base = int(max(self.edges.max(), edges.max()))+1
        middle = np.isin(self.edges@[base, 1], edges@[base, 1])
        return np.concatenate([found, len(self.vertices)+np.flatnonzero(middle)])

    def load(self, source):
        """int source psi' for a ``source``(tag, points (n, d)) in A/m^2 into the walls, for the tests."""
        d = self.points.shape[1]
        rule, _ = _face_rule(d)
        corners = self.points[self.dofs[:, :d]]
        place = np.einsum("qa,wai->wqi", rule, corners)
        out = np.zeros(self.size)
        start = 0
        for wall in self.walls:
            part = slice(start, start+len(wall.faces))
            start = part.stop
            value = source(wall.tag, place[part].reshape(-1, d)).reshape(place[part].shape[:2])
            local = np.einsum("wq,wq,qn->wn", self._weights[part], value, _surface_shapes(rule))
            np.add.at(out, self.dofs[part], local)
        return out


class PotentialTrace:
    """The current in the cells and the potential's trace on the faces: a field out of the plane in 2D, any in 3D.

    ``cross`` (T, Q, d, d) turns a velocity into u x B; ``basis`` (Q, n) are the velocity's shape functions,
    ``barycentric`` (Q, d+1) and ``weights`` (T, Q) the rule, ``dofs`` (T, n, d) the velocity unknowns.
    The matrices ``uu`` and ``ut`` are the force on the velocity rows, ``tu`` and ``tt`` the charge equation times -1.
    With ``walls`` the unknowns of the solve are the trace followed by the surface potential, and the trace on the
    walls' faces, held at zero there, follows from it (``physical``).
    """

    def __init__(self, nodes, cells, gradients, measure, faces, *, conductivity, cross, basis, barycentric, weights,
                 dofs, size, electrodes, walls=(), source=None, wall_source=None):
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
        self._rule = cross, basis, barycentric, weights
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
        self.surface = WallSurface(nodes, faces, walls) if walls else None
        self.wall_load = np.zeros(self.trace_size)      # an impressed current into the walls, for the tests
        self.shared = self._rims()
        if self.surface is not None:
            self._add_walls(wall_source)
        self._conditions()

    def _add_walls(self, wall_source):
        """Append the surface unknowns to the charge equation.

        They are the potential itself on a wall that joins several electrodes, one of them floating. On any other
        connected wall they are the potential at one reference point and the deviations from it: the stiffness of a good
        conductor then acts on the small deviations only, and the wall's own level is as well conditioned as a trace.
        """
        surface = self.surface
        self.reference = np.full(surface.size, -1)
        scale = wall_scale(self.nodes, self.cells, self.conductivity)
        start, ratios = 0, []
        for wall in surface.walls:
            dofs = surface.dofs[start:start+len(wall.faces)]
            ratios.append((wall.tag, dofs, wall.conductance/scale))
            start += len(wall.faces)
        self.strained = {}
        for patch in range(surface.patch.max()+1):
            members = np.flatnonzero(surface.patch == patch)
            touching = [(e, np.intersect1d(t-self.trace_size, members)) for e, t in zip(self.electrodes, self.shared)]
            touching = [(e, t) for e, t in touching if len(t)]
            if len(touching) > 1 and any(e.potential is None for e, _ in touching):
                self.strained.update({tag: ratio for tag, dofs, ratio in ratios
                                      if ratio > MAX_JOINING_RATIO and np.any(np.isin(dofs, members))})
                continue
            self.reference[members] = touching[0][1][0] if touching else members[0]
        moved = np.flatnonzero((self.reference >= 0) & (self.reference != np.arange(surface.size)))
        self._levels = np.unique(self.reference[self.reference >= 0])
        change = (eye_array(surface.size)+coo_array((np.ones(len(moved)), (moved, self.reference[moved])),
                                                    shape=(surface.size,)*2)).tocsr()
        keep = np.ones(surface.size)
        keep[self._levels] = 0.0                                     # a constant potential needs no current, exactly
        stiffness = diags_array(keep)@surface.stiffness@diags_array(keep)
        self._spread, self._change = surface.spread(self.trace_size, self.dimension), change
        spread = self._spread@change
        self.ut = block_array([[self.ut, self.ut@spread]], format="csr")
        self.tu = self.ut.T.tocsr()
        self.tt = block_array([[self.tt, self.tt@spread], [spread.T@self.tt, spread.T@self.tt@spread+stiffness]],
                              format="csr")
        pushed = np.zeros(surface.size) if wall_source is None else surface.load(wall_source)
        self.wall_load = np.concatenate([np.zeros(self.trace_size), pushed])
        self.load_t = np.concatenate([self.load_t, spread.T@self.load_t+change.T@pushed])

    def _deviation(self, trace):
        """The surface potential less the level of each connected wall."""
        out = trace[self.trace_size:].copy()
        out[self._levels] = 0.0
        return out

    def reduction(self):
        """(potential unknowns, independent ones) which of them move together, the given ones left out."""
        rows = np.flatnonzero(self.index >= 0)
        return coo_array((np.ones(len(rows)), (rows, self.index[rows])),
                         shape=(len(self.index), int(self.index.max(initial=-1))+1)).tocsr()

    def unbalanced(self, local):
        """(k, k) int sigma e_i . e_j for velocities ``local`` (T, unknowns, k) of the cells, e being the part of u x B that is
        not linear in the cell, which no potential here can balance."""
        cross, basis, barycentric, weights = self._rule
        d = self.dimension
        velocity = np.einsum("qn,tnck->tqck", basis, local.reshape(len(local), basis.shape[1], d, -1))
        field = np.einsum("tqcd,tqdk->tqck", cross, velocity)
        mass = (1+np.eye(d+1))/((d+1)*(d+2))
        moments = np.einsum("tq,qa,tqck->tack", weights/self.measure[:, None], barycentric, field)
        rest = field-np.einsum("qa,ab,tbck->tqck", barycentric, np.linalg.inv(mass), moments, optimize=True)
        scale = weights*self.conductivity[:, None]
        return np.einsum("tq,tqci,tqcj->ij", scale, rest, rest, optimize=True)

    def values(self, trace):
        """The potential's trace on every face, the walls' included, and the surface potential after it."""
        if self.surface is None:
            return trace
        surface = self._change@trace[self.trace_size:]
        return np.concatenate([trace[:self.trace_size]+self._spread@surface, surface])

    def physical(self, trace):
        """The trace unknowns of every face from the unknowns of the solve."""
        return self.values(trace)[:self.trace_size]

    def face_dofs(self, faces):
        return (self.dimension*faces[:, None]+np.arange(self.dimension)).ravel()

    def _conditions(self):
        surface = self.surface
        size = self.trace_size+(0 if surface is None else surface.size)
        index = np.zeros(size, dtype=int)
        self.given = np.zeros(size)
        first = 0
        if surface is not None:                         # the trace of these faces comes from the surface potential
            index[self.face_dofs(surface.faces)] = -1
            first = self.trace_size
        grounded, groups, levels = False, [], []
        for electrode, touched in zip(self.electrodes, self.shared):
            dofs = self.face_dofs(electrode.faces)
            # each point by its own wall: an electrode may touch several, with and without a level
            level = np.zeros(0, dtype=int)
            if len(touched):
                level = self.reference[touched-self.trace_size]
                level = np.where(level >= 0, self.trace_size+level, touched)
            if electrode.potential is None:
                index[touched[level != touched]] = -1         # no deviation from the level along the electrode's rim
                groups.append(np.concatenate([dofs, np.unique(level)]))
                continue
            value = electrode.potential
            if len(touched):
                index[touched] = -1
                self.given[touched] = _sampled(value, surface.points[touched-self.trace_size])
                index[level] = -1
                levels.append((touched, level))
            if callable(value):
                value = self._project(value, electrode.faces)
            index[dofs], self.given[dofs], grounded = -1, value, True
        for touched, level in levels:                   # deviations from the level, which is itself given
            moved = touched != level
            self.given[touched[moved]] -= self.given[level[moved]]
        if not grounded:                                # only differences of the potential matter: hold one unknown
            index[groups.pop(0) if groups else first] = -1
        for dofs in groups:
            index[dofs[1:]] = -2
        free = index == 0
        index[free] = np.arange(np.count_nonzero(free))
        for dofs in groups:
            index[dofs] = index[dofs[0]]
        self.index, self.grounded = index, grounded

    def _rims(self):
        """The surface unknowns on each electrode's rim, as unknowns of the solve; one wall point has one potential."""
        out = []
        for electrode in self.electrodes:
            if self.surface is None:
                out.append(np.zeros(0, dtype=int))
                continue
            corners = self.faces.vertices[electrode.faces]
            edges = np.zeros((0, 2), dtype=int)
            if self.dimension == 3:
                edges = np.unique(np.concatenate([corners[:, [0, 1]], corners[:, [1, 2]], corners[:, [0, 2]]]), axis=0)
            found = self.trace_size+self.surface.on(np.unique(corners), edges)
            for other, touched in zip(self.electrodes, out):
                both = np.intersect1d(found, touched)
                if not len(both):
                    continue
                place = self.surface.points[both-self.trace_size]
                if (electrode.potential is None or other.potential is None
                        or np.any(_sampled(electrode.potential, place) != _sampled(other.potential, place))):
                    raise ValueError(f"a thin wall joins the electrodes {other.label!r} and {electrode.label!r} at one "
                                     "point, where they have different or floating potentials")
            out.append(found)
        return out

    def _project(self, value, faces):
        """The trace unknowns of a callback: its L2 projection on each face.

        Interpolation at the vertices would leave an error of one sign on a face, and with it a second-order error
        in the current and the velocity; the projection's error has no mean and no moment.
        """
        d = self.dimension
        points, weights = _face_rule(d)                                              # (Q, d) barycentric, sum 1
        corners = self.nodes[self.faces.vertices[faces]]
        places = np.einsum("qa,fac->fqc", points, corners)
        sampled = _sampled(value, places.reshape(-1, d))
        moments = np.einsum("q,qa,fq->fa", weights, points, sampled.reshape(places.shape[:2]))
        mass = (1+np.eye(d))/(d*(d+1))
        return np.linalg.solve(mass, moments.T).T.ravel()

    def _drive(self, u, trace):
        return (np.einsum("tij,tj->ti", self.emf, u[self.dofs])+self.source
                - np.einsum("tij,tj->ti", self.jump, self.physical(trace)[self.trace_dofs]))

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

    def wall_joule(self, trace):
        """W, the Joule power of the thin walls."""
        return 0.0 if self.surface is None else self.surface.joule(self._deviation(trace))

    def wall_drops(self, trace):
        """The thin walls' currents, scaled so that the sum of the squares is ``wall_joule``."""
        return self.surface.drops(self._deviation(trace))

    def wall_heat(self, trace):
        """{tag: W/m^2} the mean Joule heat of each thin wall."""
        return {} if self.surface is None else self.surface.heat(self._deviation(trace))

    def wall_currents(self, trace):
        """{tag: (F, d) A/m} the sheet current of every thin wall, in the order of its faces in ``surface.walls``."""
        if self.surface is None:
            return {}
        current, start, out = self.surface.current(self._deviation(trace)), 0, {}
        for wall in self.surface.walls:
            out[wall.tag] = current[start:start+len(wall.faces)]
            start += len(wall.faces)
        return out

    def supply(self, current, trace):
        """The current that must be fed in at each trace unknown and point of the walls: zero but at the electrodes and
        their rims."""
        flux = np.bincount(self.trace_dofs.ravel(), self.outward(current).ravel(), self.trace_size)
        if self.surface is None:
            return -flux
        fed = self.surface.stiffness@self._deviation(trace)-self._spread.T@flux
        return np.concatenate([-flux, fed])-self.wall_load

    def electrode_currents(self, current, trace):
        """{label: current into the fluid} and the power that the prescribed potentials supply."""
        supply, values = self.supply(current, trace), self.values(trace)
        currents, power = {}, 0.0
        for electrode, touched in zip(self.electrodes, self.shared):
            dofs = np.concatenate([self.face_dofs(electrode.faces), touched])
            currents[electrode.label] = float(supply[dofs].sum())
            if electrode.potential is not None:
                power += float(supply[dofs]@values[dofs])
        return currents, power


class SpanwiseField:
    """2D with the field in the plane: the current flows out of the plane, J = sigma (E + (u x B)_z), with one number E.

    ``cross`` (T, Q, 2) turns a velocity into (u x B)_z. ``electric_field`` is E in V/m, or None for no net current.
    ``wall`` in S m is the walls' sheet conductance times their length in the plane: a thin wall carries S E.
    ``sheets`` {tag: S} are their conductances.
    """

    trace_size = 1

    def __init__(self, *, conductivity, cross, basis, weights, dofs, size, electric_field, wall=0.0,
                 sheets=None):
        self.wall, self.sheets = wall, sheets or {}
        self.dofs, self.size = dofs.reshape(len(dofs), -1), size
        self.measure, self.weights = weights, weights*conductivity[:, None]
        self.conductivity = conductivity
        self.emf = np.einsum("tqd,qn->tqnd", cross, basis).reshape(*weights.shape, -1)
        self.uu = _matrix(np.einsum("tq,tqi,tqj->tij", self.weights, self.emf, self.emf, optimize=True),
                          self.dofs, self.dofs, (size, size))
        column = np.bincount(self.dofs.ravel(), np.einsum("tq,tqi->ti", self.weights, self.emf).ravel(), size)
        self.ut, self.tu = csr_array(column[:, None]), csr_array(column[None])
        self.tt = csr_array([[float(self.weights.sum())+wall]])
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

    def wall_joule(self, trace):
        return self.wall*float(trace[0])**2

    def wall_heat(self, trace):
        """{tag: W/m^2} the Joule heat of each thin wall."""
        return {tag: conductance*float(trace[0])**2 for tag, conductance in self.sheets.items()}

    def net(self, current, trace):
        """A, the current through the whole plane, that of the walls included."""
        return float(np.sum(self.measure*current))+self.wall*float(trace[0])


# -- the coupled solve --------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class FlowSystem:
    """What the solve needs of a Taylor-Hood system.

    ``viscous`` and ``divergence`` matrices, the ``load``, the start ``values`` with the prescribed velocities, the
    ``free`` velocity unknowns, the pressure's mean weights ``mean`` when the flow is ``enclosed``, and the convection
    ``oseen(u)`` and its Newton part ``newton(u)`` (None without inertia). ``ordering``, in 3D, is the
    ``_mhd_ordering.Ordering`` of its solves; without one SuperLU orders and pivots. ``mass``() is int rho v . w, for
    the growth of a disturbance in time.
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
    ordering: object = None
    mass: object = None


def velocity_mass(cells, weights, values, size, d, *, by_node):
    """int rho v . w as a matrix, of ``weights`` (T, Q) with the density in them and the basis ``values`` (Q, n): the unknowns
    go node by node, or (``by_node`` false) component by component."""
    local = np.einsum("tq,qi,qj->tij", weights, values, values, optimize=True)
    rows = np.broadcast_to(cells[:, :, None], local.shape)
    one = coo_array((local.ravel(), (rows.ravel(), np.swapaxes(rows, 1, 2).ravel())), shape=(size, size))
    return (kron(one, eye_array(d)) if by_node else kron(eye_array(d), one)).tocsr()


def _bordered(system, continuity, gauge, field, factorize=None):
    """A solver of ``system`` that keeps its dense rows and columns out of the factorization, where they fill it.

    ``gauge`` is the row of the pressure's zero mean, or None. The constant pressure and the sum of the ``continuity``
    rows are the null vectors of the rest: the gauge unknown follows from that sum, one pressure is held at zero and the
    mean is subtracted. With ``field`` the last unknown, the spanwise electric field, is eliminated by its column.
    ``factorize``(matrix, its rows of ``system``) returns the solver of the rest, in place of SuperLU's own.
    """
    size = system.shape[0]
    dense = [k for k in (gauge, size-1 if field else None) if k is not None]
    keep = np.setdiff1d(np.arange(size), dense+([] if gauge is None else [continuity.start]))
    try:
        if factorize is not None:
            solve_rest = factorize(system[keep][:, keep], keep)
        else:
            solve_rest = (splu(system[keep][:, keep]) if dense else splu(system)).solve
    except RuntimeError as exc:
        raise ValueError(f"the coupled flow and current system is singular: {exc}") from exc
    if not dense:
        return solve_rest
    mean = None if gauge is None else system[[gauge]].toarray()[0, continuity]

    def inner(right):
        """The solution without the spanwise field."""
        right, x = right.copy(), np.zeros(size)
        if gauge is not None:
            x[gauge] = right[continuity].sum()/mean.sum()
            right[continuity] -= x[gauge]*mean
        x[keep] = solve_rest(right[keep])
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
        self.places = None
        self.lost = 0.0                      # the last correction of the velocity over the velocity, in the last solve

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

    def _places(self, continuity, gauge):
        """Where every unknown lies, for the order of the elimination in 3D."""
        if self.places is None:
            e = self.electric
            nodes, d = self.flow.ordering.nodes, e.dimension
            trace = np.repeat(e.nodes[e.faces.vertices].mean(axis=1), d, axis=0)
            if e.surface is not None:
                trace = np.concatenate([trace, e.surface.points])
            members = self.reduce.tocsc()
            self.places = np.concatenate([nodes[self.flow.free//d], nodes[:continuity.stop-continuity.start],
                                          nodes[:int(gauge is not None)], trace[members.indices[members.indptr[:-1]]]])
        return self.places

    def _ordered(self, system, right, continuity, gauge):
        """The solution without pivoting, or None when it fails and the factorization with pivoting has to answer."""
        ordering = self.flow.ordering
        if ordering.used == PIVOTING:                                                    # it failed in an earlier step
            return None
        self._places(continuity, gauge)
        pressure = np.zeros(len(self.places), dtype=bool)
        pressure[continuity] = True
        residual = np.inf
        try:
            solve = _bordered(system, continuity, gauge, False,
                              lambda matrix, keep: ordering.factor(matrix, self.places[keep], pressure[keep]))
        except ValueError:                                                                  # a pivot was exactly zero
            solve = None
        if solve is not None:
            x = solve(right)
            for step in range(REFINEMENTS[1]):
                correction = solve(right-system@x)
                x += correction
                residual = row_residual(system, x, right)
                if step+1 >= REFINEMENTS[0] and residual <= RESIDUAL or not np.isfinite(residual):
                    break
            if residual <= RESIDUAL:
                self._keep(correction, x)
                return x
        if system.shape[0] > PIVOTING_LIMIT:
            raise ValueError(f"the solve without pivoting leaves a residual of {residual:.1e} (limit {RESIDUAL:g}), "
                             f"and the one with pivoting needs too much memory for {system.shape[0]} equations, more "
                             f"than {PIVOTING_LIMIT}: check that every electrode, wall and outlet is as intended, or "
                             "coarsen the mesh")
        ordering.used, ordering.failed = PIVOTING, residual
        return None

    def _keep(self, correction, x):
        n = len(self.flow.free)
        self.lost = float(np.max(abs(correction[:n]), initial=0.0)/max(np.max(abs(x[:n]), initial=0.0), np.finfo(float).tiny))

    def refuse_lost(self, u):
        """ValueError when the velocity is known to a few digits at most: a rigid motion that a weak current alone resists takes
        them. A liquid at rest, whose velocity is rounding itself, is not judged."""
        f, e = self.flow, self.electric
        if not self.lost > LOST:
            return
        moving = float(np.max(abs(self.linear)@abs(u)))
        if moving > AT_REST*float(np.max(abs(f.load)+abs(e.load_u)+abs(self.linear)@abs(f.values)+abs(e.ut)@abs(e.given))):
            raise ValueError(
                f"the current that alone holds the fluid as a whole is too weak: the velocity conditions leave it free to move, and the solve "
                f"loses its velocity in rounding (the last correction still changed it by {self.lost:.1e} of itself). Hold it somewhere with "
                "prescribed_velocity (a wall, an inflow or a symmetry plane), or through electrodes or conducting walls")

    def _system(self, matrix, load):
        """(system, right side, the rows of continuity, the gauge's row or None, the velocity with its held values)."""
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
        return system, right, slice(rows, rows+B.shape[0]), rows+B.shape[0] if f.enclosed else None, u

    def solve(self, matrix, load):
        f, e = self.flow, self.electric
        system, right, continuity, gauge_row, u = self._system(matrix, load)
        x = None if f.ordering is None else self._ordered(system, right, continuity, gauge_row)
        if x is None:
            solve = _bordered(system, continuity, gauge_row, isinstance(e, SpanwiseField) and self.traces == 1)
            x = solve(right)
            for _ in range(REFINEMENT_STEPS):
                correction = solve(right-system@x)
                x += correction
            self._keep(correction, x)
        if not np.all(np.isfinite(x)):
            raise ValueError("the coupled flow and current system is singular or ill-conditioned")
        a, b = continuity.start, continuity.stop
        u[f.free] = x[:a]
        gauge = float(x[b]) if f.enclosed else 0.0
        return u, x[a:b], gauge, self.reduce@x[b+int(f.enclosed):]+e.given

    def grows(self, u):
        """The rate in 1/s at which a small disturbance of the steady state ``u`` grows by the linearized equations, 0 where every one
        dies out, None when that is not found: the fastest growth among the slowest disturbances."""
        found = self.slowest(u)
        if found is None:
            return None
        growing = found[found.real < -GROWTH*abs(found)]
        return float(np.max(-(1/growing).real, initial=0.0))

    def slowest(self, u):
        """The times 1/s in seconds, complex, in which the slowest small disturbances of ``u`` die out as exp(-s t), or grow where
        the real part is negative; None when they are not found. With J the tangent at ``u`` and M the mass, J v = s M v: the
        values of 1/s of largest size come from one factorization of J."""
        f, e = self.flow, self.electric
        n = len(f.free)
        try:
            system, _right, continuity, gauge, _u = self._system(self.linear+f.oseen(u)+f.newton(u), f.load)
            solve = self._factored(system, continuity, gauge)
            if solve is None:
                return None
            mass = f.mass()[f.free][:, f.free]

            def response(v):
                right = np.zeros(system.shape[0])
                right[:n] = mass@np.ravel(v)
                x = solve(right)
                return (x+solve(right-system@x))[:n]
            if n <= SLOWEST[1]:
                found = np.linalg.eigvals(np.column_stack([response(row) for row in np.eye(n)]))
                found = found[abs(found) > 1e-9*abs(found).max()]
            else:
                found = arpack_search(eigs, LinearOperator((n, n), matvec=response, dtype=float), k=SLOWEST[0], which="LM",
                                      v0=np.random.default_rng(0).standard_normal(n), ncv=SLOWEST[1], tol=1e-6,
                                      return_eigenvectors=False, **arpack_rng("eigs"))
        except (ValueError, RuntimeError, ArpackError, MemoryError, np.linalg.LinAlgError):
            return None
        return found if np.all(np.isfinite(found)) else None

    def _factored(self, system, continuity, gauge):
        """A solver of ``system``, without pivoting in 3D unless that loses it; None where the one with pivoting does not fit."""
        f, e = self.flow, self.electric
        if f.ordering is not None and f.ordering.used != PIVOTING:
            pressure = np.zeros(len(self._places(continuity, gauge)), dtype=bool)
            pressure[continuity] = True
            try:
                solve = _bordered(system, continuity, gauge, False,
                                  lambda matrix, keep: f.ordering.factor(matrix, self.places[keep], pressure[keep]))
                right = system@np.random.default_rng(0).standard_normal(system.shape[0])
                x = solve(right)
                x += solve(right-system@x)
                if row_residual(system, x, right) <= DISTURBED:
                    return solve
            except ValueError:                                                              # a pivot was exactly zero
                pass
            if system.shape[0] > PIVOTING_LIMIT:
                return None
        return _bordered(system, continuity, gauge, isinstance(e, SpanwiseField) and self.traces == 1)


def warn_walls(electric, *, stacklevel):
    """Warn of the walls whose conductance is too large for the potentials they join."""
    for tag, ratio in getattr(electric, "strained", {}).items():
        warnings.warn(MhdWallWarning(
            f"the thin wall {tag!r} joins electrodes, one of them floating, with a conductance ratio S/(sigma L) of "
            f"{ratio:.1e}, above {MAX_JOINING_RATIO:.0e}: rounding spoils its current; make the wall and "
            "the electrodes one group of floating_electrodes, which a wall this good equals", tag),
            stacklevel=stacklevel+1)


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


def solve_coupled(flow, electric, *, initial_velocity=None, loose=False):
    """``_iterate``; where a current alone holds the fluid as a whole (``loose``), an answer that lost its velocity in rounding is refused."""
    coupled = _Coupled(flow, electric)
    solution = _iterate(coupled, initial_velocity)
    if loose:
        coupled.refuse_lost(solution[0])
    return solution


#: iterations from which the stability of a flow that a current alone holds is looked at, and from which a stable one is looked at for
#: further steady states (both from any number when the caller gave the start: from a known answer the iteration is short), the multiples of its velocity that the further solves start from, and the part
#: of the velocity by which a state counts as another one
STABLE_FROM, STATES_FROM, STARTS, ANOTHER = 3, 5, (-2.0, -0.4), 0.01
#: of the slowest disturbances, how many are looked at and how many vectors the search keeps; the part of its size by which one must
#: grow; and the residual that their solves may leave
SLOWEST, GROWTH, DISTURBED = (20, 48), 1e-6, 1e-8
#: a further solve stops once it is within this part of the known state: it has come back
BACK = ANOTHER


def warn_steady_states(flow, electric, solution, loose, *, started=False, stacklevel):
    """Warn where a flow with inertia, held as a whole by a current alone (``loose``), is at an unstable steady state, has
    another one, or does not converge from another start. The stability costs one factorization; a flow that is stable is solved up to
    twice more; every other one costs nothing. The solution stays. started: whether the caller gave ``initial_velocity``."""
    u, history = solution[0], solution[3]
    if not loose or flow.oseen is None or (len(history) < STABLE_FROM and not started):
        return
    top = float(np.max(abs(u)))
    weak = ("Only the current holds the liquid as a whole here, and its inertia is large. Compare with mass_density=0, which has one "
            "answer: where the two are far apart, inertia decides the velocity, and the one returned may be the wrong state")
    seek = ("Start from a flow that you know through initial_velocity, as one solved at a lower density, or hold the liquid with "
            "prescribed_velocity")
    grows = _Coupled(flow, electric).grows(u)
    if grows:
        told = MhdSteadyStatesWarning(
            f"the steady state returned, with a largest velocity component of {top:.4g} m/s, is unstable on this mesh: a small disturbance "
            f"of it grows in time, by a factor of e in {1/grows:.3g} s or less, and a flow would leave it, for another steady state or for an "
            "unsteady motion. Do not use it as the flow "
            f"that occurs; that takes a run in time, which this solver does not have, or another start. {seek}. {weak}")
        told.unstable = True
        warnings.warn(told, stacklevel=stacklevel+1)
        return
    if len(history) < STATES_FROM and not started:
        return
    stable = "" if grows is None else ("The one returned is stable on this mesh, a small disturbance of it dies out; on a finer one that can "
                                            "change. ")
    ordering, kept = flow.ordering, None if flow.ordering is None else (flow.ordering.used, flow.ordering.failed)
    other, stopped, unfinished = None, False, False                                     # other: (its velocity, its start, whether it grows)
    for start in STARTS:
        try:
            found = _iterate(_Coupled(flow, electric), start*u, known=u)
        except (ValueError, MhdConvergenceError):
            stopped = True
            continue
        except MemoryError:
            unfinished = True
            break
        if found is None:
            continue
        v = found[0]
        size = float(np.max(abs(v)))
        if np.max(abs(v-u)) > ANOTHER*max(size, top):
            unsteady = _Coupled(flow, electric).grows(v)
            if other is None or unsteady == 0:
                other = size, start, unsteady
            if not unsteady:                                                            # one that could occur ends the search
                break
    if ordering is not None:
        ordering.used, ordering.failed = kept
    if other is not None:
        size, start, unsteady = other
        found = f"from {start:g} times the velocity returned the iteration converges to one of {size:.4g} m/s"
        if unsteady == 0:
            words = (f"this flow has more than one steady state: the one returned has a largest velocity component of {top:.4g} m/s, and "
                     f"{found}, which is stable on this mesh too. {stable}Which of them occurs depends on how the flow began. To get the other, give that "
                     f"multiple as initial_velocity; to choose, start from a flow that you know. {weak}")
        else:
            words = (f"this flow has more than one steady state: the one returned has a largest velocity component of {top:.4g} m/s, and "
                     f"{found}"+(", which is unstable on this mesh: a flow would leave it" if unsteady else "")
                     + f". {stable}Which one comes back can depend on rounding. {seek}. {weak}")
        told = MhdSteadyStatesWarning(words)
        told.other_velocity = size
        warnings.warn(told, stacklevel=stacklevel+1)
    elif stopped:
        warnings.warn(MhdSteadyStatesWarning(
            f"this flow may have more than one steady state: from another start the iteration does not converge. {stable}{seek}. {weak}"),
            stacklevel=stacklevel+1)
    elif unfinished:
        warnings.warn(MhdSteadyStatesWarning(
            f"whether this flow has more than one steady state is not known: a solve from another start ran out of memory. {stable}{seek}. "
            f"{weak}"), stacklevel=stacklevel+1)


def _iterate(coupled, initial_velocity, known=None):
    """Picard, then Newton, on velocity, pressure and trace together: (u, p, trace, history).

    The current is part of every linear system. A force taken from the last step's current would diverge at
    large interaction parameters. None once the velocity is back within BACK of a ``known`` one.
    """
    flow, history = coupled.flow, []

    def back():
        return known is not None and np.max(abs(u-known)) <= BACK*np.max(abs(known))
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
        if back():
            return None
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
        if back():
            return None
        slow = slow+1 if not history[-1] <= STAGNATION[1]*history[-2] else 0
        if slow >= STAGNATION[0]:
            break
    linear = coupled.residual(u, p, gauge, trace, tangent, load)
    raise MhdConvergenceError(
        f"no convergence in {len(history)} steps (normalized residual {history[-1]:.3e}, tolerance {TOLERANCE:g}); "
        + ("start from the solution at a lower flow rate through initial_velocity" if linear <= TOLERANCE else
           _rounding(linear)), history)
