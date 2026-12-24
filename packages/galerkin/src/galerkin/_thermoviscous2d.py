# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Element integrals, boundary data and solves behind ``galerkin.thermoviscous_acoustics``.

Package-private, SI units, time dependence exp(-i omega t). ``Boundary`` sorts the exterior edges of a planar or
(r, z) triangle mesh by condition; ``solve_full`` is the linearised Navier-Stokes-Fourier system (P2 velocity and
temperature, P1 pressure) and ``solve_layer`` the P2 Helmholtz equation with the boundary-layer wall condition.

The full system is complex symmetric: momentum is tested with v, continuity with -q and the energy equation with
-theta / T0. Powers are written with real and imaginary parts, x_r . A x_r + x_i . A x_i, for real symmetric A.
"""
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from scipy.special import jve

from . import _p2_geometry as _p2
from ._public import refuse_text
from .core.checks import refuse_live
from .core.triangles import triangle_geometry
from .mesh import Mesh

UNTAGGED = "untagged"           # the key of exterior edges on no named wall tag in the per-wall results
CORNER_TURN = np.pi / 6         # wall edges that turn by more than this meet at a corner, not on a curve
AXIS_TOLERANCE = 1e-12           # a node within this share of the largest r lies on the axis (as in axisymmetric_tm0)
LAYER_SAMPLES = 200_000         # most sample points of ``Boundary.layer_steps``
_HOOP_RULE = 12                 # Gauss-Duffy rule of the 1/r integrals, collapsed at the vertex of smallest r
_REFINEMENT_STEPS = 2
# Always on; the registered error injections of the tests turn them off, and each must break a gate.
_HOOP_STRESS = True             # the u_r / r part of the viscous stress and strain
_DIVERGENCE_R_TERM = True       # the u_r / r part of div u in the continuity equation

_S, _SW = np.polynomial.legendre.leggauss(5)
_S, _SW = (_S + 1) / 2, _SW / 2
_TRACE = np.stack([(1 - _S) * (1 - 2 * _S), _S * (2 * _S - 1), 4 * _S * (1 - _S)], axis=1)       # a, b, midpoint
_TRACE_SLOPE = np.stack([4 * _S - 3, 4 * _S - 1, 4 - 8 * _S], axis=1)                            # d/ds


@dataclass(frozen=True)
class Gas:
    """A gas at rest and the angular frequency; the derived layer thicknesses and the ratio of specific heats."""
    omega: float
    rho: float
    c: float
    eta: float
    eta_b: float
    k: float
    cp: float
    t0: float
    alpha: float

    @property
    def gamma(self):
        return 1.0 + self.alpha ** 2 * self.c ** 2 * self.t0 / self.cp

    @property
    def delta_v(self):
        return float(np.sqrt(2 * self.eta / (self.rho * self.omega)))

    @property
    def delta_t(self):
        return float(np.sqrt(2 * self.k / (self.rho * self.cp * self.omega)))


def _tag_mapping(name, value):
    refuse_text(name, value)
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map boundary tags to values")
    return dict(value)


class Boundary:
    """The exterior edges by condition. Every exterior edge that no condition names is a wall; edges on the axis
    r = 0 of an axisymmetric mesh are no boundary at all."""

    def __init__(self, mesh, axisymmetric, conditions, slip_walls, adiabatic_walls=(), interfaces=None):
        if not isinstance(mesh, Mesh):
            raise TypeError("mesh must be a galerkin.mesh.Mesh")
        # a mesh cut along interfaces has coincident nodes; ``_interior_interfaces2d.cut`` has checked it before the cut
        nodes, triangles = triangle_geometry(mesh)[:2] if interfaces is None else (mesh.nodes, mesh.triangles)
        self.mesh, self.axisymmetric = mesh, axisymmetric
        self.p, self.t = np.asarray(nodes), np.asarray(triangles)
        tolerance = AXIS_TOLERANCE * float(np.max(np.abs(self.p[:, 0])))
        if axisymmetric and np.any(self.p[:, 0] < -tolerance):
            raise ValueError("coordinate_system='axisymmetric' takes (r, z) coordinates with r >= 0")
        self.space = _p2.space(mesh)
        self.n1, self.n2 = len(self.p), self.space.size
        self.coords = np.concatenate([self.p, self.p[self.space.edges].mean(axis=1)])
        self.on_axis = axisymmetric & (self.coords[:, 0] <= tolerance)       # per P2 dof, to rounding of the mesh
        local = np.concatenate([self.t[:, [0, 1]], self.t[:, [1, 2]], self.t[:, [2, 0]]])
        owner = np.tile(np.arange(len(self.t)), 3)
        _u, inverse, counts = np.unique(np.sort(local, axis=1), axis=0, return_inverse=True, return_counts=True)
        once = counts[inverse.ravel()] == 1
        edges, self.owner = local[once], owner[once]                      # a -> b with the domain on the left
        self.edges = edges
        self.dofs = np.column_stack([edges, [self.space.edge_dof[tuple(sorted(e))] for e in edges.tolist()]])
        d = self.p[edges[:, 1]] - self.p[edges[:, 0]]
        self.length = np.linalg.norm(d, axis=1)
        self.normal = np.column_stack([d[:, 1], -d[:, 0]]) / self.length[:, None]
        self.points = self.p[edges[:, 0], None] + _S[None, :, None] * d[:, None]
        self.measure = (_SW * self.length[:, None] * (2 * np.pi * self.points[..., 0] if axisymmetric else 1.0))
        self.axis = np.all(self.on_axis[edges], axis=1)
        self._index = {tuple(sorted(e)): i for i, e in enumerate(edges.tolist())}
        self.kind = np.full(len(edges), "wall", dtype=object)
        self.kind[self.axis] = "axis"
        self.groups = {}
        for name, mapping in conditions.items():
            for tag in mapping:
                self.groups[name, tag] = self._claim(name, tag)
        for name, tags in (("slip_walls", slip_walls), ("adiabatic_walls", adiabatic_walls)):
            if isinstance(tags, str) or not isinstance(tags, Iterable):
                raise TypeError(f"{name} must be a sequence of boundary tags, such as ('top',); got {tags!r}")
        for tag in slip_walls:
            index = self._claim("slip_walls", tag)
            if np.any(np.min(np.abs(self.normal[index]), axis=1) > 1e-12):
                raise ValueError(f"slip_walls tag {tag!r} is not parallel to a coordinate axis: a slip wall fixes one "
                                 "velocity component, so it must be")
            self.groups["slip_walls", tag] = index
        self.adiabatic = np.zeros(len(edges), dtype=bool)
        for tag in adiabatic_walls:                      # no-slip walls that differ from the others in T only
            index = self._claim("adiabatic_walls", tag)
            self.kind[index], self.adiabatic[index] = "wall", True
            self.groups["adiabatic_walls", tag] = index
        self.interfaces = {}                             # {tag: (measure's edges, dofs of side 1, dofs of side 2)}
        for tag, (one, two) in (interfaces or {}).items():
            index = [self.index_of(side) for side in (one, two)]
            for i in index:
                if np.any(self.kind[i] != "wall"):
                    raise ValueError(f"interior_impedances: {tag!r} also carries another condition")
                self.kind[i] = "interior"
            middle = [self.dofs[i, 2:] for i in index]
            self.interfaces[tag] = index[0], np.hstack([one, middle[0]]), np.hstack([two, middle[1]])
        self.wall = np.flatnonzero(self.kind == "wall")
        self.surface = np.zeros((0, 2), dtype=int)       # edges between a porous region and the gas

    def back_with(self, cells):
        """Make the walls beside the triangles ``cells`` (a porous region) plain rigid ones: no air layer there. The region's
        surface stands opposite the other walls as a slip wall does (``wall_distances``)."""
        inside = np.zeros(len(self.t), dtype=bool)
        inside[cells] = True
        edges = np.sort(np.concatenate([self.t[:, [0, 1]], self.t[:, [1, 2]], self.t[:, [2, 0]]]), axis=1)
        order = np.lexsort(edges.T)
        edges, inside = edges[order], np.tile(inside, 3)[order]
        between = np.all(edges[1:] == edges[:-1], axis=1) & (inside[1:] != inside[:-1])
        self.surface = np.concatenate([self.surface, edges[1:][between]])
        beside = self.wall[np.isin(self.owner[self.wall], cells)]
        self.kind[beside] = "porous wall"
        self.wall = np.flatnonzero(self.kind == "wall")

    def index_of(self, pairs):
        """The indices into ``edges`` of (E, 2) node pairs."""
        return np.array([self._index[min(p), max(p)] for p in np.asarray(pairs).tolist()], dtype=int)

    def longest_edge_of(self, cells):
        q = self.p[self.t[cells]]
        return float(np.max(np.linalg.norm(q - np.roll(q, 1, axis=1), axis=2)))

    def tag(self, tag, name):
        """The indices into ``edges`` of a tag of mesh.boundary_edges or mesh.boundary."""
        mesh = self.mesh
        if tag in mesh.boundary_edges:
            keys = [tuple(sorted(e)) for e in np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2).tolist()]
            if any(k not in self._index for k in keys):
                raise ValueError(f"{name} tag {tag!r} holds an edge that is not on the exterior boundary")
            return np.array(sorted({self._index[k] for k in keys}), dtype=int)
        if tag in mesh.boundary:
            member = np.zeros(self.n1, dtype=bool)
            member[np.asarray(mesh.boundary[tag], dtype=int)] = True
            return np.flatnonzero(member[self.edges].all(axis=1))
        raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges or mesh.boundary")

    def _claim(self, name, tag):
        index = self.tag(tag, name)
        if not len(index):
            raise ValueError(f"{name} tag {tag!r} has no exterior edges")
        if np.any(self.axis[index]):
            raise ValueError(f"{name} tag {tag!r} lies on the axis r = 0, which is not a boundary")
        for (other, other_tag), claimed in self.groups.items():
            if np.intersect1d(index, claimed).size:
                raise ValueError(f"{name} tag {tag!r} shares an edge with {other} tag {other_tag!r}: an edge takes one "
                                 "condition")
        self.kind[index] = name
        return index

    def wall_tags(self, index):
        """{tag: positions in ``index``} of wall edges, by boundary_edges tag; the rest under ``UNTAGGED``."""
        out, rest = {}, np.ones(len(index), dtype=bool)
        where = {int(e): i for i, e in enumerate(index)}
        for tag in self.mesh.boundary_edges:
            keys = [tuple(sorted(e)) for e in np.asarray(self.mesh.boundary_edges[tag]).reshape(-1, 2).tolist()]
            hit = sorted({where[self._index[k]] for k in keys if k in self._index and self._index[k] in where})
            if hit:
                out[tag] = np.array(hit)
                rest[hit] = False
        if np.any(rest):
            out[UNTAGGED] = np.flatnonzero(rest)
        return out

    # edge matrices --------------------------------------------------------------------------
    def edge_mass(self, index, weight=None):
        """(n2, n2) int w phi_i phi_j over the edges; ``weight`` (len(index),) per edge."""
        return self._edge_matrix(index, _TRACE, np.ones(len(index)) if weight is None else weight)

    def edge_stiffness(self, index):
        """(n2, n2) int d_s phi_i d_s phi_j over the edges."""
        return self._edge_matrix(index, _TRACE_SLOPE, 1.0 / self.length[index] ** 2)

    def _edge_matrix(self, index, table, weight):
        local = np.einsum("b,bs,si,sj->bij", weight, self.measure[index], table, table)
        d = self.dofs[index]
        return sp.csr_matrix((local.ravel(), (np.repeat(d, 3, axis=1).ravel(), np.tile(d, (1, 3)).ravel())),
                             (self.n2, self.n2))

    def jump_mass(self, tag):
        """(n2, n2) int [phi_i] [phi_j] over an interior interface, [phi] the difference of its two sides."""
        index, one, two = self.interfaces[tag]
        # the traces along side 1 as its nodes are listed, whichever way its edges run
        table = np.where((self.edges[index, :1] == one[:, :1])[:, None, :], _TRACE[None], _TRACE[None][:, :, [1, 0, 2]])
        local = np.einsum("bs,bsi,bsj->bij", self.measure[index], table, table)
        local = np.block([[local, -local], [-local, local]])
        d = np.hstack([one, two])
        return sp.csr_matrix((local.ravel(), (np.repeat(d, 6, axis=1).ravel(), np.tile(d, (1, 6)).ravel())), (self.n2, self.n2))

    def edge_load(self, index, weight):
        """(n2,) int w phi_i over the edges, ``weight`` (len(index),) per edge."""
        local = np.einsum("b,bs,si->bi", weight, self.measure[index], _TRACE)
        return np.bincount(self.dofs[index].ravel(), weights=local.ravel(), minlength=self.n2)

    def end_coverage(self, index):
        """Per edge of an impedance end ``index``: the share c of a uniform velocity its connected piece carries, 1 without
        no-slip walls at its rim.

        The gas is at rest in a corner with a wall, while p = Z v_n asks for a flat velocity up to a skin of eta / Z, tens
        of nanometres in air, so the piece would lose the flow of its last element. With c Z in place of Z a uniform
        pressure drives the mean velocity p / Z and gives up the power |p|^2 / (2 Re Z) per area: c is the flow, and also
        the square, of the projection of 1 on the velocities that vanish at the walls."""
        out = np.ones(len(index))
        still = np.zeros(self.n2, dtype=bool)
        still[self.dofs[self.wall].ravel()] = True
        if not np.any(still[self.dofs[index]]):
            return out
        ends = self.edges[index]
        graph = sp.csr_matrix((np.ones(len(index)), (ends[:, 0], ends[:, 1])), (self.n1, self.n1))
        piece = connected_components(graph, directed=False)[1][ends[:, 0]]
        for number in np.unique(piece):
            part = index[piece == number]
            dofs = np.unique(self.dofs[part])
            free = dofs[~still[dofs]]
            if len(free) == len(dofs):
                continue
            load = self.edge_load(part, np.ones(len(part)))
            mass = self.edge_mass(part)[free][:, free].tocsc()
            out[piece == number] = load[free] @ splu(mass).solve(load[free]) / load.sum()
        return out

    # mesh measures --------------------------------------------------------------------------
    def heights(self, index):
        """The height of each edge's triangle normal to the edge."""
        q = self.p[self.t[self.owner[index]]]
        d1, d2 = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
        return np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / self.length[index]

    def end_lengths(self):
        """(indices into ``edges``, lengths) of the no-slip wall edges that touch a driven, pressure or impedance edge:
        the boundary layer starts abruptly there, along the wall too."""
        open_ends = ~np.isin(self.kind, ("wall", "slip_walls", "axis"))
        touched = np.zeros(self.n1, dtype=bool)
        touched[self.edges[open_ends]] = True
        index = self.wall[touched[self.edges[self.wall]].any(axis=1)]
        return index, self.length[index]

    def layer_steps(self, index, thickness, within=2.0):
        """The largest extent, away from the edges ``index``, of the triangles that reach closer to them than ``within``
        times ``thickness``: the element heights inside the boundary layer, not at the wall alone."""
        if not len(index):
            return 0.0
        a, d = self.p[self.edges[index, 0]], self.p[self.edges[index, 1]] - self.p[self.edges[index, 0]]
        count = np.maximum(1, np.ceil(2 * self.length[index] / thickness)).astype(int)
        count = np.minimum(count, max(1, LAYER_SAMPLES // len(index)))
        which = np.repeat(np.arange(len(index)), count + 1)
        share = np.concatenate([np.linspace(0.0, 1.0, n + 1) for n in count.tolist()])
        samples = a[which] + share[:, None] * d[which]
        # the nearest sample names the edge; the distance is then exact, to that edge's segment
        near = which[cKDTree(samples).query(self.p)[1]]
        along = np.clip(np.einsum("ij,ij->i", self.p - a[near], d[near]) / self.length[index][near] ** 2, 0.0, 1.0)
        distance = np.linalg.norm(self.p - a[near] - along[:, None] * d[near], axis=1)[self.t]
        low = distance.min(axis=1)
        inside = low < within * thickness
        return float(np.max((distance.max(axis=1) - low)[inside], initial=0.0))

    def longest_edge(self):
        d = self.p[self.space.edges[:, 1]] - self.p[self.space.edges[:, 0]]
        return float(np.max(np.linalg.norm(d, axis=1)))

    def least_curvature_radius(self):
        """The smallest radius of curvature of the walls: from the turn between neighbouring wall edges (corners, a
        turn above ``CORNER_TURN``, left out) and, for (r, z), the azimuthal radius r / |n_r|. inf when flat."""
        index, out = self.wall, np.inf
        after = {int(a): i for i, a in zip(index, self.edges[index, 0])}
        for i in index.tolist():
            j = after.get(int(self.edges[i, 1]))
            if j is not None:
                turn = np.arccos(np.clip(self.normal[i] @ self.normal[j], -1.0, 1.0))
                if 1e-6 < turn <= CORNER_TURN:
                    out = min(out, 0.5 * (self.length[i] + self.length[j]) / turn)
        if self.axisymmetric and len(index):
            radial = np.abs(self.normal[index, 0])
            r = self.points[index, :, 0].mean(axis=1)
            bent = radial > 1e-6
            if np.any(bent):
                out = min(out, float(np.min(r[bent] / radial[bent])))
        return out

    def least_wall_distance(self):
        """The smallest distance between two walls (``wall_distances``), or inf."""
        return float(np.min(self.wall_distances()[0], initial=np.inf))

    def wall_distances(self):
        """Per edge of ``wall``: the distance along the inward normal from its midpoint to another wall, a slip wall, the
        surface of a porous region or the axis in between counting as a mirror (twice the distance), inf without one; and whether it is the axis."""
        mid = self.points[:, 2]
        out, round_axis = np.full(len(self.wall), np.inf), np.zeros(len(self.wall), dtype=bool)
        ends, more = np.concatenate([self.edges, self.surface]), np.zeros(len(self.surface), dtype=bool)
        a, d = self.p[ends[:, 0]], self.p[ends[:, 1]] - self.p[ends[:, 0]]
        length, axis = np.linalg.norm(d, axis=1), np.concatenate([self.axis, more])
        factor = np.where(np.isin(self.kind, ("wall", "porous wall", "interior")), 1.0,
                          np.where((self.kind == "slip_walls") | self.axis, 2.0, np.inf))
        factor = np.concatenate([factor, np.full(len(self.surface), 2.0)])
        for k, i in enumerate(self.wall.tolist()):
            ray = -self.normal[i]
            det = ray[0] * d[:, 1] - ray[1] * d[:, 0]
            ok = np.abs(det) > 1e-9 * length
            rel = a[ok] - mid[i]
            t = (rel[:, 0] * d[ok, 1] - rel[:, 1] * d[ok, 0]) / det[ok]
            s = (rel[:, 0] * ray[1] - rel[:, 1] * ray[0]) / det[ok]
            hit = (t > 1e-9 * self.length[i]) & (s >= -1e-9) & (s <= 1 + 1e-9)
            if np.any(hit):
                first = np.argmin(np.where(hit, t, np.inf))
                out[k] = t[first] * factor[ok][first]
                round_axis[k] = axis[ok][first]
        return out, round_axis

    def channel_steps(self, gas):
        """|K| h per edge of ``wall``: its length h times the wavenumber of the slit (or, facing the axis, the tube) as
        wide as the distance to the opposite wall there. In a channel narrower than the layers the field changes over
        1 / |K|, far less than a free wavelength. 0 where no wall faces it."""
        distance, round_axis = self.wall_distances()
        out = np.zeros(len(self.wall))
        facing = np.isfinite(distance)
        b = np.sqrt(1j * gas.omega * gas.rho / gas.eta) * distance[facing] / 2
        warm = b * np.sqrt(gas.eta * gas.cp / gas.k)

        def share(z):                                                        # of the section held back by the wall
            with np.errstate(over="ignore", invalid="ignore"):
                return np.where(round_axis[facing], 2 * jve(1, z) / (z * jve(0, z)), np.tan(z) / z)

        ratio = (1 + (gas.gamma - 1) * share(warm)) / (1 - share(b))
        out[facing] = gas.omega / gas.c * np.abs(np.sqrt(ratio)) * self.length[self.wall[facing]]
        return out


# -- element integrals -----------------------------------------------------------------------

def _volume(b):
    """(gradients (T, Q, 6, 2), weights with the measure (T, Q), P2 values (Q, 6), P1 values (Q, 3), points)."""
    grad, area, bary, weights, points = _p2.affine_geometry(b.mesh)
    w = area[:, None] * weights[None, :]
    if b.axisymmetric:
        w = w * 2 * np.pi * points[..., 0]
    return _p2.basis_gradients(grad, bary), w, _p2.basis(bary), bary, points


def _hoop_mass(b):
    """(T, 6, 6) int phi_i phi_j / r^2 (2 pi r) dr dz by a Gauss-Duffy rule collapsed at the vertex of smallest r."""
    g, w = np.polynomial.legendre.leggauss(_HOOP_RULE)
    g, w = (g + 1) / 2, w / 2
    s, t = (x.ravel() for x in np.meshgrid(g, g, indexing="ij"))
    weight = np.outer(w, w).ravel() * s
    corner = np.stack([1 - s, s * (1 - t), s * t], axis=1)
    q = b.p[b.t]
    order = np.argsort(q[:, :, 0], axis=1, kind="stable")
    bary = np.empty((len(q), len(s), 3))
    np.put_along_axis(bary, np.broadcast_to(order[:, None, :], bary.shape), np.broadcast_to(corner, bary.shape), axis=2)
    d1, d2 = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    twice = np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    r = np.einsum("tqa,ta->tq", bary, q[:, :, 0])
    phi = _p2.basis(bary.reshape(-1, 3)).reshape(len(q), len(s), 6)
    return np.einsum("tq,tqi,tqj->tij", 2 * np.pi * twice[:, None] * weight / r, phi, phi, optimize=True)


def _assemble(rows, cols, local, shape):
    n, m = rows.shape[1], cols.shape[1]
    return sp.csr_matrix((local.ravel(), (np.repeat(rows, m, axis=1).ravel(), np.tile(cols, (1, n)).ravel())), shape)


def _scalar_matrices(b, vol, light=None, soft=None):
    """The P2 mass and stiffness matrices with the measure; ``soft`` and ``light`` (T,) weight them per triangle."""
    g, w, phi, _psi, _points = vol
    cells, shape = b.space.cells, (b.n2, b.n2)
    if light is not None:
        return (_assemble(cells, cells, np.einsum("t,tq,qi,qj->tij", soft, w, phi, phi, optimize=True), shape),
                _assemble(cells, cells, np.einsum("t,tq,tqid,tqjd->tij", light, w, g, g, optimize=True), shape))
    mass = _assemble(cells, cells, np.einsum("tq,qi,qj->tij", w, phi, phi, optimize=True), shape)
    stiff = _assemble(cells, cells, np.einsum("tq,tqid,tqjd->tij", w, g, g, optimize=True), shape)
    return mass, stiff


def _viscous(b, vol, eta, eta_b):
    """(2 n2, 2 n2) int tau(u) : grad v, real symmetric."""
    g, w, phi, _psi, points = vol
    cells, n2 = b.space.cells, b.n2
    second = eta_b - 2 * eta / 3
    full = np.einsum("tq,tqic,tqjd->tcdij", w, g, g, optimize=True)            # int d_c phi_i d_d phi_j
    trace = full[:, 0, 0] + full[:, 1, 1]
    local = [[eta * (np.swapaxes(full[:, c, d], 1, 2) + (trace if c == d else 0.0)) + second * full[:, c, d]
              for d in (0, 1)] for c in (0, 1)]
    # test component c, trial component d: eta d_d phi_i d_c phi_j + second d_c phi_i d_d phi_j
    if b.axisymmetric and _HOOP_STRESS:
        over_r = w / points[..., 0]
        mixed = np.einsum("tq,qi,tqjd->tdij", over_r, phi, g, optimize=True)    # int phi_i d_d phi_j / r
        local[0][0] = local[0][0] + (2 * eta + second) * _hoop_mass(b)
        for d in (0, 1):
            local[0][d] = local[0][d] + second * mixed[:, d]
            local[d][0] = local[d][0] + second * np.swapaxes(mixed[:, d], 1, 2)
    return sp.bmat([[_assemble(cells, cells, local[c][d], (n2, n2)) for d in (0, 1)] for c in (0, 1)], format="csr")


def _divergence(b, vol):
    """(n1, 2 n2) int q div u."""
    g, w, phi, psi, points = vol
    local = [np.einsum("tq,qa,tqi->tai", w, psi, g[..., d], optimize=True) for d in (0, 1)]
    if b.axisymmetric and _DIVERGENCE_R_TERM:
        local[0] = local[0] + np.einsum("tq,qa,qi->tai", w / points[..., 0], psi, phi, optimize=True)
    return sp.hstack([_assemble(b.t, b.space.cells, x, (b.n1, b.n2)) for x in local], format="csr")


# -- linear solve ----------------------------------------------------------------------------

def _solve_symmetric(matrix, load, x, free, scale):
    """The free entries of ``x`` from the scaled system; ``x`` already holds the fixed values."""
    s = sp.diags(scale[free])
    a = (s @ matrix[free][:, free] @ s).tocsc()
    rhs = scale[free] * (load - matrix @ x)[free]
    try:
        lu = splu(a, permc_spec="COLAMD")
    except RuntimeError as error:
        raise ValueError("singular acoustic system: the frequency may be a resonance of a lossless model") from error
    y = lu.solve(rhs)
    for _ in range(_REFINEMENT_STEPS):
        y += lu.solve(rhs - a @ y)
    bound = np.max(abs(a) @ np.abs(y) + np.abs(rhs))
    if not np.all(np.isfinite(y)) or np.max(np.abs(a @ y - rhs)) > 1e-10 * max(bound, np.finfo(float).tiny):
        raise ValueError("singular acoustic system: the solve failed its residual check")
    x[free] = scale[free] * y
    return x


def _energy(x, matrix):
    """The real part of x^H A x of a real symmetric matrix A."""
    return float(x.real @ (matrix @ x.real) + x.imag @ (matrix @ x.imag))


def _work(x, y):
    """The real part of x^H y."""
    return float(x.real @ y.real + x.imag @ y.imag)


def _vectors(value, x, y, name):
    raw = value(x, y) if callable(value) else value
    refuse_text(name, raw)
    refuse_live(raw, name)
    try:
        a = np.asarray(raw)
    except ValueError as error:                                              # a ragged list
        raise ValueError(f"{name} must hold two real or complex components") from error
    if a.dtype.kind not in "iufc":
        raise ValueError(f"{name} must hold two real or complex components")
    shapes = [(2,)] + ([np.shape(x) + (2,)] if callable(value) else [])
    if a.shape not in shapes:
        raise ValueError(f"{name} must be two components, " + (f"of shape {shapes[1]} or (2,) for these points"
                                                               if callable(value) else "(u_x, u_y) or (u_r, u_z)")
                         + f"; it has shape {a.shape}")
    a = np.broadcast_to(a.astype(complex), np.shape(x) + (2,))
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    return a


def _along_walls(b, dofs, velocity):
    """The part of a drive's ``velocity`` (K, 2) at dofs it shares with no-slip walls that the walls let through: the
    component tangential to the wall, which carries no flux into it; zero where walls of two directions meet.

    With zero there instead, a piston in a tube would lose the flow of its last element (a share of h / a)."""
    out = np.zeros_like(velocity)
    rows = {int(d): [] for d in dofs}
    for i in b.wall.tolist():
        for d in b.dofs[i].tolist():
            if d in rows:
                rows[d].append(b.normal[i])
    for k, d in enumerate(dofs.tolist()):
        first = rows[d][0]
        if all(abs(first[0] * n[1] - first[1] * n[0]) <= 1e-9 for n in rows[d]):
            out[k] = velocity[k] - (velocity[k] @ first) * first
    return out


# -- the full model --------------------------------------------------------------------------

def solve_full(b, gas, velocity, pressure, impedance, boundary_temperature_change=None):
    """(u (n2, 2), p (n1,), T (n2,), {power name: W or W/m}, {tag: int u . n}) of the linearised Navier-Stokes-Fourier system.

    ``boundary_temperature_change`` (x, y) -> K replaces T = 0 on the prescribed-velocity edges: the hook of the
    exact-field tests, not offered publicly."""
    n1, n2 = b.n1, b.n2
    layered = np.flatnonzero((b.kind == "wall") | (b.kind == "prescribed_velocity"))
    on_wall = np.zeros(n1, dtype=bool)
    on_wall[b.edges[layered]] = True
    stuck = np.flatnonzero(on_wall[b.t].all(axis=1))
    if len(stuck):
        raise ValueError(f"triangle {stuck[0]} has all three vertices on no-slip or prescribed-velocity edges: the "
                         "Taylor-Hood pressure is unstable there; split or flip it")
    held_u = np.zeros((n2, 2), dtype=bool)
    value_u = np.zeros((n2, 2), dtype=complex)
    for (name, _tag), index in b.groups.items():
        if name == "slip_walls":
            for component in (0, 1):
                along = np.abs(b.normal[index, component]) > 0.5
                held_u[b.dofs[index[along]].ravel(), component] = True
    drives = np.zeros(n2, dtype=bool)
    for tag, data in velocity.items():
        dofs = np.unique(b.dofs[b.groups["prescribed_velocity", tag]])
        new = _vectors(data, b.coords[dofs, 0], b.coords[dofs, 1], f"prescribed_velocity[{tag!r}]")
        size = max(np.max(np.abs(new)), np.max(np.abs(value_u)), np.finfo(float).tiny)
        if np.any(np.abs(new - value_u[dofs])[drives[dofs]] > 1e-12 * size):
            raise ValueError(f"prescribed_velocity[{tag!r}] disagrees with another tag at a shared corner")
        held_u[dofs], value_u[dofs], drives[dofs] = True, new, True
    wall = np.unique(b.dofs[b.wall])
    shared = wall[drives[wall]]
    along_wall = _along_walls(b, shared, value_u[shared])
    held_u[wall], value_u[wall] = True, 0.0
    value_u[shared] = along_wall                                             # a piston slides along the wall beside it
    if b.axisymmetric:
        axis = b.on_axis
        if np.any(np.abs(value_u[axis, 0]) > 1e-12 * max(np.max(np.abs(value_u)), np.finfo(float).tiny)):
            raise ValueError("prescribed_velocity gives a radial velocity on the axis r = 0")
        held_u[axis, 0], value_u[axis, 0] = True, 0.0
    held_t = np.zeros(n2, dtype=bool)
    held_t[b.dofs[b.wall[~b.adiabatic[b.wall]]]] = True
    held_t[drives] = True
    value_t = np.zeros(n2, dtype=complex)
    if boundary_temperature_change is not None:
        at = drives.copy()
        at[wall] = False                                 # T = 0 stays on the isothermal walls
        value_t[at] = boundary_temperature_change(b.coords[at, 0], b.coords[at, 1])

    vol = _volume(b)
    mass, stiff = _scalar_matrices(b, vol)
    viscous = _viscous(b, vol, gas.eta, gas.eta_b)
    div = _divergence(b, vol)
    _g, w, phi, psi, _points = vol
    mass_p = _assemble(b.t, b.t, np.einsum("tq,qa,qc->tac", w, psi, psi, optimize=True), (n1, n1))
    mixed = _assemble(b.t, b.space.cells, np.einsum("tq,qa,qi->tai", w, psi, phi, optimize=True), (n1, n2))
    absorbed = sp.csr_matrix((2 * n2, 2 * n2))
    ends = sp.csr_matrix((2 * n2, 2 * n2), dtype=complex)
    load = np.zeros(3 * n2 + n1, dtype=complex)
    for tag, z in impedance.items():
        index = b.groups["specific_acoustic_impedance", tag]
        cover = b.end_coverage(index)
        nn = sp.bmat([[b.edge_mass(index, cover * b.normal[index, c] * b.normal[index, d]) for d in (0, 1)]
                      for c in (0, 1)], format="csr")
        ends = ends + z * nn
        absorbed = absorbed + z.real * nn
    for tag, p0 in pressure.items():
        index = b.groups["prescribed_acoustic_pressure", tag]
        for c in (0, 1):
            load[c * n2:(c + 1) * n2] -= p0 * b.edge_load(index, b.normal[index, c])
    iw = 1j * gas.omega
    momentum = viscous - iw * gas.rho * sp.block_diag([mass, mass], format="csr") + ends
    energy = (iw * gas.rho * gas.cp * mass - gas.k * stiff) / gas.t0
    couple = -iw * gas.alpha * mixed
    compress = iw * gas.gamma / (gas.rho * gas.c ** 2) * mass_p
    matrix = sp.bmat([[momentum, None, -div.T], [None, energy, couple.T], [-div, couple, compress]], format="csr")
    held = np.concatenate([held_u[:, 0], held_u[:, 1], held_t, np.zeros(n1, dtype=bool)])
    x = np.concatenate([value_u[:, 0], value_u[:, 1], value_t, np.zeros(n1)])
    scale = np.concatenate([np.full(2 * n2, 1 / (gas.rho * gas.c)), np.full(n2, 1 / (gas.rho * gas.cp)), np.ones(n1)])
    x = _solve_symmetric(matrix, load, x, np.flatnonzero(~held), scale)
    u, temp, p = x[:2 * n2], x[2 * n2:3 * n2], x[3 * n2:]
    reaction = (matrix @ x - load)[:2 * n2]                                   # consistent forces at the held dofs
    held_v = held[:2 * n2]
    powers = {"viscous_dissipation": 0.5 * _energy(u, viscous),
              "thermal_dissipation": 0.5 * gas.k / gas.t0 * _energy(temp, stiff),
              "acoustic_input_power": 0.5 * (_work(u, load[:2 * n2]) + _work(u[held_v], reaction[held_v])),
              "impedance_absorbed_power": 0.5 * _energy(u, absorbed)}
    flow = {tag: complex(sum(b.edge_load(index, b.normal[index, c]) @ u[c * n2:(c + 1) * n2] for c in (0, 1)))
            for (name, tag), index in b.groups.items() if name not in ("slip_walls", "adiabatic_walls")}
    return np.column_stack([u[:n2], u[n2:]]), p, temp, powers, flow


# -- the boundary-layer condition --------------------------------------------------------------

def _jump_unknowns(b, held):
    """(n2, n2) T with p = T y: y is p itself but on all but one of the dofs that share a point of an interface, where it is the
    difference from that one. The one is a held dof where there is any, so that ``held`` means the same for y."""
    pairs = np.concatenate([np.stack([one.ravel(), two.ravel()], axis=1) for _index, one, two in b.interfaces.values()])
    pairs = np.unique(pairs[pairs[:, 0] != pairs[:, 1]], axis=0)             # a rim is one dof on both sides
    graph = sp.csr_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), (b.n2, b.n2))
    label = connected_components(graph, directed=False)[1]
    dofs = np.unique(pairs)
    order = dofs[np.lexsort((dofs, ~held[dofs], label[dofs]))]
    first = np.concatenate([[True], np.diff(label[order]) != 0])
    base = order[np.maximum.accumulate(np.where(first, np.arange(len(order)), 0))]
    return sp.identity(b.n2, format="csr") + sp.csr_matrix(
        (np.ones(np.count_nonzero(~first)), (order[~first], base[~first])), (b.n2, b.n2))


def _split_reactions(b, x, reaction, tags, light):
    """{tag: int dp/dn} over touching prescribed-pressure boundaries: the reactions of the dofs of each, those shared by
    two divided between their edges. ``light`` (T,) or None weights dp/dn by the triangle's rho0 / rho.

    An edge's part is its own int dp/dn phi of the solution plus a share, by int phi, of what those parts miss of the
    reaction, so the parts add up to it exactly and a uniform flow divides exactly."""
    index = {tag: b.groups["prescribed_acoustic_pressure", tag] for tag in tags}
    dofs = {tag: np.unique(b.dofs[i]) for tag, i in index.items()}
    out = {tag: reaction[d].sum() for tag, d in dofs.items()}
    count = np.zeros(b.n2, dtype=int)
    for d in dofs.values():
        count[d] += 1
    shared = np.flatnonzero(count > 1)
    if not len(shared):
        return out
    grad = _p2.affine_geometry(b.mesh)[0]
    parts = {int(d): [] for d in shared}
    for tag, edges in index.items():
        for e in edges[np.isin(b.dofs[edges], shared).any(axis=1)].tolist():
            t = b.owner[e]
            bary = 1 / 3 + (b.points[e] - b.p[b.t[t]].mean(axis=0)) @ grad[t].T
            slope = np.einsum("sid,i,d->s", _p2.basis_gradients(grad[t:t + 1], bary)[0], x[b.space.cells[t]], b.normal[e])
            slope = slope if light is None else light[t] * slope
            for local, d in enumerate(b.dofs[e].tolist()):
                if d in parts:
                    size = b.measure[e] * _TRACE[:, local]
                    parts[d].append((tag, complex(size @ slope), float(size.sum())))
    for d, rows in parts.items():
        rest, size = reaction[d] - sum(f for _t, f, _m in rows), sum(m for _t, _f, m in rows)
        for tag in {tag for tag, _f, _m in rows}:
            mine = sum(f + rest * m / size for name, f, m in rows if name == tag)
            out[tag] += complex(mine - reaction[d])
    return out


def solve_layer(b, gas, velocity, pressure, impedance, porous=None, interior=None, frames=None):
    """(p (n2,), powers, {tag: int v_n}, the frames' displacement or None) of the Helmholtz equation with, on the walls (n outward),
    dp/dn = -(1 + i)/2 [delta_v lap_t p - (gamma - 1) delta_t k^2 p].

    ``porous`` {name: (cells, rho, K)}: triangles with their own complex fluid. The equation is div((rho0 / rho) grad p) +
    k0^2 (K0 / K) p = 0, whose natural condition keeps p and the normal velocity continuous at their surface.
    ``interior`` {tag: Z}: the interfaces of ``b``, where the pressure jumps by Z times the velocity through them.
    ``frames``: the ``_moving_frame2d.Frames`` of the porous regions whose frame moves."""
    n2, w = b.n2, gas.omega
    vol, light = _volume(b), None
    if porous:
        light, soft = np.ones(len(b.t), dtype=complex), np.ones(len(b.t), dtype=complex)
        for cells, rho, bulk in porous.values():
            light[cells], soft[cells] = gas.rho / rho, gas.rho * gas.c ** 2 / bulk
        mass, stiff = _scalar_matrices(b, vol, light, soft)
        lossy_mass, lossy_stiff = _scalar_matrices(b, vol, light.imag, soft.imag)
    else:
        mass, stiff = _scalar_matrices(b, vol)
    k2 = (w / gas.c) ** 2
    wall_slope, wall_mass = b.edge_stiffness(b.wall), b.edge_mass(b.wall[~b.adiabatic[b.wall]])
    layer = gas.delta_v * wall_slope + (gas.gamma - 1) * gas.delta_t * k2 * wall_mass
    matrix = (stiff - k2 * mass).astype(complex) - 0.5 * (1 + 1j) * layer
    load = np.zeros(n2, dtype=complex)
    absorbed = sp.csr_matrix((n2, n2))
    for tag, v in velocity.items():
        index = b.groups["outward_normal_velocity", tag]
        load += 1j * w * gas.rho * v * b.edge_load(index, np.ones(len(index)))
    drive = load.copy()
    for tag, z in impedance.items():
        end = b.edge_mass(b.groups["specific_acoustic_impedance", tag])
        matrix = matrix - 1j * w * gas.rho / z * end
        absorbed = absorbed + (1 / z).real * end
    jumps = {tag: b.jump_mass(tag) for tag in interior or {}}
    for tag, jump in jumps.items():
        matrix = matrix - 1j * w * gas.rho / interior[tag] * jump
    x, held = np.zeros(n2, dtype=complex), np.zeros(n2, dtype=bool)
    for tag, p0 in pressure.items():
        dofs = np.unique(b.dofs[b.groups["prescribed_acoustic_pressure", tag]])
        if np.any(held[dofs] & (x[dofs] != p0)):
            raise ValueError(f"prescribed_acoustic_pressure[{tag!r}] disagrees with another tag at a shared corner")
        held[dofs], x[dofs] = True, p0
    matrix, scale = matrix.tocsr(), np.ones(n2)
    if frames is not None:
        matrix, load, x, held, scale = frames.extend(matrix, load, x, held)
    if jumps:
        # the pressure on one side of an interface and the jumps to the others: a small Z then weighs on the jumps alone,
        # not on the difference of two large entries
        turn = _jump_unknowns(b, held[:n2])
        if frames is not None:
            turn = sp.block_diag([turn, sp.identity(len(x) - n2)], format="csr")
        start = x.copy()
        rows = turn.tocoo()
        off = rows.row != rows.col
        start[rows.row[off]] -= x[rows.col[off]]
        x = turn @ _solve_symmetric((turn.T @ matrix @ turn).tocsr(), turn.T @ load, np.where(held, start, 0.0),
                                    np.flatnonzero(~held), scale)
    else:
        x = _solve_symmetric(matrix, load, x, np.flatnonzero(~held), scale)
    residual = matrix @ x - load
    x, u, reaction = x[:n2], x[n2:], residual[n2:]
    source = drive + np.where(held[:n2], residual[:n2], 0.0)                   # i w rho v_n, given or reacted
    powers = {"viscous_dissipation": gas.delta_v / (4 * w * gas.rho) * _energy(x, wall_slope),
              "thermal_dissipation": (gas.gamma - 1) * gas.delta_t * w / (4 * gas.rho * gas.c ** 2)
              * _energy(x, wall_mass),
              "acoustic_input_power": -0.5 * _work(x, source / (1j * w * gas.rho)),
              "impedance_absorbed_power": 0.5 * _energy(x, absorbed),
              "interior_impedance_dissipation": {tag: 0.5 * (1 / interior[tag]).real * _energy(x, jump)
                                                 for tag, jump in jumps.items()},
              "porous_dissipation": 0.0 if not porous else
              0.5 * (w / (gas.rho * gas.c ** 2) * _energy(x, lossy_mass) - _energy(x, lossy_stiff) / (gas.rho * w))}
    if frames is not None:
        powers["frame_dissipation"], pores, pushed = frames.powers(x, u, reaction, w)
        powers["porous_dissipation"] += pores + powers["frame_dissipation"]
        powers["acoustic_input_power"] += pushed
    flow = {}
    reacted = _split_reactions(b, x, residual[:n2], pressure, light)
    for (name, tag), index in b.groups.items():
        ones = b.edge_load(index, np.ones(len(index)))
        if name == "outward_normal_velocity":
            flow[tag] = complex(velocity[tag] * ones.sum())
        elif name == "specific_acoustic_impedance":
            flow[tag] = complex(ones @ x / impedance[tag])
        elif name == "prescribed_acoustic_pressure":                         # the reacted flux
            flow[tag] = complex(reacted[tag] / (1j * w * gas.rho))
    return x, powers, flow, None if frames is None else frames.displacement(u)


def warn(category, message):
    warnings.warn(message, category, stacklevel=4)


tag_mapping = _tag_mapping
TRACE, assemble, energy, hoop_mass, volume, work = _TRACE, _assemble, _energy, _hoop_mass, _volume, _work  # for _moving_frame2d
