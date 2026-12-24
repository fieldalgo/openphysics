# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: one sector of a wheel of N equal sectors.

Sector j is R^j times the meshed one, R the right-hand rotation by alpha = 2 pi / N about the axis. The field
of sector j in its own turned axes, v_j(x) = R^-j u(R^j x), is a sum over harmonic indices n,

    v_j = sum_n exp(i n j alpha) w_n,    w_n(R x) = exp(i n alpha) R w_n(x)  from the low to the high cut face,

and the rotational symmetry decouples the indices. ``Sector.reduction`` gives the independent components of w_n.
"""
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.spatial import cKDTree

from . import _pencil3d
from ._public import refuse_text
from .core.checks import positive_integer, real_array
from .core.eigen import arpack_rng, arpack_search
from .coupling.transfer3d import SourceIndex
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

#: cut-face nodes match within this fraction of the wheel's diameter
MATCH = 1e-9
#: a face touches the next sector when that is solid this part of the face's size in front of it
AHEAD = 1e-3
#: singular values of unit-sized constraint rows below this count as zero
RANK = 1e-9
#: a motion of unit size that strains nothing and moves no support by more than this is free
FREE = 1e-8


def _rotation(axis, angle):
    cross = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * cross + 2 * np.sin(angle / 2) ** 2 * cross @ cross


def adjoint(matrix):
    """The conjugate transpose, for inner products of complex amplitudes."""
    return matrix.conj().T


def _null_space(rows, tolerance):
    """Orthonormal null space (columns) of rows (m, k)."""
    size = rows.shape[1]
    if len(rows) > size:
        rows = np.linalg.qr(rows, mode="r")
    _, singular, vh = linalg.svd(rows, full_matrices=True)
    return adjoint(vh[int(np.sum(singular > tolerance)):])


@dataclass(frozen=True, eq=False)
class Reduction:
    """w = particular + basis @ q for one harmonic index. The columns of ``basis`` are orthogonal."""

    basis: sparse.csr_matrix
    particular: np.ndarray | None


class OpenCutWarning(RuntimeWarning):
    """Faces of neighbouring sectors touch without being joined."""


class Sector:
    """The checked geometry of one sector: its rotations, matched cut-face nodes and nodes on the axis."""

    def __init__(self, mesh, cut_faces, sector_count, rotation_axis, position):
        if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
            raise TypeError("cyclic symmetry takes a galerkin.Mesh3D or a QuadraticMesh3D")
        for name, value in (("sector_count", sector_count), ("rotation_axis", rotation_axis), ("position", position)):
            refuse_text(name, value)
        self.mesh = mesh
        self.linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
        self.linear.check()
        self.count = positive_integer(sector_count, "sector_count")
        if self.count < 2:
            raise ValueError("sector_count must be at least 2; solve a whole body without cyclic symmetry")
        axis, self.point = real_array(rotation_axis, "rotation_axis"), real_array(position, "position")
        if axis.shape != (3,) or self.point.shape != (3,):
            raise ValueError("rotation_axis and position must be Cartesian vectors of three components")
        length = np.linalg.norm(axis)
        if not length > 0:
            raise ValueError("rotation_axis must not be zero")
        self.axis = axis / length
        #: (N, 3, 3) rotation from sector 0 to each sector
        self.turns = np.stack([_rotation(self.axis, 2 * np.pi * j / self.count) for j in range(self.count)])
        self.offsets = mesh.nodes - self.point
        self.outward = self.offsets - np.outer(self.offsets @ self.axis, self.axis)
        radius = np.linalg.norm(self.outward, axis=1)
        self.tolerance = MATCH * 2 * radius.max()
        self.on_axis = radius <= self.tolerance
        self._match(cut_faces)

    def _match(self, cut_faces):
        sides = [(side,) if isinstance(side, str) else side for side in cut_faces] if isinstance(cut_faces, (tuple, list)) else []
        if (len(sides) != 2 or any(not isinstance(side, (tuple, list)) or not side or any(not isinstance(tag, str) for tag in side)
                                   for side in sides) or len({*sides[0], *sides[1]}) != len(sides[0]) + len(sides[1])):
            raise ValueError("cut_faces must be two different exterior face tags, (low, high), or two tuples of several; the rotation about "
                             "rotation_axis takes the low face to the high one")
        for tag in (*sides[0], *sides[1]):
            if tag not in self.mesh.tagged_faces or not len(self.mesh.tagged_faces[tag]):
                raise ValueError(f"cut_faces needs nonempty exterior face tags, got {tag!r}")
        faces = [np.concatenate([np.asarray(self.mesh.tagged_faces[tag]) for tag in side]) for side in sides]
        #: every tag of both cut faces
        self.cut_faces = (*sides[0], *sides[1])
        cut_faces = [side[0] if len(side) == 1 else tuple(side) for side in sides]
        low, high = (np.unique(f) for f in faces)
        if len(low) != len(high):
            raise ValueError(f"the cut faces do not match: {cut_faces[0]!r} has {len(low)} nodes and {cut_faces[1]!r} "
                             f"has {len(high)}; mesh both faces alike")
        partner, distance = self._partners(low, high, self.turns[1])
        if distance > self.tolerance:
            if self._partners(low, high, self.turns[1].T)[1] <= self.tolerance:
                raise ValueError(f"the rotation about rotation_axis takes {cut_faces[1]!r} to {cut_faces[0]!r}: swap the "
                                 "two tags in cut_faces, or reverse rotation_axis")
            raise ValueError(f"the cut faces do not match: turned by 360/{self.count} degrees, a node of {cut_faces[0]!r} is "
                             f"{distance:.3g} m from the nearest node of {cut_faces[1]!r} (allowed {self.tolerance:.3g} m); "
                             "check sector_count, rotation_axis and position, and mesh both faces alike")
        partner = self._by_triangle(low, high, partner, faces)
        turned = np.full(self.mesh.num_nodes, -1)
        turned[low] = partner
        axis_nodes = np.flatnonzero(self.on_axis)
        if not np.array_equal(turned[axis_nodes], axis_nodes):
            raise ValueError(f"{int(np.sum(turned[axis_nodes] != axis_nodes))} node(s) on the rotation axis do not belong to "
                             "both cut faces; a sector that reaches the axis has its whole edge there")
        p = self.offsets[faces[0][:, :3]]
        normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        if not np.sum(normal * np.cross(self.axis, p.mean(axis=1))) < 0:
            raise ValueError(f"the solid lies on the wrong side of {cut_faces[0]!r}: a sector must start at its low cut face "
                             "and extend in the sense of rotation_axis")
        #: matched nodes; an axis node is its own partner
        self.low, self.high = low, partner
        self._warn_open(faces)

    def _warn_open(self, faces):
        """Warn when exterior faces outside the cut faces also meet those of the next sector: a part of the cut may have been left out."""
        outer = self.linear.outward_boundary_faces()
        key = {tuple(face) for face in np.sort(np.concatenate(faces)[:, :3], axis=1)}
        outer = outer[[tuple(face) not in key for face in np.sort(outer, axis=1)]]
        if not len(outer):
            return
        p = self.offsets[outer]
        middle, normal = p.mean(axis=1), np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        size = np.sqrt(np.linalg.norm(normal, axis=1, keepdims=True))
        ahead = middle + AHEAD * normal / size
        # The point just outside a face, seen from the sector before and from the one after. The meshes need not match.
        solid = SourceIndex(Mesh3D(self.offsets[:self.linear.num_nodes], self.linear.tets.copy()))
        meets = np.any([solid.locate(ahead @ turn).tet >= 0 for turn in (self.turns[1], self.turns[1].T)], axis=0)
        if np.any(meets):
            open_faces = {tuple(face) for face in np.sort(outer[meets], axis=1)}
            tags = [tag for tag, tagged in self.linear.tagged_faces.items()
                    if any(tuple(face) in open_faces for face in np.sort(np.asarray(tagged)[:, :3], axis=1).tolist())]
            warnings.warn(f"{int(meets.sum())} exterior face(s) outside cut_faces touch the solid of a neighbouring sector (tags "
                          f"{', '.join(map(repr, tags))}) and stay open there, like a slit. If the sector was cut there, add them: cut_faces takes "
                          "a tuple of tags for each side", OpenCutWarning, stacklevel=5)

    def _partners(self, low, high, turn):
        target = cKDTree(self.offsets[high])
        distance, nearest = target.query(self.offsets[low] @ turn.T)
        return high[nearest], float(distance.max())

    def _by_triangle(self, low, high, nearest, faces):
        """The partner of each low node, from the matching triangles: parts that are not joined have several nodes at one
        position, and only their triangles tell them apart."""
        pairs = cKDTree(self.offsets[high]).query_pairs(self.tolerance, output_type="ndarray")
        links = sparse.coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(high),) * 2)
        place = np.full(self.mesh.num_nodes, -1)
        place[high] = sparse.csgraph.connected_components(links, directed=False)[1]
        ordered = []
        for nodes, positions in ((faces[0], np.zeros(self.mesh.num_nodes, dtype=int)), (faces[1], place)):
            if nodes is faces[0]:
                positions[low] = place[nearest]
            local = np.argsort(positions[nodes], axis=1, kind="stable")
            nodes = np.take_along_axis(nodes, local, axis=1)
            keys = positions[nodes]
            order = np.lexsort(keys.T[::-1])
            ordered.append((keys[order], nodes[order]))
        if not np.array_equal(ordered[0][0], ordered[1][0]):
            raise ValueError("the cut faces have matching nodes but different triangles; mesh both faces alike")
        pairs = np.unique(np.column_stack([ordered[0][1].ravel(), ordered[1][1].ravel()]), axis=0)
        if len(pairs) != len(low) or len(np.unique(pairs[:, 1])) != len(high):
            raise ValueError("the cut faces do not match: parts of the sector that are not joined meet the two faces differently")
        return pairs[:, 1]

    @property
    def indices(self):
        """The harmonic indices that a real field needs."""
        return range(self.count // 2 + 1)

    def is_real(self, index):
        return index == 0 or 2 * index == self.count

    def phase(self, index):
        if self.is_real(index):
            return -1.0 if index else 1.0
        return np.exp(2j * np.pi * index / self.count)

    def reduction(self, index, held, values=None):
        """The components of w_n left free by the cut faces, the axis and the supports.

        ``held`` (nodes, 3) marks supported components. ``values`` (nodes, 3), used by index 0 only, holds their
        displacement in the axes of the meshed sector. A support on a cut-face node acts on its partner too, turned.
        """
        nodes, tie = self.mesh.num_nodes, self.phase(index) * self.turns[1]
        dtype = tie.dtype
        particular = None if values is None else np.where(held, values, 0.0)
        on_cut = np.zeros(nodes, dtype=bool)
        on_cut[self.low] = on_cut[self.high] = True
        inner = np.flatnonzero((~held & ~on_cut[:, None]).ravel())
        rows, cols, data = [inner], [np.arange(len(inner))], [np.ones(len(inner), dtype=dtype)]
        used = len(inner)
        for low, high in zip(self.low, self.high):
            conditions = [np.eye(3)[held[low]]]
            targets = [np.zeros(held[low].sum()) if values is None else values[low][held[low]]]
            if low == high:
                conditions.append(tie - np.eye(3))
                targets.append(np.zeros(3))
            else:
                conditions.append(tie[held[high]])
                targets.append(np.zeros(held[high].sum()) if values is None else values[high][held[high]])
            conditions, targets = np.concatenate(conditions), np.concatenate(targets)
            if particular is not None:
                offset = np.linalg.lstsq(conditions, targets, rcond=RANK)[0] if len(targets) else np.zeros(3)
                if len(targets) and np.max(np.abs(conditions @ offset - targets)) > RANK * np.max(np.abs(values)):
                    raise ValueError(f"prescribed_displacement at the cut-face nodes {int(low)} and {int(high)} contradicts the "
                                     "rotation by one sector")
                particular[low], particular[high] = offset, tie @ offset
            free = _null_space(conditions, RANK) if len(conditions) else np.eye(3)
            if not free.shape[1]:
                continue
            for node, block in ((low, free), (high, tie @ free))[:1 if low == high else 2]:
                rows.append((3 * node + np.arange(3)).repeat(free.shape[1]))
                cols.append(np.tile(used + np.arange(free.shape[1]), 3))
                data.append(block.ravel())
            used += free.shape[1]
        basis = sparse.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                                  shape=(3 * nodes, used))
        return Reduction(basis, particular)

    def scalar_reduction(self, index, held, values=None):
        """``reduction`` for a scalar: T_n(R x) = exp(i n alpha) T_n(x), one unknown per free node. ``held`` (nodes,)."""
        nodes, phase = self.mesh.num_nodes, self.phase(index)
        moving = self.low != self.high
        low, high, own = self.low[moving], self.high[moving], self.low[~moving]
        fixed = held.copy()
        fixed[low] |= held[high]
        particular = None
        if values is not None:
            particular = np.where(held, values, 0.0)
            both = held[low] & held[high]
            if np.any(np.abs(values[low] - values[high])[both] > RANK * np.max(np.abs(values))):
                raise ValueError("prescribed_temperature differs between matching cut-face nodes")
            only_high = held[high] & ~held[low]
            particular[low[only_high]] = values[high[only_high]]
            particular[high] = particular[low]
        if index:
            fixed[own] = True
        fixed[high] = True
        free = np.flatnonzero(~fixed)
        column = np.full(nodes, -1)
        column[free] = np.arange(len(free))
        tied = column[low] >= 0
        rows = np.concatenate([free, high[tied]])
        cols = np.concatenate([np.arange(len(free)), column[low[tied]]])
        data = np.concatenate([np.ones(len(free)), np.full(int(tied.sum()), phase)])
        return Reduction(sparse.csr_matrix((data, (rows, cols)), shape=(nodes, len(free))), particular)

    def free_levels(self, index, anchored):
        """Number of parts whose uniform temperature index ``index`` leaves free; ``anchored`` (nodes,) marks nodes held."""
        parts, label = self._parts()
        moving = self.low != self.high
        rows = np.zeros((len(self.low), parts), dtype=complex)
        each = np.arange(len(self.low))
        np.add.at(rows, (each, label[self.high]), 1.0)
        np.add.at(rows, (each, label[self.low]), -self.phase(index))
        if not index:
            rows[~moving] = 0
        return _null_space(np.concatenate([rows, np.eye(parts)[np.unique(label[anchored])]]), FREE).shape[1]

    def join(self, values):
        """(N, nodes[, 3]) sector contributions in turned axes -> the whole wheel's sums at the shared nodes."""
        values = values.copy()
        moving = self.low != self.high
        low, high, own = self.low[moving], self.high[moving], self.low[~moving]
        vector = values.ndim == 3
        turn = self.turns[1]
        # The high face of sector j is the low face of sector j + 1.
        incoming = np.roll(values[:, high], 1, axis=0)
        total = values[:, low] + (incoming @ turn if vector else incoming)
        values[:, low] = total
        outgoing = np.roll(total, -1, axis=0)
        values[:, high] = outgoing @ turn.T if vector else outgoing
        if vector:
            whole = np.einsum("jab,jnb->na", self.turns, values[:, own])
            values[:, own] = np.einsum("jba,nb->jna", self.turns, whole)
        else:
            values[:, own] = values[:, own].sum(axis=0)
        return values

    @property
    def part_count(self):
        return self._parts()[0]

    def _parts(self):
        tets = self.mesh.tets
        links = sparse.coo_matrix((np.ones(tets.size), (np.repeat(tets[:, 0], tets.shape[1]), tets.ravel())),
                                  shape=(self.mesh.num_nodes,) * 2)
        return sparse.csgraph.connected_components(links, directed=False)

    def free_motions(self, index, held, *, one_body=False):
        """(3 nodes, count) rigid motions that index ``index`` and the supports leave free: of each part of the sector that
        shares no node with the others, or with ``one_body`` of the sector taken as a single rigid body."""
        parts, label = (1, np.zeros(self.mesh.num_nodes, dtype=int)) if one_body else self._parts()
        size = np.ptp(self.offsets, axis=0).max()
        local = np.zeros((self.mesh.num_nodes, 3, 6))
        local[:, :, :3] = np.eye(3)
        local[:, :, 3:] = np.cross(np.eye(3)[None], self.offsets[:, None] / size).swapaxes(1, 2)

        def motion(nodes):
            block = np.zeros((len(nodes), 3, 6 * parts), dtype=complex)
            np.put_along_axis(block, (6 * label[nodes][:, None] + np.arange(6))[:, None, :], local[nodes], axis=2)
            return block

        tie = self.phase(index) * self.turns[1]
        joined = motion(self.high) - np.einsum("ab,nbk->nak", tie, motion(self.low))
        rows = np.concatenate([joined.reshape(-1, 6 * parts), motion(np.arange(self.mesh.num_nodes))[held]])
        amplitudes = _null_space(rows.real if self.is_real(index) else rows, FREE)
        return (motion(np.arange(self.mesh.num_nodes)) @ amplitudes).reshape(3 * self.mesh.num_nodes, -1 if amplitudes.size else 0)

    def harmonics(self, sectors):
        """(N, ...) sector values in turned axes -> their (N, ...) harmonic components."""
        return np.fft.fft(sectors, axis=0) / self.count

    def sectors(self, components):
        """{index: w_n} of a real field -> its (N, ...) sector values in turned axes."""
        j = np.arange(self.count)
        total = 0.0
        for index, w in components.items():
            turn = np.exp(2j * np.pi * (index * j % self.count) / self.count)
            total = total + (1 if self.is_real(index) else 2) * np.multiply.outer(turn, w).real
        return total

    def wheel(self):
        """(mesh of all sectors with merged cut faces, (N, nodes) index of each sector's nodes in it).

        Face tags other than the cut faces and region names carry over; region interfaces do not.
        """
        linear, count = self.linear, self.count
        size = linear.num_nodes
        corner = self.low < size
        low, high = self.low[corner], self.high[corner]
        own = np.ones(size, dtype=bool)
        own[high] = False
        turning = own & ~self.on_axis[:size]
        fixed = np.flatnonzero(self.on_axis[:size])
        index = np.empty((count, size), dtype=int)
        index[:, fixed] = np.arange(len(fixed))
        step = int(turning.sum())
        index[:, turning] = len(fixed) + step * np.arange(count)[:, None] + np.arange(step)
        moving = low != high
        index[:, high[moving]] = np.roll(index, -1, axis=0)[:, low[moving]]
        nodes = np.empty((len(fixed) + step * count, 3))
        nodes[:len(fixed)] = linear.nodes[fixed]
        for j in range(count):
            nodes[index[j, turning]] = self.offsets[:size][turning] @ self.turns[j].T + self.point
        tags = {tag: np.concatenate([index[j][faces] for j in range(count)])
                for tag, faces in linear.tagged_faces.items() if tag not in self.cut_faces}
        mesh = Mesh3D(nodes, np.concatenate([index[j][linear.tets] for j in range(count)]), tagged_faces=tags,
                      regions=None if linear.regions is None else np.tile(linear.regions, count),
                      region_names=linear.region_names)
        if self.mesh is linear:
            return mesh, index
        quadratic = QuadraticMesh3D(mesh)
        keys = quadratic.edges[:, 0] * np.int64(mesh.num_nodes) + quadratic.edges[:, 1]
        pairs = np.sort(index[:, self.mesh.edges], axis=2)
        middle = np.searchsorted(keys, pairs[:, :, 0] * np.int64(mesh.num_nodes) + pairs[:, :, 1])
        return quadratic, np.hstack([index, mesh.num_nodes + middle])


def hermitian(basis, matrix):
    reduced = (adjoint(basis) @ matrix @ basis).tocsr()
    return (reduced + adjoint(reduced)) / 2


def solve(stiffness, load):
    """Solution of a positive definite Hermitian system, refined once."""
    scale = 1 / np.sqrt(stiffness.diagonal().real)
    diagonal = sparse.diags(scale)
    matrix = (diagonal @ stiffness @ diagonal).tocsr()
    inverse, negative = _pencil3d.factorize(matrix)
    if negative:
        raise _pencil3d.Singular(f"{negative} negative eigenvalue(s)")
    rhs = (scale * load).astype(matrix.dtype)
    x = inverse(rhs)
    x += inverse(rhs - matrix @ x)
    return scale * x


def _orthonormal(vectors, mass):
    """Columns with unit mass; repeated once to remove the rounding of nearly dependent columns."""
    for _ in range(2):
        gram = adjoint(vectors) @ (mass @ vectors)
        vectors = adjoint(linalg.solve_triangular(np.linalg.cholesky((gram + adjoint(gram)) / 2), adjoint(vectors), lower=True))
    return vectors


def lowest_modes(stiffness, mass, rigid, count, shift):
    """(values, vectors, number of rigid modes) of the ``count`` lowest modes of a Hermitian pencil.

    ``rigid`` spans the null space of the stiffness; its modes come first with the value 0. ``shift`` (> 0, in units
    of the values) makes a singular stiffness definite. Copies of a repeated value that the search missed are found
    from the number of negative eigenvalues of a shifted factorization, as in ``_pencil3d.lowest_modes``.
    """
    size, zeros = stiffness.shape[0], rigid.shape[1]
    scale = 1 / np.sqrt(stiffness.diagonal().real)
    diagonal = sparse.diags(scale)
    k, m = (diagonal @ stiffness @ diagonal).tocsr(), (diagonal @ mass @ diagonal).tocsr()
    unit = float(np.max(m.diagonal().real))
    m, shift = m / unit, shift * unit
    null = _orthonormal(rigid / scale[:, None], m) if zeros else np.empty((size, 0), dtype=k.dtype)

    def finish(values, vectors):
        values = np.concatenate([np.zeros(zeros), values])[:count]
        vectors = np.column_stack([null, vectors])[:, :count]
        return values / unit, scale[:, None] * vectors / np.sqrt(unit), min(zeros, count)

    if count <= zeros:
        return finish(np.empty(0), np.empty((size, 0)))

    def without_null(x):
        return x - null @ (adjoint(null) @ (m @ x))

    wanted = count - zeros
    if size <= _pencil3d.DENSE or count >= size - 2:
        a, b = k.toarray(), m.toarray()
        values, vectors = linalg.eigh(a, b, subset_by_index=(0, count - 1))
        if zeros < count and values[zeros] <= 0:
            raise _pencil3d.Singular("not positive definite")
        return finish(values[zeros:], _orthonormal(without_null(vectors[:, zeros:]), m))
    shifted = k + shift * m if zeros else k
    inverse, negative = _pencil3d.factorize(shifted)
    if negative:
        raise _pencil3d.Singular(f"{negative} negative eigenvalue(s)")
    # SciPy's complex search leaves reference cycles that hold ``apply`` until the garbage collector runs: the factor is taken away from it.
    factor = [inverse]
    del inverse
    found, values = np.empty((size, 0), dtype=k.dtype), np.empty(0)
    rng, search, before = np.random.default_rng(0), wanted, None
    while True:
        basis = np.column_stack([null, found])
        weighted = adjoint(m @ basis)

        def apply(x):
            y = factor[0](np.ravel(x).astype(k.dtype))
            return y - basis @ (weighted @ y)

        start = rng.standard_normal(size).astype(k.dtype)
        _, vectors = arpack_search(eigsh, k, k=min(search, size - 2), M=m, sigma=-shift if zeros else 0.0, which="LM",
                                   OPinv=LinearOperator(k.shape, matvec=apply, dtype=k.dtype), v0=apply(start), **arpack_rng("eigsh"))
        # One Rayleigh-Ritz step: the complex search does not orthogonalize inside a cluster.
        found = _orthonormal(without_null(np.column_stack([found, vectors])), m)
        projected = adjoint(found) @ (k @ found)
        values, turn = linalg.eigh((projected + adjoint(projected)) / 2)
        found = found @ turn
        # A guard: no mesh tried made the search miss a copy, not even 24 identical blocks held apart in one sector. Its test drops one.
        cut = values[wanted - 1] * (1 - _pencil3d.COUNT_MARGIN)
        missing = _pencil3d.factorize(k - cut * m)[1] - zeros - int(np.sum(values < cut))
        if missing <= 0:
            factor.clear()
            return finish(values[:wanted], found[:, :wanted])
        if (before is not None and missing >= before) or found.shape[1] + missing >= size - 2:
            factor.clear()
            raise _pencil3d.Unresolved(f"{missing} mode(s) below the highest returned frequency were not found")
        search = before = missing
