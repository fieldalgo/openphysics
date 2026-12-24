# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tetrahedral meshes cut along faces inside them, so that a P1 or P2 field may jump there, and the jumps as unknowns.
For the solvers; not public.

The cut works on the nodes of the space, vertices and midpoints alike. Around a node, two tetrahedra belong together when
they share a face that holds the node and is not cut; each group gets a copy of the node. Sharing an edge does not join.
So a rim inside the gas stays single, a surface that meets a wall is double there, three that meet along a line give three
copies. A midpoint is judged by itself: the edge between two rim vertices can lie inside a surface."""
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from ._acoustics3d_common import P1_FACE_MASS, P2_FACE_MASS_REF, face_areas
from .mesh3d import OUTWARD_FACES, Mesh3D, face_owners
from .quadratic_mesh3d import TET10_EDGES

_EDGE = {frozenset(pair): 4 + i for i, pair in enumerate(TET10_EDGES.tolist())}
#: the local nodes of each face of a tetrahedron: corners, then the midpoints 01, 12, 20
FACE_NODES = np.array([[a, b, c, _EDGE[frozenset((a, b))], _EDGE[frozenset((b, c))], _EDGE[frozenset((c, a))]]
                        for a, b, c in OUTWARD_FACES.tolist()])


def interior_tag_faces(mesh, tag, name):
    """The faces (F, 3) of an interior tag: a name of ``interior_faces`` or of ``interface_names``."""
    pairs = [key for key, own in mesh.interface_names.items() if own == tag]
    if tag in mesh.interior_faces and pairs:
        raise ValueError(f"{name}: {tag!r} is a name in mesh.interior_faces and in mesh.interface_names")
    if tag not in mesh.interior_faces and not pairs:
        if tag in mesh.tagged_faces:
            raise ValueError(f"{name}: {tag!r} lies on the boundary, which takes specific_acoustic_impedance")
        known = sorted({*mesh.interior_faces, *mesh.interface_names.values()})
        raise ValueError(f"{name}: unknown tag {tag!r}; the tags inside the mesh (interior_faces, interface_names) are {known}")
    faces = np.concatenate([mesh.interfaces[key] for key in pairs]) if pairs else mesh.interior_faces[tag]
    if not len(faces):
        raise ValueError(f"{name}: {tag!r} has no faces")
    if faces.min() < 0 or faces.max() >= mesh.num_nodes:
        raise ValueError(f"{name}: {tag!r} references nodes outside the mesh")
    return faces


def _pieces(faces):
    """(F,) the number of the connected piece of each face, joined through shared edges."""
    edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
    _, edge = np.unique(edges, axis=0, return_inverse=True)
    face = np.repeat(np.arange(len(faces)), 3)
    joined = sp.coo_matrix((np.ones(len(face)), (face, edge.reshape(-1))), shape=(len(faces), edge.max() + 1)).tocsr()
    return connected_components(joined @ joined.T, directed=False)[1]


def _aligned(faces):
    """(``faces`` (F, 3) with windings turned so that side 1 lies on one side of each connected piece, that of its first face;
    whether a piece has no two sides, such as a Moebius strip, and so keeps its windings).

    Two faces that share an edge agree when they run along it in opposite directions. Pieces join through the edges of exactly
    two faces."""
    ends = faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    _, edge, count = np.unique(np.sort(ends, axis=1), axis=0, return_inverse=True, return_counts=True)
    order = np.argsort(edge.reshape(-1), kind="stable")
    slots = order[np.repeat(count == 2, count)].reshape(-1, 2)
    forward, (one, two), size = ends[:, 0] < ends[:, 1], (slots // 3).T, len(faces)
    clash = size * (forward[slots[:, 0]] == forward[slots[:, 1]])
    # each face twice, as given and turned; a link joins the two states that agree
    links = np.concatenate([one, one + size]), np.concatenate([two + clash, two + size - clash])
    label = connected_components(sp.coo_matrix((np.ones(2 * len(one)), links), shape=(2 * size, 2 * size)), directed=False)[1]
    given, turned = label[:size], label[size:]
    first = np.full(label.max() + 1, size)
    np.minimum.at(first, given, np.arange(size))
    np.minimum.at(first, turned, np.arange(size))
    turn = (given != turned) & (given != given[first[given]])
    return np.where(turn[:, None], faces[:, [0, 2, 1]], faces), bool(np.any(given == turned))


def _groups(cells, near, keys, key, corner_count, on, cut_faces):
    """Labels of the items (tetrahedron of ``near``, local node), joined through every face that two of them share, holds the
    node and is not among ``cut_faces``. ``key`` (4 near) numbers the faces, ``keys`` counts them."""
    local = cells.shape[1]
    order = np.argsort(key, kind="stable")
    count = np.bincount(key, minlength=keys)
    first = np.concatenate([[0], np.cumsum(count)[:-1]])
    open_ = (count == 2) & ~cut_faces
    slots = np.stack([order[first[open_]], order[first[open_] + 1]])                 # two tetrahedra of each open face
    items, nodes = [], []
    for side in slots:
        t, k = side // 4, side % 4
        at = FACE_NODES[k][:, :corner_count]
        node = cells[near[t][:, None], at]
        turn = np.argsort(node, axis=1)
        items.append(np.take_along_axis(t[:, None] * local + at, turn, axis=1))
        nodes.append(np.take_along_axis(node, turn, axis=1))
    held = on[nodes[0]]
    size = len(near) * local
    return connected_components(sp.coo_matrix((np.ones(held.sum()), (items[0][held], items[1][held])), shape=(size, size)),
                                directed=False)[1]


def cut(mesh, quadratic, tags, name):
    """``mesh`` (a checked Mesh3D) and its P2 space ``quadratic``, or None, cut open along the faces of ``tags``.

    A namespace: ``linear``, a Mesh3D of the cut tetrahedra whose ``nodes`` are all nodes of the space; ``space``, None or
    what the P2 assembly reads (tets, num_nodes, tagged_faces); ``cells``, the space's tetrahedra; ``origin``, the given
    node behind each node, the copies after the last given one; ``faces`` {tag: (side 1, side 2)}, in the same node order,
    midpoints too, wound out of side 1, which is the same side all over a connected piece (``_aligned``); ``beside`` {tag: (2, F)} the tetrahedra there;
    ``open_share`` {tag: the share of its area whose faces have the same nodes on both sides, so that nothing jumps};
    ``one_sided``, the tags with a piece that has no two sides."""
    given, one_sided = {}, set()
    for tag in tags:
        given[tag], strip = _aligned(interior_tag_faces(mesh, tag, name))
        if strip:
            one_sided.add(tag)
    owners, taken = {}, {}
    for tag, faces in given.items():
        slots, count = face_owners(mesh.tets, mesh.num_nodes, faces)
        if np.any(count != 2):
            raise ValueError(f"{name}: {tag!r} holds {int(np.sum(count != 2))} faces that do not lie between two tetrahedra; a face of "
                             "the boundary takes specific_acoustic_impedance")
        owners[tag] = slots
        for face in map(tuple, np.sort(faces, axis=1).tolist()):
            if face in taken:
                raise ValueError(f"{name}: {tag!r} shares a face with {taken[face]!r}" if taken[face] != tag else
                                 f"{name}: {tag!r} holds a face twice")
            taken[face] = tag
    cells = np.asarray(mesh.tets if quadratic is None else quadratic.tets)
    coordinates = mesh.nodes if quadratic is None else quadratic.nodes
    corners = 3 if quadratic is None else 6
    lifted = {tag: np.asarray(f if quadratic is None else quadratic.lift_faces(f)) for tag, f in given.items()}

    size, local = len(coordinates), cells.shape[1]
    on = np.zeros(size, dtype=bool)
    for faces in lifted.values():
        on[faces.ravel()] = True
    near = np.flatnonzero(on[cells].any(axis=1))
    listed = np.sort(cells[near][:, OUTWARD_FACES].reshape(-1, 3), axis=1)
    everything = np.concatenate([listed, np.array(list(taken))])
    _, key = np.unique(everything, axis=0, return_inverse=True)
    key, keys = key.reshape(-1), key.max() + 1
    cut_faces = np.zeros(keys, dtype=bool)
    group = lambda faces: _groups(cells, near, keys, key[:len(listed)], corners, on, faces)
    before = group(cut_faces)
    cut_faces[key[len(listed):]] = True
    label = group(cut_faces)

    item = np.flatnonzero(on[cells[near]].ravel())
    node = cells[near].ravel()[item]
    pinched = np.unique(np.stack([node, before[item]], axis=1), axis=0)[:, 0]
    pinched = pinched[1:][pinched[1:] == pinched[:-1]]
    if len(pinched):
        tag = next(t for t, f in lifted.items() if np.isin(pinched[0], f))
        raise ValueError(f"{name}: at {coordinates[pinched[0]].tolist()} on {tag!r} the gas meets only at a point or an edge, even without "
                         "the cut, so its sides there are ambiguous: join the mesh through faces or part it there")
    groups, first = np.unique(label[item], return_index=True)
    order = np.lexsort((first, node[first]))
    whose = node[first][order]
    again = np.concatenate([[False], whose[1:] == whose[:-1]])
    number = np.where(again, size - 1 + np.cumsum(again), whose)
    of = np.zeros(label.max() + 1, dtype=np.int64)
    of[groups[order]] = number
    new = cells[near].ravel()
    new[item] = of[label[item]]
    cells = cells.copy()
    cells[near] = new.reshape(-1, local)
    before_cut = np.asarray(mesh.tets if quadratic is None else quadratic.tets)
    origin = np.concatenate([np.arange(size), whose[again]])

    def seen_from(tetrahedra, faces):
        """``faces`` in the numbering of the given tetrahedra."""
        at = np.argmax(before_cut[tetrahedra][:, None, :] == faces[:, :, None], axis=2)
        return cells[tetrahedra[:, None], at]

    sides, beside, open_share = {}, {}, {}
    for tag, faces in lifted.items():
        beside[tag] = owners[tag].T // 4
        sides[tag] = tuple(seen_from(t, faces) for t in beside[tag])
        closed = np.any(sides[tag][0] != sides[tag][1], axis=1)
        piece = _pieces(given[tag])
        if np.any(np.bincount(piece, weights=closed) == 0):
            raise ValueError(f"{name}: {tag!r} has a part whose faces have every node on the rim, so nothing separates the two sides: "
                             "use a finer mesh there")
        area = face_areas(mesh.nodes, given[tag])
        open_share[tag] = float(area[~closed].sum() / area.sum())
    outer = {}
    for tag, faces in (mesh if quadratic is None else quadratic).tagged_faces.items():
        slots, _count = face_owners(mesh.tets, mesh.num_nodes, faces[:, :3])
        outer[tag] = seen_from(slots[:, 0] // 4, faces)
    linear = Mesh3D(np.asarray(coordinates)[origin], cells[:, :4].copy(), regions=mesh.regions, region_names=mesh.region_names,
                    tagged_faces={tag: f[:, :3] for tag, f in outer.items()})
    space = None if quadratic is None else SimpleNamespace(tets=cells, num_nodes=len(origin), tagged_faces=outer)
    return SimpleNamespace(linear=linear, space=space, cells=cells, origin=origin, faces=sides, beside=beside, open_share=open_share,
                           one_sided=one_sided)


class Jumps:
    """The unknowns y of p = T y: the pressure at one copy of each node, and at its other copies the difference from it.

    With the difference itself as an unknown a tiny impedance does not swamp the gas's equations, whose sum over the copies
    has no term of it. ``held`` (N,) bool: copies with a prescribed pressure; where a node has any, the first is the one the
    others are measured from, so a held copy's unknown is known too."""

    def __init__(self, cut, held):
        size = len(cut.origin)
        self.base = cut.origin.copy()
        copies = np.flatnonzero(held)[::-1]
        self.base[:] = self._first(cut.origin, copies)[cut.origin]
        self.other = np.flatnonzero(self.base != np.arange(size))
        self.size = size
        ones = np.ones(size + len(self.other))
        self.T = sp.csr_matrix((ones, (np.concatenate([np.arange(size), self.other]),
                                       np.concatenate([np.arange(size), self.base[self.other]]))), shape=(size, size))
        self.faces, self.area = cut.faces, {tag: face_areas(cut.linear.nodes, one) for tag, (one, _two) in cut.faces.items()}

    @staticmethod
    def _first(origin, held):
        """The copy each given node is measured from: itself, or its first held copy (``held`` in falling order)."""
        first = np.arange(origin.max() + 1)
        first[origin[held]] = held
        return first

    def unknowns(self, pressure):
        """y of a pressure at the copies."""
        y = pressure.copy()
        y[self.other] -= pressure[self.base[self.other]]
        return y

    def _side(self, nodes):
        """(6 F or 3 F, N) the difference unknown at each face node: a row without entry at the copy measured from."""
        nodes = nodes.ravel()
        rows = np.flatnonzero(self.base[nodes] != nodes)
        return sp.csr_matrix((np.ones(len(rows)), (rows, nodes[rows])), shape=(len(nodes), self.size))

    def jump(self, tag):
        """(D, B): D y is p1 - p2 at the face nodes, B the mass matrix of the faces."""
        one, two = self.faces[tag]
        blocks = self.area[tag][:, None, None] * (P1_FACE_MASS if one.shape[1] == 3 else P2_FACE_MASS_REF)
        mass = sp.bsr_matrix((blocks, np.arange(len(one)), np.arange(len(one) + 1)))
        return self._side(one) - self._side(two), mass.tocsr()

    def scale(self, matrix, free):
        """(N,) factors that give every free difference unknown the largest diagonal entry of the pressures."""
        size = np.abs(matrix.diagonal())
        out, other = np.ones(self.size), np.zeros(self.size, dtype=bool)
        other[self.other] = True
        gas, jumps = free & ~other, free & other & (size > 0)
        out[jumps] = np.sqrt((size[gas].max() if gas.any() else 1.0) / size[jumps])
        return out
