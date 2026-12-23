# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Give the two sides of a region interface their own nodes, for a solve with a jump across it.

The mesh generators share the nodes of regions that touch, which is a perfect bond. A contact needs one node on
each side. ``split_regions`` works on a finished mesh of any 3D kind, just before the solve: positions, tetrahedra
(their order, orientation and regions) and exterior faces stay, and only node numbers are added.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from galerkin.mesh3d import OUTWARD_FACES, Mesh3D


@dataclass(frozen=True)
class SplitMesh:
    """``mesh``: the split ``Mesh3D``, whose tags are the original ones and two new ones per interface; ``source``: the
    original node of each of its nodes, (N',); ``size``: the number of original nodes."""

    mesh: Mesh3D
    source: np.ndarray
    size: int
    _slots: tuple                       # keys, corners and new corners of the original exterior triangles

    def faces(self, faces):
        """Exterior triangles of the original mesh in the split mesh's numbers, their winding kept."""
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        keys, old, new = self._slots
        wanted = _face_numbers(faces, self.size)
        row = np.minimum(np.searchsorted(keys, wanted), len(keys) - 1)
        if np.any(keys[row] != wanted):
            raise ValueError("a face is no exterior triangle of the mesh that was split")
        corner = (old[row][:, None, :] == faces[:, :, None]).argmax(axis=2)
        return np.take_along_axis(new[row], corner, axis=1)

    def gather(self, values):
        """Nodal amounts (their last axis the split mesh's nodes) summed over the copies of each original node."""
        values = np.asarray(values)
        out = np.zeros((*values.shape[:-1], self.size))
        np.add.at(out, (..., self.source), values)
        return out


def _face_numbers(faces, size):
    """One sortable number per triangle, the same for every order of its nodes."""
    low, middle, high = np.sort(np.asarray(faces, dtype=np.int64), axis=1).T
    if size > 2_000_000:                                     # size^3 stays inside an int64
        raise ValueError(f"split_regions takes at most 2,000,000 nodes, got {size}")
    return (low*size + middle)*size + high


def split_regions(mesh, pairs) -> SplitMesh:
    """Separate regions along every triangle they share: ``pairs`` is ``{(region, region): (tag, tag)}``, the new tags
    of the triangles on the first and the second region's side, each outward from its side and in the same order.

    A node gets one copy per group of its tetrahedra that hang together through triangles at that node, a triangle of
    a split interface not counting. Other regions stay bonded: where a third region is bonded to both sides, the
    interface ends and its edge keeps one node. A pair without a common triangle raises ``ValueError``.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    names, tets = list(mesh.region_names or ()), np.asarray(mesh.tets, dtype=np.int64)
    regions, count, size = np.asarray(mesh.regions), len(tets), mesh.num_nodes
    if len({frozenset(pair) for pair in pairs}) != len(pairs):
        raise ValueError("a pair of regions is given twice")
    wanted = {}
    for pair in pairs:
        if len(pair) != 2 or pair[0] == pair[1] or any(name not in names for name in pair):
            raise ValueError(f"{pair!r} is not a pair of two regions of the mesh ({', '.join(names)})")
        wanted[tuple(pair)] = tuple(names.index(name) for name in pair)

    slots = tets[:, OUTWARD_FACES].reshape(-1, 3)            # four outward triangles per tetrahedron
    owner = np.repeat(np.arange(count), 4)
    keys = _face_numbers(slots, size)
    order = np.argsort(keys, kind="stable")
    same = np.flatnonzero(keys[order][1:] == keys[order][:-1])
    one, two = order[same], order[same + 1]
    single = np.ones(len(keys), dtype=bool)
    single[one] = single[two] = False
    sides = np.sort(np.column_stack([regions[owner[one]], regions[owner[two]]]), axis=1)
    cut = {pair: np.flatnonzero(np.all(sides == sorted(ids), axis=1)) for pair, ids in wanted.items()}
    for pair, rows in cut.items():
        if not len(rows):
            raise ValueError(f"regions {pair[0]} and {pair[1]} share no face")
    joined = np.ones(len(one), dtype=bool)
    for rows in cut.values():
        joined[rows] = False

    def corner(t, nodes):
        return 4*t + np.argmax(tets[t] == nodes[:, None], axis=1)

    a, b, common = owner[one[joined]], owner[two[joined]], slots[one[joined]]
    rows = np.concatenate([corner(a, common[:, k]) for k in range(3)])
    cols = np.concatenate([corner(b, common[:, k]) for k in range(3)])
    graph = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(4*count, 4*count))
    _, label = connected_components(graph, directed=False)
    # copies of one node in the order of their first corner: the first keeps the node's number, the others follow
    _, first, inverse = np.unique(label, return_index=True, return_inverse=True)
    origin = tets.ravel()[first]
    rank = np.lexsort((first, origin))
    leading = np.r_[True, origin[rank][1:] != origin[rank][:-1]]
    number = np.empty(len(first), dtype=np.int64)
    number[rank[leading]] = origin[rank[leading]]
    # corners that meet only at a point or an edge were one node before; without a cut there they stay one
    touched = np.zeros(size, dtype=bool)
    for r in cut.values():
        touched[slots[one[r]]] = True
    extra = rank[~leading]
    keep = ~touched[origin[extra]]
    number[extra[keep]] = origin[extra[keep]]
    extra = extra[~keep]
    number[extra] = size + np.arange(len(extra))
    source = np.r_[np.arange(size), origin[extra]]
    new_tets = number[inverse.reshape(-1)].reshape(count, 4)
    new_slots = new_tets[:, OUTWARD_FACES].reshape(-1, 3)

    outer = np.flatnonzero(single)
    outer = outer[np.argsort(keys[outer], kind="stable")]
    split = SplitMesh(None, source, size, (keys[outer], slots[outer], new_slots[outer]))
    tags = {tag: split.faces(faces) for tag, faces in mesh.tagged_faces.items()}
    for pair, ids in wanted.items():
        left, right = one[cut[pair]], two[cut[pair]]
        swap = regions[owner[left]] != ids[0]
        for tag, side in zip(pairs[pair], (np.where(swap, right, left), np.where(swap, left, right))):
            if tag in tags:
                raise ValueError(f"the mesh already has a tag {tag!r}")
            tags[tag] = new_slots[side]
    return replace(split, mesh=Mesh3D(np.asarray(mesh.nodes, dtype=float)[source], new_tets, regions=regions.copy(),
                                      region_names=names, tagged_faces=tags))
