# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Integrate the solved traction over triangles of a finite elastic interface."""
from dataclasses import dataclass

import numpy as np

from ._bond_resultant3d import BondSide, force_moment, selected_rows


def _facet_entries(tagged, aligned, offset):
    """Index aligned facet loads in the original tag's triangle and vertex order."""
    # A triangle is uniquely identified by its three physical node IDs on this side.
    tagged_order = np.lexsort(np.sort(tagged, axis=1).T[::-1])
    aligned_order = np.lexsort(np.sort(aligned, axis=1).T[::-1])
    rows = np.empty_like(tagged_order)
    rows[tagged_order] = aligned_order
    vertices = (tagged[:, :, None] == aligned[rows, None, :]).argmax(axis=2)
    return tagged.shape[1] * (offset + rows[:, None]) + vertices


@dataclass(frozen=True, eq=False)
class _ElasticSide:
    geometry: BondSide
    entries: np.ndarray
    sign: int
    loads: np.ndarray

    def measure(self, _nodal_force, position, face_indices):
        side = self.geometry
        if side.normal is None:
            raise ValueError("bond_resultant requires a planar bond tag with a consistent outward normal")
        rows = slice(None) if face_indices is None else selected_rows(face_indices, len(side.triangles))
        points = side.points[side.triangles[rows]].reshape(-1, 3)
        forces = self.loads[self.entries[rows]].reshape(-1, 3)
        if self.sign < 0:
            np.negative(forces, out=forces)
        # Each load integrates N_i times the facet traction. Both linear and
        # quadratic bases reproduce position, so nodal lever arms are exact.
        return force_moment(points, forces, side.areas[rows], side.normal, position)


class ElasticPatches:
    """Share tag permutations and geometry across all steps of one solve."""

    def __init__(self, sides, pairs, matched):
        self.sides = sides
        self.sources = {}
        offset = 0
        for pair, (a, b, _, _) in zip(pairs, matched):
            for tag, aligned, sign in zip(pair, (a, b), (1, -1)):
                side = sides[tag]
                entries = _facet_entries(side.nodes[side.triangles], aligned, offset)
                self.sources[tag] = (side, entries, sign)
            offset += len(a)

    def bind(self, face_loads):
        """Keep one snapshot's first-side facet loads for both signs of every pair."""
        loads = face_loads.reshape(-1, 3)
        loads.flags.writeable = False
        sides = self.sides.copy()
        for tag, source in self.sources.items():
            sides[tag] = _ElasticSide(*source, loads=loads)
        return sides
