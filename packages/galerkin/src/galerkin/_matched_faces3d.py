# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact correspondence of separately numbered, matching exterior triangle meshes."""
from collections import Counter

import numpy as np

from .mesh3d import face_keys_and_parity


def _surface(mesh, tag, coord_ids, exterior, used, label):
    """Order nodes within each triangle, and triangles on the trace, by position."""
    faces = mesh.tagged_faces.get(tag)
    if faces is None or not len(faces):
        raise ValueError(f"{label} needs a nonempty exterior face tag, got {tag!r}")
    node_keys, parity = face_keys_and_parity(faces)
    for face, winding in zip(node_keys, parity):
        key = tuple(face)
        if exterior.get(key) != winding:
            raise ValueError(f"{label} tag {tag!r} needs outward-wound exterior faces")
        if key in used:
            raise ValueError(f"{label} tag {tag!r} overlaps a previously selected face")
        used.add(key)
    nodes = np.unique(faces)
    if np.unique(coord_ids[nodes]).size != nodes.size:
        raise ValueError(f"{label} tag {tag!r} has ambiguous coincident nodes")
    coordinates = coord_ids[faces]
    keys, winding = face_keys_and_parity(coordinates)
    order = np.lexsort(keys.T[::-1])
    ordered_nodes = np.take_along_axis(faces, np.argsort(coordinates, axis=1), axis=1)
    return keys[order], ordered_nodes[order], winding[order]


def matched_surface_pairs(mesh, pairs, excluded, label):
    """Yield two aligned node arrays per tag pair. Excluded faces carry other boundary data."""
    boundary = mesh.outward_boundary_faces()
    node_keys, parity = face_keys_and_parity(boundary)
    exterior = dict(zip(map(tuple, node_keys), parity))
    nodes = np.unique(boundary)
    coord_ids = np.full(mesh.num_nodes, -1, dtype=int)
    _, inverse = np.unique(mesh.nodes[nodes], axis=0, return_inverse=True)
    coord_ids[nodes] = inverse.ravel()
    # A third exterior sheet through the same triangle makes a two-sided
    # contact ambiguous, even if the third sheet was not named in the pair.
    multiplicity = Counter(map(tuple, np.sort(coord_ids[boundary], axis=1)))
    used = {tuple(face) for faces in excluded for face in np.sort(faces, axis=1)}
    for pair in pairs:
        if (not isinstance(pair, (list, tuple)) or len(pair) != 2 or any(not isinstance(tag, str) for tag in pair)
                or pair[0] == pair[1]):
            raise ValueError(f"{label} entries must be pairs of distinct exterior face tags")
        a_key, a, a_winding = _surface(mesh, pair[0], coord_ids, exterior, used, label)
        b_key, b, b_winding = _surface(mesh, pair[1], coord_ids, exterior, used, label)
        if not np.array_equal(a_key, b_key):
            raise ValueError(f"{label} {pair!r} needs exactly matching coincident triangles")
        if np.intersect1d(a, b).size:
            raise ValueError(f"{label} {pair!r} requires independent node numbers on each side")
        if np.any(a_winding == b_winding) or any(multiplicity[tuple(key)] != 2 for key in a_key):
            raise ValueError(f"{label} {pair!r} needs exactly two oppositely oriented exterior sheets")
        yield pair, a, b
