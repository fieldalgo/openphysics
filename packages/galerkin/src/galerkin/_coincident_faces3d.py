# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Boundary faces that lie on other boundary faces without sharing their nodes (package-private).

Two bodies meshed with their own nodes on a common face leave that face on the mesh boundary twice. A solve
gives each copy its natural condition, so nothing crosses the face: in the 3D eddy-current solves it is a gap
with n x H = 0 on both sides. The check finds such faces and the solves warn (a gap may be intended).

Two boundary nodes coincide when they are closer than ``RELATIVE_TOLERANCE`` times the diagonal of the mesh's
bounding box (grouped transitively). A boundary face is coincident when another boundary face has its three
vertices in the same three groups; faces that share some of their nodes are included. Faces that coincide as
surfaces but are triangulated differently on the two sides (vertices that do not match) are not found.
"""
import warnings
from itertools import pairwise

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


RELATIVE_TOLERANCE = 1e-9


class CoincidentBoundaryFacesWarning(UserWarning):
    """Boundary faces lie on other boundary faces without sharing their nodes: the solve sees a gap there."""


def _owners(tets, faces, num_nodes):
    """The tetrahedron that holds each of ``faces`` (sorted node triples on the boundary: exactly one each)."""
    local = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1).astype(np.int64)
    n = np.int64(num_nodes)
    keys = (local[:, 0] * n + local[:, 1]) * n + local[:, 2]
    want = (faces[:, 0].astype(np.int64) * n + faces[:, 1]) * n + faces[:, 2]
    order = np.argsort(keys, kind="stable")
    at = np.searchsorted(keys[order], want)
    return order[at] // 4


def coincident_boundary_faces(mesh):
    """``None``, or a dict on the coincident boundary faces: ``count``, ``tetrahedra``, ``faces``, ``box``,
    ``region_pairs`` ({(region, region): faces}, the two regions sorted; None names when the mesh has none)."""
    tets = mesh.tets
    if not len(tets) or tets.min() < 0 or tets.max() >= mesh.num_nodes:
        return None
    faces = mesh.boundary_faces()                              # sorted node triples, each exterior face once
    nodes = np.unique(faces)
    points = mesh.nodes[nodes]
    tol = RELATIVE_TOLERANCE * float(np.linalg.norm(mesh.nodes.max(axis=0) - mesh.nodes.min(axis=0)))
    pairs = cKDTree(points).query_pairs(tol, output_type="ndarray")
    if not len(pairs):
        return None
    n = len(nodes)
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, group = connected_components(graph, directed=False)
    paired = np.zeros(mesh.num_nodes, dtype=bool)
    paired[nodes[np.unique(pairs)]] = True
    group_of = np.full(mesh.num_nodes, -1, dtype=np.int64)
    group_of[nodes] = group
    # A face can coincide with another one only if one of its nodes has a twin.
    candidate = np.flatnonzero(paired[faces].any(axis=1))
    keys = np.sort(group_of[faces[candidate]], axis=1)
    _, inverse, count = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    hit = candidate[count[inverse.ravel()] > 1]
    if not len(hit):
        return None
    owner = _owners(tets, faces[hit], mesh.num_nodes)
    corners = mesh.nodes[faces[hit]].reshape(-1, 3)
    regions = {}
    hit_keys = np.sort(group_of[faces[hit]], axis=1)
    _, side = np.unique(hit_keys, axis=0, return_inverse=True)
    side = side.ravel()
    if mesh.regions is not None:
        ids = mesh.regions[owner]
        names = (np.asarray(mesh.region_names, dtype=object)[ids] if mesh.region_names is not None
                 else ids.astype(object))
    else:
        names = np.full(len(hit), None, dtype=object)
    # The region pair of each coincident triangle: the regions of the faces on it (two when only two sheets).
    order = np.argsort(side, kind="stable")
    bounds = np.flatnonzero(np.r_[True, np.diff(side[order]) != 0, True])
    for a, b in pairwise(bounds):
        members = names[order[a:b]]
        key = tuple(sorted({str(m) for m in members})) if members[0] is not None else (None,)
        regions[key] = regions.get(key, 0) + int(b - a)
    return {"count": int(len(hit)), "tetrahedra": owner, "faces": faces[hit],
            "box": (corners.min(axis=0), corners.max(axis=0)), "region_pairs": regions}


def warn_coincident_boundary_faces(mesh, stacklevel=3):
    """Warn (``CoincidentBoundaryFacesWarning``) when the mesh has coincident boundary faces; returns the info."""
    info = coincident_boundary_faces(mesh)
    if info is None:
        return None
    pairs = sorted(info["region_pairs"].items(), key=lambda item: -item[1])
    shown = "; ".join(f"{' | '.join('?' if r is None else r for r in key)}: {count}" for key, count in pairs[:3])
    if len(pairs) > 3:
        shown += f"; {len(pairs) - 3} more pair(s) of regions"
    lo, hi = info["box"]
    box = "[" + ", ".join(f"{a:.6g} .. {b:.6g}" for a, b in zip(lo, hi)) + "]"
    warnings.warn(f"{info['count']} boundary faces lie on other boundary faces without sharing their nodes "
                  f"(regions {shown}; within x, y, z {box}): the solve treats each as a gap with n x H = 0 on both "
                  f"sides, so no current or tangential field crosses it. Merge the nodes if the bodies touch; "
                  f"ignore this if the gap is intended.", CoincidentBoundaryFacesWarning, stacklevel=stacklevel)
    return info
