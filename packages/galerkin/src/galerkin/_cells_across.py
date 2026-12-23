# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How many cells lie across the narrowest passage between facing no-slip walls of a 3D flow mesh.

Package-private: galerkin.stokes3d, galerkin.navier_stokes3d and galerkin.transient_navier_stokes3d call
``coarse_passage`` and warn with its text. It reads the mesh and the prescribed velocity and changes nothing.

From the centroid of every no-slip wall face a ray runs straight in along the face's inward normal, tetrahedron by
tetrahedron, to the first exterior face. It counts when that is a no-slip wall face too, facing the first within
``FACING``. The cells across are the ray's length over the largest extent, along the ray, of any tetrahedron it
crosses: the largest cell, so that small cells at the walls do not hide a large one between them. On a box mesh this is
the number of divisions; tetrahedra of an unstructured mesh with the nominal size of n cells count between about
0.6 n and n (a few count lower). Unstructured meshes that are fine enough still have single long tetrahedra, so a
passage is coarse only where ``SHARE`` of the wall area of the like rays around it has fewer than ``CELLS`` cells. Only
rays of the same passage are asked (``_passages``): a resolved duct beside a coarse one says nothing about it.

Two walls that meet at a sharp edge have a gap that closes to nothing on any mesh; the rays between them are left out.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .mesh3d import OUTWARD_FACES

#: fewer cells than this across a passage is too coarse (a square duct's flow rate: -36 % at 1, about -5 % at 2)
CELLS = 1.5
#: walls face each other when their normals are opposite within 30 degrees
FACING = np.cos(np.pi/6)
#: the share of the wall area, among the rays around one, that must be below CELLS
SHARE = 0.75
#: the rays around one: mid-points within REACH of its lengths, no longer than LIKE of its lengths, as parallel as FACING
REACH, LIKE = 2.0, 1.5
#: wall faces that share an edge belong to one passage when their normals are within 60 degrees
SMOOTH = 0.5
#: a face through which the velocity passes, by its mean normal part over the largest speed, is an inlet, not a wall
THROUGH = 0.25
_GRAZING = 1e-13
_CHUNK = 1024


def _dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def wall_faces(mesh, prescribed, velocities):
    """The no-slip wall faces (F, 3), wound outward: every component of the velocity prescribed at the six nodes and, in
    every row of ``velocities`` (S, 3 n2), no flow through the face. ``prescribed`` lists the velocity components held."""
    faces = mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces())
    full = np.bincount(prescribed//3, minlength=mesh.num_nodes) == 3
    faces = faces[full[faces].all(axis=1)]
    corner = mesh.nodes[faces[:, :3]]
    normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    wall = np.ones(len(faces), dtype=bool)
    for u in velocities:
        middle = u.reshape(-1, 3)[faces[:, 3:]]                    # the midpoint rule is exact for a P2 flux
        through = np.abs(_dot(middle.mean(axis=1), normal))
        wall &= through <= THROUGH*np.linalg.norm(middle, axis=2).max(axis=1)
    return faces[wall, :3]


def _neighbours(tets):
    """The face slot 4 t + i on the other side of every face slot, -1 on the exterior."""
    faces = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1)
    order = np.lexsort((faces[:, 2], faces[:, 1], faces[:, 0]))
    ranked = faces[order]
    first = np.flatnonzero(np.all(ranked[1:] == ranked[:-1], axis=1))
    out = np.full(len(faces), -1, dtype=np.int64)
    a, b = order[first], order[first + 1]
    out[a], out[b] = b, a
    return out


def _rays(nodes, tets, walls):
    """The wall faces (F, 3) with their unit normals and areas, and the rays from their centroids that end on a facing
    wall: the wall faces each starts from and ends on (rows of the first), its length and its cells across."""
    across = _neighbours(tets)
    exterior = np.flatnonzero(across < 0)
    corners = tets[exterior[:, None]//4, OUTWARD_FACES[exterior % 4]]
    weight = np.array([len(nodes)**2, len(nodes), 1], dtype=np.int64)
    is_wall = np.isin(np.sort(corners, axis=1) @ weight, np.sort(walls, axis=1) @ weight)
    slots, walls = exterior[is_wall], corners[is_wall]
    corners = nodes[walls]
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    area = np.linalg.norm(normal, axis=1)
    normal /= area[:, None]
    row = np.full(len(across), -1, dtype=np.int64)
    row[slots] = np.arange(len(slots))

    start, direction = corners.mean(axis=1), -normal
    count = len(slots)
    length, largest, met = np.zeros(count), np.zeros(count), np.full(count, -1, dtype=np.int64)
    points = nodes[tets]
    # no ray longer than this is short of cells, or is near and like one that is
    limit = CELLS*LIKE*np.sqrt(max(_dot(e, e).max() for e in (points[:, i] - points[:, j]
                                                             for i in range(4) for j in range(i))))
    inverse = np.linalg.inv(np.swapaxes(points[:, 1:] - points[:, :1], 1, 2))
    gradient = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)       # (T, 4, 3)
    active, slot = np.arange(count), slots.copy()
    for _ in range(len(tets) + 10):
        if not len(active):
            break
        tet, each = slot//4, np.arange(len(active))
        here, d = points[tet], direction[active]
        largest[active] = np.maximum(largest[active], np.ptp(np.einsum("rni,ri->rn", here, d), axis=1))
        value = np.einsum("rni,ri->rn", gradient[tet], start[active] - here[:, 0])
        value[:, 0] += 1.0
        slope = np.einsum("rni,ri->rn", gradient[tet], d)
        slope[each, slot % 4] = 0.0                                                   # never back out where it came in
        with np.errstate(divide="ignore", invalid="ignore"):
            leave = np.where(slope < -_GRAZING*np.abs(slope).max(axis=1)[:, None], value/-slope, np.inf)
        face = np.argmin(leave, axis=1)
        length[active] = np.maximum(length[active], leave[each, face])
        out = 4*tet + face
        onward = across[out]
        met[active[onward < 0]] = row[out[onward < 0]]
        go = (onward >= 0) & (length[active] <= limit)
        active, slot = active[go], onward[go]
    met[active] = -1                                                      # not settled (rounding circles an edge)
    keep = np.flatnonzero(met >= 0)
    keep = keep[_dot(normal[met[keep]], direction[keep]) >= FACING]
    return walls, normal, area, keep, met[keep], length[keep], length[keep]/largest[keep]


def _shared_edges(walls, normal):
    """The edges (E, 2) that two wall faces share, the two faces (E, 2) and the cosine between their normals."""
    edges = np.sort(np.concatenate([walls[:, [0, 1]], walls[:, [1, 2]], walls[:, [2, 0]]]), axis=1)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges, face = edges[order], np.tile(np.arange(len(walls)), 3)[order]
    pair = np.flatnonzero(np.all(edges[1:] == edges[:-1], axis=1))
    both = np.column_stack([face[pair], face[pair + 1]])
    return edges[pair], both, _dot(normal[both[:, 0]], normal[both[:, 1]])


def _passages(walls, first, last, length, both, cosine):
    """The passage number of every ray. Two rays share a passage when their faces are neighbours on a smooth wall or one
    starts where the other ends, and one is not longer than LIKE times the other; and so on from ray to ray."""
    ray = np.full(walls, -1, dtype=np.int64)
    ray[first] = np.arange(len(first))
    pairs = np.concatenate([ray[both[cosine >= SMOOTH]], np.column_stack([np.arange(len(first)), ray[last]])])
    pairs = pairs[np.all(pairs >= 0, axis=1)]
    a, b = length[pairs[:, 0]], length[pairs[:, 1]]
    a, b = pairs[np.maximum(a, b) <= LIKE*np.minimum(a, b)].T
    return connected_components(sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(len(first),)*2), directed=False)[1]


def _towards_a_tip(sharp, start, direction, length, far):
    """Whether the planes of a ray's two walls meet within its length of a sharp wall edge."""
    out = np.zeros(len(start), dtype=bool)
    if not len(sharp):
        return out
    along = _dot(far, direction)
    closing = far - along[:, None]*direction                              # the way the gap closes, times the sine
    sine = np.linalg.norm(closing, axis=1)
    a, edge = sharp[:, 0], sharp[:, 1] - sharp[:, 0]
    for i in np.flatnonzero(sine > 1e-6):
        meet = start[i] + closing[i]*(length[i]*along[i]/sine[i]**2)
        t = np.clip(_dot(meet - a, edge)/_dot(edge, edge), 0.0, 1.0)
        out[i] = np.min(np.linalg.norm(meet - a - t[:, None]*edge, axis=1)) <= length[i]
    return out


def coarse_passage(mesh, prescribed, velocities):
    """``(cells across, gap, mid-point)`` of the passage between no-slip walls with the fewest cells across, when they are
    too few, else None. ``mesh`` is a QuadraticMesh3D; the other arguments are those of ``wall_faces``."""
    walls = wall_faces(mesh, prescribed, velocities)
    if len(walls) < 2:
        return None
    nodes, tets = mesh.linear_mesh.nodes, mesh.linear_mesh.tets
    walls, normal, areas, first, last, length, cells = _rays(nodes, tets, walls)
    if not np.any(cells < CELLS):
        return None
    edges, both, cosine = _shared_edges(walls, normal)
    start, direction = nodes[walls[first]].mean(axis=1), -normal[first]
    sharp = nodes[edges[cosine <= -FACING]]                                # interior angles below 30 degrees
    keep = ~_towards_a_tip(sharp, start, direction, length, normal[last])
    first, last, start, direction, length, cells = (v[keep] for v in (first, last, start, direction, length, cells))
    few = np.flatnonzero(cells < CELLS)
    if not len(few):
        return None
    area, passage = areas[first], _passages(len(walls), first, last, length, both, cosine)
    middle = start + 0.5*length[:, None]*direction
    tree = cKDTree(middle)
    confirmed = np.zeros(len(few), dtype=bool)
    for k in range(0, len(few), _CHUNK):
        ray = few[k:k + _CHUNK]
        around = tree.query_ball_point(middle[ray], REACH*length[ray])
        own = np.repeat(np.arange(len(ray)), [len(a) for a in around])
        other = np.concatenate(around).astype(np.int64)
        like = (passage[other] == passage[ray][own]) & (length[other] <= LIKE*length[ray][own])
        like &= (np.abs(_dot(direction[other], direction[ray][own])) >= FACING)
        own, other = own[like], other[like]
        total = np.bincount(own, weights=area[other], minlength=len(ray))
        short = np.bincount(own, weights=area[other]*(cells[other] < CELLS), minlength=len(ray))
        confirmed[k:k + _CHUNK] = short >= SHARE*total*(1 - 1e-12)
    if not confirmed.any():
        return None
    worst = few[confirmed][np.argmin(cells[few[confirmed]])]
    return float(cells[worst]), float(length[worst]), tuple(float(v) for v in middle[worst])


def message(found):
    """The warning's text for a passage ``coarse_passage`` found."""
    cells, gap, (x, y, z) = found
    return (f"a passage between no-slip walls has about {cells:.1f} cells across (gap {gap:.4g} m near ({x:.4g}, {y:.4g}, "
            f"{z:.4g}) m, counted with the largest cells there), fewer than {CELLS:g}: the flow rate or the pressure drop "
            "can be wrong by tens of per cent (a square duct: flow rate -36 % with 1 cell, about -5 % with 2); "
            "use at least 2 cells across every passage, better 3, and compare with a finer mesh")
