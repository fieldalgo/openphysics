# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Straight segments through a tetrahedral mesh, face by face, to their first wall.

Private, consistent units. ``MeshWalk(mesh)`` holds the barycentric gradients of every tetrahedron, its
neighbour across each face and the exterior faces. ``advance`` carries points along straight segments: in
the tetrahedron holding the point, barycentric coordinate i is ``a_i + s b_i`` along the segment
``x + s d`` (0 <= s <= 1), so the segment leaves through the face whose coordinate reaches 0 first. ``a_i``
is always taken at the segment's start, so nothing accumulates over the faces crossed. An exterior face
ends the segment: that is a wall. Faces between regions are crossed like any other, unless the caller names them
as ``barriers``; then they end the segment too, on the near side.

Points are found first by ``galerkin.coupling.transfer3d.SourceIndex`` (a grid of bounding boxes). A
segment that crosses more faces than the mesh has tetrahedra plus 10 (rounding can circle an edge the
segment runs along) is settled by testing it against every exterior face, then by locating its end; when
that fails too it is reported as lost, never dropped.

Sums over components are written out, so that a point's result does not depend on how many others are
carried with it.
"""
from __future__ import annotations

import numpy as np

from .coupling.transfer3d import SourceIndex
from .core.checks import one_of
from .mesh3d import OUTWARD_FACES, Mesh3D

#: a barycentric coordinate that falls by less than this over the whole segment does not leave through its face
GRAZING = 1e-13

ARRIVED, WALL, LOST, BARRIER = 0, 1, 2, 3
#: what an exterior face does to what reaches it
WALLS = ("escape", "stop", "reflect")


def dot(a, b):
    """The dot product of matching (..., 3) rows, written out."""
    return a[..., 0] * b[..., 0] + a[..., 1] * b[..., 1] + a[..., 2] * b[..., 2]


class MeshWalk:
    """The neighbours and barycentric gradients of a ``Mesh3D``, and segments carried through it.

    ``neighbour`` (T, 4): the tetrahedron across the face opposite each local vertex, or ``-1 - f`` for
    exterior face ``f``. ``wall_faces`` (F, 3) outward wound, ``wall_owner`` (F,), ``wall_normal`` (F, 3)
    outward unit normals. ``barriers`` (T, 4): the faces, seen from their tetrahedron, that end a segment
    although a tetrahedron lies behind them.
    """

    def __init__(self, mesh: Mesh3D, barriers=None):
        self.mesh = mesh
        self.index = SourceIndex(mesh)
        nodes, tets = mesh.nodes, mesh.tets
        count = len(tets)
        inverse = self.index.inv                                    # lam_1..3 = inverse (x - x_0)
        self.gradient = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)   # (T, 4, 3)
        self.origin = self.index.x0
        faces = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1)
        order = np.lexsort((faces[:, 2], faces[:, 1], faces[:, 0]))
        ranked = faces[order]
        same = np.all(ranked[1:] == ranked[:-1], axis=1)
        if np.any(same[1:] & same[:-1]):
            raise ValueError("a face of the mesh belongs to more than two tetrahedra")
        first = np.flatnonzero(same)
        neighbour = np.full(4 * count, -1, dtype=np.int64)
        a, b = order[first], order[first + 1]
        neighbour[a], neighbour[b] = b // 4, a // 4
        single = np.ones(4 * count, dtype=bool)
        single[a] = single[b] = False
        slots = np.flatnonzero(single)
        neighbour[slots] = -1 - np.arange(len(slots))
        self.neighbour = neighbour.reshape(count, 4)
        self.wall_owner = slots // 4
        self.wall_faces = tets[self.wall_owner[:, None], OUTWARD_FACES[slots % 4]]
        outward = -self.gradient[self.wall_owner, slots % 4]
        self.wall_normal = outward / np.sqrt(dot(outward, outward))[:, None]
        self.crossing_limit = count + 10
        self.barriers = barriers

    def locate(self, points):
        """The tetrahedron holding each point, -1 outside the mesh."""
        return self.index.locate(points).tet

    def face_normal(self, slot):
        """The unit normals (S, 3) of faces ``4 t + i``, pointing out of tetrahedron t."""
        outward = -self.gradient[slot // 4, slot % 4]
        return outward / np.sqrt(dot(outward, outward))[:, None]

    def barycentric(self, tet, points):
        """The four barycentric coordinates (P, 4) of each point in its tetrahedron."""
        lam = self._slope(tet, points - self.origin[tet])
        lam[:, 0] += 1.0
        return lam

    def _slope(self, tet, direction):
        g = self.gradient[tet]
        return (g[:, :, 0] * direction[:, None, 0] + g[:, :, 1] * direction[:, None, 1]
                + g[:, :, 2] * direction[:, None, 2])

    def advance(self, tet, points, displacement):
        """Carry points in tetrahedra ``tet`` (P,) along ``displacement`` (P, 3).

        Returns (state, tet, fraction, wall): ``state`` ARRIVED, WALL, BARRIER or LOST; the tetrahedron
        reached; the fraction of the displacement covered (1 unless a face ended it; for a lost point, how far
        it was followed); and the exterior face met, the slot ``4 t + i`` of the barrier met, or -1.
        """
        count = len(points)
        state = np.full(count, ARRIVED)
        tet = np.array(tet, dtype=np.int64, copy=True)
        fraction = np.zeros(count)
        wall = np.full(count, -1, dtype=np.int64)
        active = np.arange(count)
        for _ in range(self.crossing_limit):
            if not active.size:
                return state, tet, fraction, wall
            here = tet[active]
            start = self.barycentric(here, points[active])
            slope = self._slope(here, displacement[active])
            leaving = slope < -GRAZING
            with np.errstate(divide="ignore", invalid="ignore"):
                reach = np.where(leaving, start / -slope, np.inf)
            face = np.argmin(reach, axis=1)
            leave = np.maximum(reach[np.arange(len(active)), face], fraction[active])
            inside = leave >= 1.0
            fraction[active[inside]] = 1.0
            moving, face, leave = active[~inside], face[~inside], leave[~inside]
            fraction[moving] = leave
            onward = self.neighbour[tet[moving], face]
            out = onward < 0
            state[moving[out]] = WALL
            wall[moving[out]] = -1 - onward[out]
            if self.barriers is None:
                active = moving[~out]
                tet[active] = onward[~out]
            else:
                held = ~out & self.barriers[tet[moving], face]
                state[moving[held]] = BARRIER
                wall[moving[held]] = 4 * tet[moving[held]] + face[held]
                active = moving[~out & ~held]
                tet[active] = onward[~out & ~held]
        for i in active:                                            # not settled by walking
            state[i], tet[i], fraction[i], wall[i] = self._settle(tet[i], points[i], displacement[i], fraction[i])
        return state, tet, fraction, wall

    def _settle(self, tet, point, displacement, fraction):
        """One segment the walk could not finish: every exterior face and barrier, then the end point."""
        slots = np.zeros(0, dtype=np.int64) if self.barriers is None else np.flatnonzero(self.barriers)
        t, i = slots // 4, slots % 4
        corner = self.mesh.nodes[np.concatenate([self.wall_faces, self.mesh.tets[t[:, None], OUTWARD_FACES[i]]])]
        owner = np.concatenate([self.wall_owner, t])
        normal = np.concatenate([self.wall_normal, self.face_normal(slots)])
        a, e1, e2 = corner[:, 0], corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
        towards = dot(normal, displacement[None])
        with np.errstate(divide="ignore", invalid="ignore"):
            s = dot(normal, a - point) / towards
            r = point + s[:, None] * displacement - a
            d11, d12, d22 = dot(e1, e1), dot(e1, e2), dot(e2, e2)
            r1, r2 = dot(r, e1), dot(r, e2)
            det = d11 * d22 - d12 * d12
            u, v = (d22 * r1 - d12 * r2) / det, (d11 * r2 - d12 * r1) / det
            hit = (towards > 0) & (s >= 0) & (s <= 1) & (u >= -1e-12) & (v >= -1e-12) & (u + v <= 1 + 1e-12)
        walls = len(self.wall_faces)
        hit[walls:] &= (s[walls:] > 1e-12) | (t == tet)             # not the barrier the segment starts from
        if hit.any():
            f = int(np.flatnonzero(hit)[np.argmin(s[hit])])
            return (WALL, owner[f], s[f], f) if f < walls else (BARRIER, owner[f], s[f], slots[f - walls])
        end = int(self.locate((point + displacement)[None])[0])
        return (ARRIVED, end, 1.0, -1) if end >= 0 else (LOST, tet, fraction, -1)


def wall_table(walk, wall_actions, default_wall_action):
    """The tag ("" for none) and the action (index into ``WALLS``) of every exterior face of a ``MeshWalk``, from the
    ``wall_actions`` and ``default_wall_action`` arguments of the public tracers."""
    mesh = walk.mesh
    one_of(default_wall_action, WALLS, "default_wall_action")
    actions = {} if wall_actions is None else wall_actions
    if not isinstance(actions, dict):
        raise TypeError("wall_actions must map boundary tags to 'escape', 'stop' or 'reflect'")
    unknown = [tag for tag in actions if tag not in mesh.tagged_faces]
    if unknown:
        raise ValueError(f"wall_actions names unknown face tag(s) {unknown}; this mesh has "
                         f"{sorted(mesh.tagged_faces)}")

    def key(faces):
        return [tuple(row) for row in np.sort(np.asarray(faces, dtype=np.int64), axis=1).tolist()]
    place = {k: i for i, k in enumerate(key(walk.wall_faces))}
    tags = np.full(len(place), "", dtype=object)
    codes = np.full(len(place), WALLS.index(default_wall_action))
    for tag, faces in mesh.tagged_faces.items():
        code = WALLS.index(one_of(actions.get(tag, default_wall_action), WALLS, f"wall_actions[{tag!r}]"))
        for k in key(faces):
            if k not in place:
                raise ValueError(f"face {k} of tag {tag!r} is not an exterior face of the mesh")
            tags[place[k]], codes[place[k]] = tag, code
    return tags, codes
