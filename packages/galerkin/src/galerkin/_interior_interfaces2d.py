# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Planar meshes cut along interior edges, so that a field may jump there. For the solvers; not public."""
import numpy as np

from .core.triangles import triangle_geometry
from .mesh import Mesh


def cut(mesh, tags, name):
    """(the mesh with the edges of ``tags`` cut open, {tag: (pairs, pairs)}): the node pairs of each cut edge on its two
    sides, in the same order and direction.

    A node is repeated once for every group of triangles that the cut separates around it: twice inside an interface or
    where one meets the boundary, three times where three meet, and not at all at a rim inside the domain. The other tags
    follow the triangles their edges belong to; node tags become the exterior edges they stand for.

    ``mesh`` is checked here (``triangle_geometry``). The cut mesh would not pass that check, which refuses coincident nodes."""
    tri = triangle_geometry(mesh)[1]
    owners = {}
    for t, corners in enumerate(tri.tolist()):
        for i in range(3):
            owners.setdefault(frozenset((corners[i], corners[i - 1])), []).append(t)
    edges, whose = {}, {}
    for tag in tags:
        if tag not in mesh.boundary_edges:
            raise ValueError(f"{name}: {tag!r} is not a tag of mesh.boundary_edges")
        pairs = np.unique(np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1), axis=0)
        if not len(pairs):
            raise ValueError(f"{name}: {tag!r} has no edges")
        for pair in map(frozenset, pairs.tolist()):
            if len(owners.get(pair, ())) != 2:
                raise ValueError(f"{name}: {tag!r} holds an edge that does not lie between two triangles; an edge of the "
                                 "boundary takes specific_acoustic_impedance")
            if whose.setdefault(pair, tag) != tag:
                raise ValueError(f"{name}: {tag!r} shares an edge with {whose[pair]!r}")
        edges[tag] = pairs
    around = {n: [] for pair in whose for n in pair}
    for t, corners in enumerate(tri.tolist()):
        for n in corners:
            if n in around:
                around[n].append(t)
    new, origin = tri.copy(), list(range(len(mesh.nodes)))
    for n, fan in around.items():
        left, first = set(fan), True
        while left:
            group, stack = set(), [min(left)]
            while stack:
                t = stack.pop()
                if t in group:
                    continue
                group.add(t)
                stack += [s for m in tri[t].tolist() if m != n and (pair := frozenset((n, m))) not in whose
                          for s in owners[pair] if s not in group]
            left -= group
            if not first:
                members = np.array(sorted(group))
                new[members] = np.where(tri[members] == n, len(origin), new[members])
                origin.append(n)
            first = False

    def seen_from(t, pairs):
        return [[int(new[t][tri[t] == n][0]) for n in pair] for pair in pairs]

    sides = {}
    for tag, pairs in edges.items():
        two = [[seen_from(owners[frozenset(pair)][k], [pair])[0] for pair in pairs.tolist()] for k in (0, 1)]
        for pair, one, other in zip(pairs.tolist(), *two):
            if one == other:
                raise ValueError(f"{name}: the edge {pair} of {tag!r} ends inside the gas on both sides, so nothing separates its "
                                 "two faces: use at least two edges along it")
        sides[tag] = tuple(np.array(side, dtype=int) for side in two)
    kept = {}
    for tag, pairs in mesh.boundary_edges.items():
        pairs = np.asarray(pairs, dtype=int).reshape(-1, 2).tolist()
        kept[tag] = (np.concatenate(sides[tag]) if tag in sides else
                     np.array([seen_from(owners[frozenset(p)][0], [p])[0] if frozenset(p) in owners else p for p in pairs],
                              dtype=int).reshape(-1, 2))
    for tag, nodes in mesh.boundary.items():
        if tag not in kept:
            member = set(np.asarray(nodes, dtype=int).ravel().tolist())
            kept[tag] = np.array([seen_from(own[0], [sorted(pair)])[0] for pair, own in owners.items()
                                  if len(own) == 1 and pair <= member], dtype=int).reshape(-1, 2)
    out = Mesh(np.asarray(mesh.nodes)[origin], new, {}, kept, mesh.regions, mesh.region_names)
    return out, sides
