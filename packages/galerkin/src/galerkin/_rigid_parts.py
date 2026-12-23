# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The rank of the equations that hold rigid parts, which meet at nodes, on each other and on supports."""
import heapq

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

#: singular values at or below this are zero; the coordinates in the equations are over the size of the body
RANK_TOLERANCE = 1e-9
#: a part counts as held by its own equations alone only if their smallest singular value is above this
HELD_TOLERANCE = 1e-6
#: bodies of a separate part up to which the one that moves is found, from a dense matrix, to name it
DENSE_PARTS = 300


def rank_by_parts(blocks, count, width):
    """Rank of the equations ``blocks``, pairs (parts, rows), on ``width`` unknowns for each of ``count`` parts.

    ``rows`` has ``width`` columns for each of ``parts``, in that order. A part that its own equations hold is taken
    out first, with its columns, which can leave its neighbours held as well: supported bodies end here. The others are
    eliminated one at a time. Dense, the time would grow with the third power of the number of parts."""
    blocks, held = _take_out_held_parts(blocks, count, width)
    return width * int(held.sum()) + _eliminate(blocks, np.flatnonzero(~held).tolist(), width)


def _take_out_held_parts(blocks, count, width):
    """(the equations without the columns of the parts they hold, which parts those are)."""
    own, ties, of = [np.zeros((0, width)) for _ in range(count)], [], [[] for _ in range(count)]
    for members, rows in blocks:
        if len(members) == 1:
            own[members[0]] = np.vstack((own[members[0]], rows))
        else:
            for a in members:
                of[a].append(len(ties))
            ties.append((members, rows))
    held, queue = np.zeros(count, dtype=bool), list(range(count))
    while queue:
        part = queue.pop()
        rows = own[part]
        if held[part] or len(rows) < width:
            continue
        if len(rows) > width:
            rows = own[part] = np.linalg.qr(rows, mode="r")
        if np.linalg.svd(rows, compute_uv=False)[-1] <= HELD_TOLERANCE:
            continue
        held[part] = True
        for tie in of[part]:                                            # two parts: the other one keeps the equations
            members, rows = ties[tie]
            k = 1 - members.index(part)
            own[members[k]] = np.vstack((own[members[k]], rows[:, width * k:width * (k + 1)]))
            queue.append(members[k])
    left = [((a,), own[a]) for a in np.flatnonzero(~held).tolist() if len(own[a])]
    return left + [tie for tie in ties if not held[list(tie[0])].any()], held


def _eliminate(blocks, parts, width):
    """The rank, one part at a time, the one that meets the fewest others first.

    An orthogonal transformation splits the rows of a part into those that determine its unknowns (singular values above
    the tolerance) and those that no longer contain them, which stay as equations of its neighbours."""
    rank, rows_of = 0, dict(enumerate(blocks))
    touching, neighbours = {a: set() for a in parts}, {a: {a} for a in parts}
    for key, (members, _rows) in rows_of.items():
        for a in members:
            touching[a].add(key)
            neighbours[a].update(members)
    queue = [(len(neighbours[a]), a) for a in parts]
    heapq.heapify(queue)
    done, new = set(), len(rows_of)
    while queue:
        degree, part = heapq.heappop(queue)
        if part in done or degree != len(neighbours[part]):
            continue                                                    # an entry from before its neighbours changed
        done.add(part)
        gone = touching.pop(part)
        mine = [rows_of.pop(key) for key in sorted(gone)]
        others = sorted(neighbours[part] - {part})
        place = {a: width * (k + 1) for k, a in enumerate(others)} | {part: 0}
        front = np.zeros((sum(len(rows) for _members, rows in mine), width * (len(others) + 1)))
        at = 0
        for members, rows in mine:
            for k, a in enumerate(members):
                front[at:at + len(rows), place[a]:place[a] + width] = rows[:, width * k:width * (k + 1)]
            at += len(rows)
        for a in others:
            touching[a] -= gone
            neighbours[a].discard(part)
        if len(front):
            front = np.linalg.qr(front, mode="r")                       # the part's columns: only in the first rows
            left, values, _right = np.linalg.svd(front[:width, :width])
            found = int(np.sum(values > RANK_TOLERANCE))
            rank += found
            rest = np.vstack((left[:, found:].T @ front[:width, width:], front[width:, width:]))
            if others and len(rest):
                rows_of[new] = (others, rest)
                for a in others:
                    touching[a].add(new)
                    neighbours[a].update(others)
                new += 1
        for a in others:
            heapq.heappush(queue, (len(neighbours[a]), a))
    return rank


def separate_parts_2d(triangles, count):
    """(T,) number of the separate part each triangle is in; triangles that share a node are in one."""
    triangles = np.asarray(triangles)
    graph = sparse.coo_matrix((np.ones(2 * len(triangles)), (np.repeat(triangles[:, 0], 2), triangles[:, 1:].ravel())),
                              shape=(count, count))
    label = connected_components(graph, directed=False)[1][triangles[:, 0]]
    return np.unique(label, return_inverse=True)[1].ravel()


def rigid_parts_2d(triangles):
    """(T,) number of the rigid part each triangle is in; triangles that share an edge are in one."""
    triangles = np.asarray(triangles)
    sides = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    side = np.unique(sides, axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(side, kind="stable")
    same = side[order][1:] == side[order][:-1]
    owner = np.tile(np.arange(len(triangles)), 3)[order]
    joined = sparse.coo_matrix((np.ones(int(same.sum())), (owner[:-1][same], owner[1:][same])),
                               shape=(len(triangles),) * 2)
    return connected_components(joined, directed=False)[1]


def free_motions_2d(nodes, triangles, parts, held):
    """({separate part: free rigid motions} of those that ``held`` leaves free, (T,) mask of a rigid part that moves).

    parts: ``separate_parts_2d``. held: (points (H, 2), components (H,), triangles (H,)), prescribed displacement
    components, each at a point of its triangle. Rigid parts that meet at a node move together there; coordinates are
    over the size of the separate part."""
    nodes, triangles = np.asarray(nodes, dtype=float), np.asarray(triangles)
    body, count = rigid_parts_2d(triangles), int(parts.max()) + 1
    points, components, owner = held
    part_of_body = np.empty(int(body.max()) + 1, dtype=np.int64)
    part_of_body[body] = parts
    pairs = np.unique(np.column_stack((triangles.ravel(), np.repeat(body, 3))), axis=0)            # (node, body), node first
    low, high = np.full((count, 2), np.inf), np.full((count, 2), -np.inf)
    np.minimum.at(low, part_of_body[pairs[:, 1]], nodes[pairs[:, 0]])
    np.maximum.at(high, part_of_body[pairs[:, 1]], nodes[pairs[:, 0]])
    scale = (high - low).max(axis=1)
    centres = np.column_stack([np.bincount(pairs[:, 1], nodes[pairs[:, 0], c]) for c in (0, 1)])
    centres /= np.bincount(pairs[:, 1])[:, None]
    at = body[owner]
    x, y = ((points - centres[at]) / scale[part_of_body[at], None]).T
    first_axis = components == 0
    rows = np.column_stack((first_axis, ~first_axis, np.where(first_axis, -y, x))).astype(float)
    # the parts that are one body with clear supports, all at once: most meshes end here
    gram = np.zeros((len(centres), 3, 3))
    np.add.at(gram, at, rows[:, :, None] * rows[:, None, :])
    alone = np.bincount(part_of_body, minlength=count) == 1
    clear = np.linalg.eigvalsh(gram)[:, 0] > HELD_TOLERANCE
    supported = np.bincount(at, minlength=len(centres)) > 0
    open_parts = np.setdiff1d(np.arange(count), part_of_body[alone[part_of_body] & clear])
    free = {part: (3, body_number) for part, body_number in zip(
        part_of_body[alone[part_of_body] & ~supported].tolist(), np.flatnonzero(alone[part_of_body] & ~supported).tolist())}
    todo = [part for part in open_parts.tolist() if part not in free]
    if todo:
        pair_groups = _groups(part_of_body[pairs[:, 1]], count)
        row_groups = _groups(part_of_body[at], count)
        for part in todo:
            mine = row_groups[part]
            free_here = _free_motions_of(pairs[pair_groups[part]], nodes, centres, scale[part], rows[mine], at[mine])
            if free_here:
                free[part] = free_here
    if not free:
        return {}, None
    return {part: motions for part, (motions, _number) in sorted(free.items())}, body == free[min(free)][1]


def _groups(label, count):
    """The indices of each label, as a list of arrays."""
    return np.split(np.argsort(label, kind="stable"), np.cumsum(np.bincount(label, minlength=count))[:-1])


def _free_motions_of(pairs, nodes, centres, scale, rows, at):
    """(free motions, number of a body that moves) of one separate part, or None."""
    if pairs[0, 1] == pairs[:, 1].max() == pairs[:, 1].min():             # one body: its supports alone
        values = np.linalg.svd(rows if len(rows) <= 3 else np.linalg.qr(rows, mode="r"), compute_uv=False)
        motions = 3 - int(np.sum(values > RANK_TOLERANCE))
        return (motions, int(pairs[0, 1])) if motions else None
    own = np.unique(pairs[:, 1])

    def motion(point, b):                                               # by two translations and a turn of the body
        x, y = (point - centres[b]) / scale
        return np.array([[1.0, 0.0, -y], [0.0, 1.0, x]])

    first, blocks = {}, []
    for node, b in pairs.tolist():
        if node in first:
            a = first[node]
            blocks.append(((int(np.searchsorted(own, a)), int(np.searchsorted(own, b))),
                           np.hstack((motion(nodes[node], a), -motion(nodes[node], b)))))
        else:
            first[node] = b
    blocks += [((int(np.searchsorted(own, b)),), np.linalg.qr(rows[at == b], mode="r")) for b in np.unique(at).tolist()]
    motions = 3 * len(own) - rank_by_parts(blocks, len(own), 3)
    if not motions:
        return None
    if len(own) > DENSE_PARTS:
        return motions, int(own[0])
    dense = np.zeros((max(3 * len(own), sum(len(block) for _members, block in blocks)), 3 * len(own)))
    start = 0
    for members, block in blocks:
        for k, a in enumerate(members):
            dense[start:start + len(block), 3 * a:3 * a + 3] = block[:, 3 * k:3 * k + 3]
        start += len(block)
    null = np.linalg.svd(dense)[2][3 * len(own) - motions:]
    size = np.linalg.norm(null.reshape(motions, len(own), 3), axis=(0, 2))
    return motions, int(own[np.argmax(size)])


def where_2d(mesh, chosen, what="the separate part"):
    """Words for the part of a mesh that the ``chosen`` triangles make: its regions and its middle."""
    corners = np.asarray(mesh.nodes)[np.unique(np.asarray(mesh.triangles)[chosen])]
    x, y = 0.5 * (corners.min(axis=0) + corners.max(axis=0))
    names = [] if mesh.regions is None or not mesh.region_names else [
        str(mesh.region_names[r]) for r in np.unique(np.asarray(mesh.regions)[chosen])]
    of = f" of region{'s' if len(names) > 1 else ''} {', '.join(map(repr, names[:3]))}" if names else ""
    return f"{what}{of} about x = {x:.6g} m, y = {y:.6g} m"
