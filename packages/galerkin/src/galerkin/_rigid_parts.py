# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The rank of the equations that hold rigid parts, which meet at nodes, on each other and on supports."""
import heapq

import numpy as np

#: singular values at or below this are zero; the coordinates in the equations are over the size of the body
RANK_TOLERANCE = 1e-9
#: a part counts as held by its own equations alone only if their smallest singular value is above this
HELD_TOLERANCE = 1e-6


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
