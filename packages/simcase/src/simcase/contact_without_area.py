# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductors that meet along an edge or at a point only: a contact without an area for a current to pass.

Linear elements carry a current across the nodes that two tetrahedra share, whether or not they share a face. Where only an edge
or a point joins two conductors, that current depends on the mesh. ``find`` looks for such a contact in a mesh of four-node
tetrahedra; ``flag`` warns of those that carry a current in a solved conduction, where a poor conductor may fill the space around
them."""
from __future__ import annotations

import numpy as np

CODE = "W-CONTACT-WITHOUT-AREA"
#: a region that conducts less than the two that meet by more than this factor does not join them. Measured on two squares of
#: a checkerboard between two electrodes, whose exact conductance is sqrt(s1 s2) times the thickness: with 8 elements along a
#: square the current is 5.5 % too high at a factor of 10, 16 % at 20, 27 % at 30, 90 % at 100
RATIO = 20.0

#: a contact is told when more than this share of the current of the terminals it is joined with goes over it. Measured on a bar
#: with pads, or with a dead strip or a block, along its edge: at 0.7 % the bar's current is 0.2 to 0.3 % off, at 4 to 7 % by 0.2 to 3 %.
#: Insulators that touch in a void pass 1e-12 of it, and the answer is right
SHARE = 0.01
#: a terminal with less than this share of the largest current is no measure for one: its faces carry the leak of an insulator
IDLE = 1e-6

_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
#: the three edges of each face, as numbers of ``_EDGES``
_FACE_EDGES = np.array([[3, 4, 5], [1, 2, 5], [0, 2, 4], [0, 1, 3]])


def _contacts(mesh, levels):
    """Yield ``(keys, width, label, mine, broken)`` for the corners (``width`` 4) and the edges (6) of the tetrahedra at each of
    ``levels``: ``keys`` the node or edge of each (tetrahedron, its corner or edge), ``label`` the group it is joined with by faces
    that hold the same one, ``mine`` those that must be joined, sorted by key, and ``broken`` the places in ``mine`` where two
    neighbours hold one node or edge in two groups."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets, n = np.sort(np.asarray(mesh.tets, dtype=np.int64), axis=1), int(mesh.num_nodes)
    faces = tets[:, _FACES].reshape(-1, 3)
    order = np.lexsort(faces.T)
    same = np.flatnonzero((faces[order[1:]] == faces[order[:-1]]).all(axis=1))
    first, second = order[same], order[same + 1]                                          # face numbers, 4 to a tetrahedron
    for held, on_face in ((tets, _FACES), (tets[:, _EDGES[:, 0]] * n + tets[:, _EDGES[:, 1]], _FACE_EDGES)):
        width, keys = held.shape[1], held.ravel()
        by = np.argsort(keys, kind="stable")
        for joined, joining in levels:
            open_ = np.ones(len(first), dtype=bool) if joining is None else joining[first // 4] & joining[second // 4]
            a, b = first[open_], second[open_]
            left, right = ((f // 4 * width)[:, None] + on_face[f % 4] for f in (a, b))
            label = connected_components(coo_matrix((np.ones(left.size, dtype=np.int8), (left.ravel(), right.ravel())),
                                                    shape=(len(keys), len(keys))), directed=False)[1]
            mine = by if joined is None else by[joined[by // width]]
            broken = np.flatnonzero((keys[mine[1:]] == keys[mine[:-1]]) & (label[mine[1:]] != label[mine[:-1]]))
            if len(broken):
                yield keys, width, label, mine, broken


def _place(mesh, key, width, one, other):
    """``(region, region, point (3,))`` of the node or edge ``key`` that the tetrahedra ``one`` and ``other`` hold."""
    names = sorted(mesh.region_names[int(np.asarray(mesh.regions)[t])] for t in (one, other))
    nodes = [key] if width == 4 else [key // int(mesh.num_nodes), key % int(mesh.num_nodes)]
    return *names, np.asarray(mesh.nodes, dtype=float)[nodes].mean(axis=0)


def find(mesh):
    """``(region, region, point (3,))`` of the first contact without an area, or None. At every node, and around every edge, the
    tetrahedra that hold it must be joined by faces that hold it too."""
    for keys, width, _label, mine, broken in _contacts(mesh, ((None, None),)):
        one, other = mine[broken[0]], mine[broken[0] + 1]
        return _place(mesh, keys[one], width, one // width, other // width)
    return None


def _nodal(mesh, current_density):
    """(T, 4) A: what each tetrahedron brings to the current balance of each of its corners, sorted by node as ``_contacts`` sorts
    them. At a node that is not on a terminal all of them add up to 0."""
    tets = np.sort(np.asarray(mesh.tets, dtype=np.int64), axis=1)
    p = np.asarray(mesh.nodes, dtype=float)[tets]
    sides = p[:, 1:] - p[:, :1]
    volume6 = np.linalg.det(sides)
    # the gradients of the corners 1 to 3 are the cofactors over 6 V, and that of corner 0 balances them
    cofactors = np.stack([np.cross(sides[:, 1], sides[:, 2]), np.cross(sides[:, 2], sides[:, 0]), np.cross(sides[:, 0], sides[:, 1])],
                         axis=1)
    out = np.einsum("tad,td->ta", cofactors, np.asarray(current_density, dtype=float)) * (np.sign(volume6) / 6.0)[:, None]
    return np.concatenate([-out.sum(axis=1, keepdims=True), out], axis=1)


def _scales(mesh, joined, currents, terminals):
    """(N,) A: for the nodes of each body of the tetrahedra ``joined``, bodies that share a node being one, the smallest current of
    a terminal that the body reaches, among those that carry one; the largest of all for a body that reaches none."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets, n = np.asarray(mesh.tets)[joined], int(mesh.num_nodes)
    links = np.concatenate([tets[:, [0, k]] for k in (1, 2, 3)])
    body = connected_components(coo_matrix((np.ones(len(links), dtype=np.int8), links.T), shape=(n, n)), directed=False)[1]
    held = np.zeros(n, dtype=bool)
    held[tets.ravel()] = True
    largest = max(currents.values())
    scale = np.full(int(body.max()) + 1, np.inf)
    for key, nodes in terminals.items():
        if currents[key] > IDLE * largest:
            reached = np.unique(body[nodes[held[nodes]]])
            scale[reached] = np.minimum(scale[reached], currents[key])
    scale[np.isinf(scale)] = largest
    return scale[body]


def weight(mesh, conductivity, current_density, terminals):
    """``(share, region, region, point (3,))`` of the contact that matters most in a solved conduction, or None: the share of a
    terminal's current (``_scales``) that goes over the contacts of one body. ``current_density`` (T, 3) A/m^2, ``terminals``
    ``{name: (F, 3) faces of a fixed potential}``.

    At a node that the groups of tetrahedra hold apart, what one group brings is the current that went over from the others. A node
    of a terminal is passed over: its groups take their current from the terminal. Around an edge whose ends are joined some other
    way the balance does not part the groups, and the least that all but one bring to its ends stands for it."""
    brought = _nodal(mesh, current_density)
    held, n = np.sort(np.asarray(mesh.tets, dtype=np.int64), axis=1), int(mesh.num_nodes)
    balance = np.bincount(held.ravel(), weights=brought.ravel(), minlength=n)
    nodes_of = {key: np.unique(faces) for key, faces in terminals.items()}
    currents = {key: abs(float(balance[nodes].sum())) for key, nodes in nodes_of.items()}
    if not currents or not max(currents.values()) > 0:
        return None
    fixed = np.zeros(n, dtype=bool)
    for nodes in nodes_of.values():
        fixed[nodes] = True
    found = None
    for level in _levels(mesh, conductivity):
        over, worst, parted = np.zeros(n), (0.0,), np.zeros(n, dtype=bool)
        for keys, width, label, mine, broken in _contacts(mesh, (level,)):
            opened = np.unique(keys[mine[broken]])
            if width == 4:
                parted[opened] = True
                opened = opened[~fixed[opened]]
                ends = [(opened, brought.ravel())]
            else:
                one, other = opened // n, opened % n
                free = ~(parted[one] | parted[other])
                opened, one, other = opened[free], one[free], other[free]
                ends = [(opened[~fixed[end]], brought[:, _EDGES[:, k]].ravel()) for k, end in enumerate((one, other))]
            for which, (chosen, gives) in enumerate(ends):
                if not len(chosen):
                    continue
                touched = np.flatnonzero(np.isin(keys, chosen))                           # all holders, good conductors or not
                group, of = np.unique(np.stack([keys[touched], label[touched]], axis=1), axis=0, return_inverse=True)
                of = of.ravel()
                good = np.bincount(of, weights=level[0][touched // width]) > 0            # groups of those that must be joined
                amount = np.where(good, np.abs(np.bincount(of, weights=gives[touched])), 0.0)
                place = np.searchsorted(chosen, group[:, 0])
                most = np.zeros(len(chosen))
                np.maximum.at(most, place, amount)
                crossing = np.bincount(place, weights=amount, minlength=len(chosen)) - most
                if width == 4:                                                            # more than two groups: half of in and out
                    crossing = np.minimum(crossing, np.bincount(place, weights=amount, minlength=len(chosen)) / 2)
                node = chosen if width == 4 else (chosen // n, chosen % n)[which]
                np.add.at(over, node, crossing)
                k = int(np.argmax(crossing))
                if crossing[k] > worst[0]:
                    mine_ = np.flatnonzero((group[:, 0] == chosen[k]) & good)
                    mine_ = mine_[np.argsort(-amount[mine_], kind="stable")[:2]]
                    worst = (float(crossing[k]), int(chosen[k]), width,
                             *(int(touched[np.flatnonzero((of == g) & level[0][touched // width])[0]] // width) for g in mine_),
                             int(node[k]))
        if not worst[0] > 0:
            continue
        scale = _scales(mesh, level[0], currents, nodes_of)
        # the contacts of one terminal's circuit together: bodies with one scale
        share = max(float(over[scale == value].sum()) / value for value in np.unique(scale[over > 0]))
        if found is None or share > found[0]:
            found = (share, *_place(mesh, *worst[1:5]))
    return found


def _levels(mesh, conductivity):
    """For each region's conductivity (its geometric mean, where it follows a temperature), the tetrahedra of the regions that
    conduct at least as well, and those of the regions within ``RATIO`` of it, which may join them."""
    regions, logs = np.asarray(mesh.regions), np.log(np.asarray(conductivity, dtype=float))
    count = np.bincount(regions, minlength=len(mesh.region_names))
    mean = np.exp(np.bincount(regions, weights=logs, minlength=len(count)) / np.maximum(count, 1))
    seen, out = set(), []
    for level in sorted(set(mean[count > 0].tolist()), reverse=True):
        # two values that rounding alone parts are one
        joined, joining = ((mean >= limit * (1 - 1e-9)) & (count > 0) for limit in (level, level / RATIO))
        if (key := (joined.tobytes(), joining.tobytes())) not in seen:
            seen.add(key)
            out.append((joined[regions], joining[regions]))
    return out


def flag(doc, mesh, conductivity, current_density, terminals) -> None:
    """Add ``W-CONTACT-WITHOUT-AREA`` to ``doc``, a solved conduction on ``mesh`` with ``conductivity`` (T,) S/m and
    ``current_density`` (T, 3) A/m^2 between ``terminals``, once, where more than ``SHARE`` of a terminal's current goes over such
    contacts."""
    found = weight(mesh, conductivity, current_density, terminals)
    if found is None or not found[0] > SHARE:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    _share, one, other, at = found
    who = f"two parts of the conductor {one}" if one == other else f"the conductors {one} and {other}"
    name = next(iter(doc.si["physics"]))
    report_late(doc, Diagnostic(CODE, f"physics.{name}.prescribed_electric_potential", (
        f"{who} meet only along an edge or at a point near ({', '.join(f'{float(v):.4g}' for v in at)}) m. Such a contact has no "
        "area for a current to pass, and what the elements let through there depends on the mesh: do not use the currents and the "
        "power of this answer. Draw them so that they overlap or share a face there, or leave a gap or an insulator between them")))
