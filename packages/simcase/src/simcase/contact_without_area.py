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

#: the contacts are told when the tetrahedra at them, on their weaker sides, hold more than this share of the heat. Measured on a bar
#: with pads, or with a dead strip, along its edge: the current of the bar is then off by 0.3 %, by 1.5 to 3 % at 4e-3 to 1e-2.
#: Insulators that touch in a void hold 1e-13 of it, and the answer is right
SHARE = 1e-3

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


def weight(mesh, conductivity, power):
    """``(share, region, region, point (3,))`` of the contacts that matter most in a solved conduction, or None: ``power`` (T,) W is
    the heat of each tetrahedron. At a contact the group with the most heat is one side and the others are the other, whose heat
    stands for the current that goes over; ``share`` is that of all such tetrahedra together in the whole heat."""
    total, found = float(power.sum()), None
    if not total > 0:
        return None
    for level in _levels(mesh, conductivity):
        weak, worst = np.zeros(len(power), dtype=bool), (-1.0,)
        for keys, width, label, mine, broken in _contacts(mesh, (level,)):
            touched = mine[np.isin(keys[mine], keys[mine[broken]])]                       # every holder of a broken node or edge
            pairs = np.stack([keys[touched], label[touched]], axis=1)
            group, of = np.unique(pairs, axis=0, return_inverse=True)
            of = of.ravel()
            heat = np.bincount(of, weights=power[touched // width])
            order = np.lexsort((-heat, group[:, 0]))
            leads = np.ones(len(group), dtype=bool)
            leads[1:] = group[order[1:], 0] != group[order[:-1], 0]
            lead = np.empty(len(group), dtype=bool)
            lead[order] = leads
            weak[touched[~lead[of]] // width] = True
            k = int(np.argmax(np.where(lead, -1.0, heat)))                                # the weaker side with the most heat
            if heat[k] > worst[0]:
                strong = int(np.flatnonzero(lead & (group[:, 0] == group[k, 0]))[0])
                one, other = (touched[np.flatnonzero(of == g)[0]] // width for g in (k, strong))
                worst = (heat[k], group[k, 0], width, one, other)
        share = float(power[weak].sum()) / total
        if worst[0] >= 0 and (found is None or share > found[0]):
            found = (share, *_place(mesh, *worst[1:]))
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


def flag(doc, mesh, conductivity, joule_power_density) -> None:
    """Add ``W-CONTACT-WITHOUT-AREA`` to ``doc``, a solved conduction on ``mesh`` with ``conductivity`` (T,) S/m and
    ``joule_power_density`` (T,) W/m^3, once, where more than ``SHARE`` of its heat goes over such contacts."""
    found = weight(mesh, conductivity, np.asarray(joule_power_density, dtype=float) * mesh.volumes())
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
