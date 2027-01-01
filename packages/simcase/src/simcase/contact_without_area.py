# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductors that meet along an edge or at a point only: a contact without an area for a current to pass.

Linear elements carry a current across the nodes that two tetrahedra share, whether or not they share a face. Where only an edge
or a point joins two conductors, that current depends on the mesh. ``find`` looks for such a contact in a mesh of four-node
tetrahedra; ``flag`` warns of one in a solved conduction, where a poor conductor may fill the space around it."""
from __future__ import annotations

import numpy as np

CODE = "W-CONTACT-WITHOUT-AREA"
#: a region that conducts less than the two that meet by more than this factor does not join them. Measured on two squares of
#: a checkerboard between two electrodes, whose exact conductance is sqrt(s1 s2) times the thickness: with 8 elements along a
#: square the current is 5.5 % too high at a factor of 10, 16 % at 20, 27 % at 30, 90 % at 100
RATIO = 20.0

_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
#: the three edges of each face, as numbers of ``_EDGES``
_FACE_EDGES = np.array([[3, 4, 5], [1, 2, 5], [0, 2, 4], [0, 1, 3]])


def find(mesh, levels=((None, None),)):
    """``(region, region, point (3,))`` of the first contact without an area, or None. At every node, and around every edge, the
    tetrahedra that hold it must be joined by faces that hold it too. ``levels``: pairs of masks over the tetrahedra, those that
    must be joined and those that may join them; None is all of them."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets, n = np.sort(np.asarray(mesh.tets, dtype=np.int64), axis=1), int(mesh.num_nodes)
    faces = tets[:, _FACES].reshape(-1, 3)
    order = np.lexsort(faces.T)
    same = np.flatnonzero((faces[order[1:]] == faces[order[:-1]]).all(axis=1))
    first, second = order[same], order[same + 1]                                          # face numbers, 4 to a tetrahedron
    for held, on_face in ((tets, _FACES), (tets[:, _EDGES[:, 0]] * n + tets[:, _EDGES[:, 1]], _FACE_EDGES)):
        # (tetrahedron, its corner or edge), joined where two tetrahedra share a face that holds the same one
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
                one, other = mine[broken[0]], mine[broken[0] + 1]
                names = sorted(mesh.region_names[int(np.asarray(mesh.regions)[k // width])] for k in (one, other))
                nodes = [keys[one]] if width == 4 else [keys[one] // n, keys[one] % n]
                return *names, np.asarray(mesh.nodes, dtype=float)[nodes].mean(axis=0)
    return None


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


def flag(doc, mesh, conductivity) -> None:
    """Add ``W-CONTACT-WITHOUT-AREA`` to ``doc``, a solved conduction on ``mesh`` with ``conductivity`` (T,) S/m, once."""
    found = find(mesh, _levels(mesh, conductivity))
    if found is None:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    one, other, at = found
    who = f"two parts of the conductor {one}" if one == other else f"the conductors {one} and {other}"
    name = next(iter(doc.si["physics"]))
    report_late(doc, Diagnostic(CODE, f"physics.{name}.prescribed_electric_potential", (
        f"{who} meet only along an edge or at a point near ({', '.join(f'{float(v):.4g}' for v in at)}) m. Such a contact has no "
        "area for a current to pass, and what the elements let through there depends on the mesh: do not use the currents and the "
        "power of this answer. Draw them so that they overlap or share a face there, or leave a gap or an insulator between them")))
