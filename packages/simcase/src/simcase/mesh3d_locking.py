# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of the 3D structure kinds: a slender body on too few four-node tetrahedra (internal).

Four-node tetrahedra are too stiff in bending: deflections come out small and frequencies high. The error follows
n, the body's thickness over the largest extent of its elements (their median), and hardly the slenderness. On
cantilevers of length 2 to 5 thicknesses the tip deflects 42 to 45 % too little at n = 2, 18 to 19 % at 4, 8 to
10 % at 6 and 5 to 6 % at 8. The check runs before the solve and does not see the load: a bar in pure tension
warns too, and a thin part of a thick body, a tube or an L-shape does not. SI units.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

CODE = "W-P1-LOCKING"
#: fewer elements than this across the thickness are reported
MIN_ACROSS = 6
#: a body bends when it reaches at least this many thicknesses from what holds it (84 % of a cantilever's tip
#: deflection is bending at 2, by beam theory)
MIN_REACH = 2
#: the element size the message advises: thickness over this
ADVISED = 8
#: relative rounding allowance of the two comparisons
ROUNDING = 1e-9


def slender(mesh, fixed) -> list:
    """``[(n, thickness, reach, axis, nodes)]`` of the bodies that warn, the worst (smallest n) first.

    A body is a set of tetrahedra joined by shared nodes. ``fixed`` holds the prescribed (node, component) pairs.
    Along each axis a the thickness is the body's extent, and the reach is the largest distance, in the plane normal
    to a, from a node of the body to the nearest one whose component a is held: 0 for a body held over its face."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, tets[:, 1:].ravel())), shape=(len(nodes), len(nodes)))
    labels = connected_components(graph, directed=False)[1]
    held = np.array(list(fixed), dtype=np.int64).reshape(-1, 2)
    largest = np.ptp(nodes[tets], axis=1).max(axis=1)
    of_tet = labels[tets[:, 0]]
    found = []
    for body in np.unique(of_tet):
        members = np.flatnonzero(labels == body)
        x = nodes[members]
        size = float(np.median(largest[of_tet == body]))
        worst = None
        for axis, thickness in enumerate(np.ptp(x, axis=0).tolist()):
            across = thickness / size
            if across >= MIN_ACROSS * (1 - ROUNDING) or (worst is not None and across >= worst[0]):
                continue
            holders = held[(held[:, 1] == axis) & (labels[held[:, 0]] == body), 0]
            if not len(holders):
                continue
            plane = [k for k in range(3) if k != axis]
            reach = float(cKDTree(nodes[holders][:, plane]).query(x[:, plane])[0].max())
            if reach >= MIN_REACH * thickness * (1 - ROUNDING):
                worst = (across, thickness, reach, axis, members)
        if worst is not None:
            found.append(worst)
    return sorted(found, key=lambda entry: entry[0])


def warn(doc, mesh, fixed, instead) -> None:
    """Append ``W-P1-LOCKING`` at ``mesh.element_size`` for the worst slender body, acknowledged by the physics
    entry's ``accept``. ``instead`` ends the message: what solves the same problem without locking."""
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    found = slender(mesh, fixed)
    if not found:
        return
    across, thickness, reach, axis, _members = found[0]
    comp = doc.component
    unit = 1e-12 * float(comp.pm_per_unit)

    def length(value):
        return f"{value / unit:.4g} {comp.length_unit}"

    bodies = "" if len(found) == 1 else f" ({len(found)} separate bodies are; this is the worst)"
    message = (f"the body is {length(thickness)} thick along {'xyz'[axis]} and reaches {length(reach)} from its supports, "
               f"with about {across:.2g} elements across the thickness (fewer than {MIN_ACROSS}){bodies}; linear "
               "tetrahedra lock in bending: deflections come out too small (about 45 % at 2 elements, 20 % at 4) and "
               f"frequencies too high. Use a mesh.element_size of at most {length(thickness / ADVISED)}, or {instead}. "
               "A body that does not bend is not affected")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(CODE)
    diagnostic = Diagnostic(CODE, "mesh.element_size", message)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))
