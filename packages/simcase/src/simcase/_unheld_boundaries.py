# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Which exterior boundaries of a planar hand-off no name of the document holds, judged by their curves and not by their names."""


def unheld_boundaries(h, names):
    """``[(boundary tag, whole)]`` in alphabetical order, of a hand-off ``h`` and the boundary names (sides, tags or selections) that
    take a condition: the tags with an exterior curve none of ``names`` holds. ``whole`` is False when ``names`` hold a part of it.

    A selection that equals the left side holds the left side; one that holds half of it leaves the other half."""
    rc = h.complex()
    exterior = set(rc.exterior_curves())
    held = set()
    for name in names:
        kind, chosen = rc.selections.get(name, (None, ()))
        held |= set(chosen) if kind == "boundary" else {i for i in exterior if rc.curves[i].tag == name}
    curves = {}
    for i in exterior:
        curves.setdefault(rc.curves[i].tag, set()).add(i)
    return [(tag, not own & held) for tag, own in sorted(curves.items()) if own - held]
