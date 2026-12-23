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


def open_boundaries(h, sides, names, word="boundary"):
    """``[(side, what)]``, in the order of ``sides``, of those that no name of ``names`` holds in full; ``what`` is "boundary 'left'", or "a part of
    boundary 'left'" when a selection holds the rest. ``word``: what a side is called. Without a version 1 complex there are no curves to compare,
    and a side is judged by its name."""
    if not getattr(h, "is_version_1", False):
        return [(side, f"{word} {side!r}") for side in sides if side not in names]
    rc = h.complex()
    drawn = {rc.curves[i].tag for i in rc.exterior_curves()}
    unheld = dict(unheld_boundaries(h, names))
    return [(side, f"{word} {side!r}" if unheld.get(side, True) else f"a part of {word} {side!r}")
            for side in sides if side not in names and (side in unheld or side not in drawn)]
