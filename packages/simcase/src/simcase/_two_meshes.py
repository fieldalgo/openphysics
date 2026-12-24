# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The verdict of a check that solves a document on two meshes (docs/packages/simcase/comparing_two_meshes.md)."""
from __future__ import annotations

import math

#: a relative change below this says nothing about the mesh
SAME = 1e-9
#: why, as the ``reason`` of such a check and in the words of a result
NOT_JUDGED = ("not judged: {names} the same on both meshes. Either the given data fix {it}, or these cells hold this solution "
              "exactly; the check cannot tell which, so it does not say that the mesh is fine enough")


def compare_meshes(quantities, limit) -> dict:
    """The verdict on ``{name: (coarse, fine)}`` or ``{name: (coarse, fine, scale)}``: numbers of one solution on two different meshes.

    The change of each is |coarse - fine| over ``scale``, by default |fine|. One below ``SAME`` is not judged: a prescribed flux, a
    reaction that equals the load or a power that equals the source does not move however wrong the field is. Watch at least one
    quantity that the given data do not fix. Returns

    - ``applicable``: whether any quantity was judged; if none was, ``reason`` in words;
    - ``changes``: {name: relative change}, and ``not_judged``: the names below ``SAME``;
    - ``quantity``, ``relative_change``: the judged one that changes most, None without one;
    - ``resolved``: whether that change is at most ``limit``, None without one.
    """
    if not quantities:
        raise ValueError("compare_meshes needs at least one quantity")
    changes = {}
    for name, (coarse, fine, *scale) in quantities.items():
        coarse, fine, size = float(coarse), float(fine), abs(float(scale[0] if scale else fine))
        if not all(map(math.isfinite, (coarse, fine, size))):
            raise ValueError(f"{name}: compare_meshes takes finite numbers")
        gap = abs(coarse - fine)
        changes[name] = gap/size if size else math.inf if gap else 0.0
    same = [name for name, change in changes.items() if change < SAME]
    judged = {name: change for name, change in changes.items() if change >= SAME}
    out = {"applicable": bool(judged), "changes": changes, "not_judged": same, "quantity": None, "relative_change": None, "resolved": None}
    if judged:
        worst = max(judged, key=judged.get)
        out.update(quantity=worst, relative_change=judged[worst], resolved=judged[worst] <= limit)
    else:
        one = len(same) == 1
        out["reason"] = NOT_JUDGED.format(names=" and ".join(same) + (" is" if one else " are"), it="it" if one else "them")
    return out
