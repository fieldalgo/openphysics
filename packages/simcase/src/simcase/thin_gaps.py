# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-GEOMETRY-GAP``: a strip between two shapes of a 2D component that is very thin against the component.

Two dimensions rounded apart (a box of width 99.998 mm in a domain of 100 mm) leave a strip that nobody drew. The mesh follows
it with triangles as small as the strip is wide, and the time to make them grows with the square of their number: over half a minute at 30,000. The warning gives the two sides, the width and about how many triangles the strip takes, before anything is meshed.

A width that one shape states itself (its own ``w`` or ``h``, a layer's thickness) is meant and is not reported. Whether a strip
between two shapes was meant the document cannot tell, so the words say «if». Only sides along x and y are compared."""
from __future__ import annotations

from .geometry_document import GeometryError

CODE = "W-GEOMETRY-GAP"
#: a strip up to this share of the component's longer side: rounding to 4 or 5 digits leaves less
WIDTH = 3e-4
#: and at least this many times as long as wide
LENGTH = 20
#: triangles a strip takes, over its length by its width (measured, 5.8 to 6.2)
TRIANGLES = 6.0


def _sides(cx) -> dict:
    """``{(cell, axis): [(level, faces up, low, high, provenance)]}`` in pm of the straight sides along x or y of the meshed cells."""
    out: dict = {}
    at = [tuple(float(v.approx()) for v in p) for p in cx.vertices]
    for k in cx.curves:
        if k.kind != "line":
            continue
        p, q = at[k.a], at[k.b]
        for axis in (0, 1):
            if p[axis] != q[axis]:
                continue
            along = 1 - axis
            low, high = sorted((p[along], q[along]))
            forward = (q[along] > p[along]) == (axis == 1)           # the left cell of a side to +x lies above it, of one to +y on its -x side
            for cell, above in ((k.left, forward), (k.right, not forward)):
                if cell is not None and not cx.cells[cell].void:
                    out.setdefault((cell, axis), []).append((p[axis], above, low, high, k.provenance))
    return out


def _owners(provenance) -> set:
    return {name.split(".", 1)[0] for name in provenance}


def find(cx) -> list:
    """``[(axis, low side, high side, low level, high level, length, start, end)]`` in pm of the strips of a 2D ``RegionComplex``, the one that
    takes the most triangles first. A side is a provenance name such as ``wall.right``."""
    d = cx.domain
    limit = WIDTH * max(d["xmax"] - d["xmin"], d["ymax"] - d["ymin"])
    strips: dict = {}
    for (_cell, axis), sides in _sides(cx).items():
        lows = sorted((s for s in sides if s[1]), key=lambda s: s[0])                 # the cell lies above it
        highs = sorted((s for s in sides if not s[1]), key=lambda s: s[0])
        first = 0
        for low in lows:
            while first < len(highs) and highs[first][0] <= low[0]:
                first += 1
            for high in highs[first:]:
                if high[0] - low[0] > limit:
                    break
                start, end = max(low[2], high[2]), min(low[3], high[3])
                if end > start and not _owners(low[4]) & _owners(high[4]):
                    key = (axis, min(low[4]), min(high[4]), low[0], high[0])
                    strips.setdefault(key, []).append((start, end))
    out = []
    for key, parts in strips.items():
        length = sum(b - a for a, b in parts)
        if length >= LENGTH * (key[4] - key[3]):
            out.append((*key, length, min(a for a, _b in parts), max(b for _a, b in parts)))
    return sorted(out, key=lambda s: -s[5] / (s[4] - s[3]))


def text(strips, unit, pm_per_unit) -> str:
    """The words for the strips of one component."""
    axis, low, high, a, b, length, start, end = strips[0]
    u = lambda v: f"{v / pm_per_unit:.12g}"                       # noqa: E731
    x, y = "xy"[axis], "yx"[axis]
    name = lambda s: f"the {s.split('.', 1)[1]} side of the domain" if s.startswith("domain.") else s       # noqa: E731
    count = TRIANGLES * sum(s[5] / (s[4] - s[3]) for s in strips)
    more = f" ({len(strips) - 1} more such strips)" if len(strips) > 1 else ""
    return (f"a strip only {u(b - a)} {unit} wide lies between {name(low)} ({x} = {u(a)} {unit}) and {name(high)} ({x} = {u(b)} {unit}), from "
            f"{y} = {u(start)} to {u(end)} {unit}{more}. The mesh follows it with about {float(f'{count:.2g}'):,.0f} triangles, and the time "
            "to make them grows with the square of their number (30,000 took over half a minute). If the two sides were meant to meet, a dimension was rounded: give both the same "
            f"{x}. If the strip is meant, acknowledge this with accept on the component")


def check(doc) -> list:
    """The ``W-GEOMETRY-GAP`` diagnostics of a document's version 1 geometry. A document of one component keeps its evaluated
    complex (``Document.complex``), so the meshing that follows does not evaluate it again."""
    from physmat.units import Diagnostic

    from .geometry_engine import evaluate_component
    model = doc.geometry_model
    if model is None:
        return []
    out = []
    for comp in model.components.values():
        if comp.dimension == "3d":
            continue
        try:
            strips = find(doc.complex() if len(model.components) == 1 else evaluate_component(comp))
        except GeometryError:                     # refused by the document's kind, in its own words
            continue
        if strips:
            out.append(Diagnostic(CODE, f"geometry.components.{comp.name}", text(strips, comp.length_unit, float(comp.pm_per_unit))))
    return out
