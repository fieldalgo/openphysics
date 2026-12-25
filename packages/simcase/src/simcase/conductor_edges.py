# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The sharp edges of perfect conductors in an ``em.driven3d`` document, and the grading to them (internal).

A void region (``"material": null``) is a perfect conductor there. The electric field is unbounded at an edge
that points into the field region, so the mesh is made small at such edges without being asked: ``SIZE_DIVISOR``
times smaller than the element size beside the edge, growing by one unit of length per unit of distance.
``mesh.conductor_edge_size`` replaces that size; a value at or above the element size turns the grading off.

The edges come from the exact complex (``geometry_engine3d.Complex3D``, pm), never from a mesh. Around an edge
there are four quadrants. The meshed ones form sectors, each between two faces that are a conductor's wall or an
open face (a port or an absorbing face). A sector of angle ``a`` between two walls has the leading exponent
180 / a, and between a wall and an open face 90 / a. The edge is sharp when the exponent is below 1: from
270 degrees between equal faces, from 180 degrees between a wall and an open face.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import numpy as np

TYPE = "em.driven3d"
KEY = "mesh.conductor_edge_size"
NOTE = "I-MESH-CONDUCTOR-EDGES"
#: the size at a sharp edge is the element size beside it over this. Chosen on two training windows at order 2
#: (docs/packages/simcase/em_driven3d.md) before the registered cases were run, and not changed after
SIZE_DIVISOR = 8


def entry_of(data) -> dict | None:
    """The document's ``em.driven3d`` physics entry (as written), or None."""
    physics = data.get("physics") if isinstance(data, dict) else None
    for p in (physics.values() if isinstance(physics, dict) else ()):
        if isinstance(p, dict) and p.get("type") == TYPE:
            return p
    return None


def open_names(data) -> list:
    """The names in the entry's ``ports`` and ``absorbing``, sorted: the faces that are not a conductor's wall."""
    p = entry_of(data) or {}
    lists = [p.get(key) for key in ("ports", "absorbing")]
    return sorted({n for names in lists if isinstance(names, list) for n in names if isinstance(n, str)})


def _writes_void(features) -> bool:
    if not isinstance(features, list):
        return False
    return any(isinstance(f, dict) and (("material" in f and f["material"] is None) or _writes_void(f.get("layers")))
               for f in features)


def digest_part(data):
    """What the mesh takes from the physics block: the open faces of a driven guide with a conductor in it, with a matched
    layer an object of these, the layer and the element order, or None where the geometry and mesh blocks alone make the mesh."""
    if entry_of(data) is None:
        return None
    from . import matched_layer
    faces, layer = _conductor_faces(data), matched_layer.written(data)
    if layer is None:
        return faces
    return {"open_faces": faces, "pml_thickness": layer, "element_order": matched_layer.order_of(data)}


def _conductor_faces(data) -> list | None:
    components = (data.get("geometry") or {}).get("components") if isinstance(data.get("geometry"), dict) else None
    if not isinstance(components, dict) or not any(isinstance(c, dict) and _writes_void(c.get("features"))
                                                   for c in components.values()):
        return None
    return open_names(data)


@dataclass(frozen=True)
class SharpEdge:
    """A straight sharp edge: along ``axis`` from ``start`` to ``end`` ((x, y, z), pm), ``size`` the element size
    beside it (pm, the smallest of the meshed regions it touches)."""

    axis: int
    start: tuple
    end: tuple
    size: int


def open_faces(cx, comp, names) -> list:
    """The outer faces of the complex the names select. A name that selects none is the kind's to refuse."""
    from .geometry_document import GeometryError
    from .geometry_engine3d import _resolve_boundary
    out = set()
    for name in names:
        try:
            out |= set(_resolve_boundary(cx, comp, name, KEY, ()))
        except GeometryError:
            continue
    return [cx.faces[i] for i in sorted(out) if cx.faces[i].exterior]


def _sectors(meshed: list, walls: list) -> list:
    """The sharp sectors around an edge, each the list of its quadrants. ``meshed`` is four flags in turning order,
    ``walls[i]`` the face between the quadrants i and i + 1: True for a conductor's wall, False for an open face
    (read only where one side is not meshed)."""
    out = []
    for first in range(4):
        if not meshed[first] or meshed[first - 1]:
            continue
        run = [first]
        while meshed[(run[-1] + 1) % 4] and len(run) < 4:
            run.append((run[-1] + 1) % 4)
        same = walls[first - 1] == walls[run[-1]]
        if len(run) >= (3 if same else 2):
            out.append(run)
    return out


def sharp_edges(cx, region_h: dict, opened) -> list:
    """The ``SharpEdge`` list of a complex, collinear pieces of one size joined, sorted. ``region_h`` is the
    element size of each meshed region (pm) and ``opened`` the open faces. A conductor with a sloped side is refused."""
    from .geometry_document import GeometryError
    from .geometry_engine3d import _plan_vertices
    rc, L, V = cx._plan, cx.levels, _plan_vertices(cx._plan)
    slabs = len(L) - 1
    at = {(c.fine, c.slab): c for c in cx.cells}

    def cell(fine, s):
        c = at.get((fine, s)) if fine is not None and 0 <= s < slabs else None
        return None if c is None or c.void else c
    level = {z: i for i, z in enumerate(L)}
    flat = {(cx.cells[c].fine, level[f.coord]) for f in opened if f.axis == 2 for c in f.minus | f.plus}
    upright: dict = {}
    for f in opened:
        if f.axis in (0, 1):
            along = [p[1 - f.axis] for p in f.loops[0]]
            heights = [p[2] for p in f.loops[0]]
            upright.setdefault((f.axis, f.coord), []).append((min(along), max(along), min(heights), max(heights)))

    def held(k, s):
        """Whether the outer face at the curve ``k`` in the slab ``s`` is a conductor's wall."""
        p, q = V[k.a], V[k.b]
        axis = 0 if p[0] == q[0] else 1
        middle = Fraction(p[1 - axis] + q[1 - axis]) / 2
        return not any(lo < middle < hi and zlo <= L[s] and L[s + 1] <= zhi
                       for lo, hi, zlo, zhi in upright.get((axis, p[axis]), ()))
    pieces: dict = {}

    def add(axis, place, lo, hi, meshed, walls):
        for run in _sectors([bool(cells) for cells in meshed], walls):
            size = min(region_h[c.region] for i in run for c in meshed[i])
            pieces.setdefault((axis, place, size), []).append((lo, hi))
    around: dict = {}
    for k in rc.curves:
        (xa, ya), (xb, yb) = V[k.a], V[k.b]
        if xa != xb and ya != yb:
            for s in range(slabs):
                if (cell(k.left, s) is None) != (cell(k.right, s) is None):
                    void = at.get((k.left if cell(k.left, s) is None else k.right, s))
                    name = "a body" if void is None else repr(void.provenance)
                    raise GeometryError(
                        f"component {cx.component!r}: a perfect conductor (material null) takes sides along the axes in "
                        f"{TYPE}, and {name} has a sloped side", path=f"geometry.components.{cx.component}",
                        code="E-CONTRACT")
        else:
            axis = 0 if ya == yb else 1
            lo, hi = sorted((V[k.a][axis], V[k.b][axis]))
            for i in range(slabs + 1):
                below, above = (cell(k.left, i - 1), cell(k.right, i - 1)), (cell(k.right, i), cell(k.left, i))
                meshed = [[c] if c else [] for c in below + above]
                if all(meshed) or not any(meshed):
                    continue
                walls = [i > 0 and held(k, i - 1), (k.right, i) not in flat, i < slabs and held(k, i),
                         (k.left, i) not in flat]
                add(axis, (V[k.a][1 - axis], L[i]), lo, hi, meshed, walls)
        for v, w in ((k.a, k.b), (k.b, k.a)):
            around.setdefault(v, []).append((k, V[w][0] - V[v][0], V[w][1] - V[v][1], v == k.a))
    for v, arms in around.items():
        for s in range(slabs):
            add_vertical(add, V[v], (L[s], L[s + 1]), arms, lambda fine, s=s: cell(fine, s),
                         lambda k, s=s: held(k, s))
    out = []
    for (axis, place, size), runs in pieces.items():
        runs = sorted(set(runs))
        joined = [list(runs[0])]
        for lo, hi in runs[1:]:
            if lo <= joined[-1][1]:
                joined[-1][1] = max(joined[-1][1], hi)
            else:
                joined.append([lo, hi])
        for lo, hi in joined:
            ends = []
            for u in (lo, hi):
                point = list(place)
                point.insert(axis, u)
                ends.append(tuple(point))
            out.append(SharpEdge(axis, ends[0], ends[1], size))
    return sorted(out, key=lambda e: (e.axis, e.start, e.end))


def add_vertical(add, place, heights, arms, cell, held) -> None:
    """The edge along z above the plan vertex ``place``: ``arms`` its curves as (curve, dx, dy, starts here)."""
    quadrants = [set(), set(), set(), set()]            # the fine cells at +x+y, -x+y, -x-y, +x-y
    between = [None, None, None, None]                  # the curve along +y, -x, -y, +x
    for k, dx, dy, starts in arms:
        left, right = (k.left, k.right) if starts else (k.right, k.left)     # as seen from the vertex
        if dx and dy:                                   # inside a quadrant: meshed on both sides, or on neither
            quadrants[(0 if dy > 0 else 3) if dx > 0 else (1 if dy > 0 else 2)].update((left, right))
            continue
        i = (0 if dy > 0 else 2) if dx == 0 else (1 if dx < 0 else 3)
        between[i] = k
        quadrants[i].add(right)
        quadrants[(i + 1) % 4].add(left)
    for _ in range(3):                                  # no curve between two quadrants: one cell
        for i in range(4):
            if between[i] is None:
                both = quadrants[i] | quadrants[(i + 1) % 4]
                quadrants[i], quadrants[(i + 1) % 4] = set(both), set(both)
    meshed = [[c for c in map(cell, sorted(q, key=lambda f: -1 if f is None else f)) if c is not None]
              for q in quadrants]
    if all(meshed) or not any(meshed):
        return
    add(2, place, *heights, meshed, [k is None or held(k) for k in between])


def edge_size(size: int, asked: int | None) -> int | None:
    """The size at an edge beside elements of ``size`` (pm), or None where nothing is graded."""
    near = max(size // SIZE_DIVISOR, 1) if asked is None else asked
    return near if near < size else None


def gradings(edges: list, region_h: dict, asked: int | None) -> list:
    """The gradings (``mesh3d_grading.Grading``) to the edges, one for each size at an edge. Each grows with slope 1
    up to the largest region size: the mesher caps every region with its own."""
    from .geometry_engine3d import _metres
    from .mesh3d_grading import Grading
    far, groups = max(region_h.values()), {}
    for e in edges:
        near = edge_size(e.size, asked)
        if near is not None:
            groups.setdefault(near, []).append([_metres(v) for v in e.start + e.end])
    return [Grading(_metres(near), _metres(far), _metres(far - near), np.array(blocks, dtype=np.float64), KEY,
                    (near, far, far - near)) for near, blocks in sorted(groups.items())]


def of_complex(cx, comp, region_h: dict, spec: dict) -> tuple:
    """``(sharp edges, gradings, notes)`` of a complex: ``spec`` is ``_mesh_options``'s ``conductor_edges``."""
    from physmat.units import Diagnostic
    if not any(c.void for c in cx.cells):
        return [], [], ()
    edges = sharp_edges(cx, region_h, open_faces(cx, comp, spec["open"]))
    graded = gradings(edges, region_h, spec["size"])
    if not graded:
        return edges, [], ()
    count = sum(len(g.blocks) for g in graded)
    sizes = " and ".join(f"{length(comp, g.asked_pm[0])}" for g in graded)
    return edges, graded, (Diagnostic(NOTE, KEY, (
        f"the mesh is graded to {count} sharp conductor edge{'s' if count > 1 else ''}: {sizes} there, growing by the "
        f"distance from the edge up to the element size; {KEY} sets another size, and the element size turns it off")),)


def length(comp, pm) -> str:
    """A length in the component's unit."""
    return f"{float(Fraction(pm) / comp.pm_per_unit):.6g} {comp.length_unit}"
