# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The experimental Studio 3D view's server side: display triangles and section outlines.

``/api/model3d/display`` answers a display tessellation of a ``3d`` component, built here from
the exact region complex of ``simcase.geometry_engine3d`` (boxes and slab layers, stage 5
slice 1). It is not the mesh: every face of the complex is an axis-aligned polygon, split exactly
into rectangles (pm integers) and each rectangle into two triangles, so every triangle lies on its
face's plane, inside its polygon, and carries that face's id; each face lists its provenance
names. ``/api/model3d/section`` answers the outline where a plane x, y or z = const cuts the faces.
A component whose cylinders or spheres are in a meshloom builder shape has no exact complex: its
answers come from ``simcase.display_shapes3d`` (the faces the mesh's provenance names select,
drawn by a display rule of their own) in the same fields.

Arrays are little-endian and base64 encoded: float32 positions in metres from the domain centre
(each from its exact pm value), uint32 triangle indices, and the face id of each triangle. The
answer is deterministic: no set or dict order of the engine reaches it unsorted. Refusals carry
the engine's own words (``E-3D-COMBINATION`` names the feature).
"""

from __future__ import annotations

import base64
import json
import math
import re
import sys
from fractions import Fraction
from functools import partial
from pathlib import Path

import numpy as np
from fastapi import APIRouter, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse

from simcase import reader
from simcase import GeometryError, display_complex3d, display_shapes3d, parse_geometry, thermal3d_mesh_route, thermal3d_takes_selections
from .bodies import RequestRefused, diagnostics, exact_json, read_envelope
from . import heat3d_runs, mesh3d_jobs, run_warnings

STATIC = Path(__file__).parent / "static"
PM = 10 ** 12
AXES = "xyz"
router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
# The view's own files; a request only selects one of these fixed paths by name.
ASSETS = {name: (STATIC / name, mime) for name, mime in (
    ("model3d-view.mjs", "text/javascript"), ("model3d-model.mjs", "text/javascript"),
    ("model3d-mesh-view.mjs", "text/javascript"), ("model3d-mesh-model.mjs", "text/javascript"),
    ("workspace-mesh-time.mjs", "text/javascript"),
    ("model3d-via-stack.json", "application/json"), ("model3d-layer-stack-3d.json", "application/json"),
    ("model3d-via-slab-3d.json", "application/json"))}
#: feature types meshed in meshloom's builder shapes; their components are drawn by ``display_shapes3d``
CURVED = ("cylinder", "sphere")
#: the most built displays kept (review of #487, finding 11): a section request cuts the display the
#: display request built instead of building it again
DISPLAY_CACHE_SIZE = 8
_DISPLAYS: "OrderedDict" = None
_DISPLAYS_LOCK = None
#: Studio's sentence when the display lowered its circles to stay within its triangle budget
COARSENED_NOTE = ("Drawn with at most {n} sides per circle to stay within the 3D view's budget of 200,000 "
                  "triangles; areas and volumes are the exact ones.")


def _display_key(kind: str, doc: dict, component):
    """What a built display depends on: the kind (the prism complex or the shapes), the component named
    and the document itself, as canonical JSON (sorted keys; numbers as the request wrote them)."""
    import hashlib
    text = json.dumps(doc, sort_keys=True, separators=(",", ":"), ensure_ascii=False, default=str)
    return kind, component, hashlib.sha256(text.encode("utf-8")).hexdigest()


def _cached(kind: str, doc: dict, component, build):
    """``build()``, or the value a request for the same key built; at most ``DISPLAY_CACHE_SIZE`` are kept,
    the least recently used dropped first. A refusal is raised and not kept."""
    global _DISPLAYS, _DISPLAYS_LOCK
    import threading
    from collections import OrderedDict
    if _DISPLAYS is None:
        _DISPLAYS, _DISPLAYS_LOCK = OrderedDict(), threading.Lock()
    key = _display_key(kind, doc, component)
    with _DISPLAYS_LOCK:
        if key in _DISPLAYS:
            _DISPLAYS.move_to_end(key)
            return _DISPLAYS[key]
    value = build()
    with _DISPLAYS_LOCK:
        _DISPLAYS[key] = value
        while len(_DISPLAYS) > DISPLAY_CACHE_SIZE:
            _DISPLAYS.popitem(last=False)
    return value


def clear_display_cache() -> None:
    """Drop every kept display (tests)."""
    if _DISPLAYS is not None:
        with _DISPLAYS_LOCK:
            _DISPLAYS.clear()


def install(app) -> None:
    """Add the routes to ``app`` as plain routes (as ``geometry_api.install`` does)."""
    for route in [*router.routes, *heat3d_runs.router.routes]:     # the 3D heat run's routes too
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods),
                          include_in_schema=route.include_in_schema)


# ----------------------------------------------------------------------------- the complex

def _model_of(doc: dict, component: str | None):
    """The parsed model and the component's name (the first ``3d`` one if none is named)."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    if isinstance(doc, dict) and doc.get("openphysics") == "0.3" and \
            (not isinstance(geometry, dict) or "version" not in geometry):
        raise GeometryError("the document has a flat geometry block (no version); the region complex needs a "
                            "version 1 block (see docs/packages/simcase/geometry_document.md)")
    mesh3d_jobs.bound(doc)                         # Studio's piece bound, before the document is read
    model = parse_geometry(doc)
    if component is None:
        solid = [n for n, c in model.components.items() if c.dimension == "3d"]
        if not solid:
            names = ", ".join(repr(n) for n in model.components)
            raise GeometryError(f"the document has no 3d component ({names}): the 3D view takes 3d components; "
                                "2d and axisymmetric ones are drawn by the geometry lab")
        component = solid[0]
    return model, component


def complex_of(doc: dict, component: str | None = None):
    """``(model, component, complex)`` of a document's ``3d`` component (the first one if none is
    named), through the public ``simcase.display_complex3d``: for a component holding one layers
    feature (meshed through meshine.extrude) it is the complex the meshloom route would build."""
    def build():
        model, name = _model_of(doc, component)
        cx = display_complex3d(model, name)
        return model, model.components[cx.component], cx
    return _cached("complex", doc, component, build)


def builder_shapes(model, component: str):
    """``simcase.display_shapes3d`` of a ``3d`` component holding a cylinder or a sphere (refused in
    the builder's words when no builder takes it), else None: that component goes through the complex."""
    comp = model.components.get(component)
    if comp is None or comp.dimension != "3d" or not any(f.type in CURVED for f in comp.features):
        return None
    return display_shapes3d(model, component)


def shapes_of(doc: dict, component: str | None = None):
    """``(model, component, Display3D)`` when the document's ``3d`` component holds cylinders or spheres
    (meshed in a meshloom builder shape), else None."""
    def build():
        model, name = _model_of(doc, component)
        shapes = builder_shapes(model, name)
        return None if shapes is None else (model, model.components[shapes.component], shapes)
    return _cached("shapes", doc, component, build)


def _rectangles(face) -> list[tuple[int, int, int, int]]:
    """The face's polygon as disjoint rectangles (u0, u1, v0, v1) in pm, u < v the other two axes.

    Exact: the grid of all loop coordinates, a cell kept when its centre is inside (even-odd over
    every loop edge), cells merged into runs along u, equal runs merged along v."""
    ua, va = (i for i in range(3) if i != face.axis)
    us = sorted({p[ua] for loop in face.loops for p in loop})
    vs = sorted({p[va] for loop in face.loops for p in loop})
    edges = [((p[ua], p[va]), (q[ua], q[va])) for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1])]
    upright = [(a[0], min(a[1], b[1]), max(a[1], b[1])) for a, b in edges if a[0] == b[0]]

    def inside(cu2, cv2):                       # doubled centre coordinates: exact integers
        return sum(1 for u, lo, hi in upright if 2 * u > cu2 and 2 * lo < cv2 < 2 * hi) % 2 == 1

    open_runs: dict = {}
    out = []
    for j in range(len(vs) - 1):
        runs, i = [], 0
        cv2 = vs[j] + vs[j + 1]
        while i < len(us) - 1:
            if inside(us[i] + us[i + 1], cv2):
                k = i
                while k + 1 < len(us) - 1 and inside(us[k + 1] + us[k + 2], cv2):
                    k += 1
                runs.append((us[i], us[k + 1]))
                i = k + 1
            else:
                i += 1
        still = {}
        for run in runs:
            still[run] = open_runs.pop(run, vs[j])
        for (u0, u1), v0 in open_runs.items():
            out.append((u0, u1, v0, vs[j]))
        open_runs = still
    for (u0, u1), v0 in open_runs.items():
        out.append((u0, u1, v0, vs[-1]))
    return sorted(out, key=lambda r: (r[2], r[0], r[3], r[1]))


def _uv(face):
    return tuple(i for i in range(3) if i != face.axis)


def _rectilinear(face) -> bool:
    """Whether every edge of an axis-aligned face runs along one of its two axes."""
    ua, va = _uv(face)
    return all(p[ua] == q[ua] or p[va] == q[va] for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1]))


def _trapezoids(face) -> list:
    """An axis-aligned face whose edges are not all along its axes (a horizontal face of a trapezoid or
    polygon extrude) as exact trapezoids [(u, v) x 4], counter-clockwise: the face cut into strips at
    every vertex's v; in a strip its edges do not meet, so they pair up inside-outside (holes too)."""
    ua, va = _uv(face)
    edges = [((Fraction(p[ua]), Fraction(p[va])), (Fraction(q[ua]), Fraction(q[va])))
             for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1]) if p[va] != q[va]]
    edges = [(a, b) if a[1] < b[1] else (b, a) for a, b in edges]
    vs = sorted({Fraction(p[va]) for loop in face.loops for p in loop})
    out = []
    for v0, v1 in zip(vs, vs[1:]):
        crossing = []
        for a, b in edges:
            if a[1] <= v0 and b[1] >= v1:
                at = [a[0] + (b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]) for v in (v0, v1)]
                crossing.append((at[0] + at[1], at[0], at[1]))
        crossing.sort()
        for (_, l0, l1), (_, r0, r1) in zip(crossing[::2], crossing[1::2]):
            out.append([(l0, v0), (r0, v0), (r1, v1), (l1, v1)])
    return out


def _plane_pieces(face) -> list:
    """The axis-aligned face as convex (u, v) polygons, counter-clockwise: its rectangles when every edge
    runs along its axes (``_rectangles``), else its trapezoids."""
    if _rectilinear(face):
        return [[(u0, v0), (u1, v0), (u1, v1), (u0, v1)] for u0, u1, v0, v1 in _rectangles(face)]
    return _trapezoids(face)


def tessellate(cx) -> list[tuple[int, list, list]]:
    """``(face index, pm vertices, triangles)`` of every face of the complex, in face order. A sloped
    extrude side (a vertical quad, ``Face3D.axis`` 3) is its two triangles."""
    out = []
    for face in cx.faces:
        if face.axis not in (0, 1, 2):
            loop = face.loops[0]
            out.append((face.index, [tuple(p) for p in loop], [(0, k, k + 1) for k in range(1, len(loop) - 1)]))
            continue
        ua, va = _uv(face)
        index: dict = {}
        vertices: list = []
        triangles: list = []

        def vertex(u, v):
            if (u, v) not in index:
                p = [0, 0, 0]
                p[face.axis], p[ua], p[va] = face.coord, u, v
                index[(u, v)] = len(vertices)
                vertices.append(tuple(p))
            return index[(u, v)]
        for piece in _plane_pieces(face):
            corners = [vertex(u, v) for u, v in piece]
            for t in ((0, 1, 2), (0, 2, 3)):
                k = [corners[i] for i in t]
                if len(set(k)) == 3:                    # a trapezoid with a corner of zero width is a triangle
                    triangles.append(tuple(k))
        out.append((face.index, vertices, triangles))
    return out


# ----------------------------------------------------------------------------- the answers

def _b64(array: np.ndarray, dtype: str) -> str:
    return base64.b64encode(np.ascontiguousarray(array, dtype=np.dtype(dtype).newbyteorder("<")).tobytes()).decode()


def _frame(cx):
    """Twice the domain centre (pm, exact) and a converter of pm points to float32 metres from it."""
    origin2 = [cx.domain[k + "min"] + cx.domain[k + "max"] for k in AXES]
    return origin2, lambda p: [float(Fraction(2 * p[i] - origin2[i], 2 * PM)) for i in range(3)]


def _material(material):
    return material if material is None or isinstance(material, str) else "(homogeneous)"


def display_view(doc: dict, component: str | None = None) -> dict:
    """The display answer of one ``3d`` component; raises ``GeometryError`` on a refusal."""
    shaped = shapes_of(doc, component)
    if shaped is not None:
        return _display_shapes(*shaped)
    return _display(*complex_of(doc, component))


def _alone(cx) -> dict:
    """Per face, its provenance names that select that face and no other (sorted)."""
    faces_of: dict = {}
    for f in cx.faces:
        for n in f.provenance:
            faces_of.setdefault(n, []).append(f.index)
    return {f.index: [n for n in sorted(f.provenance) if faces_of[n] == [f.index]] for f in cx.faces}


def _display(model, comp, cx) -> dict:
    unit = float(comp.pm_per_unit)
    alone = _alone(cx)
    origin2, to_m = _frame(cx)
    positions, indices, owner, faces = [], [], [], []
    for face_index, vertices, triangles in tessellate(cx):
        face = cx.faces[face_index]
        base = len(positions)
        positions += [to_m(p) for p in vertices]
        first = len(owner)
        indices += [[base + i for i in t] for t in triangles]
        owner += [face_index] * len(triangles)
        regions = [sorted({cx.cells[c].region for c in side}) for side in face.sides]
        sloped = face.axis not in (0, 1, 2)          # a sloped extrude side: no axis, no single coordinate
        faces.append({"id": face_index, "axis": None if sloped else AXES[face.axis],
                      "at": None if sloped else float(Fraction(face.coord) / comp.pm_per_unit),
                      "names": sorted(face.provenance), "alone": alone[face_index],
                      "minus": regions[0], "plus": regions[1],
                      "exterior": face.exterior, "tag": face.tag,
                      "area": float(Fraction(face.area) / comp.pm_per_unit ** 2),
                      "first_triangle": first, "triangle_count": len(triangles)})
    edges, edge_faces = [], []
    for face in cx.faces:
        for loop in face.loops:
            for p, q in zip(loop, loop[1:] + loop[:1]):
                edges += [to_m(p), to_m(q)]
                edge_faces.append(face.index)
    regions = []
    for name in cx.region_names():
        mine = [c for c in cx.cells if c.region == name]
        regions.append({"name": name, "material": _material(mine[0].material), "void": mine[0].void,
                        "volume": float(Fraction(cx.volume_of_region(name)) / comp.pm_per_unit ** 3),
                        "faces": [f.index for f in cx.faces
                                  if any(cx.cells[c].region == name for c in f.minus | f.plus)]})
    tags: dict = {}
    for f in cx.faces:
        if f.tag:
            tags.setdefault(f.tag, []).append(f.index)
    half = [Fraction(cx.domain[k + "max"] - cx.domain[k + "min"], 2 * PM) for k in AXES]
    return {
        "ok": True, "component": cx.component, "unit": str(comp.length_unit),
        "components": [{"name": n, "dimension": c.dimension} for n, c in model.components.items()],
        "metres_per_unit": unit / PM, "origin_m": [float(Fraction(o, 2 * PM)) for o in origin2],
        "domain": {k: float(Fraction(v) / comp.pm_per_unit) for k, v in sorted(cx.domain.items())},
        "half_extent_m": [float(h) for h in half],
        "regions": regions, "faces": faces,
        "selections": [{"name": n, "kind": kind, "entries": sorted(chosen)}
                       for n, (kind, chosen) in sorted(cx.selections.items())],
        "tags": [{"tag": t, "faces": ids} for t, ids in sorted(tags.items())],
        "counts": {"faces": len(faces), "triangles": len(owner), "vertices": len(positions), "edges": len(edge_faces)},
        "positions": _b64(np.array(positions, dtype=np.float32).reshape(-1, 3), "f4"),
        "indices": _b64(np.array(indices, dtype=np.uint32).reshape(-1, 3), "u4"),
        "triangle_faces": _b64(np.array(owner, dtype=np.uint32), "u4"),
        "edges": _b64(np.array(edges, dtype=np.float32).reshape(-1, 3), "f4"),
        "edge_faces": _b64(np.array(edge_faces, dtype=np.uint32), "u4"),
        "summary": _summary(cx, comp, regions, faces),
    }


# ----------------------------------------------------------------------------- the builder's check

_FEATURE = re.compile(r"features\[(\d+)\]")


def _cross(a, b, p):
    """Twice the signed area of (a, b, p): > 0 when p is left of a -> b."""
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def _area(poly) -> Fraction:
    """The exact area of a simple polygon (shoelace)."""
    return abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1]))) / 2


def _ccw(poly) -> list:
    poly = [(Fraction(x), Fraction(y)) for x, y in poly]
    if sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1])) < 0:
        poly.reverse()
    return poly


def _clip(subject, convex) -> list:
    """The part of a simple polygon inside a convex counter-clockwise one (Sutherland-Hodgman, exact)."""
    out = list(subject)
    for a, b in zip(convex[-1:] + convex[:-1], convex):
        if not out:
            break
        inp, out, s = out, [], out[-1]
        for p in inp:
            cs, cp = _cross(a, b, s), _cross(a, b, p)
            if (cp >= 0) != (cs >= 0):
                t = cs / (cs - cp)
                out.append((s[0] + t * (p[0] - s[0]), s[1] + t * (p[1] - s[1])))
            if cp >= 0:
                out.append(p)
            s = p
    return out


def _triangles(poly) -> list:
    """A simple counter-clockwise polygon as triangles (ear clipping, exact); a convex one as itself."""
    n = len(poly)
    if all(_cross(poly[k - 1], poly[k], poly[(k + 1) % n]) >= 0 for k in range(n)):
        return [poly]
    out, v = [], list(poly)
    while len(v) > 3:
        for strict in (False, True):        # a vertex on the cut is no ear first; strictly inside only if none is
            for k in range(len(v)):
                a, b, c = v[k - 1], v[k], v[(k + 1) % len(v)]
                turn = _cross(a, b, c)
                if turn < 0:
                    continue
                if turn > 0:
                    others = [p for p in v if p not in (a, b, c)]
                    if strict and any(_cross(a, b, p) > 0 and _cross(b, c, p) > 0 and _cross(c, a, p) > 0
                                      for p in others):
                        continue
                    if not strict and any(_cross(a, b, p) >= 0 and _cross(b, c, p) >= 0 and _cross(c, a, p) >= 0
                                          for p in others):
                        continue
                    out.append([a, b, c])
                del v[k]                    # an ear, or a vertex on a straight run (no area)
                break
            else:
                continue
            break
        else:
            raise GeometryError("an extrude's polygon profile could not be cut into triangles")
    if _cross(*v) > 0:
        out.append(v)
    return out


def _profile(d) -> list:
    """The corners (pm, exact) of an extrude's rect, trapezoid or polygon profile, as written."""
    t = d["type"]
    if t == "rect":
        x, y, w, h = (Fraction(d[k]) for k in ("x", "y", "w", "h"))
        return [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
    if t == "trapezoid":
        cx, y, w, h, wt = (Fraction(d[k]) for k in ("cx", "y", "w", "h", "w_top"))
        return [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
    return [tuple(p) for p in d["points"]]


def _rect(x0, x1, y0, y1) -> list:
    return [(Fraction(x0), Fraction(y0)), (Fraction(x1), Fraction(y0)), (Fraction(x1), Fraction(y1)),
            (Fraction(x0), Fraction(y1))]


def _pieces(comp, feature) -> list:
    """The exact prisms a feature fills, as (convex counter-clockwise footprint in pm, z0, z1): a box,
    each slab layer of a layers feature, an extrude's profile (a concave polygon cut into triangles).
    The complex takes no other feature type (it refuses them first)."""
    d = feature.data
    if feature.type == "box":
        return [(_rect(d["xmin"], d["xmax"], d["ymin"], d["ymax"]), d["zmin"], d["zmax"])]
    if feature.type == "extrude":
        return [(tri, d["zmin"], d["zmax"]) for tri in _triangles(_ccw(_profile(d["profile"])))]
    dom = comp.domain
    out, z = [], d["z0"]
    for lay in d["layers"]:
        out.append((_rect(dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"]), z, z + lay["thickness"]))
        z += lay["thickness"]
    return out


def _shared(a, b, inside=None) -> Fraction:
    """The exact volume (pm^3) two convex prisms share (within a third, ``inside``, when given); 0 when
    they only touch."""
    prisms = (a, b) if inside is None else (a, b, inside)
    dz = min(p[2] for p in prisms) - max(p[1] for p in prisms)
    if dz <= 0:
        return Fraction(0)
    common = a[0]
    for p in prisms[1:]:
        common = _clip(common, p[0])
        if len(common) < 3:
            return Fraction(0)
    return _area(common) * dz


def _coverage(comp, cx) -> list:
    """Per feature: its volume inside the domain, the volume its own cells keep (from the complex),
    the later features that take part of it, for a box its evaluated size and for a layers feature
    each layer's evaluated [z0, z1], in the component's unit.

    Every number is exact until it is written in the unit: a feature's volume inside the domain is
    its footprint clipped to the domain times its z extent clipped to the domain (a box, a slab layer,
    a rect, trapezoid or polygon extrude, in exact rationals); the owned volume sums its cells in the
    complex. A later feature takes part of it when it keeps volume and the two shapes share volume
    inside the domain, not only when their bounding boxes overlap (a box in the notch of an L-shaped
    extrude takes none). A limit, as for boxes before: a later feature that shares volume with it
    inside the domain is listed even when an even later one hides that volume."""
    dom = comp.domain
    domain = (_rect(dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"]), dom["zmin"], dom["zmax"])
    pieces = [_pieces(comp, f) for f in comp.features]
    owned = [0] * len(pieces)
    for c in cx.cells:
        if c.feature_index >= 0:
            owned[c.feature_index] += c.volume
    unit3 = comp.pm_per_unit ** 3
    out = []
    for i, f in enumerate(comp.features):
        volume = sum((_shared(p, domain) for p in pieces[i]), Fraction(0))
        by = [j for j in range(i + 1, len(pieces)) if owned[j] > 0
              and any(_shared(a, b, domain) > 0 for a in pieces[i] for b in pieces[j])]
        refs = ", ".join(f"{j + 1} ({comp.features[j].id})" for j in by)
        if volume == 0:
            coverage, text = "outside", "outside the domain; adds no region"
        elif owned[i] == 0:
            coverage, text = "none", f"covered by {refs}; adds no region"
        elif owned[i] < volume:
            coverage, text = "partial", f"covered in part by {refs}"
        else:
            coverage, text = "full", ""
        entry = {"index": i, "id": f.id, "type": f.type, "volume": float(volume / unit3),
                 "owned": float(Fraction(owned[i]) / unit3), "coverage": coverage, "covered_by": by, "text": text}
        d = f.data
        if f.type == "box":                  # the evaluated size in the component's unit (the tree's note)
            entry["size"] = [float(Fraction(d[b] - d[a]) / comp.pm_per_unit)
                             for a, b in (("xmin", "xmax"), ("ymin", "ymax"), ("zmin", "zmax"))]
        elif f.type == "layers":             # each layer's evaluated z range, bottom first (the Layers row)
            entry["layers"] = [[float(Fraction(p[1]) / comp.pm_per_unit), float(Fraction(p[2]) / comp.pm_per_unit)]
                               for p in pieces[i]]
        out.append(entry)
    return out


def _parameters(doc: dict, model, comp_name: str) -> list:
    """Parameters with their SI value and the fields of the component that use them (by name)."""
    raw = (doc.get("geometry") or {}).get("parameters") or {}
    comp = ((doc.get("geometry") or {}).get("components") or {}).get(comp_name) or {}
    fields = []

    def walk(value, path):
        if isinstance(value, dict):
            for k, v in value.items():
                walk(v, f"{path}.{k}" if path else k)
        elif isinstance(value, list):
            for i, v in enumerate(value):
                walk(v, f"{path}[{i}]")
        elif isinstance(value, str):
            fields.append((path, value))
    walk({k: comp.get(k) for k in ("domain", "features") if k in comp}, "")
    for name, entry in raw.items():
        if isinstance(entry, dict):
            walk(entry.get("value"), f"parameters.{name}")
    out = []
    for name, (value, kind) in model.parameters.items():
        token = re.compile(rf"(?<![\w.]){re.escape(name)}(?![\w])")
        entry = raw.get(name) if isinstance(raw.get(name), dict) else {}
        out.append({"name": name, "kind": kind,
                    "value": _stored(Fraction(value) / 10 ** 12 if kind == "length" else value, name),
                    "unit": "m" if kind == "length" else "1", "written": entry.get("value"),
                    "used_by": sorted(p for p, text in fields if p != f"parameters.{name}" and token.search(text))})
    return out


def _stored(value, name: str) -> float:
    """The double of a parameter's exact value, or the reader's refusal of one that fits no double
    (``simcase.geometry_document.as_double``: the same code, path and words, kept equal by a test;
    Studio imports the exported names only)."""
    try:
        return float(value)
    except OverflowError:
        where = f"geometry.parameters.{name}.value"
        largest = f"{sys.float_info.max:.1e}".replace("e+", "e")
        raise GeometryError(f"{where}: the value is beyond the largest double (about {largest})",
                            path=where, code="E-DOMAIN") from None


#: the words of a 3D model's check when meshloom is installed without its compiled kernel (the engine names only a
#: meshloom that is not installed: simcase.need_meshloom)
MESHER_NO_KERNEL = ("Meshing this model needs meshloom's compiled kernel, which this installation of meshloom lacks. "
                    "Build it from a checkout with a Rust toolchain (python -m pip install maturin -e packages/meshloom), "
                    "then restart Studio.")


def mesher_refusal(doc: dict, comp) -> dict | None:
    """The check's ``mesh`` refusal when the mesh step of a component that meshes through meshloom cannot run here,
    so the model says so before Run: meshloom not installed, in the engine's own words (``need_meshloom``, as the run
    and ``simcase validate`` give them), or installed without its compiled kernel (MESHER_NO_KERNEL). None when it
    can mesh. The extrude route meshes without meshloom, so the caller asks only for the other routes."""
    from simcase import need_meshloom
    try:
        meshloom = need_meshloom(comp, doc)
    except GeometryError as exc:
        return _refusal(exc)
    if meshloom.kernel_available():
        return None
    return {"ok": False, "refused": MESHER_NO_KERNEL, "code": "E-CONTRACT", "path": f"geometry.components.{comp.name}",
            "feature_index": None}


def check_view(doc: dict, component: str | None = None) -> dict:
    """The builder's check of one ``3d`` component: features with their coverage, parameters,
    selections, the display answer and ``mesh``; raises ``GeometryError`` on a refusal while forming.

    ``mesh`` is the estimate of meshing this component (``simcase.estimate_mesh3d``, in the words of
    ``/api/model3d/mesh/estimate``) with the mesh job's reuse key, or the refusal that blocks
    meshing (E-MESH-ESTIMATE, a below-tolerance E-CONTRACT, two values rounding to one coordinate):
    the shape is formed either way, so the view is not greyed for it."""
    if shapes_of(doc, component) is not None:          # cylinders and spheres in a builder shape
        return check_view_shapes(doc, component)
    model, comp, cx = complex_of(doc, component)
    display = _display(model, comp, cx)
    # a mesher that is missing is said here, before Run: the box route's estimate counts without meshloom, so nothing
    # else would say it before the mesh step; the extrude route meshes without it
    mesh = mesher_refusal(doc, comp) if thermal3d_mesh_route(doc, cx.component) != "extrude" else None
    try:
        if mesh is None:
            mesh = {"ok": True, "estimate": mesh3d_jobs.estimate(doc, cx.component), "key": mesh3d_jobs.reuse_key(doc)}
    except GeometryError as exc:
        mesh = _refusal(exc)
        if exc.code == "E-MESH-ESTIMATE" and not getattr(exc, "covered_strips", 0):    # strips: no size helps
            mesh.update(_estimate_advice(doc, comp))
    return {"ok": True, "component": cx.component, "unit": str(comp.length_unit),
            "features": _coverage(comp, cx), "regions": display["regions"],
            "parameters": _parameters(doc, model, cx.component),
            "selections": display["selections"], "display": display, "mesh": mesh, "run": _run_part(doc),
            "domain": _domain(comp), "selections_taken": thermal3d_takes_selections(doc, cx.component), "route": thermal3d_mesh_route(doc, cx.component),
            **_boundary_answer(doc, comp, display, cx)}


#: the extrude route's tags (z0, z1 and the footprint's sides) on the display complex's domain tags
EXTRUDE_SIDES = {"left": "x0", "right": "x1", "bottom": "y0", "top": "y1", "z0": "z0", "z1": "z1"}


def _boundary_answer(doc: dict, comp, display: dict, cx) -> dict:
    """``boundary_keys``: for each ``physics.heat.prescribed_temperature`` key, in document order,
    ``{key, faces}`` with the display faces the key resolves to on the document's own route, or
    ``{key, faces: [], refused}``. meshloom with prisms: ``Complex3D.select`` on the display complex, the
    complex the run builds (test_studio_model3d_boundary_keys.py says why). extrude: the route's tags
    only, through ``EXTRUDE_SIDES``; builder, and meshloom with general cylinders or spheres (``cx`` None:
    no exact prism complex): the display faces whose names include the key (a bare id names its parts),
    as the run resolves a key there by tags and part names; both ``"on": "display"``. Where a route takes
    no selections, each named selection answers ``entries: None`` with the refusal."""
    heat = (doc.get("physics") or {}).get("heat") if isinstance(doc.get("physics"), dict) else None
    keys = list((heat or {}).get("prescribed_temperature") or {}) if isinstance(heat, dict) else []
    faces = display["faces"]
    route = thermal3d_mesh_route(doc, comp.name)          # the run's own route choice
    out = []
    for key in keys:
        if route == "meshloom" and cx is not None:
            try:
                kind, chosen = cx.select(key)
            except GeometryError as exc:
                out.append({"key": key, "faces": [], "refused": str(exc)})
                continue
            if kind != "boundary":
                out.append({"key": key, "faces": [], "refused": f"{key} names regions, not faces"})
                continue
            entry = {"key": key, "faces": sorted(chosen)}
        elif route == "extrude":
            tag = EXTRUDE_SIDES.get(key)
            if tag is None:
                out.append({"key": key, "faces": [], "on": "display", "refused": f"no tag of that name on the extrude "
                            f"route; expected one of {sorted(EXTRUDE_SIDES, key=list(EXTRUDE_SIDES).index)}"})
                continue
            entry = {"key": key, "faces": [f["id"] for f in faces if f["tag"] == tag], "on": "display"}
        else:
            entry = {"key": key, "faces": [f["id"] for f in faces
                                           if any(n == key or n.startswith(key + ".") or n == "domain." + key
                                                  for n in f["names"])], "on": "display"}
        if not entry["faces"]:
            entry["refused"] = f"{key} names no face"
        out.append(entry)
    answer = {"boundary_keys": out}
    if route != "meshloom" or cx is None:
        # the run refuses selections there: the builder and extrude routes, and general cylinders and spheres
        why = (f"the {route} route takes no selections" if route != "meshloom"
               else "a component with cylinders or spheres takes no selections yet")
        named = (doc["geometry"]["components"].get(comp.name) or {}).get("selections") or {}
        answer["selections"] = [{"name": n, "kind": "boundary", "entries": None, "refused": why} for n in sorted(named)]
    return answer


def _domain(comp) -> dict:
    """The domain in the component's length unit, its parameters and expressions evaluated (numbers):
    what Studio's Domain row, size guards and Add feature's defaults read when a bound is written as
    a parameter or an expression."""
    return {k: float(Fraction(comp.domain[k]) / comp.pm_per_unit)
            for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")}


MINUTE_SECONDS = 45.0
"""X4: the estimated time of the advice's "under a minute" size (the engine's estimate, not a measurement)."""


NO_SIZE_ADVICE_UNDER_A_GRADING = (
    "No element-size advice for a document with a distance grading: its count depends on the grading's near, "
    "far and refinement_distance as well. Make near larger or refinement_distance shorter, or raise "
    "mesh.element_count_limit.")


def _graded(doc: dict) -> bool:
    """Whether ``mesh.controls`` holds a distance grading (an entry with near, far or refinement_distance)."""
    controls = (doc.get("mesh") or {}).get("controls")
    return isinstance(controls, list) and any(
        isinstance(entry, dict) and {"near", "far", "refinement_distance"} & set(entry) for entry in controls)


def _estimate_advice(doc: dict, comp) -> dict:
    """What a plain E-MESH-ESTIMATE message needs (Studio's words; the engine's stay in ``refused``):
    ``tetrahedra`` (this document's estimate), ``limit``, ``suggested_size``: the smallest mesh element
    size on a grid of three significant digits in the component's unit that the same estimate accepts,
    and (V3, X4) ``suggested_minute``: the smallest such size whose estimated time is at most
    ``MINUTE_SECONDS`` (45 s, so it reads "under a minute") and within the limit, each with its estimate (``suggested_tetrahedra``/``suggested_seconds``,
    ``minute_tetrahedra``/``minute_seconds``). ``simcase.estimate_mesh3d`` is called, not changed; its
    seconds are the engine's time estimate (2 s plus 0.26 ms per estimated tetrahedron), not a measured time. The sizes are None
    when no single size is accepted (feature sizes, say); Studio's guard keeps a size at most the domain
    diagonal / 4. A document with a distance grading gets no estimate here and no size: ``tetrahedra``
    is None and ``advice`` says why (``NO_SIZE_ADVICE_UNDER_A_GRADING``)."""
    import copy
    from simcase import estimate_mesh3d
    unit = str(comp.length_unit)
    limit = int((doc.get("mesh") or {}).get("element_count_limit", 600000))
    if _graded(doc):
        # The advice searches mesh.element_size with the limit lifted to 10**12, and the engine bounds
        # the estimate's work by the document's limit: lifted, one estimate of a graded document can
        # take minutes and gigabytes, and the search repeats it. A grading's count is not governed by
        # the element size either. So: no estimate here, no size, and the answer says why; the
        # engine's own refusal (with "at least N" when it stopped counting early) stays in ``refused``.
        return {"tetrahedra": None, "limit": limit, "suggested_size": None, "suggested_tetrahedra": None,
                "suggested_seconds": None, "suggested_minute": None, "minute_tetrahedra": None,
                "minute_seconds": None, "advice": NO_SIZE_ADVICE_UNDER_A_GRADING}

    def est(size):
        trial = copy.deepcopy(doc)
        trial.setdefault("mesh", {})["element_count_limit"] = 10 ** 12
        if size is not None:
            trial["mesh"]["element_size"] = f"{size:.12g} {unit}"
        try:
            return estimate_mesh3d(trial)
        except GeometryError:
            return None

    whole = est(None)
    out = {"tetrahedra": whole.tetrahedra if whole else None, "limit": limit, "suggested_size": None,
           "suggested_tetrahedra": None, "suggested_seconds": None, "suggested_minute": None,
           "minute_tetrahedra": None, "minute_seconds": None}
    d = comp.domain
    diag = math.sqrt(sum((float(Fraction(d[b] - d[a]) / comp.pm_per_unit)) ** 2
                         for a, b in (("xmin", "xmax"), ("ymin", "ymax"), ("zmin", "zmax"))))
    if whole is None or not diag:
        return out
    grid = lambda h: float(f"{h:.3g}")                                    # noqa: E731

    def up(h):                       # the next grid value above h
        e = math.floor(math.log10(h)) - 2
        return grid(round(h / 10 ** e + 1) * 10 ** e)

    def down(h):
        e = math.floor(math.log10(h)) - 2
        m = round(h / 10 ** e)
        return grid((m - 1) * 10 ** e) if m > 100 else grid(999 * 10 ** (e - 1))

    probe = est(diag / 100)
    if not probe or not probe.tetrahedra:
        return out

    def smallest(accept, guess):
        """The smallest grid size whose estimate ``accept`` takes, walking up from ``guess`` to the first
        accepted value and then down while the value below is still accepted; (size, estimate) or None."""
        h = grid(guess)
        for _ in range(60):
            e = est(h)
            if e is None or h > diag / 4:
                return None
            if accept(e):
                break
            h = up(h)
        else:
            return None
        for _ in range(60):
            below = est(down(h))
            if below is None or not accept(below):
                break
            h, e = down(h), below
        return h, e

    found = smallest(lambda e: e.tetrahedra <= limit, diag / 100 * (probe.tetrahedra / limit) ** (1 / 3))
    if found is None:
        return out
    out["suggested_size"], out["suggested_tetrahedra"], out["suggested_seconds"] = found[0], found[1].tetrahedra, found[1].seconds
    # The minute search starts from the count the minute admits. The estimate's seconds are affine in
    # its tetrahedra (a fixed part plus a time per tetrahedron), so the line through the probe and
    # the limit size gives that count; seconds proportional to tetrahedra would start too high for a
    # small probe, and on a long domain the walk down could stop short of the smallest size.
    at_limit = found[1]
    slope = ((at_limit.seconds - probe.seconds) / (at_limit.tetrahedra - probe.tetrahedra)
             if at_limit.tetrahedra != probe.tetrahedra else 0.0)
    if slope > 0:
        count = probe.tetrahedra + (MINUTE_SECONDS - probe.seconds) / slope
        guess = diag / 100 * (probe.tetrahedra / count) ** (1 / 3) if count > 0 else diag / 4
    else:
        guess = diag / 100 * (probe.seconds / MINUTE_SECONDS) ** (1 / 3)
    minute = smallest(lambda e: e.tetrahedra <= limit and e.seconds <= MINUTE_SECONDS, max(found[0], guess))
    if minute is not None:
        out["suggested_minute"], out["minute_tetrahedra"], out["minute_seconds"] = minute[0], minute[1].tetrahedra, minute[1].seconds
    return out


def _run_part(doc: dict) -> dict:
    """Whether Run would take the document: the run route's own reading (``heat3d_runs.read_document``),
    ``{"ok": true}`` or the reader's refusal in its own words and code. It starts nothing."""
    try:
        heat3d_runs.read_document(doc)
        estimate = _on_kept_mesh(doc)
        return run_warnings.add({"ok": True} if estimate is None else {"ok": True, "solve_estimate": estimate},
                                _reading_warnings(doc))
    except heat3d_runs.Refused as exc:
        out = {"ok": False, "refused": exc.message, "code": exc.extra.get("code")}
        if exc.extra.get("path") is not None:       # J1: a Joule reader refusal names its path (the tree's mark)
            out["path"] = exc.extra["path"]
        return out


def _reading_warnings(doc: dict) -> list:
    """The reader's warnings of a kind whose settings page shows them before a run (``answers.reading_warnings``)."""
    from . import run_kinds
    row = run_kinds.for_document(doc)
    found = getattr(row.answers, "reading_warnings", None) if row is not None else None
    return found(doc) if found is not None else []


def _on_kept_mesh(doc: dict) -> dict | None:
    """S1 (B1): a kind's check that needs the mesh (``answers.check_on_mesh``, the supports of a thermal
    stress document) runs when the component's mesh is kept under the document's reuse key; no process
    starts and the kept meshes keep their order. Without a kept mesh Run answers it after the mesh step. X1: a
    check that returns the kind's cost on the kept mesh (explicit dynamics) gives it to the check's answer."""
    from simcase import mesh3d_from_arrays
    from . import run_kinds
    row = run_kinds.for_document(doc)
    check = getattr(row.answers, "check_on_mesh", None) if row is not None else None
    components = list(((doc.get("geometry") or {}).get("components") or {}))
    if check is None or len(components) != 1:
        return None
    with jobs.lock:
        kept = jobs.kept.get((components[0], mesh3d_jobs.reuse_key(doc)))
    if kept is None:
        return None
    return check(doc, mesh3d_from_arrays(kept.mesh_arrays, doc, components[0]), heat3d_runs.Refused)


def _refusal(exc: GeometryError) -> dict:
    """A refusal with the engine's words, its code and path, and the feature it names (or None);
    ``covered_strips`` (their number) when it is the covered face strips' ``E-MESH-ESTIMATE``, which no
    element size changes."""
    path = getattr(exc, "path", None)
    found = _FEATURE.search(path or "") or _FEATURE.search(str(exc))
    out = {"ok": False, "refused": str(exc), "code": getattr(exc, "code", None), "path": path,
           "feature_index": int(found.group(1)) if found else None}
    if getattr(exc, "covered_strips", 0):
        out["covered_strips"] = exc.covered_strips
    return out


def new_selection(doc: dict, component: str | None, face: int, name: str) -> dict:
    """A copy of ``doc`` with ``selections[name] = {"boundary": <the first of the face's names that
    selects it alone>}`` ("Use for -> New selection"); ``GeometryError`` when no name does, or the
    name is taken."""
    import copy
    model, comp, cx = complex_of(doc, component)
    if not isinstance(face, int) or isinstance(face, bool) or not 0 <= face < len(cx.faces):
        raise GeometryError(f"component {cx.component!r} has no face {face!r}")
    names = _alone(cx)[face]
    if not names:
        raise GeometryError(f"no single name selects face {face} alone: its names "
                            f"{', '.join(sorted(cx.faces[face].provenance))} each select more faces")
    raw = doc["geometry"]["components"][cx.component]
    if name in (raw.get("selections") or {}):
        raise GeometryError(f"selection {name!r} already exists")
    if any(f.id == name for f in comp.features):
        raise GeometryError(f"{name!r} is a feature id; choose another selection name")
    out = copy.deepcopy(doc)
    out["geometry"]["components"][cx.component].setdefault("selections", {})[name] = {"boundary": names[0]}
    complex_of(out, cx.component)               # the new document must still form
    return out


def _summary(cx, comp, regions, faces) -> str:
    unit = str(comp.length_unit)
    lines = [f"component {cx.component} (3d, {unit}): {len(regions)} regions, {len(cx.cells)} cells, "
             f"{len(faces)} faces, z levels " + ", ".join(f"{float(Fraction(z) / comp.pm_per_unit):g}" for z in cx.levels)]
    for r in regions:
        lines.append(f"  region {r['name']}: {'void' if r['void'] else r['material']}, volume {r['volume']:g} {unit}^3")
    for f in faces:
        where = "sloped side" if f["axis"] is None else f"{f['axis']} = {f['at']:g}"
        lines.append(f"  face {f['id']}: {where}, area {f['area']:g} {unit}^2, "
                     + " ".join(f["names"]) + (f" [tag {f['tag']}]" if f["tag"] else ""))
    return "\n".join(lines)


def section_view(doc: dict, component: str | None, axis: str, at) -> dict:
    """The outline where the plane ``axis = at`` (document units) cuts the faces; ``GeometryError``
    when the plane is outside the domain or the document is refused."""
    shaped = shapes_of(doc, component)
    if shaped is not None:
        return _section_shapes(*shaped, axis, at)
    model, comp, cx = complex_of(doc, component)
    a = AXES.index(axis)
    at_pm = round(Fraction(str(at)) * comp.pm_per_unit)
    lo, hi = cx.domain[axis + "min"], cx.domain[axis + "max"]
    unit = str(comp.length_unit)
    if not lo <= at_pm <= hi:
        raise GeometryError(f"section {axis} = {at} {unit} is outside the domain of {cx.component!r} "
                            f"({float(Fraction(lo) / comp.pm_per_unit):g} to {float(Fraction(hi) / comp.pm_per_unit):g} {unit})")
    origin2, to_m = _frame(cx)
    # A z section cuts the whole footprint of each nonvoid cell in the closed slab.
    regions = {c.region for c in cx.cells
               if a == 2 and not c.void and cx.levels[c.slab] <= at_pm <= cx.levels[c.slab + 1]}
    segments, owner = [], []
    for face in cx.faces:
        if face.axis == a:
            continue
        if face.axis not in (0, 1, 2):              # a sloped extrude side
            cut = _sloped_cut(face, a, at_pm)
            if cut is not None:
                segments.append([to_m(cut[0]), to_m(cut[1])])
                owner.append(face.index)
            continue
        ua, va = _uv(face)
        along = va if ua == a else ua
        spans = []
        if _rectilinear(face):
            for u0, u1, v0, v1 in _rectangles(face):
                (c0, c1), (s0, s1) = ((u0, u1), (v0, v1)) if ua == a else ((v0, v1), (u0, u1))
                if c0 <= at_pm <= c1:
                    spans.append((s0, s1))
        else:
            k = 0 if ua == a else 1                  # the piece coordinate the plane fixes
            for piece in _trapezoids(face):
                span = _line_span(piece, k, at_pm)
                if span is not None and span[0] < span[1]:      # a piece touching the line at a vertex shares no length
                    spans.append(span)
        # For x and y, every column of a region ends at a horizontal face. Its
        # footprint meets the section in positive length exactly when a span survives.
        if face.axis == 2 and spans:
            regions.update(cx.cells[i].region for i in face.minus | face.plus if not cx.cells[i].void)
        for s0, s1 in _union(spans):
            p, q = [0, 0, 0], [0, 0, 0]
            p[face.axis] = q[face.axis] = face.coord
            p[a] = q[a] = at_pm
            p[along], q[along] = s0, s1
            segments.append([to_m(p), to_m(q)])
            owner.append(face.index)
    return {"ok": True, "component": cx.component, "unit": unit, "axis": axis, "at": at,
            "faces": sorted(set(owner)), "regions": sorted(regions),
            "segments": _b64(np.array(segments, dtype=np.float32).reshape(-1, 2, 3), "f4"),
            "segment_faces": _b64(np.array(owner, dtype=np.uint32), "u4")}


def _line_span(piece, k, at) -> tuple | None:
    """Where the line coordinate[k] == at meets a convex (u, v) polygon: its exact span along the other
    coordinate, or None."""
    hits = []
    for p, q in zip(piece, piece[1:] + piece[:1]):
        if p[k] == q[k] == at:
            hits += [p[1 - k], q[1 - k]]
        elif min(p[k], q[k]) <= at <= max(p[k], q[k]) and p[k] != q[k]:
            hits.append(p[1 - k] + (q[1 - k] - p[1 - k]) * Fraction(at - p[k]) / (q[k] - p[k]))
    return (min(hits), max(hits)) if hits else None


def _sloped_cut(face, a, at):
    """Where the plane coordinate[a] == at cuts a sloped vertical quad: the two pm end points, or None."""
    pts = face.loops[0]
    z0, z1 = min(p[2] for p in pts), max(p[2] for p in pts)
    e0, e1 = sorted({(p[0], p[1]) for p in pts})        # the side's two x-y end points
    if a == 2:
        return ((e0[0], e0[1], at), (e1[0], e1[1], at)) if z0 <= at <= z1 else None
    if not min(e0[a], e1[a]) <= at <= max(e0[a], e1[a]):
        return None
    t = Fraction(at - e0[a]) / (e1[a] - e0[a])
    x, y = e0[0] + t * (e1[0] - e0[0]), e0[1] + t * (e1[1] - e0[1])
    return ((x, y, z0), (x, y, z1))


def _union(spans):
    out = []
    for s0, s1 in sorted(spans):
        if out and s0 <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], s1))
        else:
            out.append((s0, s1))
    return out


def _cell_spans(cx, cell, a, at_pm) -> bool:
    """Closed-extent reference for the curved-display tests, whose base cells are axis-aligned."""
    if cell.void:
        return False
    coords = [p[a] for f in cx.faces if cell.index in f.minus | f.plus for loop in f.loops for p in loop]
    return bool(coords) and min(coords) <= at_pm <= max(coords)


# ----------------------------------------------------------------------------- builder shapes
# A component whose cylinders or spheres are in a meshloom builder shape has no exact complex; its
# answers come from ``simcase.display_shapes3d`` (faces with the mesh's provenance names, drawn by the
# display rule, separate from the mesh) in the same fields, with ``shape`` on each face (``axis`` and
# ``at`` null on a curved one) and ``display_note``.

def _display_shapes(model, comp, shapes) -> dict:
    unit_m = float(comp.pm_per_unit) / PM                  # metres per document unit
    origin = np.array([(shapes.domain[k + "min"] + shapes.domain[k + "max"]) / 2 for k in AXES], dtype=np.float64)

    def to_m(points):
        return (np.asarray(points, dtype=np.float64) - origin) / PM

    faces_of: dict = {}
    for f in shapes.faces:
        for n in f.names:
            faces_of.setdefault(n, []).append(f.index)
    positions, indices, owner, edges, edge_faces, faces = [], [], [], [], [], []
    base = first = 0
    for f in shapes.faces:
        positions.append(to_m(f.vertices))
        indices.append(f.triangles + base)
        owner.append(np.full(len(f.triangles), f.index, dtype=np.uint32))
        edges.append(to_m(f.edges.reshape(-1, 3)))
        edge_faces.append(np.full(len(f.edges), f.index, dtype=np.uint32))
        faces.append({"id": f.index, "shape": f.shape, "axis": None if f.axis is None else AXES[f.axis],
                      "at": None if f.coord is None else float(Fraction(f.coord) / comp.pm_per_unit),
                      "names": list(f.names), "alone": [n for n in f.names if faces_of[n] == [f.index]],
                      "minus": list(f.minus), "plus": list(f.plus), "exterior": f.exterior, "tag": f.tag,
                      "area": f.area / unit_m ** 2, "segments": f.segments,
                      "first_triangle": first, "triangle_count": int(len(f.triangles))})
        base += len(f.vertices)
        first += len(f.triangles)
    regions = [{"name": r.name, "material": _material(r.material), "void": r.void, "volume": r.volume / unit_m ** 3,
                "faces": list(r.faces)} for r in shapes.regions]
    tags: dict = {}
    for f in shapes.faces:
        if f.tag:
            tags.setdefault(f.tag, []).append(f.index)
    positions, indices, owner = np.concatenate(positions), np.concatenate(indices), np.concatenate(owner)
    edges, edge_faces = np.concatenate(edges), np.concatenate(edge_faces)
    return {
        "ok": True, "component": shapes.component, "unit": str(comp.length_unit),
        "components": [{"name": n, "dimension": c.dimension} for n, c in model.components.items()],
        "metres_per_unit": unit_m, "origin_m": [float(Fraction(shapes.domain[k + "min"] + shapes.domain[k + "max"],
                                                                2 * PM)) for k in AXES],
        "domain": {k: float(Fraction(v) / comp.pm_per_unit) for k, v in sorted(shapes.domain.items())},
        "half_extent_m": [float(Fraction(shapes.domain[k + "max"] - shapes.domain[k + "min"], 2 * PM)) for k in AXES],
        "regions": regions, "faces": faces, "selections": [],
        "tags": [{"tag": t, "faces": ids} for t, ids in sorted(tags.items())],
        "counts": {"faces": len(faces), "triangles": int(len(owner)), "vertices": int(len(positions)),
                   "edges": int(len(edge_faces))},
        "positions": _b64(positions.astype(np.float32), "f4"),
        "indices": _b64(indices.astype(np.uint32), "u4"),
        "triangle_faces": _b64(owner, "u4"),
        "edges": _b64(edges.astype(np.float32), "f4"),
        "edge_faces": _b64(edge_faces, "u4"),
        "summary": _summary_shapes(shapes, comp, regions, faces),
        "display_note": shapes.note if getattr(shapes, "coarsened", None) is None
        else f"{shapes.note} {COARSENED_NOTE.format(n=shapes.coarsened)}",
    } | ({} if getattr(shapes, "coarsened", None) is None else {"coarsened": shapes.coarsened})


def _summary_shapes(shapes, comp, regions, faces) -> str:
    unit = str(comp.length_unit)
    lines = [f"component {shapes.component} (3d, {unit}): {len(regions)} regions, {len(faces)} faces, "
             f"meshloom builder.{shapes.shape}; {shapes.note.lower()}"]
    for r in regions:
        lines.append(f"  region {r['name']}: {'void' if r['void'] else r['material']}, volume {r['volume']:g} {unit}^3")
    for f in faces:
        where = f"{f['axis']} = {f['at']:g}" if f["shape"] == "plane" else f["shape"]
        lines.append(f"  face {f['id']}: {where}, area {f['area']:g} {unit}^2, " + " ".join(f["names"])
                     + (f" [tag {f['tag']}]" if f["tag"] else ""))
    return "\n".join(lines)


def _section_shapes(model, comp, shapes, axis: str, at) -> dict:
    at_pm = round(Fraction(str(at)) * comp.pm_per_unit)
    lo, hi = shapes.domain[axis + "min"], shapes.domain[axis + "max"]
    unit = str(comp.length_unit)
    if not lo <= at_pm <= hi:
        raise GeometryError(f"section {axis} = {at} {unit} is outside the domain of {shapes.component!r} "
                            f"({float(Fraction(lo) / comp.pm_per_unit):g} to {float(Fraction(hi) / comp.pm_per_unit):g} {unit})")
    cut = shapes.section(axis, at_pm)
    origin = np.array([(shapes.domain[k + "min"] + shapes.domain[k + "max"]) / 2 for k in AXES], dtype=np.float64)
    segments = (cut["segments"] - origin) / PM
    return {"ok": True, "component": shapes.component, "unit": unit, "axis": axis, "at": at,
            "faces": sorted(set(cut["faces"].tolist())), "regions": sorted(cut["regions"]),
            "segments": _b64(segments.astype(np.float32).reshape(-1, 2, 3), "f4"),
            "segment_faces": _b64(cut["faces"].astype(np.uint32), "u4")}


def _coverage_shapes(comp, shapes) -> list:
    """Per feature, from the exact volumes: a via or a lone sphere keeps its whole body (full); in
    concentric spheres each one but the innermost keeps its shell (partial, covered by the later ones).
    A general component (shape ``"general"``: boxes and layers with cylinders and spheres) takes
    ``_coverage``'s rule and fields per feature: its exact body in the domain against the exact volume
    its own atoms keep (``Display3D.feature_volumes``), compared exactly as a + b pi pm^3."""
    if shapes.shape == "general":
        dom = comp.domain
        domain = (_rect(dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"]), dom["zmin"], dom["zmax"])
        bodies, boxes = [], []
        for f in comp.features:
            d = f.data
            if f.type == "cylinder":
                z0, z1 = max(d["zmin"], domain[1]), min(d["zmax"], domain[2])
                bbox = (_rect(d["cx"] - d["r"], d["cx"] + d["r"], d["cy"] - d["r"], d["cy"] + d["r"]), z0, z1)
                inside = _shared(bbox, domain) > 0
                bodies.append((Fraction(0), Fraction(d["r"] ** 2 * (z1 - z0)) if inside else Fraction(0)))
                boxes.append([bbox])
            elif f.type == "sphere":
                bodies.append((Fraction(0), Fraction(4, 3) * d["r"] ** 3))
                boxes.append([(_rect(d["cx"] - d["r"], d["cx"] + d["r"], d["cy"] - d["r"], d["cy"] + d["r"]),
                               d["cz"] - d["r"], d["cz"] + d["r"])])
            else:
                boxes.append(_pieces(comp, f))
                bodies.append((sum((_shared(b, domain) for b in boxes[-1]), Fraction(0)), Fraction(0)))
        owned = [tuple(shapes.feature_volumes.get(i, (Fraction(0), Fraction(0)))) for i in range(len(bodies))]
        zero = (Fraction(0), Fraction(0))
        unit3 = comp.pm_per_unit ** 3

        def value(v):
            return float(v[0] / unit3) + float(v[1] / unit3) * math.pi
        out = []
        for i, f in enumerate(comp.features):
            by = [j for j in range(i + 1, len(bodies)) if owned[j] != zero
                  and any(_shared(a, b) > 0 for a in boxes[i] for b in boxes[j])]
            refs = ", ".join(f"{j + 1} ({comp.features[j].id})" for j in by)
            if bodies[i] == zero:
                coverage, text = "outside", "outside the domain; adds no region"
            elif owned[i] == zero:
                coverage, text = "none", f"covered by {refs}; adds no region"
            elif owned[i] != bodies[i]:
                coverage, text = "partial", f"covered in part by {refs}"
            else:
                coverage, text = "full", ""
            entry = {"index": i, "id": f.id, "type": f.type, "volume": value(bodies[i]), "owned": value(owned[i]),
                     "coverage": coverage, "covered_by": by, "text": text}
            if f.type == "box":
                d = f.data
                entry["size"] = [float(Fraction(d[f"{a}max"] - d[f"{a}min"]) / comp.pm_per_unit) for a in "xyz"]
            elif f.type == "layers":
                entry["layers"] = [[float(Fraction(b[1]) / comp.pm_per_unit), float(Fraction(b[2]) / comp.pm_per_unit)]
                                   for b in boxes[i]]
            out.append(entry)
        return out
    unit3 = (float(comp.pm_per_unit) / PM) ** 3
    volume = {r.name: r.volume for r in shapes.regions}
    out = []
    for i, f in enumerate(comp.features):
        d = f.data
        if f.type == "cylinder":
            whole = math.pi * (d["r"] / PM) ** 2 * ((d["zmax"] - d["zmin"]) / PM)
        else:
            whole = 4 * math.pi / 3 * (d["r"] / PM) ** 3
        by = list(range(i + 1, len(comp.features))) if shapes.shape == "nested_spheres" else []
        refs = ", ".join(f"{j + 1} ({comp.features[j].id})" for j in by)
        coverage, text = ("partial", f"covered in part by {refs}") if by else ("full", "")
        out.append({"index": i, "id": f.id, "type": f.type, "volume": whole / unit3,
                    "owned": (volume[f.region] if by else whole) / unit3, "coverage": coverage, "covered_by": by,
                    "text": text})
    return out


def check_view_shapes(doc: dict, component: str | None = None) -> dict:
    """``check_view`` of a component whose cylinders or spheres are in a meshloom builder shape: features
    with their coverage from the exact volumes, regions with exact volumes, parameters, the display
    answer (``display_shapes3d``), ``mesh``: slice 3's estimate (``simcase.estimate_mesh3d``, route
    ``builder``) with the reuse key, or the refusal that blocks meshing, and ``run`` as ``check_view``
    answers it."""
    model, comp, shapes = shapes_of(doc, component)
    display = _display_shapes(model, comp, shapes)
    # the view stays; only the mesh is refused when meshloom or its kernel is missing (mesher_refusal)
    mesh = mesher_refusal(doc, comp)
    try:
        if mesh is None:
            mesh = {"ok": True, "estimate": mesh3d_jobs.estimate(doc, shapes.component), "key": mesh3d_jobs.reuse_key(doc)}
    except GeometryError as exc:
        mesh = _refusal(exc)
        if exc.code == "E-MESH-ESTIMATE" and not getattr(exc, "covered_strips", 0):    # strips: no size helps
            mesh.update(_estimate_advice(doc, comp))
    return {"ok": True, "component": shapes.component, "unit": str(comp.length_unit),
            "features": _coverage_shapes(comp, shapes), "regions": display["regions"],
            "parameters": _parameters(doc, model, shapes.component),
            "selections": [], "display": display, "mesh": mesh, "run": _run_part(doc),
            "domain": _domain(comp), "selections_taken": thermal3d_takes_selections(doc, shapes.component), "route": thermal3d_mesh_route(doc, shapes.component),
            **_boundary_answer(doc, comp, display, None)}


# ----------------------------------------------------------------------------- the routes

def _reply(fn, *args) -> dict:
    try:
        return fn(*args)
    except GeometryError as exc:
        return {"ok": False, "refused": str(exc)}


def _reply_coded(fn, *args) -> dict:
    try:
        return fn(*args)
    except GeometryError as exc:
        return _refusal(exc)


async def _read(request: Request, optional=("component",)):
    tree, found = read_envelope(await request.body(), optional=optional)
    component = tree.get("component")
    if component is not None and not isinstance(component, str):
        raise RequestRefused("component: a component name is a string")
    return tree, found


def _found(found) -> dict:
    return {"ok": False, "refused": "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found),
            "diagnostics": diagnostics(found)}


@router.get("/api/model3d/display")
async def model3d_display_card():
    """The display answer of the shipped card document ("Via in a layer stack")."""
    import json
    doc = json.loads((STATIC / "model3d-via-stack.json").read_text(encoding="utf-8"))
    return exact_json(await run_in_threadpool(_reply, display_view, doc, None))


@router.post("/api/model3d/display")
async def model3d_display(request: Request):
    try:
        tree, found = await _read(request)
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return exact_json(await run_in_threadpool(_reply, display_view, tree["doc"], tree.get("component")))


@router.post("/api/model3d/section")
async def model3d_section(request: Request):
    try:
        tree, found = await _read(request, optional=("component", "axis", "at"))
        axis, at = tree.get("axis"), tree.get("at")
        if axis not in ("x", "y", "z"):
            raise RequestRefused("axis: the section plane is x, y or z = const")
        words = "at: the plane's position is a number in the component's length unit"
        if isinstance(at, bool) or not isinstance(at, (int, float)) and type(at).__name__ != "Decimal":
            raise RequestRefused(words)
        try:                                  # the cut's, probe's and cut export's bounded number reader
            heat3d_runs.bounded_number(str(at), "at", words)
        except mesh3d_jobs.Refused as exc:
            raise RequestRefused(exc.message) from exc
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return exact_json(await run_in_threadpool(_reply, section_view, tree["doc"], tree.get("component"), axis, at))


@router.get("/api/model3d/cad/materials")
def model3d_cad_materials(temperature_k: float = 300.0):
    """The physmat values a CAD material can take, each with its unit, source and temperature
    (cad_library.library); a temperature law is evaluated at ``temperature_k``."""
    from . import cad_library
    try:
        return cad_library.library(temperature_k)
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


@router.get("/api/model3d/cad/worker")
def model3d_cad_worker():
    """The CAD worker Studio would run, without running it: found or not and where, the installed worker wheel's
    and simcase's versions, and the protocols and kernel revision a reply must carry (cad_replay.worker_info)."""
    from . import cad_replay
    return exact_json(cad_replay.worker_info())


@router.post("/api/model3d/cad/replay")
async def model3d_cad_replay(request: Request):
    """A model replay, ``{doc}``; ``defeature_survey`` (a body ID) adds the body's holes, fillets and chamfers
    without removing any (cad_document_v16.md section 5.2); ``face_geometry`` true adds each analytic face-table
    row's ``geometry`` (section 10)."""
    from . import cad_replay
    return await _cad_request(request, cad_replay.replay, optional=("defeature_survey", "face_geometry"))


@router.post("/api/model3d/cad/mesh")
async def model3d_cad_mesh(request: Request):
    from . import cad_mesh
    return await _cad_request(request, partial(cad_mesh.generate, jobs=jobs), optional=("h_mm", "curve_tolerance_mm"))


@router.post("/api/model3d/cad/count")
async def model3d_cad_count(request: Request):
    """The count before meshing at ``{doc, h_mm, curve_tolerance_mm}``, nothing meshed (cad_document_v16.md section
    21.2): the elements' estimate, whether it is whole, the limit and the margin a mesh has had over it."""
    from . import cad_mesh
    return await _cad_request(request, cad_mesh.count, optional=("h_mm", "curve_tolerance_mm"))


@router.post("/api/model3d/cad/heat")
async def model3d_cad_heat(request: Request):
    from . import cad_heat
    return await _cad_request(request, partial(_steady_heat, jobs=jobs),
                              optional=("h_mm", "conductivity", "heat_source_density", "curve_tolerance_mm", "unconfirmed_contacts",
                                        "element_order"))


def _steady_heat(doc, *, jobs, unconfirmed_contacts=None, **settings):
    """The synchronous steady run; a run started with unconfirmed contact pairs keeps them in its record
    (cad_stage7c.md section 1.6)."""
    from . import cad_heat, cad_runs
    if unconfirmed_contacts is not None and not cad_runs.unconfirmed_pairs(unconfirmed_contacts):
        return cad_runs._refused("CAD_SCHEMA", "unconfirmed_contacts lists {contact, status, state} pairs.")
    return cad_runs.noted(cad_heat.run(doc, jobs=jobs, **settings), unconfirmed_contacts)


@router.post("/api/model3d/cad/runs")
async def model3d_cad_runs(request: Request):
    """A CAD study run as a job (cad_document_v10.md section 10): ``{doc, study, h_mm,
    curve_tolerance_mm}``, ``study`` optional (without it the version 6 steady heat run); ``reuse`` false
    asks for a full recompute (cad_stage7d2.md section 6)."""
    return await _cad_request(request, cad_run_jobs().start,
                              optional=("study", "h_mm", "curve_tolerance_mm", "unconfirmed_contacts", "reuse", "element_order"))


@router.post("/api/model3d/cad/estimate")
async def model3d_cad_estimate(request: Request):
    """The calibrated estimate before meshing (cad_document_v12.md section 8): ``{doc, study, h_mm,
    curve_tolerance_mm}`` as for a run, answered with the estimate or the run's refusal before meshing."""
    from . import cad_study
    return await _cad_request(request, cad_study.estimate, optional=("study", "h_mm", "curve_tolerance_mm", "element_order"))


@router.post("/api/model3d/cad/estimate-sizes")
async def model3d_cad_estimate_sizes(request: Request):
    """The estimate at two to four sizes in one request (``cad_study.estimate_sizes``): ``{doc, h_list, study,
    curve_tolerance_mm}``, ``study`` and ``curve_tolerance_mm`` optional, answered with one estimate or refusal
    per size; the worker replays the document once for all of them."""
    from . import cad_study
    return await _cad_request(request, cad_study.estimate_sizes, optional=("study", "h_list", "curve_tolerance_mm"))


#: cad_document_v12.md section 10: an export request carries a whole record (its maps in base64), so its
#: body may be larger than a document's (cad_replay.REQUEST_BYTES); HTTP 413 above this, as for a document
EXPORT_REQUEST_BYTES = 256 * 1024 * 1024


async def _export_bytes(request):
    """The export request's bytes, or the HTTP 413 reply (Content-Length first, then while reading)."""
    too_large = exact_json({"detail": f"A CAD export request body is at most {EXPORT_REQUEST_BYTES} bytes."}, 413)
    declared = request.headers.get("content-length")
    if declared is not None and declared.strip().isascii() and declared.strip().isdigit() \
            and int(declared) > EXPORT_REQUEST_BYTES:
        return too_large
    raw = bytearray()
    async for chunk in request.stream():
        if len(raw) + len(chunk) > EXPORT_REQUEST_BYTES:
            return too_large
        raw.extend(chunk)
    return bytes(raw)


def _export_tree(raw, required, optional=()):
    """``(tree, None)`` of an export body ``{required..., optional...}``, or ``(None, reply)``."""
    def constant(name):
        raise ValueError(f"{name} is not JSON")
    try:
        tree = json.loads(raw.decode("utf-8"), parse_constant=constant)
    except (UnicodeDecodeError, ValueError):
        return None, RequestRefused("the request body is not UTF-8 JSON").reply()
    keys = set(tree) if isinstance(tree, dict) else None
    if keys is None or not set(required) <= keys or keys - set(required) - set(optional):
        words = ", ".join([*required, *(f"{k} (optional)" for k in optional)])
        return None, RequestRefused(f"the request body is a JSON object with the keys {words}").reply()
    return tree, None


async def _export_body(request, required, optional=()):
    raw = await _export_bytes(request)
    if not isinstance(raw, bytes):
        return None, raw
    return _export_tree(raw, required, optional)


def _export_reply(answer):
    """A file answer ``(name, media type, bytes)`` with its Content-Disposition, or the refusal as JSON."""
    from fastapi.responses import Response
    if isinstance(answer, dict):
        return exact_json(answer)
    name, media, data = answer
    return Response(data, media_type=media, headers={"Content-Disposition": f'attachment; filename="{name}"'})


@router.post("/api/model3d/cad/export/msh")
async def model3d_cad_export_msh(request: Request):
    """The mesh as Gmsh MSH 4.1 (cad_document_v12.md section 10): ``{record}`` (a record with maps) or
    ``{doc, study, h_mm, curve_tolerance_mm}`` (meshed first, as a run meshes; a document request keeps
    the CAD request limit and reader)."""
    from . import cad_export, cad_replay
    raw = await _export_bytes(request)
    if not isinstance(raw, bytes):
        return raw
    tree, reply = _export_tree(raw, (), ("record", "doc", "study", "h_mm", "curve_tolerance_mm"))
    if reply is not None:
        return reply
    if "record" in tree:
        if set(tree) != {"record"}:
            return RequestRefused("the request body is {record} or {doc, study, h_mm, curve_tolerance_mm}").reply()
        return _export_reply(await run_in_threadpool(cad_export.msh_of_record, tree["record"]))
    if len(raw) > cad_replay.REQUEST_BYTES:
        return exact_json({"detail": f"A CAD request body is at most {cad_replay.REQUEST_BYTES} bytes."}, 413)
    try:
        tree, found = read_envelope(raw, optional=("study", "h_mm", "curve_tolerance_mm"))
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return _export_reply(await run_in_threadpool(partial(cad_export.msh_of_document, jobs=jobs), **tree))


@router.post("/api/model3d/cad/export/vtu")
async def model3d_cad_export_vtu(request: Request):
    """Results as VTU, or a time series as one ZIP (section 10): ``{record, time_index}``."""
    from . import cad_export
    tree, reply = await _export_body(request, ("record",), ("time_index",))
    if reply is not None:
        return reply
    return _export_reply(await run_in_threadpool(cad_export.vtu, tree["record"], tree.get("time_index")))


@router.post("/api/model3d/cad/export/csv")
async def model3d_cad_export_csv(request: Request):
    """A table as CSV (section 10): ``{record, table}`` with ``table`` summary, sweep or time_series."""
    from . import cad_export
    tree, reply = await _export_body(request, ("record", "table"))
    if reply is not None:
        return reply
    return _export_reply(await run_in_threadpool(cad_export.csv, tree["record"], tree["table"]))


@router.post("/api/model3d/cad/export/bundle")
async def model3d_cad_export_bundle(request: Request):
    """The reproduction bundle (section 10): ``{record}``."""
    from . import cad_export
    tree, reply = await _export_body(request, ("record",))
    if reply is not None:
        return reply
    return _export_reply(await run_in_threadpool(cad_export.bundle, tree["record"]))


@router.post("/api/model3d/cad/amounts")
async def model3d_cad_amounts(request: Request):
    """What a saved run's conditions ask for and what its mesh gives them (cad_document_v16.md section 16):
    ``{record}``, answered ``{ok, amounts}``. A finished run's own answer has ``amounts`` already."""
    from . import cad_amounts
    tree, reply = await _export_body(request, ("record",))
    if reply is not None:
        return reply
    return exact_json(await run_in_threadpool(cad_amounts.of_saved, tree["record"]))


@router.get("/api/model3d/cad/runs/{run_id}")
def model3d_cad_run_status(run_id: str):
    return exact_json(cad_run_jobs().status(run_id))


@router.post("/api/model3d/cad/runs/{run_id}/cancel")
def model3d_cad_run_cancel(run_id: str):
    return exact_json(cad_run_jobs().cancel(run_id))


_cad_runs = []


def cad_run_jobs():
    """The server's CAD study runs (cad_runs), on the one compute slot of ``jobs``."""
    if not _cad_runs:
        from . import cad_runs
        _cad_runs.append(cad_runs.CadRuns(jobs))
    return _cad_runs[0]


@router.post("/api/model3d/cad/step-list")
async def model3d_cad_step_list(request: Request):
    """The solids of a STEP file, ``{"name", "text"}`` (cad_document_v7.md sections 4 and 10)."""
    from . import cad_replay
    raw = await _cad_body(request)
    if not isinstance(raw, bytes):
        return raw
    tree, found = reader.parse(raw)
    if tree is None or found:
        return RequestRefused("the request is not readable JSON: " + "; ".join(
            f"{d.path}: {d.message}" if d.path else d.message for d in found), found).reply()
    if not isinstance(tree, dict) or set(tree) != {"name", "text"}:
        return RequestRefused("the request body is a JSON object with the keys name and text").reply()
    name, text = tree["name"], tree["text"]
    if not isinstance(name, str) or not 1 <= len(name) <= 255:
        return RequestRefused("name: the file name is a string of 1 to 255 characters").reply()
    if not isinstance(text, str):
        return RequestRefused("text: the file's text is a string").reply()
    return exact_json(await run_in_threadpool(cad_replay.as_task, request.headers.get("x-cad-task"), cad_replay.step_list,
                                              name, text))


@router.post("/api/model3d/cad/tasks/{task}/cancel")
async def model3d_cad_task_cancel(task: str):
    """Stop the CAD worker of the request the page sent with ``X-CAD-Task: task`` (stage 8, long CAD requests):
    ``{"ok": true, "stopped": bool}``; that request answers CAD_WORKER ``cancelled``."""
    from . import cad_replay
    if not cad_replay.TASK_ID.fullmatch(task):
        return dict(ok=True, stopped=False)
    return cad_replay.cancel(task)


@router.post("/api/model3d/cad/step-export")
async def model3d_cad_step_export(request: Request):
    """One STEP file of the model's bodies, ``{"doc"}`` (cad_document_v7.md sections 9 and 10)."""
    from . import cad_replay
    return await _cad_request(request, lambda doc: cad_replay.step_export(doc))


async def _cad_body(request):
    """The request body as bytes, or the HTTP 413 reply: cad_document_v7.md section 10 refuses a body
    over the limit before it is parsed (a declared Content-Length over it before it is read)."""
    from . import cad_replay
    too_large = exact_json({"detail": f"A CAD request body is at most {cad_replay.REQUEST_BYTES} bytes."}, 413)
    declared = request.headers.get("content-length")
    if declared is not None and declared.strip().isascii() and declared.strip().isdigit() \
            and int(declared) > cad_replay.REQUEST_BYTES:
        return too_large
    raw = bytearray()
    async for chunk in request.stream():
        if len(raw) + len(chunk) > cad_replay.REQUEST_BYTES:
            return too_large
        raw.extend(chunk)
    return bytes(raw)


async def _cad_request(request, operation, optional=()):
    # the document's own 128 KiB without its files' text is checked with the document (cad_replay)
    raw = await _cad_body(request)
    if not isinstance(raw, bytes):
        return raw
    try:
        tree, found = read_envelope(raw, optional=optional)
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    from . import cad_replay
    # stage 8: the page's id of this request, so that its Stop can end the worker (cad_replay.cancel)
    return exact_json(await run_in_threadpool(cad_replay.as_task, request.headers.get("x-cad-task"), operation, **tree))


@router.post("/api/model3d/check")
async def model3d_check(request: Request):
    try:
        tree, found = await _read(request)
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return exact_json(await run_in_threadpool(_reply_coded, check_view, tree["doc"], tree.get("component")))


@router.post("/api/model3d/selection")
async def model3d_selection(request: Request):
    try:
        tree, found = await _read(request, optional=("component", "face", "name"))
        face, name = tree.get("face"), tree.get("name")
        if isinstance(face, bool) or not isinstance(face, int):
            raise RequestRefused("face: the picked face is a face id (an integer)")
        if not isinstance(name, str) or not name:
            raise RequestRefused("name: the new selection's name is a non-empty string")
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))

    def made(doc, component, face, name):
        return {"ok": True, "doc": new_selection(doc, component, face, name)}
    return exact_json(await run_in_threadpool(_reply_coded, made, tree["doc"], tree.get("component"), face, name))


# ----------------------------------------------------------------------------- the mesh job
# /api/model3d/mesh/estimate answers I-MESH-ESTIMATE; /api/model3d/mesh starts a job in a child
# process (mesh3d_jobs); /api/model3d/jobs/{job} answers its status, /cancel ends it and /result
# answers the mesh's surface. A job id is server-made and only a key of the jobs table.

jobs = mesh3d_jobs.Mesh3DJobs()
_JOB_ID = re.compile(r"m3d-[0-9a-f]{12}")
runs = heat3d_runs.bind(jobs)               # the 3D heat run (heat3d_runs): its routes, the same child slot


def _job_refusal(exc: mesh3d_jobs.Refused):
    return JSONResponse({"detail": exc.message, **exc.extra}, status_code=exc.status, headers=NO_STORE)


def _estimate_reply(doc, component) -> dict:
    try:
        return {"ok": True, "estimate": mesh3d_jobs.estimate(doc, component), "key": mesh3d_jobs.reuse_key(doc)}
    except GeometryError as exc:
        return {"ok": False, "refused": str(exc), "code": getattr(exc, "code", None)}


@router.post("/api/model3d/mesh/estimate")
async def model3d_mesh_estimate(request: Request):
    try:
        tree, found = await _read(request)
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return exact_json(await run_in_threadpool(_estimate_reply, tree["doc"], tree.get("component")))


@router.post("/api/model3d/mesh")
async def model3d_mesh(request: Request):
    try:
        tree, found = await _read(request)
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": _found(found)["refused"]}, status_code=400, headers=NO_STORE)
    try:
        reply = await run_in_threadpool(jobs.start, tree["doc"], tree.get("component"))
    except mesh3d_jobs.Refused as exc:
        return _job_refusal(exc)
    return JSONResponse(reply, headers=NO_STORE)


def _job(job_id: str) -> str:
    if not _JOB_ID.fullmatch(job_id):
        raise mesh3d_jobs.Refused(404, "no such 3D mesh job")
    return job_id


@router.get("/api/model3d/jobs/{job_id}")
def model3d_job(job_id: str):
    try:
        return JSONResponse(jobs.status(_job(job_id)), headers=NO_STORE)
    except mesh3d_jobs.Refused as exc:
        return _job_refusal(exc)


@router.post("/api/model3d/jobs/{job_id}/cancel")
def model3d_job_cancel(job_id: str):
    """Cancel meshing: the child process is terminated and nothing is kept."""
    try:
        return JSONResponse(jobs.cancel_job(_job(job_id)), headers=NO_STORE)
    except mesh3d_jobs.Refused as exc:
        return _job_refusal(exc)


@router.get("/api/model3d/jobs/{job_id}/result")
def model3d_job_result(job_id: str):
    try:
        return JSONResponse(jobs.result(_job(job_id)), headers=NO_STORE)
    except mesh3d_jobs.Refused as exc:
        return _job_refusal(exc)


@router.get("/model3d-assets/{filename}")
def model3d_asset(filename: str):
    entry = ASSETS.get(filename)
    if entry is None:
        raise HTTPException(404, "Unknown 3D view asset")
    path, mime = entry
    return FileResponse(path, media_type=mime, headers=NO_STORE)
