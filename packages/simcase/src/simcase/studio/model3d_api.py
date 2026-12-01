# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The experimental Studio 3D view's server side: display triangles and section outlines.

``/api/model3d/display`` answers a display tessellation of a ``3d`` component, built here from
the exact region complex of ``simcase.geometry_engine3d`` (boxes, slab layers and extrudes of rect,
trapezoid and polygon profiles). It is not the mesh: a face whose edges are all axis-aligned is
split exactly into rectangles (pm integers) and each rectangle into two triangles; a horizontal face
with sloped edges and a sloped side of an extrude are split into exact triangles of their own
vertices (``simcase.face_triangles3d``). Every triangle lies on its face's plane, inside its polygon,
and carries that face's id; each face lists its provenance names. ``/api/model3d/section`` answers
the outline where a plane x, y or z = const cuts the faces, and the regions the plane meets.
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
from fractions import Fraction
from pathlib import Path

import numpy as np
from fastapi import APIRouter, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse

from simcase import (GeometryError, cell_features3d, display_complex3d, display_shapes3d, face_triangles3d,
                     parse_geometry)
from .bodies import RequestRefused, diagnostics, exact_json, read_envelope
from . import heat3d_runs, mesh3d_jobs

STATIC = Path(__file__).parent / "static"
PM = 10 ** 12
AXES = "xyz"
router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
# The view's own files; a request only selects one of these fixed paths by name.
ASSETS = {name: (STATIC / name, mime) for name, mime in (
    ("model3d-view.mjs", "text/javascript"), ("model3d-model.mjs", "text/javascript"),
    ("model3d-mesh-view.mjs", "text/javascript"), ("model3d-mesh-model.mjs", "text/javascript"),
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


def _plane_axes(face) -> tuple[int, int]:
    """Two coordinate axes that chart the face's plane one to one: the other two axes of an
    axis-aligned face; x and z for a sloped side (it is vertical and not along y)."""
    if face.plane is not None:               # a sloped side (its axis is not one of the three)
        return 0, 2
    ua, va = (i for i in range(3) if i != face.axis)
    return ua, va


def _rectilinear(face) -> bool:
    """Whether the face is an axis-aligned polygon of axis-aligned edges (``_rectangles`` takes it)."""
    if face.plane is not None:
        return False
    ua, va = _plane_axes(face)
    return all(p[ua] == q[ua] or p[va] == q[va] for loop in face.loops for p, q in zip(loop, loop[1:] + loop[:1]))


def tessellate(cx) -> list[tuple[int, list, list]]:
    """``(face index, pm vertices, triangles)`` of every face of the complex, in face order: a
    rectilinear face as rectangles (two triangles each), any other face as the exact triangles of its
    own vertices (``simcase.face_triangles3d``; pm values may be rationals there: derived points of
    sloped edges), so the outline and the triangles agree."""
    out = []
    for face in cx.faces:
        if not _rectilinear(face):
            index, vertices, triangles = {}, [], []
            for t in face_triangles3d(cx, face.index):
                triangles.append(tuple(index.setdefault(p, len(index)) for p in t))
            vertices = list(index)
            out.append((face.index, vertices, triangles))
            continue
        ua, va = (i for i in range(3) if i != face.axis)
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
        for u0, u1, v0, v1 in _rectangles(face):
            a, b, c, d = vertex(u0, v0), vertex(u1, v0), vertex(u1, v1), vertex(u0, v1)
            triangles += [(a, b, c), (a, c, d)]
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


def _where(face, comp) -> dict:
    """Where a face lies: ``axis`` and ``at`` (document units) of an axis-aligned face; for a sloped
    side ``axis`` and ``at`` are null and ``shape`` is ``"sloped"`` with ``normal``, the unit normal
    towards its plus side."""
    if face.plane is None:
        return {"axis": AXES[face.axis], "at": float(Fraction(face.coord) / comp.pm_per_unit)}
    nx, ny, _ = face.plane
    length = math.hypot(float(nx), float(ny))
    # the engine's plane normal points to the minus side (the right of the curve)
    return {"axis": None, "at": None, "shape": "sloped", "normal": [-float(nx) / length, -float(ny) / length, 0.0]}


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
        faces.append({"id": face_index, **_where(face, comp),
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


def _boxes(comp, feature) -> list:
    """The exact pm boxes (x0, x1, y0, y1, z0, z1) a box, a rect extrude or a layers feature of slab
    layers fills."""
    d = feature.data
    if feature.type == "box":
        return [tuple(d[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))]
    if feature.type == "extrude":            # beside a cylinder or a sphere the engine takes rect profiles only
        r = d["profile"]
        return [(r["x"], r["x"] + r["w"], r["y"], r["y"] + r["h"], d["zmin"], d["zmax"])]
    dom = comp.domain
    out, z = [], d["z0"]
    for lay in d["layers"]:
        out.append((dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"], z, z + lay["thickness"]))
        z += lay["thickness"]
    return out


def _overlap(a, b) -> int:
    """The exact volume (pm^3) two boxes share; 0 when they only touch."""
    v = 1
    for i in range(3):
        lo, hi = max(a[2 * i], b[2 * i]), min(a[2 * i + 1], b[2 * i + 1])
        if hi <= lo:
            return 0
        v *= hi - lo
    return v


def _bodies(cx, count: int) -> tuple[list, set]:
    """Per feature, the exact volume (pm^3) of its body inside the domain, and the pairs (i, j), i < j,
    of features whose bodies share volume inside the domain: from the complex, whose every cell lies
    inside or outside each feature's body as a whole (``simcase.cell_features3d``). For boxes and slab
    layers this is the overlap of their boxes inside the domain: two boxes that overlap only outside
    it share nothing here, so a feature wholly outside the domain is covered by no feature."""
    volume, pairs = [0] * count, set()
    for c, inside in zip(cx.cells, cell_features3d(cx)):
        for n, i in enumerate(inside):
            volume[i] += c.volume
            pairs.update((i, j) for j in inside[n + 1:])
    return volume, pairs


def _coverage(comp, cx) -> list:
    """Per feature: its volume inside the domain, the volume its own cells keep (from the complex),
    the later features that take part of it (their body overlaps it and they keep volume), for a box
    its evaluated size, for a layers feature each layer's evaluated [z0, z1] and for an extrude its
    profile type and evaluated [zmin, zmax], in the component's unit."""
    count = len(comp.features)
    volumes, pairs = _bodies(cx, count)
    owned = [0] * count
    for c in cx.cells:
        if c.feature_index >= 0:
            owned[c.feature_index] += c.volume
    unit3 = comp.pm_per_unit ** 3
    out = []
    for i, f in enumerate(comp.features):
        volume = volumes[i]
        by = [j for j in range(i + 1, count) if owned[j] > 0 and (i, j) in pairs]
        refs = ", ".join(f"{j + 1} ({comp.features[j].id})" for j in by)
        if volume == 0:
            coverage, text = "outside", "outside the domain; adds no region"
        elif owned[i] == 0:
            coverage, text = "none", f"covered by {refs}; adds no region"
        elif owned[i] < volume:
            coverage, text = "partial", f"covered in part by {refs}"
        else:
            coverage, text = "full", ""
        entry = {"index": i, "id": f.id, "type": f.type, "volume": float(Fraction(volume) / unit3),
                 "owned": float(Fraction(owned[i]) / unit3), "coverage": coverage, "covered_by": by, "text": text}
        if f.type == "box":                  # the evaluated size in the component's unit (the tree's note)
            x0, x1, y0, y1, z0, z1 = _boxes(comp, f)[0]
            entry["size"] = [float(Fraction(b - a) / comp.pm_per_unit) for a, b in ((x0, x1), (y0, y1), (z0, z1))]
        elif f.type == "layers":             # each layer's evaluated z range, bottom first (the Layers row)
            entry["layers"] = [[float(Fraction(b[4]) / comp.pm_per_unit), float(Fraction(b[5]) / comp.pm_per_unit)]
                               for b in _boxes(comp, f)]
        elif f.type == "extrude":            # the profile and the evaluated z range (the Extrude row)
            entry["profile"] = f.data["profile"]["type"]
            entry["z"] = [float(Fraction(f.data[k]) / comp.pm_per_unit) for k in ("zmin", "zmax")]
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
                    "value": float(Fraction(value) / 10 ** 12) if kind == "length" else float(value),
                    "unit": "m" if kind == "length" else "1", "written": entry.get("value"),
                    "used_by": sorted(p for p, text in fields if p != f"parameters.{name}" and token.search(text))})
    return out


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
    try:
        mesh = {"ok": True, "estimate": mesh3d_jobs.estimate(doc, cx.component), "key": mesh3d_jobs.reuse_key(doc)}
    except GeometryError as exc:
        mesh = _refusal(exc)
        if exc.code == "E-MESH-ESTIMATE":
            mesh.update(_estimate_advice(doc, comp))
    return {"ok": True, "component": cx.component, "unit": str(comp.length_unit),
            "features": _coverage(comp, cx), "regions": display["regions"],
            "parameters": _parameters(doc, model, cx.component),
            "selections": display["selections"], "display": display, "mesh": mesh, "run": _run_part(doc),
            "domain": _domain(comp)}


def _domain(comp) -> dict:
    """The domain in the component's length unit, its parameters and expressions evaluated (numbers):
    what Studio's Domain row, size guards and Add feature's defaults read when a bound is written as
    a parameter or an expression."""
    return {k: float(Fraction(comp.domain[k]) / comp.pm_per_unit)
            for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")}


MINUTE_SECONDS = 45.0
"""X4: the estimated time of the advice's "under a minute" size (the engine's estimate, not a measurement)."""


def _estimate_advice(doc: dict, comp) -> dict:
    """What a plain E-MESH-ESTIMATE message needs (Studio's words; the engine's stay in ``refused``):
    ``tetrahedra`` (this document's estimate), ``limit``, ``suggested_size``: the smallest mesh element
    size on a grid of three significant digits in the component's unit that the same estimate accepts,
    and (V3, X4) ``suggested_minute``: the smallest such size whose estimated time is at most
    ``MINUTE_SECONDS`` (45 s, so it reads "under a minute") and within the limit, each with its estimate (``suggested_tetrahedra``/``suggested_seconds``,
    ``minute_tetrahedra``/``minute_seconds``). ``simcase.estimate_mesh3d`` is called, not changed; its
    seconds are the engine's estimate (0.6 ms per tetrahedron), not a measured time. The sizes are None
    when no single size is accepted (feature sizes, say); Studio's guard keeps a size at most the domain
    diagonal / 4."""
    import copy
    from simcase import estimate_mesh3d
    unit = str(comp.length_unit)
    limit = int((doc.get("mesh") or {}).get("element_count_limit", 600000))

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
    minute = smallest(lambda e: e.tetrahedra <= limit and e.seconds <= MINUTE_SECONDS,
                      max(found[0], diag / 100 * (probe.seconds / MINUTE_SECONDS) ** (1 / 3)))
    if minute is not None:
        out["suggested_minute"], out["minute_tetrahedra"], out["minute_seconds"] = minute[0], minute[1].tetrahedra, minute[1].seconds
    return out


def _run_part(doc: dict) -> dict:
    """Whether Run would take the document: the run route's own reading (``heat3d_runs.read_document``),
    ``{"ok": true}`` or the reader's refusal in its own words and code. It starts nothing."""
    try:
        heat3d_runs.read_document(doc)
        return {"ok": True}
    except heat3d_runs.Refused as exc:
        return {"ok": False, "refused": exc.message, "code": exc.extra.get("code")}


def _refusal(exc: GeometryError) -> dict:
    """A refusal with the engine's words, its code and path, and the feature it names (or None)."""
    path = getattr(exc, "path", None)
    found = _FEATURE.search(path or "") or _FEATURE.search(str(exc))
    return {"ok": False, "refused": str(exc), "code": getattr(exc, "code", None), "path": path,
            "feature_index": int(found.group(1)) if found else None}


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
        where = "sloped" if f["axis"] is None else f"{f['axis']} = {f['at']:g}"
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
    segments, owner = [], []
    for face in cx.faces:
        if face.axis == a:
            continue
        if not _rectilinear(face):
            for p, q in _cut(face_triangles3d(cx, face.index), a, at_pm):
                segments.append([to_m(p), to_m(q)])
                owner.append(face.index)
            continue
        ua, va = (i for i in range(3) if i != face.axis)
        along = va if ua == a else ua
        spans = []
        for u0, u1, v0, v1 in _rectangles(face):
            (c0, c1), (s0, s1) = ((u0, u1), (v0, v1)) if ua == a else ((v0, v1), (u0, u1))
            if c0 <= at_pm <= c1:
                spans.append((s0, s1))
        for s0, s1 in _union(spans):
            p, q = [0, 0, 0], [0, 0, 0]
            p[face.axis] = q[face.axis] = face.coord
            p[a] = q[a] = at_pm
            p[along], q[along] = s0, s1
            segments.append([to_m(p), to_m(q)])
            owner.append(face.index)
    cut = sorted(_regions_met(cx, a, at_pm))
    return {"ok": True, "component": cx.component, "unit": unit, "axis": axis, "at": at,
            "faces": sorted(set(owner)), "regions": cut,
            "segments": _b64(np.array(segments, dtype=np.float32).reshape(-1, 2, 3), "f4"),
            "segment_faces": _b64(np.array(owner, dtype=np.uint32), "u4")}


def _cut(triangles, a: int, at_pm) -> list[tuple]:
    """Where the plane coordinate[a] == at_pm cuts a face that is not rectilinear, given the face's
    exact triangles: exact pm segments (p, q), merged where they meet. Each triangle gives the segment
    it shares with the plane (an edge in the plane included, as a rectangle's side is); the triangles
    cover the face, so the union is the exact cut."""
    spans = []
    for t in triangles:
        points = set()
        for p, q in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            dp, dq = p[a] - at_pm, q[a] - at_pm
            if dp == 0:
                points.add(tuple(p))
            if dq == 0:
                points.add(tuple(q))
            if (dp < 0 < dq) or (dq < 0 < dp):
                w = Fraction(dp, dp - dq)
                points.add(tuple(at_pm if i == a else p[i] + (q[i] - p[i]) * w for i in range(3)))
        if len(points) >= 2:                  # collinear: tuple order is order along the line
            spans.append((min(points), max(points)))
    return _union(spans)


def _union(spans):
    out = []
    for s0, s1 in sorted(spans):
        if out and s0 <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], s1))
        else:
            out.append((s0, s1))
    return out


def _regions_met(cx, a: int, at_pm) -> set:
    """The regions the plane coordinate[a] == at_pm meets: a region is met when the closed plane meets
    it in a set of positive area. A plane on a face of a region meets it (the face has area), so a
    plane on a layer interface or on a box's side lists both sides; a plane that only touches a
    region along a line or at a point (the corner edge of a sloped extrude) does not. Void cells are
    not regions. Exact: a cell is a 2D cell times a slab. A z plane meets it when the slab's closed
    range holds it. An x or y plane meets it when its line meets the closed 2D cell in positive
    length, read from the horizontal faces over the cells (every column of a region ends in one):
    ``_line_in_face``."""
    if a == 2:
        return {c.region for c in cx.cells
                if not c.void and cx.levels[c.slab] <= at_pm <= cx.levels[c.slab + 1]}
    met = set()
    for face in cx.faces:
        if face.axis == 2 and _line_in_face(face.loops, a, at_pm):
            met |= {cx.cells[c].region for c in face.minus | face.plus if not cx.cells[c].void}
    return met


def _line_in_face(loops, a: int, at_pm) -> bool:
    """Whether the line coordinate[a] == at_pm (a is 0 or 1) shares a piece of positive length with
    the closed horizontal face of these loops; exact. The line meets the outline at vertices on it
    and where an edge crosses it; between two consecutive such points it lies wholly inside the face,
    wholly outside, or along an edge, so the middle of each piece decides it. A line through the
    inside that meets the outline at vertices only (a diagonal of a convex face) is found this way;
    a line that touches the face at one vertex has no piece."""
    b = 1 - a
    edges = [(p, q) for loop in loops for p, q in zip(loop, loop[1:] + loop[:1])]
    cuts = set()
    for p, q in edges:
        dp, dq = p[a] - at_pm, q[a] - at_pm
        if dp == 0:
            cuts.add(Fraction(p[b]))
        if (dp < 0 < dq) or (dq < 0 < dp):
            cuts.add(p[b] + (q[b] - p[b]) * Fraction(dp, dp - dq))
    cuts = sorted(cuts)
    for lo, hi in zip(cuts, cuts[1:]):
        mid, inside = (lo + hi) / 2, False
        for p, q in edges:
            dp, dq = p[a] - at_pm, q[a] - at_pm
            if dp == 0 == dq:
                if min(p[b], q[b]) <= mid <= max(p[b], q[b]):
                    return True                      # the piece runs along this edge
            elif (dp > 0) != (dq > 0) and mid < p[b] + (q[b] - p[b]) * Fraction(dp, dp - dq):
                inside = not inside                  # a ray from the middle along the line crosses this edge
        if inside:
            return True
    return False


def _cell_spans(cx, cell, a, at_pm) -> bool:
    """Whether the cell meets the plane (its bounding faces reach both sides or touch it).

    The rule sections had before ``_regions_met``; the two agree for an axis-aligned cell (its closed
    extent holds the plane exactly when the plane meets it in positive area). Kept, unchanged, as a
    reference for the sections of components with cylinders and spheres, whose base cells are
    axis-aligned; the section itself does not use it."""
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


def _solids(comp, feature) -> list:
    """The bodies of a feature, exact in pm: ``("prism", polygon, z0, z1)`` for a box, each slab layer
    and an extrude (the polygon counter-clockwise or not, its corners rational), ``("cylinder", cx, cy,
    r, z0, z1)`` and ``("sphere", cx, cy, cz, r)``."""
    d = feature.data
    if feature.type == "cylinder":
        return [("cylinder", d["cx"], d["cy"], d["r"], d["zmin"], d["zmax"])]
    if feature.type == "sphere":
        return [("sphere", d["cx"], d["cy"], d["cz"], d["r"])]
    if feature.type == "extrude":
        p = d["profile"]
        if p["type"] == "rect":
            poly = [(p["x"], p["y"]), (p["x"] + p["w"], p["y"]), (p["x"] + p["w"], p["y"] + p["h"]), (p["x"], p["y"] + p["h"])]
        elif p["type"] == "trapezoid":
            cx, y, w, wt, h = (Fraction(p[k]) for k in ("cx", "y", "w", "w_top", "h"))
            poly = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
        else:
            poly = [tuple(q) for q in p["points"]]
        return [("prism", poly, d["zmin"], d["zmax"])]
    return [("prism", [(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z0, z1) for x0, x1, y0, y1, z0, z1 in _boxes(comp, feature)]


def _polygon_meets_disc(poly, rect, c, rho2) -> bool:
    """Whether a polygon, the open rectangle ``rect`` (x0, x1, y0, y1) and the open disc of centre ``c``
    and squared radius ``rho2`` share positive area; exact (rationals, no root). Either an edge of the
    polygon, clipped to the open rectangle, comes closer to ``c`` than the radius, or none does and
    the part K of the disc inside the rectangle lies wholly inside or wholly outside the polygon,
    decided by one rational point of K."""
    x0, x1, y0, y1 = rect
    cx, cy = Fraction(c[0]), Fraction(c[1])
    for p, q in zip(poly, poly[1:] + poly[:1]):
        px, py, dx, dy = Fraction(p[0]), Fraction(p[1]), Fraction(q[0]) - p[0], Fraction(q[1]) - p[1]
        lo, hi = Fraction(0), Fraction(1)               # the part of the edge strictly inside the rectangle
        for start, step, low, high in ((px, dx, x0, x1), (py, dy, y0, y1)):
            if step == 0:
                if not low < start < high:
                    lo, hi = Fraction(1), Fraction(0)
                continue
            a, b = sorted(((low - start) / step, (high - start) / step))
            lo, hi = max(lo, a), min(hi, b)
        if lo >= hi:
            continue
        t = min(hi, max(lo, ((cx - px) * dx + (cy - py) * dy) / (dx * dx + dy * dy)))
        if (px + t * dx - cx) ** 2 + (py + t * dy - cy) ** 2 < rho2:
            return True
    qx, qy = min(max(cx, x0), x1), min(max(cy, y0), y1)   # the rectangle's point closest to the centre
    if (qx - cx) ** 2 + (qy - cy) ** 2 >= rho2:
        return False                                    # the disc does not reach into the rectangle
    mx, my, t = Fraction(x0 + x1) / 2, Fraction(y0 + y1) / 2, Fraction(1)
    while True:                                         # a point of K: from that point towards the rectangle's centre
        wx, wy = qx + t * (mx - qx), qy + t * (my - qy)
        if (wx - cx) ** 2 + (wy - cy) ** 2 < rho2 and x0 < wx < x1 and y0 < wy < y1:
            break
        t /= 2
    inside = False
    for p, q in zip(poly, poly[1:] + poly[:1]):
        if (p[1] > wy) != (q[1] > wy) and wx < p[0] + (wy - p[1]) * Fraction(q[0] - p[0]) / (q[1] - p[1]):
            inside = not inside
    return inside


def _share_volume(comp, a, b) -> bool:
    """Whether the bodies of features ``a`` and ``b`` share positive volume inside the domain: exact, on
    the pm values of the parsed model, with no bounding box of a cylinder or a sphere.

    prism and cylinder: their z ranges overlap inside the domain and the footprint meets the disc
    inside the domain's rectangle (``_polygon_meets_disc``). prism and sphere: the same with the
    sphere's disc at the height of the prism's z range (inside the domain) closest to its centre.
    cylinder and cylinder: z ranges overlap and the axes are closer than r1 + r2. sphere and sphere:
    the centres are closer than R1 + R2. cylinder and sphere: with the sphere's disc at the closest
    height of the cylinder's z range, the axis is closer to the centre than r + rho (decided on
    squares). Two axis-aligned prisms (boxes, slab layers, rect extrudes): their boxes overlap inside
    the domain. A cylinder or sphere the engine takes lies inside the domain in x and y, so the two
    curved pairs take no clip there. A trapezoid or polygon prism beside another prism does not occur
    on this route (the engine refuses sloped extrudes beside curved features); such a pair is refused
    by name (``E-CONTRACT`` at the component), never answered from its bounding box."""
    dom = comp.domain
    rect, dz = (dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"]), (dom["zmin"], dom["zmax"])

    def disc_at(sphere, lo, hi):
        """The squared radius of the sphere's disc at the height of [lo, hi] closest to its centre."""
        _, _, _, cz, r = sphere
        z = min(max(cz, lo), hi)
        return r * r - (z - cz) ** 2

    def rectangle(poly) -> bool:
        return len(poly) == 4 and all(u[0] == v[0] or u[1] == v[1] for u, v in zip(poly, poly[1:] + poly[:1]))

    def pair(s, t) -> bool:
        kinds = (s[0], t[0])
        if kinds == ("prism", "prism"):
            (p, pz0, pz1), (q, qz0, qz1) = s[1:], t[1:]
            if not (rectangle(p) and rectangle(q)):     # not reached today; never answered from a bounding box
                raise GeometryError(f"internal: Studio decides whether {a.name!r} and {b.name!r} share volume only "
                                    "for boxes, slab layers and rect extrudes beside a cylinder or sphere",
                                    path=f"geometry.components.{comp.name}", code="E-CONTRACT")
            box = lambda poly: (min(v[0] for v in poly), max(v[0] for v in poly),  # noqa: E731
                                min(v[1] for v in poly), max(v[1] for v in poly))
            (ax0, ax1, ay0, ay1), (bx0, bx1, by0, by1) = box(p), box(q)
            return (max(ax0, bx0, rect[0]) < min(ax1, bx1, rect[1]) and max(ay0, by0, rect[2]) < min(ay1, by1, rect[3])
                    and max(pz0, qz0, dz[0]) < min(pz1, qz1, dz[1]))
        if "prism" in kinds:
            (_, poly, pz0, pz1), other = (s, t) if s[0] == "prism" else (t, s)
            lo, hi = max(pz0, dz[0]), min(pz1, dz[1])
            if other[0] == "cylinder":
                _, cx, cy, r, cz0, cz1 = other
                return max(lo, cz0) < min(hi, cz1) and _polygon_meets_disc(poly, rect, (cx, cy), r * r)
            rho2 = disc_at(other, lo, hi) if lo < hi else 0
            return rho2 > 0 and _polygon_meets_disc(poly, rect, other[1:3], rho2)
        if kinds == ("cylinder", "cylinder"):
            (ax, ay, ar, az0, az1), (bx, by, br, bz0, bz1) = s[1:], t[1:]
            return max(az0, bz0, dz[0]) < min(az1, bz1, dz[1]) and (ax - bx) ** 2 + (ay - by) ** 2 < (ar + br) ** 2
        if kinds == ("sphere", "sphere"):
            (ax, ay, az, ar), (bx, by, bz, br) = s[1:], t[1:]
            return (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2 < (ar + br) ** 2
        (_, cx, cy, r, cz0, cz1), sphere = (s, t) if s[0] == "cylinder" else (t, s)
        lo, hi = max(cz0, dz[0]), min(cz1, dz[1])
        rho2 = disc_at(sphere, lo, hi) if lo < hi else 0
        if rho2 <= 0:
            return False
        gap = (cx - sphere[1]) ** 2 + (cy - sphere[2]) ** 2 - r * r - rho2      # d < r + rho, without the root
        return gap < 0 or gap * gap < 4 * r * r * rho2

    return any(pair(s, t) for s in _solids(comp, a) for t in _solids(comp, b))


def _coverage_shapes(comp, shapes) -> list:
    """Per feature, from the exact volumes: a via or a lone sphere keeps its whole body (full); in
    concentric spheres each one but the innermost keeps its shell (partial, covered by the later ones).
    A general component (shape ``"general"``: boxes and layers with cylinders and spheres) takes
    ``_coverage``'s rule and fields per feature: its exact body in the domain against the exact volume
    its own atoms keep (``Display3D.feature_volumes``), compared exactly as a + b pi pm^3."""
    if shapes.shape == "general":
        dom = comp.domain
        domain = tuple(dom[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"))
        bodies, boxes = [], []
        for f in comp.features:
            d = f.data
            if f.type == "cylinder":
                z0, z1 = max(d["zmin"], domain[4]), min(d["zmax"], domain[5])
                bbox = (d["cx"] - d["r"], d["cx"] + d["r"], d["cy"] - d["r"], d["cy"] + d["r"], z0, z1)
                inside = z0 < z1 and _overlap(bbox, domain) > 0
                bodies.append((Fraction(0), Fraction(d["r"] ** 2 * (z1 - z0)) if inside else Fraction(0)))
                boxes.append([bbox])
            elif f.type == "sphere":
                bodies.append((Fraction(0), Fraction(4, 3) * d["r"] ** 3))
                boxes.append([tuple(v for a in "xyz" for v in (d[f"c{a}"] - d["r"], d[f"c{a}"] + d["r"]))])
            else:
                boxes.append(_boxes(comp, f))
                bodies.append((Fraction(sum(_overlap(b, domain) for b in boxes[-1])), Fraction(0)))
        owned = [tuple(shapes.feature_volumes.get(i, (Fraction(0), Fraction(0)))) for i in range(len(bodies))]
        zero = (Fraction(0), Fraction(0))
        unit3 = comp.pm_per_unit ** 3

        def value(v):
            return float(v[0] / unit3) + float(v[1] / unit3) * math.pi
        out = []
        for i, f in enumerate(comp.features):
            by = [j for j in range(i + 1, len(bodies)) if owned[j] != zero
                  and _share_volume(comp, f, comp.features[j])]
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
                x0, x1, y0, y1, z0, z1 = boxes[i][0]
                entry["size"] = [float(Fraction(b - a) / comp.pm_per_unit) for a, b in ((x0, x1), (y0, y1), (z0, z1))]
            elif f.type == "layers":
                entry["layers"] = [[float(Fraction(b[4]) / comp.pm_per_unit), float(Fraction(b[5]) / comp.pm_per_unit)]
                                   for b in boxes[i]]
            elif f.type == "extrude":
                entry["profile"] = f.data["profile"]["type"]
                entry["z"] = [float(Fraction(f.data[k]) / comp.pm_per_unit) for k in ("zmin", "zmax")]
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
    try:
        mesh = {"ok": True, "estimate": mesh3d_jobs.estimate(doc, shapes.component), "key": mesh3d_jobs.reuse_key(doc)}
    except GeometryError as exc:
        mesh = _refusal(exc)
        if exc.code == "E-MESH-ESTIMATE":
            mesh.update(_estimate_advice(doc, comp))
    return {"ok": True, "component": shapes.component, "unit": str(comp.length_unit),
            "features": _coverage_shapes(comp, shapes), "regions": display["regions"],
            "parameters": _parameters(doc, model, shapes.component),
            "selections": [], "display": display, "mesh": mesh, "run": _run_part(doc),
            "domain": _domain(comp)}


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
        if isinstance(at, bool) or not isinstance(at, (int, float)) and type(at).__name__ != "Decimal":
            raise RequestRefused("at: the plane's position is a number in the component's length unit")
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return exact_json(_found(found))
    return exact_json(await run_in_threadpool(_reply, section_view, tree["doc"], tree.get("component"), axis, at))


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
