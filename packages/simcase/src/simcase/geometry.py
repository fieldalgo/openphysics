# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Document geometry -> meshine Domain (internal; the stage API is ``simcase.build_domain``).

The builder reads the micrometre frame of a format 0.3 document (``views.MicrometreFrame``,
made by ``views.region_mesh`` and ``modes_document.kernel_document``). A version 1 block goes
through the exact engine (``simcase.geometry_engine``). A flat block goes through shapely:
shapes are booleans on top of each other ("later wins"), clipped to the domain box; the
background fills the remainder, and the result goes to meshine as polygons with holes. A
circle that no later shape overlaps and no other boundary touches is passed as a true
meshine.Circle so its nodes stay on the exact circle (see _isolated_circle). The dropped-shape
and dropped-feature checks also read the region view (``thermal_regions.handoff_03``).
"""

from __future__ import annotations

import math

import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Point, Polygon, box
from shapely.ops import unary_union

from meshine import Circle, Domain, box_sides
from meshine.shapes import size_graded

from .mesh_limits import MeshLimitError
from .schema import Document, DocumentError

#: A sliver smaller than this fraction of the domain is not a region. Dimensionless
#: on purpose: an absolute area is a statement about the unit the document is written
#: in, and the same 220 nm film is 0.22 in micrometres and 2.2e-13 in metres. The
#: absolute form silently dropped every region of a small device written in a large
#: unit, which the units block made legal for the first time.
AREA_EPS = 1e-12


def _min_area(doc: Document) -> float:
    """The area below which a region is a sliver, in the document's own units."""
    dom = doc.domain
    return AREA_EPS * (dom["xmax"] - dom["xmin"]) * (dom["ymax"] - dom["ymin"])


#: a cut circle's polygon has at least this many segments per quarter, and at most MOST_CIRCLE_SEGMENTS in all
CIRCLE_QUAD_SEGS, MOST_CIRCLE_SEGMENTS = 32, 20000


def shape_polygon(s: dict, quad_segs: int = CIRCLE_QUAD_SEGS) -> Polygon:
    t = s["type"]
    if t == "rect":
        return box(s["x"], s["y"], s["x"] + s["w"], s["y"] + s["h"])
    if t == "circle":
        return Point(s["cx"], s["cy"]).buffer(s["r"], quad_segs=quad_segs)
    if t == "polygon":
        return Polygon([tuple(p) for p in s["points"]])
    raise ValueError(t)


#: Two coordinates of a document are one when they differ by at most this many times the double's rounding of the numbers
#: they come from: each of x, w and the other coordinate is rounded once when it is read and once when it is put in
#: micrometres, and x + w once more
WELD = 8 * np.finfo(float).eps


def _welded(polygons: list, spans: list, walls: list) -> list:
    """The polygons with each coordinate that misses an earlier one by rounding alone put on it: first the domain's walls,
    then the shapes in document order. ``x + w`` of a rect that ends on the wall x = 2.2 is 2.1999999999999997 for x = -2.6
    and w = 4.8, which left a strip of one rounding error between them that no mesh fills. ``spans``: per shape and axis,
    the size of the numbers that its coordinates are sums of. The largest of an axis serves every shape, since either of two that meet
    may be the one that carries the rounding. A gap wider than ``WELD`` times those numbers stays."""
    known = [np.unique(np.asarray(wall, dtype=float)) for wall in walls]
    span = np.max(spans, axis=0) if spans else (0.0, 0.0)
    out = []
    for polygon in polygons:
        points = shapely.get_coordinates(polygon)
        for axis in (0, 1):
            values, index = np.unique(points[:, axis], return_inverse=True)
            near = np.clip(np.searchsorted(known[axis], values), 1, len(known[axis]) - 1)
            below, above = known[axis][near - 1], known[axis][near]
            nearest = np.where(values - below <= above - values, below, above)
            put = np.where(np.abs(nearest - values) <= WELD * (span[axis] + np.abs(nearest)), nearest, values)
            points[:, axis] = put[index.reshape(-1)]
            new = np.unique(put[[0, -1]] if len(put) > 64 else put)       # of a circle, where a line can touch it
            at = np.searchsorted(known[axis], new)
            missing = known[axis][np.minimum(at, len(known[axis]) - 1)] != new
            known[axis] = np.insert(known[axis], at[missing], new[missing])
        out.append(shapely.set_coordinates(polygon, points))
    return out


def _span(s: dict) -> tuple[float, float]:
    """The size, along x and y, of the numbers that the coordinates of a shape's polygon are sums of."""
    if s["type"] == "rect":
        return abs(s["x"]) + abs(s["w"]), abs(s["y"]) + abs(s["h"])
    if s["type"] == "circle":
        return abs(s["cx"]) + abs(s["r"]), abs(s["cy"]) + abs(s["r"])
    points = np.abs(np.asarray(s["points"], dtype=float))
    return float(points[:, 0].max()), float(points[:, 1].max())


def _polygonal(geom):
    """The polygon parts of a boolean result, as a Polygon or MultiPolygon.

    Clipping or subtracting can leave zero-area line or point pieces next to the
    polygons (a shape touching the domain or another shape from outside), giving a
    GeometryCollection. Those pieces cannot be meshed and have no boundary ring.
    """
    def polygons(g):
        if g.geom_type == "Polygon":
            return [] if g.is_empty else [g]
        if hasattr(g, "geoms"):
            return [p for part in g.geoms for p in polygons(part)]
        return []
    parts = polygons(geom)
    if not parts:
        return Polygon()
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


#: Relative clearance between an exact circle and any other boundary.
CIRCLE_CLEARANCE = 1e-6


def _isolated_circle(s: dict, index: int, polys: list, clip) -> bool:
    """True when no other boundary meets or comes close to the circle line.

    The exact meshine.Circle is an n-gon with vertices on the circle, while every
    other region describes the same arc with shapely's 128-gon. The two only
    coincide when the arc is a whole hole of a surrounding region, which
    build_domain maps back to the same Circle. If a domain side or another shape's
    edge touches or crosses the circle, the two polylines cross, and refinement
    keeps splitting crossing segments without end. Such a circle is meshed as a
    polygon like every other shape.

    A ring of another shape comes too close when its nearest point (on an edge, not
    only at a vertex) is within the clearance outside the circle line and its farthest
    vertex is not more than the clearance inside it. All rings are measured in one
    vectorised shapely call and all their vertices in another, instead of a Python
    loop over every vertex.
    """
    centre, r = Point(s["cx"], s["cy"]), s["r"]
    lo, hi = r * (1 - CIRCLE_CLEARANCE), r * (1 + CIRCLE_CLEARANCE)
    if not clip.contains(centre) or clip.exterior.distance(centre) <= hi:
        return False
    others = [other for j, other in enumerate(polys) if j != index and not other.is_empty]
    if not others:
        return True
    rings = shapely.get_rings(shapely.get_parts(others))     # exteriors and interiors
    near = shapely.distance(rings, centre)
    vertices, ring = shapely.get_coordinates(rings, return_index=True)
    far = np.full(len(rings), -np.inf)
    np.maximum.at(far, ring, shapely.distance(centre, shapely.points(vertices)))
    return not np.any((near <= hi) & (far >= lo))


def _quad_segs(doc: Document, i: int, polys: list) -> int:
    """The segments per quarter of the polygon of circle ``i``, which other boundaries cut: steps of at most h / 2 for the
    smallest mesh size h that acts on it, its own, that of a shape that meets it, of the background, of ``mesh.grading`` or
    of the mesh. The mesher splits the steps at their midpoints, so on a coarser polygon the stress or the flux at the
    corners would grow with every refinement (``geometry_engine._refined_arcs``)."""
    s, mesh = doc.shapes[i], doc.data.get("mesh") or {}      # a view for the reader's checks has no mesh
    line = Point(s["cx"], s["cy"]).buffer(s["r"], quad_segs=CIRCLE_QUAD_SEGS).exterior
    sizes = [mesh.get("size"), s.get("mesh_size"), doc["geometry"]["background"].get("mesh_size")]
    sizes += [t["mesh_size"] for t, p in zip(doc.shapes, polys) if t.get("mesh_size") and p.intersects(line)]
    if mesh.get("grading"):
        g, a = mesh["grading"], np.linspace(0, 2 * np.pi, 65)
        sizes.append(float(np.min(size_graded(g["near"], g["far"], g["distance"], center=tuple(g["center"]))(
            s["cx"] + s["r"] * np.cos(a), s["cy"] + s["r"] * np.sin(a)))))
    h = min((v for v in sizes if v), default=None)
    if h is None:
        return CIRCLE_QUAD_SEGS
    n = 4 * np.pi * s["r"] / h
    if n > MOST_CIRCLE_SEGMENTS:
        raise DocumentError(f"geometry.shapes[{i}]: the polygon of circle {s['name']!r} would need {n:.4g} segments at the mesh size "
                            f"that acts on it, more than {MOST_CIRCLE_SEGMENTS}; use a larger size there")
    return max(CIRCLE_QUAD_SEGS, math.ceil(n / 4 - 1e-9))


def resolve_regions(doc: Document) -> list[tuple[str, str, object, float | None, dict | None]]:
    """[(region_name, material, shapely geometry, mesh_size, exact_circle_spec)] after boolean resolution."""
    dom = doc.domain
    clip = box(dom["xmin"], dom["ymin"], dom["xmax"], dom["ymax"])
    shapes = doc.shapes
    walls = [(dom["xmin"], dom["xmax"]), (dom["ymin"], dom["ymax"])]
    spans = [_span(s) for s in shapes]
    whole = _welded([shape_polygon(s) for s in shapes], spans, walls)
    polys = [_polygonal(w.intersection(clip)) for w in whole]
    for i, s in enumerate(shapes):
        if s["type"] == "circle" and not polys[i].is_empty and not _isolated_circle(s, i, polys, clip):
            quad_segs = _quad_segs(doc, i, polys)
            if quad_segs > CIRCLE_QUAD_SEGS:
                finer = _welded([*whole[:i], shape_polygon(s, quad_segs)], spans, walls)[-1]
                polys[i] = _polygonal(finer.intersection(clip))
    min_area = _min_area(doc)
    out = []
    for i, s in enumerate(shapes):
        later = [polys[j] for j in range(i + 1, len(shapes))]
        geom = _polygonal(polys[i].difference(unary_union(later))) if later else polys[i]
        if geom.area < min_area:
            if polys[i].area < min_area:
                # It was already a sliver before any boolean: nothing occluded it, so this is
                # the document's own scale. Dropping it silently leaves a named material out of
                # a run that then converges on the wrong geometry.
                doc.notes.append(
                    f"geometry.shapes: {s['name']!r} covers {polys[i].area:g} square {doc.length_unit}, under "
                    f"{AREA_EPS:g} of the domain, so it was dropped and contributes no material. "
                    f"Check its size against the units this document declares.")
            continue
        exact = None
        if s["type"] == "circle" and abs(geom.area - polys[i].area) < AREA_EPS * polys[i].area \
                and _isolated_circle(s, i, polys, clip):
            exact = {"center": (s["cx"], s["cy"]), "r": s["r"]}
        out.append((s["name"], s["material"], geom, s.get("mesh_size"), exact))
    background = _polygonal(clip.difference(unary_union(polys))) if polys else clip
    if background.area > min_area:
        out.append(("background", doc["geometry"]["background"]["material"], background,
                    doc["geometry"]["background"].get("mesh_size"), None))
    if not out:
        raise DocumentError(
            f"geometry resolved to no regions: all {len(shapes)} shape(s) and the background are "
            f"smaller than {min_area:g} square {doc.length_unit}, which is {AREA_EPS:g} of the domain. Either the "
            f"shapes lie outside geometry.domain, or they are far smaller than the domain they sit in.")
    return out


def _rings(poly: Polygon):
    outer = list(poly.exterior.coords)[:-1]
    holes = [list(r.coords)[:-1] for r in poly.interiors]
    return outer, holes


def _frame(doc, what: str) -> None:
    """Refuse anything but a micrometre frame (``views.MicrometreFrame``) by name."""
    from .views import MicrometreFrame
    if not isinstance(doc, MicrometreFrame):
        raise TypeError(f"geometry.{what} takes the micrometre frame of a format 0.3 document (views.region_mesh, "
                        f"modes_document.kernel_document), got {type(doc).__name__}; the stage API is "
                        "simcase.build_domain")


def build_domain(doc: Document) -> tuple[Domain, callable, dict[str, str]]:
    """meshine Domain, boundary namer, and {region name: material name} of a micrometre frame.

    A version 1 block is resolved by the exact engine (``simcase.geometry_engine``) from the
    document's model, so touches and booleans are decided exactly and each coordinate is
    rounded once at the hand-off; a flat block goes through the shapely route.
    """
    _frame(doc, "build_domain")
    if getattr(doc, "geometry_model", None) is not None:
        return _domain_from_model(doc)[:3]
    return _domain_from_regions(doc)[:3]


def _domain_from_model(doc: Document, max_input_vertices: int | None = None
                       ) -> tuple[Domain, callable, dict[str, str], int]:
    """The engine route of ``build_domain``, with the loop vertex count meshine receives."""
    from .geometry_document import GeometryError
    try:
        # an axisymmetric component is meshed as (r, z) in the same units; its r = 0 side is
        # tagged "axis" (geometry_engine), and each runner decides what it takes
        rc = doc.complex()
        unit_pm = doc._pm_per_unit()
        dom = doc.domain
        min_area_pm2 = AREA_EPS * (dom["xmax"] - dom["xmin"]) * (dom["ymax"] - dom["ymin"]) * float(unit_pm) ** 2
        grading = doc["mesh"].get("grading")             # of em.modes2d; runner.build_mesh gives the mesher the same
        radial = None if not grading else size_graded(grading["near"], grading["far"], grading["distance"],
                                                      center=tuple(grading["center"]))
        domain, namer, materials = rc.to_domain(doc["mesh"]["size"], unit_pm=unit_pm, min_area=min_area_pm2,
                                                controls=doc.controls_pm(), size_fn=radial)
    except GeometryError as exc:
        raise DocumentError(str(exc)) from None
    doc.notes.extend(rc.notes)
    doc.geometry_complex = rc
    count = sum(lp.n if isinstance(lp, Circle) else len(lp) for _name, loops, _size in domain._pending for lp in loops)
    if max_input_vertices is not None and count > max_input_vertices:
        raise MeshLimitError("input_vertices", max_input_vertices, count)
    return domain, namer, materials, count


def dropped_features(doc: Document) -> list[str]:
    """Version 1 area features that contribute no material: cut away by the domain or a sliver.

    A feature with no surviving piece in the complex is covered by later features ("later wins",
    allowed) unless its own area, with no later feature, is under the sliver limit ``AREA_EPS`` of
    the domain area (outside the domain, or a sliver): then it is listed as a dropped flat shape is.
    That own area is the area of the feature by itself in the domain: a 2D feature names no other
    feature, and with no later one it owns every cell it contains, so the features before it change
    how its area is cut, not how much there is. Each such feature is evaluated as a component of that
    one feature, whatever the number of features before it (the complex's own cells cannot give the
    area: a feature inside a void is merged into the void's cell, and a void inside a void is not in
    the membership of their merged cell)."""
    import dataclasses
    from .geometry_engine import evaluate_component
    comp = doc.component
    rc = doc.complex()
    dom = comp.domain
    min_area = AREA_EPS * (dom["xmax"] - dom["xmin"]) * (dom["ymax"] - dom["ymin"])
    ppu = float(doc._pm_per_unit())
    out, alone_area = [], {}
    for i, f in enumerate(comp.features):
        if f.type in ("segment", "layers"):
            continue
        if any(i in c.feature_indices and c.area >= min_area for c in rc.cells):
            continue
        if f.type == "rect" and _rect_inside(f.data, dom) and f.data["w"] * f.data["h"] >= min_area:
            continue                    # its own area is w h, inside the domain and at the limit or over it
        key = (f.type, repr(sorted(f.data.items())))
        if key not in alone_area:       # identical shapes share their own area
            alone = evaluate_component(dataclasses.replace(comp, features=[f], selections={}, boundary_tags=[]))
            alone_area[key] = sum(c.area for c in alone.cells if 0 in c.feature_indices)
        own = alone_area[key]
        if own >= min_area:
            continue
        out.append(f"geometry.features: {f.name!r} covers {own / ppu ** 2:g} square {doc.length_unit} inside the "
                   f"domain, under {AREA_EPS:g} of the domain, so it would be dropped and contribute no material. "
                   "Check its size and position against the domain.")
    return out


def _rect_inside(data: dict, dom: dict) -> bool:
    """A rect's pm extent (x, y its lower-left corner, w and h its size) lies inside the pm domain."""
    return dom["xmin"] <= data["x"] and data["x"] + data["w"] <= dom["xmax"] and \
        dom["ymin"] <= data["y"] and data["y"] + data["h"] <= dom["ymax"]


def size_function(doc: Document):
    """The mesh size function of the ``mesh.controls`` distance gradings of a micrometre frame
    with a version 1 block, in micrometres, after ``build_domain(doc)``; None for a flat block
    or without a complex."""
    from .geometry_document import GeometryError
    _frame(doc, "size_function")
    rc = getattr(doc, "geometry_complex", None)
    if rc is None or getattr(doc, "geometry_model", None) is None:
        return None
    try:
        return rc.size_function(doc.controls_pm(), unit_pm=doc._pm_per_unit())
    except GeometryError as exc:
        raise DocumentError(str(exc)) from None


def selection_edges_of(doc: Document, tri) -> dict | None:
    """The contract's boundary selections of a version 1 document as mesh edges: {name: (E, 2)
    node pairs} over the mesh generated from ``build_domain(doc)``; None for a flat block."""
    from .geometry_document import GeometryError
    rc = getattr(doc, "geometry_complex", None)
    if rc is None or getattr(doc, "geometry_model", None) is None:
        return None
    try:
        return {name: rc.selection_edges(tri, name) for name, (kind, _chosen) in rc.selections.items()
                if kind == "boundary"}
    except GeometryError as exc:
        raise DocumentError(str(exc)) from None


def provenance_edges_of(doc: Document, tri) -> dict | None:
    """The contract's ``provenance_edges`` of a mesh generated from ``build_domain(doc)``,
    or None for a flat block (no complex, no provenance)."""
    from .geometry_document import GeometryError
    rc = getattr(doc, "geometry_complex", None)
    if rc is None:
        return None
    try:
        return rc.provenance_edges(tri)
    except GeometryError as exc:
        raise DocumentError(str(exc)) from None


def _circle_vertex_count(r: float, size: float) -> float:
    """The vertex count an exact Circle of radius r gets at global mesh size ``size``, before
    ``int`` and the floor of 16: 2 pi r / (size / 2), or infinity where size / 2 is zero."""
    half = size / 2
    return math.inf if half == 0 else 2 * np.pi * r / half


def _domain_from_regions(doc: Document, regions=None, max_input_vertices: int | None = None
                         ) -> tuple[Domain, callable, dict[str, str], int]:
    """build_domain, plus the number of loop vertices it passes to meshine.

    ``regions`` is ``resolve_regions(doc)``; None resolves them here, after the Domain is
    made, the order build_domain has always had. The count is the sum of the lengths of
    the loops given to ``Domain.add_region``, outer rings and holes: a shape inside the
    background counts once as its own ring and once as the background's hole, and every
    ``Circle`` occurrence counts as its ``n``. It is exact, and known before
    ``Domain.build``, which only reads the queued loops.

    With ``max_input_vertices`` (simcase.mesh_limits), a count over it raises
    MeshLimitError, and so does an exact circle whose own count alone is over it, before
    the Circle is made (a tiny global mesh.size would make it as large as memory allows,
    or overflow). With None nothing is checked and the build is exactly build_domain's.
    A version 1 document takes the engine route with the same count and limit.
    """
    if regions is None and getattr(doc, "geometry_model", None) is not None:
        return _domain_from_model(doc, max_input_vertices)
    mesh_cfg = doc["mesh"]
    d = Domain(size=mesh_cfg["size"])
    dom = doc.domain
    materials: dict[str, str] = {}
    circle_lookup: dict[tuple[float, float, float], Circle] = {}
    count = 0

    def circle_for(cx, cy, r):
        key = (round(cx, 12), round(cy, 12), round(r, 12))
        if key not in circle_lookup:
            # int(x) > limit exactly when x >= limit + 1; a 16-gon over a smaller limit is
            # left to the exact total below
            estimate = None if max_input_vertices is None else _circle_vertex_count(r, mesh_cfg["size"])
            if estimate is not None and estimate >= max_input_vertices + 1:
                unit = doc.length_unit
                raise MeshLimitError(
                    "input_vertices", max_input_vertices, None,
                    f"the isolated circle at ({cx:g}, {cy:g}) {unit} of radius {r:g} {unit} alone needs "
                    f"4*pi*r/mesh.size = {estimate:.4g} loop vertices at mesh.size {mesh_cfg['size']:g} {unit}")
            circle_lookup[key] = Circle((cx, cy), r, n=max(16, int(2 * np.pi * r / (mesh_cfg["size"] / 2))))
        return circle_lookup[key]

    if regions is None:
        regions = resolve_regions(doc)
    min_area = _min_area(doc)
    exact_circles = {(rn): ex for rn, _m, _g, _s, ex in regions if ex}

    for name, material, geom, size, exact in regions:
        materials[name] = material
        if exact:
            circle = circle_for(*exact["center"], exact["r"])
            d.add_region(name, circle, size=size)
            count += circle.n
            continue
        parts = list(geom.geoms) if isinstance(geom, MultiPolygon) else [geom]
        for part in parts:
            if part.area < min_area:
                continue
            outer, holes = _rings(part)
            # holes that are exact circles of other shapes must use the same Circle object
            hole_objs = []
            for h in holes:
                hp = Polygon(h)
                match = None
                for rn, ex in exact_circles.items():
                    c = Point(*ex["center"])
                    if abs(hp.area - np.pi * ex["r"] ** 2) < 0.05 * np.pi * ex["r"] ** 2 and hp.contains(c):
                        match = circle_for(*ex["center"], ex["r"])
                        break
                hole_objs.append(match if match is not None else h)
            d.add_region(name, outer, holes=hole_objs, size=size)
            count += len(outer) + sum(h.n if isinstance(h, Circle) else len(h) for h in hole_objs)
    if max_input_vertices is not None and count > max_input_vertices:
        raise MeshLimitError("input_vertices", max_input_vertices, count)
    return d, box_sides(dom["xmin"], dom["xmax"], dom["ymin"], dom["ymax"]), materials, count
