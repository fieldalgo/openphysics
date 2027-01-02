# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Cross-checks of a resolved format 0.3 document, before anything is meshed.

One extent line per geometry component comes first; it says what the numbers mean, in the
component's ``length_unit`` and in metres, so a slip such as millimetres declared as metres
is visible before any warning. Then the scale checks the tagged element size makes possible
(rule 2.2), each at the component's path:

- ``E-MESH-ESTIMATE``: the estimated triangle count, N = 2A/h^2 over the domain plus the same
  for every shape, feature or mesh control with its own size, plus the radial grading where the kind reads it,
  exceeds ``mesh.element_count_limit``; the message names a ``length_unit`` that would give
  a sane count;
- ``W-GEOMETRY-SCALE``: N below 10; the millimetres-as-metres pattern (``length_unit`` m,
  every shape number a whole number, a diagonal above 10 m); for waveguide modes, a smallest
  feature outside 1e-3..1e3 vacuum wavelengths or a domain above 1e4 of them;
- ``W-GEOMETRY-GAP``: a very thin strip between two shapes of a 2D component (``thin_gaps``);
- ``W-CAVITY-SCALE``: cavity size times target frequency over c outside 0.1..100;
- ``I-SHAPE-CLIPPED``: a rectangle or trapezoid reaches outside the domain, which cuts it; ``W-REGION-COVERED``: a shape
  larger than the domain covers all of it, so that the background or an earlier shape has no part of it;
  ``I-REGION-COVERED``: the same of a rectangle of just the domain's size;
- ``W-DEPTH-RATIO``: depth over the in-plane diagonal outside 1e-6..1e6;
- ``W-TOP-IS-A-SIDE``: the sides of a stack of layers named where its ends may be meant, at the key that
  names them (``stack_sides``); acknowledged at the component;
- ``W-CELSIUS-AS-KELVIN``: an absolute temperature written in K or mK below 150 K while
  another one of the document is at least 250 K. A list of temperatures (a tagged array, a short
  list or a ``valid`` range) counts for the 250 K (a prescribed list element by element, a table's
  axis or ``valid`` range only when all its points are at or above 150 K), and gives one warning at its
  path, naming its elements below 150 K: a list of prescribed temperatures when any element is
  below 150 K, a table's temperature axis (``temperature`` of a k(T), sigma(T) or Seebeck table,
  and the ``valid.temperature`` ranges) only when every point is, so a cryogenic table that
  reaches room temperature stays silent. A list in degC or degF is not checked. A phase-change
  document has its kind's own rule (every such temperature below 150 K,
  ``phase_change2d.range_warnings``); this rule adds none at a path where that one warned;
- ``W-MESH-INPUT-UNUSED``: a mesh input without effect: ``mesh.grading`` in a document none of whose physics reads
  it, and the ``element_size`` of a segment or of a void that no meshed region touches (``unmeshed_sizes``);
- ``W-MATERIAL-PAIR``: properties of one material that no ordinary uniform material has together
  (``material_pairs``), such as a density of 7.85 kg/m^3 beside a Young's modulus of 200 GPa.

A geometry-level warning is acknowledged by ``accept`` on its block or component; a value's
warning by an annotated value. Errors cannot be acknowledged.
"""

from __future__ import annotations

import json
import math
from fractions import Fraction

from physmat import units
from physmat.units import Diagnostic, Suggestion

from .diagnostics import acknowledge

SPEED_OF_LIGHT = 299792458.0
MESH_INPUT_UNUSED = "W-MESH-INPUT-UNUSED"


def _g(x) -> str:
    text = format(float(x), ".6g")
    return text


def _about(n: float) -> str:
    """A count to two significant digits: ``about 490``, ``about 4.5e+08``."""
    if n >= 1e6:
        return f"{n:.2g}"
    if n >= 100:
        return str(int(round(n, 2 - len(str(int(n))))))
    return str(int(round(n))) if n >= 1 else _g(n)


class _Component:
    """What the checks need of one component, all lengths in metres."""

    def __init__(self, path, unit, dimension, extents_pm, depth, depth_written, shapes, background_size,
                 shape_numbers_pm, features=()):
        self.path, self.unit, self.dimension = path, unit, dimension
        self.extents_pm = extents_pm            # [(min_pm, max_pm), ...] per axis
        self.extents = [(_m(lo), _m(hi)) for lo, hi in extents_pm]
        self.depth, self.depth_written = depth, depth_written
        self.shapes = shapes                    # [(area_m2 or None, smallest side m or None, size m or None, name)]
        self.background_size = background_size
        self.shape_numbers_pm = shape_numbers_pm
        self.features = features

    @property
    def sides(self) -> list[float]:
        return [hi - lo for lo, hi in self.extents]

    @property
    def area(self) -> float:
        return self.sides[0] * self.sides[1]

    @property
    def diagonal(self) -> float:
        return math.sqrt(sum(s * s for s in self.sides))


def _m(k: int) -> float:
    return float(Fraction(k, 10 ** 12))


def _polygon_area(points) -> float:
    n = len(points)
    return abs(sum(points[i][0] * points[(i + 1) % n][1] - points[(i + 1) % n][0] * points[i][1]
                   for i in range(n))) / 2


def _flat(result) -> list[_Component]:
    tree, pm, si = result.tree, result.pm, result.si
    g, gs = tree["geometry"], si.get("geometry") or {}
    axes = [a for a in "xyz" if f"geometry.domain.{a}min" in pm and f"geometry.domain.{a}max" in pm]
    extents = [(pm[f"geometry.domain.{a}min"], pm[f"geometry.domain.{a}max"]) for a in axes]
    shapes, where = [], []
    for i, s in enumerate(gs.get("shapes") or []):
        if not isinstance(s, dict):
            continue
        size = s.get("element_size")
        t = s.get("type")
        area = side = None
        try:
            if t == "rect":
                area, side = s["w"] * s["h"], min(s["w"], s["h"])
            elif t == "circle":
                area, side = math.pi * s["r"] ** 2, 2 * s["r"]
            elif t == "polygon":
                pts = s["points"]
                area = _polygon_area(pts)
                side = min(max(p[0] for p in pts) - min(p[0] for p in pts), max(p[1] for p in pts) - min(p[1] for p in pts))
            elif t == "box":
                side = min(s[f"{a}max"] - s[f"{a}min"] for a in "xyz")
        except (KeyError, TypeError, IndexError, ValueError):
            pass
        shapes.append((area, side, size if isinstance(size, float) else None, s.get("name", f"shapes[{i}]")))
        where.append(["geometry", "shapes", i, "element_size"])
    background = (gs.get("background") or {}).get("element_size")
    numbers = [k for path, k in pm.items() if path.partition(".")[0] == "geometry"]
    dimension = "3d" if len(axes) == 3 else "2d"
    comp = _Component("geometry", gs.get("length_unit"), dimension, extents, gs.get("depth"), g.get("depth"),
                      shapes, background if isinstance(background, float) else None, numbers)
    # where each size of a flat block is written, for the estimate's refusal of one it cannot square
    comp.size_paths = {"background": ["geometry", "background", "element_size"], "shapes": where}
    return [comp]


def _version_1(result) -> list[_Component]:
    from .geometry_document import _feature_extent
    out = []
    model = result.geometry_model
    for cname, comp in model.components.items():
        path = f"geometry.components.{cname}"
        axes = [a for a in "xyz" if f"{a}min" in comp.domain]
        extents = [(comp.domain[f"{a}min"], comp.domain[f"{a}max"]) for a in axes]
        shapes = []
        for f in comp.features:
            d, area = f.data, None
            if f.type == "rect":
                area = _m(d["w"]) * _m(d["h"])
            elif f.type == "circle":
                area = math.pi * _m(d["r"]) ** 2
            elif f.type == "polygon":
                area = _polygon_area([(_m(x), _m(y)) for x, y in d["points"]])
            elif f.type == "trapezoid":
                area = (_m(d["w"]) + _m(d["w_top"])) / 2 * _m(d["h"])
            side = _feature_extent(f)
            shapes.append((area, None if side is None else _m(side),
                           None if f.mesh_size is None or f.material is None else _m(f.mesh_size), f.region))   # a void is not meshed
        bg = comp.background.get("mesh_size")
        numbers = [k for p, k in model.pm_values.items() if p.startswith(path + ".")
                   and ".element_size" not in p]
        out.append(_Component(path, comp.length_unit, comp.dimension, extents, comp.depth, comp.depth_written,
                              shapes, None if bg is None else _m(bg), numbers, comp.features))
    return out


def components(result) -> list[_Component]:
    """The geometry components of a resolved document (empty when its geometry did not resolve)."""
    g = result.tree.get("geometry") if isinstance(result.tree, dict) else None
    if not isinstance(g, dict) or not isinstance(result.si, dict):
        return []
    if "machine" in g or "frame" in g or "contact" in g or "mesh_file" in g:  # a machine block meshes its own polar grids, the others nothing
        return []
    if "version" in g:
        return _version_1(result) if result.geometry_model is not None else []
    try:
        return _flat(result)
    except (KeyError, TypeError):
        return []


def _quantity_values(result, name: str) -> list[tuple[str, object]]:
    return [(path, c) for path, c in result.conversions.items() if c.quantity == name]


def _mesh(result) -> dict:
    mesh = result.si.get("mesh") if isinstance(result.si, dict) else None
    return mesh if isinstance(mesh, dict) else {}


def reads_grading(kind) -> bool:
    """Whether ``kind`` grades its mesh by ``mesh.grading``: of the built-in kinds only em.modes2d. A kind
    of another provider may read it, so nothing is said about that one."""
    from . import providers, registry
    return kind.name == "em.modes2d" or registry._OWNERS.get(kind.name) != providers.BUILTIN


class _NoEstimate(Exception):
    """The estimate's arithmetic failed in doubles; ``diagnostic`` is the refusal."""

    def __init__(self, diagnostic: Diagnostic):
        super().__init__(diagnostic.message)
        self.diagnostic = diagnostic


def _shown(written) -> str:
    """An authored size for a refusal: at most ``SHOWN`` characters of it."""
    from .geometry_document import SHOWN
    text = written if isinstance(written, str) else json.dumps(written, default=str)
    return f'"{text}"' if len(text) <= SHOWN else f'"{text[:SHOWN]}"… ({len(text)} characters)'


def too_large(written) -> str:
    """The words for an authored element size no double can carry where it is needed."""
    written = written.get("value") if isinstance(written, dict) else written
    return f"{_shown(written)} is too large for the element count to be estimated"


def _count(result, area: float, size: float, path) -> float:
    """2 A / h^2 in doubles for the size written at ``path`` (the keys of a flat block's size, or
    the display path of a version 1 component, whose sizes are on the grid and are not quoted). A
    size whose square is 0.0 gives an infinite count, as a size whose square is subnormal always
    did; a size whose square overflows is refused at its own path, so the size named is the one
    that was squared."""
    try:
        return 2 * area / size ** 2
    except ZeroDivisionError:
        return math.inf
    except OverflowError:
        from .reader import display_path
        if isinstance(path, str):                           # a component whose sizes are not at one written key
            raise _NoEstimate(Diagnostic("E-DOMAIN", path, "an element size is too large for the element count to "
                                         "be estimated")) from None
        written = result.tree
        try:
            for key in path:
                written = written[key]
        except (KeyError, IndexError, TypeError):           # a size the tree does not hold as written
            raise _NoEstimate(Diagnostic("E-DOMAIN", "mesh", "an element size is too large for the element count to "
                                         "be estimated")) from None
        raise _NoEstimate(Diagnostic("E-DOMAIN", display_path(path), too_large(written))) from None


def estimate(result, comp: _Component) -> float | None:
    """The estimated triangle count of a 2D component, or None without an element size or where
    the arithmetic fails in doubles (``cross_checks`` gives that refusal)."""
    try:
        return _estimate(result, comp)
    except _NoEstimate:
        return None


def _estimate(result, comp: _Component) -> float | None:
    mesh = _mesh(result)
    h = mesh.get("element_size")
    if not isinstance(h, float) or comp.dimension == "3d" or len(comp.extents) < 2:
        return None
    paths = getattr(comp, "size_paths", None) or {}             # a flat block's; a version 1 size is on the grid
    at = ["mesh", "element_size"]
    if comp.background_size is not None and comp.background_size < h:
        h, at = comp.background_size, paths.get("background", comp.path)    # the smaller of the two is squared
    n = _count(result, comp.area, h, at)
    for i, (area, _side, size, _name) in enumerate(comp.shapes):
        if size is not None and area is not None:
            n += _count(result, area, size, paths["shapes"][i] if "shapes" in paths else comp.path)
    for i, control in enumerate(mesh.get("controls") or []):
        size = control.get("element_size") if isinstance(control, dict) else None
        if isinstance(size, float):
            select = control.get("select")
            areas = [a for a, _s, _h, name in comp.shapes if name == select and a is not None]
            n += _count(result, sum(areas) if areas else comp.area, size, ["mesh", "controls", i, "element_size"])
    grading = mesh.get("grading") if reads_grading(result.kind) else None        # a mesh that ignores it is not graded
    if isinstance(grading, dict) and all(isinstance(grading.get(k), float) for k in ("near", "far",
                                                                                      "refinement_distance")):
        a, far, d = grading["near"], grading["far"], grading["refinement_distance"]
        try:
            b = (far - a) / d
            if b == 0:
                disc = 2 * math.pi * d * d / (a * a)
            else:
                disc = 4 * math.pi * ((math.log(a + b * d) + a / (a + b * d)) - (math.log(a) + 1)) / (b * b)
            n += disc + 2 * max(comp.area - math.pi * d * d, 0.0) / far ** 2
        except (OverflowError, ZeroDivisionError, ValueError):
            # no key is named: with two extreme sizes the first one need not be the wrong one
            raise _NoEstimate(Diagnostic("E-DOMAIN", "mesh.grading", "near, far and refinement_distance are too far "
                                         "apart for the element count to be estimated")) from None
    return n


def _unit_factor(unit: str) -> Fraction:
    return Fraction(units.length_to_pm(1, unit).picometres, 10 ** 12)


def _better_unit(comp: _Component, n: float, limit: float) -> str | None:
    """A length_unit in which the same shape numbers give a count inside [10, limit]."""
    here = _unit_factor(comp.unit)
    best = None
    for unit in units.LENGTH_UNITS:
        ratio = float(_unit_factor(unit) / here)
        count = n * ratio * ratio
        if 10 <= count <= limit:
            score = abs(math.log10(count) - math.log10(math.sqrt(10 * limit)))
            if best is None or score < best[0]:
                best = (score, unit, count)
    return None if best is None else f"{best[1]} (about {_about(best[2])} triangles)"


def _shown_extent(result, comp: _Component) -> str:
    unit = comp.unit
    shown = (result.si.get("display_units") or {}).get("length") if isinstance(result.si, dict) else None
    shown = shown or unit
    factor = _unit_factor(shown)
    sides = " x ".join(f"{_g(Fraction(hi - lo, 10 ** 12) / factor)} {shown}" for lo, hi in comp.extents_pm)
    metres = " x ".join(f"{_g(s)} m" for s in comp.sides)
    return f"{sides} = {metres}"


#: planar kinds whose results are totals: their component is a surface, not a cross-section
_TOTAL_TYPES = frozenset({"flow.thin_film2d"})


def _totals(result) -> bool:
    entries = result.si.get("physics") if isinstance(result.si, dict) else None
    types = {e.get("type") for e in entries.values() if isinstance(e, dict)} if isinstance(entries, dict) else set()
    return bool(types) and types <= _TOTAL_TYPES


def _line(result, comp: _Component) -> str:
    head = f"{comp.path} (length_unit {comp.unit}" + (f", {comp.dimension}" if comp.path != "geometry" else "") + "): "
    parts = [_shown_extent(result, comp)]
    if comp.dimension == "2d":
        if comp.depth is None:
            parts.append("no depth (null): the gap is the film's thickness, forces are totals" if _totals(result) else "depth per metre (null)")
        else:
            written = comp.depth_written.get("value") if isinstance(comp.depth_written, dict) else comp.depth_written
            parts.append(f"depth {written} = {_g(comp.depth)} m")
    mesh, tree_mesh = _mesh(result), (result.tree.get("mesh") or {})
    counts = mesh.get("subdivision_count")
    n = estimate(result, comp)
    if n is not None:
        written = tree_mesh.get("element_size") if isinstance(tree_mesh, dict) else None
        written = written.get("value") if isinstance(written, dict) else written
        parts.append(f"element_size {written}, about {_about(n)} triangles")
    elif isinstance(counts, list) and counts:
        cells = math.prod(counts)
        shape = " x ".join(str(c) for c in counts)
        parts.append(f"subdivision_count {shape} = {2 * cells} triangles" if len(counts) == 2
                     else f"subdivision_count {shape} = {cells} cells")
    ratio = _cavity_ratio(result, comp)
    if ratio is not None:
        parts.append(f"cavity size x f/c = {_g(ratio)}")
    return head + "; ".join(parts)


def _boxes(result, comp: _Component) -> list[tuple]:
    """``(path, region name, material, type, (xmin, xmax, ymin, ymax) in pm, covers)`` of each 2D shape, in the document's
    order; the box is None for a shape other than a rectangle or trapezoid: a circle or a polygon cut by a symmetry side is
    how such a part is written. ``covers``: the shape holds the whole domain."""
    (x0, x1), (y0, y1) = comp.extents_pm
    corners, out = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)], []
    if comp.features or result.geometry_model is not None:
        shapes = [(f"{comp.path}.features[{i}]", f.name, f.material, f.type, f.data) for i, f in enumerate(comp.features)]
    else:
        def pm(i, s):
            at = f"geometry.shapes[{i}]."
            data = {k: result.pm[at + k] for k in ("x", "y", "w", "h", "cx", "cy", "r", "w_top") if at + k in result.pm}
            points = s.get("points")
            if isinstance(points, list):
                data["points"] = [[result.pm.get(f"{at}points[{j}][{k}]") for k in (0, 1)] for j in range(len(points))]
            return data
        shapes = [(f"geometry.shapes[{i}]", s.get("name"), s.get("material"), s.get("type"), pm(i, s))
                  for i, s in enumerate((result.si.get("geometry") or {}).get("shapes") or []) if isinstance(s, dict)]
    for path, name, material, kind, d in shapes:
        box, covers = None, False                                    # a missing number is the kind's to refuse
        if kind == "rect" and {"x", "y", "w", "h"} <= d.keys():
            box = (d["x"], d["x"] + d["w"], d["y"], d["y"] + d["h"])
            covers = all(box[0] <= x + 1 and x - 1 <= box[1] and box[2] <= y + 1 and y - 1 <= box[3] for x, y in corners)
        elif kind == "trapezoid" and {"cx", "y", "w", "w_top", "h"} <= d.keys():
            half = max(d["w"], d["w_top"]) / 2
            box = (d["cx"] - half, d["cx"] + half, d["y"], d["y"] + d["h"])
            covers = d["h"] > 0 and all(-1 <= y - d["y"] <= d["h"] + 1 and abs(x - d["cx"]) <= 1 + (
                d["w"] + (d["w_top"] - d["w"]) * (y - d["y"]) / d["h"]) / 2 for x, y in corners)
        elif kind == "circle" and {"cx", "cy", "r"} <= d.keys():
            covers = all((x - d["cx"]) ** 2 + (y - d["cy"]) ** 2 <= d["r"] ** 2 for x, y in corners)
        elif kind == "polygon" and d.get("points") and not any(None in q for q in d["points"]):
            covers = _polygon_covers([tuple(q) for q in d["points"]], corners)
        out.append((path, name, material, kind, box, covers))
    return out


def _polygon_covers(points, corners) -> bool:
    if not all(min(q[k] for q in points) <= c[k] + 1 and c[k] - 1 <= max(q[k] for q in points) for c in corners for k in (0, 1)):
        return False                                                 # most polygons: no geometry package is loaded
    from shapely.geometry import Polygon
    polygon = Polygon([(float(x), float(y)) for x, y in points])
    return polygon.is_valid and polygon.buffer(1.0).covers(Polygon([(float(x), float(y)) for x, y in corners]))


def _outside(result, comp: _Component) -> list[Diagnostic]:
    """``I-SHAPE-CLIPPED`` and ``W-REGION-COVERED`` of a 2D component."""
    if comp.dimension == "3d" or len(comp.extents_pm) != 2:
        return []
    boxes, out = _boxes(result, comp), []
    if result.geometry_model is not None:
        background = result.geometry_model.components[comp.path.removeprefix("geometry.components.")].background
    else:
        background = result.si["geometry"].get("background") or {}
    scale = _unit_factor(comp.unit)

    def shown(lo, hi):
        return f"{_g(Fraction(lo) / 10 ** 12 / scale)} to {_g(Fraction(hi) / 10 ** 12 / scale)} {comp.unit}"
    for i, (path, name, material, _kind, box, covers) in enumerate(boxes):
        beyond = [] if box is None else [
            (a, box[2 * k:2 * k + 2], comp.extents_pm[k]) for k, a in enumerate("xy")
            if box[2 * k] < comp.extents_pm[k][0] - 1 or box[2 * k + 1] > comp.extents_pm[k][1] + 1]
        # one wholly outside is left to the mesh step, which drops it with a warning (W-SHAPE-DROPPED)
        if beyond and any(box[2 * k] >= hi or box[2 * k + 1] <= lo for k, (lo, hi) in enumerate(comp.extents_pm)):
            continue
        where = " and ".join(f"{a} = {shown(*own)}, the domain {a} = {shown(*domain)}" for a, own, domain in beyond)
        lost = []
        if covers:
            lost = [f"'background' ({background['material']})"] if isinstance(background.get("material"), str) \
                and background["material"] != material else []
            lost += [f"{b[1]!r} ({b[2] if isinstance(b[2], str) else 'a hole'})" for b in boxes[:i] if b[2] != material]
        if lost:
            gone = f"nothing is left of {' and '.join(lost)}"
            if beyond or box is None:                                # a circle or polygon is never just the domain's size
                how = f"reaches outside the domain ({where}) and covers all of it" if beyond else "covers the whole domain"
                out.append(Diagnostic("W-REGION-COVERED", path, f"shape {name!r} {how}: {gone}. Check its size and the domain"))
            else:
                out.append(Diagnostic("I-REGION-COVERED", path, f"shape {name!r} is as large as the domain: {gone}"))
        elif beyond:
            out.append(Diagnostic("I-SHAPE-CLIPPED", path, (
                f"shape {name!r} reaches outside the domain, which cuts it: it has {where}")))
    return out


def _cavity_ratio(result, comp: _Component) -> float | None:
    if comp.dimension != "3d":
        return None
    found = [c.value for path, c in _quantity_values(result, "target_frequency") if path.startswith("physics.")]
    if not found:
        return None
    return max(comp.sides) * found[0] / SPEED_OF_LIGHT


def _accepted(result, path: str, d: Diagnostic) -> Diagnostic:
    reason = (result.accepts.get(path) or {}).get(d.code)
    return acknowledge(d, reason) if reason is not None and d.severity != "error" else d


def _acts_on_an_edge(doc, comp, name) -> bool:
    """Whether the size of the void ``name`` ("background" too) of a 2D component acts on the mesh: a void has no triangles,
    and its size is that of its edge with a meshed region (``geometry_engine._void_edge_sizes``)."""
    from .diagnostics import CodedError
    from .geometry_document import GeometryError
    from .thermal_regions import _sizes_a_mesh, handoff_03
    if comp.dimension == "3d":
        return False
    try:
        rc = handoff_03(doc).complex()
        return _sizes_a_mesh(rc, rc.select(name)[1])
    except (CodedError, GeometryError, ValueError):
        return True                                                      # not known: nothing is claimed


def unmeshed_sizes(result, doc) -> list[Diagnostic]:
    """The ``element_size`` that a version 1 component gives to what neither is meshed nor has an edge that is."""
    model = result.geometry_model if components(result) else None
    out = []
    for name, comp in (model.components.items() if model is not None else ()):
        at = f"geometry.components.{name}"
        around = "to refine the mesh around it, give a mesh.controls entry with near, far and refinement_distance"
        for i, f in enumerate(comp.features):
            if f.mesh_size is not None and (f.type == "segment" or f.material is None and not _acts_on_an_edge(doc, comp, f.name)):
                what = "a segment, which has no area to mesh" if f.type == "segment" else (
                    "void, which is not meshed" if comp.dimension == "3d" else "void and no meshed region touches it")
                out.append(Diagnostic(MESH_INPUT_UNUSED, f"{at}.features[{i}].element_size",
                                      f"{f.name!r} is {what}, so its element_size has no effect; remove it, or {around}"))
        if comp.background.get("mesh_size") is not None and comp.background.get("material", "") is None \
                and not _acts_on_an_edge(doc, comp, "background"):
            out.append(Diagnostic(MESH_INPUT_UNUSED, f"{at}.background.element_size",
                                  "the background is void, which is not meshed, so its element_size has no effect; remove it"))
    return out


def cross_checks(result, doc) -> None:
    """Append the extent lines (``result.extent``) and the cross-check diagnostics."""
    found: list[Diagnostic] = []
    comps = components(result)
    result.extent = [_line(result, c) for c in comps]
    mesh = _mesh(result)
    limit = mesh.get("element_count_limit", 600000)
    wavelengths = [c.value for path, c in _quantity_values(result, "vacuum_wavelength") if path.startswith("physics.")]
    for comp in comps:
        if len(comp.extents) < 2:
            continue
        try:
            n = _estimate(result, comp)
        except _NoEstimate as refused:
            if refused.diagnostic not in tuple(result.diagnostics):     # the kind may have refused the same size
                found.append(refused.diagnostic)
            n = None
        if n is not None:
            result.estimates[comp.path] = n
            if n > limit:
                better = _better_unit(comp, n, limit)
                found.append(Diagnostic("E-MESH-ESTIMATE", comp.path, (
                    f"about {_about(n)} triangles from the element sizes and the extent in length_unit {comp.unit}; "
                    f"the limit is {limit} (mesh.element_count_limit). "
                    + (f"Written in {better}." if better else "Check length_unit and the element sizes."))))
            elif n < 10:
                found.append(Diagnostic("W-GEOMETRY-SCALE", comp.path, (
                    f"about {_about(n)} triangles: the element size is not small against the extent in length_unit "
                    f"{comp.unit}; check length_unit")))
        if comp.unit == "m" and comp.diagonal > 10 and comp.shape_numbers_pm \
                and all(k % 10 ** 12 == 0 for k in comp.shape_numbers_pm):
            found.append(Diagnostic("W-GEOMETRY-SCALE", comp.path, (
                f"every shape number is a whole number of metres and the diagonal is {_g(comp.diagonal)} m: "
                "millimetres written with length_unit m? Check length_unit")))
        if wavelengths and comp.dimension != "3d":
            lam = min(wavelengths)
            sides = [s for _a, s, _h, _n in comp.shapes if s] or comp.sides[:2]
            small, big = min(sides) / lam, max(comp.sides[:2]) / lam
            if not 1e-3 <= small <= 1e3 or big > 1e4:
                found.append(Diagnostic("W-GEOMETRY-SCALE", comp.path, (
                    f"the smallest feature is {_g(small)} and the domain {_g(big)} vacuum wavelengths "
                    f"({_g(lam)} m); check length_unit")))
        for d in _outside(result, comp):                                 # accept stands on the component
            result.diagnostics.append(_accepted(result, comp.path, d))
        ratio = _cavity_ratio(result, comp)
        if ratio is not None and not 0.1 <= ratio <= 100:
            found.append(Diagnostic("W-CAVITY-SCALE", comp.path, (
                f"cavity size x target frequency / c = {_g(ratio)}, outside 0.1..100: check length_unit and the "
                "target frequency")))
        if comp.dimension == "2d" and comp.depth is not None and comp.diagonal > 0:
            ratio = comp.depth / math.sqrt(comp.sides[0] ** 2 + comp.sides[1] ** 2)
            if not 1e-6 <= ratio <= 1e6:
                found.append(Diagnostic("W-DEPTH-RATIO", f"{comp.path}.depth", (
                    f"depth over the in-plane diagonal is {_g(ratio)}, outside 1e-6..1e6; check the depth's unit")))
    found += _celsius_as_kelvin(result)
    if mesh.get("grading") and not reads_grading(result.kind) and not result.diagnostics.errors:
        found.append(Diagnostic(MESH_INPUT_UNUSED, "mesh.grading", (
            "no physics of this document reads mesh.grading (em.modes2d does), so the mesh is not graded; remove it. "
            "To refine, use mesh.controls of a version 1 geometry block or a smaller element_size")))
    if not result.diagnostics.errors:
        found += unmeshed_sizes(result, doc)
    from . import material_pairs, selection_void, thin_gaps
    found += thin_gaps.check(doc)
    for d, reason in material_pairs.check(result):
        result.diagnostics.append(acknowledge(d, reason) if reason else d)
    for d in selection_void.check(result):
        owner = d.path.split(".selections.")[0].split(".boundary_tags[")[0]          # accept stands on the component
        result.diagnostics.append(_accepted(result, owner, d))
    for d in found:
        owner = d.path[:-len(".depth")] if d.path.endswith(".depth") else d.path
        d = _accepted(result, owner, d)
        if d.path.endswith(".value"):
            d = _accepted(result, d.path[:-len(".value")], d)
        result.diagnostics.append(d)
    if result.geometry_model is not None and isinstance(result.tree, dict):
        from .stack_sides import side_warnings
        for owner, d in side_warnings(result.geometry_model, result.tree.get("physics")):
            result.diagnostics.append(_accepted(result, owner, d))


def celsius_as_kelvin(result) -> list[Diagnostic]:
    """``W-CELSIUS-AS-KELVIN`` of a whole document, each with the reason of an ``accept`` beside its value."""
    return [_accepted(result, d.path.removesuffix(".value"), _accepted(result, d.path, d))
            for d in _celsius_as_kelvin(result)]


def _kind_owned_celsius(result) -> set:
    """Paths where a phase-change kind gave its own ``W-CELSIUS-AS-KELVIN`` (below 150 K, whatever the other
    temperatures are): the document-wide rule adds none there, so that each path has one. Other kinds keep the rule
    as it is."""
    from .phase_change2d import PHASE_CHANGE_KINDS
    physics = result.tree.get("physics") if isinstance(result.tree, dict) else None
    types = {p.get("type") for p in physics.values() if isinstance(p, dict)} if isinstance(physics, dict) else set()
    if not types or not types <= set(PHASE_CHANGE_KINDS):
        return set()
    return {d.path for d in result.diagnostics if d.code == "W-CELSIUS-AS-KELVIN"}


#: the quantity of the lists checked element by element (``prescribed_temperature.*``); every other list of absolute
#: temperatures is a table's temperature axis, checked as a whole
_PRESCRIBED_LISTS = ("prescribed_temperature",)
_CELSIUS_BELOW, _ROOM_FROM = 150, 250


def _celsius_as_kelvin(result) -> list[Diagnostic]:
    temps = [(path, c) for path, c in result.conversions.items()
             if c.value is not None and units.quantity(c.quantity).unit == "K"
             and units.quantity(c.quantity).kind == "absolute"]
    lists = list(getattr(result, "temperature_lists", {}).items())
    elements = [v for _p, t in lists for v in _evidence(t)]
    if not any(v >= _ROOM_FROM for v in [c.value for _p, c in temps] + elements):
        return []
    owned = _kind_owned_celsius(result)
    out = []
    for path, c in temps:
        if c.unit_text in ("K", "mK") and c.value < _CELSIUS_BELOW and path not in owned:
            hint = f"{c.number_text} degC"
            out.append(Diagnostic("W-CELSIUS-AS-KELVIN", path, (
                f"{c.number_text} {c.unit_text} is {_g(c.value)} K, while another temperature of this document is "
                "at least 250 K: a Celsius value written in K?"),
                suggestions=(Suggestion(hint, c.value, units.convert(hint, c.quantity).value, "K"),)))
    for path, t in lists:
        if path in owned:
            continue
        out += _celsius_list(path, t)
    return out


def _evidence(t) -> list:
    """The values of a list that count for "another temperature of at least 250 K": each element of a prescribed
    list; the points of a table axis or valid range only when all of them are at or above 150 K (a table that reaches
    down to 4 K is no evidence that a 77 K value is a slip)."""
    values = [c.value for _label, c in t.elements if c.value is not None]
    if t.quantity in _PRESCRIBED_LISTS:
        return values
    return values if values and all(v >= _CELSIUS_BELOW for v in values) else []


def _low(c) -> bool:
    return c.unit_text in ("K", "mK") and c.value is not None and c.value < _CELSIUS_BELOW


def _celsius_list(path: str, t) -> list[Diagnostic]:
    """One warning for a list of temperatures: a prescribed list with any element below 150 K in K or mK, an axis
    with every point so."""
    low = [(label, c) for label, c in t.elements if _low(c)]
    axis = t.quantity not in _PRESCRIBED_LISTS
    if not low or (axis and len(low) != len(t.elements)):
        return []
    named = ", ".join(f"{label} = {c.number_text} {c.unit_text}" for label, c in low)
    if axis:
        head = f"every point of this temperature axis is below 150 K ({named})"
    else:
        head = f"{len(low)} of the {len(t.elements)} values are below 150 K ({named})"
    return [Diagnostic("W-CELSIUS-AS-KELVIN", path, (
        f"{head}, while another temperature of this document is at least 250 K: a list in degC written in K? "
        "If degC is meant, write the list in degC."),
        suggestions=() if any(c.unit_text == "mK" for _label, c in low) else _in_celsius(t))]


def _in_celsius(t) -> tuple[Suggestion, ...]:
    """The list as written with its numbers read in degC: a tagged array's unit becomes degC; in a short list or a
    range each element written in K or mK keeps its number with degC."""
    elements = iter(c for _label, c in t.elements)

    def walk(node):
        if isinstance(node, (list, tuple)):
            return [walk(x) for x in node]
        return json.loads(next(elements).number_text)

    if isinstance(t.written, dict):
        return (Suggestion({"unit": "degC", "values": walk(t.written["values"])}, None, None, "K"),)
    out = []
    for v in t.written:
        c = None if v is None else next(elements)
        out.append(v if c is None or c.unit_text not in ("K", "mK") else f"{c.number_text} degC")
    return (Suggestion(out, None, None, "K"),)
