# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The mesh of one sector of a wheel from a document: a 2D footprint extruded in layers, with two cut faces that match.

Seen from the rotation axis the solid must fill 360/N degrees between two planes through the axis. The cut is found from
the geometry, not named: ``cut_low`` is where the solid starts in the sense of the rotation axis, ``cut_high`` where it
ends. Both cut edges of the footprint get each other's division points until they agree, the nodes of the high one are the
turned nodes of the low one, and the footprint's nodes are numbered by their distance from the axis, so that the diagonals
of the extruded prisms agree as well.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from fractions import Fraction

import numpy as np

from .diagnostics import DocumentError

CUT = ("cut_low", "cut_high")
#: the name of the tip that is closed by hand, and the angle below which a sector on the axis has one (twice the mesher's least angle)
TIP, SHARP = "cut_tip", math.radians(56)
#: a cut plane may be off by this many radians, about the rounding of coordinates given with seven digits
ANGLE = 1e-6
#: the cut edges agree when their points differ by less than this part of the outer radius, as the corners of typed coordinates do
AGREE = ANGLE
#: division points of the two edges closer than this part of the element size are one point
TWINS = 1e-3
#: more rounds of exchanging points than any sector tried has needed (three)
ROUNDS = 12
#: pm per unit of the 2D mesher (micrometres) and that unit in metres
UNIT_PM, UNIT = 10 ** 6, 1e-6


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


@dataclass
class Cut:
    """The cut planes about ``axis`` (in the mesher's unit): ``angle``, the direction of the low one in radians, seen along the rotation axis, the
    ``count`` of sectors and ``sense`` (+1 or -1 about z). ``pieces``: {"low" | "high": [(curve, lowest radius, highest radius)]}."""

    angle: float
    count: int
    sense: int
    axis: np.ndarray
    pieces: dict | None = None

    def direction(self, side):
        a = self.sense * (self.angle + (2 * math.pi / self.count if side == "high" else 0.0))
        return np.array([math.cos(a), math.sin(a)])

    def outward(self, side):
        """The unit normal of a cut plane that points out of the sector."""
        x, y = self.direction(side)
        return (self.sense if side == "low" else -self.sense) * np.array([y, -x])


def sense_of(rotation_axis, path) -> int:
    x, y, z = (float(v) for v in rotation_axis)
    size = math.hypot(x, y, z)
    if not (math.isfinite(size) and size > 0):
        _refuse("the direction is zero; give [0, 0, 1] or [0, 0, -1]", path, "E-DOMAIN")
    if math.hypot(x, y) > 1e-9 * size:
        _refuse("an extruded sector stands on its x-y footprint, so the axis is [0, 0, 1] or [0, 0, -1]", path)
    return 1 if z > 0 else -1


def solid_columns(rc, stack) -> list:
    """For every cell of the footprint its material in each layer, or None where no layer has one."""
    names = stack.table_for(sorted({c.region for c in rc.cells if not c.void}))
    out = []
    for c in rc.cells:
        column = None if c.void else tuple(None if n is None else stack.materials[n] for n in names[c.region])
        out.append(None if column is None or not any(m is not None for m in column) else column)
    return out


def _outline(rc, columns, axis):
    """[(curve, points about the axis in the mesher's unit, solid on the left, solid on the right)] of the curves with solid on one side."""
    out = []
    for k in rc.curves:
        left, right = (None if c is None else columns[c] for c in (k.left, k.right))
        if (left is None) == (right is None):
            continue
        out.append((k, _points(rc, k) - axis, left, right))
    return out


def _points(rc, curve):
    """The ends of a straight curve, or 65 points along an arc, in the mesher's unit."""
    ends = np.array([[float(v.approx()) / UNIT_PM for v in rc.vertices[n]] for n in (curve.a, curve.b)])
    if curve.kind == "line":
        return ends
    centre = np.array([float(v) / UNIT_PM for v in curve.params["center"]])
    start, stop = (math.atan2(y, x) for x, y in ends - centre)
    sweep = 2 * math.pi if curve.kind == "circle" else (stop - start) % (2 * math.pi)
    t = start + sweep * np.linspace(0, 1, 65)
    return centre + math.sqrt(curve.params["r2"]) / UNIT_PM * np.column_stack([np.cos(t), np.sin(t)])


def _turned(angle, reference):
    """``angle`` minus ``reference`` in [-pi, pi)."""
    return (angle - reference + math.pi) % (2 * math.pi) - math.pi


def find_cut(rc, stack, comp, axis, count, sense, path) -> Cut:
    """The two planes through the axis, 360/N degrees apart, that enclose the solid of the footprint; refusals name ``physics.<name>.sector_count``."""
    where, pitch = f"{path}.sector_count", 2 * math.pi / count
    outline = _outline(rc, solid_columns(rc, stack), axis)
    if not outline:
        _refuse("the footprint has no solid", f"geometry.components.{rc.component}")
    radius = max(float(np.hypot(*p.T).max()) for _k, p, _l, _r in outline)
    near, angles, radial = 1e-9 * radius, [], {"low": [], "high": []}
    for curve, points, left, _right in outline:
        r = np.hypot(*points.T)
        theta = sense * np.arctan2(points[:, 1], points[:, 0])
        angles += theta[r > near].tolist()
        # Crumbs of the rounding of the coordinates have no direction worth reading.
        if curve.kind != "line" or np.hypot(*(points[1] - points[0])) < 1e-4 * radius:
            continue
        through = r.min() > near and abs(abs(_turned(theta[0], theta[1])) - math.pi) <= ANGLE
        if not through and r.min() > near and abs(_turned(theta[0], theta[1])) > ANGLE:
            continue
        for end in (0, 1) if through else (int(np.argmax(r)),):
            outward = end == 1                                  # the curve runs away from the axis towards this end
            side = "low" if (left is not None) == (outward == (sense > 0)) else "high"
            radial[side].append((float(theta[end]), 0.0 if through else float(r.min()), float(r[end])))
    angles = np.array(angles)

    def fits(start):
        return ((angles - start + ANGLE) % (2 * math.pi)).max() <= pitch + 2 * ANGLE
    for start, _r0, _r1 in sorted(radial["low"], key=lambda row: -row[2]):
        if fits(start) and any(abs(_turned(t, start + pitch)) <= ANGLE for t, *_r in radial["high"]):
            return Cut(start, count, sense, axis)
    _explain(comp, axis, outline, angles, radial, count, sense, pitch, where)


def _trimmed(footprint, cut, reach, tip=0.0):
    """The footprint with everything beyond the cut planes taken away along one straight line for each, and with ``tip`` also what lies nearer to the
    axis than a straight line across the sector at that radius.

    A point of the document lies on the 1 pm grid and not on a slanted plane, so two features that end there would leave a crack of that width.
    Their points at a plane are moved out by about twice what they miss it by, and a void past each plane then cuts all of them alike."""
    axis = cut.axis * UNIT_PM

    def side_of(point):
        p = np.asarray(point, dtype=float) - axis
        for side in ("low", "high"):
            along, off = float(p @ cut.direction(side)), float(p @ cut.outward(side))
            if along > 0 and abs(off) <= 2 * ANGLE * along:
                return side, along, off
        return None

    def points_of(data):
        if "points" in data:
            return data["points"]
        # An arc ends exactly on its circle, so on a slanted plane it cannot end at all.
        return [data["start"]] + [row["line"] for row in data["segments"] if "line" in row] if "segments" in data else []
    missed = [abs(found[2]) for f in footprint.features for found in map(side_of, points_of(f.data)) if found]
    out = 2 * max(missed, default=0.0) + 10

    def moved(point):
        found = side_of(point)
        if found is None:
            return point
        side, along, _off = found
        return tuple(int(round(v)) for v in axis + along * cut.direction(side) + out * cut.outward(side))
    features = []
    for f in footprint.features:
        data = dict(f.data)
        if "points" in data:
            data["points"] = [moved(p) for p in data["points"]]
        elif "segments" in data:
            data["start"] = moved(data["start"])
            data["segments"] = [{**row, "line": moved(row["line"])} if "line" in row else row for row in data["segments"]]
        features.append(replace(f, data=data))
    far = 4 * reach * UNIT_PM
    for side, name in zip(("low", "high"), CUT):
        u, n = cut.direction(side), cut.outward(side)
        corners = [tuple(int(round(v)) for v in axis + a * far * u + b * far * n) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
        features.append(type(features[0])(name, name, name, "polygon", None, None, {"points": corners, "edges": ["cut", "e2", "e3", "e4"]}))
    if tip:
        ends = [axis + tip * UNIT_PM * cut.direction(side) + 0.1 * tip * UNIT_PM * cut.outward(side) for side in ("high", "low")]
        behind = -tip * UNIT_PM * (cut.direction("low") + cut.direction("high")) if cut.count > 2 else 0.0
        corners = [tuple(int(round(v)) for v in p) for p in (ends[0], axis + behind, ends[1])]
        features.append(type(features[0])(TIP, TIP, TIP, "polygon", None, None, {"points": corners, "edges": ["e1", "e2", "across"]}))
    return replace(footprint, features=features)


def _tip_radius(rc, cut, size):
    """``(radius, region name)`` of the tip to mesh by hand, or (0, None): a sector that runs to the axis with an angle below ``SHARP``.

    The 2D mesher divides the legs of a sharp corner by a rule of its own that begins anew with every point put on them, so the two legs
    would never agree. Without the tip there is no sharp corner."""
    pitch = 2 * math.pi / cut.count
    first = cut.pieces["low"][0]
    if pitch >= SHARP or first[1] > 1e-9 * cut.pieces["low"][-1][2]:
        return 0.0, None
    curve = rc.curves[first[0]]
    region = next(rc.cells[c].region for c in (curve.left, curve.right) if c is not None and not rc.cells[c].void)
    on_cut = {index for rows in cut.pieces.values() for index, *_r in rows}
    others = [min(r1 for rows in cut.pieces.values() for _i, _r0, r1 in rows)]
    for k in rc.curves:
        if k.index not in on_cut and not (rc.is_exterior(k.left) and rc.is_exterior(k.right)):
            others.append(_nearest(rc, k, cut.axis))
    return min(size / UNIT / pitch, 0.5 * min(others)), region


def _nearest(rc, curve, axis) -> float:
    """The least distance of a curve from the axis, sampled on arcs."""
    points = _points(rc, curve) - axis
    if len(points) > 2:
        return float(np.hypot(*points.T).min())
    d = points[1] - points[0]
    t = min(max(-float(points[0] @ d) / float(d @ d), 0.0), 1.0)
    return float(np.hypot(*(points[0] + t * d)))


def _nearest_miss(comp, axis, outline, start, pitch, sense) -> str:
    """Of the straight edges with one end on a cut plane, the one whose other end misses it least, as words with that corner."""
    scale, best = float(Fraction(UNIT_PM) / comp.pm_per_unit), None
    for curve, points, _left, _right in outline:
        if curve.kind != "line":
            continue
        for plane in (start, start + pitch):
            u = np.array([math.cos(plane), sense * math.sin(plane)])
            along, off = points @ u, np.abs(points[:, 0] * u[1] - points[:, 1] * u[0])
            for here, there in ((0, 1), (1, 0)):
                if along.min() > 0 and off[here] <= 2 * ANGLE * along[here] and off[there] > 2 * ANGLE * along[there] and (
                        best is None or off[there] < best[0]):
                    best = float(off[there]), points[there] + axis
    if best is None:
        return ""
    x, y = best[1] * scale
    return f". The corner [{x:.10g}, {y:.10g}] {comp.length_unit} misses such a plane by {best[0] * scale:.3g} {comp.length_unit}"


def _explain(comp, axis, outline, angles, radial, count, sense, pitch, where):
    """Say why no pair of planes 360/N apart encloses the solid."""
    ordered = np.sort(angles % (2 * math.pi))
    gaps = np.diff(np.r_[ordered, ordered[0] + 2 * math.pi])
    at = int(np.argmax(gaps))
    span, start = 2 * math.pi - float(gaps[at]), float(ordered[(at + 1) % len(ordered)])
    wanted = f"one of {count} sectors fills 360/{count} = {360 / count:.9g} degrees"
    pairs = [low for low, *_r in radial["low"] if any(abs(_turned(high, low + pitch)) <= ANGLE for high, *_q in radial["high"])]
    if pairs:
        _refuse(f"the solid reaches over a cut plane: seen from the axis it fills {math.degrees(span):.6g} degrees, and two of its edges are 360/{count} degrees "
                "apart. A sector that leans over its cut, such as a curved blade, needs curved cut faces, which an extruded sector does not have; "
                "solve it from Python on a mesh of your own (galerkin.cyclic_symmetry3d)", where)
    if abs(span - pitch) <= ANGLE:
        _refuse("the solid touches a cut plane only at points: both planes, at the start and at the end of the sector, must hold a straight edge "
                f"of the footprint, where the next sector joins{_nearest_miss(comp, axis, outline, start, pitch, sense)}", where)
    lows = [(r1, t) for t, _r0, r1 in radial["low"] if abs(_turned(t, start)) <= ANGLE]
    advice = ""
    if lows:
        scale = float(Fraction(UNIT_PM) / comp.pm_per_unit)
        r1, t = max(lows)
        reach = {r1, min(r0 for a, r0, _r1 in radial["low"] if abs(_turned(a, start)) <= ANGLE)}
        points = []
        for r in sorted(reach):
            if r > 0:
                a = sense * (t + pitch)
                points.append(f"[{(axis[0] + r * math.cos(a)) * scale:.10g}, {(axis[1] + r * math.sin(a)) * scale:.10g}]")
        advice = f". With this start its last edge would hold {' and '.join(points)} {comp.length_unit}"
    _refuse(f"seen from the axis the solid fills {math.degrees(span):.9g} degrees, but {wanted}{advice}. Check sector_count, position and the "
            "digits of the coordinates: the angle must fit to 0.00006 degrees", where)


def _read_pieces(rc, stack, comp, cut, where):
    """Fill ``cut.pieces`` from the trimmed footprint, and refuse cut faces whose solid, by radius and layer, is not the same on both sides."""
    columns = solid_columns(rc, stack)
    cut.pieces, solid = {}, {}
    for side, name in zip(("low", "high"), CUT):
        rows = []
        for curve, points, left, right in _outline(rc, columns, cut.axis):
            if f"{name}.cut" in curve.provenance:
                r = np.sort(points @ cut.direction(side))
                rows.append((float(r[0]), float(r[1]), curve.index, left if left is not None else right))
        rows.sort()
        cut.pieces[side], solid[side] = [(i, r0, r1) for r0, r1, i, _c in rows], [(r0, r1, c) for r0, r1, _i, c in rows]
    every = np.unique([v for rows in solid.values() for r0, r1, _c in rows for v in (r0, r1)])
    edges = every[np.r_[True, np.diff(every) > 2 * ANGLE * every[-1]]]
    scale = float(Fraction(UNIT_PM) / comp.pm_per_unit)

    def at(rows, r):
        return next((c for r0, r1, c in rows if r0 <= r <= r1), None)
    for a, b in zip(edges[:-1], edges[1:]):
        here, there = at(solid["low"], (a + b) / 2), at(solid["high"], (a + b) / 2)
        if here != there:
            said = ["nothing" if c is None else "/".join("void" if m is None else str(m) for m in c) for c in (here, there)]
            _refuse(f"the two cut faces differ from {a * scale:.6g} to {b * scale:.6g} {comp.length_unit} from the axis: {said[0]} at the start of the sector and "
                    f"{said[1]} at its end (layers from below). Every sector joins the next, so both must be alike", where)


def _cut_radii(rc, mesh, cut, side):
    """The nodes of the mesh on one cut plane by radius: (radii, node numbers)."""
    edges = rc.curve_edges(mesh)
    nodes = np.unique(np.concatenate([edges[index].reshape(-1) for index, _r0, _r1 in cut.pieces[side]]))
    r = (mesh.nodes[nodes] - cut.axis) @ cut.direction(side)
    order = np.argsort(r)
    return r[order], nodes[order]


def sector_footprint(model, comp, position, count, sense, path):
    """``(layer stack, region complex of the trimmed footprint, Cut)``: the checks of a sector's geometry that need no mesh."""
    from .geometry_document import GeometryError, layer_stack
    from .geometry_engine import evaluate_component
    axis = np.asarray(position[:2], dtype=float) / UNIT
    try:
        stack = layer_stack(model, comp.name)
        footprint = model.components[stack.footprint]
        taken = next((x.id for x in footprint.features if x.id in (*CUT, TIP)), None)
        if taken is not None:
            _refuse(f"{taken!r} is a name of the sector's own cut; give the feature another", f"geometry.components.{stack.footprint}.features")
        whole = evaluate_component(footprint)
        cut = find_cut(whole, stack, comp, axis, count, sense, path)
        reach = max(float(np.hypot(*p.T).max()) for _k, p, _l, _r in _outline(whole, solid_columns(whole, stack), axis))
        rc = evaluate_component(_trimmed(footprint, cut, reach))
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path or f"geometry.components.{comp.name}", code=exc.code) from None
    _read_pieces(rc, stack, comp, cut, f"{path}.sector_count")
    return stack, rc, cut


def _apart(radii, corners, gap):
    """The radii without twins closer than ``gap``: a corner of the footprint stands for the twins about it, else the first of them."""
    out = []
    for r in np.sort(radii):
        corner = corners[np.argmin(np.abs(corners - r))]
        r = corner if abs(corner - r) <= gap else r
        if not out or r - out[-1] > gap:
            out.append(float(r))
    return np.array(out)


def _close_tip(mesh, cut, edges, region):
    """The mesh with triangles from the axis to the ``edges`` across its missing tip."""
    nodes = np.vstack([mesh.nodes, cut.axis])
    top, gone = len(mesh.nodes), {tuple(sorted(e)) for e in edges.tolist()}
    a, b = edges.T
    turn = np.cross(np.column_stack([nodes[a] - cut.axis, np.zeros(len(a))]), np.column_stack([nodes[b] - cut.axis, np.zeros(len(a))]))[:, 2]
    fan = np.column_stack([np.full(len(a), top), np.where(turn > 0, a, b), np.where(turn > 0, b, a)])
    names = list(mesh.region_names) + ([] if region in mesh.region_names else [region])
    ends, times = np.unique(edges, return_counts=True)
    legs = np.array([(top, n) for n in ends[times == 1]])
    sides = {}
    for name, old in mesh.boundary_edges.items():
        kept = np.array([e for e in old.tolist() if tuple(sorted(e)) not in gone], dtype=int).reshape(-1, 2)
        if len(kept):
            sides[name] = kept
    sides["outer"] = np.vstack([sides["outer"], legs]) if "outer" in sides else legs
    return replace(mesh, nodes=nodes, triangles=np.vstack([mesh.triangles, fan]), region_names=names,
                   regions=np.r_[mesh.regions, np.full(len(fan), names.index(region))], boundary_edges=sides,
                   boundary_nodes={name: np.unique(e) for name, e in sides.items()})


def footprint_mesh(rc, cut, size, tip=None):
    """The ``meshine.TriMesh`` (in the mesher's unit) of a sector's footprint, numbered by radius, with cut edges that match."""
    import meshine

    from .mesh_limits import MESH_ORDER
    points, reach = {}, max(r1 for rows in cut.pieces.values() for _i, _r0, r1 in rows)
    corners = np.array([v for rows in cut.pieces.values() for _i, r0, r1 in rows for v in (r0, r1)])
    for _round in range(ROUNDS):
        domain, namer, _materials = rc.to_domain(size / UNIT, unit_pm=UNIT_PM, line_points=points)
        try:
            mesh = meshine.generate(domain, namer, candidate_order=MESH_ORDER)
        except (meshine.MeshInputError, meshine.MeshingError) as exc:
            _refuse(f"the footprint could not be meshed at this element size ({exc}); try another", "mesh.element_size")
        low, high = (_cut_radii(rc, mesh, cut, side) for side in ("low", "high"))
        if len(low[0]) == len(high[0]) and np.abs(low[0] - high[0]).max() <= AGREE * reach:
            if tip is not None:
                across = rc.provenance_edges(mesh)[f"{TIP}.across"]
                mesh = _close_tip(mesh, cut, across, tip)
                low, high = ((np.r_[0.0, r], np.r_[len(mesh.nodes) - 1, n]) for r, n in (low, high))
            return _numbered(mesh, cut, low, high)
        every = _apart(np.r_[low[0], high[0]], corners, TWINS * size / UNIT)
        points = {}
        for side in ("low", "high"):
            u = cut.direction(side)
            for index, r0, r1 in cut.pieces[side]:
                inside = every[(every > r0 + TWINS * size / UNIT) & (every < r1 - TWINS * size / UNIT)]
                start = rc._handoff["poly"][index][0]
                points[index] = sorted((tuple(cut.axis + r * u) for r in inside), key=lambda p: math.dist(p, start))
    _refuse(f"the two cut edges did not get the same division in {ROUNDS} rounds; try another element size", "mesh.element_size")


def _numbered(mesh, cut, low, high):
    """The mesh with the high cut nodes at the turned low ones and the nodes ordered by radius."""
    a = cut.sense * 2 * math.pi / cut.count
    turn = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    nodes = np.array(mesh.nodes, dtype=float)
    apart = low[1] != high[1]                                   # a node on the axis is on both
    nodes[high[1][apart]] = cut.axis + (nodes[low[1][apart]] - cut.axis) @ turn.T
    r = np.hypot(*(nodes - cut.axis).T)
    r[high[1]] = r[low[1]]
    order = np.lexsort((np.arange(len(r)), r))
    new = np.empty_like(order)
    new[order] = np.arange(len(r))
    return replace(mesh, nodes=nodes[order], triangles=new[mesh.triangles],
                   boundary_edges={k: new[v] for k, v in mesh.boundary_edges.items()},
                   boundary_nodes={k: np.sort(new[v]) for k, v in mesh.boundary_nodes.items()},
                   interfaces={k: new[v] for k, v in mesh.interfaces.items()})


def sector_mesh(model, comp, size, position, count, sense, path, limit=None):
    """``(galerkin.Mesh3D in metres, Cut)`` of the sector that ``comp``, a 3d component of footprint layers, describes. Its exterior
    faces have the tags ``z0`` and ``z1`` (first and last level), ``void`` (against a cell without material), the names that the
    footprint's ``boundary_tags`` give its sides (``outer`` without one), and ``cut_low`` and ``cut_high``. ``limit``: the most tetrahedra."""
    from galerkin import from_mesher
    from meshine import extrude

    from .geometry_document import GeometryError
    stack, rc, cut = sector_footprint(model, comp, position, count, sense, path)
    try:
        radius, tip = _tip_radius(rc, cut, size)
        if tip is not None:
            from .geometry_engine import evaluate_component
            reach = cut.pieces["low"][-1][2]
            rc = evaluate_component(_trimmed(model.components[stack.footprint], cut, reach, radius))
            _read_pieces(rc, stack, comp, cut, f"{path}.sector_count")
        flat = footprint_mesh(rc, cut, size, tip)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path or f"geometry.components.{stack.footprint}", code=exc.code) from None
    table = stack.table_for(flat.region_names)
    levels = [float(Fraction(z, 10 ** 12)) for z in stack.levels]
    steps = np.maximum(1, np.ceil(np.diff(levels) / size * (1 - 1e-12))).astype(int)
    if limit is not None:
        triangles = np.bincount(flat.regions, minlength=len(flat.region_names))
        tets = 3 * sum(int(triangles[i]) * int(n) for i, r in enumerate(flat.region_names) for n, m in zip(steps, table[r]) if m is not None)
        if tets > limit:
            raise DocumentError(f"mesh.element_size: the sector needs {tets:,} tetrahedra, more than the {limit:,} that this kind takes; use a larger "
                                "mesh.element_size", path="mesh.element_size", code="E-MESH-COUNT")
    clash = {*CUT, "z0", "z1", "void"} & set(flat.boundary_edges)
    named = {name: edges for name, edges in flat.boundary_edges.items()}
    if clash - {"void"}:
        _refuse(f"{sorted(clash - {'void'})[0]!r} is a name of the sector's own faces; give the boundary tag another name",
                f"geometry.components.{stack.footprint}.boundary_tags")
    flat = replace(flat, nodes=flat.nodes * UNIT, boundary_edges={("side" if name == "void" else name): edges for name, edges in named.items()},
                   boundary_nodes={("side" if name == "void" else name): nodes for name, nodes in flat.boundary_nodes.items()})
    mesh = from_mesher(extrude(flat, levels, table, size=size))
    return _tag_cut(mesh, cut), cut


def _tag_cut(mesh, cut):
    """``mesh`` with its faces on the cut planes as tags of their own."""
    x = np.asarray(mesh.nodes)
    away = x[:, :2] - cut.axis * UNIT
    radius = float(np.hypot(*away.T).max())
    tagged = {name: np.asarray(faces) for name, faces in mesh.tagged_faces.items()}
    found = {}
    for side, name in zip(("low", "high"), CUT):
        u = cut.direction(side)
        off, along = np.abs(away @ np.array([-u[1], u[0]])), away @ u
        on = (off <= 1e-8 * radius) & (along >= -1e-8 * radius)
        found[name] = []
        for tag, faces in tagged.items():
            here = on[faces].all(axis=1) if tag not in ("z0", "z1") else np.zeros(len(faces), dtype=bool)
            if tag == "void":                                   # a level between two layers is no cut
                here &= np.ptp(x[faces][:, :, 2], axis=1) > 0
            found[name].append(faces[here])
            tagged[tag] = faces[~here]
    out = {tag: faces for tag, faces in tagged.items() if len(faces)}
    out.update({name: np.concatenate(faces) for name, faces in found.items()})
    mesh.tagged_faces.clear()
    mesh.tagged_faces.update(out)
    mesh.boundary = {tag: np.unique(faces) for tag, faces in out.items()}
    return mesh
