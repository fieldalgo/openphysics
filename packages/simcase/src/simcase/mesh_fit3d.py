# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Whether a mesh given to a 3D solve is a mesh of the document's own body, on the routes that are not the lone slab stack
(``thermal3d._fit_layers`` compares that one).

- meshloom and general curved shapes: a ``Mesh3DResult`` keeps the exact geometry it was made from (``complex``). It is compared with
  the exact geometry of the document's component: the regions and their volumes, where the faces between them lie, and what every name
  that both have (a tag, a provenance name, a selection) covers. The comparison is exact and does not depend on how a face is cut into
  pieces, on the order of the features or on the element size (``body``).
- builder shapes (one cylinder through a slab, spheres): there is no exact geometry on the mesh, so its nodes are compared: the box, the
  regions, and that the nodes of the curved faces lie on the document's cylinder and spheres (``builder``).
- a sector of a wheel: the regions, the levels, the cut planes, and that the nodes of the sides lie on the footprint's curves and that
  its corners are nodes (``sector``).

Every refusal is ``E-CONTRACT`` at ``geometry.components.<name>``. Not compared: the element size and the nodes inside a region."""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np

from .diagnostics import DocumentError

#: a length of a builder mesh is off by less than this part of the body's longest edge
FIT = 1e-9
#: a sector's cut planes may be off by ``cyclic_sector.ANGLE``; its lengths are compared within this part of its outer radius
SECTOR_FIT = 2e-6


def _refuse(where, message, instead):
    raise DocumentError(f"{where}: {message}. {instead}.", path=where, code="E-CONTRACT")


# ----------------------------------------------------------------------------- the exact geometry

def _polygon(points):
    """The integrals of 1, u, v, u^2, v^2 and u v over a polygon (times 2, 6, 6, 12, 12 and 24), exact."""
    out = [0] * 6
    for (u, v), (s, t) in zip(points, points[1:] + points[:1]):
        cross = u * t - s * v
        for k, term in enumerate((1, u + s, v + t, u * u + u * s + s * s, v * v + v * t + t * t,
                                  2 * u * v + u * t + s * v + 2 * s * t)):
            out[k] += cross * term
    return [-x for x in out] if out[0] < 0 else out


def _disk(u, v, r):
    """``_polygon``'s integrals over a disk, without their factor pi."""
    s = r * r
    return [2 * s, 6 * s * u, 6 * s * v, 12 * s * u * u + 3 * s * s, 12 * s * v * v + 3 * s * s, 24 * s * u * v]


def _side(cx, cells):
    """The regions of one side of a face; empty outside the body."""
    return frozenset(cx.cells[c].region for c in cells if not cx.cells[c].void)


def _pieces(cx, face):
    """``(surface, exact integrals)`` of one face. The integrals add up over the pieces that a surface is cut into."""
    columns = cx.analysis.columns if getattr(cx, "curved", False) else ()

    def disk(column):
        d = columns[column][0]
        return d.cx, d.cy, d.r
    kind = getattr(face, "kind", "plane")
    if kind == "cylinder":
        low, high = face.z
        return ("cylinder", *disk(face.column)), [high - low, high * high - low * low]
    if kind == "sphere":
        s = next(s for s in cx.analysis.sphs if s.i == face.sphere)
        return ("sphere", *s.c, s.r), [1]
    plane = getattr(face, "plane", None)
    if plane is not None:                                       # a sloped side: its plane with the first number 1
        lead = next(n for n in plane[:2] if n)
        surface, keep = ("sloped", *(Fraction(n) / Fraction(lead) for n in plane)), (1, 2) if plane[0] else (0, 2)
    else:
        surface, keep = ("plane", face.axis, face.coord), tuple(a for a in range(3) if a != face.axis)
    straight, round_ = [0] * 6, [0] * 6
    for k, loop in enumerate(face.loops):
        circle = isinstance(loop, tuple) and loop and loop[0] == "circle"
        found = _disk(*disk(loop[1])) if circle else _polygon([tuple(p[a] for a in keep) for p in loop])
        into, sign = (round_ if circle else straight), (1 if k == 0 else -1)
        for i, value in enumerate(found):
            into[i] += sign * value
    for _circle, column, _z in ((None, *hole[-2:]) for hole in getattr(face, "holes", ())):
        for i, value in enumerate(_disk(*disk(column))):
            round_[i] -= value
    return surface, straight + round_


def _sum(cx, faces, sided=True):
    """``{surface and its two sides: integrals}`` of ``faces``. ``sided``: only the faces between two regions or on the body's border."""
    out = {}
    for face in faces:
        minus, plus = (_side(cx, cells) for cells in face.sides)
        if sided and minus == plus:
            continue
        surface, values = _pieces(cx, face)
        if surface[0] == "sloped" and next(n for n in face.plane[:2] if n) < 0:
            minus, plus = plus, minus
        key = (surface, minus, plus) if sided else surface
        mine = out.setdefault(key, [0] * len(values))
        out[key] = [a + b for a, b in zip(mine, values)]
    return {key: values for key, values in out.items() if any(values)}


def _names(cx):
    """``{name: the faces it covers}``: the tags and the provenance names."""
    out = {}
    for face in cx.faces:
        for name in {*face.provenance, *([face.tag] if face.exterior and face.tag else [])}:
            out.setdefault(name, []).append(face)
    for name, (kind, chosen) in (getattr(cx, "selections", None) or {}).items():
        if kind == "boundary":
            out[name] = [cx.faces[i] for i in chosen]
    return out


def _volume(cx, region):
    """The exact volume in pm^3 as (a, b): a + b pi."""
    value = cx.volume_of_region(region)
    return tuple(value) if isinstance(value, tuple) else (value, 0)


def _cubic_metres(value):
    return float(Fraction(value[0]) / 10 ** 36) + math.pi * float(Fraction(value[1]) / 10 ** 36)


def _different_regions(where, have, want, instead):
    extra, lacking = sorted(set(have) - set(want)), sorted(set(want) - set(have))
    if extra:
        _refuse(where, f"the mesh has region {extra[0]!r}, which this component does not make; it makes {', '.join(sorted(want))}", instead)
    if lacking:
        _refuse(where, f"the mesh has no region {lacking[0]!r}, which this component makes", instead)


def body(mine, given, where, instead):
    """Refuse ``given``, the exact geometry a mesh was made from, where it is not the body of ``mine``, the document's."""
    regions = [{c.region for c in cx.cells if not c.void} for cx in (given, mine)]
    _different_regions(where, *regions, instead)
    from .thermal3d import _apart
    for region in sorted(regions[1]):
        got, asked = _volume(given, region), _volume(mine, region)
        if got != asked:
            a, b = _apart(_cubic_metres(got), _cubic_metres(asked))
            _refuse(where, f"region {region!r} of the mesh is made for a volume of {a} m^3, and in this component it has {b} m^3", instead)
    got, asked = _sum(given, given.faces), _sum(mine, mine.faces)
    if got != asked:
        key = min((k for k in {*got, *asked} if got.get(k) != asked.get(k)), key=repr)
        named = sorted({r for side in key[1:] for r in side})
        _refuse(where, f"the mesh is of another shape or place than this component: a face of region {named[0]!r} ({_words(key[0])}) is not "
                       f"the same in both", instead)
    got, asked = _names(given), _names(mine)
    for name in sorted(got.keys() & asked.keys()):
        if _sum(given, got[name], sided=False) != _sum(mine, asked[name], sided=False):
            _refuse(where, f"the name {name!r} covers other faces on the mesh than in this component", instead)


def _words(surface):
    kind, *numbers = surface
    if kind == "plane":
        return f"{'xyz'[numbers[0]]} = {float(Fraction(numbers[1]) / 10 ** 12):.9g} m"
    if kind == "sloped":
        return "a sloped side"
    values = [float(Fraction(n) / 10 ** 12) for n in numbers]
    return f"{kind} of radius {values[-1]:.9g} m about ({', '.join(f'{v:.9g}' for v in values[:-1])}) m"


# ----------------------------------------------------------------------------- the builder shapes

def _box(nodes):
    return [(float(nodes[:, a].min()), float(nodes[:, a].max())) for a in range(3)]


def builder(comp, result, where, instead):
    """Refuse a builder-shaped mesh whose box, regions, cylinder or spheres are not the document's."""
    from .geometry_builders3d import recognise
    from .geometry_engine3d import _metres
    from .thermal3d import _apart, _span
    shape, curved = recognise(comp)
    mesh, dom = result.mesh, comp.domain
    nodes = np.asarray(mesh.nodes, dtype=float)
    feature = {i: comp.features[i] for i in curved}
    want = {feature[i].region for i in curved if feature[i].material is not None}
    boxed = shape in ("via_in_slab", "sphere_in_box")
    if boxed:
        want.add("background")
    _different_regions(where, mesh.region_names, want, instead)
    scale = max(_metres(dom[f"{a}max"] - dom[f"{a}min"]) for a in "xyz") if boxed else 2 * max(_metres(f.data["r"]) for f in feature.values())
    slack = FIT * scale + 16 * np.finfo(float).eps * float(np.abs(nodes).max())        # a small ball far from the origin
    if boxed:
        asked, got = [(_metres(dom[f"{a}min"]), _metres(dom[f"{a}max"])) for a in "xyz"], _box(nodes)
        off = max(abs(p - q) for g, w in zip(got, asked) for p, q in zip(g, w))
        if not off <= slack:
            _refuse(where, f"the mesh does not fit this component: its nodes span {_span(got)}, and the component spans {_span(asked)}", instead)

    def surface(i):
        f = feature[i]
        return (f.type, *(f.data[f"c{a}"] for a in ("xy" if f.type == "cylinder" else "xyz")), f.data["r"])

    def beyond(i, elements):
        """How far the nodes of ``elements`` are outside the surface of feature ``i`` (negative inside it)."""
        _kind, *centre, r = surface(i)
        at = nodes[np.unique(np.asarray(elements, dtype=int))][:, :len(centre)] - [_metres(c) for c in centre]
        return np.sqrt((at ** 2).sum(axis=1)) - _metres(r)

    def off(i, faces):
        return np.abs(beyond(i, faces))

    def said_of(i):
        return f"{feature[i].type} {feature[i].name!r} of this component is a {_words(surface(i))}"
    inside = [feature[i].region if feature[i].material is not None else None for i in curved]      # outermost first
    outside = ["background" if boxed else None, *inside[:-1]]
    border = [(p is None) != (q is None) for p, q in zip(outside, inside)]
    for k, (i, outer, inner) in enumerate(zip(curved, outside, inside)):
        if border[k]:                                           # its faces are those of the body's border nearest this surface
            faces = np.asarray(mesh.tagged_faces.get("void", np.zeros((0, 3))), dtype=int).reshape(-1, 3)
            others = [j for m, j in enumerate(curved) if m != k and border[m]]
            mine = off(i, faces) if len(faces) else np.zeros(0)
            if others and len(faces):
                mine = mine[np.all([mine <= off(j, faces) for j in others], axis=0)]
        elif outer == inner:
            continue
        else:
            faces = mesh.interfaces.get(tuple(sorted((outer, inner))), np.zeros((0, 3), dtype=int))
            mine = off(i, faces) if len(faces) else np.zeros(0)
        worst = float(mine.max()) if len(mine) else None
        if worst is None or not worst <= slack:
            said = "the mesh has no face there" if worst is None else "nodes of the mesh are {} m off it, and the limit is {} m".format(*_apart(worst, slack))
            _refuse(where, f"{said_of(i)}; {said}", instead)
        if inner is not None and inner not in outside[:k + 1]:      # the region lies within this surface (its nodes do: the surface is convex)
            out = float(beyond(i, np.asarray(mesh.tets)[np.asarray(mesh.regions) == list(mesh.region_names).index(inner)]).max())
            if not out <= slack:
                _refuse(where, f"{said_of(i)}; region {inner!r} of the mesh reaches {out:.3g} m out of it", instead)
        name = f"{feature[i].id}.{'side' if feature[i].type == 'cylinder' else 'surface'}"
        named = result.provenance_faces.get(name)
        if named is not None and len(named) and not float(off(i, named).max()) <= slack:
            _refuse(where, f"the name {name!r} covers other faces on the mesh than in this component", instead)


# ----------------------------------------------------------------------------- a sector of a wheel

def _to_curve(points, rc, curve):
    """The distance of ``points`` (in the mesher's unit) from one curve of a footprint."""
    from .cyclic_sector import UNIT_PM, _points
    ends = _points(rc, curve)
    if curve.kind == "line":
        a, b = ends
        t = np.clip((points - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
        return np.hypot(*(points - a - t[:, None] * (b - a)).T)
    centre = np.array([float(v) / UNIT_PM for v in curve.params["center"]])
    radius = math.sqrt(curve.params["r2"]) / UNIT_PM
    away = points - centre
    apart = np.abs(np.hypot(*away.T) - radius)
    if curve.kind == "circle":
        return apart
    start, stop = (math.atan2(y, x) for x, y in (ends[0] - centre, ends[-1] - centre))
    on = (np.arctan2(away[:, 1], away[:, 0]) - start) % (2 * math.pi) <= (stop - start) % (2 * math.pi)
    tips = np.minimum(*(np.hypot(*(points - e).T) for e in (ends[0], ends[-1])))
    return np.where(on, apart, tips)


def sector(mesh, stack, rc, cut, where, instead):
    """Refuse a sector mesh whose regions, levels, cut planes or footprint are not the document's (``cyclic_sector.sector_footprint``)."""
    from .cyclic_sector import CUT, UNIT
    from .thermal3d import _apart
    table = stack.table_for(sorted({c.region for c in rc.cells if not c.void}))
    levels = [float(Fraction(z, 10 ** 12)) for z in stack.levels]
    slabs, plan = {}, {}
    for cell in rc.cells:
        for k, name in enumerate(() if cell.void else table[cell.region]):
            if name is not None:
                slabs.setdefault(name, set()).add(k)
                plan.setdefault((name, k), set()).add(cell.index)
    names = list(mesh.region_names or [])
    _different_regions(where, names, set(slabs), instead)
    nodes, tets, regions = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets), np.asarray(mesh.regions)
    flat = nodes[:, :2] / UNIT
    columns = [None if c.void or not any(table[c.region]) else tuple(table[c.region]) for c in rc.cells]
    wall = [k for k in rc.curves if (None if k.left is None else columns[k.left]) != (None if k.right is None else columns[k.right])]
    radius = float(max(np.hypot(*(np.array([float(v.approx()) for v in rc.vertices[n]]) / 1e6 - cut.axis))
                       for k in wall for n in (k.a, k.b)))
    slack, high = SECTOR_FIT * radius, SECTOR_FIT * radius * UNIT
    span = nodes[tets, 2]
    low_z, top_z = span.min(axis=1), span.max(axis=1)
    layer = np.searchsorted(np.asarray(levels), span.mean(axis=1), side="right") - 1
    fits = (layer >= 0) & (layer < len(levels) - 1)
    at = np.clip(layer, 0, len(levels) - 2)
    fits &= (low_z >= np.asarray(levels)[at] - high) & (top_z <= np.asarray(levels)[at + 1] + high)
    fits &= np.array([[k in slabs[n] for k in range(len(levels) - 1)] for n in names])[regions, at]
    if not fits.all():
        bad = names[int(regions[np.flatnonzero(~fits)[0]])]
        put = " and ".join(f"z {levels[k]:.9g} to {levels[k + 1]:.9g} m" for k in sorted(slabs[bad]))
        mine = regions == names.index(bad)
        _refuse(where, f"region {bad!r} of the mesh spans z {low_z[mine].min():.9g} to {top_z[mine].max():.9g} m, and the layers of this "
                       f"component put it at {put}", instead)
    six = np.abs(np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]]))
    volume = np.zeros((len(names), len(levels) - 1))
    np.add.at(volume, (regions, at), six / 6)
    # the sides: every node of an upright face of the border, and of a face between two regions, lies on a curve of the footprint
    for side, name in zip(("low", "high"), CUT):
        u = cut.direction(side)
        away = flat[np.unique(mesh.tagged_faces[name])] - cut.axis
        off = float(np.maximum(np.abs(away @ np.array([-u[1], u[0]])), -(away @ u)).max())
        if not off <= slack:
            _refuse(where, "the faces {!r} of the mesh are {} m off this sector's cut plane, and the limit is {} m".format(
                name, *_apart(off * UNIT, slack * UNIT)), instead)
    faces = [np.asarray(f, dtype=int).reshape(-1, 3) for f in (*mesh.tagged_faces.values(), *mesh.interfaces.values())]
    upright = np.unique(np.concatenate([f[np.ptp(nodes[f][:, :, 2], axis=1) > high] for f in faces]))
    apart = np.min([_to_curve(flat[upright], rc, k) for k in wall], axis=0)
    if not float(apart.max()) <= slack:
        _refuse(where, "the sides of the mesh are up to {} m off the footprint's curves, and the limit is {} m".format(
            *_apart(float(apart.max()) * UNIT, slack * UNIT)), instead)
    for n in {n for k in wall for n in (k.a, k.b)}:
        corner = np.array([float(v.approx()) for v in rc.vertices[n]]) / 1e6
        near = float(np.hypot(*(flat[upright] - corner).T).min())
        if not near <= slack:
            x, y = corner * UNIT
            _refuse(where, f"the footprint has a corner at ({x:.9g}, {y:.9g}) m and the mesh has none within {near * UNIT:.3g} m", instead)
    # the area of a region in a layer: less or more than the exact one by no more than what lies between the arcs and the mesh's chords
    lost = _between_chords(flat, faces, nodes, high, rc, wall, slack)
    for (name, k), cells in plan.items():
        area, got = sum(rc.cells[c].area for c in cells) * 1e-24, volume[names.index(name), k] / (levels[k + 1] - levels[k])
        if not abs(got - area) <= lost * UNIT ** 2 + 10 * SECTOR_FIT * (radius * UNIT) ** 2:
            _refuse(where, f"region {name!r} of the mesh has an area of {got:.6g} m^2 between z {levels[k]:.9g} and {levels[k + 1]:.9g} m, and in "
                           f"this component it has {area:.6g} m^2", instead)


def _between_chords(flat, faces, nodes, high, rc, wall, slack):
    """The area between the footprint's arcs and the chords of the mesh along them, in the mesher's unit squared."""
    from .cyclic_sector import UNIT_PM
    pairs = np.concatenate([np.sort(f[:, list(e)], axis=1) for f in faces for e in ((0, 1), (1, 2), (0, 2))])
    pairs = pairs[np.abs(nodes[pairs[:, 0], 2] - nodes[pairs[:, 1], 2]) <= high]
    ends = np.sort(np.round(np.concatenate([flat[pairs[:, 0]], flat[pairs[:, 1]]], axis=1).reshape(-1, 2, 2) / slack), axis=1)
    _, first = np.unique(ends.reshape(-1, 4), axis=0, return_index=True)
    a, b = flat[pairs[first, 0]], flat[pairs[first, 1]]
    total = 0.0
    for curve in wall:
        if curve.kind == "line":
            continue
        on = (_to_curve(a, rc, curve) <= slack) & (_to_curve(b, rc, curve) <= slack)
        r = math.sqrt(curve.params["r2"]) / UNIT_PM
        t = 2 * np.arcsin(np.minimum(1.0, np.hypot(*(a - b)[on].T) / (2 * r)))
        total += float((r * r / 2 * (t - np.sin(t))).sum())
    return total
