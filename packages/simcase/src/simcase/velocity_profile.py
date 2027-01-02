# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A velocity profile as the value of a name in ``prescribed_velocity`` of the 2D flow documents.

- ``{"profile": "fully_developed", "mean_velocity": vector}``: the laminar flow developed between two walls, given by its
  mean over the section. Planar: 6 V s (1 - s) along the boundary. Axisymmetric: 2 V (1 - (r/R)^2) of a pipe, whose
  boundary reaches the axis, and the exact logarithmic profile of an annulus. In a transient document ``mean_velocity``
  may have time tables, as any velocity there.
- ``{"profile": "table", "position": [points], "values": [vectors]}``: velocities at points of the boundary, linear in
  between and constant in time.

The boundary must be one straight unbroken run of edges. A document value is checked without a mesh (``check``) and
becomes a ``Profile`` on the mesh of the fluid (``on_mesh``), whose ``at(t)`` is a function ``(x, y) -> (..., 2)`` that
``flow2d.boundary_values`` reads like a constant.
"""

from __future__ import annotations

import math

import numpy as np

from .diagnostics import DocumentError

KEY = "profile"
FULLY_DEVELOPED, TABLE = "fully_developed", "table"
KEYS = {FULLY_DEVELOPED: ("mean_velocity",), TABLE: ("position", "values")}
#: how far a table's point may lie from the boundary, and its ends from the boundary's, relative to its length
ON_BOUNDARY = 1e-6
#: how far a node may lie from the straight line of the run, relative to its length
STRAIGHT = 1e-9


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def slots(pattern, quantity="velocity", vector_slots=None):
    """The value slots of one name: ``pattern`` is ``...prescribed_velocity.*``. ``vector_slots(pattern)`` are the kind's
    own slots of a velocity (time tables); absent, a constant vector."""
    vector = vector_slots or (lambda p: [{"pattern": p, "kind": "quantity", "quantity": quantity, "forms": ["SL", "TA"]}])
    own = vector(pattern)
    own[0] = {**own[0], "forms": ["SL", "TA", "OBJECT"], "object_keys": [KEY, "mean_velocity", "position"],
              **({} if vector_slots else {"object_only": True})}
    return [*own, {"pattern": f"{pattern}.{KEY}", "kind": "enum", "values": [FULLY_DEVELOPED, TABLE]},
            *vector(f"{pattern}.mean_velocity"),
            {"pattern": f"{pattern}.position", "kind": "structural", "forms": ["LIST"]},
            {"pattern": f"{pattern}.position[]", "kind": "quantity", "quantity": "position", "forms": ["SL", "TA"]},
            {"pattern": f"{pattern}.values", "kind": "structural", "forms": ["LIST"]},
            {"pattern": f"{pattern}.values[]", "kind": "quantity", "quantity": quantity, "forms": ["SL", "TA"]}]


def is_profile(value) -> bool:
    return isinstance(value, dict) and not set(value) <= {"x", "y", "z"}


def check(value, at, check_vector):
    """Refuse a profile the document alone shows to be wrong. ``check_vector(value, path, key)`` is the kind's check of a
    velocity."""
    kind = value.get(KEY)
    if kind is None:
        _refuse(f"{at}.{KEY}: a velocity given as an object names its {KEY}: {FULLY_DEVELOPED} or {TABLE}", f"{at}.{KEY}",
                "E-KEY-MISSING")
    for key in value:
        if key != KEY and key not in KEYS[kind]:
            _refuse(f"{at}.{key}: the profile {kind} takes {' and '.join(KEYS[kind])}", f"{at}.{key}", "E-KEY-UNKNOWN")
    for key in KEYS[kind]:
        if value.get(key) is None:
            _refuse(f"{at}.{key}: the profile {kind} needs {key}", f"{at}.{key}", "E-KEY-MISSING")
    if kind == FULLY_DEVELOPED:
        where = f"{at}.mean_velocity"
        check_vector(value["mean_velocity"], where, "mean_velocity")
        if not any(any(v) for v in vectors(value)):
            _refuse(f"{where}: a developed flow of zero is no flow; a wall is the velocity [0, 0] m/s itself", where,
                    "E-DOMAIN")
        return
    points, values = value["position"], value["values"]
    if len(points) < 2 or len(points) != len(values):
        _refuse(f"{at}.values: a table gives at least two points and one velocity per point ({len(points)} points, "
                f"{len(values)} velocities)", f"{at}.values", "E-VALUE-FORM")
    for key, rows, what in (("position", points, "a point"), ("values", values, "a velocity")):
        for k, row in enumerate(rows):
            if len(row) != 2:
                _refuse(f"{at}.{key}[{k}]: {what} has two entries", f"{at}.{key}[{k}]", "E-VALUE-FORM")
            if not all(math.isfinite(float(c)) for c in row):
                _refuse(f"{at}.{key}[{k}]: {what} is finite", f"{at}.{key}[{k}]", "E-DOMAIN")
    for k in range(1, len(points)):
        if tuple(points[k]) == tuple(points[k - 1]):
            _refuse(f"{at}.position[{k}]: the point repeats the one before it; one point has one velocity",
                    f"{at}.position[{k}]", "E-DOMAIN")


def parts_of(value):
    """A vector value of two components, each a float or a callable of the time (``transient_flow.parts_of``)."""
    from .transient_flow import parts_of as parts
    return parts(value, 2)


def _knots(value):
    return sorted({float(t) for c in value.values() if isinstance(c, dict) for t in c["time"]}) or [0.0]


def vectors(value) -> list:
    """The velocities a value names: itself, the mean of a developed flow, those of a table, each at the times it gives."""
    if is_profile(value):
        if value[KEY] == TABLE:
            return [tuple(float(c) for c in v) for v in value["values"]]
        value = value["mean_velocity"]
    if isinstance(value, dict):
        parts = parts_of(value)
        return [tuple(float(c(t)) if callable(c) else float(c) for c in parts) for t in _knots(value)]
    return [tuple(float(c) for c in value)]


def at_rest(value) -> bool:
    return not any(any(v) for v in vectors(value))


def text(authored) -> str:
    """The words of an authored profile in a document's summary."""
    if authored.get(KEY) == FULLY_DEVELOPED:
        mean = authored.get("mean_velocity")
        if isinstance(mean, dict) and "values" not in mean:
            return "fully developed, its mean a table per component"
        shown = ", ".join(map(str, mean["values"])) + f" {mean.get('unit', '')}" if isinstance(mean, dict) else repr(mean)
        return f"fully developed, mean {shown}".rstrip()
    return f"a table of {len(authored.get('values') or [])} points"


# ----------------------------------------------------------------------------- on a mesh

def _run(mesh, tag, at):
    """The two end nodes of the straight unbroken run of ``tag``'s edges, or a refusal."""
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    ids, count = np.unique(edges, return_counts=True)
    ends = ids[count == 1]
    beside = {}
    for a, b in edges.tolist():
        beside.setdefault(a, []).append(b)
        beside.setdefault(b, []).append(a)
    reached, todo = set(), [int(ids[0])]
    while todo:
        k = todo.pop()
        if k not in reached:
            reached.add(k)
            todo += beside[k]
    if len(ends) != 2 or count.max() > 2 or len(reached) != len(ids):
        _refuse(f"{at}: a velocity profile runs along one unbroken boundary, and {tag!r} is in several pieces, closed or "
                "branched; give each piece its own name", at)
    a, b = sorted(ends.tolist(), key=lambda k: tuple(nodes[k]))
    d = nodes[b] - nodes[a]
    length = float(np.hypot(*d))
    off = np.abs(d[0] * (nodes[ids, 1] - nodes[a, 1]) - d[1] * (nodes[ids, 0] - nodes[a, 0])) / length
    if float(off.max()) > STRAIGHT * length:
        _refuse(f"{at}: a velocity profile runs along a straight boundary, and {tag!r} is not straight; give each straight "
                "piece its own name", at)
    return a, b


class _Shape:
    """A profile on its run from ``a`` to ``b`` (points), without the mean: equal for equal ``key``."""

    def __init__(self, kind, a, b, normal, axisymmetric, table=None):
        self.kind, self.a, self.b, self.normal, self.axisymmetric = kind, a, b, normal, axisymmetric
        self.d = b - a
        self.length = float(np.hypot(*self.d))
        self.table = table                                              # (positions 0..1, velocities) of a table
        self.key = (kind, tuple(a), tuple(b), axisymmetric, None if table is None else tuple(map(tuple, table[1].tolist())),
                    None if table is None else tuple(table[0].tolist()))

    def along(self, points):
        return ((points - self.a) @ self.d) / float(self.d @ self.d)

    def factor(self, points):
        """The developed flow over its mean."""
        if not self.axisymmetric:
            s = self.along(points)
            return 6.0 * s * (1.0 - s)
        inner, outer = float(self.a[0]), float(self.b[0])
        r = points[:, 0]
        if inner <= STRAIGHT * outer:
            return 2.0 * (1.0 - (r / outer) ** 2)
        k = inner / outer
        log = math.log(1.0 / k)
        shape = 1.0 - (r / outer) ** 2 + (1.0 - k * k) * np.log(r / outer) / log
        shape = np.where((r <= inner) | (r >= outer), 0.0, shape)
        return shape / (0.5 * (1.0 + k * k - (1.0 - k * k) / log))

    def flux(self, mean):
        """The exact outward flow rate: m^2/s, or m^3/s over the revolution."""
        if self.kind == FULLY_DEVELOPED:
            across = float(np.dot(mean, self.normal))
            return across * (math.pi * (float(self.b[0]) ** 2 - float(self.a[0]) ** 2) if self.axisymmetric else self.length)
        s, v = self.table
        across, h = v @ self.normal, np.diff(s) * self.length
        if not self.axisymmetric:
            return float(np.sum(h * (across[1:] + across[:-1]) / 2.0))
        r = self.a[0] + s * self.d[0]
        return float(2.0 * math.pi * np.sum(h * ((2.0 * r[:-1] + r[1:]) * across[:-1] + (r[:-1] + 2.0 * r[1:]) * across[1:]) / 6.0))


class Velocity:
    """A profile at one time, a function ``(x, y) -> (..., 2)``; ``v[k]`` is the largest value of component k, for a reader
    that only asks whether it is zero."""

    def __init__(self, shape, mean):
        self.shape, self.mean, self.key = shape, mean, (shape.key, mean)
        self.reads = self.key                                           # what its values depend on (``_solve_store``)

    def __eq__(self, other):
        return isinstance(other, Velocity) and self.key == other.key

    def __hash__(self):
        return hash(self.key)

    def __getitem__(self, k):
        if self.mean is not None:
            return self.mean[k]
        column = self.shape.table[1][:, k]
        return float(column[int(np.argmax(np.abs(column)))])

    def __call__(self, x, y):
        x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        points = np.stack([x.ravel(), y.ravel()], axis=1)
        if self.mean is not None:
            out = self.shape.factor(points)[:, None] * np.asarray(self.mean)
        else:
            s, v = self.shape.table
            at = self.shape.along(points)
            out = np.stack([np.interp(at, s, v[:, 0]), np.interp(at, s, v[:, 1])], axis=1)
        return out.reshape(x.shape + (2,))

    def flux(self) -> float:
        return self.shape.flux(self.mean)


class Profile:
    """A profile on a mesh: ``at(t)`` is its ``Velocity``."""

    def __init__(self, shape, given, mean=None):
        self.shape, self.given, self.mean = shape, given, mean          # mean: two parts, each a float or a callable of t

    def __eq__(self, other):
        return isinstance(other, Profile) and self.shape.key == other.shape.key and self.given == other.given

    __hash__ = None

    def at(self, t=0.0) -> Velocity:
        return Velocity(self.shape, None if self.mean is None else
                        tuple(float(c(t)) if callable(c) else float(c) for c in self.mean))


def on_mesh(mesh, prescribed, path, axisymmetric=False) -> dict:
    """``{name: value}`` of a document's ``prescribed_velocity`` with each profile as a ``Profile`` on the fluid's
    ``mesh``; other values are returned as they are. ``path``: of ``prescribed_velocity``. A wall between fluid and solid
    is a name of its own with the value (0, 0)."""
    if not any(is_profile(v) for v in prescribed.values()):
        return dict(prescribed)
    from .flow2d import _outward_normals
    nodes = np.asarray(mesh.nodes, dtype=float)
    out = {}
    for tag, value in prescribed.items():
        if not is_profile(value):
            out[tag] = value
            continue
        at = f"{path}.{tag}"
        ends = _run(mesh, tag, at)
        a, b = nodes[ends[0]], nodes[ends[1]]
        normal = _outward_normals(mesh, np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)[:1])[0]
        if value[KEY] == TABLE:
            out[tag] = Profile(_Shape(TABLE, a, b, normal, axisymmetric, _table(value, a, b, at)), value)
            continue
        if axisymmetric and abs(b[1] - a[1]) > STRAIGHT * float(np.hypot(*(b - a))):
            _refuse(f"{at}: the developed flow of a pipe or an annulus crosses a section of constant z, and {tag!r} is not "
                    "one", at)
        if not any(abs(np.dot(v, normal)) > 1e-12 * math.hypot(*v) for v in vectors(value)):
            _refuse(f"{at}.mean_velocity: the mean velocity runs along {tag!r} and does not cross it; a developed flow "
                    "crosses its section", f"{at}.mean_velocity")
        along = np.array([-normal[1], normal[0]])
        if any(abs(np.dot(v, along)) > 1e-12 * math.hypot(*v) for v in vectors(value)):
            _refuse(f"{at}.mean_velocity: the mean velocity has a component along {tag!r}; a developed flow is straight "
                    "across its section. Give an oblique inflow by a table", f"{at}.mean_velocity")
        walls = set()
        for name, other in prescribed.items():
            if name != tag and at_rest(other):
                walls.update(np.asarray(mesh.boundary_edges[name], dtype=int).ravel().tolist())
        for k in ends:
            if k not in walls and not (axisymmetric and k == ends[0] and a[0] <= STRAIGHT * float(b[0])):
                _refuse(f"{at}: the developed flow is zero at both ends of {tag!r}, and its end at ({nodes[k, 0]:.6g}, "
                        f"{nodes[k, 1]:.6g}) m is not on a wall (a prescribed velocity of zero, or a solid). Name the wall in "
                        "prescribed_velocity, or give the velocity there by a table", at)
        out[tag] = Profile(_Shape(FULLY_DEVELOPED, a, b, normal, axisymmetric), value,
                           parts_of(value["mean_velocity"]))
    return out


def _table(value, a, b, at):
    """``(positions 0..1, velocities)`` of a table's points on the run from ``a`` to ``b``."""
    points, values = np.array(value["position"], dtype=float), np.array(value["values"], dtype=float)
    d = b - a
    length = float(np.hypot(*d))
    s = ((points - a) @ d) / float(d @ d)
    off = np.hypot(*(points - (a + s[:, None] * d)).T)
    for k in range(len(points)):
        if off[k] > ON_BOUNDARY * length or not -ON_BOUNDARY <= s[k] <= 1.0 + ON_BOUNDARY:
            _refuse(f"{at}.position[{k}]: ({points[k, 0]:.6g}, {points[k, 1]:.6g}) m is not on the boundary, which runs from "
                    f"({a[0]:.6g}, {a[1]:.6g}) to ({b[0]:.6g}, {b[1]:.6g}) m", f"{at}.position[{k}]")
    if s[-1] < s[0]:
        s, values = s[::-1], values[::-1]
    if np.any(np.diff(s) <= 0.0):
        _refuse(f"{at}.position: the points run along the boundary in one direction", f"{at}.position", "E-DOMAIN")
    if s[0] > ON_BOUNDARY or s[-1] < 1.0 - ON_BOUNDARY:
        _refuse(f"{at}.position: the table covers the whole boundary, from ({a[0]:.6g}, {a[1]:.6g}) to ({b[0]:.6g}, "
                f"{b[1]:.6g}) m; its velocities are not extended beyond its points", f"{at}.position")
    s = s.copy()
    s[0], s[-1] = 0.0, 1.0
    return s, values
