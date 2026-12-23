# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.charged_particles3d``: charged particles followed through a ``3d`` component in an electric and a magnetic
field.

A format 0.3 document with one version 1 component of dimension ``3d``, meshed by ``mesh.element_size`` on the
route of ``thermal.steady3d`` (``thermal3d.build``), is traced with
``galerkin.particle_tracing.trace_charged_particles_3d``. The one physics entry holds the field and the particles:

- the electric field is solved first, on the same mesh, from ``prescribed_electric_potential`` (exactly the
  ``em.electrostatics3d`` solve of the same boundaries), or is the uniform ``electric_field``, or is absent;
- the magnetic field is the uniform ``magnetic_flux_density``, or absent;
- ``releases`` names groups of particles (``position`` points or a ``grid``) with one charge, mass and starting
  velocity each;
- ``wall_actions`` gives a boundary ``escape``, ``stop`` or ``reflect``; every other exterior face lets particles
  escape, reported as ``I-DEFAULT-BOUNDARY``.

``study.time`` holds the output times, the first being the start, and ``steps_per_interval`` the equal steps
between two of them. The summary counts the particles by how they ended and, per boundary, those that arrived with
their arrival times and speeds. A warning of the engine becomes a ``W-TRACE-LIMITED`` diagnostic.
See docs/packages/simcase/tracing3d.md.
"""

from __future__ import annotations

import copy
import time
import warnings
from dataclasses import dataclass, field

import numpy as np

from . import em_axisymmetric as common
from . import em_electrostatics3d as electrostatics
from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .transient_thermal_contract import study_times_03

CHARGED = "em.charged_particles3d"
TYPES = (CHARGED,)
RESULT_FORMATS = {CHARGED: "em.charged_particles3d-result-v1"}
FIELD_LAYOUTS = {CHARGED: "tracing3d-particles-v1"}
POTENTIAL = "prescribed_electric_potential"
#: the most particles of one document
MAXIMUM_TRACED = 10_000
#: the most stored points: particles times output times
MAXIMUM_STORED_POINTS = 2_000_000
#: the most steps: ``steps_per_interval`` times the intervals of ``study.time``
MAXIMUM_STEPS = 100_000
ACTIONS = ("escape", "stop", "reflect")
#: how a particle can end, in the order of the ``final_status`` codes (``galerkin.particle_tracing``)
PARTICLE_STATUSES = ("completed", "stopped", "escaped", "reflection_limit", "speed_limit", "lost")
ARRIVED = ("stopped", "escaped")
_GRID = ("origin", "first_edge", "second_edge")
#: what a release gives beside its points: {key: required}
RELEASE_KEYS = {CHARGED: {"initial_velocity": True, "particle_charge": True, "particle_mass": True}}
#: the forms of those keys
_VECTORS = ("initial_velocity",)
_FLOW = f"{CHARGED} follows charges in vacuum; it takes no flow"
_REFUSED = {
    CHARGED: {
        "advection_velocity": _FLOW, "prescribed_velocity": _FLOW, "traction": _FLOW, "flow_model": _FLOW,
        "drag_law": _FLOW,
        "gravitational_acceleration": f"{CHARGED} follows charges under the electric and magnetic force only",
        "relative_permittivity": f"{CHARGED} takes relative_permittivity from materials.<m>",
        "capacitance_matrix": f"{CHARGED} gives no capacitance matrix; use em.electrostatics3d",
    },
}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _release_slots(p, type_name):
    r = f"{p}.releases.*"
    out = [{"pattern": f"{p}.releases", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": r, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{r}.position", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{r}.position[]", "kind": "quantity", "quantity": "position", "forms": ["SL", "TA"]},
           {"pattern": f"{r}.grid", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{r}.grid.counts", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{r}.grid.counts[]", "kind": "index"}]
    out += [{"pattern": f"{r}.grid.{key}", "kind": "quantity", "quantity": "position", "forms": ["SL", "TA"],
             "required": True} for key in _GRID]
    out += [{"pattern": f"{r}.{key}", "kind": "quantity", "quantity": key,
             "forms": ["SL", "TA"] if key in _VECTORS else ["QS", "AV"], "required": required}
            for key, required in RELEASE_KEYS[type_name].items()]
    return out


def _entry_slots(type_name):
    p = "physics.*{" + type_name + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           {"pattern": f"{p}.wall_actions", "kind": "structural", "forms": ["OBJECT"], "default": None,
            "default_reason": "absent: a particle escapes through every exterior face it reaches"},
           {"pattern": f"{p}.wall_actions.*", "kind": "enum", "values": list(ACTIONS)}]
    out += _release_slots(p, type_name)
    if type_name == CHARGED:
        out += [{"pattern": f"{p}.{POTENTIAL}", "kind": "structural", "forms": ["OBJECT"], "default": None,
                 "default_reason": "absent: no electric field is solved"},
                {"pattern": f"{p}.{POTENTIAL}.*", "kind": "quantity", "quantity": POTENTIAL, "forms": ["QS", "AV"]},
                {"pattern": f"{p}.magnetic_flux_density", "kind": "quantity", "quantity": "magnetic_flux_density",
                 "forms": ["SL", "TA"], "default": None, "default_reason": "absent: no magnetic field"}]
    out += [{"pattern": f"{p}.electric_field", "kind": "quantity", "quantity": "electric_field",
             "forms": ["SL", "TA"], "default": None, "default_reason": "absent: no uniform electric field"},
            {"pattern": f"{p}.steps_per_interval", "kind": "index", "default": 1,
             "default_reason": "numerical default: one step per output interval"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED[type_name].items()]
    return out


def tracing3d_slots():
    """The physics slots of the 3D tracing types (``simcase.slots``), data only."""
    out = []
    for type_name in TYPES:
        out += _entry_slots(type_name)
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {CHARGED: ["relative_permittivity"]}},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: vacuum (relative_permittivity 1)"}]
    return tuple(out + common.common_slots("3D tracing", True))


def _refuse_03(tree):
    """A tracing document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "3D tracing takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", "3D tracing takes a 3d component")
    return None


# ----------------------------------------------------------------------------- the field's own document

def field_document(doc):
    """The ``em.electrostatics3d`` document that solves this one's field (same geometry, mesh and entry name, so
    paths are unchanged), or None when nothing is solved."""
    from .schema import Document
    _name, p, _path = common.entry(doc)
    if p.get(POTENTIAL) is None:
        return None
    data = copy.deepcopy(doc.data)
    (name, entry), = data["physics"].items()
    data["physics"] = {name: {"type": electrostatics.TYPE, POTENTIAL: entry[POTENTIAL]}}
    data["study"] = {"type": "single"}
    data.pop("results", None)
    return Document.from_dict(data)


# ----------------------------------------------------------------------------- validation

def _vector(value, at, key):
    if isinstance(value, (int, float)) or len(value) != 3:
        _refuse(f"{at}: {key} is a global [x, y, z] vector of three entries", at, "E-VALUE-FORM")
    out = np.array([float(v) for v in value])
    if not np.isfinite(out).all():
        _refuse(f"{at}: {key} must be finite", at, "E-DOMAIN")
    return out


def _count(spec, at):
    """The number of points of one release."""
    if (spec.get("position") is None) == (spec.get("grid") is None):
        _refuse(f"{at}: give the starting points as position or as grid, one of them", at,
                "E-KEY-MISSING" if spec.get("position") is None else "E-CONTRACT")
    if spec.get("grid") is None:
        if not spec["position"]:
            _refuse(f"{at}.position: give at least one point", f"{at}.position", "E-DOMAIN")
        return len(spec["position"])
    counts = spec["grid"]["counts"]
    if len(counts) != 2 or min(counts) < 1:
        _refuse(f"{at}.grid.counts: two counts of at least 1, along first_edge and second_edge", f"{at}.grid.counts",
                "E-DOMAIN")
    return counts[0] * counts[1]


def _points(spec, at):
    """(P, 3) m: the points of one release. A grid is ``origin + first_edge i/(n - 1) + second_edge j/(m - 1)``,
    j running fastest; a count of 1 stays at the origin's side."""
    if spec.get("grid") is None:
        return np.array([_vector(x, f"{at}.position[{i}]", "position") for i, x in enumerate(spec["position"])])
    origin, first, second = (_vector(spec["grid"][key], f"{at}.grid.{key}", key) for key in _GRID)
    n, m = spec["grid"]["counts"]
    return np.array([origin + first * i / max(n - 1, 1) + second * j / max(m - 1, 1)
                     for i in range(n) for j in range(m)])


def release_table(doc):
    """``(names, index (P,), position (P, 3), {key: (P,) or (P, 3)})`` of the releases, in the order written."""
    _name, p, path = common.entry(doc)
    names = list(p["releases"])
    position, index, values = [], [], {}
    for k, name in enumerate(names):
        at, spec = f"{path}.releases.{name}", p["releases"][name]
        points = _points(spec, at)
        position.append(points)
        index.append(np.full(len(points), k, dtype=np.int64))
        for key in RELEASE_KEYS[p["type"]]:
            value = _vector(spec[key], f"{at}.{key}", key) if key in _VECTORS else float(spec[key])
            values.setdefault(key, []).append(np.broadcast_to(value, (len(points),) + np.shape(value)))
    return names, np.concatenate(index), np.concatenate(position), {k: np.concatenate(v) for k, v in values.items()}


def _check_releases(p, path):
    """The number of particles, refused above the limit before any point is made."""
    if not p.get("releases"):
        _refuse(f"{path}.releases: name at least one group of particles", f"{path}.releases", "E-KEY-MISSING")
    total = 0
    for name, spec in p["releases"].items():
        total += _count(spec, f"{path}.releases.{name}")
    if total > MAXIMUM_TRACED:
        _refuse(f"{path}.releases: {total:,} starting points; a document takes at most {MAXIMUM_TRACED:,}",
                f"{path}.releases", "E-DOMAIN")
    return total


def _check_speed(p, path):
    from galerkin.particle_tracing import SPEED_LIMIT
    for name, spec in p["releases"].items():
        at = f"{path}.releases.{name}.initial_velocity"
        speed = float(np.linalg.norm(_vector(spec["initial_velocity"], at, "initial_velocity")))
        if speed > SPEED_LIMIT:
            _refuse(f"{at}: {speed:.6g} m/s is above a tenth of the speed of light ({SPEED_LIMIT:.6g} m/s); the "
                    "solve is not relativistic", at, "E-DOMAIN")


def _check_times(doc, p, path, total):
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {p["type"]} takes {{"type": "transient", "time": ...}} with the output times', "study.type")
    times = study_times_03(doc)
    if total * len(times) > MAXIMUM_STORED_POINTS:
        _refuse(f"study.time: {total:,} particles at {len(times):,} times are {total * len(times):,} stored points; a "
                f"document stores at most {MAXIMUM_STORED_POINTS:,}", "study.time", "E-DOMAIN")
    steps, intervals, at = p["steps_per_interval"], len(times) - 1, f"{path}.steps_per_interval"
    if steps < 1:
        _refuse(f"{at}: at least 1", at, "E-DOMAIN")
    if steps * intervals > MAXIMUM_STEPS:
        _refuse(f"{at}: {steps:,} steps in each of {intervals:,} intervals are {steps * intervals:,} steps; a document "
                f"takes at most {MAXIMUM_STEPS:,}", at, "E-DOMAIN")


def _note(doc, code, where, text):
    from physmat.units import Diagnostic
    if not any(d.code == code and d.path == where and d.message == text for d in doc.diagnostics):
        doc.diagnostics.append(Diagnostic(code, where, text))


def validate(doc) -> None:
    if doc.si is None:
        _refuse('3D tracing reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    kind = p["type"]
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")
    total = _check_releases(p, path)
    _check_times(doc, p, path, total)
    release_table(doc)
    _check_speed(p, path)
    for key in ("electric_field", "magnetic_flux_density"):
        if p.get(key) is not None:
            _vector(p[key], f"{path}.{key}", key)
    if p.get(POTENTIAL) is not None and p.get("electric_field") is not None:
        _refuse(f"{path}.electric_field: the electric field is solved from {POTENTIAL} or is the uniform "
                "electric_field, not both", f"{path}.electric_field")
    plan = t3._plan(doc, kind=kind)
    comp = doc.component
    electrostatics._check_materials(doc, plan)
    walls = p.get("wall_actions") or {}
    for boundary in walls:
        m3._check_name(plan, comp, boundary, f"{path}.wall_actions.{boundary}", "A wall action")
    for tag, (free, faces) in sorted(t3.default_boundaries(plan, comp, list(walls), path).items()):
        if free:
            part = "" if free == faces else f" on {free} of its {faces} faces"
            _note(doc, "I-DEFAULT-BOUNDARY", f"{path}.wall_actions.{tag}",
                  f"boundary {tag!r} has no wall action{part}: what reaches it escapes there; name it in wall_actions "
                  "to stop or reflect")
    view = field_document(doc)
    if view is not None:
        view.validate()


# ----------------------------------------------------------------------------- mesh and fields

def wall_mesh(doc, mesh, built, target=None):
    """``(target with the wall boundaries as face tags, {boundary name: tag})``. ``target`` is ``mesh`` or a mesh
    with the same node numbers and exterior faces. A name that is not a face tag is added as ``selection:<name>``,
    taken out of the tags it overlaps, so that every exterior face keeps exactly one tag. Refused: a name that
    selects no mesh face, two names that share one."""
    _name, p, path = common.entry(doc)
    target = mesh if target is None else target
    tag_of, extra, seen = {}, {}, {}
    for boundary in p.get("wall_actions") or {}:
        at = f"{path}.wall_actions.{boundary}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
        if not len(faces):
            _refuse(f"{at}: {boundary!r} selects no mesh face", at, "E-SELECTION-UNKNOWN")
        keys = thermal3d_natural.face_keys(faces)
        for face in keys:
            if face in seen:
                _refuse(f"{at}: {boundary!r} shares mesh faces with {seen[face]!r}; give each face one action", at)
            seen[face] = boundary
        tagged = mesh.tagged_faces.get(boundary)
        if tagged is not None and thermal3d_natural.face_keys(tagged) == keys:
            tag_of[boundary] = boundary
        else:
            tag_of[boundary] = f"selection:{boundary}"
            extra[tag_of[boundary]] = faces
    tags = m3._retagged(mesh.tagged_faces, extra) if extra else mesh.tagged_faces
    target = copy.copy(target)
    target.tagged_faces = tags
    target.boundary = {tag: np.unique(f) for tag, f in tags.items()}
    return target, tag_of


def _check_inside(doc, mesh, names, index, position):
    """Refuse a starting point outside the mesh by its release and number, before any field is solved."""
    from galerkin.coupling.transfer3d import SourceIndex, locate
    _name, p, path = common.entry(doc)
    outside = np.flatnonzero(np.asarray(locate(mesh, position, index=SourceIndex(mesh)).tet) < 0)
    if not len(outside):
        return
    first = int(outside[0])
    release = names[index[first]]
    number = first - int(np.flatnonzero(index == index[first])[0])
    at = f"{path}.releases.{release}." + ("grid" if p["releases"][release].get("position") is None
                                         else f"position[{number}]")
    _refuse(f"{at}: point {number} of release {release!r} starts outside the mesh, at {position[first].tolist()} m "
            f"({len(outside)} of {len(position)} starting points do)", at, "E-DOMAIN")


@dataclass
class SolvedField:
    """The field a tracing document solved: ``arrays`` to save, ``specs`` of them, and ``summary`` entries."""
    solved: object = None
    arrays: dict = field(default_factory=dict)
    specs: dict = field(default_factory=dict)
    lines: list = field(default_factory=list)
    summary: dict = field(default_factory=dict)


def _solve_potential(doc, view, mesh, built):
    """The electrostatic field of ``prescribed_electric_potential``, solved as an ``em.electrostatics3d`` document."""
    from galerkin.electrostatics3d import solve_electrostatics_3d
    _name, _p, path = common.entry(doc)
    electrostatics.check_size(mesh)
    kwargs, _matrix, taken, faces = electrostatics.solver_arguments(view, mesh, built)
    electrostatics._insulated(view, mesh, faces)
    for d in view.diagnostics:
        if d.code == "I-DEFAULT-BOUNDARY":
            _note(doc, d.code, d.path, d.message)
    try:
        solved = solve_electrostatics_3d(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    vo = results_common.value_object
    potential, e = np.asarray(solved.electric_potential), np.asarray(solved.electric_field)
    largest = float(np.linalg.norm(e, axis=1).max())
    return SolvedField(
        solved, {"electric_potential": potential, "electric_field": e},
        {"electric_potential": ("electric_potential", "nodes", None),
         "electric_field": ("electric_field", "tetrahedra", ["x", "y", "z"])},
        [f"solved field: potential {float(potential.min()):.8g} to {float(potential.max()):.8g} V, |E| up to "
         f"{largest:.8g} V/m"],
        {"type": electrostatics.TYPE, "corner_nodes_taken_from": taken,
         "minimum_electric_potential": vo(float(potential.min()), "electric_potential"),
         "maximum_electric_potential": vo(float(potential.max()), "electric_potential"),
         "maximum_electric_field": vo(largest, "electric_field")})


# ----------------------------------------------------------------------------- running

def _traced(doc, path, function, *args, **kwargs):
    """``function(*args, **kwargs)`` with each warning of the engine as one ``W-TRACE-LIMITED`` diagnostic."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            traced = function(*args, **kwargs)
        except ValueError as exc:
            common.solver_refusal(exc, path)
    for w in caught:
        if issubclass(w.category, RuntimeWarning):
            _note(doc, "W-TRACE-LIMITED", path, str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return traced


def _constant(p, key):
    return None if p.get(key) is None else tuple(float(v) for v in p[key])


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _name, p, path = common.entry(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    names, index, position, values = release_table(doc)
    _check_inside(doc, mesh, names, index, position)
    walls = p.get("wall_actions") or {}
    trace_mesh, tag_of = wall_mesh(doc, mesh, built)
    t_mesh = time.perf_counter() - t0
    start = time.perf_counter()
    view = field_document(doc)
    solved = SolvedField() if view is None else _solve_potential(doc, view, mesh, built)
    from galerkin.particle_tracing import trace_charged_particles_3d
    electric = _constant(p, "electric_field") if view is None else solved.solved.electric_field
    kwargs = {"position": position, **values, "time": np.array(study_times_03(doc), dtype=float),
              "electric_field": electric, "magnetic_flux_density": _constant(p, "magnetic_flux_density"),
              "steps_per_interval": p["steps_per_interval"],
              "wall_actions": {tag_of[b]: action for b, action in walls.items()}}
    traced = _traced(doc, path, trace_charged_particles_3d, trace_mesh, **kwargs)
    result = ParticleTracing3DRunResult(doc, trace_mesh, route, t3._region_materials(doc, mesh), kwargs, tag_of, names,
                                        index, solved, traced, {"mesh": t_mesh, "solve": time.perf_counter() - start})
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.result_lines()]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

def _range(values, quantity):
    """``{"minimum", "mean", "maximum"}`` value objects, or None when there is no value."""
    if not len(values):
        return None
    vo = results_common.value_object
    return {"minimum": vo(float(values.min()), quantity), "mean": vo(float(values.mean()), quantity),
            "maximum": vo(float(values.max()), quantity)}


@dataclass
class ParticleTracing3DRunResult:
    """A particle tracing result in SI: ``traced`` is galerkin's ``ParticleTrajectories3DResult`` on ``mesh`` (the
    document's mesh with the wall boundaries as face tags), ``solved`` the field solved before it (``SolvedField``)."""
    doc: object
    mesh: object
    route: str
    region_materials: dict
    #: what the engine was given beside the mesh
    solver_arguments: dict
    #: boundary name of wall_actions -> the face tag the engine was given
    tag_of: dict
    #: release names, and the release of every particle as an index into them
    release_names: list
    release_index: np.ndarray
    solved: SolvedField
    traced: object
    timings: dict
    log: list = field(default_factory=list)

    @property
    def physics_type(self) -> str:
        return common.entry(self.doc)[1]["type"]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.physics_type]

    statuses = PARTICLE_STATUSES

    @property
    def boundary_names(self) -> list:
        """The boundaries of the arrival table: the names of wall_actions, then the other face tags."""
        named = set(self.tag_of.values())
        return [*self.tag_of, *sorted(t for t in self.mesh.tagged_faces if t not in named)]

    @property
    def final_status(self) -> np.ndarray:
        """(P,) how each particle ended, as an index into ``statuses``."""
        return np.array([self.statuses.index(s) for s in self.traced.status.tolist()], dtype=np.int64)

    @property
    def arrival_boundary(self) -> np.ndarray:
        """(P,) where each particle ended, as an index into ``boundary_names``; -1 when it arrived nowhere."""
        code = {self.tag_of.get(b, b): i for i, b in enumerate(self.boundary_names)}
        code[""] = -1
        return np.array([code[t] for t in self.traced.wall_tag.tolist()], dtype=np.int64)

    def _arrival_values(self) -> dict:
        speed = np.linalg.norm(self.traced.velocity[-1], axis=1)
        return {"arrival_time": (self.traced.end_time, "end_time"), "arrival_speed": (speed, "particle_speed")}

    def arrivals(self) -> dict:
        """``{boundary name: {"wall_action", "stopped", "escaped", ranges of the arrival values or None}}``."""
        walls = common.entry(self.doc)[1].get("wall_actions") or {}
        status, where, out = self.final_status, self.arrival_boundary, {}
        for i, name in enumerate(self.boundary_names):
            here = where == i
            out[name] = {"wall_action": walls.get(name, "escape"),
                         **{s: int(np.sum(here & (status == self.statuses.index(s)))) for s in ARRIVED},
                         **{key: _range(v[here], quantity) for key, (v, quantity) in self._arrival_values().items()}}
        return out

    def count_by_status(self) -> dict:
        status = self.final_status
        return {s: int(np.sum(status == i)) for i, s in enumerate(self.statuses)}

    def result_lines(self) -> list:
        counts = self.count_by_status()
        out = [f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} tetrahedra, route {self.route}",
               *self.solved.lines,
               f"{len(self.release_index)} {self._what}: " + ", ".join(f"{n} {s}" for s, n in counts.items() if n)]
        for name, row in self.arrivals().items():
            if row["stopped"] + row["escaped"]:
                ranges = [f"{key.replace('_', ' ')} {r['minimum']['value']:.8g} to {r['maximum']['value']:.8g} "
                          f"{r['minimum']['unit']}" for key in self._arrival_values() for r in [row[key]]]
                out.append(f"  at {name}: {row['stopped']} stopped, {row['escaped']} escaped; " + ", ".join(ranges))
        return out

    _what = "particles"

    def _mesh_arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64), **self.solved.arrays}

    def arrays(self) -> dict:
        r = self.traced
        return {**self._mesh_arrays(), "release_index": self.release_index, "time": r.time,
                "position": r.position, "velocity": r.velocity,
                "final_status": self.final_status, "arrival_boundary": self.arrival_boundary, "end_time": r.end_time,
                "reflection_count": r.reflection_count, "final_tetrahedron": r.final_tetrahedron,
                "step_rotation": r.step_resolution}

    def _specs(self) -> dict:
        xyz = ["x", "y", "z"]
        return {"node_coordinates": ("node_coordinates", "nodes", xyz),
                "tetrahedra": (None, "tetrahedron_connectivity", None),
                "tetrahedron_regions": (None, "tetrahedra", None), **self.solved.specs,
                "release_index": (None, "particles", None), "time": ("time", "times", None),
                "position": ("position", "particles", xyz),
                "velocity": ("velocity", "particles", xyz),
                "final_status": (None, "particles", None), "arrival_boundary": (None, "particles", None),
                "end_time": ("end_time", "particles", None), "reflection_count": (None, "particles", None),
                "final_tetrahedron": (None, "particles", None),
                "step_rotation": ("step_rotation", "particles", None)}

    _time_axes = {"position": "time", "velocity": "time"}

    def _study(self) -> dict:
        p = common.entry(self.doc)[1]
        return {"type": "transient", "time": results_common.tagged_array(self.traced.time.tolist(), "time"),
                "steps_per_interval": int(p["steps_per_interval"])}

    def _uniform(self) -> dict:
        p = common.entry(self.doc)[1]
        return {f"uniform_{key}": results_common.tagged_array(_constant(p, key), key)
                for key in ("electric_field", "magnetic_flux_density") if p.get(key) is not None}

    def _limits(self) -> dict:
        vo = results_common.value_object
        return {"step_rotation": vo(float(self.traced.step_resolution.max()), "step_rotation")}

    def summary(self) -> dict:
        doc = self.doc
        name, _p, _path = common.entry(doc)
        specs = self._specs()
        maps = results_common.field_maps({
            k: {"quantity": specs[k][0], "location": specs[k][1], "shape": list(np.shape(a)), "components": specs[k][2],
                "time_axis": self._time_axes.get(k)} for k, a in self.arrays().items()})
        counts = self.count_by_status()
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "tetrahedra": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "boundary_tags": sorted(self.mesh.tagged_faces)},
               "study": self._study(),
               "solved_field": self.solved.summary or None, **self._uniform(),
               "releases": {r: int(np.sum(self.release_index == i)) for i, r in enumerate(self.release_names)},
               "release_names": list(self.release_names),
               "statuses": list(self.statuses), "boundary_names": self.boundary_names,
               f"{self._what}": int(len(self.release_index)), "count_by_status": counts,
               "count_not_arrived": sum(n for s, n in counts.items() if s not in ARRIVED),
               "arrivals": self.arrivals(), "other_boundaries": "escape", **self._limits(),
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as the 3D mechanics types write them."""
        return m3._SolidResult.save(self, outdir)


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    total = _check_releases(p, path)
    fields = []
    if p.get(POTENTIAL) is not None:
        fields.append("electric field solved from " + ", ".join(
            f"{t} {shown(doc, f'{path}.{POTENTIAL}.{t}')}" for t in p[POTENTIAL]))
    fields += [f"uniform {key} {list(_constant(p, key))} {results_common.value_object(0.0, key)['unit']}"
               for key in ("electric_field", "magnetic_flux_density") if p.get(key) is not None]
    times = study_times_03(doc)
    walls = ", ".join(f"{b} {a}" for b, a in (p.get("wall_actions") or {}).items())
    return "\n".join([
        f"{doc.si['name']} (openphysics 0.3)",
        f"  physics {name}: {p['type']}, charged particles in a 3d component, Boris steps",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{shown(doc, 'mesh.element_size')}",
        f"  field: {'; '.join(fields) or 'none (straight paths)'}",
        f"  {total} particles in {len(p['releases'])} release(s); {len(times)} output times from {times[0]:g} to "
        f"{times[-1]:g} s, {p['steps_per_interval']} step(s) per interval",
        f"  walls: {walls + '; ' if walls else ''}other exterior faces: escape",
        "  output: position (m) and velocity (m/s) at the output times, arrivals per boundary, count per status"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="tracing3d", types=frozenset(TYPES), precedence=65,
    validate=validate, run=run, summary=summary_text, result_types=(ParticleTracing3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a tracing stage; use run(document) for 3D particle and ray tracing",
    slots=tracing3d_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
