# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.transient_navier_stokes2d`` and ``flow.transient_navier_stokes3d``: time-dependent flow of an
incompressible viscous fluid, with inertia, in a ``2d`` component (per metre of depth) or a ``3d`` component.

The geometry, mesh, materials and boundary names are those of ``flow.navier_stokes2d`` (simcase.flow2d) and
``flow.navier_stokes3d`` (simcase.flow3d): the same region mesh (or 3D route), the same corner-element split, the
same boundary velocities at every time (a point two ``prescribed_velocity`` names hold takes the value of the name
written first, and an inlet beside such a wall still carries its prescribed flow; ``BoundaryVelocities``) and, in 3D,
the same direct-solve size limit. The solve is galerkin's
``transient_navier_stokes.solve_transient_navier_stokes`` (2D) or
``transient_navier_stokes3d.solve_transient_navier_stokes_3d`` (3D): Taylor–Hood P2–P1, BDF2 with one backward
Euler step first, Newton's method at every step with the engines' fixed settings.

What a transient document adds:

- ``study``: ``{"type": "transient", "time": [...]}``, uniformly spaced instants (the engines' BDF2 has a fixed
  step; a non-uniform grid is refused after meshing, ``E-CONTRACT`` in the engine's words), at most
  ``MAXIMUM_TIMES``. Every instant is saved.
- ``prescribed_velocity.<name>``, ``traction.<name>`` and ``body_force_density``: a constant vector, as in the
  steady kinds, or an object of components ``{"x": .., "y": .. (, "z": ..)}``, each a constant or a time table
  ``{"waveform": "table", "time": [...], "values": [...]}`` (linear between its points, held at both ends).
- ``initial_velocity``: a constant vector, 0 m/s when absent. It is used as given at the first time.

The saved fields would be refused above ``MAXIMUM_FIELD_BYTES`` (8 bytes x instants x (d (N + E) + N)), before the
solve, ``E-DOMAIN`` at the physics entry. A Newton step that does not converge is refused, ``E-DOMAIN``, with the
instant and the engine's residuals.

Results: velocity at the P2 nodes and pressure at the vertices at every instant (``pressure[k]`` belongs to
``time[k+1]``: the engines solve no pressure at the first time), and per boundary name the outward volumetric flow
rate at every instant and the force the fluid exerts on each ``prescribed_velocity`` name at every step (minus the
consistent reactions of the velocity dofs on its edges or faces; a dof two names share counts in both). The summary
adds the relative mass balance of the whole exterior boundary per instant, and galerkin's final Newton residual per
step and Newton count. See docs/packages/simcase/transient_flow.md.
"""

from __future__ import annotations

import functools
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import flow2d, flow3d, results_common, straight_duct3d, velocity_profile
from ._shared_boundaries import refuse_contradictions
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

NS2D = "flow.transient_navier_stokes2d"
NS3D = "flow.transient_navier_stokes3d"
TYPES = (NS2D, NS3D)
DIMENSION = {NS2D: 2, NS3D: 3}
RESULT_FORMATS = {NS2D: "flow.transient_navier_stokes2d-result-v1", NS3D: "flow.transient_navier_stokes3d-result-v1"}
FIELD_LAYOUTS = {NS2D: "transient-flow2d-taylor-hood-p2p1-v1", NS3D: "transient-flow3d-taylor-hood-p2p1-v1"}
BOUNDARY_KEYS = ("prescribed_velocity", "traction")
MATERIAL_KEYS = ("dynamic_viscosity", "mass_density")
COMPONENTS = ("x", "y", "z")
#: at most this many study instants (as em.transient_eddy2d)
MAXIMUM_TIMES = 20_001
#: the estimated size of the saved fields, 8 bytes x instants x (d (N + E) + N), is refused above this
MAXIMUM_FIELD_BYTES = 2 * 1024 ** 3


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _value_slots(pattern, quantity, d):
    """A vector value: a constant vector, or an object of components, each a constant or a time table."""
    out = [{"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": ["SL", "TA", "OBJECT"]}]
    for c in COMPONENTS[:d]:
        q = f"{pattern}.{c}"
        out += [{"pattern": q, "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", "OBJECT"]},
                {"pattern": f"{q}.waveform", "kind": "enum", "values": ["table"], "required": True},
                {"pattern": f"{q}.time", "kind": "quantity", "quantity": "time", "forms": ["TA"], "required": True},
                {"pattern": f"{q}.values", "kind": "quantity", "quantity": quantity, "forms": ["TA"],
                 "required": True}]
    return out


def _entry_slots(type_name):
    p = "physics.*{" + type_name + "}"
    d = DIMENSION[type_name]

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
           *(velocity_profile.slots(f"{p}.prescribed_velocity.*", "velocity",
                                    lambda at: _value_slots(at, "velocity", 2)) if d == 2 else
             _value_slots(f"{p}.prescribed_velocity.*", "velocity", d)),
           {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
           *_value_slots(f"{p}.traction.*", "traction", d),
           *_value_slots(f"{p}.body_force_density", "body_force_density", d),
           {"pattern": f"{p}.initial_velocity", "kind": "quantity", "quantity": "initial_velocity",
            "forms": ["SL", "TA"], "default": None, "default_reason": "absent: the fluid starts at rest (0 m/s)"},
           refused("element_order", f"{type_name} is Taylor–Hood (P2 velocity, P1 pressure) only; element_order is "
                                    "not read"),
           refused("time_integration", f"{type_name} integrates by BDF2 (one backward Euler step first) only"),
           *(flow3d.solver_slots(p, type_name, refused) if type_name == NS3D else [
               refused("solver", f"{type_name} solves each Newton step by sparse LU; galerkin's iterative solvers are "
                                 "not taken by a document"),
               refused("schur_complement", f"{type_name} solves by sparse LU; a Schur-complement choice is not read")]),
           refused("supports", f"{type_name} holds the fluid by prescribed_velocity (a wall is a zero vector)"),
           refused("gauge_pressure", f"{type_name} takes a pressure as a traction: -p n written out"),
           refused("coordinate_system", f"{type_name} is Cartesian; an axisymmetric transient flow is not offered")]
    out += [refused(key, f"{type_name} takes it from materials.<m>") for key in MATERIAL_KEYS]
    return out


def transient_flow_slots():
    """The physics slots of the transient flow types (``simcase.slots``), data only."""
    out = []
    for type_name in TYPES:
        out += _entry_slots(type_name)
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {t: list(MATERIAL_KEYS) for t in TYPES}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of flow documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of flow documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of flow documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    """A transient flow document has a version 1 block with one ``2d`` or ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "transient flow takes a version 1 geometry block with exactly one component, of "
                            "dimension 2d or 3d")
    (cname, comp), = comps.items()
    dimension = comp.get("dimension") if isinstance(comp, dict) else None
    if dimension == "axisymmetric":
        return (f"geometry.components.{cname}.dimension", "transient flow is Cartesian: an axisymmetric component is "
                "not offered (the steady kinds flow.stokes2d and flow.navier_stokes2d take one)")
    if dimension not in ("2d", "3d"):
        return (f"geometry.components.{cname}.dimension", "transient flow takes a 2d or 3d component")
    return None


# ----------------------------------------------------------------------------- values

def _table(spec):
    times = np.asarray(spec["time"], dtype=float)
    values = np.asarray(spec["values"], dtype=float)

    def table(t):
        return float(np.interp(float(t), times, values))           # held at both ends
    return table


def _check_component(spec, where):
    if not isinstance(spec, dict):
        if spec is None or isinstance(spec, (list, tuple)) or not np.isfinite(float(spec)):
            _refuse(f"{where}: a component is a finite number or a time table", where, "E-VALUE-FORM")
        return
    extra = sorted(set(spec) - {"waveform", "time", "values"})
    if extra:
        _refuse(f"{where}.{extra[0]}: a table takes waveform, time and values", f"{where}.{extra[0]}",
                "E-KEY-UNKNOWN")
    t, v = list(spec["time"]), list(spec["values"])
    if len(t) < 2 or len(t) != len(v):
        _refuse(f"{where}.values: a table gives at least two points and one value per time ({len(t)} times, "
                f"{len(v)} values)", f"{where}.values", "E-VALUE-FORM")
    if any(isinstance(x, (list, tuple, dict)) or x is None for x in v):
        _refuse(f"{where}.values: one number per time", f"{where}.values", "E-VALUE-FORM")
    if not all(np.isfinite(float(x)) for x in v):
        _refuse(f"{where}.values: the table's values are finite", f"{where}.values", "E-DOMAIN")
    if any(not (b > a) for a, b in zip(t, t[1:])):
        _refuse(f"{where}.time: the table's times increase strictly", f"{where}.time", "E-DOMAIN")


def check_vector(value, where, key, d):
    """Refuse a vector value that is not d constants or an object of d components (constants or tables)."""
    names = list(COMPONENTS[:d])
    if isinstance(value, dict):
        missing = [c for c in names if c not in value]
        extra = sorted(set(value) - set(names))
        if extra:
            _refuse(f"{where}.{extra[0]}: {key} takes the components {names}", f"{where}.{extra[0]}",
                    "E-KEY-UNKNOWN")
        if missing:
            _refuse(f"{where}.{missing[0]}: give every component of {key} ({names}); a constant component is a "
                    "number", f"{where}.{missing[0]}", "E-KEY-MISSING")
        for c in names:
            _check_component(value[c], f"{where}.{c}")
        return
    if isinstance(value, (int, float)) or value is None or len(value) != d:
        _refuse(f"{where}: {key} is a vector of {d} constants or an object of the components {names}, each a "
                "constant or a time table", where, "E-VALUE-FORM")
    if any(v is None for v in value):
        _refuse(f"{where}: every component is given; a free (slip) component is not offered", where, "E-VALUE-FORM")
    if not all(np.isfinite(float(v)) for v in value):
        _refuse(f"{where}: {key} must be finite", where, "E-DOMAIN")


def parts_of(value, d):
    """A validated vector value as d parts: each a float (a constant) or a callable t -> float (a table)."""
    if isinstance(value, dict):
        return tuple(_table(value[c]) if isinstance(value[c], dict) else float(value[c]) for c in COMPONENTS[:d])
    return tuple(float(v) for v in value)


def timed(parts) -> bool:
    return any(callable(c) for c in parts)


def vector_at(parts, t) -> np.ndarray:
    return np.array([c(t) if callable(c) else c for c in parts], dtype=float)


def _field2d(parts):
    """A 2D load as the engine takes it: a constant tuple, or a callback (x, y, t) -> (..., 2)."""
    if not timed(parts):
        return tuple(parts)

    def value(x, y, t):
        shape = np.broadcast(np.asarray(x), np.asarray(y)).shape
        out = np.empty(shape + (2,))
        out[...] = vector_at(parts, t)
        return out
    return value


def _field3d(parts):
    """A 3D load as the engine takes it: a constant tuple, or a callback (points, t) -> (n, 3)."""
    if not timed(parts):
        return tuple(parts)

    def value(points, t):
        out = np.empty((len(np.asarray(points).reshape(-1, 3)), 3))
        out[...] = vector_at(parts, t)
        return out
    return value


# ----------------------------------------------------------------------------- shared points

class BoundaryVelocities:
    """The boundary velocities the engine is given: at every time those of the steady kinds for the values of that time.

    ``rule`` is ``flow2d.boundary_values`` or ``flow3d.boundary_values`` on the solve mesh, as a function of
    ``{tag: velocity}``: a point two tags hold keeps the value of the tag written first, and an inlet whose edge an
    earlier tag holds is changed so that it carries its prescribed flow. ``prescribed`` is ``{tag: parts}`` in the
    document's order."""

    #: the answers of so many distinct sets of values are kept (the engine asks tag by tag at one time)
    KEPT = 4

    def __init__(self, rule, prescribed):
        self.rule, self.prescribed, self._answers = rule, prescribed, {}

    def values(self, t) -> dict:
        """``{tag: (u, v (, w))}`` of the document at a time."""
        return {tag: parts.at(t) if isinstance(parts, velocity_profile.Profile) else tuple(vector_at(parts, t).tolist())
                for tag, parts in self.prescribed.items()}

    def at(self, t):
        """``rule``'s ``(velocities, taken, changed)`` at a time."""
        values = self.values(t)
        key = tuple(values.values())
        if key not in self._answers:
            if len(self._answers) >= self.KEPT:
                self._answers.pop(next(iter(self._answers)))
            self._answers[key] = self.rule(values)
        return self._answers[key]

    def arguments(self, start):
        """``({tag: velocity or callback of the engine}, {tag: {earlier tag: points}})``. A tag that shares no point and
        has no table is handed on as its constant; which points are shared does not depend on the time ``start``."""
        taken = self.at(start)[1]
        return {tag: self._callback(tag) if tag in taken or isinstance(parts, velocity_profile.Profile) or timed(parts)
                else tuple(parts)
                for tag, parts in self.prescribed.items()}, taken

    def _callback(self, tag):
        def velocity(*where):                                         # (x, y, t) in 2D, (points, t) in 3D
            *where, t = where
            value = self.at(t)[0][tag]
            if callable(value):
                return value(*where)
            shape = (np.broadcast(*(np.asarray(x) for x in where)).shape if len(where) == 2
                     else (len(np.asarray(where[0]).reshape(-1, 3)),))
            out = np.empty((*shape, len(value)))
            out[...] = value
            return out
        return velocity


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p, path = common.entry(doc)
    return name, p, path, p["type"]


def _check_entry_values(p, path, d):
    owner = {}
    for key in BOUNDARY_KEYS:
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            if bname in owner:
                _refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            if key == "prescribed_velocity" and d == 2 and velocity_profile.is_profile(value):
                velocity_profile.check(value, at, lambda v, where, name: check_vector(v, where, name, 2))
            else:
                check_vector(value, at, key, d)
    if p.get("body_force_density") is not None:
        check_vector(p["body_force_density"], f"{path}.body_force_density", "body_force_density", d)
    if p.get("initial_velocity") is not None:
        value = p["initial_velocity"]
        if isinstance(value, dict):
            _refuse(f"{path}.initial_velocity: the initial velocity is a constant vector", f"{path}.initial_velocity",
                    "E-VALUE-FORM")
        check_vector(value, f"{path}.initial_velocity", "initial_velocity", d)
    if not p.get("prescribed_velocity"):
        _refuse(f"{path}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is a zero "
                "vector); without one the flow's rigid motion is not fixed", f"{path}.prescribed_velocity",
                "E-KEY-MISSING")
    return owner


def _tables(p, d) -> dict:
    """{path below the physics entry: (times, values)} of every time table of the entry."""
    given = {f"{key}.{b}": v for key in BOUNDARY_KEYS for b, v in (p.get(key) or {}).items()}
    if p.get("body_force_density") is not None:
        given["body_force_density"] = p["body_force_density"]
    return {f"{at}.{c}": (np.asarray(v[c]["time"], dtype=float), np.asarray(v[c]["values"], dtype=float))
            for at, v in given.items() if isinstance(v, dict) for c in COMPONENTS[:d] if isinstance(v.get(c), dict)}


def missed_impulse(time, table_time, table_values) -> float:
    """The largest part of a table's impulse (its integral from the start) that the straight lines between its values at the
    instants ``time`` miss or add, over the integral of its size: 1 for a pulse that lies between two instants."""
    t = np.union1d(time, table_time[(table_time > time[0]) & (table_time < time[-1])])
    exact = np.interp(t, table_time, table_values)
    seen = np.interp(t, time, np.interp(time, table_time, table_values))

    def integral(v):
        return np.concatenate([[0.0], np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(t))])
    size = integral(np.abs(exact))[-1]
    return float(np.max(np.abs(integral(exact) - integral(seen)))) / size if size > 0 else 0.0


#: the part of a table's impulse that the study times may miss without W-WAVEFORM-SAMPLING
MISSED_IMPULSE = 0.05


def _flag_sampling(doc, p, path, d):
    """``W-WAVEFORM-SAMPLING`` for the table that the study times follow worst, before the solve."""
    times = study_times(doc)
    missed = {at: missed_impulse(times, *table) for at, table in _tables(p, d).items()}
    worst = max(missed, key=missed.get, default=None)
    if worst is None or missed[worst] <= MISSED_IMPULSE or any(x.code == "W-WAVEFORM-SAMPLING" for x in doc.diagnostics):
        return
    from physmat.units import Diagnostic
    doc.diagnostics.append(Diagnostic("W-WAVEFORM-SAMPLING", "study.time", (
        f"the study times do not follow the table {path}.{worst}: the solve reads it at those times alone, and what lies between them, "
        f"{100 * missed[worst]:.0f} % of its impulse, is missed or added without a trace in the result. Put its corners among the study times, "
        "and some times between them")))


def _check_study(doc, kind):
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {kind} takes {{"type": "transient", "time": [...]}}', "study.type")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times):,} instants; {kind} takes at most {MAXIMUM_TIMES:,} (every instant is "
                "saved)", "study.time", "E-DOMAIN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")


def _validate2d(doc, name, p, path, kind):
    from .geometry import dropped_features
    from .thermal_regions import (boundary_names, exterior_sides, handoff_03, mesh_controls_03,
                                  region_materials_table_03, region_mesh_settings_03)
    if not doc.is_version_1:
        _refuse(f"{kind} takes a version 1 geometry block with one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {kind} needs a background material (the fluid); an obstacle is a void "
                "feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {kind} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    region_materials_table_03(doc, h, MATERIAL_KEYS, kind, "flow properties")
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for key in BOUNDARY_KEYS:
        for bname in p.get(key) or {}:
            common.check_boundary_name(bname, f"{path}.{key}.{bname}", allowed, axis, what=key, interior=interior)
    _check_entry_values(p, path, 2)
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    flow2d._default_stress_free(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags, h)


def _validate3d(doc, name, p, path, kind):
    from physmat.units import Diagnostic
    from . import mechanics3d as m3, thermal3d as t3
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind)
    comp = doc.component
    _check_materials3d(doc, plan, kind)
    for key in BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}",
                           "A prescribed velocity" if key == "prescribed_velocity" else "A traction")
    owner = _check_entry_values(p, path, 3)
    for tag, (free, total) in sorted(t3.default_boundaries(plan, comp, list(owner), path).items()):
        if free:
            where = f"{path}.traction.{tag}"
            text = (f"boundary {tag!r} has no condition: it is stress-free (traction 0 Pa), so fluid may cross it; "
                    "give a wall prescribed_velocity [0, 0, 0] m/s") if free == total else (
                    f"boundary {tag!r} is partly stress-free: {free} of {total} faces have no condition")
            found = Diagnostic("I-DEFAULT-BOUNDARY", where, text)
            if not any(dg.code == found.code and dg.path == found.path for dg in doc.diagnostics):
                doc.diagnostics.append(found)


def _check_materials3d(doc, plan, kind):
    materials = doc.si.get("materials") or {}
    words = {"dynamic_viscosity": "dynamic viscosity", "mass_density": "mass density"}
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for key in MATERIAL_KEYS:
            if key not in materials[mname]:
                _refuse(f"{where}.{key}: {mname} gives no {words[key]}; {kind} needs {key} for every material",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
            value = materials[mname][key]
            if isinstance(value, complex) or not np.isfinite(float(value)) or float(value) <= 0:
                _refuse(f"{where}.{key}: the {words[key]} must be a finite real number > 0", f"{where}.{key}",
                        "E-DOMAIN")


def validate(doc) -> None:
    if doc.si is None:
        _refuse('transient flow reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path, kind = _entry(doc)
    dimension = doc.component.dimension if doc.is_version_1 else None
    if dimension != ("2d" if kind == NS2D else "3d"):
        other = NS3D if kind == NS2D else NS2D
        _refuse(f"{path}.type: {kind} takes a {'2d' if kind == NS2D else '3d'} component; a {dimension} component "
                f"takes {other}" if dimension in ("2d", "3d") else f"{path}.type: {kind} takes a "
                f"{'2d' if kind == NS2D else '3d'} component", f"{path}.type")
    if kind == NS2D:
        _validate2d(doc, name, p, path, kind)
    else:
        _validate3d(doc, name, p, path, kind)
        flow3d.check_solver_keys(doc, p, path, kind)
    _check_study(doc, kind)
    _flag_sampling(doc, p, path, DIMENSION[kind])
    flow2d.flag_laminar_limit_in_time(doc, expected_duct_flow(doc))


# ----------------------------------------------------------------------------- solving

def study_times(doc) -> np.ndarray:
    from .transient_thermal_contract import study_times_03
    return np.asarray(study_times_03(doc), dtype=float)


def _loads(doc, d):
    """``(traction parts, body force parts or None, initial velocity (d,))`` in SI."""
    _name, p, _path, _kind = _entry(doc)
    traction = {b: parts_of(v, d) for b, v in (p.get("traction") or {}).items()}
    body = p.get("body_force_density")
    initial = p.get("initial_velocity")
    return (traction, None if body is None else parts_of(body, d),
            np.zeros(d) if initial is None else np.array([float(v) for v in initial]))


def boundary_parts(mesh, given, path) -> dict:
    """``{name: parts of its vector, or velocity_profile.Profile}`` of a document's 2D ``prescribed_velocity`` (``given``)."""
    return {b: v if isinstance(v, velocity_profile.Profile) else parts_of(v, 2)
            for b, v in velocity_profile.on_mesh(mesh, given, path).items()}


def boundary_velocities(doc, mesh, tag_of=None) -> BoundaryVelocities:
    """The document's ``BoundaryVelocities`` on its solve mesh: the triangle mesh, or the ``QuadraticMesh3D`` with
    ``tag_of``."""
    _name, p, path, _kind = _entry(doc)
    given = p["prescribed_velocity"]
    if tag_of is None:
        return BoundaryVelocities(lambda values: flow2d.boundary_values(mesh, values),
                                  boundary_parts(mesh, given, f"{path}.prescribed_velocity"))
    return BoundaryVelocities(lambda values: flow3d.boundary_values(mesh, values),
                              {tag_of[b]: parts_of(v, 3) for b, v in given.items()})


def flag_corner_maxima(doc, mesh, taken, tag_of=None) -> None:
    """The steady kinds' ``I-CORNER-MAXIMA`` where two prescribed velocities differ at a shared point at any output time."""
    given = boundary_velocities(doc, mesh, tag_of)
    steady = not any(isinstance(v, velocity_profile.Profile) or timed(v) for v in given.prescribed.values())
    pairs: dict = {}
    for t in study_times(doc)[:1 if steady else None]:
        pairs.update(dict.fromkeys(flow2d.jump_pairs(taken, given.values(t), mesh)))
        if len(pairs) == sum(len(others) for others in taken.values()):
            break
    name_of = {} if tag_of is None else {tag: name for name, tag in tag_of.items()}
    note = flow2d.corner_note([(name_of.get(a, a), name_of.get(b, b)) for a, b in pairs], f"{_entry(doc)[2]}.prescribed_velocity")
    if note is not None:
        doc.diagnostics.append(note)


def field_bytes(instants, dofs, vertices, d) -> int:
    """The estimated size of the saved fields: 8 bytes x instants x (d dofs + vertices)."""
    return 8 * int(instants) * (d * int(dofs) + int(vertices))


def check_field_size(doc, dofs, vertices, d):
    _name, _p, path, kind = _entry(doc)
    instants = len(study_times(doc))
    size = field_bytes(instants, dofs, vertices, d)
    if size > MAXIMUM_FIELD_BYTES:
        _refuse(f"{path}: the saved fields would take about {size / 1024 ** 3:.3g} GiB ({instants:,} instants x "
                f"({d} x {int(dofs):,} velocity dofs + {int(vertices):,} pressure nodes) x 8 bytes); the limit is "
                f"{MAXIMUM_FIELD_BYTES / 1024 ** 3:g} GiB. Take fewer study times or a coarser mesh.", path,
                "E-DOMAIN")


def solver_arguments2d(doc, mesh, region_materials):
    """``(keyword arguments of the 2D engine, corner points taken)`` of a validated document on its solve mesh."""
    materials = doc.si.get("materials") or {}
    traction, body, initial = _loads(doc, 2)
    _name, p, path = common.entry(doc)
    where = f"{path}.prescribed_velocity"
    refuse_contradictions(mesh.boundary_edges.__getitem__, velocity_profile.on_mesh(mesh, p["prescribed_velocity"], where),
                          where)
    velocity, taken = boundary_velocities(doc, mesh).arguments(study_times(doc)[0])

    def initial_velocity(x, y, v=initial):
        out = np.empty(np.broadcast(np.asarray(x), np.asarray(y)).shape + (2,))
        out[...] = v
        return out
    kwargs = {"mass_density": {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()},
              "dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              "time": study_times(doc), "initial_velocity": initial_velocity,
              "prescribed_velocity": velocity,
              "traction": {tag: _field2d(v) for tag, v in traction.items()} or None,
              "body_force_density": None if body is None else _field2d(body)}
    return kwargs, taken


def solver_arguments3d(doc, quadratic, region_materials, tag_of):
    """``(keyword arguments of the 3D engine, corner points taken)`` on the ``QuadraticMesh3D`` of the solve."""
    materials = doc.si.get("materials") or {}
    traction, body, initial = _loads(doc, 3)
    velocity, taken = boundary_velocities(doc, quadratic, tag_of).arguments(study_times(doc)[0])

    def initial_velocity(points, v=initial):
        out = np.empty((len(np.asarray(points).reshape(-1, 3)), 3))
        out[...] = v
        return out
    kwargs = {"mass_density": {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()},
              "dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              "time": study_times(doc), "initial_velocity": initial_velocity,
              "prescribed_velocity": velocity,
              "traction": {tag_of[b]: _field3d(v) for b, v in traction.items()} or None,
              "body_force_density": None if body is None else _field3d(body)}
    p = _entry(doc)[1]
    for key in ("solver", "schur_complement"):
        if p.get(key) is not None:
            kwargs[key] = p[key]
    return kwargs, taken


def _edge_count(triangles) -> int:
    t = np.asarray(triangles, dtype=np.int64)
    pairs = np.sort(t[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    return int(len(np.unique(pairs, axis=0)))


def _sampled(parts, times) -> np.ndarray:
    """(K, d): a vector value (``parts_of``) at the K ``times``; (1, d) when nothing in it changes."""
    return np.array([vector_at(parts, t) for t in times]) if timed(parts) else vector_at(parts, 0.0)[None]


def _most(parts, times):
    """What ``flow2d.duct_of`` asks of a 2D velocity: each component's largest size over the ``times`` (zero: always zero)."""
    if isinstance(parts, velocity_profile.Profile):
        if parts.mean is None:                                   # a table of points, constant in time
            return parts.at()
        parts = parts.mean
    return np.abs(_sampled(parts, times)).max(axis=0).tolist()


def prescribed_velocities(doc, tag_of=None) -> dict:
    """``{name or tag: (K, d) or (1, d)}`` m/s at the solved instants ``time[1:]``; a 2D velocity profile is left as it is given."""
    _name, p, _path, kind = _entry(doc)
    times = study_times(doc)[1:]
    return {b if tag_of is None else tag_of[b]: v if velocity_profile.is_profile(v) else _sampled(parts_of(v, DIMENSION[kind]), times)
            for b, v in p["prescribed_velocity"].items()}


def expected_duct_flow(doc, mesh=None, tag_of=None, fluid=None):
    """``flow2d.largest`` of the flow the document prescribes in a straight duct, before the solve, or None: in 3D on ``mesh`` (or,
    without one, of a lone slab), in 2D of a whole rectangle."""
    _name, _p, _path, kind = _entry(doc)
    times = study_times(doc)
    given = prescribed_velocities(doc, tag_of)
    if kind == NS3D:
        if mesh is None:
            flows = straight_duct3d.expected(doc, given)
        else:
            duct = fluid and straight_duct3d.find(mesh, given)
            speed = duct and straight_duct3d.prescribed_speed(mesh, duct, given)
            flows = None if speed is None else [straight_duct3d.flow_values(duct, v, *fluid) for v in np.atleast_1d(speed)]
    else:
        most = {b: v if isinstance(v, dict) else np.abs(v).max(axis=0).tolist() for b, v in given.items()}
        peak = flow2d.expected_duct_flow(doc, velocities=most)
        if peak is None:
            return None
        normal = {"left": 0, "right": 0, "bottom": 1, "top": 1}
        speeds = functools.reduce(np.maximum, [np.abs(v[:, normal[b]]) for b, v in given.items()])     # a wall gives zero
        flows = [{**peak, "mean_speed": float(v), "reynolds_number": peak["reynolds_number"] * float(v) / peak["mean_speed"]}
                 for v in speeds] if peak["mean_speed"] > 0 else None
    return flow2d.largest(flows * (len(times) - 1) if flows and len(flows) == 1 else flows, times)


def _convergence_refusal(exc, path, duct):
    history = getattr(exc, "history", ())
    last = f"; last normalized residual {history[-1]:.3g}" if history else ""
    index = getattr(exc, "time_index", None)
    raise DocumentError(f"{path}: the Newton iteration of the step to time index {index} does not converge ({exc}; "
                        f"{len(history)} solves{last}); the Reynolds number or the step may be too large: take smaller "
                        "steps, lower the velocity or the density, or raise the viscosity" + flow2d.added_words(duct),
                        path=path, code="E-DOMAIN") from exc


def prepare2d(doc, meshed=None):
    """``(solve mesh, region materials, kwargs, corner points taken, split count, mesh seconds)``; ``meshed``, when
    given, is ``transient_flow2d_mesh(doc)`` (its mesh is not made again, and takes no mesh seconds)."""
    _name, p, _path, _kind = _entry(doc)
    if meshed is None:
        region_mesh, region_materials, mesh_seconds = common.mesh(doc)
    else:
        (region_mesh, region_materials), mesh_seconds = meshed, 0.0
    flow2d._refuse_missing_edges(doc, region_mesh)
    mesh, split = flow2d.split_corner_triangles(region_mesh, list(p["prescribed_velocity"]))
    check_field_size(doc, len(mesh.nodes) + _edge_count(mesh.triangles), len(mesh.nodes), 2)
    kwargs, taken = solver_arguments2d(doc, mesh, region_materials)
    return mesh, region_materials, kwargs, taken, split, mesh_seconds


def prepare3d(doc):
    """``(solve Mesh3D, QuadraticMesh3D, route, region materials, kwargs, taken, split, tag_of, mesh seconds)``."""
    from galerkin import QuadraticMesh3D
    from . import thermal3d as t3
    from .geometry_document import GeometryError
    _name, p, _path, _kind = _entry(doc)
    t0 = time.perf_counter()
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    tagged, tag_of = flow3d.tagged_mesh(doc, mesh, built)
    solve_mesh, split = flow3d.split_corner_tetrahedra(tagged, [tag_of[b] for b in p["prescribed_velocity"]])
    quadratic = QuadraticMesh3D(solve_mesh)
    unknowns = 3 * int(quadratic.num_nodes) + int(solve_mesh.num_nodes)
    from galerkin.navier_stokes3d import cell_stretch
    flow3d.check_solver_size(doc, NS3D, unknowns, f"{int(quadratic.num_nodes):,} P2 velocity nodes × 3 + "
                             f"{int(solve_mesh.num_nodes):,} pressure nodes", steps=len(study_times(doc)) - 1,
                             stretch=cell_stretch(solve_mesh), shape=flow3d.compactness(solve_mesh))
    flow3d.check_stretch(doc, NS3D, solve_mesh)
    check_field_size(doc, quadratic.num_nodes, solve_mesh.num_nodes, 3)
    region_materials = t3._region_materials(doc, mesh)
    kwargs, taken = solver_arguments3d(doc, quadratic, region_materials, tag_of)
    flow3d.check_viscosity_contrast(doc, NS3D, kwargs["dynamic_viscosity"])
    return solve_mesh, quadratic, route, region_materials, kwargs, taken, split, tag_of, time.perf_counter() - t0


def transient_flow2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``flow.transient_navier_stokes2d`` document: the region mesh ``run`` meshes
    (before its corner split) and the region materials; a name without mesh edges is refused, as by ``run``."""
    doc = _document_of(doc)
    _name, _p, path, kind = _entry(doc)
    if kind != NS2D:
        raise DocumentError(f"{path}.type: transient_flow2d_mesh takes {NS2D}, not {kind}", path=f"{path}.type",
                            code="E-CONTRACT")
    region_mesh, region_materials, _seconds = common.mesh(doc)
    flow2d._refuse_missing_edges(doc, region_mesh)
    return region_mesh, region_materials


def solve_transient_flow2d(doc, meshed, verbose=False):
    """Solve a ``flow.transient_navier_stokes2d`` document on ``meshed`` = ``transient_flow2d_mesh(doc)``: the corner
    split, galerkin's time steps and the result, as ``run`` does on the same mesh (equal arrays)."""
    doc = _document_of(doc)
    _name, _p, path, kind = _entry(doc)
    if kind != NS2D:
        raise DocumentError(f"{path}.type: solve_transient_flow2d takes {NS2D}, not {kind}", path=f"{path}.type",
                            code="E-CONTRACT")
    return _run(doc, verbose, meshed)


def _document_of(doc):
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return doc


def run(doc, verbose=True):
    doc.validate()
    return _run(doc, verbose, None)


def _run(doc, verbose, meshed):
    doc = doc.copy()
    doc.validate()
    _name, _p, path, kind = _entry(doc)
    if kind == NS2D:
        from galerkin.transient_navier_stokes import (TransientNavierStokesConvergenceError as Diverged,
                                                      solve_transient_navier_stokes as engine)
        mesh, region_materials, kwargs, taken, split, mesh_seconds = prepare2d(doc, meshed)
        solve_on, route, quadratic, tag_of = mesh, "region", None, None
    else:
        from galerkin.transient_navier_stokes3d import (TransientNavierStokes3DConvergenceError as Diverged,
                                                        solve_transient_navier_stokes_3d as engine)
        (mesh, quadratic, route, region_materials, kwargs, taken, split, tag_of,
         mesh_seconds) = prepare3d(doc)
        solve_on = quadratic
    memory = None
    if kind == NS3D and flow3d.solver_of(_p) != "direct":
        memory = flow3d.memory_record(NS3D, flow3d.solver_of(_p), 3 * int(quadratic.num_nodes) + int(mesh.num_nodes))
        if verbose:
            print(flow3d.memory_line(memory))
    start = time.perf_counter()
    try:
        with flow3d.cells_across_noted(doc):
            solved = engine(solve_on, **kwargs)
    except Diverged as exc:
        if "iterative linear solve did not converge" in str(exc):
            raise DocumentError(f"{path}.solver: {exc}", path=f"{path}.solver", code="E-DOMAIN") from exc
        _convergence_refusal(exc, path, lambda: expected_duct_flow(doc) if kind == NS2D else expected_duct_flow(
            doc, mesh, tag_of, flow3d.fluid_of(doc, region_materials)))
    except ImportError as exc:                       # galerkin's AMGUnavailableError: PyAMG went missing
        raise DocumentError(f"{path}.solver: {exc}", path=f"{path}.solver", code="E-DEPENDENCY-MISSING") from exc
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = TransientFlowRunResult(doc, mesh, quadratic, route, region_materials, kwargs, taken, solved,
                                    {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [], split, tag_of,
                                    memory)
    result.flag_prescribed_flow()
    flow2d.flag_laminar_limit_in_time(doc, result.duct_flow)
    flag_corner_maxima(doc, solve_on, taken, tag_of)
    result.flag_long_steps()
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

def exterior_flux_parts(nodes, cells, velocity, d):
    """``(F,)`` exact integrals of u . n (n outward) over each exterior edge (2D) or face (3D) of the P2 field
    ``velocity`` (N + E, d) on the P2 cells (T, 6) or (T, 10) with coordinates ``nodes`` (N + E, d)."""
    cells = np.asarray(cells, dtype=np.int64)
    if d == 2:
        local = [(0, 1, 3), (1, 2, 4), (2, 0, 5)]                      # (a, b, midpoint) of the tri6 edges
        sides = np.concatenate([cells[:, list(e)] for e in local])
        opposite = np.concatenate([cells[:, [2]], cells[:, [0]], cells[:, [1]]])[:, 0]
        key = np.sort(sides[:, :2], axis=1)
        _u, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        once = counts[inverse.ravel()] == 1
        sides, opposite = sides[once], opposite[once]
        a, b = nodes[sides[:, 0]], nodes[sides[:, 1]]
        tangent = b - a
        normal = np.column_stack([tangent[:, 1], -tangent[:, 0]])     # length-scaled
        flip = np.einsum("ij,ij->i", normal, nodes[opposite] - a) > 0
        normal[flip] *= -1.0
        un = [np.einsum("ij,ij->i", velocity[sides[:, k]], normal) for k in range(3)]
        return (un[0] + un[1] + 4.0 * un[2]) / 6.0                     # Simpson: exact for the quadratic u . n
    local = [((0, 1, 2), (4, 5, 6), 3), ((0, 1, 3), (4, 8, 7), 2), ((0, 2, 3), (6, 9, 7), 1),
             ((1, 2, 3), (5, 9, 8), 0)]                                # (corners, edge midpoints, opposite vertex)
    faces = np.concatenate([cells[:, list(c)] for c, _m, _o in local])
    mids = np.concatenate([cells[:, list(m)] for _c, m, _o in local])
    opposite = np.concatenate([cells[:, o] for _c, _m, o in local])
    key = np.sort(faces, axis=1)
    _u, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    once = counts[inverse.ravel()] == 1
    faces, mids, opposite = faces[once], mids[once], opposite[once]
    a, b, c = (nodes[faces[:, k]] for k in range(3))
    normal = 0.5 * np.cross(b - a, c - a)                              # area-scaled
    flip = np.einsum("ij,ij->i", normal, nodes[opposite] - a) > 0
    normal[flip] *= -1.0
    # the edge-midpoint rule is exact for quadratics on a triangle
    return sum(np.einsum("ij,ij->i", velocity[mids[:, k]], normal) for k in range(3)) / 3.0


@dataclass
class TransientFlowRunResult:
    """A transient flow result in SI: ``solved`` is galerkin's ``TransientNavierStokesResult`` (2D, per metre of
    depth) or ``TransientNavierStokes3DResult``; ``mesh`` is the mesh it was solved on (after the corner split)."""
    doc: Document
    mesh: object
    quadratic: object
    route: str
    region_materials: dict
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list
    split_corner_elements: int = 0
    #: 3D: boundary name -> the face tag galerkin was given
    tag_of: dict = None
    #: 3D with an iterative solver: the memory estimate and what it was compared with
    memory: dict = None

    @property
    def physics_type(self) -> str:
        return _entry(self.doc)[3]

    @property
    def dimension(self) -> int:
        return DIMENSION[self.physics_type]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.physics_type]

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.solved.time, dtype=float)

    @property
    def velocity(self) -> np.ndarray:
        """(instants, N + E, d) m/s at the P2 nodes: the vertices, then the midpoints of ``edges``."""
        return np.asarray(self.solved.velocity, dtype=float)

    @property
    def pressure(self) -> np.ndarray:
        """(instants - 1, N) Pa at the vertices; ``pressure[k]`` belongs to ``time[k + 1]``."""
        return np.asarray(self.solved.pressure, dtype=float)

    @property
    def edges(self) -> np.ndarray:
        return np.asarray(self.solved.edges, dtype=np.int64)

    @property
    def node_coordinates(self) -> np.ndarray:
        """(N + E, d) m: the vertices, then the midpoints of ``edges`` (the P2 nodes)."""
        if self.dimension == 3:
            return np.asarray(self.quadratic.nodes, dtype=float)
        p = np.asarray(self.mesh.nodes, dtype=float)
        e = self.edges
        return np.concatenate([p, 0.5 * (p[e[:, 0]] + p[e[:, 1]])])

    @property
    def cells(self) -> np.ndarray:
        """(T, 6) P2 triangles or (T, 10) P2 tetrahedra: the vertices, then the midpoints of the local edges
        (0, 1), (1, 2), (2, 0) (and (0, 3), (1, 3), (2, 3))."""
        if self.dimension == 3:
            return np.asarray(self.quadratic.tets, dtype=np.int64)
        t = np.asarray(self.mesh.triangles, dtype=np.int64)
        n = len(self.mesh.nodes)
        index = {(int(a), int(b)): n + i for i, (a, b) in enumerate(self.edges.tolist())}
        mids = [[index[(min(int(r[x]), int(r[y])), max(int(r[x]), int(r[y])))] for x, y in ((0, 1), (1, 2), (2, 0))]
                for r in t]
        return np.column_stack([t, np.asarray(mids, dtype=np.int64).reshape(-1, 3)])

    def _names(self, values) -> dict:
        """{boundary name: value} of a {tag: value} map of the engine (3D: through ``tag_of``)."""
        if self.tag_of is None:
            return {tag: values[tag] for tag in values}
        return {b: values[t] for b, t in self.tag_of.items() if t in values}

    @property
    def boundary_names(self) -> list:
        """The names whose flow rates the summary reports: every name of the entry, then the stress-free boundaries
        of ``I-DEFAULT-BOUNDARY`` that the mesh holds."""
        _name, p, path, _kind = _entry(self.doc)
        names = [*p["prescribed_velocity"], *(p.get("traction") or {})]
        prefix = f"{path}.traction."
        for dg in self.doc.diagnostics:
            if dg.code == "I-DEFAULT-BOUNDARY" and dg.path.startswith(prefix):
                tag = dg.path[len(prefix):]
                if tag not in names:
                    names.append(tag)
        return names

    @property
    def flow_rate(self) -> dict:
        """{boundary name: (instants,)} outward m^2/s per metre of depth (2D) or m^3/s (3D)."""
        values = self.solved.volumetric_flow_rate_per_depth if self.dimension == 2 else self.solved.volumetric_flow_rate
        mine = self._names(values)
        if self.dimension == 3:              # a default (stress-free) boundary is a face tag of the mesh itself
            mine.update({t: values[t] for t in self.boundary_names if t not in mine and t in values})
        return {b: np.asarray(mine[b], dtype=float) for b in self.boundary_names if b in mine}

    @functools.cached_property
    def prescribed_flow(self) -> dict:
        """What each name whose prescribed velocity has a net flow at some time carries: ``requested`` and ``actual``,
        (instants - 1,) outward m^2/s (2D) or m^3/s (3D), row k at ``time[k + 1]`` (the first time holds the initial
        velocity), and what was changed for it (``BoundaryVelocities``): in 3D ``velocity_factor``, (instants - 1,), and
        ``corrected_points``, in 2D ``corrected_points`` and ``uncorrected_points``, the largest over the times."""
        steps, rates = self.time[1:], self.flow_rate
        velocities = boundary_velocities(self.doc, self.mesh if self.dimension == 2 else self.quadratic, self.tag_of)
        names = {tag: b for b, tag in zip(_entry(self.doc)[1]["prescribed_velocity"], velocities.prescribed)}
        out, seen = {}, {}
        for k, t in enumerate(steps):
            values = velocities.values(t)
            key = tuple(values.values())
            if key not in seen:
                changed = velocities.at(t)[2]
                if self.dimension == 2:
                    seen[key] = {tag: (f["requested"], None, f["corrected_points"], f["uncorrected_points"])
                                 for tag, f in changed.items()}
                else:
                    seen[key] = {tag: (v, *changed.get(tag, (1.0, 0)), 0)
                                 for tag, v in flow3d.requested_flow(self.mesh, values).items()}
            for tag, (requested, factor, corrected, uncorrected) in seen[key].items():
                entry = out.setdefault(names[tag], {
                    "requested": np.zeros(len(steps)), "actual": rates[names[tag]][1:],
                    **({"velocity_factor": np.ones(len(steps))} if self.dimension == 3 else {}), "corrected_points": 0,
                    **({"uncorrected_points": 0} if self.dimension == 2 else {})})
                entry["requested"][k] = requested
                entry["corrected_points"] = max(entry["corrected_points"], corrected)
                if self.dimension == 3:
                    entry["velocity_factor"][k] = factor
                else:
                    entry["uncorrected_points"] = max(entry["uncorrected_points"], uncorrected)
        return {b: out[b] for b in names.values() if b in out}

    @functools.cached_property
    @flow2d.duct_kept
    def duct_flow(self):
        """``flow2d.largest`` of the solved flow of one fluid in one straight duct (``flow2d.duct_of``, ``straight_duct3d.find``): the
        largest mean speed over ``time[1:]``, the first time holding the given start; else None."""
        fluid = flow3d.fluid_of(self.doc, self.region_materials)
        if fluid is None:
            return None
        velocity, count = self.velocity[1:], len(self.mesh.nodes)
        if self.dimension == 3:
            duct = straight_duct3d.find(self.mesh, prescribed_velocities(self.doc, self.tag_of))
            if duct is None:
                return None
            flows = [straight_duct3d.flow_values(duct, v, *fluid) for v in duct.mean_speed(count, self.edges, velocity)]
        else:
            parts = boundary_velocities(self.doc, self.mesh).prescribed
            found = flow2d.duct_of(self.mesh, {b: _most(v, self.time[1:]) for b, v in parts.items()}, False)
            if found is None:
                return None
            shape, diameter, area, inflow = found
            speeds = flow2d.end_speeds(self.mesh.nodes, self.edges, velocity, inflow, area)
            flows = [{"shape": shape, "hydraulic_diameter": diameter, "mean_speed": float(v),
                      "reynolds_number": float(fluid[0]) * float(v) * diameter / float(fluid[1])} for v in speeds]
        return flow2d.largest(flows, self.time)

    def flag_prescribed_flow(self):
        """``W-PRESCRIBED-FLOW`` at a name whose solved flow rate is off the prescribed one at some time by more than
        ``flow2d.FLOW_RATE_LIMIT`` of the largest it prescribes over the times, and at a name without a prescribed flow
        that leaks more than that share of the largest prescribed flow rate (``flow2d.wall_leaks``); nothing is refused."""
        from physmat.units import Diagnostic
        _name, p, path, _kind = _entry(self.doc)
        unit, flows, steps = "m^2/s" if self.dimension == 2 else "m^3/s", self.prescribed_flow, self.time[1:]

        def warn(name, text):
            self.doc.diagnostics.append(Diagnostic("W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{name}", text))

        for name, flow in flows.items():
            off = flow["actual"] - flow["requested"]
            k = int(np.argmax(np.abs(off)))
            share = abs(float(off[k])) / float(np.max(np.abs(flow["requested"])))
            if share > flow2d.FLOW_RATE_LIMIT:
                told = told_apart(float(flow['actual'][k]), float(flow['requested'][k]))
                warn(name, f"the solved flow rate through {name!r} at {float(steps[k]):.6g} s is "
                           f"{told[0]} {unit}, not the {told[1]} {unit} of its "
                           f"prescribed velocity: the difference is {100 * share:.3g} % of the largest flow rate it "
                           "prescribes. The points it shares with a boundary written before it keep that boundary's "
                           "velocity, and it has too few elements to make up for it. Use a finer mesh near the walls, or, only "
                           f"if the walls are parallel to its velocity, write {name!r} before them in prescribed_velocity")
        peak = {b: int(np.argmax(np.abs(self.flow_rate[b][1:]))) for b in p["prescribed_velocity"]}
        largest = {b: {"requested": float(np.max(np.abs(f["requested"])))} for b, f in flows.items()}
        for name, rate, share in flow2d.wall_leaks({b: float(self.flow_rate[b][1:][k]) for b, k in peak.items()}, largest):
            warn(name, f"at {float(steps[peak[name]]):.6g} s " + flow2d.leak_text(name, f"{rate:.6g} {unit}", share))

    def flag_long_steps(self):
        """``W-TIME-STEP`` (``time_step_error``) for the velocities. Not judged with a prescribed flow through a boundary: an
        incompressible flow jumps when that is switched on, and the first step's change is then no error of the step."""
        from .time_step_error import time_step_note
        if self.prescribed_flow:
            return
        velocity, nodes = self.velocity, self.node_coordinates
        fluids = [self.doc.si["materials"][m] for m in set(self.region_materials.values())]
        slowest = min(float(m["dynamic_viscosity"]) / float(m["mass_density"]) for m in fluids)
        p = _entry(self.doc)[1]
        held = self._prescribed_nodes(p["prescribed_velocity"])
        changing = bool(_tables(p, self.dimension))
        note = time_step_note(self.time, velocity, span=float(np.sqrt((velocity ** 2).sum(axis=-1)).max()), what="velocity", unit="m/s",
                              scheme="bdf2", memory=4 * float(np.sum(np.ptp(nodes, axis=0) ** 2)) / (np.pi ** 2 * slowest),
                              exact=np.broadcast_to(held[:, None], velocity[0].shape), changing=changing)
        if note is not None:
            self.doc.diagnostics.append(note)

    def _prescribed_nodes(self, names) -> np.ndarray:
        """(N + E,) whether the velocity of a P2 node is given: it follows its table exactly, whatever the step."""
        held = np.zeros(len(self.node_coordinates), dtype=bool)
        if self.dimension == 3:
            for name in names:
                held[np.unique(self.quadratic.tagged_faces[self.tag_of[name]])] = True
            return held
        given = np.concatenate([np.sort(np.asarray(self.mesh.boundary_edges[name], dtype=np.int64), axis=1) for name in names])
        held[np.unique(given)] = True
        size = len(self.mesh.nodes)
        held[size + np.flatnonzero(np.isin(np.sort(self.edges, axis=1) @ [size, 1], given @ [size, 1]))] = True
        return held

    @property
    def wall_force(self) -> dict:
        """{prescribed_velocity name: (instants - 1, d)} the force the fluid exerts, N/m (2D) or N (3D); row k
        belongs to ``time[k + 1]``."""
        values = self.solved.wall_force_per_depth if self.dimension == 2 else self.solved.wall_force
        mine = self._names(values)
        _name, p, _path, _kind = _entry(self.doc)
        return {b: np.asarray(mine[b], dtype=float) for b in p["prescribed_velocity"] if b in mine}

    @property
    def mass_balance_residual(self) -> np.ndarray:
        """(instants,) |sum over exterior edges or faces of int u . n| / sum of |int u . n| (0 when nothing flows)."""
        nodes, cells, d = self.node_coordinates, self.cells, self.dimension
        out = []
        for u in self.velocity:
            parts = exterior_flux_parts(nodes, cells, u, d)
            total = float(np.sum(np.abs(parts)))
            out.append(abs(float(np.sum(parts))) / total if total > 0 else 0.0)
        return np.asarray(out)

    def arrays(self) -> dict:
        d = self.dimension
        cells = "triangles" if d == 2 else "tetrahedra"
        one = "triangle" if d == 2 else "tetrahedron"
        return {"node_coordinates": self.node_coordinates, cells: self.cells,
                f"{one}_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "edges": self.edges, "time": self.time, "velocity": self.velocity, "pressure": self.pressure}

    def field_specs(self) -> dict:
        d = self.dimension
        comps = list(COMPONENTS[:d])
        nodes, cells = self.node_coordinates, self.cells
        name = "triangles" if d == 2 else "tetrahedra"
        one = "triangle" if d == 2 else "tetrahedron"
        nt = len(self.time)
        nv = len(self.mesh.nodes)
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": list(nodes.shape),
                                     "components": comps},
                name: {"quantity": None, "location": f"{one}_connectivity", "shape": list(cells.shape)},
                f"{one}_regions": {"quantity": None, "location": name, "shape": [len(cells)]},
                "edges": {"quantity": None, "location": "edge_connectivity", "shape": list(self.edges.shape)},
                "time": {"quantity": "time", "location": "requested_times", "shape": [nt], "time_axis": "time"},
                "velocity": {"quantity": "velocity", "location": "nodes", "shape": [nt, len(nodes), d],
                             "components": comps, "time_axis": "time"},
                "pressure": {"quantity": "pressure", "location": "vertices", "shape": [nt - 1, nv],
                             "time_axis": "time[1:]"}}

    def result_lines(self) -> list:
        d = self.dimension
        t = self.time
        cells = "triangles" if d == 2 else "tetrahedra"
        unit = "m^2/s" if d == 2 else "m^3/s"
        speed = np.linalg.norm(self.velocity, axis=2).max(axis=1)
        lines = [f"mesh: {len(self.mesh.nodes)} vertices, {len(self.cells)} {cells}, {len(self.edges)} edges (P2 "
                 f"velocity, P1 pressure); {self.split_corner_elements} corner "
                 f"{'triangle' if d == 2 else 'tetrahedron'}(s) split",
                 f"{len(t) - 1} BDF2 steps of {float(t[1] - t[0]):.6g} s from {float(t[0]):.6g} s to "
                 f"{float(t[-1]):.6g} s; {int(self.solved.iteration_count)} Newton solves",
                 f"velocity magnitude at the last time up to {float(speed[-1]):.8g} m/s; pressure at the last time "
                 f"{float(self.pressure[-1].min()):.8g} to {float(self.pressure[-1].max()):.8g} Pa"]
        lines.append("outward volumetric flow rate at the last time: " + ", ".join(
            f"{b} {float(v[-1]):.8g} {unit}" for b, v in self.flow_rate.items()))
        for b, flow in self.prescribed_flow.items():
            if flow["corrected_points"]:
                lines.append(f"prescribed flow rate at the last time: {b} {float(flow['requested'][-1]):.8g} {unit}, solved "
                             f"{float(flow['actual'][-1]):.8g}; the velocity normal to it is changed at "
                             f"{flow['corrected_points']} points, because its edge keeps another boundary's velocity")
        lines.append("force of the fluid at the last time: " + ", ".join(
            f"{b} [{', '.join(f'{float(c):.8g}' for c in v[-1])}] {'N/m' if d == 2 else 'N'}"
            for b, v in self.wall_force.items()))
        lines.append(f"largest relative mass balance residual {float(np.max(self.mass_balance_residual)):.3g}")
        lines += flow2d.duct_line(self.duct_flow, self)
        lines += flow3d.solver_lines(_entry(self.doc)[1], self.solved, self.memory)
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s, d = self.doc, self.solved, self.dimension
        name, _p, _path, kind = _entry(doc)
        cells = "triangles" if d == 2 else "tetrahedra"
        regions = np.asarray(self.mesh.regions)
        force_q = "wall_force_per_depth" if d == 2 else "wall_force"
        flow_q = "volumetric_flow_rate_per_depth" if d == 2 else "volumetric_flow_rate"
        t = self.time
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], cells: int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"vertices": int(len(self.mesh.nodes)), cells: int(len(self.cells)),
                        "edges": int(len(self.edges)),
                        "boundary_tags": sorted(self.mesh.boundary_edges if d == 2 else self.mesh.tagged_faces)},
               "corner_points_taken_from": self.corner_points_taken_from,
               f"split_corner_{cells}": self.split_corner_elements,
               "other_boundaries": "stress-free (traction 0)",
               "time_integration": "bdf2 (one backward Euler step first)",
               "steps": int(len(t) - 1),
               "time": ta(t, "time"),
               "pressure_time_axis": "pressure[k] belongs to time[k + 1]",
               flow_q: {b: ta(v, flow_q) for b, v in self.flow_rate.items()},
               "prescribed_flow": {b: {q: ta(v, flow_q) if q in ("requested", "actual") else
                                       [float(x) for x in v] if q == "velocity_factor" else int(v) for q, v in f.items()}
                                   for b, f in self.prescribed_flow.items()},
               "prescribed_flow_time_axis": "row k belongs to time[k + 1]"}
        if d == 2:
            from .thermal_regions import depth_03
            depth = depth_03(doc)
            if depth is not None:
                out["volumetric_flow_rate"] = {b: ta(np.asarray(v) * depth, "volumetric_flow_rate")
                                               for b, v in self.flow_rate.items()}
        unit = ta([], force_q)["unit"]
        out[force_q] = {b: {"unit": unit, "values": [[float(c) for c in row] for row in v]}
                        for b, v in self.wall_force.items()}
        out["wall_force_rule"] = ("minus the consistent reactions of the velocity dofs on the name's edges or faces, "
                                  "at time[k + 1]; a dof two names share counts in both")
        out["mass_balance_residual"] = ta(self.mass_balance_residual, "relative_conservation_residual")
        out["newton_residuals"] = [float(r) for r in s.newton_residuals]
        out["iteration_count"] = int(s.iteration_count)
        out.update(flow3d.solver_summary(_entry(doc)[1], s, self.memory))
        out.update(flow2d.duct_summary(self.duct_flow))
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{self.physics_type} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path, kind = _entry(doc)
    d = DIMENSION[kind]

    def value(where):
        raw = doc.authored(where)
        return "a table per component" if isinstance(raw, dict) and set(raw) <= set(COMPONENTS) else shown(doc, where)
    loads = ["prescribed velocity " + ", ".join(f"{t} {value(f'{path}.prescribed_velocity.{t}')}"
                                                for t in p["prescribed_velocity"])]
    if p.get("traction"):
        loads.append("traction " + ", ".join(f"{t} {value(f'{path}.traction.{t}')}" for t in p["traction"]))
    if p.get("body_force_density") is not None:
        loads.append(f"body_force_density {value(f'{path}.body_force_density')}")
    times = doc.si["study"]["time"]
    return "\n".join([
        f"{doc.si['name']} (openphysics 0.3)",
        f"  physics {name}: {kind}, transient Navier–Stokes flow "
        f"({'planar, per depth' if d == 2 else 'in a 3d component'}), Taylor–Hood P2–P1, BDF2 with Newton steps",
        f"  {'; '.join(loads)}; other boundaries stress-free; a point two prescribed_velocity names hold takes the "
        "first name's value",
        f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s; element_size "
        f"{shown(doc, 'mesh.element_size')}",
        "  output: velocity (m/s, P2) and pressure (Pa, P1) at every instant, flow rate and wall force per boundary, "
        "mass balance"])


def _reads_3d(tree) -> bool:
    """The reader keeps the component of a ``3d`` document (the 3D route meshes it)."""
    comps = (tree.get("geometry") or {}).get("components") if isinstance(tree, dict) else None
    return isinstance(comps, dict) and any(isinstance(c, dict) and c.get("dimension") == "3d" for c in comps.values())


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="transient_flow", types=frozenset(TYPES), precedence=67,
    validate=validate, run=run, summary=summary_text, result_types=(TransientFlowRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a flow stage; use run(document) for transient flow", slots=transient_flow_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=_reads_3d))
