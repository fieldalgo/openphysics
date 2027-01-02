# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.steady3d``: steady Joule heating on a ``3d`` geometry component (format 0.3).

The geometry, mesh routes and boundary selectors are those of ``thermal.steady3d``
(``simcase.thermal3d``): a lone slab ``layers`` feature takes ``meshine.extrude``, every other ``3d``
component ``build_mesh3d`` (meshloom, or meshloom's builder shapes). On that one mesh the kind solves

1. steady DC conduction, ``galerkin.solve_steady_electric_3d``: a constant ``electrical_conductivity``
   per material (S/m), ``prescribed_electric_potential`` (V) on outer faces, every other face
   electrically insulating;
2. steady heat, ``galerkin.solve_steady_heat_3d``: ``thermal_conductivity`` per material,
   ``prescribed_temperature``, ``inward_heat_flux`` and ``convection`` on outer faces, heated by the
   Joule power density J.E of step 1, one value per tetrahedron (a one-way coupling).

A material may give sigma(T) as the ``linear_resistivity`` record instead; the document then takes
``initial_temperature`` and ``iteration`` and the two steps are iterated by relaxed Picard
(``galerkin.steady_joule_heat3d``); a document with constant conductivities runs as before.

A Joule document takes no heat source of its own (the ``joule.steady2d`` rule). The result is saved as
``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as ``thermal.steady3d`` saves its
result (``docs/packages/simcase/joule_steady3d.md``).

``joule.transient3d`` (the same kind) adds ``study.time``, ``initial_temperature``,
``volumetric_heat_capacity``, sigma(T) as the ``linear_resistivity`` material record, a voltage window
on the study times and the Picard ``iteration`` block, and solves with
``galerkin.solve_transient_joule_heat_3d``; its heat history uses ``thermal.transient3d``'s keys
(``docs/packages/simcase/joule_transient3d.md``).

``electric.steady3d`` (the same kind) is step 1 alone: the conduction with constant conductivities on the
same mesh, with the same fixed potentials and the same call of ``galerkin.solve_steady_electric_3d``, and
no heat. It takes no thermal key and reads ``electrical_conductivity`` only; its result holds the electric
arrays of ``joule.steady3d`` under the same names (``docs/packages/simcase/electric_steady3d.md``). In a
multiphysics document it takes a node temperature through a coupling; a material may then give sigma(T), evaluated
on each tetrahedron's mean node temperature as ``joule.steady3d`` evaluates it, and ``initial_temperature`` is
what an accepted loop starts from (``docs/packages/simcase/multiphysics_document.md``).
"""

from __future__ import annotations

import copy
import re
import time

import numpy as np

from physmat.kernels import told_apart

from . import thermal3d as t3, thermal3d_natural
from ._preconditioner import PRECONDITIONERS, default_lines, preconditioned, solver_lines
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "joule.steady3d"
TRANSIENT = "joule.transient3d"
ELECTRIC = "electric.steady3d"
TYPES = (PHYSICS, TRANSIENT, ELECTRIC)
RESULT_FORMAT_03 = "joule.steady3d-result-v2"     # v2: reaction_heat_rate_by_boundary splits shared nodes
FIELD_LAYOUT_03 = "joule3d-p1-node-tet-regions-v1"
RESULT_FORMAT_ELECTRIC = "electric.steady3d-result-v1"
FIELD_LAYOUT_ELECTRIC = "electric3d-p1-node-tet-regions-v1"
ALLOWED_KEYS = frozenset({"type", "prescribed_electric_potential", "prescribed_temperature", "inward_heat_flux",
                          "convection"})
TRANSIENT_KEYS = ALLOWED_KEYS | {"initial_temperature", "electric_potential_window", "iteration"}
#: the keys ``joule.steady3d`` takes with a conductivity model (``linear_resistivity``) only
MODEL_KEYS = ("initial_temperature", "iteration")
#: the values of ``joule.steady3d`` ``iteration.method`` (galerkin.temperature_joule_heating.METHODS); absent
#: means ``"picard"``
ITERATION_METHODS = ("picard", "newton")
STEADY_KEYS = ALLOWED_KEYS | set(MODEL_KEYS) | {"preconditioner"}
ELECTRIC_KEYS = frozenset({"type", "prescribed_electric_potential", "preconditioner"})
#: the input port of ``electric.steady3d``, and the key the entry takes only while a coupling feeds it
COUPLED_TEMPERATURE, START_KEY = "temperature", "initial_temperature"
#: the keys of the heat solve, which ``electric.steady3d`` refuses by name
HEAT_KEYS = ("prescribed_temperature", "inward_heat_flux", "convection", "initial_temperature", "iteration")
CURRENT_SIGN = "inward_current: the current into the model through each fixed-potential key, positive into the model"
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "electric_potential": ("electric_potential", "nodes", None),
    "electric_field": ("electric_field", "tetrahedron_centroids", ["x", "y", "z"]),
    "current_density": ("current_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "joule_power_density": ("joule_power_density", "tetrahedron_centroids", None),
    "electric_prescribed_node_ids": (None, "electric_prescribed_nodes", None),
    "prescribed_electric_potential": ("prescribed_electric_potential", "electric_prescribed_nodes", None),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", ["x", "y", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),
    "thermal_prescribed_node_ids": (None, "thermal_prescribed_nodes", None),
    "prescribed_temperature": ("prescribed_temperature", "thermal_prescribed_nodes", None),
    # with a conductivity model only: T_i, the temperature sigma was evaluated at
    "evaluation_temperature": ("evaluation_temperature", "nodes", None),
}
#: the boundary keys of the entry and the words a refusal uses for each
LABELS = {"prescribed_electric_potential": "Fixed potential", "prescribed_temperature": "Fixed temperature",
          "inward_heat_flux": "Heat flux", "convection": "Convection"}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    out = []
    for kind in TYPES:
        out += _entry_slots(kind)
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["electrical_conductivity", "thermal_conductivity"],
                       TRANSIENT: ["electrical_conductivity", "thermal_conductivity", "volumetric_heat_capacity"],
                       ELECTRIC: ["electrical_conductivity"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of Joule documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of Joule documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of Joule documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _entry_slots(kind):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"], **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    insulating = "every outer face without a fixed potential is electrically insulating"
    if kind == ELECTRIC:
        no_heat = f"{ELECTRIC} solves the conduction only and takes no {{}}; {PHYSICS} solves the conduction and the heat"
        return [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
                obj("prescribed_electric_potential", required=True),
                q("prescribed_electric_potential.*", "prescribed_electric_potential"),
                refused("electrical_conductivity", f"{kind} takes electrical_conductivity from materials.<m>"),
                *(refused(key, no_heat.format(key)) for key in HEAT_KEYS if key != START_KEY),
                q(START_KEY, "initial_temperature",
                  coupled_input={"port": COUPLED_TEMPERATURE, "code": "E-CONTRACT",
                                 "message": no_heat.format(START_KEY)}),
                refused("thermal_conductivity", f"{kind} solves the conduction only and reads no thermal_conductivity"),
                refused("heat_source_density", f"{kind} solves the conduction only: it has no heat equation and takes "
                                               "no heat_source_density"),
                refused("inward_current_density", f"{kind} does not take inward_current_density yet; {insulating}",
                        "E-KEY-UNKNOWN"),
                refused("inward_current", f"a terminal total is not supported; {insulating}", "E-KEY-UNKNOWN"),
                {"pattern": f"{p}.preconditioner", "kind": "enum", "values": list(PRECONDITIONERS)}]
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("prescribed_electric_potential", required=True),
           q("prescribed_electric_potential.*", "prescribed_electric_potential"),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           refused("electrical_conductivity", f"{kind} takes electrical_conductivity from materials.<m>"),
           refused("thermal_conductivity", f"{kind} takes thermal_conductivity from materials.<m>"),
           refused("heat_source_density", "a Joule document is heated by its current only; an additional heat "
                                          "source is not supported"),
           refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body, so "
                                        "an outward value is written negated, such as \"-2 W/m^2\")", "E-KEY-UNKNOWN"),
           refused("inward_current_density", f"{kind} does not take inward_current_density yet; {insulating}",
                   "E-KEY-UNKNOWN"),
           refused("inward_current", f"a terminal total is not supported; {insulating}", "E-KEY-UNKNOWN")]
    if kind == PHYSICS:            # with a conductivity model only (validate_joule3d checks which)
        out += [q("initial_temperature", "initial_temperature"), obj("iteration"),
                {**q("iteration.relaxation_factor", "relaxation_factor"), "forms": ["BD", "AV"], "default": 0.5,
                 "default_reason": "dimensionless default: the Picard relaxation (joule.temperature2d's)"},
                q("iteration.temperature_tolerance", "temperature_tolerance", required=True),
                {**q("iteration.relative_tolerance", "relative_tolerance"), "forms": ["BD", "AV"], "default": 1e-10,
                 "default_reason": "dimensionless default of the nonlinear solve"},
                {**q("iteration.iteration_limit", "iteration_limit"), "forms": ["BC"], "default": 100,
                 "default_reason": "count default of the nonlinear solve"},
                {"pattern": f"{p}.iteration.method", "kind": "enum", "values": list(ITERATION_METHODS)},
                {"pattern": f"{p}.preconditioner", "kind": "enum", "values": list(PRECONDITIONERS)}]
    if kind == TRANSIENT:
        out += [q("initial_temperature", "initial_temperature", required=True),
                {"pattern": f"{p}.electric_potential_window", "kind": "quantity", "quantity": "time",
                 "forms": ["SL"], "range": True},
                obj("iteration", required=True),
                {**q("iteration.relaxation_factor", "relaxation_factor"), "forms": ["BD", "AV"], "default": 1.0,
                 "default_reason": "dimensionless default: the Picard relaxation"},
                q("iteration.temperature_tolerance", "temperature_tolerance", required=True),
                {**q("iteration.relative_tolerance", "relative_tolerance"), "forms": ["BD", "AV"], "default": 1e-10,
                 "default_reason": "dimensionless default of the nonlinear solve"},
                {**q("iteration.iteration_limit", "iteration_limit"), "forms": ["BC"], "default": 100,
                 "default_reason": "count default of the nonlinear solve"},
                refused("iteration.method", f"{kind} iterates by Picard only; remove iteration.method")]
    return out


def _tree_type(tree):
    """The physics type of the document's one entry, read from the raw tree, or None."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    types = [e.get("type") for e in physics.values() if isinstance(e, dict)] if isinstance(physics, dict) else []
    return types[0] if len(types) == 1 else None


def _refuse_03(tree):
    """A Joule 3D document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{_tree_type(tree) if _tree_type(tree) in TYPES else PHYSICS} takes a version 1 geometry "
                "block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        if _tree_type(tree) == TRANSIENT:
            return (f"geometry.components.{cname}.dimension",
                    f"{TRANSIENT} takes a 3d component; for 2d regions, joule.temperature2d solves steady Joule "
                    "heating with a conductivity model")
        if _tree_type(tree) == ELECTRIC:
            return (f"geometry.components.{cname}.dimension",
                    f"{ELECTRIC} takes a 3d component; 2d regions take electric.steady2d")
        return (f"geometry.components.{cname}.dimension",
                f"{PHYSICS} takes a 3d component; 2d regions take joule.steady2d")
    return None


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    kind = p["type"]
    if kind == ELECTRIC:
        extra = sorted(set(p) - ELECTRIC_KEYS - ({START_KEY} if coupled_temperature(doc) else set()))
        if extra:
            _refuse(f"{kind} does not take {extra[0]}; it takes prescribed_electric_potential and preconditioner",
                    f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
        return name, p, path
    allowed = TRANSIENT_KEYS if kind == TRANSIENT else STEADY_KEYS
    extra = sorted(set(p) - allowed)
    if extra:
        more = (", initial_temperature, electric_potential_window, iteration" if kind == TRANSIENT
                else ", and initial_temperature and iteration with a conductivity model")
        _refuse(f"{kind} does not take {extra[0]}; it takes prescribed_electric_potential, "
                f"prescribed_temperature, inward_heat_flux, convection{more}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    return name, p, path


def _conductors_only(doc) -> bool:
    """Whether the entry is solved on the regions that conduct: its heat goes to a conjugate heat entry."""
    from .mechanics3d import left_out_materials
    return bool(left_out_materials(doc))


def coupled_temperature(doc) -> bool:
    """Whether the entry's temperature comes through a coupling of a multiphysics document (``simcase.multiphysics``)."""
    return doc._resolution is not None and COUPLED_TEMPERATURE in doc._resolution.coupled_inputs


def _check_key(plan, comp, group, key, where):
    label = LABELS[group]
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"no tag of that name on the extrude route; expected one of {t3.plain(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, label)
    else:
        t3._boundary_faces(plan, comp, key, where, label)


def _conductors_surrounded(path, names):
    """Refuse the conductor of the regions ``names``, which has no outer face that could be a terminal."""
    one = names[0] if len(names) == 1 else f"the conductor of {', '.join(names[:-1])} and {names[-1]}"
    where = f"{path}.prescribed_electric_potential"
    _refuse(f"{where}: {one} has no outer face: other regions surround it. A terminal needs an outer face, so no potential "
            "can be given to it. Extend it to a face of the component, join it to a conductor that reaches one, or, where it "
            "carries no current, remove electrical_conductivity from its material", where)


def _no_conductor_face(where, key):
    _refuse(f"{where}: {key!r} has no face of a conductor; the current is solved in the regions whose material gives "
            "electrical_conductivity, so a fixed potential goes on an outer face of one", where, "E-SELECTION-UNKNOWN")


def _refuse_contact(one, other, at, where):
    """Refuse the contact without an area of the conducting regions ``one`` and ``other`` at the point ``at`` in metres."""
    who = f"two parts of the conductor {one}" if one == other else f"the conductors {one} and {other}"
    _refuse(f"{where}: {who} meet only along an edge or at a point near ({', '.join(f'{float(v):.4g}' for v in at)}) m. Such a "
            "contact has no area for a current to pass: what the elements would let through depends on the mesh and has no "
            "limit. Draw them so that they overlap or share a face there, or leave a gap or an insulator between them", where)


def _check_drawn_contacts(plan, conductors, where):
    """``_check_contacts`` before any mesh, where the region complex shows it: two conducting regions at one corner, with no way
    from one to the other through conducting regions by faces at that corner. A region is at a corner of another that lies on
    one of its edges along an axis. A face whose box holds the corner counts as one at it, so that nothing well drawn is
    refused. What is not seen here is left to the mesh: curved faces, other edges, a region that meets itself (the complex
    does not keep its inner faces), a route without a complex."""
    if plan.complex is None or getattr(plan.complex, "curved", False):
        return
    region = {c.index: c.region for c in plan.complex.cells if c.region in conductors}
    corners, edges, joints = set(), ([], [], []), ([], [], [])                             # lowest and highest corner, regions
    for face in plan.complex.faces:
        names = sorted({region[c] for side in face.sides for c in side if c in region})
        if not names:
            continue
        loops = [np.array([[float(v) for v in p] for p in loop]) for loop in face.loops]
        corners.update(tuple(p) for loop in loops for p in loop.tolist())
        for loop in loops:
            ends = np.stack([loop, np.roll(loop, -1, axis=0)])
            for low, high in zip(ends.min(axis=0), ends.max(axis=0)):
                if np.count_nonzero(low != high) == 1:
                    for kept, value in zip(edges, (low, high, names)):
                        kept.append(value)
        if len(names) > 1:
            points = np.concatenate(loops)
            for kept, value in zip(joints, (points.min(axis=0), points.max(axis=0), names)):
                kept.append(value)

    def at(boxes, p):
        low, high = boxes[:2]
        return [boxes[2][i] for i in np.flatnonzero(((low <= p) & (p <= high)).all(axis=1))]
    edges, joints = ([np.array(v).reshape(-1, 3) for v in kept[:2]] + [kept[2]] for kept in (edges, joints))
    for p in sorted(corners):
        here = sorted({name for names in at(edges, np.array(p)) for name in names})
        if len(here) < 2:
            continue
        near, reached, waiting = at(joints, np.array(p)), set(), here[:1]
        while waiting:
            name = waiting.pop()
            if name not in reached:
                reached.add(name)
                waiting += [other for names in near if name in names for other in names]
        for name in here:
            if name not in reached:
                _refuse_contact(here[0], name, np.array(p) * 1e-12, where)


def _check_contacts(mesh, where):
    """Refuse conductors, or two parts of one, that meet along an edge or at a point only (``contact_without_area``)."""
    from .contact_without_area import find
    found = find(mesh)
    if found is not None:
        _refuse_contact(*found[:2], found[2], where)


def _conductor_plan(doc, plan, comp, p, path):
    """``plan`` with the conducting regions alone: the entry's heat goes to a conjugate heat entry, whose fluids carry no
    current and whose solids may be insulators (``multiphysics._left_out_materials``)."""
    from . import mechanics3d as m3
    left = m3.left_out_materials(doc)
    kept = copy.copy(plan)
    kept.regions = {region: m for region, m in plan.regions.items() if m not in left}
    if not kept.regions:
        _refuse(f"{path}: no region conducts: no material of a region gives electrical_conductivity. Give it to the material "
                "that carries the current", path, "E-PROPERTY-MISSING")
    m3._check_surrounded(plan, kept.regions, path, refuse=_conductors_surrounded)
    _check_drawn_contacts(plan, kept.regions, f"{path}.prescribed_electric_potential")
    for key in p.get("prescribed_electric_potential") or {}:
        where = f"{path}.prescribed_electric_potential.{key}"
        if key == m3.INTERFACE:
            _refuse(f"{where}: {key!r} is the name of the faces between the conductors and the other regions; a fixed "
                    "potential needs an outer face", where)
        _check_key(plan, comp, "prescribed_electric_potential", key, where)
        if not m3._solid_faces(plan, comp, key, where, kept.regions)[0]:
            _no_conductor_face(where, key)
    return kept


def _conductor_open_tags(plan, comp, keys, path) -> dict:
    """``thermal3d.open_tags`` of the conductors' faces alone."""
    from . import mechanics3d as m3
    if plan.complex is None:
        return {tag: f"boundary {tag}" for tag in sorted(plan.tags)
                if tag not in keys and m3._solid_faces(plan, comp, tag, path, plan.regions)[0]}
    claimed = set().union(*(m3._solid_faces(plan, comp, key, path, plan.regions)[1] for key in keys))
    out = {}
    for tag in sorted(plan.tags):
        mine = m3._solid_faces(plan, comp, tag, path, plan.regions)[1]
        if tag not in keys and mine - claimed:
            out[tag] = f"boundary {tag}" if mine.isdisjoint(claimed) else f"a part of boundary {tag}"
    return out


def validate_joule3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        named = ELECTRIC if _tree_type(doc.data) == ELECTRIC else PHYSICS
        _refuse(f"{named} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    kind = p["type"]
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'required by {kind} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind)
    comp = doc.component
    materials = doc.si["materials"]
    part = _conductors_only(doc)
    if part:
        plan = _conductor_plan(doc, plan, comp, p, path)
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        if "electrical_conductivity" not in materials[mname]:
            _refuse(t3.property_missing("electrical_conductivity", mname, region, kind,
                                        "an insulator takes a small positive value"),
                    f"{where}.electrical_conductivity", "E-PROPERTY-MISSING")
        for prop in () if kind == ELECTRIC else ("thermal_conductivity",) + (
                ("volumetric_heat_capacity",) if kind == TRANSIENT else ()):
            if prop not in materials[mname]:
                _refuse(t3.property_missing(prop, mname, region, kind), f"{where}.{prop}", "E-PROPERTY-MISSING")
    if not p.get("prescribed_electric_potential"):
        _refuse(("an electric conduction" if kind == ELECTRIC else "a Joule") + " document needs a fixed potential on "
                "at least one outer face", f"{path}.prescribed_electric_potential", "E-KEY-MISSING")
    for group in LABELS:
        for key in p.get(group) or {}:
            _check_key(plan, comp, group, key, f"{path}.{group}.{key}")
    convection = p.get("convection") or {}
    if kind == TRANSIENT:
        _validate_transient(doc, p, path, plan, materials)
    elif kind != ELECTRIC:
        if not p.get("prescribed_temperature") and not any(c["heat_transfer_coefficient"] > 0
                                                         for c in convection.values()):
            _refuse("a steady Joule document needs a prescribed temperature or a "
                    "positive convection coefficient on an outer face; a fully insulated body has no steady state",
                    f"{path}.prescribed_temperature", "E-KEY-MISSING")
        _validate_steady_model(p, path, plan, materials, doc)
    elif coupled_temperature(doc):
        _validate_coupled_model(p, path, plan, materials)
    volts = set((p.get("prescribed_electric_potential") or {}).values())
    if len(volts) == 1:
        (v,) = volts
        found = Diagnostic("I-NO-CURRENT", f"{path}.prescribed_electric_potential",
                           f"Every fixed potential is {v:g} V: no current flows"
                           + ("." if kind == ELECTRIC else " and nothing is heated."))
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    potentials = set(p.get("prescribed_electric_potential") or {})
    thermal = set().union(*(set(p.get(g) or {}) for g in ("prescribed_temperature", "inward_heat_flux",
                                                          "convection")))
    electric, heat = ((_conductor_open_tags(plan, comp, potentials, path), {}) if part else
                      (dict(t3.open_tags(plan, comp, given, path)) for given in (potentials, thermal)))
    for tag in sorted(plan.tags):
        for group, unheld, words in (
                ("prescribed_electric_potential", electric, "has no fixed potential: it is electrically insulating"),
                ("prescribed_temperature", heat, "has no heat condition: it is thermally insulated")):
            if tag not in unheld or (kind == ELECTRIC and group != "prescribed_electric_potential"):
                continue
            found = Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.{group}.{tag}", f"{unheld[tag]} {words}")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
    if kind != TRANSIENT and doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


def has_model(materials, regions) -> bool:
    """Whether a region's material gives ``electrical_conductivity`` as a model (``linear_resistivity``)."""
    return any(isinstance(materials[m]["electrical_conductivity"], dict) for m in regions.values())


def _validate_steady_model(p, path, plan, materials, doc=None):
    """``joule.steady3d`` with a conductivity model: ``initial_temperature`` and ``iteration`` are required
    and taken only then; the model's checks are ``joule.temperature2d``'s; the start, fixed and ambient
    temperatures lie inside every model's ``valid.temperature``."""
    from .electric_joule import _model_checks
    models = _models(materials, plan.regions)
    if not models:
        for key in MODEL_KEYS:
            if key in p:
                _refuse(f"{path}.{key}: {PHYSICS} takes {key} only with a temperature-dependent "
                        "electrical_conductivity (a linear_resistivity model); every conductivity here is constant",
                        f"{path}.{key}")
        return
    for key, what in (("iteration", "the Picard iteration's temperature_tolerance"),
                      ("initial_temperature", "the temperature the Picard iteration starts from")):
        if key not in p:
            _refuse(f"{path}.{key}: required with a conductivity model ({what})", f"{path}.{key}", "E-KEY-MISSING")
    if iteration_method(p) == "newton" and "preconditioner" in p:
        _refuse(f"{path}.preconditioner: the steps of method \"newton\" are factorized; it does not take preconditioner",
                f"{path}.preconditioner")
    if iteration_method(p) == "newton" and doc is not None:
        # the resolved tree always holds the default relaxation_factor, so the authored tree decides
        name = path.split(".", 1)[1]
        if "relaxation_factor" in doc.data["physics"][name]["iteration"]:
            _refuse(f"{path}.iteration.relaxation_factor: relaxation_factor relaxes Picard steps only; method "
                    '"newton" takes no relaxation_factor (remove it, or use method "picard")',
                    f"{path}.iteration.relaxation_factor")
        # a Newton document does not report a default it does not use (joule.temperature2d's rule)
        unused = f"{path}.iteration.relaxation_factor"
        doc.defaults_applied[:] = [d for d in doc.defaults_applied if d["path"] != unused]
    if p["iteration"]["relaxation_factor"] > 1:
        _refuse(f"{path}.iteration.relaxation_factor: {PHYSICS} takes 0 < relaxation_factor <= 1",
                f"{path}.iteration.relaxation_factor", "E-DOMAIN")
    temperatures = [(f"{path}.initial_temperature", p["initial_temperature"])]
    temperatures += [(f"{path}.prescribed_temperature.{k}", v) for k, v in (p.get("prescribed_temperature") or {}).items()]
    temperatures += [(f"{path}.convection.{k}.ambient_temperature", c["ambient_temperature"])
                     for k, c in (p.get("convection") or {}).items()]
    for mname, spec in models.items():
        _model_checks(spec, f"materials.{mname}")
        _check_range(mname, spec, temperatures)


def _models(materials, regions) -> dict:
    """``{material: record}`` of the regions' conductivity models, in region order."""
    return {m: materials[m]["electrical_conductivity"] for m in dict.fromkeys(regions.values())
            if isinstance(materials[m]["electrical_conductivity"], dict)}


def _validate_coupled_model(p, path, plan, materials):
    """``electric.steady3d`` with a coupled temperature: the models' own checks, and a given ``initial_temperature``
    inside every model's range. Whether it is needed, and that some conductivity is a model, is the whole document's
    to check (``_coupling_check_document``)."""
    from .electric_joule import _model_checks
    given = [(f"{path}.{START_KEY}", p[START_KEY])] if START_KEY in p else []
    for mname, spec in _models(materials, plan.regions).items():
        _model_checks(spec, f"materials.{mname}")
        _check_range(mname, spec, given)


def _check_range(mname, spec, temperatures):
    """Refuse the first of ``temperatures`` [(path, K)] outside the range of the conductivity model ``spec``."""
    from .electrical_conductivity_table import is_table, temperature_range
    lo, hi = temperature_range(spec)
    for where, t in temperatures:
        if not lo <= t <= hi:
            if is_table(spec):                       # a physmat table, named with its range
                told = told_apart(t, lo, hi)
                _refuse(f"{told[0]} K lies outside the electrical conductivity table {spec['record']} of material "
                        f"{mname}, which covers {told[1]} to {told[2]} K as entered and is not extrapolated",
                        where, "E-DOMAIN")
            told = told_apart(t, lo, hi)
            _refuse(f"{told[0]} K lies outside the valid.temperature range [{told[1]}, {told[2]}] K of material {mname}",
                    where, "E-OUTSIDE-VALID")


def _validate_transient(doc, p, path, plan, materials):
    """The checks ``joule.transient3d`` adds: the study times, the voltage window on them, the
    conductivity models and the start temperature."""
    from .electric_joule import _model_checks
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {TRANSIENT} takes {{"type": "transient", "time": ...}} with the study times',
                "study.type")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {TRANSIENT} takes at most {MAXIMUM_TIMES}", "study.time")
    t0 = p["initial_temperature"]
    for region, mname in plan.regions.items():
        spec = materials[mname]["electrical_conductivity"]
        if isinstance(spec, dict):
            where = f"materials.{mname}"
            _model_checks(spec, where)
            from .electrical_conductivity_table import is_table, temperature_range
            lo, hi = temperature_range(spec)
            if not lo <= t0 <= hi:
                if is_table(spec):                       # a physmat table, named with its range
                    told = told_apart(t0, lo, hi)
                    _refuse(f"{told[0]} K lies outside the electrical conductivity table {spec['record']} of material "
                            f"{mname}, which covers {told[1]} to {told[2]} K as entered and is not extrapolated",
                            f"{path}.initial_temperature", "E-DOMAIN")
                told = told_apart(t0, lo, hi)
                _refuse(f"{told[0]} K lies outside the valid.temperature range "
                        f"[{told[1]}, {told[2]}] K of material {mname}", f"{path}.initial_temperature",
                        "E-OUTSIDE-VALID")
    for key, value in (p.get("prescribed_temperature") or {}).items():
        if value != t0:
            told = told_apart(value, t0)
            _refuse(f"{path}.prescribed_temperature.{key}: a fixed temperature must equal initial_temperature "
                    f"({told[0]} K and {told[1]} K): the transient starts from a uniform temperature",
                    f"{path}.prescribed_temperature.{key}")
    window = p.get("electric_potential_window")
    if window is not None:
        where = f"{path}.electric_potential_window"
        if window[0] is None:
            _refuse(f"{where}: give both ends of the window as study times", where)
        for end in window:
            if not any(end == t for t in times):
                _refuse(f"{where}: {end:g} s is not a study time; both ends of the window must be study times "
                        "(an interval is on when its midpoint lies inside the window)", where)
    iteration = p["iteration"]
    relaxation, limit = iteration["relaxation_factor"], iteration["iteration_limit"]
    if not MINIMUM_RELAXATION_FACTOR <= relaxation <= MAXIMUM_RELAXATION_FACTOR:
        _refuse(f"relaxation_factor is {relaxation:g}; {TRANSIENT} takes a value from {MINIMUM_RELAXATION_FACTOR:g} "
                f"to {MAXIMUM_RELAXATION_FACTOR:g}.", f"{path}.iteration.relaxation_factor", "E-DOMAIN")
    if not 1 <= limit <= MAXIMUM_ITERATION_LIMIT:
        _refuse(f"iteration_limit is {limit}; {TRANSIENT} takes a whole number of passes from 1 to "
                f"{MAXIMUM_ITERATION_LIMIT}.", f"{path}.iteration.iteration_limit", "E-DOMAIN")


# ----------------------------------------------------------------------------- meshing and solving

def build_joule3d_mesh(document, component: str | None = None):
    """The mesh ``joule.steady3d`` solves a document's ``3d`` component on: the route of
    ``build_thermal3d_mesh`` (the same mesh, bit for bit). ``solve_joule3d`` solves on the result;
    ``mesh3d_to_arrays`` writes it as arrays."""
    return t3.build_thermal3d_mesh(document, component)


def run_joule3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    preconditioned(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solver(doc.sole_physics()[1].get("type"))(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def _solver(kind):
    """The solve of a type of this kind: ``(doc, mesh, route, built, mesh seconds, verbose) -> result``."""
    return {TRANSIENT: _solve_transient, ELECTRIC: _solve_electric}.get(kind, _solve)


def solve_joule3d(doc, mesh, verbose=True):
    """Solve a ``joule.steady3d``, ``joule.transient3d`` or ``electric.steady3d`` document on an existing mesh:
    ``build_joule3d_mesh``'s result for the document, or that mesh read back by ``mesh3d_from_arrays``. The result
    is ``simcase.run``'s, bit for bit, with no mesh time. A mesh of the other route, and one of
    another body than the component's, is refused (``thermal3d._accept``); a mesh of the same body is taken whatever its
    element size."""
    doc.validate()
    kind = doc.sole_physics()[1].get("type")
    if kind not in TYPES:
        raise DocumentError(f"solve_joule3d takes a {PHYSICS}, {TRANSIENT} or {ELECTRIC} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_joule3d_mesh")
    return _solver(kind)(doc, mesh, route, built, 0.0, verbose)


def _region_groups(mesh):
    """(labels per node, count) of the node graph the tetrahedra join."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    count, labels = connected_components(graph, directed=False)
    return labels, count


def electric_terminals(doc, mesh, built):
    """``{key: (F, 3) faces}`` of ``prescribed_electric_potential`` in document order, after the checks
    the electric solve needs in words: no two keys share a node, and every connected group of
    tetrahedra has a fixed potential."""
    name, p = next(iter(doc.si["physics"].items()))
    where = f"physics.{name}.prescribed_electric_potential"
    out, owner = {}, {}
    for key in p["prescribed_electric_potential"]:
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", f"{where}.{key}", "E-SELECTION-UNKNOWN")
        for node in np.unique(faces).tolist():
            other = owner.setdefault(node, key)
            if other != key:
                _refuse(f"{where}.{key}: {other} and {key} share nodes; choose faces that do not touch.",
                        f"{where}.{key}")
        out[key] = faces
    labels, count = _region_groups(mesh)
    anchored = np.zeros(count, dtype=bool)
    anchored[labels[np.fromiter(owner, dtype=int)]] = True
    names = mesh.region_names or []
    for group in np.flatnonzero(~anchored).tolist():
        tets = np.flatnonzero(labels[mesh.tets[:, 0]] == group)
        regions = sorted({names[r] for r in np.unique(mesh.regions[tets]).tolist()}) if mesh.regions is not None \
            else []
        _refuse(f"{where}: the connected group of regions {t3.plain(regions)} has no fixed potential."
                + (" Give it one on an outer face (0 V where it is grounded), or remove electrical_conductivity from its "
                   "material where it carries no current" if _conductors_only(doc) else ""), where)
    return out


def solver_inputs(doc, mesh, built):
    """``(electric mesh, electric kwargs, heat mesh, heat kwargs without the source, by_key, terminals,
    natural)`` of the two galerkin solves; ``natural`` maps each heat flux or convection name to its faces."""
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    kappa = {r: float(materials[m]["thermal_conductivity"]) for r, m in table.items()}
    emesh, electric, terminals = electric_inputs(doc, mesh, built)
    hmesh, claims = thermal3d_natural.natural(doc, mesh, built)
    natural = {key: faces for (_group, key), faces in claims.items()}
    fixed, by_key = t3.prescribed_nodes(doc, mesh, built)
    flux = {k: float(v) for k, v in (p.get("inward_heat_flux") or {}).items()} or None
    convection = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                  for k, c in (p.get("convection") or {}).items()} or None
    heat = {"thermal_conductivity": kappa, "prescribed_temperature": fixed}
    if flux is not None:
        heat["inward_heat_flux"] = flux
    if convection is not None:
        heat["convection"] = convection
    return emesh, electric, hmesh, heat, by_key, terminals, natural


def electric_inputs(doc, mesh, built):
    """``(electric mesh, electric kwargs, terminals)`` of the conduction solve of a steady document of this kind:
    the mesh with each fixed-potential name as a face tag of exactly its faces, sigma per region and the potentials
    in document order."""
    _name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    sigma = {r: _conductivity(materials[m]["electrical_conductivity"]) for r, m in table.items()}
    terminals = electric_terminals(doc, mesh, built)
    emesh = thermal3d_natural.tagged(mesh, terminals)
    electric = {"electrical_conductivity": sigma,
                "prescribed_electric_potential": {k: float(v) for k, v in p["prescribed_electric_potential"].items()}}
    return emesh, electric, terminals


def _conductivity(spec):
    """S/m: a constant, or galerkin's ``ConductivityModel`` of a ``linear_resistivity`` record."""
    if isinstance(spec, dict):
        from .electric_joule import conductivity_model_03
        return conductivity_model_03(spec)
    return float(spec)


def transient_inputs(doc, mesh, built):
    """``(mesh, kwargs of galerkin.solve_transient_joule_heat_3d, by_key, terminals, faces_of, on)``: one mesh
    for both solves (each boundary key a tag of it) and ``on``, the callback's ``midpoint -> bool``."""
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    _emesh, electric, _hmesh, heat, by_key, terminals, natural = solver_inputs(doc, mesh, built)
    owner, face_sets = {}, {}
    group_of = {key: group for group in ("inward_heat_flux", "convection") for key in (p.get(group) or {})}
    for key, faces in (*terminals.items(), *natural.items()):
        face_sets[key] = thermal3d_natural.face_keys(faces)
        for f in face_sets[key]:
            other = owner.setdefault(f, key)
            if other != key:
                where = f"physics.{name}.{group_of[key]}.{key}" if key in group_of else f"physics.{name}"
                if face_sets.get(other) == face_sets[key] or thermal3d_natural.face_keys(faces) == face_sets.get(other):
                    _refuse(f"{other} and {key} name the same faces; {TRANSIENT} solves both fields on one mesh, "
                            "where each face carries one name: give the fixed potential and the heat condition "
                            "under one name.", where)
                _refuse(f"{other} and {key} share some faces; {TRANSIENT} solves both fields on one mesh, where each "
                        "face carries one name: put a fixed potential and a heat flux or convection on faces that "
                        "do not overlap, or on the same faces under one name.", where)
    solve_mesh = thermal3d_natural.tagged(mesh, {**terminals, **natural})
    table = t3._region_materials(doc, mesh)
    times = np.array(doc.si["study"]["time"], dtype=float)
    t0 = float(p["initial_temperature"])
    initial = np.full(mesh.num_nodes, t0)
    potentials = electric["prescribed_electric_potential"]
    window = p.get("electric_potential_window")

    def on(midpoint):
        return window is None or window[0] <= midpoint <= window[1]

    def voltages(midpoint):
        return potentials if on(midpoint) else dict.fromkeys(potentials, 0.0)

    iteration = p["iteration"]
    kwargs = {"time": times, "initial_temperature": initial,
              "electrical_conductivity": electric["electrical_conductivity"],
              "prescribed_electric_potential": potentials if window is None else voltages,
              "thermal_conductivity": heat["thermal_conductivity"],
              "volumetric_heat_capacity": {r: float(materials[m]["volumetric_heat_capacity"])
                                           for r, m in table.items()},
              "temperature_tolerance": float(iteration["temperature_tolerance"]),
              "relative_tolerance": float(iteration["relative_tolerance"]),
              "iteration_limit": int(iteration["iteration_limit"]),
              "relaxation_factor": float(iteration["relaxation_factor"]),
              "prescribed_temperature": heat["prescribed_temperature"] or None}
    for key in ("inward_heat_flux", "convection"):
        if key in heat:
            kwargs[key] = heat[key]
    faces_of = {(group, key): natural[key] for group in ("inward_heat_flux", "convection")
                for key in (p.get(group) or {})}
    return solve_mesh, kwargs, by_key, terminals, faces_of, on


#: galerkin's words for an exhausted Picard iteration limit (solve_transient_joule_heat_3d)
NOT_CONVERGED = re.compile(r"did not converge on interval (\d+) \(midpoint ([^ ]+) s\) after (\d+) iterations "
                           r"\(temperature change ([^ ]+) K, relative conductivity change ([^)]+)\)")


def loop_refusal(doc, exc, relaxation):
    """``E-LOOP-DIVERGED`` at the entry's relaxation factor for an exhausted iteration limit, or None."""
    found = NOT_CONVERGED.search(str(exc))
    if found is None:
        return None
    interval, midpoint, limit, dt, ds = found.groups()
    name = next(iter(doc.si["physics"]))
    if relaxation <= MINIMUM_RELAXATION_FACTOR:
        advice = (f"iteration.relaxation_factor is already {MINIMUM_RELAXATION_FACTOR:g}, the smallest this kind "
                  "takes; shorten the time step.")
    else:
        advice = (f"lower iteration.relaxation_factor (now {relaxation:g}), for example to "
                  f"{max(relaxation / 2, MINIMUM_RELAXATION_FACTOR):g}, or shorten the time step.")
    return DocumentError(
        f"The temperature-dependent conductivity did not converge on interval {interval} (midpoint {midpoint} s) "
        f"within iteration_limit {limit} (last temperature change {dt} K, conductivity change {ds}); " + advice,
        path=f"physics.{name}.iteration.relaxation_factor", code="E-LOOP-DIVERGED")


#: galerkin's words for one interval of the transient solve, and for the cause joule.transient3d names
INTERVAL = re.compile(r"^Joule heat interval (\d+) \(midpoint [^)]* s\): (.*)$", re.S)
BELOW_ZERO = "temperature must have shape (N,) and contain nonnegative Kelvin values"


def solver_refusal(doc, exc) -> DocumentError:
    """The coded refusal for a galerkin ValueError that no balance, loop or range rule names: a temperature
    below 0 K handed on by an interval of joule.transient3d by name, and any other as the 3D heat kinds refuse
    it (``thermal3d.solver_refusal``), its sentence read without the interval's prefix."""
    name, _p = doc.sole_physics()
    p = doc.si["physics"][name]
    message, interval = str(exc), None
    found = INTERVAL.match(message)
    if found is not None:
        interval, message = int(found.group(1)), found.group(2)
    if message == BELOW_ZERO and interval is not None:
        # galerkin meets it in the interval's start temperature (the end of the one before) or in its own trial,
        # so it happened by the interval's end
        times = np.asarray(doc.si["study"]["time"], dtype=float)
        return DocumentError(f"The solved temperature is at or below 0 K by t = {times[interval + 1]:g} s; a "
                             "temperature at or below 0 K is not physical. Use shorter intervals between study "
                             "times, or check the heat flowing out of the body.",
                             path="study.time", code="E-TEMPERATURE-NONPOSITIVE")
    refusal = t3.solver_refusal(name, p["type"], ValueError(message))
    return refusal if refusal.code != "E-CONTRACT" else t3.solver_refusal(name, p["type"], exc)


#: galerkin's words for a model evaluated outside its range (conductivity_at_temperature), in an interval
LEFT_RANGE = re.compile(r"interval (\d+) \(midpoint ([^ ]+) s\): material '([^']+)': temperature \[([^,]+), ([^\]]+)\] "
                        r"K outside \[([^,]+), ([^\]]+)\] K")


def range_refusal(doc, mesh, exc):
    """``E-OUTSIDE-VALID`` at the model's valid range when a temperature leaves it during the run, or None."""
    found = LEFT_RANGE.search(str(exc))
    if found is None:
        return None
    interval, midpoint, region, low, high, lo, hi = found.groups()
    low, high, lo, hi = (float(v) for v in (low, high, lo, hi))
    material = t3._region_materials(doc, mesh).get(region, region)
    reached = high if high > hi else low
    spec = doc.si["materials"].get(material, {}).get("electrical_conductivity")
    from .electrical_conductivity_table import covers, is_table, remedy
    if is_table(spec):                                   # a physmat table, named with its range and the step
        times = [float(t) for t in (doc.si.get("study") or {}).get("time", ())] if isinstance(
            (doc.si.get("study") or {}).get("time"), list) else []
        i = int(interval)
        step = (f"during the time step from {times[i]:.6g} s to {times[i + 1]:.6g} s" if i + 1 < len(times)
                else f"on interval {interval} (midpoint {midpoint} s)")
        return DocumentError(
            f"materials.{material}.electrical_conductivity: {covers(spec)}; {step} the temperature of material "
            f"{material} reached {reached:.4g} K; {remedy(spec)}",
            path=f"materials.{material}.electrical_conductivity", code="E-DOMAIN")
    told = told_apart(reached, lo, hi, spec=(".4g", ".6g", ".6g"))
    return DocumentError(
        f"On interval {interval} (midpoint {midpoint} s) the temperature of material {material} reached {told[0]} K, "
        f"outside the conductivity model's valid range [{told[1]}, {told[2]}] K; widen valid.temperature where the model "
        "holds, end the study earlier or lower the potentials.",
        path=f"materials.{material}.electrical_conductivity.valid.temperature", code="E-OUTSIDE-VALID")


#: what a coupled temperature above a model's range can mean where the conductivity rises with the temperature
RUNAWAY = ("A temperature that keeps rising from one iteration to the next can mean that this voltage has no steady state "
           "(thermal runaway); close to the end of the steady states a coarse mesh can lose one that exists, or show one that "
           "does not")
#: and what comes first in a loop: an iteration can leave a range that holds the answer
OVERSHOOT = ("one iteration can overshoot an answer that lies inside the range: first lower relaxation in study.loops, or start "
             "nearer with initial_temperature (that of the cold body is the usual one)")
_RANGE = re.compile(r"material '(.+)': temperature \[(\S+), (\S+)\] K outside \[(\S+), (\S+)\] K")


def iteration_method(p):
    """``iteration.method`` of a validated ``joule.steady3d`` entry with a model: ``"picard"`` when absent."""
    return (p.get("iteration") or {}).get("method", "picard")


def _solve_model(doc, mesh, emesh, ekw, hmesh, hkw, how):
    """The Picard solve of a document with a conductivity model (``galerkin.steady_joule_heat3d``). A trial
    temperature outside a model's range is ``E-OUTSIDE-VALID`` at that material; an electric or heat solve's
    refusal is the constant-conductivity run's (``solver_refusal``); no convergence is galerkin's
    ``JouleConvergenceError`` with its history, as ``joule.temperature2d`` raises it."""
    from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
    from galerkin.temperature_joule_heating import JouleConvergenceError
    _name, p = next(iter(doc.si["physics"].items()))
    it = p["iteration"]
    try:
        return solve_steady_temperature_joule_heat_3d(
            emesh, heat_mesh=hmesh, initial_temperature=float(p["initial_temperature"]),
            temperature_tolerance=float(it["temperature_tolerance"]),
            relative_tolerance=float(it["relative_tolerance"]), iteration_limit=int(it["iteration_limit"]),
            relaxation_factor=float(it["relaxation_factor"]), method=iteration_method(p), **ekw, **hkw, **how)
    except JouleConvergenceError as exc:
        cause = exc.__cause__
        found = _RANGE.search(str(cause)) if isinstance(cause, ValueError) else None
        if found:
            region, low, high, lo, hi = found.groups()
            low, high, lo, hi = (float(v) for v in (low, high, lo, hi))
            material = t3._region_materials(doc, mesh).get(region, region)
            reached = high if high > hi else low
            spec = doc.si["materials"].get(material, {}).get("electrical_conductivity")
            from .electrical_conductivity_table import covers, is_table, remedy
            if is_table(spec):                           # a physmat table, named with its range
                step = "Newton state" if iteration_method(p) == "newton" else "Picard iteration"
                raise DocumentError(
                    f"materials.{material}.electrical_conductivity: {covers(spec)}; in {step} {len(exc.history) + 1} "
                    f"the temperature of material {material} reached {reached:.4g} K ({low:.6g} to {high:.6g} K in "
                    f"region {region!r}); {remedy(spec)}",
                    path=f"materials.{material}.electrical_conductivity", code="E-DOMAIN") from exc
            told = told_apart(reached, lo, hi, spec=(".4g", ".6g", ".6g"))
            raise DocumentError(
                f"In {'Newton state' if iteration_method(p) == 'newton' else 'Picard iteration'} "
                f"{len(exc.history) + 1} the temperature of material {material} reached "
                f"{told[0]} K, outside the conductivity model's valid range [{told[1]}, {told[2]}] K; widen "
                "valid.temperature where the model holds or lower the potentials.",
                path=f"materials.{material}.electrical_conductivity.valid.temperature",
                code="E-OUTSIDE-VALID") from exc
        if isinstance(cause, ValueError):
            raise solver_refusal(doc, cause) from exc
        raise


def solver_report(p, electric, heat):
    """What the linear solves of an entry ``p`` that gives ``preconditioner`` did, None without the key: ``requested``, and for the
    ``electric`` and the ``heat`` solve the ``preconditioner`` of its iteration (None without one), its ``iterations`` and whether it
    was ``factorized``; of the last pass with a conductivity model."""
    if "preconditioner" not in p:
        return None
    return {"requested": p["preconditioner"], "electric": dict(electric.solver_path), "heat": dict(heat.solver_path)}


def held_nodes(terminals):
    """The nodes of the faces of ``{terminal: faces}``."""
    return np.unique(np.concatenate([np.ravel(faces) for faces in terminals.values()]))


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    name, entry = doc.sole_physics()
    preconditioned(doc)                    # refuses "amg" without PyAMG
    how = {"preconditioner": entry["preconditioner"]} if "preconditioner" in entry else {}
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    emesh, ekw, hmesh, hkw, by_key, terminals, _natural = solver_inputs(doc, mesh, built)
    t3.check_anchors(doc, hmesh, route, hkw)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonlinear = None
    if has_model(doc.si["materials"], t3._region_materials(doc, mesh)):
        nonlinear = _solve_model(doc, mesh, emesh, ekw, hmesh, hkw, how)
        electric, heat = nonlinear.electric, nonlinear.heat
    else:
        try:
            electric = solve_steady_electric_3d(emesh, **ekw, **how)
        except ValueError as exc:
            raise solver_refusal(doc, exc) from exc
        try:
            heat = solve_steady_heat_3d(hmesh, heat_source_density=np.asarray(electric.joule_power_density), **hkw, **how)
        except ValueError as exc:
            raise solver_refusal(doc, exc) from exc
    t_solve = time.perf_counter() - t0
    from . import conductivity_resolution, contact_without_area, convection_corner, current_resolution, edge_curvature, joule_runaway
    contacts = contact_without_area.flag(doc, mesh, electric.electrical_conductivity, electric.current_density, terminals)
    current_resolution.flag(doc, mesh, electric, held_nodes(terminals), sides=contacts)
    convection_corner.flag(doc, hmesh, hkw, heat.temperature)
    cold = t3.prescribed_faces(doc, mesh, built)
    if not any(d.code == contact_without_area.CODE for d in doc.diagnostics):        # of the current: it is the same drawing
        from . import heat_contact
        heat_contact.Watch(hmesh, cold, heat.thermal_conductivity, {**hkw, "heat_source_density": np.asarray(
            electric.joule_power_density)}).steady(doc, heat, how)
    edge_curvature.flag(doc, hmesh, hkw, heat.temperature, electric.joule_power_density, list(cold.values()))
    conductivity_resolution.flag_electrical(doc, mesh, ekw["electrical_conductivity"], electric.electric_field, heat.temperature,
                                            t3._region_materials(doc, mesh))
    if nonlinear is not None:
        joule_runaway.flag(doc, hmesh, hkw, heat.temperature, electric.joule_power_density, ekw["electrical_conductivity"],
                           [(faces, float(doc.si["physics"][name]["prescribed_temperature"][key])) for key, faces in cold.items()],
                           [(terminals[key], value) for key, value in ekw["prescribed_electric_potential"].items()])
    result = Joule3DRunResult(doc, mesh, electric, heat, route, ekw, hkw, by_key, terminals,
                              {"mesh": t_mesh, "solve": t_solve}, built, nonlinear)
    balance = result.balance()
    printed = [doc.summary(),
               f"electric_potential: {electric.electric_potential.min():.6g} V to "
               f"{electric.electric_potential.max():.6g} V",
               "inward_current " + ", ".join(f"{k} {v:.6g} A" for k, v in balance["inward_current"].items()),
               f"joule_power {electric.joule_power:.6g} W; inward_electric_power {electric.inward_electric_power:.6g} W",
               f"temperature: {heat.temperature.min():.6g} K to {heat.temperature.max():.6g} K",
               f"generated_heat_rate {balance['generated_heat_rate']:.6g} W; "
               f"outward_heat_rate {balance['outward_heat_rate']:.6g} W"]
    if nonlinear is not None:
        newton = iteration_method(next(iter(doc.si["physics"].values()))) == "newton"
        printed.append(f"converged in {len(nonlinear.history)} " + ("Newton states" if newton else "Picard iterations"))
    report = solver_report(entry, electric, heat)
    if report is None:
        printed += default_lines(electric.solver_path, "electric")
    for what in () if report is None else ("electric", "heat"):
        printed += solver_lines({"requested": report["requested"], **report[what]}, what)
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


# ----------------------------------------------------------------------------- the result

def _conductivity_value(spec):
    """A region's conductivity in the summary: a value object, or the model record as written (SI)."""
    from . import results_common
    from .electrical_conductivity_table import describe, is_table
    if is_table(spec):                       # a physmat table: its record, points, range and source
        return describe(spec)
    return copy.deepcopy(spec) if isinstance(spec, dict) else results_common.value_object(spec,
                                                                                        "electrical_conductivity")


def _electric_balance(electric, potentials) -> dict:
    """The terminal values of a conduction solve: the current into the model through each fixed-potential key, their
    sum, and with two keys the potential difference and (where a current flows) the resistance."""
    current = {k: float(electric.inward_current[k]) for k in potentials}
    out = {"inward_current": current, "current_imbalance": float(sum(current.values()))}
    if len(potentials) == 2:
        (a, va), (_b, vb) = potentials.items()
        out["potential_difference"] = va - vb
        if va != vb and current[a] != 0:            # equal potentials drive no current: no resistance
            out["resistance"] = (va - vb) / current[a]
    return out


#: a Picard record's fields and their registry quantities (the iteration count bare)
ITERATION_COLUMNS = (("iteration_count", None), ("temperature_change", "temperature_change"),
                     ("relative_electrical_conductivity_change", "relative_electrical_conductivity_change"),
                     ("minimum_temperature", "minimum_temperature"), ("maximum_temperature", "maximum_temperature"),
                     ("joule_power", "joule_power"), ("inward_electric_power", "inward_electric_power"))


def _iteration_record(record):
    from . import results_common
    return {field: int(getattr(record, field)) if quantity is None
            else results_common.value_object(float(getattr(record, field)), quantity)
            for field, quantity in ITERATION_COLUMNS}


class Joule3DRunResult:
    """The result of a ``joule.steady3d`` run: the mesh (``galerkin.Mesh3D``, metres), the electric
    solution (``SteadyElectric3DResult``), the heat solution (``SteadyHeat3DResult``) and the route."""

    result_format = RESULT_FORMAT_03
    #: how ``heat_rates_by_boundary`` reads a name that shares an edge with another (``heat_rates_by_name``)
    heat_rate_rule = t3.HEAT_RATE_RULE
    field_layout = FIELD_LAYOUT_03

    def __init__(self, doc, mesh, electric, heat, route, electric_inputs, heat_inputs, by_key, terminals, timings,
                 built=None, nonlinear=None):
        self.doc = doc
        self.nonlinear = nonlinear          # galerkin's SteadyTemperatureJouleHeat3DResult with a model, else None
        self.mesh = mesh
        self.electric = electric
        self.heat = heat
        self.route = route
        self.electric_inputs = electric_inputs
        self.heat_inputs = heat_inputs
        self.by_key = by_key
        self.terminals = terminals          # {key: (F, 3) mesh faces} of prescribed_electric_potential
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def electric_potential(self):
        return self.electric.electric_potential

    @property
    def current_density(self):
        return self.electric.current_density

    @property
    def joule_power_density(self):
        return self.electric.joule_power_density

    @property
    def inward_current(self):
        return dict(self.electric.inward_current)

    @property
    def temperature(self):
        return self.heat.temperature

    @property
    def reaction_heat_rate(self):
        return self.heat.reaction_heat_rate

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def electric_fixed(self) -> dict:
        """``{node: V}`` of the fixed-potential nodes, sorted by node."""
        out = {}
        for key, value in self.electric_inputs["prescribed_electric_potential"].items():
            for node in np.unique(self.terminals[key]).tolist():
                out[node] = value
        return dict(sorted(out.items()))

    def arrays(self) -> dict:
        e, h = self.electric, self.heat
        efixed = self.electric_fixed()
        fixed = self.heat_inputs["prescribed_temperature"]
        convective = h.outward_convective_heat_rate
        convective = np.zeros(self.mesh.num_nodes) if convective is None else convective
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "electric_potential": np.asarray(e.electric_potential, dtype=float),
                "electric_field": np.asarray(e.electric_field, dtype=float),
                "current_density": np.asarray(e.current_density, dtype=float),
                "electrical_conductivity": np.asarray(e.electrical_conductivity, dtype=float),
                "joule_power_density": np.asarray(e.joule_power_density, dtype=float),
                "electric_prescribed_node_ids": np.array(list(efixed), dtype=np.int64),
                "prescribed_electric_potential": np.array(list(efixed.values()), dtype=float),
                "temperature": np.asarray(h.temperature, dtype=float),
                "heat_flux": np.asarray(h.heat_flux, dtype=float),
                "generated_heat_rate": np.asarray(h.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(h.reaction_heat_rate, dtype=float),
                "residual_heat_rate": np.asarray(h.residual_heat_rate, dtype=float),
                "outward_convective_heat_rate": np.asarray(convective, dtype=float),
                "thermal_prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float),
                **({} if self.nonlinear is None else
                   {"evaluation_temperature": np.asarray(self.nonlinear.evaluation_temperature, dtype=float)})}

    def heat_rates_by_boundary(self) -> dict:
        """W per ``prescribed_temperature`` key, as ``thermal.steady3d``'s (``thermal3d.heat_rates_by_name``)."""
        if getattr(self, "_heat_rates", None) is None:
            self._heat_rates = t3.fixed_heat_rates(self.doc, self.mesh, self.built, self.by_key,
                                                   self.heat.reaction_heat_rate)
        return dict(self._heat_rates)

    def balance(self) -> dict:
        """The integrated values in SI (W, A, V, ohm), plain floats."""
        e, h = self.electric, self.heat
        out = _electric_balance(e, self.electric_inputs["prescribed_electric_potential"])
        generated = float(np.sum(h.generated_heat_rate))
        reaction = -float(np.sum(h.reaction_heat_rate))
        convective = 0.0 if h.outward_convective_heat_rate is None else float(np.sum(h.outward_convective_heat_rate))
        applied = 0.0 if h.outward_prescribed_heat_rate is None else -float(np.sum(h.outward_prescribed_heat_rate))
        outward = reaction + convective - applied
        out.update({"inward_electric_power": float(e.inward_electric_power), "joule_power": float(e.joule_power),
                    "electric_power_imbalance": float(e.inward_electric_power) - float(e.joule_power),
                    "generated_heat_rate": generated, "outward_reaction_heat_rate": reaction,
                    "outward_convective_heat_rate": convective, "applied_heat_rate": applied,
                    "outward_heat_rate": outward, "heat_rate_imbalance": outward - generated,
                    "relative_conservation_residual": float(h.relative_conservation_residual),
                    "reaction_heat_rate_by_boundary": self.heat_rates_by_boundary(),
                    "minimum_temperature": float(np.min(h.temperature)),
                    "maximum_temperature": float(np.max(h.temperature)),
                    "minimum_electric_potential": float(np.min(e.electric_potential)),
                    "maximum_electric_potential": float(np.max(e.electric_potential))})
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                                  "electrical_conductivity": _conductivity_value(
                                      materials[table[r]]["electrical_conductivity"]),
                                  "thermal_conductivity": vo(materials[table[r]]["thermal_conductivity"],
                                                             "thermal_conductivity")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "current_sign": CURRENT_SIGN,
                  "reaction_sign": t3.REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["prescribed_electric_potential"] = {k: vo(v, "prescribed_electric_potential")
                                                   for k, v in p["prescribed_electric_potential"].items()}
        result["prescribed_temperature"] = {k: vo(v, "prescribed_temperature")
                                            for k, v in (p.get("prescribed_temperature") or {}).items()}
        if p.get("inward_heat_flux"):
            result["inward_heat_flux"] = {k: vo(v, "inward_heat_flux") for k, v in p["inward_heat_flux"].items()}
        if p.get("convection"):
            result["convection"] = {k: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                        "heat_transfer_coefficient"),
                                        "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                    for k, c in p["convection"].items()}
        result["electric_prescribed_nodes"] = len(arrays["electric_prescribed_node_ids"])
        result["thermal_prescribed_nodes"] = len(arrays["thermal_prescribed_node_ids"])
        units_of = {"potential_difference": "electric_potential", "minimum_electric_potential": "electric_potential",
                    "maximum_electric_potential": "electric_potential"}
        values = {}
        for key, value in self.balance().items():
            if key == "inward_current":
                values[key] = {k: vo(v, "inward_current") for k, v in value.items()}
            elif key == "reaction_heat_rate_by_boundary":
                values[key] = {k: vo(v, "reaction_heat_rate") for k, v in value.items()}
            else:
                values[key] = vo(value, units_of.get(key, key))
        result["balance"] = values
        if self.nonlinear is not None:
            if iteration_method(next(iter(self.doc.si["physics"].values()))) == "newton":
                result["iteration_method"] = "newton"          # a Picard summary has no such key
            result["iterations"] = [_iteration_record(i) for i in self.nonlinear.history]
        if "preconditioner" in p:
            result["solver"] = solver_report(p, self.electric, self.heat)
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def _array_items(self):
        """``(name, array)`` pairs of :meth:`arrays`, in order, for ``fields.npz``."""
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as ``thermal.steady3d`` writes them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete Joule result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self._array_items(), extra))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


# ----------------------------------------------------------------------------- electric.steady3d

def may_rise(laws) -> bool:
    """Whether a conductivity of ``laws`` {region: S/m or model} rises with the temperature somewhere in its range: only then
    can the steady states of a given voltage end."""
    for law in laws.values():
        if hasattr(law, "evaluate"):
            sigma = np.asarray(law.evaluate(np.linspace(*law.temperature_range, 201)), dtype=float)
            if np.any(np.diff(sigma) > 1e-12 * sigma[:-1]):
                return True
    return False


def _sigma_at(doc, mesh, ekw, temperature, looped=False):
    """S/m per tetrahedron at the coupled node ``temperature`` (K): a model at the mean of the four nodes, a constant as
    it is, as ``joule.steady3d``'s solver evaluates them. A node outside a model's range is refused at that material;
    ``looped``: as an iterate of a loop."""
    from galerkin.temperature_joule_heating import ConductivityModel
    from .electrical_conductivity_table import covers, is_table, remedy
    laws, materials = ekw["electrical_conductivity"], t3._region_materials(doc, mesh)
    if np.any(temperature < 0):
        raise solver_refusal(doc, ValueError(BELOW_ZERO))
    sigma = np.empty(mesh.num_tets)
    for i, region in enumerate(mesh.region_names):
        cells, law = mesh.regions == i, laws[region]
        if not isinstance(law, ConductivityModel):
            sigma[cells] = law
            continue
        values = temperature[mesh.tets[cells]]
        if not values.size:
            continue
        lo, hi = law.temperature_range
        low, high = float(values.min()), float(values.max())
        if lo <= low and high <= hi:
            sigma[cells] = law.evaluate(np.sum(values / 4., axis=1))
            continue
        material = materials[region]
        spec = doc.si["materials"][material]["electrical_conductivity"]
        loop = f"{OVERSHOOT}; else " if looped else ""
        hot = f". {RUNAWAY}" if looped and high > hi and may_rise(laws) else ""
        reached = high if high > hi else low
        where = f"materials.{material}.electrical_conductivity"
        if is_table(spec):                               # a physmat table, named with its range
            _refuse(f"{where}: {covers(spec)}; the coupled temperature of material {material} reached {reached:.4g} K "
                    f"({low:.6g} to {high:.6g} K in region {region!r}); {loop}{remedy(spec)}{hot}", where, "E-DOMAIN")
        told = told_apart(reached, lo, hi, spec=(".4g", ".6g", ".6g"))
        _refuse(f"The coupled temperature of material {material} reached {told[0]} K, outside the conductivity model's "
                f"valid range [{told[1]}, {told[2]}] K; {loop}widen valid.temperature where the model holds or lower the "
                f"potentials{hot}", f"{where}.valid.temperature", "E-OUTSIDE-VALID")
    return sigma


def _solve_electric(doc, mesh, route, built, t_mesh, verbose, temperature=None, looped=False):
    """The conduction alone: ``joule.steady3d``'s electric solve, on the same mesh with the same arguments.
    ``temperature``: (N,) K that came through a coupling, where the conductivity models are evaluated."""
    from galerkin.electric3d import solve_steady_electric_3d
    name, entry = doc.sole_physics()
    preconditioned(doc)                    # refuses "amg" without PyAMG
    how = {"preconditioner": entry["preconditioner"]} if "preconditioner" in entry else {}
    from .mechanics3d import SolidPart
    whole = built.whole if isinstance(built, SolidPart) else (mesh, route, built)      # the mesher's notes are of its mesh
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, *whole))
    t0 = time.perf_counter()
    emesh, ekw, terminals = electric_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    sigma = {} if temperature is None else {"electrical_conductivity": _sigma_at(doc, emesh, ekw, temperature, looped)}
    try:
        electric = solve_steady_electric_3d(emesh, **{**ekw, **sigma}, **how)
    except ValueError as exc:
        raise solver_refusal(doc, exc) from exc
    result = Electric3DRunResult(doc, mesh, electric, route, ekw, terminals,
                                 {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, temperature)
    balance = result.balance()
    printed = [doc.summary(),
               f"electric_potential: {electric.electric_potential.min():.6g} V to "
               f"{electric.electric_potential.max():.6g} V",
               "inward_current " + ", ".join(f"{k} {v:.6g} A" for k, v in balance["inward_current"].items()),
               f"joule_power {electric.joule_power:.6g} W; inward_electric_power {electric.inward_electric_power:.6g} W"]
    if not looped:                         # a loop is told once, when it has converged (``_coupling_settled``)
        from . import contact_without_area, current_resolution
        contacts = contact_without_area.flag(doc, mesh, electric.electrical_conductivity, electric.current_density, terminals)
        current_resolution.flag(doc, mesh, electric, held_nodes(terminals), sides=contacts)
    if temperature is not None:
        from . import conductivity_resolution
        printed.append(f"electrical_conductivity at the coupled temperature, {temperature.min():.6g} K to "
                       f"{temperature.max():.6g} K")
        conductivity_resolution.flag_electrical(doc, mesh, ekw["electrical_conductivity"], electric.electric_field,
                                                temperature, t3._region_materials(doc, mesh))
    if "preconditioner" in entry:
        printed += solver_lines({"requested": entry["preconditioner"], **dict(electric.solver_path)}, "electric")
    else:
        printed += default_lines(electric.solver_path, "electric")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


class Electric3DRunResult:
    """The result of an ``electric.steady3d`` run: the mesh (``galerkin.Mesh3D``, metres), the electric solution
    (``SteadyElectric3DResult``) and the route. Its arrays, balance values and signs are the electric ones of
    ``Joule3DRunResult``, under the same names."""

    result_format = RESULT_FORMAT_ELECTRIC
    field_layout = FIELD_LAYOUT_ELECTRIC

    def __init__(self, doc, mesh, electric, route, electric_inputs, terminals, timings, built=None,
                 evaluation_temperature=None):
        self.doc = doc
        self.evaluation_temperature = evaluation_temperature    # (N,) K of a coupling, else None
        self.mesh = mesh
        self.electric = electric
        self.route = route
        self.electric_inputs = electric_inputs
        self.terminals = terminals          # {key: (F, 3) mesh faces} of prescribed_electric_potential
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def electric_potential(self):
        return self.electric.electric_potential

    @property
    def electric_field(self):
        return self.electric.electric_field

    @property
    def current_density(self):
        return self.electric.current_density

    @property
    def joule_power_density(self):
        return self.electric.joule_power_density

    @property
    def inward_current(self):
        return dict(self.electric.inward_current)

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    electric_fixed = Joule3DRunResult.electric_fixed

    def arrays(self) -> dict:
        e = self.electric
        efixed = self.electric_fixed()
        at = self.evaluation_temperature
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                **({} if at is None else {"evaluation_temperature": np.asarray(at, dtype=float)}),
                "electric_potential": np.asarray(e.electric_potential, dtype=float),
                "electric_field": np.asarray(e.electric_field, dtype=float),
                "current_density": np.asarray(e.current_density, dtype=float),
                "electrical_conductivity": np.asarray(e.electrical_conductivity, dtype=float),
                "joule_power_density": np.asarray(e.joule_power_density, dtype=float),
                "electric_prescribed_node_ids": np.array(list(efixed), dtype=np.int64),
                "prescribed_electric_potential": np.array(list(efixed.values()), dtype=float)}

    def balance(self) -> dict:
        """The integrated values in SI (A, V, ohm, W), plain floats: the electric ones of ``joule.steady3d``."""
        e = self.electric
        out = _electric_balance(e, self.electric_inputs["prescribed_electric_potential"])
        out.update({"inward_electric_power": float(e.inward_electric_power), "joule_power": float(e.joule_power),
                    "electric_power_imbalance": float(e.inward_electric_power) - float(e.joule_power),
                    "minimum_electric_potential": float(np.min(e.electric_potential)),
                    "maximum_electric_potential": float(np.max(e.electric_potential))})
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": ELECTRIC,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                                  "electrical_conductivity": _conductivity_value(
                                      materials[table[r]]["electrical_conductivity"])}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "current_sign": CURRENT_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["prescribed_electric_potential"] = {k: vo(v, "prescribed_electric_potential")
                                                   for k, v in p["prescribed_electric_potential"].items()}
        result["electric_prescribed_nodes"] = len(arrays["electric_prescribed_node_ids"])
        if START_KEY in p:
            result[START_KEY] = vo(p[START_KEY], "initial_temperature")
        units_of = {"potential_difference": "electric_potential", "minimum_electric_potential": "electric_potential",
                    "maximum_electric_potential": "electric_potential"}
        result["balance"] = {key: ({k: vo(v, "inward_current") for k, v in value.items()} if key == "inward_current"
                                   else vo(value, units_of.get(key, key))) for key, value in self.balance().items()}
        if "preconditioner" in p:
            result["solver"] = {"requested": p["preconditioner"], "electric": dict(self.electric.solver_path)}
        results_common.dumps_summary(result)            # finite JSON only
        return result

    _array_items = Joule3DRunResult._array_items
    save = Joule3DRunResult.save


def _coupling_prepare(doc, name):
    """The view's mesh; cut to its conductors when the heat goes to a conjugate heat entry."""
    state = t3.prepare_coupled(doc.views[name])
    if not _conductors_only(state.view):
        return state
    from .mechanics3d import cut_part
    path = f"physics.{name}"
    cut = cut_part(state, state.view.si["physics"][name]["prescribed_electric_potential"],
                   lambda regions: _conductors_surrounded(path, regions),
                   lambda key: _no_conductor_face(f"{path}.prescribed_electric_potential.{key}", key))
    _check_contacts(cut.mesh, f"{path}.prescribed_electric_potential")
    return cut


def _coupling_solve(state, inputs, verbose):
    """The view's conduction solve, as a single run solves it; the ``joule_power_density`` output is that of each
    tetrahedron of the view's mesh (W/m^3). A coupled ``temperature`` is where its conductivity models are evaluated."""
    from galerkin.coupling import Field
    at = inputs.get(COUPLED_TEMPERATURE)
    result = _solve_electric(state.document(), state.mesh, state.route, state.built, state.mesh_time, verbose,
                             None if at is None else np.asarray(at.values, dtype=float), state.looped)
    return result, {"joule_power_density": Field(state.mesh, np.asarray(result.joule_power_density, dtype=float),
                                                 location="element", unit="W/m^3", name="joule_power_density")}


def _coupling_before(state):
    doc = state.document()
    preconditioned(doc)
    electric_inputs(doc, state.mesh, state.built)


def _coupling_start(state):
    """What a loop starts from: ``initial_temperature`` at every node."""
    from galerkin.coupling import Field
    state.looped = True
    (p,) = state.view.si["physics"].values()
    kelvin = p.get(START_KEY)
    if kelvin is None:
        return {}
    return {COUPLED_TEMPERATURE: Field(state.mesh, np.full(state.mesh.num_nodes, float(kelvin)), location="node",
                                       unit="K", name=COUPLED_TEMPERATURE)}


def _insulators(tree, view) -> list:
    """The solids that an entry solved on its conductors leaves out, each told by its material."""
    from physmat.units import Diagnostic
    from .mechanics3d import left_out_materials
    from .multiphysics import fluids_of
    left = left_out_materials(view)
    used = set(t3._plan(view, ELECTRIC).regions.values()) if left else set()
    return [Diagnostic("I-NO-CURRENT", f"materials.{m}.electrical_conductivity", f"{m} gives no electrical_conductivity: it is "
                       "solved as an insulator, in which no current flows. Where a current flows in it, give its "
                       "electrical_conductivity") for m in sorted((left & used) - fluids_of(tree))]


def _conducting_regions(view) -> dict:
    """``{region: material}`` of the regions that an entry of a multiphysics document is solved on."""
    from .mechanics3d import left_out_materials
    left = left_out_materials(view)
    return {region: m for region, m in t3._plan(view, ELECTRIC).regions.items() if m not in left}


def _coupling_check_document(tree, views, name):
    """The insulators of an entry solved on its conductors, and the checks of a coupled temperature that need the whole
    document: some conductivity follows it, a loop has the temperature it starts from (without a loop the heat is solved
    first and nothing reads one), and the fixed and ambient temperatures of the heat entry it comes from lie inside every
    model's range."""
    from physmat.units import Diagnostic
    from .multiphysics import in_a_cycle
    from .multiphysics_transient import is_transient
    links = [(cname, c["from"].partition(".")[0]) for cname, c in (tree.get("couplings") or {}).items()
             if c["to"] == f"{name}.{COUPLED_TEMPERATURE}"]
    if not links:
        return _insulators(tree, views[name].document())
    (cname, source), = links
    view = views[name].document()
    models = _models(view.si["materials"], _conducting_regions(view))
    if not models:
        return [Diagnostic("E-CONTRACT", f"couplings.{cname}.to", f"couplings.{cname}.to: every electrical_conductivity "
                           f"{name} reads is constant, so the temperature changes nothing there; give a material a "
                           "conductivity that depends on the temperature (the linear_resistivity model or a "
                           f"\"physmat:<record>\" table), or remove the coupling and {name}.{START_KEY}")]
    found, where = _insulators(tree, view), f"physics.{name}.{START_KEY}"
    looped, written = in_a_cycle(tree, name), START_KEY in view.si["physics"][name]
    transient = is_transient(tree.get("study"))         # each interval starts from the temperature of the heat entry
    if transient and written:
        found.append(Diagnostic("I-UNUSED-PROPERTY", where, f"a transient study starts from physics.{source}.{START_KEY}, so nothing "
                                                            f"reads the {START_KEY} of {name}; it is checked and not used"))
    elif looped and not written and not transient:
        found.append(Diagnostic("E-KEY-MISSING", where, f"{where}: required in a loop (the temperature the first electric "
                                                        "solve takes its conductivity at, such as \"300 K\")"))
    elif written and not looped:
        found.append(Diagnostic("I-UNUSED-PROPERTY", where, f"{name} is in no loop: {source} is solved before it and gives "
                                                            f"its temperature, so nothing reads {START_KEY}; it is "
                                                            "checked and not used"))
    entry, given = views[source].document().si["physics"][source], []
    if transient:
        given.append((f"physics.{source}.{START_KEY}", entry[START_KEY]))
    given += [(f"physics.{source}.prescribed_temperature.{k}", v)
              for k, v in (entry.get("prescribed_temperature") or {}).items()]
    for group, table in entry.items():
        if group != "prescribed_temperature" and isinstance(table, dict):
            given += [(f"physics.{source}.{group}.{k}.ambient_temperature", c["ambient_temperature"])
                      for k, c in table.items() if isinstance(c, dict) and c.get("ambient_temperature") is not None]
    if _conductors_only(view):              # a conjugate heat entry: its inlets and ambients are not a conductor's
        from .cooled_conductor import fixed_on_conductors
        given = fixed_on_conductors(view, t3._plan(view, ELECTRIC),
                                    [one for one in given if f"physics.{source}.prescribed_temperature." in one[0]])
    try:
        for mname, spec in models.items():
            _check_range(mname, spec, given)
    except DocumentError as exc:
        from .diagnostics import from_exception
        found += from_exception(exc)
    return found


def _feedback(history, relaxation):
    """G', the share of a change of the temperature that one pass of the electric and the heat solve gives back, read from
    the last two changes of a loop: they fall by 1 - w (1 - G') under the relaxation w. 1 is the end of the steady states.
    The changes are known by their size only, so this holds where the temperature goes one way, not where it swings about
    its answer, as it can where the conductivity falls with the temperature."""
    return 1.0 - (1.0 - history[-1] / history[-2]) / relaxation


def _still_to_go(change, gain):
    """K from the last iterate's answer to the steady state of this mesh, where the last ``change`` of the temperature
    gives back the share ``gain`` (``_feedback``) at every further pass: the sum of what is still to come."""
    return change * gain / (1.0 - gain) if gain < 1 else np.inf


#: a loop that stopped is told to have stopped early where it still has this many tolerances to go, and this share of the
#: temperature rise
EARLY, EARLY_SHARE = 3.0, 1e-3


def _coupling_settled(result, feeding, history, tolerance, relaxation):
    """``W-CONTACT-WITHOUT-AREA`` and ``W-CURRENT-RESOLUTION`` of the last solve of a loop, and ``W-THERMAL-RUNAWAY`` of a converged loop: by the check ``joule.steady3d`` makes of its own answer, and where that says
    nothing, for a loop that met its tolerance with a long way still to go (``_still_to_go``). The first check knows a thermal conductivity of one value, fixed temperatures, convection
    and a heat flux; with another heat condition it is not made."""
    from . import contact_without_area, current_resolution, joule_runaway
    contacts = contact_without_area.flag(result.doc, result.mesh, result.electric.electrical_conductivity,
                                         result.electric.current_density, result.terminals)
    current_resolution.flag(result.doc, result.mesh, result.electric, held_nodes(result.terminals), sides=contacts)
    heat = feeding.get(COUPLED_TEMPERATURE)
    if result.evaluation_temperature is None or heat is None:
        return
    (name, p), = heat.doc.si["physics"].items()
    conductivity = heat.inputs["thermal_conductivity"] if isinstance(heat, t3.Thermal3DRunResult) else None
    if conductivity is None:                # a conjugate heat entry, with the heat that its flow carries
        if may_rise(result.electric_inputs["electrical_conductivity"]):
            from .cooled_conductor import tell_the_end
            tell_the_end(result, heat, history, relaxation)
    elif not any(np.ndim(k) for k in (conductivity.values() if hasattr(conductivity, "values") else [conductivity])) and \
            not any(p.get(key) for key in t3.NATURAL_KEYS if key != "convection"):
        groups = {key: LABELS[key] for key in ("inward_heat_flux", "convection") if p.get(key)}
        mesh = thermal3d_natural.natural(heat.doc, heat.mesh, heat.built, groups=groups)[0] if groups else heat.mesh
        cold = t3.prescribed_faces(heat.doc, heat.mesh, heat.built)
        joule_runaway.flag(result.doc, mesh, heat.inputs, heat.temperature, heat.inputs["heat_source_density"],
                           result.electric_inputs["electrical_conductivity"],
                           [(faces, float(p["prescribed_temperature"][key])) for key, faces in cold.items()],
                           [(result.terminals[key], value)
                            for key, value in result.electric_inputs["prescribed_electric_potential"].items()])
    # a conductivity that only falls has no end of the steady states, and its loop is nearer than its last change
    if len(history) < 2 or not history[-2] > 0 or not history[-1] > 0 or \
            not may_rise(result.electric_inputs["electrical_conductivity"]) or \
            any(d.code == joule_runaway.CODE for d in result.doc.diagnostics):
        return
    left = _still_to_go(history[-1], _feedback(history, relaxation))
    given = [*(p.get("prescribed_temperature") or {}).values(),
             *(c["ambient_temperature"] for table in p.values() if isinstance(table, dict) for c in table.values()
               if isinstance(c, dict) and c.get("ambient_temperature") is not None)]
    highest = float(np.max(heat.temperature))
    if not left > max(EARLY * tolerance, EARLY_SHARE * (highest - min(given, default=highest))):
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    way = f"about {left:.2g} K" if np.isfinite(left) else "an unknown way"
    (dc,) = result.doc.si["physics"]
    report_late(result.doc, Diagnostic(joule_runaway.CODE, f"physics.{dc}.prescribed_electric_potential", (
        f"the loop met its tolerance of {tolerance:.3g} K with {way} still to go, by the rate at which its changes fell: this "
        f"voltage is close to the end of the steady states, or beyond it, and the highest temperature ({highest:.5g} K) and the "
        "current are off by that. Lower the tolerance in study.loops: the loop then reaches the steady state, or shows that this "
        "mesh has none")))


#: the feedback G' from which a loop says little about where it ends
NEAR_THE_END = 0.95


def _coupling_advice(state, history, tolerance, limit, relaxation) -> str:
    """What to do about a loop of this electric solve that did not converge, from its last two changes. They fall slowly
    for two reasons, a small relaxation and a strong feedback, which ``_feedback`` tells apart."""
    import math
    materials = state.view.si["materials"]
    rising = may_rise({m: _conductivity(materials[m]["electrical_conductivity"])
                       for m in _conducting_regions(state.view).values()})
    beyond = ("this voltage may have no steady state on this mesh (thermal runaway): the heat of the current outgrows the "
              "cooling. Lower the potentials or cool the body better; close to the end of the steady states, compare smaller "
              "elements")
    if len(history) < 2 or not history[-2] > 0:
        return "Raise max_iterations: the change was measured too few times to tell whether it falls"
    factor = history[-1] / history[-2]
    if factor >= 1:
        grows = f"The change of the temperature is growing, by {factor:.3g} times in the last iteration: "
        if not rising:
            return grows + "lower relaxation in study.loops"
        return grows + f"the loop started too warm (lower initial_temperature), or {beyond}"
    more = limit + math.ceil(math.log(tolerance / history[-1]) / math.log(factor))
    go_on = f"raise max_iterations, to at least about {math.ceil(1.2 * more)}"
    if relaxation < 0.5:
        go_on += f", or raise relaxation (now {relaxation:g})"
    falls = f"The change of the temperature is still falling, to {factor:.3g} of it in the last iteration: {go_on}"
    if not rising:
        return falls
    if _feedback(history, relaxation) > NEAR_THE_END:
        return (f"The change of the temperature hardly falls for this relaxation (to {factor:.4g} of it in the last iteration): "
                f"{go_on}, to tell whether it goes on falling. If it then grows, {beyond}")
    return f"{falls}. If the change grows again before that, {beyond}"


def _coupling():
    """``electric.steady3d`` in a multiphysics document: the heat of its current is carried to a heat solve, and a
    temperature that comes back is where its conductivity is evaluated."""
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, outputs=frozenset({"joule_power_density"}),
                        types=frozenset({ELECTRIC}), start=_coupling_start, settled=_coupling_settled,
                        check_document=_coupling_check_document, advice=_coupling_advice,
                        part_property="electrical_conductivity", before=_coupling_before)


# ----------------------------------------------------------------------------- joule.transient3d

#: the most study times a document takes (as thermal.transient3d), and the most interval values (intervals x
#: nodes) a run holds. Measured in fresh processes over run + summary + save (11,849 nodes, 2026-11-29, before
#: the heat solver grouped step sizes): about
#: 410 B per (interval, node) above a 308 to 346 MiB baseline, so 2e6 values keep the history near 0.8e9 B, inside
#: the thermal kind's 1.1e9 B (2e7 x 56 B): 1076 to 1091 MiB peak at 1.99e6 values with one step size. The heat
#: solver factors each group of near-equal step sizes once: 964 MiB at 135 evenly spaced sigma(T) intervals (2026-12-04).
MAXIMUM_TIMES = 200
MAXIMUM_VALUES = 2_000_000
#: the bounds on the Picard work: a run ends at the first interval that does not converge within iteration_limit,
#: so a run does at most (MAXIMUM_TIMES - 1) x MAXIMUM_ITERATION_LIMIT passes, each one electric and one heat solve
MAXIMUM_ITERATION_LIMIT = 1000
MINIMUM_RELAXATION_FACTOR = 0.01
MAXIMUM_RELAXATION_FACTOR = 1.0
RESULT_FORMAT_TRANSIENT = "joule.transient3d-result-v1"
#: the heat history's words, as thermal.transient3d writes them (one heat history for Studio)
OUTWARD_SIGN = ("outward_*_heat_rate and outward_heat_rate_by_boundary: positive leaves the body; "
                "generated_heat_rate: positive enters the body")
BALANCE_EQUATION = ("heat_storage_rate = generated_heat_rate + sum(reaction_heat_rate) - outward_prescribed_heat_rate "
                    "- outward_convective_heat_rate; heat_rate_imbalance is the left side minus the right side")
STORED_HEAT_DEFINITION = "stored_heat = 1^T M T with the consistent P1 capacity matrix M; J, zero at 0 K"
FIELD_LAYOUT_TRANSIENT = "joule3d-p1-node-tet-regions-history-v1"
#: array name -> (registry quantity or None, location, time axis or None, components)
TRANSIENT_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "time": ("time", "requested_times", "time", None),
    "temperature": ("temperature", "nodes", "time", None),
    "stored_heat": ("stored_heat", "domain", "time", None),
    "generated_heat_rate": ("generated_heat_rate", "nodes", "time[1:]", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", "time[1:]", None),
    "heat_storage_rate": ("heat_storage_rate", "nodes", "time[1:]", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", "time[1:]", None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", "time[1:]", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", "time[1:]", None),
    "electric_potential": ("electric_potential", "nodes", "time[1:]", None),
    "current_density": ("current_density", "tetrahedron_centroids", "time[1:]", ["x", "y", "z"]),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", "time[1:]", None),
    "joule_power_density": ("joule_power_density", "tetrahedron_centroids", "time[1:]", None),
    "iteration_count": ("iteration_count", "domain", "time[1:]", None),
    "electric_on": (None, "domain", "time[1:]", None),
    "electric_prescribed_node_ids": (None, "electric_prescribed_nodes", None, None),
    "prescribed_electric_potential": ("prescribed_electric_potential", "electric_prescribed_nodes", None, None),
    "prescribed_node_ids": (None, "prescribed_nodes", None, None),
    "prescribed_temperature": ("prescribed_temperature", "prescribed_nodes", None, None),
}


def check_history_size(doc, mesh, intervals=None):
    """Refuse, before solving, a run whose history (intervals x nodes) exceeds MAXIMUM_VALUES. ``intervals``: how many, when the
    study of ``doc`` does not hold the times."""
    s, n = len(doc.si["study"]["time"]) - 1 if intervals is None else intervals, int(mesh.num_nodes)
    if s * n > MAXIMUM_VALUES:
        def e(v, spec):
            return format(v, spec).replace("e+0", "e").replace("e+", "e")
        _refuse(f"study.time: {s} intervals × {n:,} nodes = {e(s * n, '.3g')} interval values; the limit is "
                f"{e(MAXIMUM_VALUES, '.0e')}", "study.time", "E-MESH-ESTIMATE")


def nodal_rates(heat) -> list:
    """A heat solution's five per-node rate histories (W, shape (S-1, N)) in the order thermal.transient3d's
    residual helpers take them; reaction is inward."""
    return [np.asarray(getattr(heat, k), dtype=float) for k in (
        "heat_storage_rate", "generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
        "outward_convective_heat_rate")]


#: the largest relative_conservation_residual an accepted run may carry on any interval; the largest over every
#: tested document is 3.8e-15 (five CPU settings, 2026-11-29). check_heat_history is replaced by the shared thermal
#: helper when that exists.
RESIDUAL_LIMIT = 1e-6


def check_heat_history(doc, times, temperature, residual, nodes) -> None:
    """Refuse a heat history that is not physical: a temperature that is not finite (E-DOMAIN) or at or below 0 K
    (E-TEMPERATURE-NONPOSITIVE), named by the first study time and the place where it occurs, or an interval whose
    relative_conservation_residual exceeds RESIDUAL_LIMIT (E-CONTRACT), named by the first such interval; all at
    study.time."""
    times = np.asarray(times, dtype=float)
    temperature = np.asarray(temperature, dtype=float)
    nodes = np.asarray(nodes, dtype=float)

    def at(node):
        return "(" + ", ".join(f"{float(x):.4g}" for x in nodes[node]) + ") m"

    bad = ~np.isfinite(temperature)
    if bad.any():
        row = np.flatnonzero(bad.any(axis=1))[0]
        node = int(np.flatnonzero(bad[row])[0])
        _refuse(f"The solved temperature is not a finite number at t = {times[row]:g} s (at {at(node)}). Use shorter "
                "intervals between study times, or check the heat flowing into the body.", "study.time", "E-DOMAIN")
    cold = temperature <= 0.0
    if cold.any():
        row = np.flatnonzero(cold.any(axis=1))[0]
        node = int(np.argmin(temperature[row]))
        _refuse(f"The solved temperature is at or below 0 K at t = {times[row]:g} s ({temperature[row, node]:.4g} K "
                f"at {at(node)}); a temperature at or below 0 K is not physical. Use shorter intervals between study "
                "times, or check the heat flowing out of the body.", "study.time", "E-TEMPERATURE-NONPOSITIVE")
    residual = np.asarray(residual, dtype=float)
    over = np.flatnonzero(residual > RESIDUAL_LIMIT)
    if over.size:
        i = int(over[0])
        _refuse(f"The heat balance of interval {i} ({times[i]:g} to {times[i + 1]:g} s) is off by {float(residual[i]):.2g} of the run's largest heat rate, "
                f"more than {RESIDUAL_LIMIT:g}: the interval is too long for the solve to keep its digits. Use "
                "shorter intervals.", "study.time")


def _solve_transient(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d
    name, _p = doc.sole_physics()
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    check_history_size(doc, mesh)
    t0 = time.perf_counter()
    solve_mesh, kwargs, by_key, terminals, faces_of, on = transient_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solution = solve_transient_joule_heat_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        named = loop_refusal(doc, exc, kwargs["relaxation_factor"]) or range_refusal(doc, mesh, exc)
        if named is not None:
            raise named from exc
        raise solver_refusal(doc, exc) from exc
    t_solve = time.perf_counter() - t0
    from . import convection_corner
    convection_corner.flag(doc, solve_mesh, kwargs, solution.heat.temperature)
    times = np.asarray(solution.heat.time)
    from . import contact_without_area
    contact_without_area.flag_history(doc, mesh, (
        (start, end, lambda e=e: e.electrical_conductivity, lambda e=e: e.current_density)
        for start, end, e in zip(times[:-1], times[1:], solution.electric)), terminals)
    if not any(d.code == contact_without_area.CODE for d in doc.diagnostics):        # of the current: it is the same drawing
        from . import heat_contact
        from .thermal_transient3d import conductivity_of
        conducts = conductivity_of(doc, solve_mesh, kwargs)
        watch = heat_contact.Watch(solve_mesh, t3.prescribed_faces(doc, mesh, built), conducts(solution.heat.temperature[-1][
            np.asarray(solve_mesh.tets)].mean(axis=1)), {key: kwargs[key] for key in (
                "time", "initial_temperature", "thermal_conductivity", "volumetric_heat_capacity", "inward_heat_flux",
                "convection") if key in kwargs} | {"prescribed_temperature": kwargs["prescribed_temperature"] or {}})
        if watch:
            capacity = np.array([kwargs["volumetric_heat_capacity"][r] for r in solve_mesh.region_names])[np.asarray(solve_mesh.regions)]
            watch.history(doc, solution.heat, conducts, capacity, lambda k: np.asarray(solution.electric[k].joule_power_density))
    from .thermal_transient3d import relative_conservation_residual
    check_heat_history(doc, times, solution.heat.temperature,
                       relative_conservation_residual(*nodal_rates(solution.heat)), solve_mesh.nodes)
    from .heat_range import add_time_note, slowest_diffusivity
    p = next(iter(doc.si["physics"].values()))
    add_time_note((doc,), p, times, solution.heat.temperature, solve_mesh.nodes,
                  slowest_diffusivity(doc.si["materials"], t3._region_materials(doc, solve_mesh)),
                  list(kwargs["prescribed_temperature"] or {}), switches=p.get("electric_potential_window") or ())
    midpoints = 0.5 * (times[:-1] + times[1:])
    result = TransientJoule3DRunResult(doc, mesh, solution, route, kwargs, by_key, terminals, faces_of,
                                       np.array([bool(on(m)) for m in midpoints]),
                                       {"mesh": t_mesh, "solve": t_solve}, built)
    totals = result.totals()
    printed = [doc.summary(),
               f"transient Joule heating: {len(times)} study times, {len(times) - 1} intervals",
               f"temperature: {float(np.min(solution.heat.temperature)):.12g} K to "
               f"{float(np.max(solution.heat.temperature)):.12g} K",
               f"joule_energy {totals['joule_energy']:.12g} J; stored_heat_change {totals['stored_heat_change']:.12g} J; "
               f"outward_heat {totals['outward_heat']:.12g} J"]
    electric = next((e for e in reversed(solution.electric) if e.solver_path["iterations"]), solution.electric[-1])
    printed += default_lines(electric.solver_path, "electric")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _node_regions(mesh):
    """node -> sorted region names of the tetrahedra holding it (thermal.transient3d's rule)."""
    flat = np.asarray(mesh.tets).ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(mesh.num_nodes + 1))
    tet_of = order // 4
    names = list(mesh.region_names)

    def regions(node):
        ids = np.unique(np.asarray(mesh.regions)[tet_of[starts[node]:starts[node + 1]]])
        return sorted(names[i] for i in ids)
    return regions


class _Rows:
    """An array of ``shape`` (float64) given as its rows: ``fields.npz`` writes them in order, so the whole
    array never exists in memory."""

    def __init__(self, shape, rows):
        self.shape, self.rows = tuple(shape), rows


def _write_npz(f, items, extra, infinite=()):
    """``np.savez_compressed(f, **arrays, **extra)`` one array at a time: each ``(name, array)`` of ``items``
    is checked finite and written as ``name.npy`` into the deflated archive; a :class:`_Rows` value is
    written row by row. The arrays named in ``infinite`` may hold infinities, never NaN. The archive reads back with ``np.load`` as ``savez_compressed``'s does."""
    import itertools
    import zipfile
    fmt = np.lib.format
    with zipfile.ZipFile(f, mode="w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as archive:
        for key, value in itertools.chain(items, extra.items()):
            with archive.open(key + ".npy", mode="w", force_zip64=True) as entry:
                if isinstance(value, _Rows):
                    fmt.write_array_header_1_0(entry, {"descr": fmt.dtype_to_descr(np.dtype(float)),
                                                       "fortran_order": False, "shape": value.shape})
                    for row in value.rows:
                        row = np.ascontiguousarray(row, dtype=float)
                        if not np.isfinite(row).all():
                            raise ValueError(f"Joule raw array {key} must be finite")
                        entry.write(row.tobytes())
                    continue
                a = np.asanyarray(value)
                if a.dtype.kind in "iuf" and (np.isnan(a).any() if key in infinite else not np.isfinite(a).all()):
                    raise ValueError(f"Joule raw array {key} must be finite")
                fmt.write_array(entry, a, allow_pickle=False)


#: the arrays stacked from the per-interval electric results
ELECTRIC_HISTORY = ("electric_potential", "current_density", "electrical_conductivity", "joule_power_density")


class TransientJoule3DRunResult:
    """The result of a ``joule.transient3d`` run: the mesh, galerkin's ``TransientJouleHeat3DResult``
    (``solution.heat`` the thermal history, ``solution.electric`` one electric solve per interval),
    the route and which intervals had the voltage on."""

    result_format = RESULT_FORMAT_TRANSIENT
    field_layout = FIELD_LAYOUT_TRANSIENT

    def __init__(self, doc, mesh, solution, route, inputs, by_key, terminals, faces_of, electric_on, timings,
                 built=None):
        self.doc = doc
        self.mesh = mesh
        self.solution = solution
        self.route = route
        self.inputs = inputs
        self.by_key = by_key
        self.terminals = terminals
        self.faces_of = faces_of            # {(inward_heat_flux | convection, key): (F, 3) faces}
        self.electric_on = electric_on
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def time(self):
        return self.solution.heat.time

    @property
    def temperature(self):
        return self.solution.heat.temperature

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    def _potentials(self):
        name, p = next(iter(self.doc.si["physics"].items()))
        return {k: float(v) for k, v in p["prescribed_electric_potential"].items()}

    def inward_current(self) -> dict:
        """``{key: (S-1,) A}``, positive into the model, one value per interval."""
        return {k: np.array([float(e.inward_current[k]) for e in self.solution.electric])
                for k in self._potentials()}

    def arrays(self) -> dict:
        """The fields.npz arrays; the electric history is stacked from the per-interval results on each call."""
        return self._arrays(shapes_only=False)

    def _array_items(self):
        """``(name, array)`` pairs of :meth:`arrays`; the electric histories as :class:`_Rows`, so that
        ``save`` never stacks them."""
        for k, a in self._arrays(shapes_only=True).items():
            if k in ELECTRIC_HISTORY:
                electric = self.solution.electric
                yield k, _Rows((len(electric),) + np.shape(getattr(electric[0], k)),
                               (getattr(e, k) for e in electric))
            else:
                yield k, a

    def _array_shapes(self) -> dict:
        """``{name: shape}`` of :meth:`arrays` without stacking the electric history."""
        electric = len(self.solution.electric)
        out = {}
        for k, a in self._arrays(shapes_only=True).items():
            out[k] = [electric] + list(a.shape[1:]) if k in ELECTRIC_HISTORY else list(a.shape)
        return out

    def _arrays(self, *, shapes_only) -> dict:
        h, electric = self.solution.heat, self.solution.electric
        efixed = {}
        for key, value in self._potentials().items():
            for node in np.unique(self.terminals[key]).tolist():
                efixed[node] = value
        efixed = dict(sorted(efixed.items()))
        fixed = self.inputs["prescribed_temperature"] or {}

        def stack(attr):
            if shapes_only:      # the summary needs the shape only: no copy of the history
                return np.empty((0,) + np.shape(getattr(electric[0], attr)), dtype=float)
            return np.stack([np.asarray(getattr(e, attr), dtype=float) for e in electric])

        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "time": np.asarray(h.time, dtype=float),
                "temperature": np.asarray(h.temperature, dtype=float),
                "stored_heat": np.asarray(h.stored_heat, dtype=float),
                "generated_heat_rate": np.asarray(h.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(h.reaction_heat_rate, dtype=float),
                "heat_storage_rate": np.asarray(h.heat_storage_rate, dtype=float),
                "residual_heat_rate": np.asarray(h.residual_heat_rate, dtype=float),
                "outward_prescribed_heat_rate": np.asarray(h.outward_prescribed_heat_rate, dtype=float),
                "outward_convective_heat_rate": np.asarray(h.outward_convective_heat_rate, dtype=float),
                "electric_potential": stack("electric_potential"),
                "current_density": stack("current_density"),
                "electrical_conductivity": stack("electrical_conductivity"),
                "joule_power_density": stack("joule_power_density"),
                "iteration_count": np.asarray(self.solution.iteration_count, dtype=np.int64),
                "electric_on": np.asarray(self.electric_on, dtype=np.int64),
                "electric_prescribed_node_ids": np.array(list(efixed), dtype=np.int64),
                "prescribed_electric_potential": np.array(list(efixed.values()), dtype=float),
                "prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float)}

    def outward_heat_rate_by_boundary(self) -> dict:
        """W per interval, positive out of the body, as thermal.transient3d gives it: minus the reaction
        on the nodes of each ``prescribed_temperature`` key (a node fixed by two keys counts under the
        first), -q A on each ``inward_heat_flux`` name and h (integral of T dA - T_a A) at the interval end
        on each ``convection`` name."""
        _name, p = next(iter(self.doc.si["physics"].items()))
        reaction = np.asarray(self.solution.heat.reaction_heat_rate)
        T = np.asarray(self.solution.heat.temperature)[1:]
        out, seen = {}, set()
        for key, nodes in self.by_key.items():
            mine = [n for n in nodes.tolist() if n not in seen]
            seen.update(mine)
            out[key] = -reaction[:, mine].sum(axis=1)
        nodes = np.asarray(self.mesh.nodes)
        for (kind, key), faces in self.faces_of.items():
            pts = nodes[faces]
            area = 0.5 * np.linalg.norm(np.cross(pts[:, 1] - pts[:, 0], pts[:, 2] - pts[:, 0]), axis=1)
            if kind == "inward_heat_flux":
                rate = np.full(len(T), -float(p[kind][key]) * float(area.sum()))
            else:
                h, ambient = (float(p[kind][key][k]) for k in ("heat_transfer_coefficient", "ambient_temperature"))
                rate = h * (T[:, faces].mean(axis=2) @ area - ambient * float(area.sum()))
            out[key] = out.get(key, 0.0) + rate
        return out

    def intervals(self) -> dict:
        """Per-interval totals (W, A, V, ohm), each an array of S-1 values."""
        h, electric = self.solution.heat, self.solution.electric
        generated = np.asarray(h.generated_heat_rate).sum(axis=1)
        storage = np.asarray(h.heat_storage_rate).sum(axis=1)
        reaction = -np.asarray(h.reaction_heat_rate).sum(axis=1)
        prescribed = np.asarray(h.outward_prescribed_heat_rate).sum(axis=1)
        convective = np.asarray(h.outward_convective_heat_rate).sum(axis=1)
        outward = reaction + prescribed + convective
        imbalance = storage - generated + outward          # thermal.transient3d's heat_rate_imbalance
        # thermal.transient3d's residual, from the five per-node rate histories (reaction inward, as the helper
        # takes it): |imbalance_k| / D, D the run's largest gross heat rate
        from .thermal_transient3d import relative_conservation_residual
        residual = relative_conservation_residual(*self._nodal_rates())
        return {"inward_current": self.inward_current(),
                "inward_electric_power": np.array([float(e.inward_electric_power) for e in electric]),
                "joule_power": np.array([float(e.joule_power) for e in electric]),
                "generated_heat_rate": generated, "heat_storage_rate": storage,
                "outward_reaction_heat_rate": reaction, "outward_prescribed_heat_rate": prescribed,
                "outward_convective_heat_rate": convective, "outward_heat_rate": outward,
                "heat_rate_imbalance": imbalance, "relative_conservation_residual": residual,
                "iteration_count": np.asarray(self.solution.iteration_count, dtype=int)}

    def _nodal_rates(self) -> list:
        return nodal_rates(self.solution.heat)

    def totals(self) -> dict:
        """Energies over the study (J) and the energy balance. The stored-heat change is the sum of the
        interval increments dt x heat_storage_rate, not stored_heat[-1] - stored_heat[0]: that difference
        of two absolute stored heats (zero at 0 K) carries their roundoff, which can exceed a small Joule
        energy."""
        h = self.solution.heat
        dt = np.diff(np.asarray(h.time))
        i = self.intervals()
        stored = float(dt @ i["heat_storage_rate"])
        joule = float(dt @ i["joule_power"])
        outward = float(dt @ i["outward_heat_rate"])
        imbalance = joule - stored - outward
        scale = max(abs(joule) + abs(stored) + abs(outward), np.finfo(float).tiny)
        return {"stored_heat_change": stored, "joule_energy": joule, "outward_heat": outward,
                "energy_imbalance": imbalance, "relative_energy_residual": abs(imbalance) / scale,
                "minimum_temperature": float(np.min(h.temperature)),
                "maximum_temperature": float(np.max(h.temperature))}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        fields = {k: {"quantity": TRANSIENT_FIELDS[k][0], "location": TRANSIENT_FIELDS[k][1], "shape": shape,
                      "time_axis": TRANSIENT_FIELDS[k][2], "components": TRANSIENT_FIELDS[k][3]}
                  for k, shape in self._array_shapes().items()}
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()

        def material_value(spec, key):
            from .electrical_conductivity_table import describe, is_table
            if key == "electrical_conductivity" and is_table(spec):
                return describe(spec)
            if isinstance(spec, dict) and spec.get("model") == "linear_resistivity":      # as joule.temperature2d writes it
                from .joule_temperature_regions import _MODEL_KEYS
                return {"model": spec["model"], **{k: vo(spec[k], k) for k in _MODEL_KEYS},
                        "valid": {"temperature": [vo(t, "temperature") for t in spec["valid"]["temperature"]]}}
            return results_common.material_summary({"": {key: spec}})[""][key]

        times = np.asarray(self.solution.heat.time)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TRANSIENT,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                                  **{key: material_value(materials[table[r]][key], key)
                                     for key in ("electrical_conductivity", "thermal_conductivity",
                                                 "volumetric_heat_capacity")}}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": {m: {key: material_value(v, key) for key, v in spec.items()}
                                for m, spec in materials.items()},
                  "current_sign": CURRENT_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "transient", "time": ta(times.tolist(), "time")},
                  "initial_temperature": vo(p["initial_temperature"], "initial_temperature")}
        result["prescribed_electric_potential"] = {k: vo(v, "prescribed_electric_potential")
                                                   for k, v in p["prescribed_electric_potential"].items()}
        if p.get("electric_potential_window") is not None:
            result["electric_potential_window"] = ta(p["electric_potential_window"], "time")
        result["prescribed_temperature"] = {k: vo(v, "prescribed_temperature")
                                            for k, v in (p.get("prescribed_temperature") or {}).items()}
        result["inward_heat_flux"] = {k: vo(v, "inward_heat_flux")
                                      for k, v in (p.get("inward_heat_flux") or {}).items()}
        result["convection"] = {k: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                    "heat_transfer_coefficient"),
                                    "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                for k, c in (p.get("convection") or {}).items()}
        result["iteration"] = {"relaxation_factor": p["iteration"]["relaxation_factor"],
                               "temperature_tolerance": vo(p["iteration"]["temperature_tolerance"],
                                                           "temperature_tolerance"),
                               "relative_tolerance": p["iteration"]["relative_tolerance"],
                               "iteration_limit": int(p["iteration"]["iteration_limit"])}
        i = self.intervals()
        T = np.asarray(self.solution.heat.temperature)
        regions_of = _node_regions(self.mesh)

        def location(node):
            return {"node": int(node), "position": ta(self.mesh.nodes[node].tolist(), "position"),
                    "regions": regions_of(int(node))}
        # the heat history: thermal.transient3d's keys, shapes and words
        result["time"] = ta(times.tolist(), "time")
        default = f"physics.{name}.prescribed_temperature."
        result["insulated"] = sorted({d.path[len(default):] for d in doc.diagnostics
                                      if d.code == "I-DEFAULT-BOUNDARY" and str(d.path).startswith(default)})
        result["prescribed_nodes"] = len(self.inputs["prescribed_temperature"] or {})
        result["minimum_temperature"] = ta(T.min(axis=1).tolist(), "minimum_temperature")
        result["maximum_temperature"] = ta(T.max(axis=1).tolist(), "maximum_temperature")
        result["minimum_temperature_location"] = [location(n) for n in np.argmin(T, axis=1)]
        result["maximum_temperature_location"] = [location(n) for n in np.argmax(T, axis=1)]
        result["stored_heat"] = ta(np.asarray(self.solution.heat.stored_heat).tolist(), "stored_heat")
        for key in ("generated_heat_rate", "heat_storage_rate", "outward_heat_rate"):
            result[key] = ta(i[key].tolist(), key)
        result["outward_heat_rate_by_boundary"] = {key: ta(np.asarray(v).tolist(), "outward_heat_rate")
                                                   for key, v in self.outward_heat_rate_by_boundary().items()}
        for key in ("outward_reaction_heat_rate", "outward_prescribed_heat_rate", "outward_convective_heat_rate",
                    "heat_rate_imbalance", "relative_conservation_residual"):
            result[key] = ta(i[key].tolist(), key)
        from .thermal_transient3d import largest_gross_heat_rate
        result["largest_gross_heat_rate"] = vo(largest_gross_heat_rate(*self._nodal_rates()), "largest_gross_heat_rate")
        result.update({"reaction_sign": t3.REACTION_SIGN, "outward_sign": OUTWARD_SIGN,
                       "balance_equation": BALANCE_EQUATION, "stored_heat_definition": STORED_HEAT_DEFINITION,
                       "save_fields": doc.si["results"]["save_fields"]})
        # the electric additions, one value per interval
        on = np.flatnonzero(self.electric_on)
        balance = {"electric_on": [int(x) for x in self.electric_on],
                   "inward_current": {k: ta(v.tolist(), "inward_current") for k, v in i["inward_current"].items()}}
        potentials = self._potentials()
        if len(potentials) == 2:
            (a, va), (_b, vb) = potentials.items()
            balance["interval_index"] = on.tolist()
            balance["potential_difference"] = ta([va - vb] * len(on), "electric_potential")
            if va != vb:
                balance["resistance"] = ta([(va - vb) / i["inward_current"][a][j] for j in on], "resistance")
        for key in ("inward_electric_power", "joule_power"):
            balance[key] = ta(i[key].tolist(), key)
        balance["iteration_count"] = [int(x) for x in i["iteration_count"]]
        result["balance"] = balance
        totals = self.totals()
        result["totals"] = {"stored_heat_change": vo(totals["stored_heat_change"], "stored_heat"),
                            "joule_energy": vo(totals["joule_energy"], "stored_heat"),
                            "outward_heat": vo(totals["outward_heat"], "stored_heat"),
                            "energy_imbalance": vo(totals["energy_imbalance"], "stored_heat"),
                            "relative_energy_residual": vo(totals["relative_energy_residual"],
                                                           "relative_conservation_residual"),
                            "minimum_temperature": vo(totals["minimum_temperature"], "minimum_temperature"),
                            "maximum_temperature": vo(totals["maximum_temperature"], "maximum_temperature")}
        results_common.dumps_summary(result)
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as the steady kind writes them."""
        return Joule3DRunResult.save(self, outdir)


def summary_joule3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    if p["type"] == ELECTRIC:
        return "\n".join([
            f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: steady electric conduction on a 3d component",
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}",
            "  prescribed_electric_potential " + t3.plain(
                f"{k} {t3.authored_entry(doc, f'{where}.prescribed_electric_potential', k)}"
                for k in p["prescribed_electric_potential"]),
            "  other exterior faces electrically insulating",
            *(["  electrical_conductivity at the temperature of a coupling"] if coupled_temperature(doc) else []),
            f"  result: {RESULT_FORMAT_ELECTRIC}; layout: {FIELD_LAYOUT_ELECTRIC}"])
    transient = p["type"] == TRANSIENT
    what = "transient Joule heating, sigma(T) by Picard" if transient else "steady Joule heating"
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: {what} on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}"]
    for group in ("prescribed_electric_potential", "prescribed_temperature", "inward_heat_flux"):
        if p.get(group):
            out.append(f"  {group} " + t3.plain(f"{k} {t3.authored_entry(doc, f'{where}.{group}', k)}" for k in p[group]))
    if p.get("convection"):
        out.append(f"  convection on {t3.plain(sorted(p['convection']))}")
    out.append("  other exterior faces electrically and thermally insulating; heated by J.E only")
    if transient:
        out.append(f"  initial_temperature {_authored(doc, f'{where}.initial_temperature')}; study.time "
                   f"{_authored(doc, 'study.time')}")
        if p.get("electric_potential_window") is not None:
            out.append(f"  electric_potential_window {_authored(doc, f'{where}.electric_potential_window')}")
        out.append(f"  result: {RESULT_FORMAT_TRANSIENT}; layout: {FIELD_LAYOUT_TRANSIENT}")
    else:
        out.append(f"  result: {RESULT_FORMAT_03}; layout: {FIELD_LAYOUT_03}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="joule3d", types=frozenset(TYPES), precedence=37,
    validate=validate_joule3d, run=run_joule3d, summary=summary_joule3d,
    result_types=(Joule3DRunResult, TransientJoule3DRunResult, Electric3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for joule.steady3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True, coupling=_coupling()))


# ----------------------------------------------------------------------------- a mesh-level electric solve

class Electric3DSolution:
    """``solve_electric3d``'s result on the whole mesh it was given: ``electric_potential`` (V, one per
    node, NaN on nodes of no conducting tetrahedron), ``current_density`` (A/m², (T, 3)) and
    ``joule_power_density`` (W/m³, (T,)), both 0 in tetrahedra that do not conduct, ``conducting``
    (bool per tetrahedron), ``inward_current`` (A per name of ``prescribed_electric_potential``, positive
    into the solid), ``inward_electric_power`` and ``joule_power`` (W)."""

    def __init__(self, electric_potential, current_density, joule_power_density, conducting, inward_current,
                 inward_electric_power, joule_power):
        self.electric_potential = electric_potential
        self.current_density = current_density
        self.joule_power_density = joule_power_density
        self.conducting = conducting
        self.inward_current = inward_current
        self.inward_electric_power = inward_electric_power
        self.joule_power = joule_power


#: the boundary name ``solve_electric3d`` gives the faces between a conducting and an insulating region
INSULATING = "#insulating"


def _vec_cross(a, b):
    """Row-wise cross product of (M, 3) arrays, by the same products and differences as ``numpy.cross``."""
    return np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1],
                     a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
                     a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)


def _conducting_faces(sub_tets, xyz, local, tagged_faces):
    """The named exterior faces of the conducting sub-mesh for ``solve_electric3d``: ``{name: (F, 3) local node
    indices}`` for each name of ``tagged_faces`` with faces on the sub-mesh's exterior (in their order there),
    and ``INSULATING`` for every other exterior face, wound outward, in the order of its sorted nodes.

    A face is exterior when one sub-mesh tetrahedron has it; its winding is the one that makes the opposite
    vertex lie on its inner side. Vectorized over the 4 T faces (the loop it replaces built a dictionary face by
    face, about nine tenths of an electric solve's time at 56 000 tetrahedra); the faces, their order and their
    windings are the loop's."""
    opposite = np.array(((1, 2, 3, 0), (0, 3, 2, 1), (0, 1, 3, 2), (0, 2, 1, 3)))
    tri = sub_tets[:, opposite[:, :3]].reshape(-1, 3)
    far = sub_tets[:, opposite[:, 3]].reshape(-1)
    key = np.sort(tri, axis=1)
    unique, inverse, count = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.reshape(-1)
    one = count[inverse] == 1
    # each exterior face, wound so that the opposite vertex is on its inner side
    f, d = tri[one], far[one]
    p0, p1, p2 = xyz[f[:, 0]], xyz[f[:, 1]], xyz[f[:, 2]]
    normal = _vec_cross(p1 - p0, p2 - p0)
    toward = xyz[d] - p0
    out = (normal[:, 0] * toward[:, 0] + normal[:, 1] * toward[:, 1] + normal[:, 2] * toward[:, 2]) < 0
    wound = np.where(out[:, None], f, f[:, [0, 2, 1]])
    exterior_rows = inverse[one]                       # their rows of ``unique`` (sorted keys)
    order = np.argsort(exterior_rows)
    exterior_keys = unique[exterior_rows[order]]
    exterior_wound = wound[order]
    exterior = {tuple(k) for k in exterior_keys.tolist()}
    faces, named = {}, set()
    for name, faces_of_name in tagged_faces.items():
        tri_local = local[np.asarray(faces_of_name, dtype=np.int64)]
        if not len(tri_local):
            continue
        valid = (tri_local >= 0).all(axis=1)
        keys = np.sort(tri_local, axis=1).tolist()
        mine = [row for row, ok, k in zip(tri_local, valid, keys) if ok and tuple(k) in exterior]
        if mine:
            faces[name] = np.array(mine, dtype=np.int64)
            named |= {tuple(sorted(r.tolist())) for r in mine}
    rest = [w for k, w in zip(exterior_keys.tolist(), exterior_wound) if tuple(k) not in named]
    if rest:
        faces[INSULATING] = np.array(rest, dtype=np.int64)
    return faces


def _conducting_submesh(mesh, tets, keep, sigma, names, prescribed_electric_potential, from_mesher):
    """``solve_electric3d``'s sub-mesh of the conducting tetrahedra ``keep``: ``(used, conducting_names,
    sub)`` with ``used`` the mesh nodes it keeps (in its node order) and ``sub`` the galerkin mesh. Raises
    ``ValueError`` for a fixed-potential name with a face outside the conducting tetrahedra."""
    used = np.unique(tets[keep])
    local = np.full(mesh.num_nodes, -1, dtype=np.int64)
    local[used] = np.arange(len(used))
    conducting_names = [r for r in names if sigma[r] is not None]
    region_of = np.array([conducting_names.index(names[int(r)]) if sigma[names[int(r)]] is not None else -1
                          for r in np.asarray(mesh.regions)])
    for name in prescribed_electric_potential:
        if (local[np.asarray(mesh.tagged_faces[name], dtype=np.int64)] < 0).any():
            raise ValueError(f"the fixed-potential faces {name} are not on a conducting region")
    # the sub-mesh's exterior faces: each name keeps its faces there; a face between a conducting and an
    # insulating region, exterior only in the sub-mesh, is named INSULATING (galerkin names every face)
    sub_tets = local[tets[keep]]
    xyz = np.asarray(mesh.nodes, dtype=float)[used]
    faces = _conducting_faces(sub_tets, xyz, local, mesh.tagged_faces)
    sub = from_mesher(dict(nodes=xyz, tetrahedra=sub_tets,
                           regions=region_of[keep], region_names=conducting_names, boundary_faces=faces))
    return used, conducting_names, sub


def solve_electric3d(mesh, prescribed_electric_potential, electrical_conductivity, element_conductivity=None,
                     cache=None):
    """Steady electric conduction on the conducting regions of ``mesh`` (``mesh3d_from_mesher``, metres):
    ``-div(sigma grad V) = 0`` with a constant ``electrical_conductivity`` (S/m) per region name, a region
    without one (absent or None) an insulator that carries no current, and a fixed potential (V) per
    boundary name of ``prescribed_electric_potential``; every other face, and every face between a
    conducting and an insulating region, is insulating. Studio's CAD electric and Joule routes solve with
    this.

    The solve is galerkin's ``electric3d.solve_steady_electric_3d`` on the sub-mesh of the conducting
    tetrahedra (built with ``galerkin.from_mesher``; a boundary name keeps its faces there), which checks
    its free residual and its power balance at 1e-10 (``ValueError`` otherwise). Returns ``(solution,
    solver_version)`` with ``solution`` an ``Electric3DSolution`` on the whole mesh. No conducting region,
    or a fixed-potential name with a face outside the conducting tetrahedra, raises ``ValueError``.

    ``element_conductivity`` ((T,) S/m in tetrahedron order, optional) gives each conducting tetrahedron
    its own conductivity, as a temperature table evaluated at its mean temperature does
    (cad_document_v14.md section 9); ``electrical_conductivity`` then only says which regions conduct.

    ``cache`` (a dict, optional) keeps the conducting sub-mesh between calls: a coupled loop solves on one mesh
    many times with new ``element_conductivity`` only. It is reused while the mesh object, the set of conducting
    tetrahedra and the fixed-potential names are the same, and built again when any of them changes. The
    caller owns it (one per run); the result is the same as without it."""
    from galerkin import __version__ as solver_version, from_mesher
    from galerkin.electric3d import solve_steady_electric_3d
    names = list(mesh.region_names)
    sigma = {r: electrical_conductivity.get(r) for r in names}
    keep = np.array([sigma[names[int(r)]] is not None for r in np.asarray(mesh.regions)], dtype=bool)
    if not keep.any():
        raise ValueError("no region conducts: give at least one region an electrical conductivity")
    tets = np.asarray(mesh.tets, dtype=np.int64)
    key = (id(mesh), keep.tobytes(), tuple(sorted(prescribed_electric_potential)))
    built = cache.get(key) if cache is not None else None
    if built is None or built[0] is not mesh:
        built = (mesh,) + _conducting_submesh(mesh, tets, keep, sigma, names, prescribed_electric_potential, from_mesher)
        if cache is not None:
            cache.clear()
            cache[key] = built
    _, used, conducting_names, sub = built
    # cad_document_v14.md section 9: with ``element_conductivity`` ((T,) S/m in tetrahedron order, from a
    # temperature table) the conducting tetrahedra take those values; the region mapping still says which
    # regions conduct
    by_element = None if element_conductivity is None else np.asarray(element_conductivity, dtype=float)[keep]
    solved = solve_steady_electric_3d(sub, electrical_conductivity=by_element if by_element is not None else
                                      {r: float(sigma[r]) for r in conducting_names},
                                      prescribed_electric_potential={k: float(v) for k, v in
                                                                     prescribed_electric_potential.items()})
    potential = np.full(mesh.num_nodes, np.nan)
    potential[used] = np.asarray(solved.electric_potential, dtype=float)
    current = np.zeros((len(tets), 3))
    current[keep] = np.asarray(solved.current_density, dtype=float)
    joule = np.zeros(len(tets))
    joule[keep] = np.asarray(solved.joule_power_density, dtype=float)
    solution = Electric3DSolution(potential, current, joule, keep,
                                  {k: float(solved.inward_current[k]) for k in prescribed_electric_potential},
                                  float(solved.inward_electric_power), float(solved.joule_power))
    return solution, solver_version
