# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermoelectric.steady3d`` and ``thermoelectric.transient3d``: thermoelectric coolers and generators on a ``3d``
geometry component (format 0.3).

The geometry, mesh routes and boundary names are those of ``joule.steady3d``. One mesh carries the potential and the
temperature, solved together by ``galerkin.thermoelectric3d`` (``galerkin.transient_thermoelectric3d``): the Seebeck,
Peltier and Thomson effects, with ``electrical_conductivity``, ``thermal_conductivity`` and ``seebeck_coefficient`` per
material as constants or ``temperature_table`` records (the electrical conductivity also as ``linear_resistivity``).
Terminals take a potential, a total current or one external resistor. ``contact`` puts an electrical and a thermal
contact resistance on the whole interface of two regions (``simcase.split_regions``).

The summary holds what the engine gives: temperatures, terminal values, the heat rates through the boundaries, the
electric power and the energy balance; heat is not divided into Joule, Peltier and Thomson parts. Signs are written
into it (``outward_sign``, ``current_sign``, ``power_sign``). See ``docs/packages/simcase/thermoelectric3d.md``.
"""

from __future__ import annotations

import re
import time

import numpy as np

from physmat.kernels import told_apart

from . import thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

STEADY = "thermoelectric.steady3d"
TRANSIENT = "thermoelectric.transient3d"
TYPES = (STEADY, TRANSIENT)
RESULT_FORMATS = {STEADY: "thermoelectric.steady3d-result-v1", TRANSIENT: "thermoelectric.transient3d-result-v1"}
FIELD_LAYOUTS = {STEADY: "thermoelectric3d-p1-node-tet-regions-v1",
                 TRANSIENT: "thermoelectric3d-p1-node-tet-regions-history-v1"}
PROPERTIES = ("electrical_conductivity", "thermal_conductivity", "seebeck_coefficient")
KEYS = ("prescribed_electric_potential", "inward_current", "external_resistor", "prescribed_temperature",
        "inward_heat_flux", "convection", "contact", "initial_temperature", "iteration")
CONDUCTANCES = ("electrical_contact_conductance", "thermal_contact_conductance")
#: the boundary maps and the words a refusal uses for each
LABELS = {"prescribed_electric_potential": "Fixed potential", "inward_current": "Terminal current",
          "prescribed_temperature": "Fixed temperature", "inward_heat_flux": "Heat flux", "convection": "Convection"}
#: the most study times a document takes and the most interval values (intervals x nodes) a run holds
MAXIMUM_TIMES = 1000
MAXIMUM_VALUES = 4_000_000
MAXIMUM_ITERATION_LIMIT = 1000
#: a result whose energy balance is off by more than this is refused (as joule.transient3d refuses it)
RESIDUAL_LIMIT = 1e-6
ZERO_CELSIUS = 273.15
SIGNS = {
    "current_sign": "inward_current: the current into the model through each terminal, positive into the model",
    "outward_sign": "outward_heat_rate_by_boundary and outward_heat_rate: positive leaves the body through that "
                    "boundary, so the heat a cooler takes from its cold side is minus the cold boundary's value; the "
                    "Peltier heat at a terminal is included (leads have a Seebeck coefficient of 0)",
    "power_sign": "inward_electric_power: positive enters the model through its terminals; negative for a generator",
}

#: with a contact, in the summary too
CONTACT_SIGN = {
    "contact_sign": "contact_current: positive from the first region of between to the second; contact_heat_rate: the "
                    "total heat that leaves each side into the contact, half of the contact's Joule heat being released "
                    "on each side",
}

#: array name -> (registry quantity or None, location, time axis or None, components)
_MESH_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
}
STEADY_FIELDS = {
    **_MESH_FIELDS,
    "electric_potential": ("electric_potential", "nodes", None, None),
    "temperature": ("temperature", "nodes", None, None),
    "current_density": ("current_density", "tetrahedron_centroids", None, ["x", "y", "z"]),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", None, ["x", "y", "z"]),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None, None),
    "thermal_conductivity": ("thermal_conductivity", "tetrahedron_centroids", None, None),
    "seebeck_coefficient": ("seebeck_coefficient", "tetrahedron_centroids", None, None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None, None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None, None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", None, None),
    "contact_heat_rate": ("contact_heat_rate", "nodes", None, None),                     # with a contact only
}
TRANSIENT_FIELDS = {
    **_MESH_FIELDS,
    "time": ("time", "requested_times", "time", None),
    "temperature": ("temperature", "nodes", "time", None),
    "stored_heat": ("stored_heat", "domain", "time", None),
    "electric_potential": ("electric_potential", "nodes", "time[1:]", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", "time[1:]", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", "time[1:]", None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", "time[1:]", None),
    "heat_storage_rate": ("heat_storage_rate", "nodes", "time[1:]", None),
    "contact_heat_rate": ("contact_heat_rate", "nodes", "time[1:]", None),               # with a contact only
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    out = []
    for kind in TYPES:
        out += _entry_slots(kind)
    results = {"save_fields": True, "plots": False}
    reason = "structural default of thermoelectric documents"
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {STEADY: list(PROPERTIES), TRANSIENT: [*PROPERTIES, "volumetric_heat_capacity"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results, "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": reason},
            {"pattern": "results.plots", "kind": "override", "default": False, "default_reason": reason + " (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _entry_slots(kind):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, *forms, **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", *forms], **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("prescribed_electric_potential"), q("prescribed_electric_potential.*", "prescribed_electric_potential"),
           obj("inward_current"),
           q("inward_current.*", "inward_current", *(["OBJECT"] if kind == TRANSIENT else [])),
           obj("external_resistor"),
           {"pattern": f"{p}.external_resistor.boundaries", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.external_resistor.boundaries[]", "kind": "string"},
           q("external_resistor.resistance", "resistance", required=True),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           obj("contact"), obj("contact.*"),
           {"pattern": f"{p}.contact.*.between", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.contact.*.between[]", "kind": "string"},
           *(q(f"contact.*.{name}", name, required=True) for name in CONDUCTANCES),
           q("initial_temperature", "initial_temperature", required=True),
           obj("iteration", required=True),
           q("iteration.temperature_tolerance", "temperature_tolerance", required=True),
           {**q("iteration.iteration_limit", "iteration_limit"), "forms": ["BC"], "default": 50,
            "default_reason": "count default of the Newton iteration"},
           *(refused(name, f"{kind} takes {name} from materials.<m>") for name in PROPERTIES),
           refused("heat_source_density", f"{kind} is heated by its current and its boundaries only"),
           refused("inward_current_density", "give the terminal's total current: inward_current", "E-KEY-UNKNOWN"),
           refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body, so an "
                                        "outward value is written negated, such as \"-2 W/m^2\")", "E-KEY-UNKNOWN")]
    if kind == TRANSIENT:
        steps = f"{p}.inward_current.*"
        out += [{"pattern": f"{steps}.times", "kind": "quantity", "quantity": "time", "forms": ["TA"], "required": True},
                {"pattern": f"{steps}.values", "kind": "quantity", "quantity": "inward_current", "forms": ["TA"],
                 "required": True}]
    return out


def _refuse_03(tree):
    """A thermoelectric document has a version 1 block with one ``3d`` component."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    types = [e.get("type") for e in physics.values() if isinstance(e, dict)] if isinstance(physics, dict) else []
    kind = types[0] if len(types) == 1 and types[0] in TYPES else STEADY
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    return name, p, f"physics.{name}"


def _check_key(plan, comp, key, where, label):
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"no tag of that name on the extrude route; expected one of {t3.plain(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, label)
    else:
        t3._boundary_faces(plan, comp, key, where, label)


def celsius_hint(value, low, high) -> str:
    """What a temperature outside [low, high] K says about a mix-up of degrees Celsius and kelvin, or nothing."""
    if low <= value + ZERO_CELSIUS <= high:
        return (f" {value:g} K would be inside the range as {value:g} degC: write a temperature in degrees Celsius with "
                f'its unit, "{value:g} degC".')
    if low + ZERO_CELSIUS <= value <= high + ZERO_CELSIUS:
        return (f" The range would hold it if its {low:g} to {high:g} were degrees Celsius: check the unit of the "
                "material's temperatures.")
    return ""


def model_range(record):
    """(low, high) K of a material model record, or None for a constant."""
    if not isinstance(record, dict):
        return None
    if record["model"] == "temperature_table":
        return float(record["temperature"][0]), float(record["temperature"][-1])
    return tuple(float(v) for v in record["valid"]["temperature"])


def _range_refusal(value, low, high, material, prop, path, what="") -> DocumentError:
    told = told_apart(value, low, high)
    return DocumentError(
        f"{told[0]} K lies outside the {told[1]} to {told[2]} K of material {material}'s {prop}{what}; the property is "
        f"not extrapolated.{celsius_hint(value, low, high)}", path=path, code="E-OUTSIDE-VALID")


def _check_models(materials, names) -> None:
    from .electric_joule import _model_checks
    for m in names:
        for prop in PROPERTIES:
            record = materials[m][prop]
            if not isinstance(record, dict):
                if prop != "seebeck_coefficient" and record <= 0:
                    _refuse(f"{prop} must be > 0", f"materials.{m}.{prop}", "E-DOMAIN")
            elif record["model"] == "linear_resistivity":
                _model_checks(record, f"materials.{m}")
            elif prop != "seebeck_coefficient" and min(record["values"]) <= 0:
                index = next(i for i, v in enumerate(record["values"]) if v <= 0)
                _refuse(f"{prop} must be > 0 at every temperature of the table",
                        f"materials.{m}.{prop}.values.values[{index}]", "E-DOMAIN")


def validate_thermoelectric3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f"{STEADY} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    kind = p["type"]
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'required by {kind} (for example "0.1 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind)
    comp, materials = doc.component, doc.si["materials"]
    needed = PROPERTIES + (("volumetric_heat_capacity",) if kind == TRANSIENT else ())
    advice = {"electrical_conductivity": "an insulator takes a small positive value",
              "seebeck_coefficient": "a metal contact or an insulator can take \"0 V/K\""}
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for prop in needed:
            if prop not in materials[mname]:
                _refuse(t3.property_missing(prop, mname, region, kind, advice.get(prop)), f"{where}.{prop}",
                        "E-PROPERTY-MISSING")
    used = list(dict.fromkeys(plan.regions.values()))
    _check_models(materials, used)
    for group, label in LABELS.items():
        for key in p.get(group) or {}:
            _check_key(plan, comp, key, f"{path}.{group}.{key}", label)
    _check_terminals(p, path, plan, comp)
    _check_contacts(p, path, plan)
    if kind == STEADY:
        if not p.get("prescribed_temperature") and not any(
                c["heat_transfer_coefficient"] > 0 for c in (p.get("convection") or {}).values()):
            _refuse("a steady thermoelectric document needs a prescribed temperature or a positive convection "
                    "coefficient on an outer face; a fully insulated body has no steady state",
                    f"{path}.prescribed_temperature", "E-KEY-MISSING")
        if doc.si["study"] != {"type": "single"}:
            _refuse(f'study: {STEADY} supports only {{"type": "single"}}', "study.type")
    else:
        _check_study(doc, p, path)
    limit = p["iteration"]["iteration_limit"]
    if not 1 <= limit <= MAXIMUM_ITERATION_LIMIT:
        _refuse(f"iteration_limit is {limit}; {kind} takes a whole number from 1 to {MAXIMUM_ITERATION_LIMIT}.",
                f"{path}.iteration.iteration_limit", "E-DOMAIN")
    # the start temperature is that of every region
    start = float(p["initial_temperature"])
    for m in used:
        for prop in PROPERTIES:
            limits = model_range(materials[m][prop])
            if limits is not None and not limits[0] <= start <= limits[1]:
                raise _range_refusal(start, *limits, m, prop, f"{path}.initial_temperature")
    electric = {*(p.get("prescribed_electric_potential") or {}), *(p.get("inward_current") or {}),
                *((p.get("external_resistor") or {}).get("boundaries") or [])}
    thermal = {k for g in ("prescribed_temperature", "inward_heat_flux", "convection") for k in p.get(g) or {}}
    for tag in sorted(plan.tags):
        for group, given, words in (
                ("prescribed_electric_potential", electric, "is no terminal: it is electrically insulating"),
                ("prescribed_temperature", thermal, "has no heat condition: it is thermally insulated")):
            found = Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.{group}.{tag}", f"boundary {tag} {words}")
            if tag not in given and not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


def _check_terminals(p, path, plan, comp) -> None:
    volts, amperes = p.get("prescribed_electric_potential") or {}, p.get("inward_current") or {}
    if not volts:
        _refuse("a thermoelectric document needs a fixed potential on at least one outer face (0 V is a usual choice): "
                "currents and a resistor alone leave the potential undetermined",
                f"{path}.prescribed_electric_potential", "E-KEY-MISSING")
    for key in amperes:
        if key in volts:
            _refuse(f"{key} has both a fixed potential and a terminal current; give one of them",
                    f"{path}.inward_current.{key}")
    resistor = p.get("external_resistor")
    if resistor is None:
        return
    where, ends = f"{path}.external_resistor.boundaries", resistor["boundaries"]
    if len(ends) != 2 or ends[0] == ends[1]:
        _refuse("an external resistor joins two different boundaries: give [name, name]", where, "E-VALUE-FORM")
    for i, key in enumerate(ends):
        _check_key(plan, comp, key, f"{where}[{i}]", "External resistor")
        if key in amperes:
            _refuse(f"{key} has a terminal current; the current of a resistor's terminal follows from the solution",
                    f"{where}[{i}]")
    if all(key in volts for key in ends):
        _refuse(f"{ends[0]} and {ends[1]} both have a fixed potential, so the resistor would change nothing in the "
                "model", where)
    if not resistor["resistance"] > 0:
        _refuse("resistance must be > 0", f"{path}.external_resistor.resistance", "E-DOMAIN")


def _check_contacts(p, path, plan) -> None:
    taken = {}
    for name, given in (p.get("contact") or {}).items():
        where, pair = f"{path}.contact.{name}", given["between"]
        if len(pair) != 2 or pair[0] == pair[1]:
            _refuse("a contact lies between two different regions: give [region, region]", f"{where}.between",
                    "E-VALUE-FORM")
        for i, region in enumerate(pair):
            if region not in plan.regions:
                hint = (" (layers of one material are one region on this mesh; give the material twice, under two "
                        "names, to separate them)" if plan.route == "extrude" else "")
                _refuse(f"no region of that name; expected one of {t3.plain(sorted(plan.regions))}{hint}",
                        f"{where}.between[{i}]", "E-SELECTION-UNKNOWN")
        other = taken.setdefault(frozenset(pair), name)
        if other != name:
            _refuse(f"{other} and {name} lie between the same two regions; one contact holds their whole interface",
                    f"{where}.between")
        for key in CONDUCTANCES:
            if not given[key] > 0:
                _refuse(f"{key} must be > 0 (a perfect bond is a pair of regions without a contact)", f"{where}.{key}",
                        "E-DOMAIN")


def _check_study(doc, p, path) -> None:
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {TRANSIENT} takes {{"type": "transient", "time": ...}} with the study times', "study.type")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {TRANSIENT} takes at most {MAXIMUM_TIMES}", "study.time")
    for key, value in (p.get("inward_current") or {}).items():
        if not isinstance(value, dict):
            continue
        where, steps, values = f"{path}.inward_current.{key}", value["times"], value["values"]
        if len(steps) != len(values) or not steps:
            _refuse(f"a stepped current gives one value per time ({len(steps)} times, {len(values)} values)",
                    f"{where}.values", "E-VALUE-FORM")
        if any(not b > a for a, b in zip(steps, steps[1:])):
            _refuse("the times of a stepped current increase strictly", f"{where}.times", "E-DOMAIN")
        if steps[0] != times[0]:
            told = told_apart(times[0], steps[0])
            _refuse(f"a stepped current starts at the first study time ({told[0]} s), not at {told[1]} s",
                    f"{where}.times")
        for i, t in enumerate(steps):
            if not any(t == s for s in times):
                _refuse(f"{t:g} s is not a study time; a current changes at study times only, so that no interval holds "
                        "two values", f"{where}.times.values[{i}]")


# ----------------------------------------------------------------------------- the engine's arguments

def _model(prop, record):
    """galerkin's value of a property: a float, or its model of a ``linear_resistivity`` or ``temperature_table``.
    A table is linear between its points; physmat's sigma(T) record (``"physmat:<record>"``) is read as the record
    gives it, 1/sigma linear between the points, by the model the Joule kinds use."""
    if not isinstance(record, dict):
        return float(record)
    if record["model"] == "linear_resistivity":
        from .electric_joule import conductivity_model_03
        return conductivity_model_03(record)
    if prop == "electrical_conductivity" and record.get("interpolation") == "reciprocal_of_linear":
        from .electrical_conductivity_table import model
        return model(record)
    from .thermal_conductivity_table import conductivity_model
    table = conductivity_model(record)
    if prop == "thermal_conductivity":
        return table
    from galerkin.temperature_joule_heating import ConductivityModel
    from galerkin.thermoelectric3d import SeebeckModel
    of = ConductivityModel if prop == "electrical_conductivity" else SeebeckModel
    return of(table.evaluate, table.temperature_range, table.derivative)


def stepped_current(steps):
    """``time -> A`` of a stepped current: the value of the last step at or before the time."""
    times, values = np.asarray(steps["times"], dtype=float), np.asarray(steps["values"], dtype=float)
    return lambda t: float(values[max(int(np.searchsorted(times, t, side="right")) - 1, 0)])


def solver_inputs(doc, mesh, built):
    """``(mesh, keyword arguments of the galerkin solve, {name: nodes} of the fixed temperatures, faces of every
    name)``. One mesh carries both fields, so each face carries one name."""
    name, p = next(iter(doc.si["physics"].items()))
    path, materials, kind = f"physics.{name}", doc.si["materials"], p["type"]
    table = t3._region_materials(doc, mesh)
    volts, amperes = p.get("prescribed_electric_potential") or {}, p.get("inward_current") or {}
    resistor = p.get("external_resistor")
    ends = list(resistor["boundaries"]) if resistor else []
    terminals = {}
    for key in dict.fromkeys([*volts, *amperes, *ends]):
        group = next((g for g, names in (("prescribed_electric_potential", volts), ("inward_current", amperes))
                      if key in names), None)
        where = f"{path}.{group}.{key}" if group else f"{path}.external_resistor.boundaries"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        for other, taken in terminals.items():
            if np.intersect1d(faces, taken).size:
                _refuse(f"{other} and {key} share nodes; choose terminals that do not touch.", where)
        terminals[key] = faces
    claims = {key: faces for (_g, key), faces in thermal3d_natural.check(doc, mesh, built).items()}
    owner = {}
    for key, faces in (*terminals.items(), *claims.items()):
        for f in thermal3d_natural.face_keys(faces):
            other = owner.setdefault(f, key)
            if other != key:
                _refuse(f"{other} and {key} name some of the same faces; {kind} solves both fields on one mesh, where "
                        "each face carries one name: give the terminal and the heat condition under one name.", path)
        if key in terminals and key in claims and (thermal3d_natural.face_keys(terminals[key])
                                                   != thermal3d_natural.face_keys(claims[key])):
            _refuse(f"{key} selects different faces as a terminal and as a heat condition", path)
    solve_mesh = thermal3d_natural.tagged(mesh, {**terminals, **claims})
    fixed, by_key = t3.prescribed_nodes(doc, mesh, built)
    _check_fixed(doc, mesh, table, by_key, path)
    kwargs = {prop: {r: _model(prop, materials[m][prop]) for r, m in table.items()} for prop in PROPERTIES}
    kwargs.update(prescribed_temperature=fixed,
                  prescribed_electric_potential={k: float(v) for k, v in volts.items()},
                  temperature_tolerance=float(p["iteration"]["temperature_tolerance"]),
                  iteration_limit=int(p["iteration"]["iteration_limit"]))
    if amperes:
        kwargs["inward_current"] = {k: stepped_current(v) if isinstance(v, dict) else float(v)
                                    for k, v in amperes.items()}
    if resistor:
        kwargs["external_resistor"] = {tuple(ends): float(resistor["resistance"])}
    if p.get("inward_heat_flux"):
        kwargs["inward_heat_flux"] = {k: float(v) for k, v in p["inward_heat_flux"].items()}
    if p.get("convection"):
        kwargs["convection"] = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                                for k, c in p["convection"].items()}
    start = np.full(mesh.num_nodes, float(p["initial_temperature"]))
    if kind == TRANSIENT:
        start[list(fixed)] = list(fixed.values())
        kwargs["time"] = np.array(doc.si["study"]["time"], dtype=float)
        kwargs["volumetric_heat_capacity"] = {r: float(materials[m]["volumetric_heat_capacity"])
                                              for r, m in table.items()}
    kwargs["initial_temperature"] = start
    return solve_mesh, kwargs, by_key, {**terminals, **claims}


def contact_tags(name, pair):
    """The solve mesh's tags of a contact's two sides."""
    return tuple(f"contact:{name}:{region}" for region in pair)


def separate(doc, mesh, built, solve_mesh, kwargs, faces):
    """``(split, kwargs, faces)`` for a document with contacts: the solve mesh with its own nodes on each side of every
    contact (``split_regions.SplitMesh``) and the engine's arguments and the faces in its numbers."""
    from .split_regions import split_regions
    name, p = next(iter(doc.si["physics"].items()))
    path, contacts = f"physics.{name}", p["contact"]
    names, regions = list(solve_mesh.region_names), np.asarray(solve_mesh.regions)
    pairs = {tuple(c["between"]): contact_tags(key, c["between"]) for key, c in contacts.items()}
    try:
        split = split_regions(solve_mesh, pairs)
    except ValueError:
        for key, c in contacts.items():                    # name the contact whose regions do not meet
            try:
                split_regions(solve_mesh, {tuple(c["between"]): contact_tags(key, c["between"])})
            except ValueError as exc:
                raise DocumentError(f"{exc}; a contact needs two regions that touch in a face",
                                    path=f"{path}.contact.{key}.between", code="E-CONTRACT") from exc
        raise
    for key, c in contacts.items():
        a, b = (split.mesh.tagged_faces[tag] for tag in contact_tags(key, c["between"]))
        common = np.intersect1d(a, b)
        if common.size:
            beside = np.unique(regions[np.isin(split.mesh.tets, common).any(axis=1)])
            third = [names[r] for r in beside if names[r] not in c["between"]]
            _refuse(f"{t3.plain(third)} is bonded to both {c['between'][0]} and {c['between'][1]} at the edge of this "
                    "contact, so the two sides cannot differ there. Give "
                    f"{t3.plain(third)} a contact with one of them too.", f"{path}.contact.{key}")
    fixed = {}
    for key, given in t3.prescribed_faces(doc, mesh, built).items():
        fixed.update(dict.fromkeys(np.unique(split.faces(given)).tolist(), float(p["prescribed_temperature"][key])))
    fixed = dict(sorted(fixed.items()))
    start = np.asarray(kwargs["initial_temperature"])[split.source]
    if p["type"] == TRANSIENT:
        start = np.full(split.mesh.num_nodes, float(p["initial_temperature"]))
        start[list(fixed)] = list(fixed.values())
    kwargs = {**kwargs, "prescribed_temperature": fixed, "initial_temperature": start,
              **{q: {contact_tags(key, c["between"]): float(c[q]) for key, c in contacts.items()} for q in CONDUCTANCES}}
    return split, kwargs, {key: split.faces(given) for key, given in faces.items()}


def _check_fixed(doc, mesh, table, by_key, path) -> None:
    """Refuse, before the solve, a fixed temperature outside a model's range of a region its nodes belong to."""
    p, materials = doc.si["physics"][path.split(".", 1)[1]], doc.si["materials"]
    names = list(mesh.region_names)
    for key, nodes in by_key.items():
        value = float(p["prescribed_temperature"][key])
        for r in np.unique(np.asarray(mesh.regions)[np.isin(mesh.tets, nodes).any(axis=1)]):
            material = table[names[int(r)]]
            for prop in PROPERTIES:
                limits = model_range(materials[material][prop])
                if limits is not None and not limits[0] <= value <= limits[1]:
                    raise _range_refusal(value, *limits, material, prop, f"{path}.prescribed_temperature.{key}")


def _check_electric_anchors(doc, mesh, route, kwargs, faces) -> None:
    """Refuse a separate body with no fixed potential, directly or through the resistor."""
    name = next(iter(doc.si["physics"]))
    labels, of_tet = t3.bodies(mesh)
    grounded = {int(b) for key in kwargs["prescribed_electric_potential"] for b in np.unique(labels[faces[key]])}
    for a, b in kwargs.get("external_resistor") or {}:
        ends = [{int(x) for x in np.unique(labels[faces[key]])} for key in (a, b)]
        if any(e & grounded for e in ends):
            grounded |= ends[0] | ends[1]
    for body in np.unique(of_tet).tolist():
        if body not in grounded:
            where = f"physics.{name}.prescribed_electric_potential"
            _refuse(f"{t3.body_label(doc, mesh, route, of_tet == body)} is a separate body with no fixed potential, so "
                    "its potential is not set; give one of its faces a fixed potential, or join it to a body that has "
                    "one.", where)


# ----------------------------------------------------------------------------- running

#: galerkin's words for a temperature outside a property's range
_LEFT_RANGE = re.compile(r"(electrical_conductivity|thermal_conductivity|seebeck_coefficient)\['([^']+)'\]: temperature "
                         r"\[([^,]+), ([^\]]+)\] K outside \[([^,]+), ([^\]]+)\] K")


def refusal(doc, mesh, exc) -> DocumentError:
    """The coded refusal of a galerkin error: a table left during the solve (E-OUTSIDE-VALID at the property), no
    state found (E-LOOP-DIVERGED at the entry) or any other refusal of the inputs (``thermal3d.solver_refusal``)."""
    from galerkin.thermoelectric3d import ThermoelectricConvergenceError
    name, p, path = _entry(doc)
    if not isinstance(exc, ThermoelectricConvergenceError):
        return t3.solver_refusal(name, p["type"], exc)
    interval = getattr(exc, "time_index", None)
    when = "" if interval is None else (f"On interval {interval - 1} ({doc.si['study']['time'][interval - 1]:g} to "
                                        f"{exc.time:g} s): ")
    found = _LEFT_RANGE.search(str(exc))
    if found:
        prop, region, low, high, lo, hi = found.groups()
        low, high, lo, hi = (float(re.sub(r"^np\.float64\(|\)$", "", v)) for v in (low, high, lo, hi))
        material = t3._region_materials(doc, mesh).get(region, region)
        reached = high if high > hi else low
        # what the solution reaches is no mix-up of units, and the start and the fixed temperatures were checked; an
        # ambient temperature may lie outside a table, so a mix-up can still be in one
        hint = next((f" physics.{name}.convection.{k}.ambient_temperature:{said}" for k, c in (p.get("convection") or {}).items()
                     if (said := celsius_hint(float(c["ambient_temperature"]), lo, hi))), "")
        told = told_apart(lo, hi, reached, spec=(".6g", ".6g", ".4g"))
        return DocumentError(
            f"{when}the solution leaves the {told[0]} to {told[1]} K of material {material}'s {prop} (a Newton step reached "
            f"{told[2]} K in region {region}); the property is not extrapolated. Give values that cover the "
            f"temperatures, or lower the current or voltage.{hint}",
            path=f"materials.{material}.{prop}", code="E-OUTSIDE-VALID")
    limit = int(p["iteration"]["iteration_limit"])
    if len(exc.history) >= limit:
        advice = (f"The iteration stopped at iteration_limit {limit}. That does not prove that there is no solution: "
                  "raise iteration.iteration_limit" + (" or shorten the interval" if interval is not None else
                                                       " or start from an initial_temperature closer to it")
                  + ". If it still stops, lower the current or voltage")
    else:
        advice = ("There may be no solution at a positive temperature: with this current the Joule heat may grow faster "
                  "than it is conducted away (thermal runaway), or the Peltier heat may exceed what conduction brings. "
                  "Lower the current or voltage" + (", or shorten the interval" if interval is not None else ""))
    return DocumentError(f"{when}no {'state' if interval is not None else 'steady state'} was found. {advice}. The "
                         f"solver's words: {exc.reason}", path=path, code="E-LOOP-DIVERGED")


def run_thermoelectric3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_thermoelectric3d(doc, mesh, verbose=True):
    """Solve a ``thermoelectric.steady3d`` or ``thermoelectric.transient3d`` document on an existing mesh:
    ``build_thermal3d_mesh``'s result for the document, or that mesh read back by ``mesh3d_from_arrays``. The result
    is ``simcase.run``'s, bit for bit, with no mesh time."""
    doc.validate()
    if doc.sole_physics()[1].get("type") not in TYPES:
        raise DocumentError(f"solve_thermoelectric3d takes a {STEADY} or {TRANSIENT} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.thermoelectric3d import ThermoelectricConvergenceError, solve_steady_thermoelectric_3d
    from galerkin.transient_thermoelectric3d import solve_transient_thermoelectric_3d
    transient = doc.sole_physics()[1]["type"] == TRANSIENT
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    if transient:
        intervals = len(doc.si["study"]["time"]) - 1
        if intervals * mesh.num_nodes > MAXIMUM_VALUES:
            _refuse(f"study.time: {intervals} intervals × {mesh.num_nodes:,} nodes = {intervals * mesh.num_nodes:,} "
                    f"interval values; the limit is {MAXIMUM_VALUES:,}", "study.time", "E-MESH-ESTIMATE")
    t0 = time.perf_counter()
    solve_mesh, kwargs, by_key, faces = solver_inputs(doc, mesh, built)
    _check_electric_anchors(doc, solve_mesh, route, kwargs, faces)
    if not transient:
        t3.check_anchors(doc, solve_mesh, route, kwargs)
    split = None
    if doc.sole_physics()[1].get("contact"):
        split, kwargs, faces = separate(doc, mesh, built, solve_mesh, kwargs, faces)
        solve_mesh = split.mesh
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solution = (solve_transient_thermoelectric_3d if transient else solve_steady_thermoelectric_3d)(
            solve_mesh, **kwargs)
    except (ValueError, ThermoelectricConvergenceError) as exc:
        raise refusal(doc, mesh, exc) from exc
    flag_contacts(doc, solve_mesh, kwargs, faces, solution)
    from . import convection_corner, thermoelectric_runaway
    convection_corner.flag(doc, solve_mesh, kwargs, solution.temperature)
    if not transient:
        cold = t3.prescribed_faces(doc, mesh, built).values()
        thermoelectric_runaway.flag(doc, solve_mesh, kwargs, solution, [f if split is None else split.faces(f) for f in cold])
    residual = np.atleast_1d(solution.relative_conservation_residual)
    if np.max(residual) > RESIDUAL_LIMIT:
        _refuse(f"The energy balance is off by {float(np.max(residual)):.2g} of the heat rates, more than "
                f"{RESIDUAL_LIMIT:g}: the values are too far apart in size for the solve to keep its digits.",
                "study.time" if transient else f"physics.{next(iter(doc.si['physics']))}")
    if transient:
        from .heat_range import add_time_note, slowest_diffusivity
        p = next(iter(doc.si["physics"].values()))
        steps = [t for v in (p.get("inward_current") or {}).values() if isinstance(v, dict) for t in v["times"]]
        add_time_note((doc,), p, solution.time, solution.temperature, solve_mesh.nodes,
                      None if split else slowest_diffusivity(doc.si["materials"], t3._region_materials(doc, solve_mesh)),
                      list(kwargs["prescribed_temperature"] or {}), switches=steps)
    result = (TransientThermoelectric3DRunResult if transient else Thermoelectric3DRunResult)(
        doc, mesh, solution, route, kwargs, by_key, faces, {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built,
        split)
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.lines()]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _fields_at(mesh, kwargs, potential, temperature):
    """``(electrical conductivity (T,) S/m, current density (T, 3) A/m^2)`` of one interval of a transient, whose history holds
    the two nodal fields: the engine's J = -sigma (grad V + S grad T) at each tetrahedron's mean temperature."""
    tets, regions = np.asarray(mesh.tets), np.asarray(mesh.regions)
    mean = np.asarray(temperature)[tets].mean(axis=1)

    def values(prop):
        out = np.empty(len(tets))
        for i, name in enumerate(mesh.region_names):
            law, mine = kwargs[prop][name], regions == i
            if hasattr(law, "evaluate"):
                out[mine] = law.evaluate(np.clip(mean[mine], *law.temperature_range))
            else:
                out[mine] = float(law)
        return out
    p = np.asarray(mesh.nodes, dtype=float)[tets]
    inverse = np.linalg.inv(p[:, 1:] - p[:, :1])                                          # its columns are the gradients of 3 corners

    def slope(field):
        u = np.asarray(field, dtype=float)[tets]
        return np.einsum("tda,ta->td", inverse, u[:, 1:] - u[:, :1])
    sigma = values("electrical_conductivity")
    seebeck = values("seebeck_coefficient")
    return sigma, _above_rounding(mesh, -sigma[:, None] * (slope(potential) + seebeck[:, None] * slope(temperature)), sigma,
                                  seebeck, potential, temperature)


def _above_rounding(mesh, current_density, conductivity, seebeck, potential, temperature):
    """``current_density`` with 0 where it is the rounding of the fields it is the difference of: a body at one temperature and one
    potential carries nothing, and its rounding must not be told as currents that go round."""
    span = np.abs(potential).max() + np.abs(seebeck).max() * np.abs(temperature).max()
    size = np.linalg.norm(np.asarray(current_density), axis=1)
    return np.where((size > 1e-12 * np.asarray(conductivity) * span / np.cbrt(mesh.volumes()))[:, None], current_density, 0.0)


def flag_contacts(doc, mesh, kwargs, faces, solution) -> None:
    """``W-CONTACT-WITHOUT-AREA`` (``contact_without_area``). A temperature difference drives a current without a terminal too, so a
    body may carry one that goes round in it. The nodes of an electrical contact are passed over: a current enters there."""
    from . import contact_without_area
    _name, p = next(iter(doc.si["physics"].items()))
    resistor = p.get("external_resistor")
    terminals = {key: faces[key] for key in (*(p.get("prescribed_electric_potential") or {}), *(p.get("inward_current") or {}),
                                             *(resistor["boundaries"] if resistor else ()))}
    tags = [tag for key, c in (p.get("contact") or {}).items() for tag in contact_tags(key, c["between"])]
    skip = np.unique(np.concatenate([np.ravel(mesh.tagged_faces[tag]) for tag in tags])) if tags else None
    more = {"skip": skip, "rounds": True}
    if np.ndim(solution.temperature) == 1:
        contact_without_area.flag(doc, mesh, solution.electrical_conductivity, _above_rounding(
            mesh, solution.current_density, solution.electrical_conductivity, solution.seebeck_coefficient,
            solution.electric_potential, solution.temperature), terminals, **more)
        return
    times, warm = np.asarray(solution.time), np.asarray(solution.temperature)
    contact_without_area.flag_history(doc, mesh, (
        (times[i], times[i + 1], lambda i=i: _fields_at(mesh, kwargs, solution.electric_potential[i], warm[i + 1])[0],
         lambda i=i: _fields_at(mesh, kwargs, solution.electric_potential[i], warm[i + 1])[1])
        for i in range(len(times) - 1)), terminals, **more)


# ----------------------------------------------------------------------------- the results

class Thermoelectric3DRunResult:
    """The result of a ``thermoelectric.steady3d`` run: the mesh, galerkin's ``SteadyThermoelectric3DResult`` as
    ``solution``, the route and the engine's arguments. With a contact ``mesh`` holds a node on each side of it, and
    ``bonded_mesh`` is the mesh as it was generated; without one they are the same mesh."""

    result_format = RESULT_FORMATS[STEADY]
    field_layout = FIELD_LAYOUTS[STEADY]
    fields = STEADY_FIELDS
    heat_rate_rule = t3.HEAT_RATE_RULE

    def __init__(self, doc, mesh, solution, route, inputs, by_key, faces, timings, built=None, split=None):
        self.doc, self.bonded_mesh, self.solution, self.route, self.inputs = doc, mesh, solution, route, inputs
        self.split, self.mesh = split, mesh if split is None else split.mesh
        if split is None:
            self.fields = {k: v for k, v in self.fields.items() if k != "contact_heat_rate"}
        self.by_key, self.faces, self.timings, self.built = by_key, faces, timings, built
        self.log = []

    @property
    def temperature(self):
        return self.solution.temperature

    @property
    def electric_potential(self):
        return self.solution.electric_potential

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def _entry(self):
        return next(iter(self.doc.si["physics"].items()))

    def arrays(self) -> dict:
        """The ``fields.npz`` arrays: the mesh and the engine's own arrays."""
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        out.update({key: np.asarray(getattr(self.solution, key), dtype=float) for key in self.fields if key not in out})
        return out

    def _array_items(self):
        yield from self.arrays().items()

    def outward_heat_rate_by_boundary(self) -> dict:
        """W per name, positive out of the body (an array of one value per interval for a transient): minus the
        reaction of a fixed temperature (names that share an edge as ``thermal.steady3d`` splits it), minus the
        prescribed flux and h (T - T_ambient) over a convection."""
        _name, p = self._entry()
        reaction = np.asarray(self.solution.reaction_heat_rate)
        series = reaction.ndim == 2
        T = np.asarray(self.solution.temperature)
        T = T[1:] if series else T[None]
        if self.split is not None:
            reaction = self.split.gather(reaction)
        out = {key: -np.asarray(value) for key, value in
               t3.fixed_heat_rates(self.doc, self.bonded_mesh, self.built, self.by_key, reaction).items()}
        nodes = np.asarray(self.mesh.nodes)
        for kind in ("inward_heat_flux", "convection"):
            for key, given in (p.get(kind) or {}).items():
                faces = self.faces[key]
                points = nodes[faces]
                area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
                if kind == "inward_heat_flux":
                    rate = np.full(len(T), -float(given) * float(area.sum()))
                else:
                    h, ambient = float(given["heat_transfer_coefficient"]), float(given["ambient_temperature"])
                    rate = h * (T[:, faces].mean(axis=2) @ area - ambient * float(area.sum()))
                out[key] = out.get(key, 0.0) + (rate if series else rate[0])
        return {key: value if series else float(value) for key, value in out.items()}

    def balance(self) -> dict:
        """The integrated values in SI, as the engine gives them (one value per interval for a transient)."""
        s = self.solution
        series = np.ndim(s.inward_electric_power) == 1

        def total(rate):
            return np.asarray(rate).sum(axis=-1)

        outward = -total(s.reaction_heat_rate) + total(s.outward_convective_heat_rate) \
            + total(s.outward_prescribed_heat_rate)
        out = {"terminal_electric_potential": dict(s.terminal_electric_potential), "inward_current": dict(s.inward_current),
               "inward_electric_power": s.inward_electric_power, "outward_heat_rate": outward,
               "outward_heat_rate_by_boundary": self.outward_heat_rate_by_boundary()}
        if self.inputs.get("external_resistor"):
            out["resistor_power"] = s.resistor_power
        if self.split is not None:
            out["contact_joule_power"] = s.contact_joule_power
        if series:
            out["heat_storage_rate"] = total(s.heat_storage_rate)
        out.update(heat_rate_imbalance=s.heat_rate_imbalance,
                   relative_conservation_residual=s.relative_conservation_residual,
                   iteration_count=s.iteration_count if series else len(s.history))
        return out

    def contacts(self) -> dict:
        """Per contact: its area (m^2), ``contact_current`` (A, from the first region of ``between`` to the second) and
        per side the lowest, highest and area-averaged temperature (K) and ``contact_heat_rate``, the total heat
        leaving the side into the contact (W); the engine gives that heat per node, so it is left out where a node
        belongs to two contacts. In a transient the current and the heat have one value per interval, the temperatures one per time."""
        _name, p = self._entry()
        T, heat, nodes = np.asarray(self.temperature), np.asarray(self.solution.contact_heat_rate), self.mesh.nodes
        out = {}
        for key, given in (p.get("contact") or {}).items():
            tags = contact_tags(key, given["between"])
            sides = {region: self.mesh.tagged_faces[tag] for region, tag in zip(given["between"], tags)}
            points = nodes[sides[given["between"][0]]]
            area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
            entry = {"area": float(area.sum()), "contact_current": self.solution.contact_current[tags], "sides": {}}
            for region, faces in sides.items():
                here = np.unique(faces)
                entry["sides"][region] = {
                    "minimum_temperature": T[..., here].min(axis=-1),
                    "maximum_temperature": T[..., here].max(axis=-1),
                    "mean_temperature": T[..., faces].mean(axis=-1) @ area / area.sum()}
            out[key] = entry
        owners = np.zeros(self.mesh.num_nodes, dtype=int)
        used = {(key, region): np.unique(self.mesh.tagged_faces[tag]) for key, given in (p.get("contact") or {}).items()
                for region, tag in zip(given["between"], contact_tags(key, given["between"]))}
        for here in used.values():
            owners[here] += 1
        for (key, region), here in used.items():
            if np.all(owners[here] == 1):
                out[key]["sides"][region]["contact_heat_rate"] = heat[..., here].sum(axis=-1)
        return out

    def lines(self) -> list:
        b, T = self.balance(), np.asarray(self.temperature)
        return [f"temperature: {T.min():.6g} K to {T.max():.6g} K",
                "inward_current " + ", ".join(f"{k} {v:.6g} A" for k, v in b["inward_current"].items()),
                "terminal_electric_potential " + ", ".join(f"{k} {v:.6g} V"
                                                           for k, v in b["terminal_electric_potential"].items()),
                "outward_heat_rate_by_boundary " + ", ".join(f"{k} {v:.6g} W" for k, v in
                                                             b["outward_heat_rate_by_boundary"].items()),
                f"inward_electric_power {b['inward_electric_power']:.6g} W; converged in {b['iteration_count']} Newton steps"]

    #: how a balance key's numbers are named in the registry
    _QUANTITY = {"terminal_electric_potential": "electric_potential", "outward_heat_rate_by_boundary": "outward_heat_rate",
                 "resistor_power": "joule_power", "contact_joule_power": "joule_power", "contact_current": "current"}

    def _balance_summary(self) -> dict:
        from . import results_common
        out = {}
        for key, value in self.balance().items():
            quantity = self._QUANTITY.get(key, key)

            def entry(v):
                if key == "iteration_count":
                    return [int(x) for x in v] if np.ndim(v) else int(v)
                return results_common.tagged_array(np.asarray(v).tolist(), quantity) if np.ndim(v) \
                    else results_common.value_object(float(v), quantity)
            out[key] = {k: entry(v) for k, v in value.items()} if isinstance(value, dict) else entry(value)
        return out

    def _contact_summary(self) -> dict:
        from . import results_common
        _name, p = self._entry()

        def entry(key, value):
            quantity = self._QUANTITY.get(key, key)
            return results_common.tagged_array(np.asarray(value).tolist(), quantity) if np.ndim(value) \
                else results_common.value_object(float(value), quantity)
        return {key: {"between": list(p["contact"][key]["between"]),
                      **{q: entry(q, p["contact"][key][q]) for q in CONDUCTANCES},
                      **{q: entry(q, found[q]) for q in ("area", "contact_current")},
                      "sides": {region: {q: entry(q, v) for q, v in side.items()}
                                for region, side in found["sides"].items()}}
                for key, found in self.contacts().items()}

    def _history(self) -> dict:
        from .results_common import value_object as vo
        T = np.asarray(self.temperature)
        return {"minimum_temperature": vo(float(T.min()), "minimum_temperature"),
                "maximum_temperature": vo(float(T.max()), "maximum_temperature")}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = self._entry()
        materials, table, volumes = doc.si["materials"], t3._region_materials(doc, self.mesh), self.mesh.volumes()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(np.shape(a)),
                      "components": self.fields[k][3], **({"time_axis": self.fields[k][2]} if self.fields[k][2] else {})}
                  for k, a in self.arrays().items()}

        def material(prop, record):
            model = record.get("model") if isinstance(record, dict) else None
            if model not in ("temperature_table", "linear_resistivity"):   # a number, or what the solve does not read
                return results_common.material_summary({"": {prop: record}})[""][prop]
            if model == "temperature_table":
                return {"model": "temperature_table", "temperature": ta(record["temperature"], "temperature"),
                        "values": ta(record["values"], prop)}
            from .joule_temperature_regions import _MODEL_KEYS
            return {"model": model, **{k: vo(record[k], k) for k in _MODEL_KEYS},
                    "valid": {"temperature": [vo(t, "temperature") for t in record["valid"]["temperature"]]}}

        def current(value):
            if isinstance(value, dict):
                return {"times": ta(value["times"], "time"), "values": ta(value["values"], "inward_current")}
            return vo(value, "inward_current")

        result = {"name": doc.si["name"], "physics_name": name, "physics_type": p["type"],
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "mesh_route": self.route, "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(volumes[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": {m: {k: material(k, v) for k, v in spec.items()} for m, spec in materials.items()},
                  **SIGNS, **(CONTACT_SIGN if self.split is not None else {}), "heat_rate_rule": self.heat_rate_rule,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.bonded_mesh.tagged_faces)},
                  "initial_temperature": vo(p["initial_temperature"], "initial_temperature"),
                  "iteration": {"temperature_tolerance": vo(p["iteration"]["temperature_tolerance"],
                                                            "temperature_tolerance"),
                                "iteration_limit": int(p["iteration"]["iteration_limit"])},
                  "prescribed_electric_potential": {k: vo(v, "prescribed_electric_potential") for k, v in
                                                    p["prescribed_electric_potential"].items()}}
        if p.get("inward_current"):
            result["prescribed_inward_current"] = {k: current(v) for k, v in p["inward_current"].items()}
        if p.get("external_resistor"):
            result["external_resistor"] = {"boundaries": list(p["external_resistor"]["boundaries"]),
                                           "resistance": vo(p["external_resistor"]["resistance"], "resistance")}
        for key in ("prescribed_temperature", "inward_heat_flux"):
            if p.get(key):
                result[key] = {k: vo(v, key) for k, v in p[key].items()}
        if p.get("convection"):
            result["convection"] = {k: {q: vo(c[q], q) for q in ("heat_transfer_coefficient", "ambient_temperature")}
                                    for k, c in p["convection"].items()}
        result.update(self._history())
        result["balance"] = self._balance_summary()
        if self.split is not None:
            result["contact"] = self._contact_summary()
        result["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as ``joule.steady3d`` writes them."""
        from .joule3d import Joule3DRunResult
        return Joule3DRunResult.save(self, outdir)


class TransientThermoelectric3DRunResult(Thermoelectric3DRunResult):
    """The result of a ``thermoelectric.transient3d`` run; ``solution`` is galerkin's
    ``TransientThermoelectric3DResult``. Rates are per interval, at its end."""

    result_format = RESULT_FORMATS[TRANSIENT]
    field_layout = FIELD_LAYOUTS[TRANSIENT]
    fields = TRANSIENT_FIELDS

    @property
    def time(self):
        return self.solution.time

    def lines(self) -> list:
        T, times = np.asarray(self.temperature), np.asarray(self.time)
        row = int(np.argmin(T.min(axis=1)))
        return [f"{len(times)} study times, {len(times) - 1} intervals",
                f"temperature: {T.min():.6g} K (at {times[row]:g} s) to {T.max():.6g} K",
                f"largest relative energy residual {float(np.max(self.solution.relative_conservation_residual)):.2g}"]

    def _history(self) -> dict:
        from .results_common import tagged_array as ta
        from .thermal_transient3d import _node_regions
        T, regions = np.asarray(self.temperature), _node_regions(self.mesh)

        def place(node):
            return {"node": int(node), "position": ta(self.mesh.nodes[node].tolist(), "position"),
                    "regions": regions(int(node))}
        return {"study": {"type": "transient", "time": ta(np.asarray(self.time).tolist(), "time")},
                "minimum_temperature": ta(T.min(axis=1).tolist(), "minimum_temperature"),
                "maximum_temperature": ta(T.max(axis=1).tolist(), "maximum_temperature"),
                "minimum_temperature_location": [place(n) for n in np.argmin(T, axis=1)],
                "maximum_temperature_location": [place(n) for n in np.argmax(T, axis=1)],
                "stored_heat": ta(np.asarray(self.solution.stored_heat).tolist(), "stored_heat")}


def summary_thermoelectric3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, where = _entry(doc)
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    what = "transient" if p["type"] == TRANSIENT else "steady"
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: {what} thermoelectric conduction on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}"]
    for group in ("prescribed_electric_potential", "inward_current", "prescribed_temperature", "inward_heat_flux"):
        if p.get(group):
            out.append(f"  {group} " + t3.plain(f"{k} stepped" if isinstance(v, dict) else
                                                f"{k} {t3.authored_entry(doc, f'{where}.{group}', k)}"
                                                for k, v in p[group].items()))
    if p.get("external_resistor"):
        out.append(f"  external_resistor {_authored(doc, f'{where}.external_resistor.resistance')} between "
                   + " and ".join(p["external_resistor"]["boundaries"]))
    for key, given in (p.get("contact") or {}).items():
        out.append(f"  contact {key} between {' and '.join(given['between'])}")
    if p.get("convection"):
        out.append(f"  convection on {t3.plain(sorted(p['convection']))}")
    out.append("  other exterior faces electrically and thermally insulating")
    out.append(f"  result: {RESULT_FORMATS[p['type']]}; layout: {FIELD_LAYOUTS[p['type']]}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="thermoelectric3d", types=frozenset(TYPES), precedence=77,
    validate=validate_thermoelectric3d, run=run_thermoelectric3d, summary=summary_thermoelectric3d,
    result_types=(Thermoelectric3DRunResult, TransientThermoelectric3DRunResult), fresh_output=True,
    stage_refusal="{stage} is not a stage of the thermoelectric types; use run(document)",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
