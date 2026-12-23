# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.buoyant2d``: steady laminar natural convection (Boussinesq) in fluid regions, with heat conduction in
solid regions, solved together.

A format 0.3 document with one version 1 component of dimension ``2d`` (per metre of depth), meshed by
``mesh.element_size`` on the region route of ``thermal.conjugate2d``. One physics entry, solved by
``galerkin.buoyant_flow.solve_buoyant_flow``: Taylor–Hood flow on the fluid regions (each part that shares no edge
with another has its own pressure level), P2 temperature on every region, one Newton system with gravity
continuation.

A material that gives ``dynamic_viscosity`` is a fluid; it needs ``mass_density``, ``thermal_conductivity``, the
expansion coefficient (``BETA_KEY``, a number: physmat has none and 1/T_ref is never assumed) and
``volumetric_heat_capacity`` or ``specific_heat_capacity``. ``mass_density``, ``dynamic_viscosity`` and
``specific_heat_capacity`` may name a physmat temperature table (``"physmat:dry_air_vs_temperature"``), evaluated at
``reference_temperature`` (the Boussinesq reference state). Every other material is a solid and needs
``thermal_conductivity`` (a local value or a physmat material). The fluid–solid border is a no-slip wall named
``interface``.

The entry takes ``reference_temperature`` and ``gravitational_acceleration`` (both required, no default), a
``flow`` block (``prescribed_velocity``, ``traction``, ``body_force_density``), the heat keys of a region document,
``stabilization``, and the continuation limits ``load_step_count`` (gravity steps) and ``iteration_limit`` (Newton
iterations per step). See docs/packages/simcase/buoyant_flow.md.
"""

from __future__ import annotations

import re
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import conjugate_heat2d as heat2d
from . import em_axisymmetric as common
from . import flow2d
from . import results_common, velocity_profile
from .diagnostics import DocumentError, forget
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.buoyant2d"
RESULT_FORMAT = "thermal.buoyant2d-result-v1"
FIELD_LAYOUT = "buoyant2d-p2-temperature-taylor-hood-flow-v1"
INTERFACE = heat2d.INTERFACE
#: the fluid's expansion coefficient, the material key and the engine keyword
BETA_KEY = "isobaric_expansion_coefficient"
HEAT_KEYS = heat2d.HEAT_KEYS
FLOW_KEYS = frozenset({"prescribed_velocity", "traction", "body_force_density"})
#: the engine's defaults (galerkin.buoyant_flow)
LOAD_STEPS, ITERATIONS = 8, 30
ENERGY_BALANCE_LIMIT = heat2d.ENERGY_BALANCE_LIMIT
#: a constant library value taken at a temperature further than this from T_ref is noted (I-LIBRARY-TEMPERATURE)
LIBRARY_TEMPERATURE_NOTE = 1.0
#: fluid properties a document may give as a physmat temperature table, evaluated at T_ref
TABLE_KEYS = ("mass_density", "dynamic_viscosity", "specific_heat_capacity")
#: fluid keys that a solid (no dynamic_viscosity) does not read here; they are noted (I-UNUSED-PROPERTY)
#: the gap Nusselt number is left out when the hot wall's intake and the cold wall's release differ by more
NUSSELT_BALANCE = 1e-2
SOLID_NOTE_KEYS = ("mass_density", "specific_heat_capacity", "volumetric_heat_capacity")
#: W-OPEN-REFERENCE: open edges that span more than this share of the fluid part's extent along g, and fluid entering
#: further from reference_temperature than this share of the part's solved temperature range (the missing pressure
#: over the buoyancy rho beta (T_max - T_min) |g| dh) and than this share of reference_temperature (rounding)
OPEN_HEIGHT_FLOOR = 1e-9
OPEN_REFERENCE_SHARE = 1e-2
OPEN_REFERENCE_ROUNDING = 1e-9

LIMITS = ("constant properties at the reference temperature, laminar, steady, Boussinesq buoyancy, planar 2d "
          "(thermal.buoyant2d solves the flow and the heat together)")
REFUSED = {
    "element_order": "the engine's temperature is P2 (quadratic) only",
    "model": "the flow is always Boussinesq Navier–Stokes; there is no flow model to choose",
    "radiation": "surface radiation is not in this kind",
    "enclosure_radiation": "radiation exchange is not in this kind",
    "natural_convection": "natural convection is solved here, not modelled by a coefficient",
    "turbulence": "the flow is laminar: no turbulence model is solved here",
    "initial_temperature": "the kind is steady: there is no initial temperature",
    "thermal_conductivity": "a region document takes thermal_conductivity from materials.<m>",
    "volumetric_heat_capacity": "a region document takes volumetric_heat_capacity from materials.<m>",
}


# ----------------------------------------------------------------------------- slots

def buoyant_slots(type_name=TYPE, refused=None, limits=LIMITS, transient=False):
    """The physics slots of the buoyant flow entry (``simcase.slots``), data only. ``transient`` (for
    thermal.transient_buoyant2d): prescribed temperatures and the source may be tagged arrays (one value per study
    time), and the continuation limits are not slots (``refused`` names them)."""
    p = "physics.*{" + type_name + "}"
    refused = REFUSED if refused is None else refused
    timed = ("TA",) if transient else ()

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           q("reference_temperature", "reference_temperature", required=True),
           q("gravitational_acceleration", "gravitational_acceleration", ("SL", "TA"), required=True),
           obj("flow", required=True),
           obj("flow.prescribed_velocity", required=True),
           *velocity_profile.slots(f"{p}.flow.prescribed_velocity.*"),
           obj("flow.traction"), q("flow.traction.*", "traction", ("SL", "TA")),
           q("flow.body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force besides the buoyancy (no value is assumed)"),
           q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT") + timed, default=None,
             default_reason="absent: no heat source (no value is assumed)"),
           q("heat_source_density.*", "heat_source_density"),
           obj("prescribed_temperature"),
           q("prescribed_temperature.*", "prescribed_temperature", ("QS", "AV") + timed),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           {"pattern": f"{p}.stabilization", "kind": "enum", "values": ["supg", "none"], "default": "supg",
            "default_reason": "the engine's default: streamline upwind Petrov–Galerkin, zero where u = 0"}]
    if not transient:
        out += [{**q("load_step_count", "load_step_count", ("BC",)), "default": LOAD_STEPS,
                 "default_reason": "the engine's default: at most 8 gravity steps, g/128 to g"},
                {**q("iteration_limit", "iteration_limit", ("BC",)), "default": ITERATIONS,
                 "default_reason": "the engine's default: at most 30 Newton iterations per gravity step"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": f"{key}: {why}; {limits}"}
            for key, why in refused.items()]
    out += [{"pattern": f"{p}.flow.model", "kind": "refused", "code": "E-CONTRACT",
             "message": f"flow.model: {refused['model']}; {limits}"}]
    # a transient solid stores heat: a library solid gives its density and specific heat as well
    library = ["thermal_conductivity"] + (["mass_density", "specific_heat_capacity"] if transient else [])
    out.append({"pattern": "materials.*", "kind": "override", "library": "any",
                "library_properties": library,
                "reads": {type_name: ["thermal_conductivity", "volumetric_heat_capacity", "dynamic_viscosity",
                                      "mass_density", "specific_heat_capacity", BETA_KEY]}})
    shared = common.common_slots(type_name, True)
    if transient:                                        # a transient study has no structural default
        shared = [e for e in shared if e["pattern"] != "study"]
    return tuple(out + shared)


def _refuse_03(tree, type_name=TYPE):
    """A thermal.buoyant2d (or ``type_name``) document has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{type_name} takes a version 1 geometry block with exactly one component, of dimension 2d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension",
                f"{type_name} takes a 2d component: the engine is planar (an axisymmetric component is refused)")
    return None


# ----------------------------------------------------------------------------- materials

def _table_value(record, t_ref, where):
    """A ``temperature_table`` record at T_ref (linear between its points, never extrapolated)."""
    temps = np.asarray(record["temperature"], dtype=float)
    values = np.asarray(record["values"], dtype=float)
    if not temps[0] <= t_ref <= temps[-1]:
        told = told_apart(temps[0], temps[-1], t_ref)
        common.refuse(f"{where}: {record.get('record', 'the table')} gives this property from {told[0]} K to "
                      f"{told[1]} K, and reference_temperature {told[2]} K is outside it (a table is never "
                      "extrapolated)", where, "E-OUTSIDE-VALID")
    return float(np.interp(t_ref, temps, values))


def material_values(doc, materials_used, fluids, t_ref, type_name=TYPE, solids_heat=None):
    """``{material: {key: {"value", "source", "temperature"}}}``: every property the kind takes, in SI, with where it
    came from and the temperature it holds at (T_ref for a table; physmat's own for a constant library value).
    ``solids_heat`` (thermal.transient_buoyant2d): ``{solid: True}`` for a solid whose heat capacity is read as a
    fluid's is, ``{solid: False}`` for one named in ``quasi_static_solids`` (heat capacity 0); None (this kind): a
    solid's heat capacity is not read."""
    solids_heat = solids_heat or {}
    from .materials import LIBRARY_PREFIX, library_value_note
    table = doc.si.get("materials") or {}
    out = {}
    for m in materials_used:
        rec = table.get(m) or {}
        keys = ["thermal_conductivity"]
        if m in fluids:
            keys += ["mass_density", "dynamic_viscosity", BETA_KEY]
        if m in fluids or solids_heat.get(m):
            keys += ["volumetric_heat_capacity"] if "volumetric_heat_capacity" in rec else ["mass_density",
                                                                                           "specific_heat_capacity"]
            keys = list(dict.fromkeys(keys))
        entry = {}
        for key in keys:
            value = rec[key]
            where = f"materials.{m}.{key}"
            if isinstance(value, dict) and value.get("model") == "temperature_table":
                entry[key] = {"value": _table_value(value, t_ref, where), "temperature": t_ref,
                              "source": f"{value.get('record', 'temperature table')} at reference_temperature"}
            elif isinstance(value, (int, float)):
                if m.startswith(LIBRARY_PREFIX):
                    import physmat
                    from .materials import _LIBRARY_PROPERTY
                    prop = physmat.material(m[len(LIBRARY_PREFIX):]).properties[_LIBRARY_PROPERTY[key][0]]
                    at = getattr(prop, "reference_temperature", None)
                    entry[key] = {"value": float(value), "temperature": None if at is None else float(at),
                                  "source": library_value_note(m[len(LIBRARY_PREFIX):], key)}
                else:
                    entry[key] = {"value": float(value), "temperature": None, "source": "document value"}
            else:
                common.refuse(f"{where}: {type_name} takes one constant value or a physmat temperature table here "
                              f"({LIMITS if type_name == TYPE else 'constant properties at the reference temperature'})",
                              where, "E-CONTRACT")
        if (m in fluids or solids_heat.get(m)) and "volumetric_heat_capacity" not in entry:
            rho, cp = entry["mass_density"]["value"], entry["specific_heat_capacity"]["value"]
            entry["volumetric_heat_capacity"] = {"value": rho * cp, "temperature": t_ref,
                                                 "source": "mass_density × specific_heat_capacity"}
        if m in solids_heat and not solids_heat[m]:
            entry["volumetric_heat_capacity"] = {"value": 0.0, "temperature": None,
                                                 "source": "quasi_static_solids: stores no heat"}
        out[m] = entry
    return out


# ----------------------------------------------------------------------------- validation

def fluid_materials(doc) -> set:
    return heat2d.fluid_materials(doc)


def _material_values_of(type_name, doc, used, fluids, t_ref):
    """``material_values`` for this kind (its own call, unchanged) or for thermal.transient_buoyant2d, whose solids
    store heat unless named in ``quasi_static_solids``."""
    if type_name == TYPE:
        return material_values(doc, used, fluids, t_ref)
    return material_values(doc, used, fluids, t_ref, type_name, solids_heat(doc, used, fluids))


#: the transient kind's key naming the solids that store no heat (their heat capacity is 0)
QUASI_STATIC_KEY = "quasi_static_solids"


def solids_heat(doc, used, fluids) -> dict:
    """``{solid material: whether it stores heat}`` for thermal.transient_buoyant2d: every solid stores heat unless
    ``quasi_static_solids`` names it."""
    _name, p, _path = common.entry(doc)
    quasi = set(p.get(QUASI_STATIC_KEY) or ())
    return {m: m not in quasi for m in used if m not in fluids}


def _refuse_solid_heat_capacity(doc, used, fluids, type_name):
    """A solid of the transient kind gives volumetric_heat_capacity, or specific_heat_capacity with its mass_density
    (the rule of a fluid), unless ``quasi_static_solids`` names it; a name there is a solid of the document that gives
    no heat capacity of its own."""
    from .materials import LIBRARY_PREFIX
    _name, p, path = common.entry(doc)
    solids = [m for m in used if m not in fluids]
    quasi = p.get(QUASI_STATIC_KEY) or []
    for i, m in enumerate(quasi):
        at = f"{path}.{QUASI_STATIC_KEY}[{i}]"
        if m in fluids:
            common.refuse(f"{at}: {m!r} is a fluid (it gives dynamic_viscosity); {QUASI_STATIC_KEY} names solids "
                          "whose heat capacity is 0", at, "E-CONTRACT")
        if m not in solids:
            common.refuse(f"{at}: no region of the geometry is made of {m!r}; the solid materials are {solids}", at,
                          "E-SELECTION-UNKNOWN")
        rec = doc.si["materials"].get(m) or {}
        given = [k for k in ("volumetric_heat_capacity", "specific_heat_capacity") if k in rec]
        if given and not m.startswith(LIBRARY_PREFIX):
            common.refuse(f"{at}: {m!r} gives {given[0]}, and {QUASI_STATIC_KEY} would set its heat capacity to 0; "
                          f"drop one of them", at, "E-CONTRACT")
    for m in solids:
        if m in quasi:
            continue
        rec = doc.si["materials"].get(m) or {}
        why = (f"a solid of {type_name} stores heat: give volumetric_heat_capacity, or specific_heat_capacity with "
               f"its mass_density (rho c_p), or name {m!r} in physics.<n>.{QUASI_STATIC_KEY} for a solid that "
               "stores no heat (heat capacity 0)")
        if "volumetric_heat_capacity" in rec and "specific_heat_capacity" in rec:
            common.refuse(f"materials.{m}: give volumetric_heat_capacity or specific_heat_capacity, not both (they "
                          "would define rho c_p twice)", f"materials.{m}.specific_heat_capacity", "E-CONTRACT")
        if "volumetric_heat_capacity" in rec:
            continue
        if m.startswith(LIBRARY_PREFIX):
            from .materials import library_property_note
            for key in ("mass_density", "specific_heat_capacity"):
                if key not in rec:
                    at = f"materials.{m}.{key}"
                    common.refuse(f"{at}: {library_property_note(m[len(LIBRARY_PREFIX):], key)}; {why}. Describe "
                                  "the material as a local record in materials with your values", at,
                                  "E-PROPERTY-MISSING")
            continue
        if "specific_heat_capacity" not in rec:
            at = f"materials.{m}.volumetric_heat_capacity"
            common.refuse(f"{at}: the solid {m!r} gives no heat capacity; {why}", at, "E-PROPERTY-MISSING")
        if "mass_density" not in rec:
            at = f"materials.{m}.mass_density"
            common.refuse(f"{at}: the solid {m!r} gives specific_heat_capacity but no mass_density; {why}", at,
                          "E-PROPERTY-MISSING")


def _ideal_gas_hint(t_ref):
    return (f"for an ideal gas at reference_temperature {t_ref:g} K write {1.0 / t_ref:.6g} 1/K (1/T_ref); the value "
            "is never assumed")


def _check_boussinesq_materials(doc, p, used, fluids, type_name) -> None:
    """The materials of the Boussinesq kinds: a fluid's constants at reference_temperature, a solid's conductivity."""
    t_ref = float(p["reference_temperature"])
    for m in fluids:
        rec = doc.si["materials"][m]
        for key in ("mass_density", BETA_KEY):
            if key not in rec:
                hint = f"; {_ideal_gas_hint(t_ref)}" if key == BETA_KEY else ""
                common.refuse(f"materials.{m}.{key}: the fluid {m!r} (it gives dynamic_viscosity) needs {key} for "
                              f"{type_name}{hint}", f"materials.{m}.{key}", "E-PROPERTY-MISSING")
        if "volumetric_heat_capacity" not in rec and "specific_heat_capacity" not in rec:
            common.refuse(f"materials.{m}.volumetric_heat_capacity: the fluid {m!r} needs volumetric_heat_capacity, or "
                          f"specific_heat_capacity (with its mass_density), for {type_name}",
                          f"materials.{m}.volumetric_heat_capacity", "E-PROPERTY-MISSING")
        if "volumetric_heat_capacity" in rec and "specific_heat_capacity" in rec:
            common.refuse(f"materials.{m}: give volumetric_heat_capacity or specific_heat_capacity, not both (they "
                          "would define rho c_p twice)", f"materials.{m}.specific_heat_capacity", "E-CONTRACT")
        for key in ("linear_expansion_coefficient",) + (("volumetric_expansion_coefficient",)
                                                         if BETA_KEY != "volumetric_expansion_coefficient" else ()):
            if key in rec:
                common.refuse(f"materials.{m}.{key}: the buoyancy of a fluid takes {BETA_KEY} (beta = -(1/rho) "
                              f"drho/dT at constant pressure); {_ideal_gas_hint(t_ref)}", f"materials.{m}.{key}",
                              "E-CONTRACT")
        if isinstance(rec.get(BETA_KEY), dict):
            common.refuse(f"materials.{m}.{BETA_KEY}: one number (physmat gives no expansion coefficient of a fluid); "
                          f"{_ideal_gas_hint(t_ref)}", f"materials.{m}.{BETA_KEY}", "E-CONTRACT")
    for m in used:
        if m not in fluids:
            rec = doc.si["materials"].get(m) or {}
            if BETA_KEY in rec:     # a gas whose viscosity was left out would be solved as a solid
                at = f"materials.{m}.dynamic_viscosity"
                common.refuse(f"{at}: {m!r} gives {BETA_KEY} but no dynamic_viscosity; without it {m!r} is a solid "
                              f"here (conduction only, no flow). Give dynamic_viscosity to make it a fluid, or drop "
                              f"{BETA_KEY} from a solid", at, "E-PROPERTY-MISSING")
            heat2d._constant(doc, m, "thermal_conductivity", type_name)
    if type_name != TYPE:
        _refuse_solid_heat_capacity(doc, used, set(fluids), type_name)
    _material_values_of(type_name, doc, used, set(fluids), t_ref)   # refuses a table outside its range


def validate_entry(doc, type_name=TYPE, materials_check=_check_boussinesq_materials,
                   required=("thermal_conductivity",), inlets=True) -> None:
    """The checks of a buoyant flow entry on its region document, for this kind, thermal.transient_buoyant2d and
    thermal.low_mach_buoyant2d (``type_name``): everything but the study and the plots. ``materials_check`` holds what
    each asks of its materials, ``required`` the properties all of them give; without
    ``inlets`` the kind refuses a flow through a border itself."""
    from .thermal_regions import (boundary_names, default_boundaries_03, exterior_sides, handoff_03,
                                  mesh_controls_03, region_geometry_03, region_materials_table_03,
                                  region_mesh_settings_03, region_source_03, sides_03)
    if doc.si is None:
        common.refuse(f'{type_name} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        common.refuse(f"{type_name} takes a version 1 geometry block with one 2d component", "geometry")
    region_mesh_settings_03(doc, f"a {type_name} document")
    h = handoff_03(doc)
    names = region_geometry_03(doc, h)
    mesh_controls_03(doc, h)
    used = region_materials_table_03(doc, h, required, type_name)
    fluids = [m for m in used if m in fluid_materials(doc)]
    if not fluids:
        common.refuse(f"materials: {type_name} needs a fluid region (a material with dynamic_viscosity)", "materials",
                      "E-PROPERTY-MISSING")
    materials_check(doc, p, used, fluids, type_name)
    region_source_03(p, names, path)
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    if INTERFACE in allowed:
        common.refuse(f"geometry: a boundary named {INTERFACE!r} is the fluid–solid wall {type_name} adds; rename it",
                      "geometry", "E-CONTRACT")
    flow = p["flow"]
    fpath = f"{path}.flow"
    owner = {}
    for key in flow2d.BOUNDARY_KEYS:
        for bname, value in (flow.get(key) or {}).items():
            at = f"{fpath}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, None, what=key, interior=interior)
            if bname in owner:
                common.refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            (flow2d.check_velocity if key == "prescribed_velocity" else flow2d._vector)(value, at, key)
    if flow.get("body_force_density") is not None:
        flow2d._vector(flow["body_force_density"], f"{fpath}.body_force_density", "body_force_density")
    flow2d._vector(p["gravitational_acceleration"], f"{path}.gravitational_acceleration", "gravitational_acceleration")
    for key, low in (("load_step_count", 1), ("iteration_limit", 1)):
        value = p.get(key)
        if value is not None and (isinstance(value, bool) or int(value) != value or value < low):
            common.refuse(f"{path}.{key}: a whole number >= {low}", f"{path}.{key}", "E-DOMAIN")
    sides = exterior_sides(h)[1]
    # in time a domain with only flux or insulated sides is well posed (the stored heat fixes its level): the
    # transient kind takes it; the steady kind keeps the anchor it needs
    sides_03(p, name, sides, boundary_names(h), anchor=not type_name.startswith("thermal.transient_"))
    default_boundaries_03(doc, name, p, sides, h)
    if inlets:
        heat2d._refuse_inlet_without_temperature(p, path, h=h)


def validate(doc) -> None:
    validate_entry(doc, TYPE)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}} (it is steady)", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- preparing and solving

@dataclass
class Prepared:
    """What the solve of one document reads: the split region mesh and the engine's keyword arguments."""
    mesh: object
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    kwargs: dict
    material_values: dict
    corner_points_taken_from: dict
    split: int
    mesh_seconds: float
    #: ``flow2d.boundary_values``'s flow of each name whose prescribed velocity has a net flow
    requested_flow: dict = field(default_factory=dict)
    #: the engine's ``prescribed_temperature`` (``conjugate_common.entering_temperatures``)
    held_temperatures: dict = field(default_factory=dict)

    @property
    def heat_kwargs(self):
        """The heat data in the form ``thermal.conjugate2d``'s post-processing reads."""
        k = self.kwargs
        return {"thermal_conductivity": k["thermal_conductivity"], "volumetric_heat_capacity":
                k["volumetric_heat_capacity"], "prescribed_temperature": k["prescribed_temperature"],
                "heat_source_density": k["heat_source_density"], "inward_heat_flux": k["inward_heat_flux"],
                "convection": k["convection"], "element_order": 2, "stabilization": k["stabilization"]}


@dataclass
class FlowRegions:
    """The split region mesh of a document with its fluid part, and the flow data on the fluid's borders."""
    mesh: object
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    split: int
    mesh_seconds: float
    prescribed_velocity: dict
    corner_points_taken_from: dict
    requested_flow: dict
    traction: dict
    body_force_density: tuple | None
    heat: dict


def flow_regions(doc, meshed=None, timed=False, refuse_unnamed=None) -> FlowRegions:
    """The mesh and the boundary data the buoyant kinds share. ``refuse_unnamed(fluid_mesh, flow, path)`` refuses a border
    of the fluid without a flow condition."""
    from galerkin.conjugate_heat import region_submesh
    _name, p, path = common.entry(doc)
    if meshed is None:
        region_mesh, region_materials, mesh_seconds = common.mesh(doc)
    else:
        (region_mesh, region_materials), mesh_seconds = meshed, 0.0
    fluids = fluid_materials(doc)
    fluid_regions = [r for r in region_mesh.region_names if region_materials[r] in fluids]
    flow = p["flow"]
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            if tag not in region_mesh.boundary_edges:
                at = f"{path}.flow.{key}.{tag}"
                common.refuse(f"{at}: no exterior mesh edge lies on {tag!r}", at, "E-SELECTION-UNKNOWN")
    mesh, split = heat2d.split_fluid_corners(region_mesh, fluid_regions, list(flow["prescribed_velocity"]))
    fluid_mesh = region_submesh(mesh, fluid_regions, INTERFACE)
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            if tag not in fluid_mesh.boundary_edges:
                at = f"{path}.flow.{key}.{tag}"
                common.refuse(f"{at}: {tag!r} has no edge on the fluid's border (it borders solids only); flow data "
                              "go on boundaries of the fluid", at, "E-SELECTION-UNKNOWN")
    (refuse_unnamed or _refuse_unnamed_fluid_borders)(fluid_mesh, flow, path)
    _refuse_shared_edges(fluid_mesh, path, [("flow." + key, flow.get(key)) for key in flow2d.BOUNDARY_KEYS])
    # the interface first, so it keeps the points it shares; the engine adds the interface wall itself
    prescribed = {INTERFACE: (0.0, 0.0)} if INTERFACE in fluid_mesh.boundary_edges else {}
    prescribed.update(flow["prescribed_velocity"])
    prescribed = flow2d.velocities_on(fluid_mesh, prescribed, f"{path}.flow.prescribed_velocity")
    prescribed, taken, requested = flow2d.boundary_values(fluid_mesh, prescribed)
    prescribed.pop(INTERFACE, None)
    traction = {tag: tuple(float(c) for c in v) for tag, v in (flow.get("traction") or {}).items()}
    body = flow.get("body_force_density")
    heat = _heat_arguments(doc, mesh, timed)
    _refuse_shared_edges(mesh, path, [("prescribed_temperature", p.get("prescribed_temperature")),
                                      ("inward_heat_flux", p.get("inward_heat_flux")),
                                      ("convection", p.get("convection"))], allowed={("inward_heat_flux", "convection")})
    return FlowRegions(mesh, region_materials, fluid_regions, fluid_mesh, split, mesh_seconds, prescribed, taken, requested,
                       traction, None if body is None else tuple(float(c) for c in body), heat)


def prepare(doc, meshed=None, timed=False) -> Prepared:
    """The split mesh and the engine's arguments; ``meshed`` = ``buoyant2d_mesh(doc)`` reuses a region mesh.
    ``timed`` (thermal.transient_buoyant2d): a prescribed temperature or source given per study time stays a tuple
    of its values."""
    from .conjugate_common import entering_temperatures
    _name, p, _path = common.entry(doc)
    f = flow_regions(doc, meshed, timed)
    mesh, region_materials, fluid_regions, heat = f.mesh, f.region_materials, f.fluid_regions, f.heat
    t_ref = float(p["reference_temperature"])
    used = list(dict.fromkeys(region_materials[r] for r in mesh.region_names))
    values = _material_values_of(p["type"], doc, used, fluid_materials(doc), t_ref)

    def per_region(key, regions):
        return {r: values[region_materials[r]][key]["value"] for r in regions}
    kwargs = {"fluid_regions": tuple(fluid_regions),
              "mass_density": per_region("mass_density", fluid_regions),
              "dynamic_viscosity": per_region("dynamic_viscosity", fluid_regions),
              BETA_KEY: per_region(BETA_KEY, fluid_regions),
              "thermal_conductivity": per_region("thermal_conductivity", mesh.region_names),
              # a steady solve does not read a solid's heat capacity (0 here); the transient kind's solids give one
              "volumetric_heat_capacity": {r: (values[region_materials[r]]["volumetric_heat_capacity"]["value"]
                                               if "volumetric_heat_capacity" in values[region_materials[r]] else 0.0)
                                           for r in mesh.region_names},
              "reference_temperature": t_ref,
              "gravitational_acceleration": tuple(float(c) for c in p["gravitational_acceleration"]),
              "prescribed_velocity": f.prescribed_velocity, "traction": f.traction or None,
              "body_force_density": f.body_force_density,
              **heat, "stabilization": p.get("stabilization", "supg"),
              "continuation_steps": int(p.get("load_step_count", LOAD_STEPS)),
              "newton_iterations": int(p.get("iteration_limit", ITERATIONS))}
    held = entering_temperatures(mesh, heat["prescribed_temperature"], {*f.requested_flow, *f.traction}, 2,
                                 fluid_regions, 2)
    return Prepared(mesh, region_materials, fluid_regions, f.fluid_mesh, kwargs, values, f.corner_points_taken_from, f.split,
                    f.mesh_seconds, f.requested_flow, held)


def _refuse_unnamed_fluid_borders(fluid_mesh, flow, path):
    """Every border of the fluid that is not the fluid–solid interface needs a flow condition: a wall (a
    prescribed_velocity, [0, 0] m/s) or an open boundary named by a traction ([0, 0] Pa is open). A border left out
    would be open with no word (a forgotten wall doubles the speed of a cavity), so it is refused by name."""
    exterior = set(heat2d._exterior_edges(fluid_mesh.triangles))
    interface = {tuple(sorted(map(int, e))) for e in
                 np.asarray(fluid_mesh.boundary_edges.get(INTERFACE, np.zeros((0, 2))), dtype=int).reshape(-1, 2)}
    named = set()
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            named |= {tuple(sorted(map(int, e))) for e in np.asarray(fluid_mesh.boundary_edges[tag]).reshape(-1, 2)}
    loose = exterior - interface - named
    if not loose:
        return
    tags = sorted(tag for tag, edges in fluid_mesh.boundary_edges.items() if tag != INTERFACE and
                  {tuple(sorted(map(int, e))) for e in np.asarray(edges).reshape(-1, 2)} & loose)
    at = f"{path}.flow.prescribed_velocity"
    common.refuse(f"{at}: the fluid border {', '.join(map(repr, tags)) or '(unnamed edges)'} has no flow condition. "
                  "Give a wall a prescribed_velocity of [0, 0] m/s, or name an open boundary in flow.traction "
                  "([0, 0] Pa is open); a border is never open by default here", at, "E-KEY-MISSING")


def _refuse_shared_edges(mesh, path, groups, allowed=()):
    """Two names on the same mesh edges are refused: the engine would keep one of two velocities, drop a traction
    under a wall, solve a flux on a fixed-temperature edge or add two equal fluxes, each with no word. ``groups``
    is ``[(key, {tag: value})]``; a pair of keys in ``allowed`` may share edges (a flux and a convection add)."""
    named = [(key, tag, {tuple(sorted(map(int, e))) for e in np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2)})
             for key, table in groups for tag in (table or {})]
    for i, (key_a, a, edges_a) in enumerate(named):
        for key_b, b, edges_b in named[i + 1:]:
            if (key_a, key_b) in allowed or (key_b, key_a) in allowed or not edges_a & edges_b:
                continue
            at = f"{path}.{key_b}.{b}"
            common.refuse(f"{at}: {b!r} shares {len(edges_a & edges_b)} mesh edges with {key_a}.{a}; a boundary "
                          "takes one condition of a kind here (one velocity or traction, one temperature or flux). "
                          "Split the boundary into selections that do not overlap", at, "E-CONTRACT")


def _heat_arguments(doc, mesh, timed=False):
    """The heat boundary data and source of the document on the (split) region mesh; with ``timed`` a value per
    study time (a list) is kept as a tuple of floats."""

    def value(v):
        return tuple(float(x) for x in v) if timed and isinstance(v, list) else float(v)
    _name, p, path = common.entry(doc)
    for key in ("prescribed_temperature", "inward_heat_flux", "convection"):
        for tag in p.get(key) or {}:
            if tag not in mesh.boundary_edges:
                at = f"{path}.{key}.{tag}"
                common.refuse(f"{at}: no exterior mesh edge lies on {tag!r} (a side that borders a void only, or a "
                              "selection without mesh edges)", at, "E-SELECTION-UNKNOWN")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        missing = set(source) - set(mesh.region_names)
        if missing:
            raise DocumentError(f"{path}.heat_source_density: regions {sorted(missing)} are not in the meshed geometry",
                                path=f"{path}.heat_source_density", code="E-SELECTION-UNKNOWN")
        source = {r: float(source.get(r, 0.0)) for r in mesh.region_names}
    elif source is not None:
        source = value(source)
    return {"prescribed_temperature": {t: value(v) for t, v in (p.get("prescribed_temperature") or {}).items()},
            "heat_source_density": source,
            "inward_heat_flux": {t: float(v) for t, v in (p.get("inward_heat_flux") or {}).items()} or None,
            "convection": {t: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                           for t, c in (p.get("convection") or {}).items()} or None}


def buoyant2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``thermal.buoyant2d`` document: the region mesh ``run`` meshes, before its
    corner split, and the region materials."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    region_mesh, region_materials, _seconds = common.mesh(doc)
    return region_mesh, region_materials


def solve_buoyant2d(doc, meshed, verbose=False):
    """Solve a ``thermal.buoyant2d`` document on ``meshed`` = ``buoyant2d_mesh(doc)``, as ``run`` does."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return _finish(doc, prepare(doc, meshed), verbose)


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


class ContinuationStoppedError(DocumentError):
    """``E-CONTINUATION-STOPPED``: Newton with gravity continuation did not converge; no result. ``fraction`` is the
    largest fraction of g reached, ``residual`` the last normalized residual, ``path`` the steps tried."""
    fraction = None
    residual = None
    steps = ()


class _IterateView:
    """A last iterate (velocity, its edges and pressure on the fluid sub-mesh) under the names
    ``conjugate_heat2d.flow_boundary_values`` reads."""

    def __init__(self, fluid_mesh, last):
        self.mesh, self.velocity, self.edges, self.pressure = (fluid_mesh, last["velocity"], last["velocity_edges"],
                                                               last["pressure"])


def inflow_without_temperature(prep, last):
    """``{tag: share}``: the flow boundaries without a prescribed temperature through which fluid enters in ``last``
    (an engine's iterate on the fluid sub-mesh, with velocity, velocity_edges and pressure), by the rule of
    W-BACKFLOW-TEMPERATURE: an inflow above BACKFLOW_FLOOR of the largest boundary throughput."""
    if last is None:
        return {}
    view = _IterateView(prep.fluid_mesh, last)
    flows = heat2d.flow_boundary_values(view, {r: 1.0 for r in prep.fluid_mesh.region_names})
    floor = heat2d.ConjugateRunResult.floor(flows)
    names = (set(prep.kwargs["traction"] or {}) | set(prep.kwargs["prescribed_velocity"])) - {INTERFACE}
    named = heat2d.named_edge_flows(view, names, set(prep.kwargs["prescribed_temperature"]))
    return {tag: v["inflow"] / (v["inflow"] + v["outflow"]) for tag, v in named.items() if v["inflow"] > floor}


def inflow_advice(entering):
    """The likely cause of a failed solve when fluid enters through borders without a temperature, or ''."""
    if not entering:
        return ""
    sides = ", ".join(f"{tag!r} ({share:.3g} of its flow)" for tag, share in entering.items())
    names = ", ".join(map(repr, entering))
    return (f"fluid enters through {sides} at the last iterate, and {names} has no prescribed_temperature: the "
            "temperature of the entering fluid is then only what the outflow condition gives, which is the likely "
            f"cause. Give {names} a prescribed_temperature (the temperature of the fluid that enters), or reverse the "
            "flow so that the fluid leaves there")


def _number(value):
    """A value as a document writes it: 12 significant digits, no negative zero."""
    return f"{float(value) + 0.0:.12g}"


def open_reference_message(found, path, when=""):
    """The words of W-OPEN-REFERENCE for one entry of ``BuoyantRunResult.open_reference``, with the document fixes
    written out; ``when`` names the instants of a transient run."""
    openings, entering = found["openings"], found["entering"]
    names = " and ".join(repr(t) for t in sorted(openings, key=lambda t: openings[t]["height"]))
    t_in, t_ref = found["temperature"], found["reference_temperature"]
    temps, source = found["entering_temperatures"], found["source"]
    listed = ", ".join(f"{t!r} at {_number(temps[t])} K" for t in entering)
    if found["several_outside_temperatures"]:
        outside = found["outside_temperatures"]
        through = ("the open boundaries state different outside temperatures ("
                   + ", ".join(f"{t!r} {_number(v)} K" for t, v in outside.items()) + ")")
    elif source == "opening":
        stated = " and ".join(map(repr, entering))
        through = (f"the fluid enters through {', '.join(map(repr, found['inflow']))}, and the outside fluid is at "
                   f"{_number(t_in)} K by the prescribed temperature of {stated}")
    elif len(entering) == 1:
        through = f"the fluid entering through {entering[0]!r} is at {_number(t_in)} K"
    else:
        through = f"the fluid entering through {listed} (inflow-weighted mean {_number(t_in)} K)"
    named = (f"the open boundaries {names} span" if len(openings) > 1 else f"the open boundary {names} spans")
    text = (f"fluid part {found['part']} (region {found['region']!r}){when}: {named} "
            f"{found['height_difference']:.6g} m along g, and {through}, not reference_temperature "
            f"{_number(t_ref)} K. A traction holds the outside fluid at reference_temperature, so the hydrostatic "
            f"pressure of the outside fluid across the openings, a column of {found['pressure_difference']:.6g} Pa "
            f"({found['share']:.3g} times the buoyancy rho beta (T_max - T_min) |g| dh of the solved temperature "
            "range), is missing and the flow is wrong; it is not added here")
    document = found["document_pressure_difference"]
    if abs(document) > 1e-9 * abs(found["pressure_difference"]):
        text += (f". The document's tractions put {document:.6g} Pa between the lowest and the highest opening (a "
                 "fan's pressure, say): the column comes on top of it. A document whose tractions already hold the "
                 "column plus a fan's pressure is right as it is and can accept this warning; do not add it again: the "
                 "run cannot tell the two apart, and after the traction fix below it warns again with the same advice")
    if found["several_outside_temperatures"]:
        text += (". No single reference_temperature is right for outside fluid at several temperatures, and a mean "
                 "is right for none")
        if found["tractions"]:
            keys = _traction_keys(found, path)
            text += (f". Taking the outside fluid of each opening at its own temperature up to the height of the "
                     f"highest, write {keys} (-p n with n outward)")
        else:
            text += ". No document fix is offered: an opening is not flat across g"
        return text
    text += (f". Write {path}.reference_temperature: \"{_number(t_in)} K\" (the temperature of the fluid outside). "
             "This also moves the temperature at which a physmat table is read, so give mass_density, "
             "dynamic_viscosity and specific_heat_capacity as numbers at the film temperature")
    if source == "inlet":
        text += (f" (no opening states a temperature; {listed.replace(' at ', ' enters at ')} through a prescribed "
                 "velocity, taken as the outside fluid's)")
    if len(set(_number(v) for v in temps.values())) > 1:
        text += "; fluid enters at different temperatures, so no single reference_temperature is exact"
    if found["tractions"]:
        text += (f". Or keep reference_temperature and write {_traction_keys(found, path)} (the column added to the "
                 "traction given on the lower opening, as -p n with n outward)")
    elif not found["flat"]:
        text += (". No traction can add it instead: an opening that is not flat across g needs a pressure that varies "
                 "along it, which one traction value cannot give")
    else:
        text += ". No traction is advised: an open boundary's name lies in several fluid parts"
    if source == "solution":
        text += (". T_in is the temperature of the fluid that entered in this solution (no opening and no inlet "
                 "where it enters has a prescribed_temperature); after the change, run again")
    return text


def _traction_keys(found, path):
    return "; ".join(f"{path}.flow.traction.{tag}: [" + ", ".join('"' + _number(c) + ' Pa"' for c in value) + "]"
                     for tag, value in found["tractions"].items())


def open_reference_values(found) -> list:
    """The summary's ``open_boundary_reference``: per fluid part with open edges across a height along g and an
    inflow, the numbers of W-OPEN-REFERENCE, kept whether it warns or not."""
    vo = results_common.value_object
    return [{"part": f["part"], "open_boundaries": list(f["openings"]), "entering_through": list(f["inflow"]),
             "entering_temperature_from": {"source": f["source"], "boundaries": list(f["entering"])},
             "outside_temperatures": {t: vo(v, "temperature") for t, v in f["outside_temperatures"].items()},
             "several_outside_temperatures": f["several_outside_temperatures"],
             "entering_temperature": vo(f["temperature"], "temperature"),
             "height_difference": vo(f["height_difference"], "length"),
             "missing_pressure_difference": vo(f["pressure_difference"], "pressure"),
             "document_pressure_difference": vo(f["document_pressure_difference"], "pressure"),
             "share_of_buoyancy": f["share"], "warned": f["warned"],
             "traction_alternative": None if not f["tractions"] else
             {tag: [vo(c, "traction")["value"] for c in value] for tag, value in f["tractions"].items()}}
            for f in found]


def document_failure(text):
    """The engine's failure without its advice, which names what a document does not take, and in the document's names."""
    from galerkin.buoyant_flow import ADVICE
    return text.replace(ADVICE, "").replace("continuation_steps", "load_step_count")


def stated_reference_advice(prep, path):
    """Before any solve, the rule of W-OPEN-REFERENCE on what the document states: where the open boundaries span a
    height along g and those with a prescribed temperature state one other than reference_temperature, the words
    that name reference_temperature and the missing column, for a solve that stopped; '' otherwise. A temperature
    given per study time is taken at the start."""
    k = prep.kwargs
    traction, stated = k["traction"] or {}, k["prescribed_temperature"]
    g = np.asarray(k["gravitational_acceleration"], dtype=float)
    g_size = float(np.linalg.norm(g))
    fm = prep.fluid_mesh
    tags = [t for t in traction if t in fm.boundary_edges]
    if not tags or g_size == 0.0:
        return ""
    height = np.asarray(fm.nodes, dtype=float) @ (-g / g_size)
    ends = np.concatenate([height[np.unique(np.asarray(fm.boundary_edges[t], dtype=int))] for t in tags])
    dh = float(ends.max() - ends.min())
    if dh <= OPEN_HEIGHT_FLOOR * float(np.ptp(height)):
        return ""
    t_ref = float(k["reference_temperature"])
    outside = {t: float(stated[t][0] if isinstance(stated[t], tuple) else stated[t]) for t in tags
               if t in stated and not callable(stated[t])}
    if not outside or all(abs(v - t_ref) <= OPEN_REFERENCE_ROUNDING * abs(t_ref) for v in outside.values()):
        return ""
    region = prep.fluid_regions[0]
    rho_beta = float(k["mass_density"][region]) * float(k[BETA_KEY][region])
    names = ", ".join(f"{t!r} {_number(v)} K" for t, v in outside.items())
    if len(set(map(_number, outside.values()))) > 1:
        return (f"the open boundaries span {dh:.6g} m along g and state different outside temperatures ({names}), "
                f"not reference_temperature {_number(t_ref)} K: a traction holds the outside fluid at "
                "reference_temperature, so the outside fluid's hydrostatic pressure is missing and can drive the flow "
                "until the solve does not start (W-OPEN-REFERENCE); no single reference_temperature is right, see "
                "docs/packages/simcase/buoyant_flow.md, open boundaries")
    t_out = next(iter(outside.values()))
    column = rho_beta * (t_ref - t_out) * g_size * dh
    return (f"the open boundaries span {dh:.6g} m along g and state the outside temperature ({names}), not "
            f"reference_temperature {_number(t_ref)} K: a traction holds the outside fluid at reference_temperature, "
            f"so a column of rho beta (T_ref - T_out) |g| dh = {column:.6g} Pa is missing, which can drive the flow "
            f"until the solve does not start (W-OPEN-REFERENCE). Write {path}.reference_temperature: "
            f"\"{_number(t_out)} K\" first, with the properties as numbers at the film temperature")


def continuation_refusal(exc, path, prep=None):
    stated = stated_reference_advice(prep, path) if prep is not None else ""
    at = f"{path}.reference_temperature" if stated else f"{path}.load_step_count"
    advice = inflow_advice(inflow_without_temperature(prep, getattr(exc, "last", None))) if prep is not None else ""
    error = ContinuationStoppedError(
        f"{at}: the buoyant flow did not converge at full gravity (no result is returned). {document_failure(str(exc))}. "
        "In the document: " + (f"{stated}. Then, if it still stops: " if stated else "")
        + (advice if advice else "raise load_step_count or iteration_limit, or the flow may have no steady laminar "
           "solution here"),
        path=at, code="E-CONTINUATION-STOPPED")
    error.fraction, error.residual, error.steps = exc.fraction, exc.residual, exc.path
    raise error from exc


def _finish(doc, prep, verbose):
    _name, _p, path = common.entry(doc)
    from galerkin.buoyant_flow import BuoyantFlowConvergenceError, solve_buoyant_flow
    start = time.perf_counter()
    try:
        flow = solve_buoyant_flow(prep.mesh, **{**prep.kwargs, "prescribed_temperature": prep.held_temperatures})
    except BuoyantFlowConvergenceError as exc:
        continuation_refusal(exc, path, prep)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = BuoyantRunResult(doc, prep, _FlowView(flow), flow.heat,
                              {"mesh": prep.mesh_seconds, "solve": time.perf_counter() - start}, [], engine=flow)
    result.add_warnings()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

class _FlowView:
    """The engine's flow fields under the names ``thermal.conjugate2d``'s post-processing reads."""

    def __init__(self, engine):
        self.mesh, self.velocity, self.edges, self.pressure = (engine.fluid_mesh, engine.velocity,
                                                               engine.velocity_edges, engine.pressure)


#: how far beta T_ref may lie from an ideal gas's 1 for a warning to offer thermal.low_mach_buoyant2d
GAS_BETA_FACTOR = 1.5
#: the engine's warnings, by their first words, and the codes they become
WARNING_CODES = (("non-Boussinesq", "W-NON-BOUSSINESQ"), ("turbulence likely", "W-TURBULENCE-LIKELY"),
                 ("at rest above onset", "W-REST-ABOVE-ONSET"),
                 ("temperature outside its data", "W-TEMPERATURE-OUTSIDE-DATA"),
                 ("rounding limits the resolution", "W-ROUNDING-RESOLUTION"))


#: the engine's recipe for the rest state above onset, which takes an initial state a document cannot give
ENGINE_REST_RECIPE = "; to reach the convective state, solve once"
DOCUMENT_REST_RECIPE = (". A document has no initial state, so this result is the rest state (conduction only) and "
                        "no document key reaches the convective state (a small tilt of gravitational_acceleration "
                        "does not either: 1%% stays at rest on the heated-from-below cavity). Solve it in Python with "
                        "galerkin.buoyant_flow.solve_buoyant_flow: once with a body_force_density shaped as one roll, "
                        "of the size of rho beta dT |g|, then with initial= that result "
                        "(docs/packages/galerkin/buoyant_flow.md, Limits)")


def document_rest_recipe(text):
    """The engine's at-rest warning with its Python recipe replaced by what a document can and cannot do."""
    head, found, _recipe = text.partition(ENGINE_REST_RECIPE)
    if not found:
        raise RuntimeError(f"{TYPE}: the engine's at-rest warning no longer ends with its recipe: {text!r}")
    return head + DOCUMENT_REST_RECIPE.replace("%%", "%")


#: an engine warning whose first words have no code of their own: it is kept, with the engine's text
ENGINE_WARNING = "W-BUOYANT-ENGINE"


def warning_code(text):
    """The code of one engine warning; a warning whose first words have no code is W-BUOYANT-ENGINE (never dropped)."""
    for prefix, code in WARNING_CODES:
        if text.startswith(prefix):
            return code
    return ENGINE_WARNING


def ideal_gas_advice(text, prepared, transient=False):
    """The engine's non-Boussinesq warning with what a document can do instead of the engine call it names:
    thermal.low_mach_buoyant2d where that kind takes the case (every border of the fluid closed, and an expansion coefficient
    near an ideal gas's 1/T), else what it takes."""
    k = prepared.kwargs
    closed = not k["traction"] and not prepared.requested_flow
    t_ref = k["reference_temperature"]
    gas = all(1.0 / GAS_BETA_FACTOR <= beta * t_ref <= GAS_BETA_FACTOR for beta in k[BETA_KEY].values())
    if closed and gas:
        advice = ("thermal.low_mach_buoyant2d solves this enclosure with the density of an ideal gas (it takes "
                  "specific_gas_constant, prandtl_number and the pressure and temperature at which the gas was sealed)"
                  + ("; it is steady, this run is not" if transient else ""))
    else:
        advice = ("a document has no kind for this: thermal.low_mach_buoyant2d takes ideal gases in closed parts only"
                  + (", steady" if transient else ""))
    return re.sub(r"for a gas, galerkin\.low_mach_buoyant_flow\..*?, steady\)", lambda _m: advice, text)


def continuation_notes(engine, path) -> list:
    """``I-CONTINUATION`` when gravity was ramped."""
    from physmat.units import Diagnostic
    if len(engine.continuation) == 1 and engine.continuation[0][3]:
        return []
    steps = "; ".join(f"{f:g} g: {n} iterations, residual {r:.2e}{'' if ok else ' (not converged)'}"
                      for f, n, r, ok in engine.continuation)
    return [Diagnostic("I-CONTINUATION", f"{path}.load_step_count",
                       f"Newton did not converge at full gravity at once; gravity was ramped: {steps}")]


@dataclass
class BuoyantRunResult(heat2d.ConjugateRunResult):
    """A thermal.buoyant2d result in SI, per metre of depth: ``engine`` is galerkin's BuoyantFlowResult, ``heat`` its
    ConjugateHeatResult and ``flow`` its flow fields on the fluid sub-mesh."""
    engine: object = None

    physics_type = TYPE
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def add_warnings(self):
        from physmat.units import Diagnostic
        self.flag_convection_corner()
        name, p, path = common.entry(self.doc)
        engine = self.engine
        notes = continuation_notes(engine, path)
        for text in engine.warnings:
            code = warning_code(text)
            if code == "W-REST-ABOVE-ONSET":
                text = document_rest_recipe(text)
            elif code == "W-NON-BOUSSINESQ":
                text = ideal_gas_advice(text, self.prepared)
            where = {"W-NON-BOUSSINESQ": f"{path}.reference_temperature",
                     "W-REST-ABOVE-ONSET": f"{path}.flow",
                     "W-TEMPERATURE-OUTSIDE-DATA": "mesh.element_size",
                     "W-ROUNDING-RESOLUTION": f"{path}.prescribed_temperature",
                     ENGINE_WARNING: path}.get(code, f"{path}.gravitational_acceleration")
            notes.append(Diagnostic(code, where, text))
        flows = self.boundary_flows()
        notes += self.inlet_notes(flows, path)
        for tag, v in self.backflow(flows).items():
            notes.append(Diagnostic("W-BACKFLOW-TEMPERATURE", f"{path}.flow",
                                    f"fluid enters through {tag!r} ({v['share']:.3g} of its flow) and {tag!r} has no "
                                    "prescribed_temperature: the temperature of the entering fluid there is what the "
                                    "outflow condition (zero conductive flux) gives, not reference_temperature nor a "
                                    "value you chose"))
        notes += [Diagnostic("W-OPEN-REFERENCE", f"{path}.reference_temperature", open_reference_message(f, path))
                  for f in self.open_reference() if f["warned"]]
        notes += flow2d.flow_rate_notes(self.prescribed_flow(), f"{path}.flow")
        imbalance = float(engine.relative_energy_balance)
        if imbalance > ENERGY_BALANCE_LIMIT:
            notes.append(Diagnostic("W-ENERGY-BALANCE", "mesh.element_size",
                                    f"the relative energy balance is {imbalance:.3g}, above {ENERGY_BALANCE_LIMIT:g}: "
                                    "the heat entering and leaving disagree by that share, so the mesh is too coarse "
                                    "for this flow; solve again on a finer mesh (a smaller element_size) and compare "
                                    "the temperatures"))
        notes += material_notes(self.doc, self.prepared)
        self.warnings = notes
        forget(self.doc, "W-TEMPERATURE-OUTSIDE-DATA")                         # of an earlier run of this document
        self.doc.diagnostics.extend(notes)

    def open_reference(self) -> list:
        """The rule of W-OPEN-REFERENCE, judged on the solved flow: one entry per fluid part whose open boundaries
        (``flow.traction``) span a height dh along g and through which fluid enters.

        A traction holds the reduced pressure (the hydrostatic rho g . x at T_ref left out), so it says that the
        fluid outside is at T_ref. Outside fluid at T_in adds rho beta (T_ref - T_in) |g| (h_top - h) at height h of
        an open edge against its highest point: dp = rho beta (T_ref - T_in) |g| dh is missing across the openings,
        whether they are two openings at different heights or one in a vertical face. T_in is the inflow-weighted
        mean temperature of the fluid entering through the part's edges (open or with a prescribed velocity) that
        have a prescribed temperature; where fluid enters through none of those, the prescribed temperature of the
        part's open edges (the outside fluid's, as the document states it; ``source`` "opening"); where none has
        one, the fluid entering through all edges (``source`` "solution"). Where every opening is flat across g,
        the pressure the document's tractions already put between the openings counts against dp (so the traction
        fix is quiet). ``warned`` when both rho beta |T_ref - T_in| |g| dh and the dp left exceed
        OPEN_REFERENCE_SHARE of the buoyancy rho beta (T_max - T_min) |g| dh of the part's solved temperature range
        (T_in included), and the first exceeds OPEN_REFERENCE_ROUNDING of rho beta T_ref |g| dh: a traction
        difference with the fluid entering at T_ref drives the flow on purpose and is not judged.

        Each entry: ``part``, ``region``, ``openings`` (open tag: mean height, top, bottom, inflow, outward unit
        normal, straight), ``inflow`` (the tags fluid enters through), ``entering`` (the tags T_in is taken over),
        ``entering_temperatures``, ``source``, ``temperature`` (T_in), ``reference_temperature``,
        ``temperature_range``, ``height_difference`` (dh), ``pressure_difference`` (the missing column, Pa: at the
        opening where it is largest, against the highest), ``document_pressure_difference`` (what the document's
        tractions put there), ``share`` (dp over rho beta (T_max - T_min) |g| dh), ``prescribed``
        (the entering tags with a prescribed temperature), ``flat``, ``tractions`` (open tag: the traction that adds
        the missing pressure, Pa; None unless every open edge set is straight and perpendicular to g and each name
        lies in one part, as a constant traction needs) and ``warned``."""
        k = self.prepared.kwargs
        traction = k["traction"] or {}
        g = np.asarray(k["gravitational_acceleration"], dtype=float)
        g_size = float(np.linalg.norm(g))
        if not traction or g_size == 0.0:
            return []
        from galerkin.kernels import p2_space
        up = -g / g_size
        engine, fm = self.engine, self.engine.fluid_mesh
        nodes = np.asarray(fm.nodes, dtype=float)
        n = len(nodes)
        height = nodes @ up
        part_of = np.full(n, -1)
        for index, part in enumerate(engine.fluid_parts):
            part_of[np.asarray(part["nodes"])] = index
        velocity = np.asarray(self.flow.velocity, dtype=float)
        edge_index = {(min(a, b), max(a, b)): j for j, (a, b) in enumerate(np.asarray(self.flow.edges).tolist())}
        T = np.asarray(self.heat.temperature, dtype=float)
        parent = np.asarray(engine.fluid_nodes, dtype=int)
        edge_dof = p2_space(self.mesh).edge_dof
        exterior = heat2d._exterior_edges(fm.triangles)
        s, w = heat2d._EDGE_POINTS, heat2d._EDGE_WEIGHTS
        edges = {}                                       # part -> tag -> the tag's edges in the part
        for tag in dict.fromkeys([*k["prescribed_velocity"], *traction]):
            if tag == INTERFACE or tag not in fm.boundary_edges:
                continue
            rows = heat2d.tag_edge_rows(fm, tag, exterior)
            if not len(rows):
                continue
            for index in np.unique(part_of[rows[:, 0]]):
                r = rows[part_of[rows[:, 0]] == index]
                a, b, tri = r[:, 0], r[:, 1], r[:, 2]
                mids = velocity[n + np.array([edge_index[(min(x, y), max(x, y))]
                                              for x, y in zip(a.tolist(), b.tolist())])]
                u = heat2d._p2_edge_values(velocity[:n], mids, a, b, s)
                tangent = nodes[b] - nodes[a]
                normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)         # outward, |n| = length
                un = np.einsum("eqc,ec->eq", u, normal)
                q = np.maximum(0.0, -un)                                           # inflow per quadrature point
                pa, pb = parent[a], parent[b]
                tm = T[[edge_dof[(min(x, y), max(x, y))] for x, y in zip(pa.tolist(), pb.tolist())]]
                Te = np.einsum("qi,ei->eq", heat2d._edge_shape(2, s), np.stack([T[pa], T[pb], tm], axis=1))
                length = np.linalg.norm(tangent, axis=1)
                total = normal.sum(axis=0)
                unit = total / max(float(np.linalg.norm(total)), np.finfo(float).tiny)
                ends = height[np.concatenate([a, b])]
                edges.setdefault(int(index), {})[tag] = {
                    "open": tag in traction, "inflow": float(np.einsum("q,eq->", w, q)),
                    "outflow": float(np.einsum("q,eq->", w, np.maximum(0.0, un))),
                    "heat": float(np.einsum("q,eq,eq->", w, q, Te)),
                    "mean": float(np.einsum("q,e,eq->", w, length, Te) / length.sum()),
                    "length": float(length.sum()),
                    "height": float(np.sum(length * 0.5 * (height[a] + height[b])) / length.sum()),
                    "top": float(ends.max()), "bottom": float(ends.min()), "normal": unit,
                    "straight": bool(np.all(np.abs(normal @ unit - length) <= 1e-9 * length)),
                    "region": fm.region_names[int(np.bincount(np.asarray(fm.regions)[tri]).argmax())]}
        t_ref = float(k["reference_temperature"])
        prescribed = set(k["prescribed_temperature"])
        open_names = [tag for by_tag in edges.values() for tag, v in by_tag.items() if v["open"]]
        out = []
        for index, by_tag in sorted(edges.items()):
            openings = {tag: v for tag, v in by_tag.items() if v["open"]}
            if not openings:
                continue
            part_nodes = np.asarray(engine.fluid_parts[index]["nodes"])
            extent = float(np.ptp(height[part_nodes]))
            top = max(v["top"] for v in openings.values())
            dh = top - min(v["bottom"] for v in openings.values())
            if dh <= OPEN_HEIGHT_FLOOR * extent:
                continue
            floor = heat2d.BACKFLOW_FLOOR * max(v["inflow"] + v["outflow"] for v in by_tag.values())
            inflow = [tag for tag, v in by_tag.items() if v["inflow"] > floor]
            if not inflow:
                continue
            stated = [tag for tag in openings if tag in prescribed]
            stated_in = [tag for tag in stated if tag in inflow]
            inlets = [tag for tag in inflow if tag in prescribed and tag not in openings]

            def weighted(tags):
                return sum(by_tag[t]["heat"] for t in tags) / sum(by_tag[t]["inflow"] for t in tags)
            # the weight of the fluid outside the openings is missing, so the outside temperature decides
            if stated_in:                    # it enters through an opening at the temperature stated there
                source, entering = "opening_inflow", stated_in
                temps = {t: by_tag[t]["heat"] / by_tag[t]["inflow"] for t in entering}
                t_in = weighted(entering)
            elif stated:                     # it enters elsewhere; an opening states the outside fluid's temperature
                source, entering = "opening", stated
                temps = {t: by_tag[t]["mean"] for t in stated}
                t_in = sum(by_tag[t]["mean"] * by_tag[t]["length"] for t in stated) / sum(
                    by_tag[t]["length"] for t in stated)
            elif inlets:                     # no opening states one: the inlet's fluid stands for the outside
                source, entering = "inlet", inlets
                temps = {t: by_tag[t]["heat"] / by_tag[t]["inflow"] for t in entering}
                t_in = weighted(entering)
            else:                            # only the solution says what enters
                source, entering = "solution", inflow
                temps = {t: by_tag[t]["heat"] / by_tag[t]["inflow"] for t in entering}
                t_in = weighted(entering)
            part_T = T[parent[part_nodes]]
            span = float(np.ptp(np.concatenate([part_T, [t_in], [by_tag[t]["mean"] for t in stated]])))
            region = by_tag[entering[0]]["region"]
            rho_beta = float(k["mass_density"][region]) * float(k[BETA_KEY][region])
            # the openings state temperatures that differ: no single reference temperature is right
            outside = {t: by_tag[t]["mean"] for t in stated}
            several = bool(outside) and max(outside.values()) - min(outside.values()) > OPEN_REFERENCE_SHARE * span
            dp = reference = left = rho_beta * (t_ref - t_in) * g_size * dh
            document = 0.0
            flat = all(v["straight"] and v["top"] - v["bottom"] <= OPEN_HEIGHT_FLOOR * extent
                       for v in openings.values())
            tractions = None
            if several:
                # each opening's outside fluid at its own temperature up to the highest opening (stated as such)
                reference = max((rho_beta * (t_ref - outside.get(t, t_in)) * g_size * (top - v["bottom"])
                                 for t, v in openings.items()), key=abs)
                dp = reference
            if flat and all(open_names.count(tag) == 1 for tag in openings):
                # the pressure each opening needs above the highest one, less what the document's tractions give
                highest = max(openings, key=lambda t: openings[t]["height"])
                given = {tag: -float(np.dot(traction[tag], v["normal"])) for tag, v in openings.items()}
                column = {tag: outside.get(tag, t_in) if several else t_in for tag in openings}
                missing = {tag: rho_beta * (t_ref - column[tag]) * g_size * (openings[highest]["height"] - v["height"])
                           - (given[tag] - given[highest]) for tag, v in openings.items()}
                need = {tag: rho_beta * (t_ref - column[tag]) * g_size * (openings[highest]["height"] - v["height"])
                        for tag, v in openings.items()}
                lowest = max(need, key=lambda t: abs(need[t]))
                reference = dp = need[lowest]                # the column by itself, as the message states it
                left = missing[lowest]
                document = given[lowest] - given[highest]    # the document's own pressure between the openings
                # the traction fix adds the column to what the document gives (a fan's pressure is kept)
                tractions = {tag: tuple(float(c) - need[tag] * float(openings[tag]["normal"][i])
                                        for i, c in enumerate(traction[tag]))
                             for tag in openings if need[tag] != 0.0}
            buoyancy = rho_beta * span * g_size * dh
            share = abs(dp) / buoyancy if buoyancy > 0 else (np.inf if dp != 0.0 else 0.0)
            # a traction difference the document gives with the outside at T_ref is a driving pressure, not this
            warned = bool(min(abs(left), abs(reference)) > OPEN_REFERENCE_SHARE * buoyancy
                          and abs(reference) > OPEN_REFERENCE_ROUNDING * rho_beta * abs(t_ref) * g_size * dh)
            out.append({"part": index, "region": region, "openings": openings, "entering": entering,
                        "entering_temperatures": temps, "source": source, "inflow": inflow,
                        "temperature": t_in, "reference_temperature": t_ref, "temperature_range": span,
                        "height_difference": dh, "pressure_difference": dp, "share": float(share),
                        "document_pressure_difference": document,
                        "outside_temperatures": outside, "several_outside_temperatures": several,
                        "prescribed": [t for t in entering if t in prescribed], "tractions": tractions, "flat": flat,
                        "warned": warned})
        return out

    def gap_nusselt(self):
        """``(by part, note)``. For layers in series across g between a hot and a cold prescribed-temperature wall,
        per enclosed fluid part: the heat rate through the unit (the mean of the hot wall's intake and the cold
        wall's release) over the conduction rate k ΔT H / w across the part, with e the direction across g, w the
        part's width along e, H its height along g and ΔT between the mean temperatures of its two sides across e.
        Reported only where that layout holds; the note says why it is left out otherwise."""
        tags = self.prepared.kwargs["prescribed_temperature"]
        heat = {t: v for t, v in self.heat_by_tag().items() if t in tags}
        hot = [t for t, v in heat.items() if v > 0]
        cold = [t for t, v in heat.items() if v < 0]
        if not hot or not cold:
            return {}, "no heat crosses between a hot and a cold prescribed-temperature wall"
        g = np.asarray(self.prepared.kwargs["gravitational_acceleration"], dtype=float)
        if not np.linalg.norm(g) > 0:
            return {}, "no gravity"
        d = g / np.linalg.norm(g)
        e = np.array([-d[1], d[0]])                                # across g
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        across, along = nodes @ e, nodes @ d
        lo, hi = float(across.min()), float(across.max())
        scale = 1e-9 * max(float(np.ptp(across)), float(np.ptp(along)))

        def side(group):
            sides = set()
            for t in group:
                x = across[np.unique(np.asarray(self.mesh.boundary_edges[t], dtype=int))]
                sides |= {"low" if np.all(np.abs(x - lo) <= scale) else "high" if np.all(np.abs(x - hi) <= scale)
                          else "other"}
            return sides
        if not (side(hot) in ({"low"}, {"high"}) and side(cold) in ({"low"}, {"high"})
                and side(hot) != side(cold)):
            return {}, ("the hot and cold walls are not the two sides of the domain across g (layers in series "
                        "across g are the only layout this number describes)")
        kw = self.prepared.kwargs
        source = kw.get("heat_source_density")
        elsewhere = [name for name, given in (("a heat_source_density", source if not isinstance(source, dict)
                                                else any(v for v in source.values())),
                                               ("an inward_heat_flux", kw.get("inward_heat_flux")),
                                               ("a convection", kw.get("convection"))) if given]
        if elsewhere:
            return {}, (f"{' and '.join(elsewhere)} adds or takes heat besides the hot and cold walls, so their "
                        "heat rates do not measure the heat through the layers")
        exterior = {tuple(sorted(map(int, edge))) for edge in heat2d._exterior_edges(self.mesh.triangles)}

        def edges_of(group):
            return {tuple(sorted(map(int, edge))) for t in group
                    for edge in np.asarray(self.mesh.boundary_edges[t], dtype=int).reshape(-1, 2)}
        for group, word in ((hot, "hot"), (cold, "cold")):
            line = lo if side(group) == {"low"} else hi
            whole = {edge for edge in exterior if np.all(np.abs(across[list(edge)] - line) <= scale)}
            if not whole <= edges_of(group):
                return {}, (f"the {word} temperature covers only part of its side across g (it must hold the "
                            "whole side for this number)")
        intake, release = sum(heat[t] for t in hot), -sum(heat[t] for t in cold)
        if abs(intake - release) > NUSSELT_BALANCE * 0.5 * (intake + release):
            return {}, (f"the hot wall takes in {intake:.6g} W/m and the cold wall gives off {release:.6g} W/m, "
                        f"which differ by more than {NUSSELT_BALANCE:.0%}: heat enters or leaves elsewhere")
        through = 0.5 * (intake + release)
        e_ = self.engine
        fm = e_.fluid_mesh
        fnodes = np.asarray(fm.nodes, dtype=float)
        T = np.asarray(e_.temperature, dtype=float)[np.asarray(e_.fluid_nodes)]
        k = self.prepared.kwargs["thermal_conductivity"]
        height = float(np.ptp(along))
        out, skipped = {}, []
        for index, part in enumerate(e_.fluid_parts):
            label = f"part {index}"
            if not part["enclosed"]:
                skipped.append(f"{label} is open")
                continue
            idx = np.asarray(part["nodes"])
            x, y = fnodes[idx] @ e, fnodes[idx] @ d
            tri = fm.triangles[np.isin(fm.triangles, idx).all(axis=1)]
            pts = fnodes[tri]
            area = 0.5 * np.abs((pts[:, 1, 0] - pts[:, 0, 0]) * (pts[:, 2, 1] - pts[:, 0, 1])
                                - (pts[:, 2, 0] - pts[:, 0, 0]) * (pts[:, 1, 1] - pts[:, 0, 1])).sum()
            width, tall = float(np.ptp(x)), float(np.ptp(y))
            if abs(tall - height) > scale or abs(area - width * tall) > 1e-9 * width * tall:
                skipped.append(f"{label} is not a full-height layer across g")
                continue
            left, right = np.abs(x - x.min()) <= scale, np.abs(x - x.max()) <= scale
            difference = float(T[idx][left].mean() - T[idx][right].mean())
            if difference == 0.0:
                skipped.append(f"{label} has no temperature difference across it")
                continue
            conductivity = float(np.mean([k[r] for r in part["regions"]]))
            out[label] = {"regions": list(part["regions"]),
                          "nusselt_number": through / (conductivity * abs(difference) * height / width),
                          "temperature_difference": results_common.value_object(abs(difference),
                                                                               "temperature_difference")}
        return out, "; ".join(skipped) or None

    def result_lines(self) -> list:
        e = self.engine
        temps = self.region_temperatures()
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles "
                 f"({self.prepared.split} corner triangle(s) split); flow on {', '.join(self.prepared.fluid_regions)} "
                 f"({len(e.fluid_parts)} part(s)); temperature P2, {self.heat.stabilization}",
                 "temperature: " + "; ".join(f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K (mean {v['mean']:.6g})"
                                             for r, v in temps.items()),
                 "Rayleigh estimate: " + ", ".join(f"{r} {v:.4g}" for r, v in e.rayleigh_number.items()),
                 "heat in per boundary: " + ", ".join(f"{t} {v:.6g} W/m" for t, v in self.heat_by_tag().items()),
                 f"relative energy balance {e.relative_energy_balance:.3g}; gravity steps {len(e.continuation)}; "
                 f"largest |u| {float(np.max(np.linalg.norm(np.asarray(e.velocity), axis=1))):.4g} m/s"]
        return lines

    def arrays(self) -> dict:
        out = super().arrays()
        part = np.full(len(self.engine.fluid_mesh.nodes), -1, dtype=np.int64)
        for k, entry in enumerate(self.engine.fluid_parts):
            part[np.asarray(entry["nodes"])] = k
        out["flow_node_part"] = part
        return out

    def field_specs(self) -> dict:
        specs = super().field_specs()
        specs["flow_node_part"] = {"quantity": None, "location": "flow_nodes",
                                   "shape": [len(self.engine.fluid_mesh.nodes)]}
        return specs

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        prep = self.prepared
        e = self.engine
        regions = np.asarray(self.mesh.regions)
        pe = np.asarray(self.heat.peclet_number)
        speed = np.linalg.norm(np.asarray(e.velocity), axis=1)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r],
                               "role": "fluid" if r in prep.fluid_regions else "solid",
                               "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "flow_nodes": int(len(e.fluid_mesh.nodes)), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "element_order": 2, "stabilization": self.heat.stabilization,
               "split_corner_triangles": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "reference_temperature": vo(float(p["reference_temperature"]), "reference_temperature"),
               "material_values": {m: {k: {"value": vo(v["value"], _value_quantity(k)), "source": v["source"],
                                           "temperature": None if v["temperature"] is None
                                           else vo(v["temperature"], "temperature")}
                                       for k, v in entry.items()} for m, entry in prep.material_values.items()},
               "fluid_parts": [{"regions": list(part["regions"]), "flow_nodes": int(len(part["nodes"])),
                                "enclosed": bool(part["enclosed"])} for part in e.fluid_parts],
               "pressure_note": ("each enclosed fluid part's pressure has zero mean over that part (its own zero: "
                                 "the levels of two enclosed parts are not comparable); a part with an open boundary "
                                 "is not shifted; the hydrostatic rho g . x at reference_temperature is not included"),
               "rayleigh_number": {r: float(v) for r, v in e.rayleigh_number.items()},
               "continuation": [{"fraction_of_gravity": float(f), "iterations": int(n),
                                 "residual": float(r) if np.isfinite(r) else None,        # an attempt that diverged
                                 "converged": bool(ok)} for f, n, r, ok in e.continuation],
               "load_step_count": int(e.continuation_requested),
               "temperature_agreement": float(e.temperature_agreement),
               "relative_energy_balance": float(e.relative_energy_balance),
               "maximum_speed": vo(float(speed.max()) if len(speed) else 0.0, "velocity"),
               "temperature_by_region": {r: {k: vo(v, "temperature") for k, v in t.items()}
                                         for r, t in self.region_temperatures().items()},
               "inward_heat_rate_per_depth": {t: vo(v, "heat_rate_per_depth") for t, v in self.heat_by_tag().items()},
               "nusselt_number_by_part": self.gap_nusselt()[0],
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0}
        note = self.gap_nusselt()[1]
        if note:
            out["nusselt_number_note"] = note
        # the heat carried across the fluid's borders (an open side or an inlet), as thermal.conjugate2d reports it:
        # the inward heat rates alone do not balance when the fluid leaves through a side
        flows = {t: v for t, v in self.boundary_flows().items() if t != INTERFACE}
        out["outward_enthalpy_flow_per_depth"] = {t: vo(v["enthalpy_flow"], "heat_rate_per_depth")
                                                  for t, v in flows.items()}
        out["volumetric_flow_rate_per_depth"] = {t: vo(v["flow"], "volumetric_flow_rate_per_depth")
                                                 for t, v in flows.items()}
        out["prescribed_flow"] = flow2d.flow_rate_values(self.prescribed_flow(flows))
        out["open_boundary_reference"] = open_reference_values(self.open_reference())
        balance = self.energy_balance(self.boundary_flows())
        out["energy_balance"] = {"source_per_depth": vo(balance["source"], "heat_rate_per_depth"),
                                 "conductive_in_per_depth": vo(balance["conductive_in"], "heat_rate_per_depth"),
                                 "enthalpy_outflow_per_depth": vo(balance["enthalpy_outflow"], "heat_rate_per_depth")}
        out["warnings"] = [d.code for d in self.warnings]
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        return save_result(self, outdir, TYPE, RESULT_FORMAT, FIELD_LAYOUT)


def save_result(result, outdir, kind, result_format, field_layout) -> Path:
    """Write a result without overwriting or mixing earlier result files."""
    outdir = Path(outdir)
    reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
    existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
    if existing:
        raise FileExistsError(f"{kind} output already contains result paths: {', '.join(existing)}; choose a "
                              "fresh output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    summary = result.summary()
    (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
    (outdir / "log.txt").write_text("\n".join(result.log) + "\n", encoding="utf-8")
    results_common.write_model_json(result.doc, outdir / "model.json")
    if result.doc.si["results"]["save_fields"]:
        np.savez_compressed(outdir / "fields.npz", **result.arrays(), result_format=np.array(result_format),
                            field_layout=np.array(field_layout), metadata_json=results_common.metadata_json(summary))
    return outdir


def _value_quantity(key):
    return key


def material_notes(doc, prep, solid="a solid here (conduction only, steady)", read=False):
    """I-LIBRARY-TEMPERATURE (a constant physmat value held more than LIBRARY_TEMPERATURE_NOTE from T_ref) and
    I-UNUSED-PROPERTY (fluid keys on a solid region's material), for this kind and its transient twin (``read``: the
    keys a solid's heat capacity was taken from are read, and only the others are noted)."""
    from physmat.units import Diagnostic
    _name, p, _path = common.entry(doc)
    notes = []
    for m, entry in prep.material_values.items():
        for key, v in entry.items():
            at = v["temperature"]
            if (v["source"].startswith("physmat") and at is not None
                    and abs(at - float(p["reference_temperature"])) > LIBRARY_TEMPERATURE_NOTE):
                notes.append(Diagnostic("I-LIBRARY-TEMPERATURE", f"materials.{m}",
                                        f"{key} of {m} is physmat's constant at {at:g} K, not at "
                                        f"reference_temperature {float(p['reference_temperature']):g} K"))
    for m in dict.fromkeys(prep.region_materials[r] for r in prep.mesh.region_names if r not in prep.fluid_regions):
        rec = doc.si["materials"].get(m) or {}
        given = sorted(k for k in SOLID_NOTE_KEYS if k in rec)
        if read:
            taken = (("volumetric_heat_capacity",) if "volumetric_heat_capacity" in rec else
                     ("mass_density", "specific_heat_capacity"))
            stores = prep.material_values[m]["volumetric_heat_capacity"]["value"] > 0
            given = [] if m.startswith("physmat:") else [k for k in given if not (stores and k in taken)]
        if given:
            notes.append(Diagnostic("I-UNUSED-PROPERTY", f"materials.{m}",
                                    f"{m!r} gives {', '.join(given)} but no dynamic_viscosity: it is {solid}, so "
                                    "these are not read; give dynamic_viscosity to make it a fluid"))
    return notes


def material_summary(values):
    """The summary's ``material_values``: each value and its temperature as value objects, with its source."""
    vo = results_common.value_object
    return {m: {k: {"value": vo(v["value"], _value_quantity(k)), "source": v["source"],
                    "temperature": None if v["temperature"] is None else vo(v["temperature"], "temperature")}
                for k, v in entry.items()} for m, entry in values.items()}


#: what the pressure of a fluid part is relative to
PRESSURE_NOTE = ("each enclosed fluid part's pressure has zero mean over that part (its own zero: the levels of two "
                 "enclosed parts are not comparable); a part with an open boundary is not shifted; the hydrostatic "
                 "rho g . x at reference_temperature is not included")


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    shown = common.shown
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, steady laminar natural convection (Boussinesq), flow and heat solved together\n"
            f"  reference_temperature {shown(doc, f'{path}.reference_temperature')}, gravitational_acceleration "
            f"{shown(doc, f'{path}.gravitational_acceleration')}\n"
            f"  temperature P2, stabilization {p.get('stabilization', 'supg')}; element_size "
            f"{shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa), heat rates per boundary, Rayleigh estimates, "
            "continuation path, fluid parts")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=91,
    validate=validate, run=run, summary=summary_text, result_types=(BuoyantRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a buoyant flow stage; use run(document)", slots=buoyant_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
