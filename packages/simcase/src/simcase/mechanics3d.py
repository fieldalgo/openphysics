# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""3D solid mechanics on a ``3d`` component (format 0.3): two kinds in one module.

``mechanics.elasticity3d`` (kind ``mechanics3d``, at the end of this module) is static stress under
loads with no heat: the supports below, ``traction`` and ``gauge_pressure`` on outer faces and a
uniform ``body_force_density``, solved by ``galerkin.solve_elasticity_3d``.

``mechanics.thermoelastic3d``: steady heat, then thermal stress.

The geometry, mesh routes and heat keys are those of ``thermal.steady3d`` (``thermal3d``), plus
``inward_heat_flux`` and ``convection`` on outer faces. Each material gives ``youngs_modulus``,
``poisson_ratio`` and ``linear_expansion_coefficient`` besides ``thermal_conductivity``, or an ``orthotropic``
record in their place (both kinds, ``anisotropic3d``); the physics
entry gives ``stress_free_temperature`` and ``supports`` ({boundary: "fixed" | "roller"}). A fixed
boundary holds all three displacement components of its nodes at zero; a roller holds the normal
component of a plane face normal to x, y or z. Every other outer face is traction free.

The run meshes once (``thermal3d.build``), solves ``galerkin.solve_steady_heat_3d`` and passes its
nodal temperature to ``galerkin.solve_thermoelasticity_3d`` on the same mesh (one-way coupling).
Before either solve the supports must hold every connected part of the mesh against all six rigid
motions. The result is saved as ``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``.
"""

from __future__ import annotations

import copy
import math
import re
import time
import warnings

import numpy as np

from physmat.kernels import told_apart
from . import (_response_points, _small_strain, _stiff_cells, _thermal_buckling, anisotropic3d, fatigue_life, fluid_load3d,
               mechanics_connections3d as connected, mesh3d_hexahedra, mesh3d_locking, mesh_file, thermal3d as t3, thermal3d_natural)
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "mechanics.thermoelastic3d"
RESULT_FORMAT_03 = "mechanics.thermoelastic3d-result-v3"     # v2: shared heat nodes split; v3: shared support pairs
FIELD_LAYOUT_03 = "thermoelastic3d-p1-node-tet-regions-v1"
#: element_order 2: node arrays over every ten-node dof, ``tetrahedra`` (T, 10)
FIELD_LAYOUT_P2 = "thermoelastic3d-p2-node-tet-regions-v1"
#: an entry of a multiphysics document whose temperature a coupling gives: no heat solve, so none of its arrays and keys
RESULT_FORMAT_COUPLED = "mechanics.thermoelastic3d-coupled-result-v1"
FIELD_LAYOUT_COUPLED = "thermoelastic3d-coupled-p1-node-tet-regions-v1"
FIELD_LAYOUT_COUPLED_P2 = "thermoelastic3d-coupled-p2-node-tet-regions-v1"
#: the keys of the heat solve, which an entry with a coupled temperature does not take
HEAT_KEYS = ("prescribed_temperature", "inward_heat_flux", "convection", "heat_source_density")
SUPPORT_KINDS = ("fixed", "roller")
COMPONENTS = ("x", "y", "z")
#: the two keys of an entry that hold a body: whole faces by word, and components of a face
SUPPORT_KEYS = ("supports", "prescribed_displacement")
#: ``physics.<name>.element_order``: 1 (linear tetrahedra, the default when absent) or 2 (ten-node tetrahedra)
ELEMENT_ORDERS = (1, 2)
#: a run warns when rounding can still have moved its dynamic response by more than this, relative
ROUNDING_WARNED = 1e-6
#: ``physics.<name>.preconditioner`` of the static kinds: what preconditions the iterations of their solves, "diagonal" when
#: absent; "amg" is galerkin's smoothed-aggregation V-cycle (the optional PyAMG)
PRECONDITIONERS = ("diagonal", "amg")
MATERIAL_KEYS = ("thermal_conductivity", "youngs_modulus", "poisson_ratio", "linear_expansion_coefficient")
#: a roller face's triangle normals and node coordinates must agree within this fraction of the extent
PLANE_TOLERANCE = 1e-9
#: the rank test of the six rigid motions at the constrained components, on coordinates scaled to O(1)
RIGID_RANK_TOLERANCE = 1e-9
#: a free motion smaller than this fraction is rounding when the free motions are named
DIRECTION_TOLERANCE = 1e-6
#: the static kinds' limit on displacement unknowns (3 x nodes), by the rule in
#: docs/packages/simcase/mechanics_thermoelastic3d.md (Limitations) on the path a mesh this large takes: the
#: iteration alone, with a refusal when the iteration is not accepted
MAXIMUM_UNKNOWNS = 1_500_000
#: the largest count the elastic solve may factor, set from a compact cube (the costliest shape for the
#: factorization) by the same rule. Up to it the static kinds solve as before (the iteration where it is
#: entered, else the factorization); above it they pass ``direct_fallback=False``. It is also the size bound of
#: mechanics.modes3d, whose eigenvalue solve factors
MAXIMUM_FACTORED_UNKNOWNS = 100_000
#: the same two bounds at element_order 2, counted in ten-node displacement unknowns (3 x every dof), set by the
#: rule above on the compact cube solved with ten-node tetrahedra (docs, Limitations)
MAXIMUM_UNKNOWNS_P2 = 820_000
MAXIMUM_FACTORED_UNKNOWNS_P2 = 76_000
RESIDUAL_TOLERANCE = 1e-8           # the backstop: max free residual / the thermal load's nodal force scale
REACTION_SIGN = ("reaction_force: force the support exerts on the body, positive along each axis; a prescribed "
                 "(node, component) that two supports hold is split between them by the consistent boundary traction")
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", ["x", "y", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),
    "thermal_prescribed_node_ids": (None, "thermal_prescribed_nodes", None),
    "prescribed_temperature": ("prescribed_temperature", "thermal_prescribed_nodes", None),
    "displacement": ("displacement", "nodes", ["x", "y", "z"]),
    "strain": ("strain", "tetrahedra", [f"strain_{c}" for c in _T]),
    "stress": ("stress", "tetrahedra", [f"stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", None),
    "applied_force": ("applied_force", "nodes", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "nodes", ["x", "y", "z"]),
    "residual_force": ("residual_force", "nodes", ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    not_yet = f"{PHYSICS} does not take loads yet; the supports and the thermal strain are its only data"
    from_materials = f"{PHYSICS} takes it from materials.<m>"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           q("stress_free_temperature", "stress_free_temperature", required=True),
           q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT"), default=None,
             default_reason="absent: no volumetric heat source (no value is assumed)"),
           q("heat_source_density.*", "heat_source_density"),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
           q(fluid_load3d.LEVEL, "gauge_pressure"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           {"pattern": f"{p}.preconditioner", "kind": "enum", "values": list(PRECONDITIONERS)},
           {"pattern": f"{p}.check_resolution", "kind": "bool"},
           *anisotropic3d.physics_slots(p),
           refused("prescribed_displacement", component_support_refusal(PHYSICS)),
           refused("traction", not_yet), refused("gauge_pressure", not_yet),
           refused("body_force_density", not_yet), refused("gravitational_acceleration", not_yet),
           refused("force", not_yet),
           refused("absolute_pressure", "an absolute pressure is not a load", "E-ABSOLUTE-AS-LOAD"),
           refused("plane", f"{PHYSICS} solves the 3d body; plane is a 2D key"),
           refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body, so "
                   "an outward value is written negated, such as \"-2 W/m^2\")", "E-KEY-UNKNOWN"),
           refused("mean_linear_expansion_coefficient", "mean_linear_expansion_coefficient is not read in this "
                   "release; give linear_expansion_coefficient in materials.<m>"),
           refused("volumetric_expansion_coefficient", "volumetric_expansion_coefficient is not read in this "
                   "release; give linear_expansion_coefficient in materials.<m>")]
    out += [refused(key, from_materials) for key in MATERIAL_KEYS]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {PHYSICS: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one static solve"}]
    return tuple(out)


def _refuse_03(tree):
    """A mechanics.thermoelastic3d document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of "
                "dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{PHYSICS} takes a 3d component; 2d regions take mechanics.thermoelastic2d")
    return None


# ----------------------------------------------------------------------------- validation

#: the boundary keys of the physics entry and the condition each names in a refusal
#: the natural heat conditions and their labels (thermal.transient3d's)
NATURAL = thermal3d_natural.NATURAL
_BOUNDARY_KEYS = (("prescribed_temperature", "Fixed temperature"), ("inward_heat_flux", "Heat flux"),
                  ("convection", "Convection"), ("supports", "A support"))


def _check_name(plan, comp, key, where, need):
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"{where}: no tag of that name on the extrude route; expected one of {list(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "file":
        t3.file_face(plan, key, where)
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, need)
    else:
        t3._boundary_faces(plan, comp, key, where, need)


def coupled_temperature(doc) -> bool:
    """Whether the entry's temperature comes through a coupling of a multiphysics document (``simcase.multiphysics``)."""
    return doc._resolution is not None and "temperature" in doc._resolution.coupled_inputs


def left_out_materials(doc) -> frozenset:
    """The fluids whose regions a coupled entry leaves out: its temperature comes from a conjugate heat entry, and the
    structure is the solid part of that entry's mesh. Empty for every other document."""
    return doc._resolution.left_out_materials if doc._resolution is not None else frozenset()


#: the reserved name of the faces between solid and fluid (``conjugate_heat3d.INTERFACE``)
INTERFACE = "interface"


def _solid_faces(plan, comp, key, where, solid):
    """Whether the boundary name ``key`` has a face on a solid region, and the complex faces it has there (None on a route
    without a complex: on the builder route the mesh decides, ``_solid_part``)."""
    if plan.route == "extrude":
        layers = [cell for cell in plan.stack.table[None] if cell is not None]
        held = {"z0": layers[:1], "z1": layers[-1:]}.get(key, layers)
        return any(cell in solid for cell in held), None
    if plan.complex is None:
        return True, None
    cells = plan.complex.cells
    found = {i for i in t3._boundary_faces(plan, comp, key, where, "A support")
             if any(cells[c].region in solid for side in plan.complex.faces[i].sides for c in side)}
    return bool(found), found


def _surrounded(path, names):
    """Refuse the solid of the regions ``names``, which has no outer face that a support could hold."""
    one = names[0] if len(names) == 1 else f"the body of {', '.join(names[:-1])} and {names[-1]}"
    where = f"{path}.supports"
    _refuse(f"{where}: {one} has no outer face: the fluid surrounds it. A support needs an outer face, so no support can hold "
            "it and this document cannot be solved. Extend it to a face of the component, or join it to a solid that "
            "reaches one", where)


def _check_surrounded(plan, solid, path, refuse=_surrounded):
    """``_surrounded`` for a solid that the complex shows to have no outer face, before any mesh. Cells joined by a face are
    one solid. One whose box meets another solid's may hang on it by an edge, so the mesh decides that (``_solid_part``), as
    it does without a complex and for curved faces beside a second solid."""
    if plan.complex is None:
        return
    group = {c.index: c.index for c in plan.complex.cells if c.region in solid}

    def root(i):
        while group[i] != i:
            i = group[i]
        return i
    for face in plan.complex.faces:
        joined = sorted({root(c) for side in face.sides for c in side if c in group})
        for c in joined[1:]:
            group[c] = joined[0]
    outer, boxes = set(), {}
    for face in plan.complex.faces:
        for r in {root(c) for side in face.sides for c in side if c in group}:
            outer |= {r} if face.exterior else set()
            if not getattr(plan.complex, "curved", False):
                points = [p for loop in face.loops for p in loop]
                low, high = boxes.get(r, (points[0], points[0]))
                boxes[r] = (tuple(map(min, low, *points)), tuple(map(max, high, *points)))

    def meets(a, b):
        return not boxes or all(boxes[a][0][k] <= boxes[b][1][k] and boxes[b][0][k] <= boxes[a][1][k] for k in range(3))
    bodies = {root(i) for i in group}
    for r in sorted(bodies - outer):
        if not any(meets(r, other) for other in bodies - {r}):
            refuse(path, sorted({c.region for c in plan.complex.cells if c.index in group and root(c.index) == r}))


def _no_solid_face(where, key):
    _refuse(f"{where}: {key!r} has faces of the fluid only; the structure is the solid regions, so a support goes on an "
            "outer face of a solid", where, "E-SELECTION-UNKNOWN")


def _solid_plan(doc, plan, comp, name, p, path):
    """``plan`` with the solid regions alone, after the checks of an entry that leaves the fluids out, and the notes of
    what it does not read."""
    from physmat.units import Diagnostic
    left = left_out_materials(doc)
    kept = copy.copy(plan)
    kept.regions = {region: m for region, m in plan.regions.items() if m not in left}
    if not kept.regions:
        _refuse(f"{path}: every region is a fluid (its material gives dynamic_viscosity), so there is no solid to "
                "strain; give a region a material without dynamic_viscosity", path)
    _check_surrounded(plan, kept.regions, path)
    for key in p.get("supports") or {}:
        where = f"{path}.supports.{key}"
        if key == INTERFACE:
            _refuse(f"{where}: {INTERFACE!r} is the name of the faces between solid and fluid; a support needs an outer "
                    "face", where)
        _check_name(plan, comp, key, where, "A support")
        if not _solid_faces(plan, comp, key, where, kept.regions)[0]:
            _no_solid_face(where, key)
    for m in sorted(left & set(plan.regions.values())):
        for key in ("youngs_modulus", "poisson_ratio", anisotropic3d.RECORD):
            if key in doc.si["materials"][m]:
                _note(doc, Diagnostic("I-UNUSED-PROPERTY", f"materials.{m}.{key}", f"{m} is a fluid and {name} solves the "
                                      f"solid regions only; {key} is checked and not used"))
    if not fluid_load3d.coupled(doc):
        _note(doc, Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.supports.{INTERFACE}", "the faces of the solids that touch the "
                              "fluid are traction free: the coupling carries the temperature, not the fluid's pressure or friction"))
    return kept


def _solid_support_notes(doc, plan, comp, named, path):
    """``support_notes`` of the faces on the solid regions: a tag on fluid faces only has none."""
    from physmat.units import Diagnostic
    solid = plan.regions
    if plan.complex is None:
        support_notes(doc, _with_tags(plan, {t for t in plan.tags if _solid_faces(plan, comp, t, path, solid)[0]}), comp,
                      named, path)
        return
    claimed = set().union(*(_solid_faces(plan, comp, key, path, solid)[1] for key in named))
    for tag in sorted(plan.tags):
        mine = _solid_faces(plan, comp, tag, path, solid)[1]
        free = mine - claimed
        if free and free == mine:
            _default(doc, Diagnostic, f"{path}.supports.{tag}", f"boundary {tag!r} has no support: it is traction free")
        elif free:
            _default(doc, Diagnostic, f"{path}.supports.{tag}", f"boundary {tag!r} is partly supported: {len(free)} of "
                     f"{len(mine)} faces have no support; they are traction free")


def _with_tags(plan, tags):
    plan = copy.copy(plan)
    plan.tags = tags
    return plan


def _note(doc, found):
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


def validate_mechanics3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f"{PHYSICS} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    coupled = coupled_temperature(doc)
    fluid_load3d.validate(doc, name, p, path, _refuse, _note)
    if coupled:
        for key in HEAT_KEYS:
            if key in doc.data["physics"][name]:
                _refuse(f"{path}.{key}: give heat inputs on the coupled "
                        f"{'thermal.conjugate3d' if left_out_materials(doc) else 'thermal.steady3d'} entry", f"{path}.{key}")
        if mesh3d_hexahedra.wanted(doc.si):
            _refuse("mesh.element_type: a coupled temperature is carried on four-node tetrahedra; remove "
                    'mesh.element_type "hexahedron"', "mesh.element_type")
    mesh3d_hexahedra.validate(doc, PHYSICS)
    plan = t3._plan(doc)
    comp = doc.component
    solid_only = bool(left_out_materials(doc))
    if solid_only:
        plan = _solid_plan(doc, plan, comp, name, p, path)
    check_materials(doc, plan, MATERIAL_KEYS, PHYSICS, every="solid" if solid_only else "material")
    if coupled:                 # no heat is solved here: a conductivity along the axes turns nothing
        anisotropic3d.check_axes(doc, plan, path)
    else:
        anisotropic3d.check_axes(doc, plan, path, directional=anisotropic3d.check_conductivity(doc, plan, path),
                                 turns="orthotropic materials and a thermal_conductivity of three values")
    for key, need in _BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    prescribed = p.get("prescribed_temperature") or {}
    for kind, label in NATURAL.items():                # thermal.transient3d's refusal of the same name
        for key in p.get(kind) or {}:
            if key in prescribed:
                where = f"{path}.{kind}.{key}"
                _refuse(f"{where}: {key} has a fixed temperature; a {label.lower()} cannot act on a fully "
                        "prescribed-temperature face", where)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    anchored = any(float(c["heat_transfer_coefficient"]) > 0 for c in (p.get("convection") or {}).values())
    if not p.get("prescribed_temperature") and not anchored and not coupled:
        _refuse(f"{path}.prescribed_temperature: steady heat needs a prescribed temperature on an outer face or a "
                "positive convection coefficient", f"{path}.prescribed_temperature", "E-KEY-MISSING")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        for region in source:
            if region not in plan.regions:
                _refuse(f"{path}.heat_source_density.{region}: no meshed region of that name; expected one of "
                        f"{sorted(plan.regions)}", f"{path}.heat_source_density.{region}", "E-SELECTION-UNKNOWN")
    thermal = [k for key in ("prescribed_temperature", "inward_heat_flux", "convection") for k in p.get(key) or {}]
    for tag, (free, total) in sorted(() if coupled else t3.default_boundaries(plan, comp, thermal, path).items()):
        if free == total:
            _default(doc, Diagnostic, f"{path}.inward_heat_flux.{tag}", f"boundary {tag!r} has no thermal condition: "
                     "it is insulated")
        elif free:
            _default(doc, Diagnostic, f"{path}.inward_heat_flux.{tag}", f"boundary {tag!r} is partly insulated: "
                     f"{free} of {total} faces have no thermal condition")
    (_solid_support_notes if solid_only else support_notes)(doc, plan, comp, list(p.get("supports") or {}), path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


#: the words a missing material property is named by
_PROPERTY_WORDS = {"linear_expansion_coefficient": "thermal expansion coefficient",
                   "thermal_conductivity": "thermal conductivity", "youngs_modulus": "Young's modulus",
                   "poisson_ratio": "Poisson ratio", "mass_density": "mass density"}


def check_materials(doc, plan, keys, kind, every="material"):
    """Refuse a meshed region whose material ``materials`` does not give, or that gives no ``keys`` property
    (in that order), in the words of ``kind``. An ``orthotropic`` record, which only the kinds that read it get
    past the reader, stands for the elastic constants and the expansion."""
    materials = doc.si["materials"]
    for mname, material in materials.items():
        if anisotropic3d.RECORD in material:
            anisotropic3d.check_record(mname, material)
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give",
                    where, "E-MATERIAL-UNKNOWN")
        orthotropic = anisotropic3d.RECORD in materials[mname]
        if orthotropic and "linear_expansion_coefficient" in keys:
            anisotropic3d.check_expansion(mname, materials[mname], kind)
        for key in keys:
            if orthotropic and key in anisotropic3d.REPLACED:
                continue
            if key not in materials[mname]:
                _refuse(f"{where}.{key}: {mname} gives no {_PROPERTY_WORDS[key]}; {kind} needs {key} for every "
                        f"{every}", f"{where}.{key}", "E-PROPERTY-MISSING")


def component_support_refusal(kind) -> str:
    """The words of a kind that takes whole supports only: zero components are refused as well as moving supports."""
    return (f'{kind} takes supports: {{boundary: "fixed" | "roller"}}; prescribed_displacement is not taken yet, '
            "neither zero components nor a moving support")


def held_component_slots(p, keys=SUPPORT_KEYS):
    """The rows of ``supports`` and of ``prescribed_displacement`` ({boundary: {"x" | "y" | "z": length}}) of the
    physics pattern ``p``, for a kind whose supports do not move: ``check_supports`` takes the value 0 only. ``keys`` are
    the two keys, for an entry that also holds the body in a static solve."""
    words, single = keys
    return [{"pattern": f"{p}.{words}", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.{words}.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
            {"pattern": f"{p}.{single}", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.{single}.*", "kind": "quantity", "quantity": single,
             "forms": ["CO"], "components": list(COMPONENTS)}]


def check_supports(plan, comp, p, path, kind, keys=SUPPORT_KEYS) -> list:
    """The boundary names that hold the body, in document order: those of ``supports``, then those of
    ``prescribed_displacement`` (``keys``). Refused: neither key given, a name the geometry does not have, an entry
    without a component, a name in both keys, and a displacement other than zero."""
    words, single = (p.get(key) or {} for key in keys)
    if not words and not single:
        _refuse(f"{path}.{keys[0]}: give at least one support, such as {{\"z0\": \"fixed\"}}, or hold single components with "
                f"{keys[1]}, such as {{\"z0\": {{\"x\": \"0 mm\"}}}}", f"{path}.{keys[0]}", "E-KEY-MISSING")
    for boundary in words:
        _check_name(plan, comp, boundary, f"{path}.{keys[0]}.{boundary}", "A support")
    for boundary, comps in single.items():
        where = f"{path}.{keys[1]}.{boundary}"
        _check_name(plan, comp, boundary, where, "A support")
        if not comps:
            _refuse(f"{where}: give at least one of x, y and z", where, "E-KEY-MISSING")
        if boundary in words:
            _refuse(f"{where}: {boundary!r} also has a support; give that boundary one entry", where)
        for axis, value in comps.items():
            if value != 0:
                _refuse(f"{where}.{axis}: {kind} takes no moving support; the only value is 0 (it holds the "
                        "component)", f"{where}.{axis}", "E-DOMAIN")
    return [*words, *single]


def supports_echo(p, keys=SUPPORT_KEYS, names=SUPPORT_KEYS) -> dict:
    """The supports as a result's summary writes them under ``names``; the components only when the document has some."""
    from . import results_common
    out = {names[0]: dict(p.get(keys[0]) or {})}
    if p.get(keys[1]):
        out[names[1]] = {key: {c: results_common.value_object(float(v), names[1]) for c, v in comps.items()}
                         for key, comps in p[keys[1]].items()}
    return out


def supports_words(p, keys=SUPPORT_KEYS) -> str:
    """The supports as a document's text summary writes them."""
    held = {key: "".join(c for c in COMPONENTS if c in comps) for key, comps in (p.get(keys[1]) or {}).items()}
    supports = dict(p.get(keys[0]) or {})
    if not held:
        return f"{keys[0]} {supports}"
    return f"{keys[0]} {supports}, components held at zero {held}" if supports else f"components held at zero {held}"


def support_notes(doc, plan, comp, named, path):
    """I-DEFAULT-BOUNDARY at ``<path>.supports.<tag>`` for each tag whose faces ``named`` (the boundary names
    that hold or load the body) leave wholly or partly traction free."""
    from physmat.units import Diagnostic
    for tag, (free, total) in sorted(t3.default_boundaries(plan, comp, named, path).items()):
        if free == total:
            _default(doc, Diagnostic, f"{path}.supports.{tag}", f"boundary {tag!r} has no support: it is traction free")
        elif free:
            _default(doc, Diagnostic, f"{path}.supports.{tag}", f"boundary {tag!r} is partly supported: {free} of "
                     f"{total} faces have no support; they are traction free")


def _default(doc, Diagnostic, where, message):
    found = Diagnostic("I-DEFAULT-BOUNDARY", where, message)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- solver inputs

def heat_inputs(doc, mesh, built):
    """``(heat mesh, galerkin.solve_steady_heat_3d keyword arguments, {key: prescribed nodes})``.

    A flux or convection name that is a face tag of the mesh is passed as that tag; any other name
    becomes a face tag of a shallow copy of the mesh (``with_face_tags``)."""
    name, p = next(iter(doc.si["physics"].items()))
    thermal3d_natural.check(doc, mesh, built)
    kwargs, by_key = t3.solver_inputs(doc, mesh, built)
    extra, flux, convection = {}, {}, {}
    for key, value in (p.get("inward_heat_flux") or {}).items():
        flux[_tag(doc, mesh, built, key, extra)] = float(value)
    for key, value in (p.get("convection") or {}).items():
        convection[_tag(doc, mesh, built, key, extra)] = (float(value["heat_transfer_coefficient"]),
                                                          float(value["ambient_temperature"]))
    heat_mesh = with_face_tags(mesh, extra)
    if flux:
        kwargs["inward_heat_flux"] = flux
    if convection:
        kwargs["convection"] = convection
    return heat_mesh, kwargs, by_key


def _tag(doc, mesh, built, key, extra):
    if key in mesh.tagged_faces:
        return key
    tag = f"selection:{key}"
    extra[tag] = thermal3d_natural.selection_faces(doc, mesh, built, key)
    return tag


def plane_axis(mesh, faces):
    """The axis (0, 1, 2) the triangles ``faces`` lie in one plane normal to, or None when they do not."""
    x = mesh.nodes
    extent = max(float(np.ptp(x, axis=0).max()), np.finfo(float).tiny)
    tri = x[faces]
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    axis = int(np.argmax(np.abs(n[0])))
    plane = np.ptp(tri[:, :, axis]) <= PLANE_TOLERANCE * extent
    return axis if np.all(np.abs(n[:, axis]) >= 1 - PLANE_TOLERANCE) and plane else None


def _roller_axis(doc, mesh, faces, where, key):
    """The axis (0, 1, 2) a roller face is normal to; anything but one plane normal to x, y or z is refused."""
    axis = plane_axis(mesh, faces)
    if axis is None:
        _refuse(f"{where}: a roller needs one plane face normal to x, y or z; {key} is not one", where)
    return axis


def support_inputs(doc, mesh, built, quadratic=None, supports_key="supports"):
    """``(prescribed_displacement {(node, component): 0.0} sorted, {support key: [(node, component)]},
    {support key: the components it holds})``: each (node, component) belongs to the first support in
    document order that holds it. With ``quadratic`` (the ``galerkin.QuadraticMesh3D`` of ``mesh``) the
    nodes are every ten-node dof of the support's faces: its vertices and the nodes of its edges. ``supports_key`` is
    the entry's key that holds the supports."""
    name, p = next(iter(doc.si["physics"].items()))
    owned, by_key, axes = {}, {}, {}
    for key, kind in p[supports_key].items():
        where = f"physics.{name}.{supports_key}.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        nodes = np.unique(faces if quadratic is None else lift_faces(quadratic, faces)).tolist()
        comps = (0, 1, 2) if kind == "fixed" else (_roller_axis(doc, mesh, faces, where, key),)
        axes[key] = comps
        mine = []
        for node in nodes:
            for c in comps:
                if (node, c) not in owned:
                    owned[(node, c)] = key
                    mine.append((node, c))
        by_key[key] = mine
    return {k: 0.0 for k in sorted(owned)}, by_key, axes


def displacement_inputs(doc, mesh, built, quadratic=None, keys=SUPPORT_KEYS):
    """``(prescribed_displacement {(node, component): m} sorted, {name: [(node, component)]}, {name: the
    components it holds})`` over ``supports`` (value 0) then ``prescribed_displacement`` (the given value at load
    factor 1), in document order. A (node, component) two names hold is taken once when their values agree and
    refused (``E-CONTRACT`` at the later name) when they do not. With ``quadratic`` the nodes are every ten-node
    dof of each name's faces. ``keys`` are the entry's two keys."""
    name, p = next(iter(doc.si["physics"].items()))
    if p.get(keys[0]):
        fixed, by_key, axes = support_inputs(doc, mesh, built, quadratic, keys[0])
    else:
        fixed, by_key, axes = {}, {}, {}
    owner = {pair: key for key, pairs in by_key.items() for pair in pairs}
    values = dict(fixed)
    for key, comps in (p.get(keys[1]) or {}).items():
        where = f"physics.{name}.{keys[1]}.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        nodes = np.unique(faces if quadratic is None else lift_faces(quadratic, faces)).tolist()
        held = tuple(sorted(COMPONENTS.index(c) for c in comps))
        axes[key] = held
        mine = []
        for c in held:
            value = float(comps[COMPONENTS[c]])
            for node in nodes:
                pair = (node, c)
                if pair in values:
                    if values[pair] != value:
                        told = told_apart(values[pair], value, spec=".12g")
                        _refuse(f"{where}: sets the {COMPONENTS[c]} displacement of a node that {owner[pair]!r} "
                                f"holds at {told[0]} m to {told[1]} m; the two names must agree where "
                                "they meet", where)
                    continue
                values[pair] = value
                owner[pair] = key
                mine.append(pair)
        by_key[key] = mine
    return dict(sorted(values.items())), by_key, axes


def lift_faces(quadratic, faces):
    """(F, 6) ten-node faces of the (F, 3) mesh triangles ``faces``: the vertices, then the nodes of the edges
    (v0 v1), (v1 v2), (v2 v0)."""
    return np.asarray(quadratic.lift_faces(np.asarray(faces, dtype=np.int64).reshape(-1, 3)), dtype=np.int64)


def mesh_route_text(doc) -> str:
    """The mesh route in ``simcase validate``'s words."""
    if mesh3d_hexahedra.wanted(doc.si):
        return f"a grid of {mesh3d_hexahedra.NODES[element_order(doc)]}-node hexahedra"
    return "meshine.extrude" if t3.is_extrude_route(doc.component) else "meshloom (experimental)"


def field_layout_text(doc, kind, tetrahedral) -> str:
    """The field layout ``run`` saves."""
    return mesh3d_hexahedra.layout(kind, element_order(doc)) if mesh3d_hexahedra.wanted(doc.si) else tetrahedral


def element_order(doc) -> int:
    """``physics.<name>.element_order``: 1 when absent."""
    _name, p = next(iter(doc.si["physics"].items()))
    return int(p.get("element_order", 1))


def support_moments(shares, points, centres) -> dict:
    """N m per support about its own centre, in the order of ``centres`` ({support: (3,) m}): the moment of the traction
    of ``support_forces``. ``shares(weight)`` gives, per support, the integral of weight times that traction (3,)."""
    points = np.asarray(points, dtype=float)
    origin = points.mean(axis=0)                              # near the body: its place does not cost digits
    forces = shares(None)
    arms = [shares(points[:, a] - origin[a]) for a in range(3)]
    out = {}
    for key, centre in centres.items():
        m = np.array([arms[a][key] for a in range(3)]) - np.outer(np.asarray(centre) - origin, forces[key])
        out[key] = np.array([m[1, 2] - m[2, 1], m[2, 0] - m[0, 2], m[0, 1] - m[1, 0]])
    return out


def face_centre(points, faces) -> np.ndarray:
    """(3,) m: the centroid of the area of (F, 3) triangles."""
    p = np.asarray(points, dtype=float)[np.unique(np.sort(np.asarray(faces, dtype=int).reshape(-1, 3), axis=1), axis=0)]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return (area[:, None] * p.mean(axis=1)).sum(axis=0) / area.sum()


def support_forces_p2(points, faces_by_key, axes, reaction, weight=None) -> dict:
    """``support_forces`` on ten-node tetrahedra: ``faces_by_key`` holds (F, 6) six-node faces and ``reaction``
    every ten-node dof; each component is read by ``thermal3d.heat_rates_by_name_p2``."""
    reaction = np.asarray(reaction, dtype=float)
    out = {key: np.zeros(3) for key in axes}
    for c in range(3):
        keys = [key for key, comps in axes.items() if c in comps]
        if keys:
            for key, value in t3.heat_rates_by_name_p2(points, {k: faces_by_key[k] for k in keys},
                                                       reaction[:, c], weight=weight).items():
                out[key][c] = value
    return out


def support_forces(points, faces_by_key, axes, reaction, weight=None) -> dict:
    """N per support, in the order of ``axes`` ({support: the components it holds}), from the nodal reaction.

    Each component c is read on its own, over the supports that hold c, by the rule of the heat rate per
    fixed-temperature name (``thermal3d.heat_rates_by_name``): a support that shares no node with another
    support holding c gets the reaction summed over its nodes; supports that share nodes in c are read
    through the consistent boundary traction, the P1 field t_c on their faces whose boundary mass matrix
    gives the nodal reaction (M t_c = r_c), integrated over each support's own faces. The result does not
    depend on the order of the supports, and the supports sum to the total reaction of the held pairs.
    ``weight`` (N,), a coordinate, gives the integral of weight times the traction: the parts of a moment.
    """
    reaction = np.asarray(reaction, dtype=float)
    out = {key: np.zeros(3) for key in axes}
    for c in range(3):
        keys = [key for key, comps in axes.items() if c in comps]
        if not keys:
            continue
        faces = {key: np.asarray(faces_by_key[key], dtype=int).reshape(-1, 3) for key in keys}
        nodes = {key: np.unique(faces[key]) for key in keys}
        for key, value in t3.heat_rates_by_name(points, faces, nodes, reaction[:, c], weight).items():
            out[key][c] = value
    return out


def _face_parts(tets):
    """The face-connected parts of a set of tetrahedra: (part count, part of each tetrahedron). Two
    tetrahedra are in one part when a chain of shared triangular faces joins them."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    count = len(tets)
    faces = np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(count), 4)
    order = np.lexsort(faces.T[::-1])
    faces, owner = faces[order], owner[order]
    same = np.all(faces[1:] == faces[:-1], axis=1)
    graph = coo_matrix((np.ones(int(same.sum())), (owner[:-1][same], owner[1:][same])), shape=(count, count))
    return connected_components(graph, directed=False)


def _modes(r, c):
    """The six rigid motions (three translations, three rotations u = e_a x r) at points r, component c."""
    modes = np.zeros((len(r), 6))
    modes[np.arange(len(r)), c] = 1.0
    for a in range(3):
        e = np.zeros(3)
        e[a] = 1.0
        modes[:, 3 + a] = np.cross(e, r)[np.arange(len(r)), c]
    return modes


def _directions(basis) -> list:
    """Names of the directions that the rows of ``basis`` (orthonormal, in x, y, z) span: the axes in the span, then
    unit vectors for the rest of it."""
    if not len(basis):
        return []
    names, rest = [], np.array(basis, dtype=float)
    for a, axis in enumerate(COMPONENTS):
        if np.linalg.norm(basis[:, a]) >= 1 - DIRECTION_TOLERANCE:
            names.append(axis)
            rest[:, a] = 0.0
    if len(names) < len(basis):
        for v in np.linalg.svd(rest, full_matrices=False)[2][:len(basis) - len(names)]:
            v = v * np.sign(v[np.argmax(np.abs(v))])
            names.append("(" + ", ".join(f"{c + 0.0:.3g}" for c in np.where(np.abs(v) < DIRECTION_TOLERANCE, 0, v))
                         + ")")
    return names


def _free_motions(rows, rank) -> str:
    """The motions the constraint ``rows`` (n x 6 per part, in the unknowns of ``_modes``) leave free, by name:
    "translation along x; rotation about y and z". A rotation is named by the direction of its axis, which may pass
    anywhere; the parts of a body share one list."""
    n = rows.shape[1]
    rows = np.vstack([rows, np.zeros((max(0, n - len(rows)), n))])
    free = np.linalg.svd(rows, full_matrices=False)[2][rank:].reshape(-1, n // 6, 6)      # motion, part, component

    def span(vectors):
        _, s, vt = np.linalg.svd(vectors.reshape(-1, 3), full_matrices=False)
        return vt[s > DIRECTION_TOLERANCE]

    turn = free[:, :, 3:].reshape(len(free), -1)
    u, s, _ = np.linalg.svd(turn)                       # the combinations of free motions that do not turn
    still = u[:, int(np.sum(s > DIRECTION_TOLERANCE)):].T
    slide = np.einsum("km,mpc->kpc", still, free[:, :, :3])
    said = []
    for word, vectors in (("translation along ", slide), ("rotation about ", free[:, :, 3:])):
        names = _directions(span(vectors)) if vectors.size else []
        if names:
            said.append(word + (names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]))
    return "; ".join(said)


def _advice(free, single, several) -> str:
    """What holds a body whose motions ``free`` (``_free_motions``) are left. Where only translations are, the body needs
    one held component each, not a fixed face. ``single``: the key by which the document holds single components, so that a
    face of it may be meant to turn; holding a whole face along its normal stops that and clamps the end."""
    one = "one of its faces" if several else "one face"
    along = re.fullmatch(r"translation along ([xyz](?:(?:, | and )[xyz])*)", free)
    if along is None:
        return (f"fix {one}, or add rollers on three {'of its faces' if several else 'faces'}, normal to x, y and z"
                + (f"; {single} holds single components, and a face held along its normal cannot turn" if single
                   else ""))
    axes = re.findall("[xyz]", along[1])
    said = f"hold {one} along " + " and one along ".join(axes)
    if not single:
        return said + ", with a roller on a face normal to " + ("it" if len(axes) == 1 else "each")
    return (said + ". A face held along its normal cannot turn: on the end of a simply supported beam that makes a clamped "
            "end. Where the part, its supports and its loads are symmetric, model one half and hold the plane of symmetry "
            f"along {axes[0]} instead; motions that are antisymmetric about it are then left out")


def _loose(doc, mesh, route, of_tet, group, several):
    """Who the supports leave free: the component, or, when the mesh holds several separate bodies, the
    body by its regions (``thermal3d.body_label``)."""
    if not several:
        return doc.component.name
    return f"{t3.body_label(doc, mesh, route, of_tet == group)}, a separate body of {doc.component.name},"


def check_rigid_motions(doc, mesh, fixed, route, keys=SUPPORT_KEYS, sliding=""):
    """Refuse supports (the entry's ``keys``) that leave the mesh free to move or turn, counted exactly
    and named (``_free_motions``). The refusal is at the first key, or at the second when the entry has only that.
    ``sliding`` is added when components are held and a slide along one direction is the only free motion.

    The mesh falls into groups joined by shared nodes. A group that is one face-connected part has the six
    rigid motions as its only free motions: the supports hold it iff those six have rank 6 at the held
    (node, component) pairs (as before). A group of several face-connected parts that meet only along edges
    or at points has six motions per part, tied by one displacement at every node two parts share: the
    supports hold it iff the held components and the shared-node ties have rank 6 x (parts)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    name, p = next(iter(doc.si["physics"].items()))
    given = keys[0] if p.get(keys[0]) or not p.get(keys[1]) else keys[1]
    where = f"physics.{name}.{given}"
    single = keys[1] if p.get(keys[1]) else ""
    sliding = sliding if single else ""
    tets = np.asarray(mesh.tets)
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    cols = tets[:, 1:].ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(mesh.num_nodes, mesh.num_nodes))
    _, labels = connected_components(graph, directed=False)
    keys = np.array(list(fixed), dtype=int).reshape(-1, 2)
    used = np.unique(tets)
    of_tet = labels[tets[:, 0]]
    groups = np.unique(labels[used])
    several = len(groups) > 1

    def ways(k, free):
        return f"in {k} independent way" + ("" if k == 1 else "s") + f" ({free})"

    for group in groups:
        who = _loose(doc, mesh, route, of_tet, group, several)
        members = used[labels[used] == group]
        x = mesh.nodes[members]
        centre = x.mean(axis=0)
        scale = max(float(np.ptp(x, axis=0).max()), np.finfo(float).tiny)
        mine = keys[labels[keys[:, 0]] == group] if len(keys) else keys
        mine_tets = tets[labels[tets[:, 0]] == group]
        parts, part_of = _face_parts(mine_tets)
        if parts == 1:                          # one face-connected part: the rank of its six motions
            rank, rows = 0, np.zeros((0, 6))
            if len(mine):
                rows = _modes((mesh.nodes[mine[:, 0]] - centre) / scale, mine[:, 1])
                rank = np.linalg.matrix_rank(rows, tol=RIGID_RANK_TOLERANCE)
            if rank < 6:
                free = _free_motions(rows, rank)
                if sliding and rank == 5 and free.startswith("translation"):
                    _refuse(f"Supports leave {who} free to move or turn {ways(1, free)}; {sliding}.", where)
                _refuse(f"Supports leave {who} free to move or turn {ways(6 - rank, free)}; "
                        f"{_advice(free, single, several)}.", where)
            continue
        # several parts: (node, part) pairs; each part's motions about its own centre, one scale
        pairs = np.unique(np.column_stack([mine_tets.ravel(), np.repeat(part_of, 4)]), axis=0)
        centres = np.array([mesh.nodes[pairs[pairs[:, 1] == q, 0]].mean(axis=0) for q in range(parts)])
        blocks = []
        held = np.isin(pairs[:, 0], mine[:, 0]) if len(mine) else np.zeros(len(pairs), dtype=bool)
        for node, q in pairs[held]:             # a held component, in every part holding the node
            comps = mine[mine[:, 0] == node, 1]
            row = np.zeros((len(comps), 6 * parts))
            row[:, 6 * q:6 * q + 6] = _modes(np.repeat(((mesh.nodes[node] - centres[q]) / scale)[None], len(comps), 0),
                                             comps)
            blocks.append(row)
        nodes, first, count = np.unique(pairs[:, 0], return_index=True, return_counts=True)
        for node, i, k in zip(nodes[count > 1], first[count > 1], count[count > 1]):
            p0 = pairs[i, 1]                    # one displacement at a node two parts share
            r0 = np.repeat(((mesh.nodes[node] - centres[p0]) / scale)[None], 3, 0)
            for q in pairs[i + 1:i + k, 1]:
                row = np.zeros((3, 6 * parts))
                row[:, 6 * p0:6 * p0 + 6] = _modes(r0, np.arange(3))
                row[:, 6 * q:6 * q + 6] -= _modes(np.repeat(((mesh.nodes[node] - centres[q]) / scale)[None], 3, 0),
                                                  np.arange(3))
                blocks.append(row)
        rows = np.vstack(blocks) if blocks else np.zeros((0, 6 * parts))
        rank = np.linalg.matrix_rank(rows, tol=RIGID_RANK_TOLERANCE) if blocks else 0
        if rank < 6 * parts:
            free = ways(6 * parts - rank, _free_motions(rows, rank))
            _refuse(f"Supports leave {who} free to move or turn {free}: parts of it meet only along an edge "
                    "or at a point; join them by a face, or support each part.", where)


def check_anchors(doc, heat_mesh, route, heat_kwargs):
    """``thermal3d.check_anchors``: the separate-body refusal the steady 3D heat kinds share."""
    t3.check_anchors(doc, heat_mesh, route, heat_kwargs)


def mechanics_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_thermoelasticity_3d`` besides the temperature."""
    name, p = next(iter(doc.si["physics"].items()))
    table = t3._region_materials(doc, mesh)
    return {"stress_free_temperature": float(p["stress_free_temperature"]),
            "linear_expansion_coefficient": anisotropic3d.expansion(doc, table),
            **anisotropic3d.elastic_kwargs(doc, table), "prescribed_displacement": fixed}


def von_mises(stress):
    """The von Mises stress (...) of stress tensors (..., 3, 3), in their unit."""
    s = np.asarray(stress, dtype=float)
    d = (s[..., 0, 0] - s[..., 1, 1]) ** 2 + (s[..., 1, 1] - s[..., 2, 2]) ** 2 + (s[..., 2, 2] - s[..., 0, 0]) ** 2
    shear = s[..., 0, 1] ** 2 + s[..., 1, 2] ** 2 + s[..., 0, 2] ** 2
    return np.sqrt(0.5 * d + 3.0 * shear)


# ----------------------------------------------------------------------------- running

def preconditioned(doc) -> dict:
    """The solvers' keyword argument of ``physics.<name>.preconditioner``: empty for "diagonal" and when absent. Refuses
    "amg" without PyAMG; called before any mesh is made."""
    from importlib.util import find_spec
    name, p = doc.sole_physics()
    if p.get("preconditioner", "diagonal") == "diagonal":
        return {}
    if find_spec("pyamg") is None:
        where = f"physics.{name}.preconditioner"
        _refuse(f'{where}: "amg" needs PyAMG, an optional dependency: pip install "galerkin[amg]"', where)
    return {"preconditioner": p["preconditioner"]}


def solver_report(doc, solid):
    """What the elastic solve of a document that gives ``preconditioner`` did: ``requested``, the ``preconditioner`` its iteration
    used (None without one), its ``iterations``, and whether anything was ``factorized``. None for a document without the key."""
    requested = doc.sole_physics()[1].get("preconditioner")
    return None if requested is None else {"requested": requested, **solid.solver_path}


def solver_lines(report) -> list:
    """The printed line of ``solver_report``, as a list."""
    if report is None:
        return []
    if report["preconditioner"] is None:
        return [f"elastic solve: factorized; preconditioner {report['requested']} was not used"]
    return [f"elastic solve: {report['iterations']} iteration(s), preconditioner {report['preconditioner']}"
            + ("; not accepted, and factorized instead" if report["factorized"] else "")]


def run_mechanics3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    if mesh3d_hexahedra.wanted(doc.si):
        from .mechanics_hexahedra3d import solve_thermoelastic
        return solve_thermoelastic(doc, verbose)
    preconditioned(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_thermoelastic3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.thermoelastic3d`` document on an existing mesh: ``build_thermal3d_mesh``'s
    result for the document, or that mesh read back by ``mesh3d_from_arrays``. The result is
    ``simcase.run``'s, bit for bit, with no mesh time. A mesh of the other route, and
    one of another body than the component's, is refused (``thermal3d._accept``)."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_thermoelastic3d")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _accepted(document, mesh, name, physics=PHYSICS):
    """``(document validated and copied, mesh, route, built)``: the document of type ``physics`` and the
    accepted mesh as ``solve_thermoelastic3d`` and the support checks read them."""
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    if doc.sole_physics()[1].get("type") != physics:
        raise DocumentError(f"{name} takes a {physics} document", path="physics", code="E-CONTRACT")
    if mesh3d_hexahedra.wanted(doc.si):
        raise DocumentError(f"{name} takes a mesh of tetrahedra; simcase.run meshes and solves a document with "
                            'mesh.element_type "hexahedron"', path="mesh.element_type", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh)
    return doc, mesh, route, built


def thermoelastic3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.thermoelastic3d`` document holds on a
    mesh, by support key in document order: ``("x", "y", "z")`` for a fixed support, the face normal
    (such as ``("x",)``) for a roller. ``mesh`` is ``build_thermal3d_mesh``'s result for the document,
    or that mesh read back by ``mesh3d_from_arrays``. A support that selects no face, or a roller that
    is not one plane face normal to x, y or z, is refused as ``run`` refuses it. The rigid-motion check
    is ``check_thermoelastic3d_supports``'s."""
    doc, mesh, _route, built = _accepted(document, mesh, "thermoelastic3d_supports")
    _fixed, _by_key, axes = support_inputs(doc, mesh, built)      # refuses as run does
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_thermoelastic3d_supports(document, mesh) -> None:
    """Refuse a ``mechanics.thermoelastic3d`` document on a mesh as ``run`` refuses it before the solve, for
    the mesh's size and the supports: a mesh over the size bound (``E-MESH-COUNT``), everything
    ``thermoelastic3d_supports`` refuses, and supports that leave a body free to move or turn
    (``E-CONTRACT`` at ``physics.<name>.supports``). ``run`` refuses one more thing before the solve, a
    body whose temperature nothing sets; this check does not. Nothing is solved."""
    doc, mesh, _route, built = _accepted(document, mesh, "check_thermoelastic3d_supports")
    check_size(mesh)
    fixed, _by_key, _axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, _route)


def load_scale(mesh, temperature, mech) -> float:
    """The size of the nodal forces of the thermal load: max over tetrahedra of 3K alpha |T - T0| V^(2/3)
    (3K = E / (1 - 2 nu); T the tetrahedron's mean), with the largest component of |C alpha| for 3K alpha when the
    stiffness is a tensor. galerkin's applied_force holds only body force and traction, which this kind has
    none of."""
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)

    def per_tet(key):
        return np.array([mech[key][n] for n in names], dtype=float)[regions]
    tets = np.asarray(mesh.tets)
    x = np.asarray(mesh.nodes, dtype=float)[tets]
    volume = np.abs(np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))) / 6
    rise = np.abs(np.asarray(temperature, dtype=float)[tets].mean(axis=1) - mech["stress_free_temperature"])
    if "elasticity_tensor" in mech:
        size = np.array([np.max(np.abs(mech["elasticity_tensor"][n] @ mech["linear_expansion_coefficient"][n]))
                         for n in names])[regions]
        return float(np.max(size * rise * volume ** (2 / 3), initial=0.0))
    bulk = per_tet("youngs_modulus") / (1 - 2 * per_tet("poisson_ratio"))
    return float(np.max(bulk * np.abs(per_tet("linear_expansion_coefficient")) * rise * volume ** (2 / 3), initial=0.0))


def rounding_summary(solids) -> dict:
    """How far rounding can still have moved the displacement and the strain, the largest of ``solids`` and relative
    (galerkin's ``relative_rounding_estimate`` and ``relative_strain_rounding_estimate``); ``checked`` is false, and
    the numbers null, when a solve made no estimate (an iterated solve on linear tetrahedra)."""
    values = [(s.relative_rounding_estimate, s.relative_strain_rounding_estimate) for s in solids]
    if not values or any(v is None for pair in values for v in pair):
        return {"checked": False, "relative_displacement_estimate": None, "relative_strain_estimate": None}
    displacement, strain = (max(column) for column in zip(*values))
    return {"checked": True, "relative_displacement_estimate": displacement, "relative_strain_estimate": strain}


def rounding_lines(summary) -> list:
    """The line of a printed report when ``rounding_summary`` holds no estimate; none when it holds one."""
    return [] if summary["checked"] else [
        "rounding: not checked; a body much longer than it is thick can be wrong without a sign of it"]


def warn_rounding(doc, where, size, at, advice) -> None:
    """``W-ROUNDING-UNCERTAIN`` at the path ``where``."""
    _small_strain.add(doc, "W-ROUNDING-UNCERTAIN", where, (
        f"rounding can still have moved the result by {size:.1e} of itself {at}, more than {ROUNDING_WARNED:g}: {advice}"))


def _left_over(sizes, *names) -> dict:
    """galerkin's ``rounding_correction`` with a name for each size."""
    return {f"relative_{name}": float(size) for name, size in zip(names, sizes)}


def free_residual_ratio(solid, fixed, scale) -> float:
    """max |residual force| over the free components / the thermal load's scale (0 when nothing is loaded
    and nothing is out of balance)."""
    residual = np.abs(np.asarray(solid.residual_force, dtype=float))
    held = np.array(list(fixed), dtype=int).reshape(-1, 2)
    residual[held[:, 0], held[:, 1]] = 0.0
    worst = float(residual.max(initial=0.0))
    return worst / scale if scale > 0 else (0.0 if worst == 0 else np.inf)


def _check_solved(name, solid, fixed, scale):
    """The backstop after the elastic solve: a free residual within ``RESIDUAL_TOLERANCE`` of the load (u and
    sigma are finite by then). The supports have passed the rigid-motion rule, so a larger residual means an
    ill-conditioned system, not a free motion: E-CONTRACT at ``physics.<name>``, naming what a user can
    change."""
    ratio = free_residual_ratio(solid, fixed, scale)
    if ratio > RESIDUAL_TOLERANCE:
        _refuse(f"physics.{name}: the elastic system is too ill-conditioned to solve accurately (free residual "
                f"{ratio:.3g} of the load); the supports hold the body. A part much longer than it is thick, or "
                "very thin layers, cause this: make the part shorter or thicker, or its layers thicker.",
                f"physics.{name}")


def check_size(mesh, bound=None, quadratic=None, comp=None):
    """Refuse, before any solve and on every route, a mesh whose elastic system has more displacement
    unknowns than ``bound`` (``MAXIMUM_UNKNOWNS`` when not given; ``MAXIMUM_UNKNOWNS_P2`` with
    ``quadratic``, whose unknowns are three per ten-node dof)."""
    if quadratic is not None:
        bound = MAXIMUM_UNKNOWNS_P2 if bound is None else bound
        n = int(quadratic.num_nodes)
        if 3 * n > bound:
            _refuse(f"mesh.element_size: {n:,} ten-node dofs × 3 = {3 * n:,} displacement unknowns at "
                    f"element_order 2; the limit is {bound:,}. Use a larger mesh.element_size or element_order 1; "
                    "the elastic solve's memory and time grow quickly with size and depend on shape.",
                    "mesh.element_size", "E-MESH-COUNT")
        return
    bound = MAXIMUM_UNKNOWNS if bound is None else bound
    n = int(mesh.num_nodes)
    if 3 * n > bound:
        _refuse(f"mesh.element_size: {n:,} nodes × 3 = {3 * n:,} displacement unknowns; the limit is "
                f"{bound:,}. Use a larger mesh.element_size; the elastic solve's memory and time grow "
                "quickly with size and depend on shape." + (
                    " Or solve it on hexahedra (mesh.element_type \"hexahedron\", element_order 2): a part that bends needs "
                    "far fewer of them."
                    if comp is not None and mesh3d_hexahedra.fits(comp) else ""), "mesh.element_size", "E-MESH-COUNT")


def _modes_bound():
    """``mechanics.modes3d`` factors, so its bound is the factored one (and never above the static bound)."""
    return min(MAXIMUM_UNKNOWNS, MAXIMUM_FACTORED_UNKNOWNS)


def direct_fallback(mesh) -> bool:
    """Whether the static elastic solve of this mesh may factor: at most ``MAXIMUM_FACTORED_UNKNOWNS``
    displacement unknowns. Above it the solve is galerkin's iteration alone (``direct_fallback=False``)."""
    return 3 * int(mesh.num_nodes) <= MAXIMUM_FACTORED_UNKNOWNS


def _another_preconditioner(doc) -> str:
    """What a refusal of an unsolved mesh adds for a ``doc`` of a kind that takes ``preconditioner`` and has not asked for "amg"."""
    if doc is None:
        return ""
    name, p = doc.sole_physics()
    return "" if p.get("preconditioner") == "amg" else (
        f' Or set physics.{name}.preconditioner to "amg", which solves many of them (it needs galerkin[amg]).')


def _refuse_unsolved(mesh, exc, doc=None):
    """The refusal of a mesh above ``MAXIMUM_FACTORED_UNKNOWNS`` whose system the iteration did not solve:
    the size bound's code and path, because the remedy is the same."""
    n = int(mesh.num_nodes)
    raise DocumentError(
        f"mesh.element_size: {n:,} nodes × 3 = {3 * n:,} displacement unknowns are above "
        f"{MAXIMUM_FACTORED_UNKNOWNS:,}, where the elastic system is solved by iteration alone, and the iteration "
        "did not solve this model. Use a larger mesh.element_size; very thin or soft layers, and parts far from "
        "every support, make the iteration slow." + _another_preconditioner(doc), path="mesh.element_size",
        code="E-MESH-COUNT") from exc


def _refuse_unsolved_p2(quadratic, exc, doc=None):
    """``_refuse_unsolved`` at element_order 2, counted in ten-node dofs."""
    n = int(quadratic.num_nodes)
    raise DocumentError(
        f"mesh.element_size: {n:,} ten-node dofs × 3 = {3 * n:,} displacement unknowns at element_order 2 are "
        f"above {MAXIMUM_FACTORED_UNKNOWNS_P2:,}, where the elastic system is solved by iteration alone, and the "
        "iteration did not solve this model. Use a larger mesh.element_size or element_order 1; very thin or soft "
        "layers, and parts far from every support, make the iteration slow." + _another_preconditioner(doc),
        path="mesh.element_size",
        code="E-MESH-COUNT") from exc


def heat_inputs_p2(doc, mesh, built, quadratic, heat_kwargs):
    """The P1 heat keyword arguments ``heat_kwargs`` (``heat_inputs``) at element_order 2: each
    ``prescribed_temperature`` name fixes every ten-node dof of its faces (vertices and edge nodes) at its
    temperature, read from the P1 inputs, which have already refused two names that fix a shared node at
    different temperatures."""
    fixed = heat_kwargs["prescribed_temperature"]
    dofs = {}
    for key, faces in t3.prescribed_faces(doc, mesh, built).items():
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        value = fixed[int(faces[0, 0])]
        for dof in np.unique(lift_faces(quadratic, faces)).tolist():
            dofs.setdefault(dof, value)
    return {**heat_kwargs, "prescribed_temperature": dict(sorted(dofs.items())), "element_order": 2}


@mesh3d_locking.reported
def _solve(doc, mesh, route, built, t_mesh, verbose, temperature=None, force=None):
    """``temperature``: the node temperature in K that a coupling carried here (``simcase.multiphysics``). With it no heat
    is solved: the elastic solve takes it as it takes the temperature of its own heat solve."""
    from galerkin.thermal3d import solve_steady_heat_3d
    name, _p = doc.sole_physics()
    how = preconditioned(doc)
    if temperature is not None:
        if element_order(doc) == 2:
            from . import coupled_structure_p2
            return coupled_structure_p2.solve(doc, mesh, route, built, t_mesh, verbose, temperature, how, force)
        return _solve_given(doc, mesh, route, built, t_mesh, verbose, np.asarray(temperature, dtype=float), how, force)
    if element_order(doc) == 2:
        return _solve_p2(doc, mesh, route, built, t_mesh, verbose)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))   # as the 3D heat kinds: I-THIN-LAYER too
    t0 = time.perf_counter()
    check_size(mesh, comp=doc.component)
    fixed, supports, axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, route)
    heat_mesh, heat_kwargs, by_key = heat_inputs(doc, mesh, built)
    check_anchors(doc, heat_mesh, route, heat_kwargs)
    mech_kwargs = mechanics_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        heat = solve_steady_heat_3d(heat_mesh, **heat_kwargs, **how)
    except ValueError as exc:               # every solver refusal reaches run coded, its sentence kept
        raise DocumentError(f"physics.{name}: the steady heat solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    from . import convection_corner, heat_contact, source_resolution
    heat_contact.Watch(heat_mesh, t3.prescribed_faces(doc, mesh, built), heat.thermal_conductivity, heat_kwargs).steady(doc, heat, how)
    source_resolution.flag(doc, heat_mesh, heat_kwargs, heat.temperature)    # the checks of thermal.steady3d, unchanged
    convection_corner.flag(doc, heat_mesh, heat_kwargs, heat.temperature)
    if not np.isfinite(heat.temperature).all():
        _refuse(f"physics.{name}: the steady temperature is not finite; check the heat flux, sources and convection",
                f"physics.{name}", "E-DOMAIN")
    coldest = float(np.min(heat.temperature))
    if coldest < 0:                        # the elastic solve takes absolute temperature
        _refuse(f"physics.{name}: the steady temperature falls to {coldest:.6g} K, below 0 K; check the heat flux, "
                "sources and convection", f"physics.{name}", "E-DOMAIN")
    from . import heat_resolution3d                  # the stress comes from this temperature
    entry, checking = doc.si["physics"][name], time.perf_counter()
    heat_resolution3d.flag(doc, heat_mesh, heat_kwargs, heat.temperature, lambda: t3.prescribed_faces(doc, mesh, built),
                           dict(entry.get("prescribed_temperature") or {}), entry.get("check_resolution", True))
    t0 += time.perf_counter() - checking             # the solve time leaves the check out, as thermal.steady3d's does
    solid, t_solve = _elastic(doc, mesh, fixed, mech_kwargs, heat.temperature, how, t0)
    result = Mechanics3DRunResult(doc, mesh, heat, solid, route, heat_kwargs, by_key, supports,
                                  {"mesh": t_mesh, "solve": t_solve}, built, axes)
    i = result.maximum_displacement_node
    from .thermal import hottest_lines, in_celsius, source_lines
    printed = [doc.summary(),
               f"temperature: {heat.temperature.min():.12g} K to {heat.temperature.max():.12g} K" + in_celsius(doc, heat.temperature),
               *hottest_lines(doc, result.hottest_by_region()),
               *source_lines(mesh, mesh.tets, heat_kwargs.get("heat_source_density")),
               f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}; "
               f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa",
               *rounding_lines(rounding_summary([solid])),
               *solver_lines(solver_report(doc, solid))]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _solve_given(doc, mesh, route, built, t_mesh, verbose, temperature, how, force=None):
    """The elastic solve of an entry at the node temperature a coupling gave it: the steps of ``_solve`` without its heat.
    ``force``: the force of a fluid on it (``fluid_load3d.NodeVectors``) that another coupling gave."""
    name = doc.sole_physics()[0]
    if temperature.shape != (mesh.num_nodes,):
        _refuse(f"physics.{name}: the coupled temperature has {temperature.shape} values for {mesh.num_nodes} nodes",
                f"physics.{name}")
    whole = built.whole if isinstance(built, SolidPart) else (mesh, route, built)      # the mesher's notes are of its mesh
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, *whole))
    t0 = time.perf_counter()
    check_size(mesh, comp=doc.component)
    fixed, supports, axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, route)
    mech_kwargs = mechanics_inputs(doc, mesh, fixed)
    load = None if force is None else fluid_load3d.load(mesh, force, float(
        doc.si["physics"][name].get(fluid_load3d.LEVEL, 0.0)), INTERFACE)
    if load is not None:
        mech_kwargs["traction"] = load.traction
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    coldest = float(np.min(temperature))   # finite: a coupling's field holds no other number
    if coldest < 0:                        # the elastic solve takes absolute temperature
        _refuse(f"physics.{name}: the coupled temperature falls to {coldest:.6g} K, below 0 K; check the physics that "
                "gives it", f"physics.{name}", "E-DOMAIN")
    solid, t_solve = _elastic(doc, mesh, fixed, mech_kwargs, temperature, how, t0, instead=None)
    result = CoupledThermoelastic3DRunResult(doc, mesh, temperature, solid, route, supports,
                                             {"mesh": t_mesh, "solve": t_solve}, built, axes)
    if load is not None:
        _small_strain.note_stretching(doc, mesh, solid.displacement, mech_kwargs, direct_fallback=direct_fallback(mesh))
        result.fluid_load = load.summary(fluid_load3d.check_deformation(doc, name, mesh, load, solid.displacement))
    i = result.maximum_displacement_node
    from .thermal import hottest_lines, in_celsius, log_lines_03
    printed = [doc.summary(),
               f"temperature (coupled): {temperature.min():.12g} K to {temperature.max():.12g} K" + in_celsius(doc, temperature),
               *hottest_lines(doc, result.hottest_by_region()),
               *([] if load is None else [load.line()]),
               f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}; "
               f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa",
               *rounding_lines(rounding_summary([solid])),
               *solver_lines(solver_report(doc, solid))]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _elastic(doc, mesh, fixed, mech_kwargs, temperature, how, t0, instead="element_order 2"):
    """``(elastic solution, seconds since t0)`` at a node ``temperature``, with the refusals and the notes of the elastic
    solve of a ``mechanics.thermoelastic3d`` run. ``instead``: what ``W-P1-LOCKING`` names beside smaller elements; None
    for an entry with a coupled temperature, which takes four-node tetrahedra only."""
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    name, _p = doc.sole_physics()
    nonfinite = (f"physics.{name}: the thermal strain or the elastic solve is not finite; check "
                 "linear_expansion_coefficient, youngs_modulus and the temperatures")
    with np.errstate(over="ignore", invalid="ignore"):     # refused before galerkin overflows and warns
        strain = load_scale(mesh, temperature, mech_kwargs)
    if not np.isfinite(strain):
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    try:
        solid = solve_thermoelasticity_3d(mesh, temperature=temperature, direct_fallback=direct_fallback(mesh),
                                          **mech_kwargs, **how)
    except ValueError as exc:
        if "direct_fallback is off" in str(exc):
            _refuse_unsolved(mesh, exc, doc)
        if "nonfinite" in str(exc) or "floating-point range" in str(exc):
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
        raise DocumentError(f"physics.{name}: the elastic solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    with np.errstate(over="ignore", invalid="ignore"):
        finite = (np.isfinite(np.asarray(solid.displacement)).all() and np.isfinite(np.asarray(solid.stress)).all()
                  and np.isfinite(np.asarray(solid.strain)).all() and np.isfinite(von_mises(np.asarray(solid.stress))).all()
                  and np.isfinite(np.asarray(solid.reaction_force)).all())
    if not finite:
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    loaded = "traction" in mech_kwargs                 # the force of a fluid: judged as mechanics.elasticity3d judges a load
    _check_solved(name, solid, fixed, max(load_scale(mesh, temperature, mech_kwargs), _load_scale(mesh, solid) if loaded else 0.0))
    _stiff_cells.note(doc, mesh, solid, mech_kwargs, "mesh.element_size", instead,
                      scale=0.0 if loaded else _stiff_cells.thermal_stress(mech_kwargs, temperature))
    _small_strain.note_cells(doc, mesh.nodes, mesh.tets, solid.displacement)
    _thermal_buckling.note(doc, mesh, solid.stress, mech_kwargs, temperature)
    return solid, t_solve


def _elastic_p2(doc, mesh, quadratic, fixed, mech_kwargs, temperature, at_vertices, how):
    """The elastic solution on the ten-node mesh ``quadratic`` of ``mesh`` at the ``temperature`` of every ten-node dof, with the
    refusals and the notes of a run at element_order 2; ``at_vertices`` are the temperatures of the mesh's own nodes."""
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    name = doc.sole_physics()[0]
    nonfinite = (f"physics.{name}: the thermal strain or the elastic solve is not finite; check "
                 "linear_expansion_coefficient, youngs_modulus and the temperatures")
    with np.errstate(over="ignore", invalid="ignore"):
        strain = load_scale(mesh, at_vertices, mech_kwargs)
    if not np.isfinite(strain):
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    try:
        solid = solve_thermoelasticity_3d(quadratic, temperature=temperature,
                                          direct_fallback=3 * quadratic.num_nodes <= MAXIMUM_FACTORED_UNKNOWNS_P2,
                                          **mech_kwargs, **how)
    except ValueError as exc:
        if "direct_fallback is off" in str(exc):
            _refuse_unsolved_p2(quadratic, exc, doc)
        if "nonfinite" in str(exc) or "floating-point range" in str(exc):
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
        raise DocumentError(f"physics.{name}: the elastic solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    with np.errstate(over="ignore", invalid="ignore"):
        finite = (np.isfinite(np.asarray(solid.displacement)).all() and np.isfinite(np.asarray(solid.stress)).all()
                  and np.isfinite(np.asarray(solid.strain)).all() and np.isfinite(von_mises(np.asarray(solid.stress))).all()
                  and np.isfinite(np.asarray(solid.reaction_force)).all())
    if not finite:
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    scale = load_scale(mesh, at_vertices, mech_kwargs)
    _check_solved(name, solid, fixed, max(scale, _load_scale(mesh, solid)) if "traction" in mech_kwargs else scale)
    _small_strain.note_cells(doc, mesh.nodes, mesh.tets, solid.displacement)
    _thermal_buckling.note(doc, mesh, solid.stress, mech_kwargs, temperature)
    return solid


@mesh3d_locking.reported
def _solve_p2(doc, mesh, route, built, t_mesh, verbose):
    """``_solve`` at element_order 2: one ``QuadraticMesh3D`` of the mesh for the heat and the solid; the fixed
    temperatures and the supports hold every ten-node dof of their faces; the solid takes the temperature of
    every dof."""
    from galerkin import QuadraticMesh3D
    from galerkin.thermal3d import solve_steady_heat_3d
    name, _p = doc.sole_physics()
    how = preconditioned(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = QuadraticMesh3D(mesh)
    check_size(mesh, quadratic=quadratic)
    linear_fixed, _supports, _axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, linear_fixed, route)          # the rank is that of the vertex pairs
    fixed, supports, axes = support_inputs(doc, mesh, built, quadratic)
    mesh3d_locking.warn(doc, quadratic, fixed, THIN_PLATE)
    heat_mesh, heat_kwargs, by_key = heat_inputs(doc, mesh, built)
    check_anchors(doc, heat_mesh, route, heat_kwargs)
    linear_kwargs, heat_kwargs = heat_kwargs, heat_inputs_p2(doc, mesh, built, quadratic, heat_kwargs)
    mech_kwargs = mechanics_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        heat = solve_steady_heat_3d(heat_mesh, **heat_kwargs, **how)
    except ValueError as exc:
        raise DocumentError(f"physics.{name}: the steady heat solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    if not np.array_equal(heat.quadratic_mesh.nodes, quadratic.nodes):
        raise RuntimeError("the heat solve's ten-node space differs from the solid's")
    temperature = np.asarray(heat.full_temperature)
    from . import convection_corner, heat_contact
    watch = heat_contact.Watch(heat_mesh, t3.prescribed_faces(doc, mesh, built), heat.thermal_conductivity, linear_kwargs)
    if watch:                                          # a contact can be opened with linear elements only: both solves it compares are of those
        watch.steady(doc, solve_steady_heat_3d(heat_mesh, **linear_kwargs, **how), how)
    convection_corner.flag(doc, heat_mesh, heat_kwargs, temperature, midpoint=convection_corner.midpoints(
        quadratic.edges, mesh.num_nodes, temperature))
    if not np.isfinite(temperature).all():
        _refuse(f"physics.{name}: the steady temperature is not finite; check the heat flux, sources and convection",
                f"physics.{name}", "E-DOMAIN")
    coldest = float(np.min(temperature))
    if coldest < 0:
        _refuse(f"physics.{name}: the steady temperature falls to {coldest:.6g} K, below 0 K; check the heat flux, "
                "sources and convection", f"physics.{name}", "E-DOMAIN")
    solid = _elastic_p2(doc, mesh, quadratic, fixed, mech_kwargs, temperature, heat.temperature, how)
    t_solve = time.perf_counter() - t0
    result = Mechanics3DP2RunResult(doc, mesh, heat, solid, route, heat_kwargs, by_key, supports,
                                    {"mesh": t_mesh, "solve": t_solve}, built, axes, quadratic)
    i = result.maximum_displacement_node
    from .thermal import hottest_lines, in_celsius, source_lines
    printed = [doc.summary(),
               f"element_order 2: {quadratic.num_nodes} ten-node dofs",
               f"temperature: {temperature.min():.12g} K to {temperature.max():.12g} K" + in_celsius(doc, temperature),
               *hottest_lines(doc, result.hottest_by_region()),
               *source_lines(mesh, mesh.tets, heat_kwargs.get("heat_source_density")),
               f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}; "
               f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa",
               *rounding_lines(rounding_summary([solid])),
               *solver_lines(solver_report(doc, solid))]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class _Cells:
    """How a result names, counts and saves its elements: tetrahedra here, hexahedra in ``mechanics_hexahedra3d``."""

    cells = "tetrahedra"

    def cell_count(self) -> int:
        return int(self.mesh.num_tets)

    def cell_arrays(self) -> dict:
        quadratic = getattr(self, "quadratic", None)
        return {"tetrahedra": np.asarray((self.mesh if quadratic is None else quadratic).tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}


class _SolidResult(_Cells):
    """What the two 3D mechanics results share: the elastic fields, the per-support reactions, the
    mechanical summary keys and the saved files. ``self.solid`` is galerkin's ``Elasticity3DResult``."""

    @property
    def displacement(self):
        return self.solid.displacement

    @property
    def stress(self):
        return self.solid.stress

    @property
    def strain(self):
        return self.solid.strain

    @property
    def reaction_force(self):
        return self.solid.reaction_force

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    @property
    def maximum_displacement_node(self) -> int:
        return int(np.argmax(np.linalg.norm(self.solid.displacement, axis=1)))

    @property
    def maximum_displacement(self) -> float:
        return float(np.linalg.norm(self.solid.displacement, axis=1).max())   # the same |u| that picks the node

    def reaction_force_by_support(self) -> dict:
        """N: the reaction force vector of each support, in document order (``support_forces``)."""
        if getattr(self, "_support_forces", None) is None:
            self._support_forces = self._support_shares(None)
        return {key: force.copy() for key, force in self._support_forces.items()}

    def reaction_moment_by_support(self) -> dict:
        """``{support: (moment (3,) in N m, the point (3,) in m it is about)}``: the moment that the support's own traction has
        about the centroid of its faces (``support_moments``)."""
        centres = self._support_centres()
        return {key: (moment, centres[key]) for key, moment in
                support_moments(self._support_shares, self._support_points(), centres).items()}

    def _support_axes(self):
        return self.axes if self.axes is not None else support_inputs(self.doc, self.mesh, self.built)[2]

    def _support_mesh(self):
        """The mesh whose faces carry the supports."""
        return self.mesh

    def _support_points(self):
        return self._support_mesh().nodes

    def _support_centres(self) -> dict:
        mesh = self._support_mesh()
        return {key: face_centre(mesh.nodes, thermal3d_natural.selection_faces(self.doc, mesh, self.built, key))
                for key in self._support_axes()}

    def _support_shares(self, weight) -> dict:
        axes = self._support_axes()
        faces = {key: thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, key) for key in axes}
        return support_forces(self.mesh.nodes, faces, axes, self.solid.reaction_force, weight)

    def _solid_summary(self, result, arrays):
        """The mechanical summary keys, in order, added to ``result``."""
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        i = self.maximum_displacement_node
        result["maximum_displacement"] = vo(self.maximum_displacement, "maximum_displacement")
        result["maximum_displacement_node"] = i
        result["maximum_displacement_position"] = ta(self.node_coordinates[i], "position")
        vm = self.von_mises_stress
        result["maximum_von_mises_stress_by_region"] = {
            r: vo(float(vm[self.mesh.regions == j].max(initial=0.0)), "maximum_von_mises_stress")
            for j, r in enumerate(self.mesh.region_names)}
        result["reaction_force_by_support"] = {key: ta(v, "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        result["reaction_moment_by_support"] = {key: {"moment": ta(moment, "reaction_moment"), "about": ta(about, "position")}
                                                for key, (moment, about) in self.reaction_moment_by_support().items()}
        solid_reaction = np.asarray(self.solid.reaction_force)
        free = np.ones((len(self.node_coordinates), 3), dtype=bool)
        free[arrays["prescribed_node_ids"], arrays["prescribed_components"]] = False
        if getattr(self, "model", None) is not None:             # there residual_force is what the connections carry
            free[self.model.touched] = False
        residual = np.asarray(self.solid.residual_force)
        result["reaction_force"] = ta(solid_reaction.sum(axis=0), "reaction_force")
        result["force_imbalance"] = ta((np.asarray(self.solid.applied_force) + solid_reaction).sum(axis=0),
                                       "force_imbalance")
        result["maximum_residual_force"] = vo(float(np.abs(residual[free]).max(initial=0.0)),
                                              "maximum_residual_force")
        result["rounding"] = rounding_summary([self.solid])

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as the 2D kinds write them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete mechanics result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all() and key not in getattr(
                            self, "unbounded_arrays", ()):
                        raise ValueError(f"mechanics raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            for name, data in getattr(self, "point_files", dict)().items():
                owned.write(name, lambda f, data=data: f.write(data))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


class Mechanics3DRunResult(_SolidResult):
    """The result of a ``mechanics.thermoelastic3d`` run: the mesh (``galerkin.Mesh3D``, metres), the heat
    solution (``SteadyHeat3DResult``), the elastic solution (``Elasticity3DResult``) and the route."""

    result_format = RESULT_FORMAT_03
    #: how ``heat_rates_by_boundary`` reads a name that shares an edge with another (``heat_rates_by_name``)
    heat_rate_rule = t3.HEAT_RATE_RULE
    field_layout = FIELD_LAYOUT_03

    fields = FIELDS

    def __init__(self, doc, mesh, heat, solid, route, heat_inputs_, by_key, supports, timings, built=None,
                 axes=None):
        self.doc = doc
        self.mesh = mesh
        self.heat = heat
        self.solid = solid
        self.route = route
        self.heat_inputs = heat_inputs_
        self.by_key = by_key
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        self.von_mises_stress = von_mises(solid.stress)
        self.log = []

    @property
    def temperature(self):
        return self.heat.temperature

    @property
    def conductivity(self):
        return self.heat.thermal_conductivity

    def heat_rates_by_boundary(self) -> dict:
        """W per ``prescribed_temperature`` key, as ``thermal.steady3d``'s (``thermal3d.heat_rates_by_name``)."""
        if getattr(self, "_heat_rates", None) is None:
            self._heat_rates = t3.fixed_heat_rates(self.doc, self.mesh, self.built, self.by_key,
                                                   self.heat.reaction_heat_rate)
        return dict(self._heat_rates)

    def _optional(self, name):
        a = getattr(self.heat, name)
        return np.zeros(self.mesh.num_nodes) if a is None else np.asarray(a, dtype=float)

    def arrays(self) -> dict:
        fixed = self.heat_inputs["prescribed_temperature"]
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                **self.cell_arrays(),
                "temperature": np.asarray(self.heat.temperature, dtype=float),
                "heat_flux": np.asarray(self.heat.heat_flux, dtype=float),
                "generated_heat_rate": np.asarray(self.heat.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(self.heat.reaction_heat_rate, dtype=float),
                "residual_heat_rate": np.asarray(self.heat.residual_heat_rate, dtype=float),
                "outward_prescribed_heat_rate": self._optional("outward_prescribed_heat_rate"),
                "outward_convective_heat_rate": self._optional("outward_convective_heat_rate"),
                "thermal_prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float),
                "displacement": np.asarray(self.solid.displacement, dtype=float),
                "strain": np.asarray(self.solid.strain, dtype=float),
                "stress": np.asarray(self.solid.stress, dtype=float),
                "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                "applied_force": np.asarray(self.solid.applied_force, dtype=float),
                "reaction_force": np.asarray(self.solid.reaction_force, dtype=float),
                "residual_force": np.asarray(self.solid.residual_force, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def hottest_by_region(self) -> dict:
        from .thermal import hottest_by_region
        cells = getattr(self, "hexahedra", None) if self.cells == "hexahedra" else self.tetrahedra
        return hottest_by_region(self.temperature, cells, self.mesh.regions, self.mesh.region_names)

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "components": self.fields[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        heat = self.heat
        load = np.asarray(heat.generated_heat_rate)
        reaction = np.asarray(heat.reaction_heat_rate)
        out_p, out_c = arrays["outward_prescribed_heat_rate"], arrays["outward_convective_heat_rate"]
        source_heat = float(load.sum())
        outward_reaction = -float(reaction.sum())
        outward = outward_reaction + float(out_p.sum()) + float(out_c.sum())
        scale = max(float(np.abs(load).sum() + np.abs(reaction).sum() + np.abs(out_p).sum() + np.abs(out_c).sum()),
                    np.finfo(float).tiny)
        lowest, highest = anisotropic3d.principal_range(self.conductivity)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], self.cells: int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "reaction_sign": REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), self.cells: self.cell_count(),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["stress_free_temperature"] = vo(p["stress_free_temperature"], "stress_free_temperature")
        source = p.get("heat_source_density")
        if isinstance(source, dict):
            result["heat_source_density"] = {r: vo(v, "heat_source_density") for r, v in source.items()}
        elif source is not None:
            result["heat_source_density"] = vo(source, "heat_source_density")
        result["prescribed_temperature"] = {t: vo(v, "prescribed_temperature")
                                            for t, v in (p.get("prescribed_temperature") or {}).items()}
        result["inward_heat_flux"] = {t: vo(v, "inward_heat_flux") for t, v in (p.get("inward_heat_flux") or {}).items()}
        result["convection"] = {t: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                    "heat_transfer_coefficient"),
                                    "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                for t, c in (p.get("convection") or {}).items()}
        result["supports"] = dict(p["supports"])
        result.update(anisotropic3d.summary_entries(
            doc, table, anisotropic3d.directional_regions(doc, table, "thermal_conductivity")))
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if "preconditioner" in p:
            result["solver"] = solver_report(doc, self.solid)
        result["thermal_prescribed_nodes"] = len(arrays["thermal_prescribed_node_ids"])
        result["prescribed_dofs"] = len(arrays["prescribed_components"])
        result["reaction_heat_rate_by_boundary"] = {key: vo(v, "reaction_heat_rate")
                                                    for key, v in self.heat_rates_by_boundary().items()}
        result["minimum_thermal_conductivity"] = vo(lowest, "minimum_thermal_conductivity")
        result["maximum_thermal_conductivity"] = vo(highest, "maximum_thermal_conductivity")
        result["minimum_temperature"] = vo(heat.temperature.min(), "minimum_temperature")
        result["maximum_temperature"] = vo(heat.temperature.max(), "maximum_temperature")
        result["maximum_temperature_by_region"] = {r: vo(v, "maximum_temperature") for r, v in self.hottest_by_region().items()}
        result["generated_heat_rate"] = vo(source_heat, "generated_heat_rate")
        result["outward_reaction_heat_rate"] = vo(outward_reaction, "outward_reaction_heat_rate")
        result["outward_prescribed_heat_rate"] = vo(float(out_p.sum()), "outward_prescribed_heat_rate")
        result["outward_convective_heat_rate"] = vo(float(out_c.sum()), "outward_convective_heat_rate")
        result["heat_rate_imbalance"] = vo(outward - source_heat, "heat_rate_imbalance")
        result["relative_conservation_residual"] = vo(abs(outward - source_heat) / scale,
                                                      "relative_conservation_residual")
        self._solid_summary(result, arrays)
        results_common.dumps_summary(result)            # finite JSON only
        return result

class CoupledThermoelastic3DRunResult(_SolidResult):
    """The result of a ``mechanics.thermoelastic3d`` entry of a multiphysics document whose node temperature a coupling
    gave: the mesh (``galerkin.Mesh3D``, metres), that temperature (K), the elastic solution (``Elasticity3DResult``) and
    the route. No heat was solved, so it holds no array and no key of a heat solve."""

    result_format = RESULT_FORMAT_COUPLED
    field_layout = FIELD_LAYOUT_COUPLED
    #: the arrays of ``Mechanics3DRunResult`` that no heat solve makes, in its order
    fields = {key: FIELDS[key] for key in (
        "node_coordinates", "tetrahedra", "tetrahedron_regions", "temperature", "displacement", "strain", "stress",
        "von_mises_stress", "applied_force", "reaction_force", "residual_force", "prescribed_node_ids",
        "prescribed_components")}

    def __init__(self, doc, mesh, temperature, solid, route, supports, timings, built=None, axes=None):
        self.doc = doc
        self.mesh = mesh
        self.temperature = temperature
        self.solid = solid
        self.route = route
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        #: ``fluid_load3d.Load.summary`` where a coupling gave the force of a fluid
        self.fluid_load = None
        self.von_mises_stress = von_mises(solid.stress)
        self.log = []

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                **self.cell_arrays(),
                "temperature": np.asarray(self.temperature, dtype=float),
                "displacement": np.asarray(self.solid.displacement, dtype=float),
                "strain": np.asarray(self.solid.strain, dtype=float),
                "stress": np.asarray(self.solid.stress, dtype=float),
                "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                "applied_force": np.asarray(self.solid.applied_force, dtype=float),
                "reaction_force": np.asarray(self.solid.reaction_force, dtype=float),
                "residual_force": np.asarray(self.solid.residual_force, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def hottest_by_region(self) -> dict:
        from .thermal import hottest_by_region
        return hottest_by_region(self.temperature, self.tetrahedra, self.mesh.regions, self.mesh.region_names)

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "components": self.fields[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], self.cells: int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "reaction_sign": REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), self.cells: self.cell_count(),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["stress_free_temperature"] = vo(p["stress_free_temperature"], "stress_free_temperature")
        result["supports"] = dict(p["supports"])
        result.update(anisotropic3d.summary_entries(doc, table))
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if "preconditioner" in p:
            result["solver"] = solver_report(doc, self.solid)
        result["prescribed_dofs"] = len(arrays["prescribed_components"])
        result["minimum_temperature"] = vo(float(np.min(self.temperature)), "minimum_temperature")
        result["maximum_temperature"] = vo(float(np.max(self.temperature)), "maximum_temperature")
        result["maximum_temperature_by_region"] = {r: vo(v, "maximum_temperature")
                                                   for r, v in self.hottest_by_region().items()}
        if self.fluid_load is not None:
            result["fluid_load"] = self.fluid_load
        self._solid_summary(result, arrays)
        results_common.dumps_summary(result)            # finite JSON only
        return result


class Mechanics3DP2RunResult(Mechanics3DRunResult):
    """A ``mechanics.thermoelastic3d`` run at element_order 2. ``quadratic`` is the ``galerkin.QuadraticMesh3D``
    both solves use; the node arrays (``node_coordinates``, ``temperature``, the heat rates, ``displacement``
    and the forces) hold every ten-node dof (the mesh nodes, then one node per edge), ``tetrahedra`` is
    (T, 10), and ``heat`` is galerkin's ``QuadraticSteadyHeat3DResult``. The per-support forces and the
    per-name heat rates read the ten-node reaction by the six-node rule (``support_forces_p2``,
    ``thermal3d.heat_rates_by_name_p2``)."""

    field_layout = FIELD_LAYOUT_P2

    def __init__(self, doc, mesh, heat, solid, route, heat_inputs_, by_key, supports, timings, built, axes,
                 quadratic):
        super().__init__(doc, mesh, heat, solid, route, heat_inputs_, by_key, supports, timings, built, axes)
        self.quadratic = quadratic

    @property
    def node_coordinates(self):
        return self.quadratic.nodes

    @property
    def tetrahedra(self):
        return self.quadratic.tets

    @property
    def temperature(self):
        return self.heat.full_temperature

    def _faces(self, keys):
        return {key: lift_faces(self.quadratic, thermal3d_natural.selection_faces(self.doc, self.mesh, self.built,
                                                                                    key)) for key in keys}

    def _support_points(self):
        return self.quadratic.nodes

    def _support_shares(self, weight) -> dict:
        return support_forces_p2(self.quadratic.nodes, self._faces(self.axes), self.axes, self.solid.reaction_force, weight)

    def heat_rates_by_boundary(self) -> dict:
        if getattr(self, "_heat_rates", None) is None:
            faces = {key: lift_faces(self.quadratic, f) for key, f in
                     t3.prescribed_faces(self.doc, self.mesh, self.built).items()}
            self._heat_rates = t3.heat_rates_by_name_p2(self.quadratic.nodes, faces,
                                                        self.heat.full_reaction_heat_rate)
        return dict(self._heat_rates)

    def _optional(self, name):
        a = getattr(self.heat, "full_" + name)
        return np.zeros(self.quadratic.num_nodes) if a is None else np.asarray(a, dtype=float)

    def arrays(self) -> dict:
        out = super().arrays()
        fixed = self.heat_inputs["prescribed_temperature"]
        heat = self.heat
        out.update({"node_coordinates": np.asarray(self.quadratic.nodes, dtype=float),
                    "tetrahedra": np.asarray(self.quadratic.tets, dtype=np.int64),
                    "temperature": np.asarray(heat.full_temperature, dtype=float),
                    "generated_heat_rate": np.asarray(heat.full_generated_heat_rate, dtype=float),
                    "reaction_heat_rate": np.asarray(heat.full_reaction_heat_rate, dtype=float),
                    "residual_heat_rate": np.asarray(heat.full_residual_heat_rate, dtype=float),
                    "thermal_prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                    "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float)})
        return out

    def summary(self) -> dict:
        result = super().summary()
        result["element_order"] = 2
        result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        temperature = np.asarray(self.heat.full_temperature)
        from . import results_common
        result["minimum_temperature"] = results_common.value_object(temperature.min(), "minimum_temperature")
        result["maximum_temperature"] = results_common.value_object(temperature.max(), "maximum_temperature")
        results_common.dumps_summary(result)
        return result


def summary_mechanics3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = mesh_route_text(doc)
    where = f"physics.{name}"
    if coupled_temperature(doc):
        return "\n".join([
            f'{doc.si["name"]} (openphysics 0.3)',
            f"  physics {name}: thermal stress at a coupled temperature, on a 3d component",
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}",
            f"  stress_free_temperature {_authored(doc, f'{where}.stress_free_temperature')}",
            f"  supports {dict(p.get('supports') or {})}; other exterior faces traction free",
            *(fluid_load3d.text_lines(doc, p, _authored(doc, f"{where}.{fluid_load3d.LEVEL}") if fluid_load3d.LEVEL in p else None)
              if fluid_load3d.coupled(doc) else
              ["  solid regions only: the fluid is left out and its pressure does not load the solid"]
              if left_out_materials(doc) else []),
            *anisotropic3d.text_lines(doc),
            *(["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else []),
            f"  result: {RESULT_FORMAT_COUPLED}; layout: {FIELD_LAYOUT_COUPLED_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_COUPLED}"])
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: steady heat, then thermal stress, on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  stress_free_temperature {_authored(doc, f'{where}.stress_free_temperature')}"]
    temperatures = {t: _authored(doc, f"{where}.prescribed_temperature.{t}")
                    for t in (p.get("prescribed_temperature") or {})}
    out.append(f"  prescribed_temperature {temperatures}; inward_heat_flux on {sorted(p.get('inward_heat_flux') or {})}"
               f"; convection on {sorted(p.get('convection') or {})}; other exterior faces insulated")
    out.append(f"  supports {dict(p.get('supports') or {})}; other exterior faces traction free")
    source = p.get("heat_source_density")
    out.append("  no heat_source_density" if source is None else "  heat_source_density given")
    out += anisotropic3d.conductivity_lines(doc) + anisotropic3d.text_lines(doc)
    out.append(f"  result: {RESULT_FORMAT_03}; layout: {field_layout_text(doc, 'thermoelastic3d', FIELD_LAYOUT_03)}")
    return "\n".join(out)


class SolidPart:
    """Stands for the mesher's result of a mesh whose fluid regions were cut away: ``named_faces`` holds the faces of each
    support name on the solid part (``thermal3d_natural.selection_faces``) and ``whole`` the mesh it was cut from, with
    its route and its own mesher's result."""

    def __init__(self, named_faces, whole):
        self.named_faces = named_faces
        self.whole = whole


def cut_part(state, keys, surrounded, no_face):
    """``state`` (``thermal3d.CoupledSolid``) cut to the regions whose material the entry does not leave out: the mesh of
    the structure, or of the conductors, whose nodes, tetrahedra and regions are compared exactly with those of the other
    end of its coupling. ``keys`` are the entry's boundary names, which hold faces of the part; ``surrounded(regions)``
    refuses a body without an outer face, ``no_face(key)`` a name without a face of the part."""
    from galerkin.conjugate_heat3d import region_submesh_3d
    doc, whole, left = state.view, state.mesh, left_out_materials(state.view)
    table = t3._region_materials(doc, whole)
    solids = [r for r in whole.region_names if table[r] not in left]
    part = region_submesh_3d(whole, solids, INTERFACE)
    chosen = np.isin(np.asarray(whole.regions), [list(whole.region_names).index(r) for r in solids])
    renumber = np.full(whole.num_nodes, -1)
    renumber[np.unique(np.asarray(whole.tets)[chosen])] = np.arange(part.num_nodes)
    # an outer face is the part's when a tetrahedron of it holds it, not when its three nodes are on the part
    outer = thermal3d_natural.face_keys(part.outward_boundary_faces())
    outer -= thermal3d_natural.face_keys(part.tagged_faces.get(INTERFACE, np.zeros((0, 3), dtype=int)))
    labels, of_tet = t3.bodies(part)
    reached = set(labels[np.array(sorted(outer), dtype=int).reshape(-1, 3)].ravel().tolist())
    for body in np.unique(of_tet).tolist():
        if body not in reached:
            surrounded([part.region_names[i] for i in np.unique(np.asarray(part.regions)[of_tet == body])])
    named = {}
    for key in keys:
        faces = renumber[thermal3d_natural.selection_faces(doc, whole, state.built, key)].reshape(-1, 3)
        named[key] = faces[[tuple(f) in outer for f in np.sort(faces, axis=1).tolist()]]
        if not len(named[key]):
            no_face(key)
    cut = t3.CoupledSolid(doc, part, state.route, SolidPart(named, (whole, state.route, state.built)), state.mesh_time)
    cut.solid_regions = tuple(part.region_names)
    return cut


def _solid_part(state, name):
    """``state`` cut to its solid regions."""
    return cut_part(state, state.view.si["physics"][name]["supports"], lambda regions: _surrounded(f"physics.{name}", regions),
                    lambda key: _no_solid_face(f"physics.{name}.supports.{key}", key))


def _coupling_prepare(doc, name):
    state = t3.prepare_coupled(doc.views[name])
    return _solid_part(state, name) if left_out_materials(state.view) else state


def _coupling_solve(state, inputs, verbose):
    """The view's solve: at the coupled node temperature when one comes in, else as a single run solves it."""
    doc = state.document()
    preconditioned(doc)
    field = inputs.get("temperature")
    if field is None and coupled_temperature(doc):
        _refuse(f"physics.{doc.sole_physics()[0]}: the coupled temperature input is required",
                f"physics.{doc.sole_physics()[0]}")
    if field is not None and element_order(doc) != 2:       # at order 2 the field may carry the edge midpoints too
        field = field.values
    return _solve(doc, state.mesh, state.route, state.built, state.mesh_time, verbose,
                  temperature=field, force=inputs.get(fluid_load3d.PORT)), {}


def _coupling_before(state):
    """The refusals of ``_solve`` that the mesh decides, in its order."""
    doc, mesh, built = state.document(), state.mesh, state.built
    preconditioned(doc)
    if element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        check_size(mesh, quadratic=QuadraticMesh3D(mesh))
    else:
        check_size(mesh, comp=doc.component)
    fixed = support_inputs(doc, mesh, built)[0]
    check_rigid_motions(doc, mesh, fixed, state.route)
    if not coupled_temperature(doc):
        heat_mesh, heat_kwargs, _by_key = heat_inputs(doc, mesh, built)
        check_anchors(doc, heat_mesh, state.route, heat_kwargs)
    mechanics_inputs(doc, mesh, fixed)


def _coupling():
    """``mechanics.thermoelastic3d`` in a multiphysics document: it takes a node temperature and, with it, the force of a fluid,
    and couples no output."""
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, outputs=frozenset(), solid_part=True,
                        before=_coupling_before)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=38,
    validate=validate_mechanics3d, run=run_mechanics3d, summary=summary_mechanics3d,
    result_types=(Mechanics3DRunResult, CoupledThermoelastic3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.thermoelastic3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True, coupling=_coupling()))


# ============================================================================= mechanics.elasticity3d

ELASTIC = "mechanics.elasticity3d"
ELASTIC_KIND = "mechanics3d"
RESULT_FORMAT_ELASTIC = "mechanics.elasticity3d-result-v1"
FIELD_LAYOUT_ELASTIC = "elasticity3d-p1-node-tet-regions-v1"
ELASTIC_KEYS = ("youngs_modulus", "poisson_ratio")
LOAD_KEYS = ("traction", "gauge_pressure")
_ELASTIC_BOUNDARY_KEYS = (("supports", "A support"), ("traction", "A load"), ("gauge_pressure", "Pressure"))
#: the arrays of an elasticity3d result: the mechanical arrays of FIELDS
ELASTIC_FIELDS = {k: v for k, v in FIELDS.items() if k in (
    "node_coordinates", "tetrahedra", "tetrahedron_regions", "displacement", "strain", "stress", "von_mises_stress",
    "applied_force", "reaction_force", "residual_force", "prescribed_node_ids", "prescribed_components")}
#: with bolts or connections only
ELASTIC_FIELDS["bond_force"] = ("bond_force", "nodes", ["x", "y", "z"])


#: what a thin plate on long ten-node tetrahedra is better solved as (``W-P2-THIN-PLATE``)
THIN_PLATE = "solve it as a shell (mechanics.shell3d)"
#: what a bent body of boxes and slab layers is better solved on (``mesh3d_hexahedra.fits``)
ON_HEXAHEDRA = ('hexahedra (mesh.element_type "hexahedron", element_order 2; one cell across the thickness is enough for '
                "displacements, frequencies and corner_stress, the stress saved as cell means needs six)")


def _unlocked(doc):
    """What a document on linear tetrahedra is better solved with, as ``_stiff_cells.note`` names it; None: smaller elements only."""
    p = doc.sole_physics()[1]
    if connected.uses(p):
        if p["type"] == MODES:
            return "element_order 2"
        return "ten-node tetrahedra in Python (galerkin's solve_connected_elasticity_3d on a QuadraticMesh3D)"
    if mesh_file.is_file(doc.component):
        return "ten-node tetrahedra in Python (galerkin's solve_elasticity_3d on a QuadraticMesh3D)"
    if mesh3d_hexahedra.fits(doc.component):
        return ON_HEXAHEDRA
    return "mechanics.plasticity3d with element_order 2 and a yield_stress that is not reached"


def _slots_elastic():
    p = "physics.*{" + ELASTIC + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{ELASTIC} has no heat; use mechanics.thermoelastic3d"
    from_materials = f"{ELASTIC} takes it from materials.<m>"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [ELASTIC], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           {"pattern": f"{p}.preconditioner", "kind": "enum", "values": list(PRECONDITIONERS)},
           *anisotropic3d.physics_slots(p),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           refused("prescribed_displacement", component_support_refusal(ELASTIC)),
           refused("gravitational_acceleration", "gravity needs mass_density, which this release does not read; "
                   "give the weight as body_force_density (such as [\"0 N/m^3\", \"0 N/m^3\", \"-77000 N/m^3\"])"),
           refused("force", "point loads are not supported; give a traction on a boundary, or a force on a link "
                   "(connections.links)"),
           *connected.slots(p, static=True),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("plane", f"{ELASTIC} solves the 3d body; plane is a 2D key")]
    out += [refused(key, from_materials) for key in ELASTIC_KEYS]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature",
                                               "inward_heat_flux", "convection", "heat_source_density",
                                               "linear_expansion_coefficient")]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {ELASTIC: list(ELASTIC_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one static solve"}]
    return tuple(out)


def _refuse_03_elastic(tree):
    """A mechanics.elasticity3d, .modes3d, .buckling3d, .harmonic3d or .transient3d document has a version 1
    block with one ``3d`` component."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    entry = next(iter(physics.values()), None) if isinstance(physics, dict) and physics else None
    kind = (entry.get("type") if isinstance(entry, dict)
            and entry.get("type") in (MODES, BUCKLING, HARMONIC, TRANSIENT, VIBRO)
            else ELASTIC)
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of "
                "dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{kind} takes a 3d component; 2d regions take mechanics.elasticity2d" if kind == ELASTIC
                else f"{kind} takes a 3d component")
    return thermal_halves(physics, BUCKLING) if kind == BUCKLING else None


def thermal_halves(physics, kind):
    """The refusal of a tree that gives one half of a thermal prestress, or None: ``stress_free_temperature`` and a
    heat key come together. ``kind`` is the type's name."""
    (name, entry), = physics.items()
    heat = [key for key in BUCKLING_HEAT_KEYS if entry.get(key) not in (None, {}, [])]
    if "stress_free_temperature" in entry and not heat:
        return (f"physics.{name}.stress_free_temperature",
                f"physics.{name}.stress_free_temperature: {kind}: a thermal prestress needs a temperature "
                "field besides stress_free_temperature; give "
                "prescribed_temperature, inward_heat_flux, convection or heat_source_density", "E-CONTRACT")
    if heat and "stress_free_temperature" not in entry:
        return (f"physics.{name}.{heat[0]}",
                f"physics.{name}.{heat[0]}: {kind}: {heat[0]} gives a thermal prestress, which needs "
                "stress_free_temperature (the "
                "temperature at which the body is free of thermal strain)", "E-KEY-MISSING")
    return None


def _vector3(value, path, key):
    """A global [x, y, z] vector (a traction or the body force): exactly three entries."""
    if len(value) != 3:
        _refuse(f"{path}: {key} is a global [x, y, z] vector of three entries" + (
            "; for a normal load on a plane face use gauge_pressure" if key == "traction" else ""), path,
            "E-VALUE-FORM")
    return [float(v) for v in value]


def validate_elasticity3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{ELASTIC} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh and not mesh_file.is_file(doc.component):
        _refuse(f'mesh.element_size: required by {ELASTIC} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {ELASTIC} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    mesh3d_hexahedra.validate(doc, ELASTIC)
    plan = t3._plan(doc)
    comp = doc.component
    check_materials(doc, plan, ELASTIC_KEYS, ELASTIC)
    anisotropic3d.check_axes(doc, plan, path, expansion=False)
    connected.validate(doc, plan, comp, p, path, _check_name)
    if not p.get("supports") and not connected.holds(p):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for key, need in _ELASTIC_BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        _vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    named = [k for key in ("supports",) + LOAD_KEYS for k in p.get(key) or {}] + connected.link_boundaries(p)
    support_notes(doc, plan, comp, named, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {ELASTIC} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {ELASTIC} is headless; plots=true is not supported", "results.plots")
    from . import solid_mesh_check
    solid_mesh_check.validate(doc)


def _outward_signs(mesh, faces, axis):
    """+1 or -1 per triangle: the sign along ``axis`` of its outward normal, read from the tetrahedron that
    owns it (the side its fourth node is not on)."""
    tets = np.asarray(mesh.tets)
    x = np.asarray(mesh.nodes, dtype=float)
    keys = np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]], axis=2)
    opposite = tets[:, [3, 2, 1, 0]]
    lookup = {tuple(k): int(o) for k, o in zip(keys.reshape(-1, 3).tolist(), opposite.reshape(-1).tolist())}
    signs = []
    for tri in np.sort(np.asarray(faces), axis=1).tolist():
        inside = x[lookup[tuple(tri)], axis] - x[tri[0], axis]
        signs.append(-1.0 if inside > 0 else 1.0)
    return np.array(signs)


def refuse_held_loads(path, faces_of, traction, axes, support_faces):
    """Refuse a load with a nonzero component on faces of a support that holds that component: it would move nothing. A corner triangle whose
    nodes lie on two or three held sides is no face of a support and keeps its load. ``faces_of``, ``traction``: {(kind, name): (F, 3) faces},
    {(kind, name): [x, y, z]}; ``axes``: {support: the components it holds}; ``support_faces``: {support: its face keys}."""
    for (kind, key), faces in faces_of.items():
        own = thermal3d_natural.face_keys(faces)
        for c in range(3):
            owner = next((k for k, comps in axes.items() if c in comps and own & support_faces[k]), None)
            if traction[(kind, key)][c] != 0 and owner is not None:
                _refuse(f"{path}.{kind}.{key}: loads the {'xyz'[c]} component of a face whose {'xyz'[c]} "
                        f"displacement support {owner!r} holds", f"{path}.{kind}.{key}")


def _load_inputs(doc, mesh, built, axes):
    """``(traction {tag: [x, y, z] Pa}, the mesh the tags are on)``: a traction as given, a gauge pressure p on
    a plane face normal to axis a as the constant traction -p s e_a (s the outward sign along a). A name that
    is not a face tag of the mesh is added as a tag of a shallow copy (the nodes and tetrahedra are shared).
    Refused: a pressure on a face that is not one plane normal to x, y or z; two load names sharing a mesh
    triangle; a load with a nonzero component on faces of a support that holds it (``axes``: {support: its components})."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    extra, traction, faces_of = {}, {}, {}
    for key, vector in (p.get("traction") or {}).items():
        faces_of[("traction", key)] = thermal3d_natural.selection_faces(doc, mesh, built, key)
        traction[("traction", key)] = np.array([float(v) for v in vector])
    for key, value in (p.get("gauge_pressure") or {}).items():
        where = f"{path}.gauge_pressure.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        axis = plane_axis(mesh, faces) if len(faces) else None
        signs = _outward_signs(mesh, faces, axis) if axis is not None else np.zeros(0)
        if axis is None or not (np.all(signs == signs[0])):
            _refuse(f"{where}: a pressure needs one plane face normal to x, y or z; {key} is not one (give a "
                    "traction)", where)
        t = np.zeros(3)
        t[axis] = -float(value) * signs[0]
        faces_of[("gauge_pressure", key)] = faces
        traction[("gauge_pressure", key)] = t
    for (kind, key), faces in faces_of.items():
        if not len(faces):
            _refuse("selects no mesh face", f"{path}.{kind}.{key}", "E-SELECTION-UNKNOWN")
    sets = {k: thermal3d_natural.face_keys(f) for k, f in faces_of.items()}
    loaded = list(faces_of)
    for i, a in enumerate(loaded):
        for b in loaded[i + 1:]:
            if sets[a] & sets[b]:
                _refuse(f"{path}: {a[1]!r} and {b[1]!r} share mesh faces and both carry a traction or gauge "
                        "pressure; give that face one entry", path)
    support_faces = {key: thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, key))
                     for key in axes}
    refuse_held_loads(path, faces_of, traction, axes, support_faces)
    out = {}
    for (kind, key), t in traction.items():
        tag = _tag(doc, mesh, built, key, extra)
        out[tag] = [float(v) for v in t]
    return dict(sorted(out.items())), with_face_tags(mesh, extra)


def with_face_tags(mesh, extra):
    """``mesh`` itself when ``extra`` ({tag: faces}) is empty; otherwise a shallow copy (the nodes and tetrahedra
    are shared) with those tags, each face taken out of the tag that held it (``_retagged``)."""
    if not extra:
        return mesh
    out = copy.copy(mesh)
    out.tagged_faces = _retagged(mesh.tagged_faces, extra)
    out.boundary = {tag: np.unique(faces) for tag, faces in out.tagged_faces.items()}
    return out


def _retagged(tagged, extra):
    """The face tags with each selection of ``extra`` ({tag: faces}) taken out of the tags it overlaps and
    added as its own tag: galerkin tags every exterior face exactly once. A tag left with no face is dropped."""
    taken = set().union(*(thermal3d_natural.face_keys(f) for f in extra.values()))
    out = {}
    for tag, faces in tagged.items():
        faces = np.asarray(faces, dtype=int).reshape(-1, 3)
        keep = np.array([tuple(sorted(f)) not in taken for f in faces.tolist()], dtype=bool)
        if keep.any():
            out[tag] = faces[keep]
    return {**out, **{tag: np.asarray(f, dtype=int).reshape(-1, 3) for tag, f in extra.items()}}


def _held(pairs):
    return {c for _n, c in pairs}


def _load_scale(mesh, solid) -> float:
    """The size of the nodal forces the load sets up inside the body: max over tetrahedra of max |sigma_ij|
    V^(2/3), a stress times an element area, the mechanical counterpart of ``load_scale``. In bending the
    internal forces exceed the applied nodal forces by about length / thickness, so the applied force is not
    the scale (ME8). 0 when nothing is loaded."""
    stress = np.abs(np.asarray(solid.stress, dtype=float)).max(axis=(1, 2), initial=0.0)
    volume = np.abs(np.asarray(mesh.volumes(), dtype=float))
    return float(np.max(stress * volume ** (2 / 3), initial=0.0))


def elastic_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_elasticity_3d`` besides the loads."""
    name, p = next(iter(doc.si["physics"].items()))
    table = t3._region_materials(doc, mesh)
    body = p.get("body_force_density")
    return {**anisotropic3d.elastic_kwargs(doc, table),
            "prescribed_displacement": fixed,
            "body_force_density": None if body is None else [float(v) for v in body]}


def run_elasticity3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    if mesh3d_hexahedra.wanted(doc.si):
        from .mechanics_hexahedra3d import solve_elastic
        return solve_elastic(doc, verbose)
    preconditioned(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_elastic(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_elasticity3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.elasticity3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for
    the document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for
    bit, with no mesh time. A mesh of the other route, and
    one of another body than the component's, is refused (``thermal3d._accept``)."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_elasticity3d", ELASTIC)
    return _solve_elastic(doc, mesh, route, built, 0.0, verbose)


def elasticity3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.elasticity3d`` document holds on a mesh, by
    support key in document order, as ``thermoelastic3d_supports`` gives them."""
    doc, mesh, _route, built = _accepted(document, mesh, "elasticity3d_supports", ELASTIC)
    _fixed, _by_key, axes = support_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_elasticity3d(document, mesh) -> None:
    """Refuse a ``mechanics.elasticity3d`` document on a mesh as ``run`` refuses it before the solve: a mesh
    over the size bound (``E-MESH-COUNT``), everything ``elasticity3d_supports`` refuses, supports that leave
    a body free to move or turn, and the load rules on the mesh. Nothing is solved. With ``connections``, or while a
    bolt is tightened, only the solver counts the free motions: such a refusal comes from ``run``."""
    doc, mesh, route, built = _accepted(document, mesh, "check_elasticity3d", ELASTIC)
    check_size(mesh)
    fixed, _by_key, axes = support_inputs(doc, mesh, built)
    _check_held(doc, mesh, fixed, route)
    traction, load_mesh = _load_inputs(doc, mesh, built, axes)
    _connect(doc, mesh, built, axes, traction, load_mesh)


def _check_held(doc, mesh, fixed, route):
    """``check_rigid_motions``, unless connections may hold what the supports do not: the engine counts those."""
    if not doc.sole_physics()[1].get("connections"):
        check_rigid_motions(doc, mesh, fixed, route)


def _connect(doc, mesh, built, axes, traction=None, load_mesh=None, quadratic=None):
    """The ``mechanics_connections3d.Model`` of a document with bolts or connections, else None. The joints are checked.
    ``quadratic``: ``quadratic_space`` of the mesh."""
    connected.check_joints(doc.sole_physics()[1], mesh, f"physics.{doc.sole_physics()[0]}")
    if not connected.uses(doc.sole_physics()[1]):
        return None
    return connected.model(doc, mesh, built, axes, traction, mesh if load_mesh is None else load_mesh,
                           _modes_bound(), check_size, quadratic)


@mesh3d_locking.reported
def _solve_elastic(doc, mesh, route, built, t_mesh, verbose, direct=None):
    """``direct``: whether the solve may factorise, None for the kind's own rule."""
    from galerkin.elasticity3d import solve_elasticity_3d
    name, p = next(iter(doc.si["physics"].items()))
    how = preconditioned(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    check_size(mesh, comp=doc.component)
    fixed, supports, axes = support_inputs(doc, mesh, built)
    _check_held(doc, mesh, fixed, route)
    traction, load_mesh = _load_inputs(doc, mesh, built, axes)
    model = _connect(doc, mesh, built, axes, traction, load_mesh)
    kwargs = elastic_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"physics.{name}: the elastic solve is not finite; check youngs_modulus, the traction, the "
                 "gauge_pressure and the body_force_density")
    tightened, solve_mesh, tied = None, mesh, fixed
    seen = []                                       # what note_cells reports: the solve asks before the check that this makes needless

    def is_small(moved):
        seen.append(_small_strain.large(mesh.nodes, mesh.tets, moved))
        return seen[0] is None
    try:
        if model is None:
            solid = solve_elasticity_3d(load_mesh, traction=traction or None,
                                        direct_fallback=direct_fallback(mesh) if direct is None else direct,
                                        estimate_large_deflection=_small_strain.judged(kwargs) and is_small, **kwargs, **how)
        else:
            tightened, solid = connected.solve_static(doc, model, kwargs, nonfinite)
            supports, solve_mesh = model.by_key, model.mesh
            tied = [*model.fixed, *((n, c) for n in model.touched.tolist() for c in range(3))]
    except DocumentError:
        raise
    except ValueError as exc:
        if "direct_fallback is off" in str(exc):
            _refuse_unsolved(mesh, exc, doc)
        if "nonfinite" in str(exc) or "floating-point range" in str(exc):
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
        raise DocumentError(f"physics.{name}: the elastic solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    with np.errstate(over="ignore", invalid="ignore"):
        finite = (np.isfinite(np.asarray(solid.displacement)).all() and np.isfinite(np.asarray(solid.stress)).all()
                  and np.isfinite(np.asarray(solid.strain)).all() and np.isfinite(von_mises(np.asarray(solid.stress))).all()
                  and np.isfinite(np.asarray(solid.reaction_force)).all()
                  and np.isfinite(np.asarray(solid.applied_force)).all())
    if not finite:
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    asked = solid.large_deflection if model is None else None           # the solve with bolts or links knows no such estimate
    if asked is not None and asked.second_solve:
        t_solve -= asked.wall_time                         # reported by itself
    _check_solved(name, solid, tied, _load_scale(solve_mesh, solid))
    if model is None:                               # neither plasticity3d nor the hexahedra take an orthotropic material
        _stiff_cells.note(doc, solve_mesh, solid, kwargs, mesh_file.WHERE if mesh_file.is_file(doc.component) else "mesh.element_size",
                          "second-order tetrahedra in Python (galerkin's QuadraticMesh3D)" if "elasticity_tensor" in kwargs else
                          _unlocked(doc))
    else:
        connected.note_stiffness(doc, model, kwargs, tightened, solid, _unlocked(doc))
    if not seen:
        _small_strain.note_cells(doc, solve_mesh.nodes, solve_mesh.tets, solid.displacement)
    elif seen[0] is not None:
        _small_strain.note(doc, *seen[0])
    checked = (_small_strain.note_stretching(doc, mesh, solid.displacement, kwargs, found=asked, direct_fallback=direct_fallback(mesh))
               if model is None else _small_strain.note_connected(doc, model, kwargs, tightened, solid))
    held = connected.support_faces(doc, mesh, built, axes, model) if p.get("joints") else []
    joints = connected.joint_states(p, load_mesh, solid, held, traction) if model is None else (
        connected.joint_states(p, solve_mesh, solid, held, model.traction, model.touched, tightened))
    clamped = [] if model is None else connected.clamped_states(p, model, solid, tightened)
    result = Elasticity3DRunResult(doc, mesh, solid, route, supports, {"mesh": t_mesh, "solve": t_solve, **checked}, built,
                                   axes, model, tightened, joints)
    connected.warn(doc, f"physics.{name}", joints, clamped, {} if model is None else connected.pushing(p, solid),
                   loaded=tightened is not solid, scale=0.0 if model is None else connected.force_scale(p, solid))
    i = result.maximum_displacement_node
    printed = [doc.summary(),
               f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}; "
               f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa",
               *solver_lines(solver_report(doc, solid)), *result.connection_lines(),
               *rounding_lines(rounding_summary([solid])), *(_small_strain.note_time(checked) if checked else [])]
    t3._finish(doc, result, printed, verbose, lambda d, m, b, direct: _solve_elastic(d, m, route, b, 0.0, False, direct))
    result.summary()
    return result


class Elasticity3DRunResult(_SolidResult):
    """The result of a ``mechanics.elasticity3d`` run: the mesh (``galerkin.Mesh3D``, metres; without the load
    tags), the elastic solution (``Elasticity3DResult``) and the route.

    With bolts or connections ``solid`` is a ``ConnectedElasticity3DResult`` under the loads and ``tightened``
    the one of the bolts alone (None when no bolt gives an ``axial_force``). With bolts ``mesh`` holds a node on
    each side of their sections; ``bonded_mesh`` is the mesh as it was generated. ``joints`` is
    ``mechanics_connections3d.joint_states``."""

    result_format = RESULT_FORMAT_ELASTIC
    field_layout = FIELD_LAYOUT_ELASTIC
    #: the ``rectangle_mesh_check.FieldCheck`` of ``results.mesh_check``
    mesh_check = None

    fields = ELASTIC_FIELDS

    def __init__(self, doc, mesh, solid, route, supports, timings, built=None, axes=None, model=None, tightened=None,
                 joints=None):
        self.doc = doc
        self.bonded_mesh = mesh
        self.model, self.tightened = model, tightened
        self.mesh = mesh if model is None or model.split is None else model.split.mesh
        self.solid = solid
        self.joints = joints or {}
        self.route = route
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        self.von_mises_stress = von_mises(solid.stress)
        self.log = []

    @property
    def strain_energy(self) -> float:
        """J: 1/2 of the sum over tetrahedra of V sigma : epsilon."""
        vol = np.asarray(self.mesh.volumes(), dtype=float)
        density = np.einsum("tij,tij->t", np.asarray(self.solid.stress), np.asarray(self.solid.strain))
        return 0.5 * float(np.dot(vol, density))

    def _support_mesh(self):
        return self.mesh if self.model is None or self.model.split is None else self.bonded_mesh

    def _support_shares(self, weight) -> dict:
        if self.model is None or self.model.split is None:
            return super()._support_shares(weight)
        faces = {key: thermal3d_natural.selection_faces(self.doc, self.bonded_mesh, self.built, key) for key in self.axes}
        return support_forces(self.bonded_mesh.nodes, faces, self.axes,
                              self.model.split.gather(np.asarray(self.solid.reaction_force).T).T, weight)

    def connection_lines(self) -> list:
        """What a run prints about its bolts and joints."""
        bolts = {} if self.model is None else self.solid.pretension_sections
        return [f"bolt {key}: adjustment {state.adjustment:.12g} m, axial_force {state.axial_force:.12g} N"
                for key, state in bolts.items()] + [
                f"joint {key}: maximum_normal_stress {state['maximum_normal_stress']:.12g} Pa"
                + ("" if state["normal_force"] is None else f", normal_force {state['normal_force']:.12g} N")
                + (" (opens)" if state["opens"] else "") for key, state in self.joints.items()]

    def arrays(self) -> dict:
        more = {} if self.model is None else {"bond_force": np.asarray(self.solid.bond_force, dtype=float)}
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                **self.cell_arrays(),
                "displacement": np.asarray(self.solid.displacement, dtype=float),
                "strain": np.asarray(self.solid.strain, dtype=float),
                "stress": np.asarray(self.solid.stress, dtype=float),
                "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                "applied_force": np.asarray(self.solid.applied_force, dtype=float),
                "reaction_force": np.asarray(self.solid.reaction_force, dtype=float),
                "residual_force": np.asarray(self.solid.residual_force, dtype=float), **more,
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "components": self.fields[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": ELASTIC,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing_of(self.timings)),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], self.cells: int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "reaction_sign": REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), self.cells: self.cell_count(),
                           "boundary_tags": sorted(self.bonded_mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["supports"] = dict(p.get("supports") or {})
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        result["traction"] = {t: ta(v, "traction") for t, v in (p.get("traction") or {}).items()}
        result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        body = p.get("body_force_density")
        result["body_force_density"] = None if body is None else ta(body, "body_force_density")
        result.update(anisotropic3d.summary_entries(doc, table))
        if "preconditioner" in p:
            result["solver"] = solver_report(doc, self.solid)
        self._solid_summary(result, arrays)
        result["applied_force"] = ta(np.asarray(self.solid.applied_force).sum(axis=0), "applied_force")
        result["strain_energy"] = vo(self.strain_energy, "strain_energy")
        if self.mesh_check is not None:
            result["mesh_check"] = self.mesh_check.summary()
        if self.model is not None:
            result["force_imbalance"] = ta(connected.external_force(p, self.solid), "force_imbalance")
        result.update(connected.summary_entries(p, self.tightened, self.solid, self.joints))
        results_common.dumps_summary(result)
        return result


def summary_elasticity3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    where = f"physics.{name}"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: static stress under loads, on a 3d component",
           t3.component_line(doc, mesh_route_text),
           f"  supports {dict(p.get('supports') or {})}"]
    traction = {t: _authored(doc, f"{where}.traction.{t}") for t in (p.get("traction") or {})}
    pressure = {t: _authored(doc, f"{where}.gauge_pressure.{t}") for t in (p.get("gauge_pressure") or {})}
    loads = []
    if traction:
        loads.append(f"traction {traction}")
    if pressure:
        loads.append(f"gauge_pressure {pressure}")
    out.append("  " + ("; ".join(loads) if loads else "no surface load") + "; other exterior faces traction free")
    body = p.get("body_force_density")
    out.append("  no body_force_density" if body is None
               else f"  body_force_density {_authored(doc, where + '.body_force_density')}")
    out += anisotropic3d.text_lines(doc)
    out += connected.text_lines(doc)
    out.append(f"  result: {RESULT_FORMAT_ELASTIC}; layout: {field_layout_text(doc, 'elasticity3d', FIELD_LAYOUT_ELASTIC)}")
    return "\n".join(out)


# ============================================================================= mechanics.modes3d

MODES = "mechanics.modes3d"
RESULT_FORMAT_MODES = "mechanics.modes3d-result-v1"
FIELD_LAYOUT_MODES = "modes3d-p1-node-regions-v1"
#: element_order 2: node arrays over every ten-node dof, ``tetrahedra`` (T, 10)
FIELD_LAYOUT_MODES_P2 = "modes3d-p2-node-regions-v1"
MODES_KEYS = ("youngs_modulus", "poisson_ratio", "mass_density")
#: the largest mode_count: ARPACK's (2k + 1) n workspace and the k n shapes stay near 0.25 GB at the size bound
MAXIMUM_MODES = 100
#: two consecutive frequencies within this fraction of the higher are reported as a close pair
CLOSE_PAIR = 1e-4
NO_LOADS = f"{MODES} takes no loads; an eigenfrequency study does not use them and does not model prestress"
MODES_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "frequency": ("frequency", "modes", None),
    "mass_normalized_displacement": ("mass_normalized_displacement", "modes_nodes", ["x", "y", "z"]),
    "relative_residual": ("relative_residual", "modes", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _slots_modes():
    p = "physics.*{" + MODES + "}"

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{MODES} has no heat; use mechanics.thermoelastic3d"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [MODES], "required": True},
           *held_component_slots(p),
           {"pattern": f"{p}.mode_count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"],
            "required": True},
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           *connected.slots(p, static=False),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("plane", f"{MODES} solves the 3d body; plane is a 2D key"),
           refused("material_axes", anisotropic3d.axes_refusal(MODES))]
    out += [refused(key, NO_LOADS) for key in ("traction", "gauge_pressure", "body_force_density", "force",
                                                "gravitational_acceleration")]
    out += [refused(key, f"{MODES} takes it from materials.<m>") for key in MODES_KEYS]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature",
                                               "inward_heat_flux", "convection", "heat_source_density",
                                               "linear_expansion_coefficient")]
    return out


def _slots_mechanics3d():
    """The rows of both types of the kind: each type's physics rows, and one set of overrides whose
    ``materials.*`` row reads each type's material keys."""
    elastic = list(_slots_elastic())
    overrides = [row for row in elastic if row["kind"] == "override"]
    for row in overrides:
        if row["pattern"] == "materials.*":
            row["reads"] = {**row["reads"], MODES: list(MODES_KEYS),
                            BUCKLING: list(BUCKLING_KEYS + BUCKLING_THERMAL_MATERIAL_KEYS),
                            HARMONIC: list(HARMONIC_KEYS),
                            TRANSIENT: list(TRANSIENT_KEYS + fatigue_life.MATERIAL_KEYS),
                            VIBRO: list(dict.fromkeys(SOLID_KEYS + FLUID_KEYS))}
    return tuple([row for row in elastic if row["kind"] != "override"] + _slots_modes() + _slots_buckling()
                 + _slots_harmonic() + _slots_transient() + _slots_vibro() + overrides)


def _type(doc):
    return next(iter(doc.si["physics"].values())).get("type") if doc.si is not None else None


def validate_modes3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{MODES} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh and not mesh_file.is_file(doc.component):
        _refuse(f'mesh.element_size: required by {MODES} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {MODES} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    mesh3d_hexahedra.validate(doc, MODES)
    plan = t3._plan(doc)
    comp = doc.component
    check_materials(doc, plan, MODES_KEYS, MODES)
    connected.validate(doc, plan, comp, p, path, _check_name)
    held = [] if connected.holds(p) and not p.get("supports") and not p.get("prescribed_displacement") else (
        check_supports(plan, comp, p, path, MODES))
    held = held + connected.link_boundaries(p)
    count = p["mode_count"]
    if count < 1:            # as em.cavity3d refuses a mode count the search cannot give
        _refuse(f"{path}.mode_count: a search returns at least one mode", f"{path}.mode_count", "E-DOMAIN")
    if count > MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: at most {MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    support_notes(doc, plan, comp, held, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {MODES} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {MODES} is headless; plots=true is not supported", "results.plots")


def _check_mode_count(doc, mesh, fixed, quadratic=None):
    name, p = next(iter(doc.si["physics"].items()))
    free = 3 * int(mesh.num_nodes if quadratic is None else quadratic.num_nodes) - len(fixed)
    count = int(p["mode_count"])
    if count > free:
        where = f"physics.{name}.mode_count"
        _refuse(f"{where}: {count:,} modes asked; the mesh has {free:,} free displacement components", where,
                "E-DOMAIN")


def modes_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_structural_modes_3d``."""
    _name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)

    def by_region(key):
        return {r: float(materials[m][key]) for r, m in table.items()}

    return {"youngs_modulus": by_region("youngs_modulus"), "poisson_ratio": by_region("poisson_ratio"),
            "mass_density": by_region("mass_density"), "prescribed_displacement": fixed,
            "mode_count": int(p["mode_count"])}


def _held_components(doc, mesh, route, built, quadratic):
    """``displacement_inputs`` on the vertices, with the rigid motions checked there; with ``quadratic`` then on every
    ten-node dof of the supports' faces."""
    held = displacement_inputs(doc, mesh, built)
    _check_held(doc, mesh, held[0], route)
    return held if quadratic is None else displacement_inputs(doc, mesh, built, quadratic)


def run_modes3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    if mesh3d_hexahedra.wanted(doc.si):
        from .mechanics_hexahedra3d import solve_modes
        return solve_modes(doc, verbose)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_modes(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_modes3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.modes3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_modes3d", MODES)
    return _solve_modes(doc, mesh, route, built, 0.0, verbose)


def modes3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.modes3d`` document holds on a mesh, as
    ``elasticity3d_supports`` gives them."""
    doc, mesh, _route, built = _accepted(document, mesh, "modes3d_supports", MODES)
    _fixed, _by_key, axes = displacement_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_modes3d(document, mesh) -> None:
    """Refuse a ``mechanics.modes3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bound, the supports, a free motion, and a mode count above the free displacement components."""
    doc, mesh, route, built = _accepted(document, mesh, "check_modes3d", MODES)
    quadratic = quadratic_space(doc, mesh)
    fixed, _by_key, axes = _held_components(doc, mesh, route, built, quadratic)
    _check_mode_count(doc, mesh, fixed, quadratic)
    _connect(doc, mesh, built, axes, quadratic=quadratic)


@mesh3d_locking.reported
def _solve_modes(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.structural_modes3d import solve_structural_modes_3d
    name, p = doc.sole_physics()
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = quadratic_space(doc, mesh)
    fixed, supports, axes = _held_components(doc, mesh, route, built, quadratic)
    _check_mode_count(doc, mesh, fixed, quadratic)
    model = _connect(doc, mesh, built, axes, quadratic=quadratic)
    if quadratic is not None and model is None:  # linear tetrahedra are judged by the solve
        mesh3d_locking.warn(doc, quadratic, fixed, THIN_PLATE)
    kwargs = modes_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"physics.{name}: the eigen solve is not finite; check youngs_modulus and mass_density")
    try:
        if model is None:
            with _stiff_cells.engine_locking(doc, f"physics.{name}.element_order"):
                modes = solve_structural_modes_3d(mesh if quadratic is None else quadratic, **kwargs)
        else:
            from galerkin.structural_connections3d import solve_connected_modes_3d
            with mesh3d_locking.from_solver(doc, _unlocked(doc) if quadratic is None else None), _stiff_cells.engine_locking(doc, "mesh.element_size"):
                modes = solve_connected_modes_3d(model.mesh, **kwargs, **model.kwargs)
    except ValueError as exc:
        if model is not None:
            raise connected.engine_refusal(exc, f"physics.{name}", p, nonfinite) from exc
        if "nonfinite" in str(exc) or "floating-point range" in str(exc):
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
        raise DocumentError(f"physics.{name}: the eigen solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    if not (np.isfinite(modes.frequency).all() and np.isfinite(modes.mass_normalized_displacement).all()):
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    result = Modes3DRunResult(doc, mesh, modes, route, supports, {"mesh": t_mesh, "solve": t_solve}, built, axes,
                              quadratic)
    printed = [doc.summary(), "frequencies " + ", ".join(f"{f:.12g}" for f in modes.frequency) + " Hz"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Modes3DRunResult(_Cells):
    """The result of a ``mechanics.modes3d`` run: the mesh, the modes (``StructuralModes3DResult``) and the
    route."""

    result_format = RESULT_FORMAT_MODES
    save = _SolidResult.save

    fields = MODES_FIELDS

    def __init__(self, doc, mesh, modes, route, supports, timings, built=None, axes=None, quadratic=None):
        self.doc = doc
        self.mesh = mesh
        self.quadratic = quadratic
        self.modes = modes
        self.route = route
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_MODES if self.quadratic is None else FIELD_LAYOUT_MODES_P2

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def frequency(self):
        return self.modes.frequency

    @property
    def mass_normalized_displacement(self):
        return self.modes.mass_normalized_displacement

    @property
    def relative_residual(self):
        return self.modes.relative_residual

    @property
    def mass_total(self) -> float:
        """kg: the sum over tetrahedra of rho V."""
        _name, p = next(iter(self.doc.si["physics"].items()))
        rho = modes_inputs(self.doc, self.mesh, {})["mass_density"]
        density = np.array([rho[r] for r in self.mesh.region_names], dtype=float)[np.asarray(self.mesh.regions)]
        return float(np.dot(density, np.asarray(self.mesh.volumes(), dtype=float)))

    def close_pairs(self) -> list:
        """1-based indices of consecutive modes whose frequencies agree within ``CLOSE_PAIR`` of the higher."""
        f = np.asarray(self.modes.frequency, dtype=float)
        return [[i + 1, i + 2] for i in range(len(f) - 1) if f[i + 1] - f[i] <= CLOSE_PAIR * f[i + 1]]

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
                **self.cell_arrays(),
                "frequency": np.asarray(self.modes.frequency, dtype=float),
                "mass_normalized_displacement": np.asarray(self.modes.mass_normalized_displacement, dtype=float),
                "relative_residual": np.asarray(self.modes.relative_residual, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "components": self.fields[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": MODES,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], self.cells: int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), self.cells: self.cell_count(),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result.update(supports_echo(p))
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["mode_count"] = int(p["mode_count"])
        result["modes"] = [{"index": i + 1, "frequency": vo(float(f), "frequency"),
                            "relative_residual": float(r)}
                           for i, (f, r) in enumerate(zip(self.modes.frequency, self.modes.relative_residual))]
        result["maximum_relative_residual"] = float(np.max(self.modes.relative_residual))
        result["mass_total"] = {"value": self.mass_total, "unit": "kg"}
        result["close_pairs"] = self.close_pairs()
        if p.get("connections"):
            result["connections"] = connected.echo(p)
        results_common.dumps_summary(result)
        return result


def summary_modes3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the lowest {p['mode_count']} natural frequencies of a supported 3d component",
        t3.component_line(doc, mesh_route_text),
        f"  {supports_words(p)}; other exterior faces free",
        *connected.text_lines(doc),
        *(["  element_order 2 (ten-node tetrahedra)"]
          if p.get("element_order") == 2 and not mesh3d_hexahedra.wanted(doc.si) else []),
        f"  result: {RESULT_FORMAT_MODES}; layout: "
        f"{field_layout_text(doc, 'modes3d', FIELD_LAYOUT_MODES_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_MODES)}"])


# ============================================================================= mechanics.buckling3d

BUCKLING = "mechanics.buckling3d"
RESULT_FORMAT_BUCKLING = "mechanics.buckling3d-result-v1"
FIELD_LAYOUT_BUCKLING = "buckling3d-p1-node-regions-v1"
BUCKLING_KEYS = ELASTIC_KEYS
BUCKLING_LOADS = ("traction", "gauge_pressure", "body_force_density")
NO_LOAD = ("a buckling study needs a load: give a traction, a gauge_pressure, a body_force_density or a thermal "
           "prestress (stress_free_temperature with prescribed_temperature, inward_heat_flux, convection or "
           "heat_source_density); each load factor multiplies them all")
#: the keys of a thermal prestress besides stress_free_temperature: the steady heat of mechanics.thermoelastic3d
BUCKLING_HEAT_KEYS = ("prescribed_temperature", "inward_heat_flux", "convection", "heat_source_density")
BUCKLING_THERMAL_MATERIAL_KEYS = ("thermal_conductivity", "linear_expansion_coefficient")
FIELD_LAYOUT_BUCKLING_P2 = "buckling3d-p2-node-regions-v1"
LOAD_FACTOR_SCOPE = ("a load factor multiplies every mechanical load and the temperature rise T - "
                     "stress_free_temperature together")
BUCKLING_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "load_factor": ("load_factor", "modes", None),
    "buckling_displacement": ("buckling_displacement", "modes_nodes", ["x", "y", "z"]),
    "relative_residual": ("relative_residual", "modes", None),
    "temperature": ("temperature", "nodes", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _slots_buckling():
    p = "physics.*{" + BUCKLING + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [BUCKLING], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           {"pattern": f"{p}.mode_count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"],
            "required": True},
           refused("prescribed_displacement", f"{BUCKLING} takes supports: {{boundary: \"fixed\" | \"roller\"}}; "
                   "a buckling support holds its components at zero"),
           refused("gravitational_acceleration", "gravity needs mass_density, which this type does not read; give "
                   "the weight as body_force_density"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("plane", f"{BUCKLING} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{BUCKLING} takes it from materials.<m>") for key in BUCKLING_KEYS + ("mass_density",)]
    out += [q("stress_free_temperature", "stress_free_temperature"),
            obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
            obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
            obj("convection"), obj("convection.*"),
            q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
            q("convection.*.ambient_temperature", "ambient_temperature", required=True),
            q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT")),
            q("heat_source_density.*", "heat_source_density"),
            {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
            refused("linear_expansion_coefficient", f"{BUCKLING} takes linear_expansion_coefficient from "
                    "materials.<m> (a thermal prestress reads it there)"),
            refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body, so "
                    "an outward value is written negated, such as \"-2 W/m^2\")", "E-KEY-UNKNOWN")]
    return out


def validate_buckling3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{BUCKLING} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {BUCKLING} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {BUCKLING} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    check_materials(doc, plan, BUCKLING_KEYS, BUCKLING)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for key, need in _ELASTIC_BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    _validate_loads(p, path)
    thermal = buckling_thermal(doc)
    if not (_mechanical_load(p) or thermal):
        _refuse(f"{path}: {NO_LOAD}", path, "E-KEY-MISSING")
    if thermal:
        _validate_heat_keys(doc, p, path, plan, comp, BUCKLING)
    count = p["mode_count"]
    if count < 1:
        _refuse(f"{path}.mode_count: a search returns at least one mode", f"{path}.mode_count", "E-DOMAIN")
    if count > MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: at most {MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    named = [k for key in ("supports",) + LOAD_KEYS for k in p.get(key) or {}]
    support_notes(doc, plan, comp, named, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {BUCKLING} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {BUCKLING} is headless; plots=true is not supported", "results.plots")


def _mechanical_load(p) -> bool:
    return bool(p.get("traction") or p.get("gauge_pressure") or p.get("body_force_density") is not None)


def _validate_loads(p, path):
    """The tractions, pressures and body force of an entry that need no mesh to check."""
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        _vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")


def buckling_thermal(doc) -> bool:
    """Whether a document of a prestress type gives a thermal prestress (``stress_free_temperature``)."""
    _name, p = next(iter(doc.si["physics"].items()))
    return "stress_free_temperature" in p


def _validate_heat_keys(doc, p, path, plan, comp, kind):
    """The heat checks of ``validate_mechanics3d`` for another type that takes its steady heat keys."""
    from physmat.units import Diagnostic
    check_materials(doc, plan, BUCKLING_THERMAL_MATERIAL_KEYS, kind)
    for key, need in _BOUNDARY_KEYS[:3]:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    prescribed = p.get("prescribed_temperature") or {}
    for natural, label in NATURAL.items():
        for key in p.get(natural) or {}:
            if key in prescribed:
                where = f"{path}.{natural}.{key}"
                _refuse(f"{where}: {key} has a fixed temperature; a {label.lower()} cannot act on a fully "
                        "prescribed-temperature face", where)
    anchored = any(float(c["heat_transfer_coefficient"]) > 0 for c in (p.get("convection") or {}).values())
    if not prescribed and not anchored:
        _refuse(f"{path}.prescribed_temperature: steady heat needs a prescribed temperature on an outer face or a "
                "positive convection coefficient", f"{path}.prescribed_temperature", "E-KEY-MISSING")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        for region in source:
            if region not in plan.regions:
                _refuse(f"{path}.heat_source_density.{region}: no meshed region of that name; expected one of "
                        f"{sorted(plan.regions)}", f"{path}.heat_source_density.{region}", "E-SELECTION-UNKNOWN")
    named = [k for key in ("prescribed_temperature", "inward_heat_flux", "convection") for k in p.get(key) or {}]
    for tag, (free, total) in sorted(t3.default_boundaries(plan, comp, named, path).items()):
        if free == total:
            _default(doc, Diagnostic, f"{path}.inward_heat_flux.{tag}", f"boundary {tag!r} has no thermal condition: "
                     "it is insulated")
        elif free:
            _default(doc, Diagnostic, f"{path}.inward_heat_flux.{tag}", f"boundary {tag!r} is partly insulated: "
                     f"{free} of {total} faces have no thermal condition")


def buckling_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_linear_buckling_3d`` besides the traction."""
    _name, p = next(iter(doc.si["physics"].items()))
    kwargs = elastic_inputs(doc, mesh, fixed)
    kwargs["mode_count"] = int(p["mode_count"])
    return kwargs


def run_buckling3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_buckling(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_buckling3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.buckling3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_buckling3d", BUCKLING)
    return _solve_buckling(doc, mesh, route, built, 0.0, verbose)


def buckling3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.buckling3d`` document holds on a mesh, as
    ``elasticity3d_supports`` gives them."""
    doc, mesh, _route, built = _accepted(document, mesh, "buckling3d_supports", BUCKLING)
    _fixed, _by_key, axes = support_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_buckling3d(document, mesh) -> None:
    """Refuse a ``mechanics.buckling3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bound, the supports, a free motion, the loads, and a mode count above the free displacement components."""
    doc, mesh, route, built = _accepted(document, mesh, "check_buckling3d", BUCKLING)
    check_size(mesh, _modes_bound())
    fixed, _by_key, axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, route)
    _load_inputs(doc, mesh, built, axes)
    _check_mode_count(doc, mesh, fixed)


def prestress_heat_inputs(doc, mesh, route, built, quadratic=None):
    """``(heat mesh, galerkin.solve_steady_heat_3d keyword arguments)`` of a thermal prestress, checked."""
    heat_mesh, heat_kwargs, _by_key = heat_inputs(doc, mesh, built)
    check_anchors(doc, heat_mesh, route, heat_kwargs)
    if quadratic is not None:
        heat_kwargs = heat_inputs_p2(doc, mesh, built, quadratic, heat_kwargs)
    return heat_mesh, heat_kwargs


def solve_prestress_heat(doc, mesh, heat_mesh, heat_kwargs, quadratic=None):
    """``(the steady heat result, the thermal keyword arguments of the prestress engines)``."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    from galerkin.thermal3d import solve_steady_heat_3d
    try:
        heat = solve_steady_heat_3d(heat_mesh, **heat_kwargs)
    except ValueError as exc:
        raise DocumentError(f"{path}: the steady heat solve failed: {exc}", path=path, code="E-CONTRACT") from exc
    temperature = np.asarray(heat.temperature if quadratic is None else heat.full_temperature)
    from . import convection_corner
    convection_corner.flag(doc, heat_mesh, heat_kwargs, temperature,
                           midpoint=None if quadratic is None else
                           convection_corner.midpoints(quadratic.edges, mesh.num_nodes, temperature))
    if not np.isfinite(temperature).all():
        _refuse(f"{path}: the steady temperature is not finite; check the heat flux, sources and convection", path,
                "E-DOMAIN")
    if float(temperature.min()) < 0:
        _refuse(f"{path}: the steady temperature falls to {float(temperature.min()):.6g} K, below 0 K; check the "
                "heat flux, sources and convection", path, "E-DOMAIN")
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    return heat, {"temperature": temperature, "stress_free_temperature": float(p["stress_free_temperature"]),
                  "linear_expansion_coefficient": {r: float(materials[m]["linear_expansion_coefficient"])
                                                   for r, m in table.items()}}


def thermal_echo(p, temperature) -> dict:
    """The summary's entries of a thermal prestress: the inputs as given (SI) and the temperature's range."""
    from . import results_common
    vo, result = results_common.value_object, {}
    result["stress_free_temperature"] = vo(p["stress_free_temperature"], "stress_free_temperature")
    result["prescribed_temperature"] = {t: vo(v, "prescribed_temperature")
                                        for t, v in (p.get("prescribed_temperature") or {}).items()}
    result["inward_heat_flux"] = {t: vo(v, "inward_heat_flux")
                                  for t, v in (p.get("inward_heat_flux") or {}).items()}
    result["convection"] = {t: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                "heat_transfer_coefficient"),
                                "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                            for t, c in (p.get("convection") or {}).items()}
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        result["heat_source_density"] = {r: vo(v, "heat_source_density") for r, v in source.items()}
    elif source is not None:
        result["heat_source_density"] = vo(source, "heat_source_density")
    temperature = np.asarray(temperature)
    result["minimum_temperature"] = vo(float(temperature.min()), "minimum_temperature")
    result["maximum_temperature"] = vo(float(temperature.max()), "maximum_temperature")
    return result


@mesh3d_locking.reported
def _solve_buckling(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.buckling3d import solve_linear_buckling_3d
    name, _p = doc.sole_physics()
    p = doc.si["physics"][name]
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = None
    if element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        check_size(mesh, min(MAXIMUM_UNKNOWNS_P2, MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
    else:
        check_size(mesh, _modes_bound())
    fixed, supports, axes = support_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = _load_inputs(doc, mesh, built, axes)
    if quadratic is not None:              # every ten-node dof of a support's faces (stage-1 lifting)
        fixed, supports, axes = support_inputs(doc, mesh, built, quadratic)
    _check_mode_count(doc, mesh, fixed, quadratic)
    kwargs = buckling_inputs(doc, mesh, fixed)
    thermal = buckling_thermal(doc)
    if thermal:
        heat_mesh, heat_kwargs = prestress_heat_inputs(doc, mesh, route, built, quadratic)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    heat = None
    if thermal:
        heat, thermal_kwargs = solve_prestress_heat(doc, mesh, heat_mesh, heat_kwargs, quadratic)
        kwargs.update(thermal_kwargs)
    solve_mesh = load_mesh
    if quadratic is not None:
        from galerkin import QuadraticMesh3D
        solve_mesh = QuadraticMesh3D(load_mesh)
    nonfinite = (f"{path}: the buckling solve is not finite; check youngs_modulus, the traction, the gauge_pressure "
                 "and the body_force_density")
    try:
        with mesh3d_locking.with_solution(doc, mesh if quadratic is None else quadratic, fixed, f"{path}.element_order",
                                          "use element_order 2" if quadratic is None else THIN_PLATE):
            buckling = solve_linear_buckling_3d(solve_mesh, traction=traction or None, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        if "positive load factor" in text:
            _refuse(f"{path}.mode_count: {text}", f"{path}.mode_count", "E-DOMAIN")
        if "prestress is zero" in text:
            _refuse(f"{path}: {text}", path, "E-DOMAIN")
        raise DocumentError(f"{path}: the buckling solve failed: {text}", path=path, code="E-CONTRACT") from exc
    if not (np.isfinite(buckling.load_factor).all() and np.isfinite(buckling.buckling_displacement).all()):
        _refuse(nonfinite, path, "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    result = Buckling3DRunResult(doc, mesh, buckling, route, supports, {"mesh": t_mesh, "solve": t_solve}, built,
                                 axes, quadratic=quadratic, heat=heat)
    printed = [doc.summary(), "load factors " + ", ".join(f"{f:.12g}" for f in buckling.load_factor)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Buckling3DRunResult:
    """The result of a ``mechanics.buckling3d`` run: the mesh, the load factors and modes
    (``LinearBuckling3DResult``) and the route."""

    result_format = RESULT_FORMAT_BUCKLING
    save = _SolidResult.save

    def __init__(self, doc, mesh, buckling, route, supports, timings, built=None, axes=None, quadratic=None,
                 heat=None):
        self.doc = doc
        self.mesh = mesh
        self.quadratic = quadratic
        self.heat = heat
        self.buckling = buckling
        self.route = route
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_BUCKLING if self.quadratic is None else FIELD_LAYOUT_BUCKLING_P2

    @property
    def node_coordinates(self):
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def temperature(self):
        """K at every node (every ten-node dof at element_order 2) of the thermal prestress; None without one."""
        if self.heat is None:
            return None
        return self.heat.temperature if self.quadratic is None else self.heat.full_temperature

    @property
    def load_factor(self):
        return self.buckling.load_factor

    @property
    def buckling_displacement(self):
        return self.buckling.buckling_displacement

    @property
    def relative_residual(self):
        return self.buckling.relative_residual

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        tets = self.mesh.tets if self.quadratic is None else self.quadratic.tets
        out = {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
               "tetrahedra": np.asarray(tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "load_factor": np.asarray(self.buckling.load_factor, dtype=float),
               "buckling_displacement": np.asarray(self.buckling.buckling_displacement, dtype=float),
               "relative_residual": np.asarray(self.buckling.relative_residual, dtype=float),
               "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
               "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}
        if self.heat is not None:
            out["temperature"] = np.asarray(self.temperature, dtype=float)
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": BUCKLING_FIELDS[k][0], "location": BUCKLING_FIELDS[k][1], "shape": list(a.shape),
                      "components": BUCKLING_FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": BUCKLING,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["supports"] = dict(p["supports"])
        for key in BUCKLING_LOADS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        if self.heat is not None:
            result.update(thermal_echo(p, self.temperature))
            result["load_factor_scope"] = LOAD_FACTOR_SCOPE
        result["mode_count"] = int(p["mode_count"])
        result["modes"] = [{"index": i + 1, "load_factor": vo(float(f), "load_factor"),
                            "relative_residual": float(r)}
                           for i, (f, r) in enumerate(zip(self.buckling.load_factor, self.buckling.relative_residual))]
        result["maximum_relative_residual"] = float(np.max(self.buckling.relative_residual))
        results_common.dumps_summary(result)
        return result


def summary_buckling3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in BUCKLING_LOADS if p.get(key)]
    free_at = (_authored(doc, f"physics.{name}.stress_free_temperature", "K") if "stress_free_temperature" in p
               else None)
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the lowest {p['mode_count']} positive linear buckling load factors of a supported 3d "
        "component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  supports {dict(p.get('supports') or {})}; loads {', '.join(loads) if loads else 'none'} (a load factor "
        "multiplies them all); other exterior faces free"]
        + ([f"  thermal prestress: steady heat, stress free at {free_at}; the load factor also multiplies the "
            "temperature rise"] if free_at else [])
        + (["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else [])
        + [f"  result: {RESULT_FORMAT_BUCKLING}; layout: "
           f"{FIELD_LAYOUT_BUCKLING_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_BUCKLING}"])


# ============================================================================= mechanics.harmonic3d

HARMONIC = "mechanics.harmonic3d"
RESULT_FORMAT_HARMONIC = "mechanics.harmonic3d-result-v1"
FIELD_LAYOUT_HARMONIC = "harmonic3d-p1-node-tet-regions-v1"
#: element_order 2: node arrays over every ten-node dof, ``tetrahedra`` (T, 10), the stress the volume mean of each
FIELD_LAYOUT_HARMONIC_P2 = "harmonic3d-p2-node-tet-regions-v1"
HARMONIC_KEYS = MODES_KEYS
DAMPING_KEYS = ("mass_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient")
#: the most frequencies one document asks
MAXIMUM_FREQUENCIES = 100
#: the complex values the per-frequency arrays may hold, F (3N + 9T): about 640 MB at 16 bytes each
MAXIMUM_HARMONIC_VALUES = 40_000_000
HARMONIC_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "frequency": ("frequency", "frequencies", None),
    "displacement": ("displacement", "frequencies_nodes", ["x", "y", "z"]),
    "stress": ("stress", "frequencies_tetrahedra", list(_T)),
    "reaction_force": ("reaction_force", "frequencies_nodes", ["x", "y", "z"]),
    "relative_residual": ("relative_residual", "frequencies", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _slots_harmonic():
    p = "physics.*{" + HARMONIC + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{HARMONIC} has no heat; use mechanics.thermoelastic3d"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [HARMONIC], "required": True},
           *held_component_slots(p),
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("frequency", "frequency", ("QS", "AV", "TA"), required=True),
           q("mass_proportional_damping_coefficient", "mass_proportional_damping_coefficient", default=None,
             default_reason="absent: no mass-proportional damping (alpha = 0)"),
           q("stiffness_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient",
             default=None, default_reason="absent: no stiffness-proportional damping (beta = 0)"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           *_response_points.slots(p, HARMONIC),
           refused("gravitational_acceleration", "gravity is a static load; give a harmonic body force as "
                   "body_force_density"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("mode_count", f"{HARMONIC} answers at the given frequencies; mode_count belongs to "
                   "mechanics.modes3d"),
           refused("plane", f"{HARMONIC} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{HARMONIC} takes it from materials.<m>") for key in HARMONIC_KEYS]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature",
                                               "inward_heat_flux", "convection", "heat_source_density",
                                               "linear_expansion_coefficient")]
    return out


def harmonic_frequencies(p) -> list:
    """The physics entry's frequencies in Hz, in document order (one value or a tagged array)."""
    f = p["frequency"]
    return [float(v) for v in f] if isinstance(f, list) else [float(f)]


def validate_harmonic3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{HARMONIC} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {HARMONIC} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {HARMONIC} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    check_materials(doc, plan, HARMONIC_KEYS, HARMONIC)
    held = check_supports(plan, comp, p, path, HARMONIC)
    for key, need in _ELASTIC_BOUNDARY_KEYS[1:]:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        _vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    if not (traction or p.get("gauge_pressure") or p.get("body_force_density") is not None):
        _refuse(f"{path}: a harmonic response needs a load: give a traction, a gauge_pressure or a "
                "body_force_density (each is the amplitude of an in-phase load)", path, "E-KEY-MISSING")
    check_frequencies_and_damping(p, path)
    named = held + [k for key in LOAD_KEYS for k in p.get(key) or {}]
    support_notes(doc, plan, comp, named, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {HARMONIC} supports only {{"type": "single"}} (list the frequencies in '
                f'physics.<name>.frequency)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {HARMONIC} is headless; plots=true is not supported", "results.plots")


def check_frequencies_and_damping(p, path) -> None:
    """The frequencies and Rayleigh coefficients of an entry that answers at given frequencies."""
    where = f"{path}.frequency"
    f = harmonic_frequencies(p)
    if not 1 <= len(f) <= MAXIMUM_FREQUENCIES:
        _refuse(f"{where}: give 1 to {MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", where, "E-DOMAIN")
    if any(not (v >= 0 and math.isfinite(v)) for v in f):
        _refuse(f"{where}: every frequency is finite and at least 0 Hz", where, "E-DOMAIN")
    if len(set(f)) != len(f):
        _refuse(f"{where}: each frequency once (a value is repeated)", where, "E-DOMAIN")
    for key in DAMPING_KEYS:
        if p.get(key) is not None and not (p[key] >= 0 and math.isfinite(p[key])):
            _refuse(f"{path}.{key}: a damping coefficient is finite and at least 0", f"{path}.{key}", "E-DOMAIN")
    _response_points.validate(p, path)


def harmonic_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_structural_harmonic_3d`` besides the traction."""
    _name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    kwargs = elastic_inputs(doc, mesh, fixed)
    kwargs["mass_density"] = {r: float(materials[m]["mass_density"]) for r, m in table.items()}
    kwargs["frequency"] = np.array(harmonic_frequencies(p), dtype=float)
    for key in DAMPING_KEYS:
        kwargs[key] = None if p.get(key) is None else float(p[key])
    return kwargs


def quadratic_space(doc, mesh):
    """The ``galerkin.QuadraticMesh3D`` of ``mesh`` at element_order 2, else None; refuses a mesh above the
    factored bound of its order (the dynamic types factor)."""
    if element_order(doc) != 2:
        check_size(mesh, _modes_bound())
        return None
    from galerkin import QuadraticMesh3D
    quadratic = QuadraticMesh3D(mesh)
    check_size(mesh, min(MAXIMUM_UNKNOWNS_P2, MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
    return quadratic


def dynamic_inputs(doc, mesh, route, built, quadratic):
    """``(fixed, {support: pairs}, {support: components}, traction, the mesh to solve on)`` of a dynamic type at
    either order. The supports, their rigid motions and the loads are checked on the vertices; at element_order 2
    a support then holds every ten-node dof of its faces."""
    fixed, supports, axes = displacement_inputs(doc, mesh, built)
    check_rigid_motions(doc, mesh, fixed, route)
    traction, solve_mesh = _load_inputs(doc, mesh, built, axes)
    if quadratic is not None:
        fixed, supports, axes = displacement_inputs(doc, mesh, built, quadratic)
        if solve_mesh is mesh:
            solve_mesh = quadratic
        else:
            from galerkin import QuadraticMesh3D
            solve_mesh = QuadraticMesh3D(solve_mesh)
    return fixed, supports, axes, traction, solve_mesh


#: a resonance between the frequencies is reported when its amplitude is above the largest one listed by this share ...
RESONANCE_CHANGE = 0.1
#: ... as a warning for a sweep, of this many frequencies or more, and as a note for a few chosen ones
SWEEP_FREQUENCIES = 5
#: a peak is missed by at most 1 - 1/sqrt(1 + (s/2)^2), 7 %, with frequencies s times its damping ratio times its frequency apart
PEAK_SPACING = 0.8
#: the search takes about as long as two frequencies: with fewer than this many it would take longer than the run itself
RESONANCE_FREQUENCIES = 3


def _uncertain_frequency(response):
    """(size, Hz, how many) of the frequency whose answer rounding can have moved most, when that is above ``ROUNDING_WARNED``; else None."""
    left = [(max(sizes), float(f)) for f, sizes in zip(response.frequency, response.rounding_correction) if sizes]
    many = sum(size > ROUNDING_WARNED for size, _f in left)
    return (*max(left), many) if many else None


def _look_between(mesh, response, inputs):
    """galerkin's ``skipped_resonance`` or None, the log line about the search and ``{"resonance_check": s}``, empty without one."""
    from galerkin.structural_harmonic3d import skipped_resonance
    from scipy.sparse.linalg import ArpackError
    given = len(np.unique(response.frequency))
    if given < 2:
        return None, [], {}
    if given < RESONANCE_FREQUENCIES:
        return None, ["resonances between the frequencies: not checked (that takes longer than 2 frequencies)"], {}
    start = time.perf_counter()
    try:
        found = skipped_resonance(mesh, response=response, **{k: v for k, v in inputs.items() if k != "frequency"})
    except (ValueError, ArpackError, MemoryError) as exc:
        return None, ["resonances between the frequencies: not checked "
                      f"({str(exc).splitlines()[0] if str(exc) else type(exc).__name__})"], {}
    spent = time.perf_counter() - start
    return found, [f"resonances between the frequencies: looked for in {spent:.3g} s"
                   + ("" if found is None or found.searched_to is None else f", up to {found.searched_to:.4g} Hz only")], {"resonance_check": spent}


def _note_frequencies(doc, mesh, response, inputs):
    """What the frequencies of a harmonic ``response`` leave open: ``W-ROUNDING-UNCERTAIN`` for one beside a resonance, and
    ``W-RESONANCE-SKIPPED`` or ``I-RESONANCE-SKIPPED`` when a resonance between them moves the body more than any of them. One warning
    when both are about the same resonance. Returns the log lines and the time spent."""
    path = f"physics.{next(iter(doc.si['physics']))}.frequency"
    found, lines, spent = _look_between(mesh, response, inputs)
    largest = np.sqrt((np.abs(np.asarray(response.displacement)) ** 2).sum(axis=2)).max()
    if found is not None and found.displacement_amplitude is not None and found.displacement_amplitude <= (1 + RESONANCE_CHANGE) * largest:
        found = None
    unsure = _uncertain_frequency(response)
    if unsure is not None:
        size, hz, many = unsure
        same = found is not None and abs(found.frequency - hz) <= 0.01 * found.frequency
        warn_rounding(doc, path, size, f"at {hz:.12g} Hz" + (
            f" (and by more than {ROUNDING_WARNED:g} at {many - 1} other frequencies)" if many > 1 else ""), (
            "give the damping, or move the frequency away from the resonance" + ("" if not same else
            f", which is at {found.frequency:.9g} Hz: " + (
                "without damping the response there has no limit" if found.displacement_amplitude is None else
                f"the largest |u| there is {found.displacement_amplitude:.3g} m, {found.displacement_amplitude / largest:.2g} times the largest one listed"))))
        if same:
            return lines, spent
    if found is None:
        return lines, spent
    if found.displacement_amplitude is None:
        said = ("without damping the response has no limit there, and the amplitudes listed depend on how near their frequencies are "
                "to it. Give the damping, or read the resonances from mechanics.modes3d")
    else:
        said = (f"the largest |u| there is {found.displacement_amplitude:.3g} m, {found.displacement_amplitude / largest:.2g} times the "
                f"largest one listed. For the peak, add frequencies around it no more than "
                f"{PEAK_SPACING * found.damping_ratio * found.frequency:.2g} Hz apart (the damping ratio there is {100 * found.damping_ratio:.2g} %)")
    said = (f"a resonance at {found.frequency:.6g} Hz lies between {found.below:.6g} and {found.above:.6g} Hz"
            + (f", the strongest of {found.count} between the frequencies" if found.count > 1 else "") + f": {said}")
    sweep = len(np.unique(response.frequency)) >= SWEEP_FREQUENCIES
    _small_strain.add(doc, "W-RESONANCE-SKIPPED" if sweep else "I-RESONANCE-SKIPPED", path, said)
    return lines, spent


def _check_harmonic_size(doc, mesh, quadratic=None):
    name, p = next(iter(doc.si["physics"].items()))
    nodes = int((mesh if quadratic is None else quadratic).num_nodes)
    values = len(harmonic_frequencies(p)) * (3 * nodes + 9 * int(mesh.num_tets))
    if values > MAXIMUM_HARMONIC_VALUES:
        where = f"physics.{name}.frequency"
        _refuse(f"{where}: {len(harmonic_frequencies(p))} frequencies on this mesh hold {values:,} complex values in "
                f"the displacement, reaction and stress arrays, above {MAXIMUM_HARMONIC_VALUES:,}; give fewer "
                "frequencies or a coarser mesh", where, "E-DOMAIN")


def run_harmonic3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_harmonic(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_harmonic3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.harmonic3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_harmonic3d", HARMONIC)
    return _solve_harmonic(doc, mesh, route, built, 0.0, verbose)


def harmonic3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.harmonic3d`` document holds on a mesh, as
    ``elasticity3d_supports`` gives them."""
    doc, mesh, _route, built = _accepted(document, mesh, "harmonic3d_supports", HARMONIC)
    _fixed, _by_key, axes = displacement_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_harmonic3d(document, mesh) -> None:
    """Refuse a ``mechanics.harmonic3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bounds, the supports, a free motion and the loads."""
    doc, mesh, route, built = _accepted(document, mesh, "check_harmonic3d", HARMONIC)
    quadratic = quadratic_space(doc, mesh)
    _check_harmonic_size(doc, mesh, quadratic)
    _response_points.nodes(doc, mesh if quadratic is None else quadratic)
    dynamic_inputs(doc, mesh, route, built, quadratic)


@mesh3d_locking.reported
def _solve_harmonic(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = quadratic_space(doc, mesh)
    _check_harmonic_size(doc, mesh, quadratic)
    points = _response_points.nodes(doc, mesh if quadratic is None else quadratic)
    fixed, supports, axes, traction, solve_mesh = dynamic_inputs(doc, mesh, route, built, quadratic)
    kwargs = harmonic_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"{path}: the harmonic solve is not finite; check the materials, the loads, the frequencies and "
                 "the damping")
    try:
        with mesh3d_locking.with_solution(doc, mesh if quadratic is None else quadratic, fixed, f"{path}.element_order",
                                          "use element_order 2" if quadratic is None else THIN_PLATE):
            response = solve_structural_harmonic_3d(solve_mesh, traction=traction or None, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "singular" in text:
            why = "" if "at 0 Hz" in text else " (a natural frequency without damping; move the frequency or give damping)"
            _refuse(f"{path}.frequency: {text}{why}", f"{path}.frequency", "E-DOMAIN")
        if "rounding leaves" in text:
            _refuse(f"{path}.frequency: {text}", f"{path}.frequency", "E-DOMAIN")
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}: the harmonic solve failed: {text}", path=path, code="E-CONTRACT") from exc
    if not all(np.isfinite(np.asarray(a)).all() for a in (response.displacement, response.stress,
                                                           response.reaction_force)):
        _refuse(nonfinite, path, "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    result = Harmonic3DRunResult(doc, mesh, response, route, supports, {"mesh": t_mesh, "solve": t_solve}, built,
                                 axes, quadratic, points)
    checked, spent = _note_frequencies(doc, solve_mesh, response, {**kwargs, "traction": traction or None})
    result.timings.update(spent)
    printed = [doc.summary()] + [f"{f:.12g} Hz: max |u| {a:.6g} m" for f, a in
                                 zip(response.frequency, result.maximum_displacement_amplitude)] + checked
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Harmonic3DRunResult:
    """The result of a ``mechanics.harmonic3d`` run: the mesh, the complex response at each frequency
    (``StructuralHarmonic3DResult``) and the route."""

    result_format = RESULT_FORMAT_HARMONIC
    save = _SolidResult.save

    def __init__(self, doc, mesh, response, route, supports, timings, built=None, axes=None,
                 quadratic=None, points=None):
        self.doc = doc
        self.mesh = mesh
        self.quadratic = quadratic
        self.response = response
        self.route = route
        self.supports = supports
        self.points = points or {}
        self.axes = axes
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_HARMONIC if self.quadratic is None else FIELD_LAYOUT_HARMONIC_P2

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def frequency(self):
        return self.response.frequency

    @property
    def displacement(self):
        return self.response.displacement

    @property
    def stress(self):
        return self.response.stress

    @property
    def reaction_force(self):
        return self.response.reaction_force

    @property
    def relative_residual(self):
        return self.response.relative_residual

    @property
    def maximum_displacement_amplitude(self) -> np.ndarray:
        """m, per frequency: the largest |u| over the nodes, |u| = sqrt(sum_i |u_i|^2)."""
        return np.sqrt((np.abs(np.asarray(self.response.displacement)) ** 2).sum(axis=2)).max(axis=1)

    @property
    def extra_files(self) -> tuple:
        """The names of the files beside the standard ones, as ``simcase run`` lists them."""
        return tuple(self.point_files())

    def point_files(self) -> dict:
        """``{file name: bytes}``: ``response_points.csv`` when the document names response points."""
        if not self.points:
            return {}
        r = self.response
        return {_response_points.FILE_NAME: _response_points.harmonic_csv(self.points, r.frequency,
                                                                          np.asarray(r.displacement))}

    @property
    def damping_ratio(self):
        """Per frequency, the share of critical damping that the Rayleigh coefficients give a resonance there,
        alpha/(2 omega) + beta omega/2 (infinite at 0 Hz with alpha > 0); None without damping."""
        p = next(iter(self.doc.si["physics"].values()))
        alpha, beta = (float(p.get(key) or 0.0) for key in DAMPING_KEYS)
        if not (alpha or beta):
            return None
        omega = 2 * np.pi * np.asarray(self.response.frequency, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            return (alpha / (2 * omega) if alpha else 0.0) + beta * omega / 2

    def reaction_force_by_support(self) -> dict:
        """N, per support in document order: (F, 3) complex, the sum of the reactions on the components it
        holds."""
        reaction = np.asarray(self.response.reaction_force)
        out = {}
        for key, pairs in self.supports.items():
            total = np.zeros((reaction.shape[0], 3), dtype=complex)
            for node, c in pairs:
                total[:, c] += reaction[:, node, c]
            out[key] = total
        return out

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        r = self.response
        return {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
                "tetrahedra": np.asarray((self.mesh if self.quadratic is None else self.quadratic).tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "frequency": np.asarray(r.frequency, dtype=float),
                "displacement": np.asarray(r.displacement, dtype=complex),
                "stress": np.asarray(r.stress, dtype=complex).reshape(len(r.frequency), -1, 9),
                "reaction_force": np.asarray(r.reaction_force, dtype=complex),
                "relative_residual": np.asarray(r.relative_residual, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": HARMONIC_FIELDS[k][0], "location": HARMONIC_FIELDS[k][1], "shape": list(a.shape),
                      "components": HARMONIC_FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": HARMONIC,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing_of(self.timings)),
                  **maps,
                  "time_convention": results_common.TIME_CONVENTION,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result.update(supports_echo(p))
        for key in BUCKLING_LOADS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        for key in DAMPING_KEYS:
            result[key] = vo(0.0 if p.get(key) is None else float(p[key]), key)
        amplitude = self.maximum_displacement_amplitude
        node = np.sqrt((np.abs(np.asarray(self.response.displacement)) ** 2).sum(axis=2)).argmax(axis=1)
        by_support = self.reaction_force_by_support()
        damping = self.damping_ratio
        result["frequencies"] = [
            {"index": j + 1, "frequency": vo(float(f), "frequency"),
             **({} if damping is None or not np.isfinite(damping[j]) else
                {"modal_damping_ratio": vo(float(damping[j]), "modal_damping_ratio")}),
             "maximum_displacement_amplitude": vo(float(amplitude[j]), "displacement"),
             "maximum_displacement_node": int(node[j]),
             "reaction_force_by_support": {key: results_common.complex_array(force[j], "reaction_force")
                                           for key, force in by_support.items()},
             "relative_residual": float(self.response.relative_residual[j])}
            for j, f in enumerate(self.response.frequency)]
        result["maximum_relative_residual"] = float(np.max(self.response.relative_residual))
        if self.points:
            result["response_points"] = {point: _response_points.harmonic_summary(
                doc, self.node_coordinates, point, node, self.response.displacement) for point, node in self.points.items()}
        if self.response.rounding_correction:           # by frequency: null, or what the correction of a slender body left
            result["rounding_correction"] = [None if not left else _left_over(left, "displacement", "strain")
                                             for left in self.response.rounding_correction]
        results_common.dumps_summary(result)
        return result


def summary_harmonic3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in BUCKLING_LOADS if p.get(key)]
    f = harmonic_frequencies(p)
    damping = ", ".join(f"{key} {_authored(doc, f'physics.{name}.{key}')}" for key in DAMPING_KEYS
                        if p.get(key) is not None) or "no damping"
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the steady harmonic response of a supported 3d component at {len(f)} frequency value(s); "
        f"time convention exp(-i omega t)",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  {supports_words(p)}; loads {', '.join(loads)} (in-phase amplitudes); {damping}; "
        "other exterior faces free",
        *([f"  response points {', '.join(p['response_points'])}"] if p.get("response_points") else []),
        *(["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else []),
        f"  result: {RESULT_FORMAT_HARMONIC}; layout: "
        f"{FIELD_LAYOUT_HARMONIC_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_HARMONIC}"])


# ============================================================================= mechanics.transient3d

TRANSIENT = "mechanics.transient3d"
RESULT_FORMAT_TRANSIENT = "mechanics.transient3d-result-v1"
FIELD_LAYOUT_TRANSIENT = "transient3d-p1-node-tet-regions-v1"
#: element_order 2: node arrays over every ten-node dof, ``tetrahedra`` (T, 10), the stress the volume mean of each
FIELD_LAYOUT_TRANSIENT_P2 = "transient3d-p2-node-tet-regions-v1"
TRANSIENT_KEYS = MODES_KEYS
#: the most study times one document asks
MAXIMUM_TRANSIENT_TIMES = 2001
#: the doubles the per-time arrays may hold, S (15N + 9T): about 400 MB at 8 bytes each
MAXIMUM_TRANSIENT_VALUES = 50_000_000
TRANSIENT_ENERGIES = ("kinetic_energy", "strain_energy", "dissipated_energy", "external_work")
TRANSIENT_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "time": ("time", "times", None),
    "displacement": ("displacement", "times_nodes", ["x", "y", "z"]),
    "velocity": ("velocity", "times_nodes", ["x", "y", "z"]),
    "acceleration": ("acceleration", "times_nodes", ["x", "y", "z"]),
    "applied_force": ("applied_force", "times_nodes", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "times_nodes", ["x", "y", "z"]),
    "stress": ("stress", "times_tetrahedra", list(_T)),
    **{key: (key, "times", None) for key in TRANSIENT_ENERGIES},
    **{key: (quantity, location, None) for key, (quantity, location) in fatigue_life.FIELDS.items()},
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _slots_transient():
    p = "physics.*{" + TRANSIENT + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{TRANSIENT} has no heat; use mechanics.thermoelastic3d"
    at_rest = f"{TRANSIENT} starts at rest (zero displacement and velocity); a given initial state is not taken yet"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TRANSIENT], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("mass_proportional_damping_coefficient", "mass_proportional_damping_coefficient", default=None,
             default_reason="absent: no mass-proportional damping (alpha = 0)"),
           q("stiffness_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient",
             default=None, default_reason="absent: no stiffness-proportional damping (beta = 0)"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           *_response_points.slots(p, TRANSIENT),
           refused("initial_displacement", at_rest),
           refused("initial_velocity", at_rest),
           refused("prescribed_displacement", f"{TRANSIENT} takes supports: {{boundary: \"fixed\" | \"roller\"}}; "
                   "a transient support holds its components at zero"),
           refused("gravitational_acceleration", "gravity needs a body force here; give the weight as "
                   "body_force_density"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("mode_count", f"{TRANSIENT} integrates in time; mode_count belongs to mechanics.modes3d"),
           refused("frequency", f"{TRANSIENT} integrates in time over study.time; frequency belongs to "
                   "mechanics.harmonic3d"),
           refused("plane", f"{TRANSIENT} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{TRANSIENT} takes it from materials.<m>") for key in TRANSIENT_KEYS]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature",
                                               "inward_heat_flux", "convection", "heat_source_density",
                                               "linear_expansion_coefficient")]
    return out


def transient_times(doc) -> list:
    """The study times in s: 2 to ``MAXIMUM_TRANSIENT_TIMES``, strictly increasing."""
    from .transient_thermal_contract import study_times_03
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TRANSIENT_TIMES:
        _refuse(f"study.time: {len(times)} times; {TRANSIENT} takes at most {MAXIMUM_TRANSIENT_TIMES}", "study.time",
                "E-DOMAIN")
    return [float(t) for t in times]


def validate_transient3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{TRANSIENT} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TRANSIENT} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TRANSIENT} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    check_materials(doc, plan, TRANSIENT_KEYS, TRANSIENT)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for key, need in _ELASTIC_BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        _vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    if not (traction or p.get("gauge_pressure") or p.get("body_force_density") is not None):
        _refuse(f"{path}: a transient response needs a load: give a traction, a gauge_pressure or a "
                "body_force_density (each acts from the first study time on, a step load)", path, "E-KEY-MISSING")
    for key in DAMPING_KEYS:
        if p.get(key) is not None and not (p[key] >= 0 and math.isfinite(p[key])):
            _refuse(f"{path}.{key}: a damping coefficient is finite and at least 0", f"{path}.{key}", "E-DOMAIN")
    _response_points.validate(p, path)
    named = [k for key in ("supports",) + LOAD_KEYS for k in p.get(key) or {}]
    support_notes(doc, plan, comp, named, path)
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study.type: {TRANSIENT} takes {{"type": "transient", "time": {{"unit": "s", "values": [...]}}}}',
                "study.type")
    transient_times(doc)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TRANSIENT} is headless; plots=true is not supported", "results.plots")
    fatigue_life.validate(doc, plan)


def transient_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.solve_structural_transient_3d`` besides the traction."""
    _name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    kwargs = elastic_inputs(doc, mesh, fixed)
    kwargs["mass_density"] = {r: float(materials[m]["mass_density"]) for r, m in table.items()}
    kwargs["time"] = np.array(transient_times(doc), dtype=float)
    for key in DAMPING_KEYS:
        kwargs[key] = None if p.get(key) is None else float(p[key])
    return kwargs


def _check_transient_size(doc, mesh, quadratic=None):
    s = len(transient_times(doc))
    values = s * (15 * int((mesh if quadratic is None else quadratic).num_nodes) + 9 * int(mesh.num_tets))
    if values > MAXIMUM_TRANSIENT_VALUES:
        _refuse(f"study.time: {s} times on this mesh hold {values:,} values in the displacement, velocity, "
                f"acceleration, force and stress arrays, above {MAXIMUM_TRANSIENT_VALUES:,}; give fewer study times or "
                "a coarser mesh", "study.time", "E-DOMAIN")
    fatigue_life.check_size(doc, mesh, s)


def run_transient3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_transient(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_transient3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.transient3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_transient3d", TRANSIENT)
    return _solve_transient(doc, mesh, route, built, 0.0, verbose)


def transient3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``mechanics.transient3d`` document holds on a mesh, as
    ``elasticity3d_supports`` gives them."""
    doc, mesh, _route, built = _accepted(document, mesh, "transient3d_supports", TRANSIENT)
    _fixed, _by_key, axes = support_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_transient3d(document, mesh) -> None:
    """Refuse a ``mechanics.transient3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bounds, the supports, a free motion and the loads."""
    doc, mesh, route, built = _accepted(document, mesh, "check_transient3d", TRANSIENT)
    quadratic = quadratic_space(doc, mesh)
    _check_transient_size(doc, mesh, quadratic)
    _response_points.nodes(doc, mesh if quadratic is None else quadratic)
    dynamic_inputs(doc, mesh, route, built, quadratic)


@mesh3d_locking.reported
def _solve_transient(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.structural_transient3d import FewStepsWarning, solve_structural_transient_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = quadratic_space(doc, mesh)
    _check_transient_size(doc, mesh, quadratic)
    points = _response_points.nodes(doc, mesh if quadratic is None else quadratic)
    fixed, supports, axes, traction, solve_mesh = dynamic_inputs(doc, mesh, route, built, quadratic)
    kwargs = transient_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with mesh3d_locking.with_solution(doc, mesh if quadratic is None else quadratic, fixed, f"{path}.element_order",
                                              "use element_order 2" if quadratic is None else THIN_PLATE):
                history = solve_structural_transient_3d(solve_mesh, traction=traction or None, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "floating-point range" in text or "nonfinite" in text or "not finite" in text:
            _refuse(f"{path}: {text}; check the materials, the loads, the study times and the damping", path,
                    "E-DOMAIN")
        if text.startswith("time must"):
            _refuse(f"study.time: {text}", "study.time", "E-DOMAIN")
        raise DocumentError(f"{path}: the transient solve failed: {text}", path=path, code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    for w in caught:
        if issubclass(w.category, FewStepsWarning):
            needed = math.ceil((history.time[-1] - history.time[0]) / w.message.time_step) + 1
            _small_strain.add(doc, "W-FEW-TIME-STEPS", "study.time", str(w.message) + (
                "" if needed <= MAXIMUM_TRANSIENT_TIMES else
                f". Over this time the longest such steps are {needed} times, more than the {MAXIMUM_TRANSIENT_TIMES} one document takes: ask for a shorter time"))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    largest = int(np.argmax(np.sum(np.asarray(history.displacement)**2, axis=2).max(axis=1)))
    _small_strain.note_cells(doc, mesh.nodes, mesh.tets, history.displacement[largest])
    result = Transient3DRunResult(doc, mesh, history, route, supports, {"mesh": t_mesh, "solve": t_solve}, built,
                                  axes, quadratic, points)
    if history.rounding_correction and max(history.rounding_correction) > ROUNDING_WARNED:
        warn_rounding(doc, f"{path}.supports", max(history.rounding_correction), "in the velocity or strain rate of a step",
                      "use a frame, plate or shell document for the slender part")
    result.fatigue = fatigue_life.fatigue_life(doc, mesh, t3._region_materials(doc, mesh), history.stress)
    amplitude = result.maximum_displacement_magnitude
    printed = [doc.summary(), f"{len(history.time)} times, {history.time[0]:.12g} to {history.time[-1]:.12g} s; "
               f"largest |u| {float(np.max(amplitude)):.6g} m at {float(history.time[int(np.argmax(amplitude))]):.12g} s"]
    if result.fatigue is not None:
        printed.append(result.fatigue.line())
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Transient3DRunResult:
    """The result of a ``mechanics.transient3d`` run: the mesh, the response at every study time
    (``StructuralTransient3DResult``) and the route. ``fatigue`` is the ``fatigue_life.FatigueLife`` a document with
    ``results.fatigue`` asks for, else None."""

    unbounded_arrays = tuple(fatigue_life.FIELDS)
    fatigue = None

    result_format = RESULT_FORMAT_TRANSIENT
    save = _SolidResult.save

    def __init__(self, doc, mesh, history, route, supports, timings, built=None, axes=None,
                 quadratic=None, points=None):
        self.doc = doc
        self.mesh = mesh
        self.quadratic = quadratic
        self.history = history
        self.route = route
        self.supports = supports
        self.points = points or {}
        self.axes = axes
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_TRANSIENT if self.quadratic is None else FIELD_LAYOUT_TRANSIENT_P2

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    def __getattr__(self, name):
        if name in ("time", "displacement", "velocity", "acceleration", "stress", "applied_force",
                    "reaction_force") + TRANSIENT_ENERGIES:
            return getattr(self.__dict__["history"], name)
        raise AttributeError(name)

    @property
    def maximum_displacement_magnitude(self) -> np.ndarray:
        """m, per study time: the largest |u| over the nodes."""
        return np.linalg.norm(np.asarray(self.history.displacement, dtype=float), axis=2).max(axis=1)

    @property
    def extra_files(self) -> tuple:
        """The names of the files beside the standard ones, as ``simcase run`` lists them."""
        return tuple(self.point_files())

    def point_files(self) -> dict:
        """``{file name: bytes}``: ``response_points.csv`` when the document names response points."""
        if not self.points:
            return {}
        h = self.history
        return {_response_points.FILE_NAME: _response_points.transient_csv(
            self.points, h.time, *(np.asarray(a) for a in (h.displacement, h.velocity, h.acceleration)))}

    def reaction_force_by_support(self) -> dict:
        """N, per support in document order: (S, 3), the sum of the reactions on the components it holds."""
        reaction = np.asarray(self.history.reaction_force, dtype=float)
        out = {}
        for key, pairs in self.supports.items():
            total = np.zeros((reaction.shape[0], 3))
            for node, c in pairs:
                total[:, c] += reaction[:, node, c]
            out[key] = total
        return out

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        h = self.history
        s = len(h.time)
        out = {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
               "tetrahedra": np.asarray((self.mesh if self.quadratic is None else self.quadratic).tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(h.time, dtype=float)}
        for key in ("displacement", "velocity", "acceleration", "applied_force", "reaction_force"):
            out[key] = np.asarray(getattr(h, key), dtype=float)
        out["stress"] = np.asarray(h.stress, dtype=float).reshape(s, -1, 9)
        for key in TRANSIENT_ENERGIES:
            out[key] = np.asarray(getattr(h, key), dtype=float)
        out["prescribed_node_ids"] = np.array([n for n, _ in dofs], dtype=np.int64)
        out["prescribed_components"] = np.array([c for _, c in dofs], dtype=np.int64)
        if self.fatigue is not None:
            out.update(self.fatigue.arrays())
        return out

    def _point_summary(self, point, node) -> dict:
        from . import results_common
        size = np.linalg.norm(np.asarray(self.history.displacement, dtype=float)[:, node], axis=1)
        j = int(size.argmax())
        return {**_response_points.place(self.doc, self.node_coordinates, point, node),
                "maximum_displacement_magnitude": results_common.value_object(float(size[j]), "displacement"),
                "time_of_maximum": results_common.value_object(float(self.history.time[j]), "time")}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        ta = results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": TRANSIENT_FIELDS[k][0], "location": TRANSIENT_FIELDS[k][1], "shape": list(a.shape),
                      "components": TRANSIENT_FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        h = self.history
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TRANSIENT,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "transient", "time": ta(np.asarray(h.time, dtype=float).tolist(), "time")},
                  "time_integration": "average-acceleration Newmark (gamma 1/2, beta 1/4), from rest"}
        result["supports"] = dict(p["supports"])
        for key in BUCKLING_LOADS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        for key in DAMPING_KEYS:
            result[key] = vo(0.0 if p.get(key) is None else float(p[key]), key)
        magnitude = self.maximum_displacement_magnitude
        node = np.linalg.norm(np.asarray(h.displacement, dtype=float), axis=2).argmax(axis=1)
        result["maximum_displacement_magnitude"] = ta(magnitude.tolist(), "displacement")
        result["maximum_displacement_node"] = [int(n) for n in node]
        result["reaction_force_by_support"] = {key: {"unit": "N", "values": force.tolist()}
                                               for key, force in self.reaction_force_by_support().items()}
        for key in TRANSIENT_ENERGIES:
            result[key] = ta(np.asarray(getattr(h, key), dtype=float).tolist(), key)
        if self.fatigue is not None:
            result["fatigue"] = self.fatigue.summary(doc, self.mesh, np.asarray(h.time, dtype=float))
        if self.points:
            result["response_points"] = {point: self._point_summary(point, node) for point, node in self.points.items()}
        if h.rounding_correction:
            result["rounding_correction"] = _left_over(h.rounding_correction, "velocity", "strain_rate")
        results_common.dumps_summary(result)
        return result


def summary_transient3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in BUCKLING_LOADS if p.get(key)]
    times = transient_times(doc)
    damping = ", ".join(f"{key} {_authored(doc, f'physics.{name}.{key}')}" for key in DAMPING_KEYS
                        if p.get(key) is not None) or "no damping"
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the transient response of a supported 3d component from rest, {len(times)} study times "
        f"from {times[0]:.12g} to {times[-1]:.12g} s (average-acceleration Newmark)",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  supports {dict(p.get('supports') or {})}; loads {', '.join(loads)} (constant from the first time on); "
        f"{damping}; other exterior faces free",
        *fatigue_life.summary_lines(doc),
        *([f"  response points {', '.join(p['response_points'])}"] if p.get("response_points") else []),
        *(["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else []),
        f"  result: {RESULT_FORMAT_TRANSIENT}; layout: "
        f"{FIELD_LAYOUT_TRANSIENT_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_TRANSIENT}"])


# ============================================================================= mechanics.vibroacoustic3d

VIBRO = "mechanics.vibroacoustic3d"
RESULT_FORMAT_VIBRO = "mechanics.vibroacoustic3d-result-v1"
FIELD_LAYOUT_VIBRO = "vibroacoustic3d-p1-node-tet-regions-v1"
#: element_order 2: displacement and pressure on every ten-node dof, ``tetrahedra`` (T, 10)
FIELD_LAYOUT_VIBRO_P2 = "vibroacoustic3d-p2-node-tet-regions-v1"
#: a solid material gives these; a fluid material gives FLUID_KEYS and none of the elastic keys
SOLID_KEYS = MODES_KEYS
FLUID_KEYS = ("speed_of_sound", "mass_density")
ACOUSTIC_KEYS = ("prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance")
#: the most coupled unknowns (3 per solid node + 1 per fluid node) the factored solve takes
MAXIMUM_VIBRO_UNKNOWNS = MAXIMUM_FACTORED_UNKNOWNS
#: the same count at element_order 2, from a measured ladder of its own (docs, Element order)
MAXIMUM_VIBRO_UNKNOWNS_P2 = 76_000
VIBRO_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "frequency": ("frequency", "frequencies", None),
    "displacement": ("displacement", "frequencies_nodes", ["x", "y", "z"]),
    "acoustic_pressure": ("acoustic_pressure", "frequencies_nodes", None),
    "relative_residual": ("relative_residual", "frequencies", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _slots_vibro():
    p = "physics.*{" + VIBRO + "}"

    def q(key, quantity, forms=("QS", "AV"), kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{VIBRO} has no heat; use mechanics.thermoelastic3d"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [VIBRO], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("frequency", "frequency", ("QS", "AV", "TA"), required=True),
           q("mass_proportional_damping_coefficient", "mass_proportional_damping_coefficient", default=None,
             default_reason="absent: no mass-proportional damping (alpha = 0)"),
           q("stiffness_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient",
             default=None, default_reason="absent: no stiffness-proportional damping (beta = 0)"),
           obj("prescribed_acoustic_pressure"), q("prescribed_acoustic_pressure.*", "prescribed_acoustic_pressure"),
           obj("outward_normal_velocity"), q("outward_normal_velocity.*", "outward_normal_velocity"),
           obj("specific_acoustic_impedance"), q("specific_acoustic_impedance.*", "specific_acoustic_impedance"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(ELEMENT_ORDERS)},
           refused("prescribed_displacement", f"{VIBRO} takes supports: {{boundary: \"fixed\" | \"roller\"}}; "
                   "a harmonic support holds its components at zero"),
           refused("gravitational_acceleration", "gravity is a static load; give a harmonic body force as "
                   "body_force_density"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("mode_count", f"{VIBRO} answers at the given frequencies; it has no mode count"),
           refused("plane", f"{VIBRO} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{VIBRO} takes it from materials.<m>") for key in dict.fromkeys(SOLID_KEYS + FLUID_KEYS)]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature",
                                               "inward_heat_flux", "convection", "heat_source_density",
                                               "linear_expansion_coefficient")]
    return out


def vibro_media(doc, plan=None) -> dict:
    """{material name: "solid" | "fluid"} for the materials the meshed regions name: solid when it gives an
    elastic key, fluid when it gives speed_of_sound; a material that gives both or neither is refused."""
    materials = doc.si["materials"]
    names = dict.fromkeys(plan.regions.values()) if plan is not None else dict.fromkeys(materials)
    out = {}
    for mname in names:
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: a meshed region names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        spec = materials[mname]
        elastic = [k for k in ("youngs_modulus", "poisson_ratio") if k in spec]
        fluid = "speed_of_sound" in spec
        if elastic and fluid:
            _refuse(f"{where}: {mname} gives {elastic[0]} and speed_of_sound; a {VIBRO} material is a solid "
                    "(youngs_modulus, poisson_ratio, mass_density) or a fluid (speed_of_sound, mass_density)", where)
        if not (elastic or fluid):
            _refuse(f"{where}: {mname} is neither a solid (youngs_modulus, poisson_ratio, mass_density) nor a fluid "
                    "(speed_of_sound, mass_density)", where, "E-PROPERTY-MISSING")
        medium = "solid" if elastic else "fluid"
        for key in SOLID_KEYS if medium == "solid" else FLUID_KEYS:
            if key not in spec:
                _refuse(f"{where}.{key}: {mname} is a {medium} and gives no {key.replace('_', ' ')}; {VIBRO} needs "
                        f"{key} for every {medium} material", f"{where}.{key}", "E-PROPERTY-MISSING")
        out[mname] = medium
    return out


def validate_vibroacoustic3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{VIBRO} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {VIBRO} (for example "5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {VIBRO} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    media = vibro_media(doc, plan)
    for medium in ("solid", "fluid"):
        if medium not in media.values():
            _refuse(f"materials: {VIBRO} needs a {medium} region; the meshed regions are all "
                    f"{'fluid' if medium == 'solid' else 'solid'} ({sorted(media)})", "materials", "E-CONTRACT")
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for key, need in _ELASTIC_BOUNDARY_KEYS + tuple((k, "An acoustic condition") for k in ACOUSTIC_KEYS):
        for boundary in p.get(key) or {}:
            _check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        _vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    seen = {}
    for key in ACOUSTIC_KEYS:
        for boundary, value in (p.get(key) or {}).items():
            where = f"{path}.{key}.{boundary}"
            if boundary in seen:
                _refuse(f"{where}: {boundary!r} also has {seen[boundary]}; give a fluid boundary one acoustic "
                        "condition", where)
            seen[boundary] = key
            if key == "specific_acoustic_impedance" and not (value > 0 and math.isfinite(value)):
                _refuse(f"{where}: a specific acoustic impedance is finite and above 0 (0 is a pressure-release "
                        "face: give prescribed_acoustic_pressure 0 Pa)", where, "E-DOMAIN")
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    driven = (traction or p.get("gauge_pressure") or p.get("body_force_density") is not None
              or p.get("outward_normal_velocity")
              or any(float(v) != 0 for v in (p.get("prescribed_acoustic_pressure") or {}).values()))
    if not driven:
        _refuse(f"{path}: a vibro-acoustic response needs a drive: a traction, a gauge_pressure or a "
                "body_force_density on the solid, or an outward_normal_velocity or a nonzero "
                "prescribed_acoustic_pressure on the fluid", path, "E-KEY-MISSING")
    where = f"{path}.frequency"
    f = harmonic_frequencies(p)
    if not 1 <= len(f) <= MAXIMUM_FREQUENCIES:
        _refuse(f"{where}: give 1 to {MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", where, "E-DOMAIN")
    if any(not (v > 0 and math.isfinite(v)) for v in f):
        _refuse(f"{where}: every frequency is finite and above 0 Hz (the fluid has no static response)", where,
                "E-DOMAIN")
    if len(set(f)) != len(f):
        _refuse(f"{where}: each frequency once (a value is repeated)", where, "E-DOMAIN")
    for key in DAMPING_KEYS:
        if p.get(key) is not None and not (p[key] >= 0 and math.isfinite(p[key])):
            _refuse(f"{path}.{key}: a damping coefficient is finite and at least 0", f"{path}.{key}", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {VIBRO} supports only {{"type": "single"}} (list the frequencies in '
                f'physics.<name>.frequency)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {VIBRO} is headless; plots=true is not supported", "results.plots")


def _face_owner_medium(mesh, media_of_region):
    """{sorted face triple: "solid" | "fluid"} for every exterior face, from the tetrahedron that owns it."""
    tets = np.asarray(mesh.tets)
    regions = np.asarray(mesh.regions)
    medium = np.array([media_of_region[r] for r in mesh.region_names])[regions]
    keys = np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]], axis=2).reshape(-1, 3)
    owner = np.repeat(medium, 4)
    out = {}
    for k, m in zip(map(tuple, keys.tolist()), owner.tolist()):
        out.setdefault(k, m)
    return out


def _medium_faces(faces, owner, medium):
    faces = np.asarray(faces, dtype=int).reshape(-1, 3)
    keep = np.array([owner[tuple(sorted(f))] == medium for f in faces.tolist()], dtype=bool)
    return faces[keep] if len(faces) else faces


def vibro_inputs(doc, mesh, built, quadratic=None):
    """``(the mesh the tags are on, keyword arguments of galerkin.solve_vibroacoustic_3d, {support key:
    [(node, component)]}, {support key: components})``. Each boundary name of a solid key takes its faces on
    solid tetrahedra and each of a fluid key its faces on fluid tetrahedra, as a tag ``<medium>:<name>`` of a
    shallow copy of the mesh; a name with no face in the key's medium is refused. With ``quadratic`` (the
    ``galerkin.QuadraticMesh3D`` of ``mesh``) that mesh is its ten-node counterpart, and a support holds every
    ten-node dof of its faces."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    media = vibro_media(doc)
    region_medium = {r: media[m] for r, m in table.items()}
    owner = _face_owner_medium(mesh, region_medium)

    def faces_of(key, boundary, medium):
        where = f"{path}.{key}.{boundary}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        mine = _medium_faces(faces, owner, medium)
        if not len(mine):
            _refuse(f"{where}: {boundary!r} has no face on a {medium} region; {key} acts on {medium} faces", where)
        return mine

    owned, by_key, axes = {}, {}, {}
    for key, kind in p["supports"].items():
        where = f"{path}.supports.{key}"
        faces = faces_of("supports", key, "solid")
        comps = (0, 1, 2) if kind == "fixed" else (_roller_axis(doc, mesh, faces, where, key),)
        axes[key] = comps
        mine = []
        for node in np.unique(faces if quadratic is None else lift_faces(quadratic, faces)).tolist():
            for c in comps:
                if (node, c) not in owned:
                    owned[(node, c)] = key
                    mine.append((node, c))
        by_key[key] = mine
    extra, traction, used = {}, {}, {}
    for key, vector in (p.get("traction") or {}).items():
        faces = faces_of("traction", key, "solid")
        extra[f"solid:{key}"] = faces
        traction[f"solid:{key}"] = [float(v) for v in vector]
        used[("traction", key)] = faces
    for key, value in (p.get("gauge_pressure") or {}).items():
        where = f"{path}.gauge_pressure.{key}"
        faces = faces_of("gauge_pressure", key, "solid")
        axis = plane_axis(mesh, faces)
        signs = _outward_signs(mesh, faces, axis) if axis is not None else np.zeros(0)
        if axis is None or not np.all(signs == signs[0]):
            _refuse(f"{where}: a pressure needs one plane face normal to x, y or z; {key} is not one (give a "
                    "traction)", where)
        t = np.zeros(3)
        t[axis] = -float(value) * signs[0]
        extra[f"solid:{key}"] = faces
        traction[f"solid:{key}"] = [float(v) for v in t]
        used[("gauge_pressure", key)] = faces
    acoustic = {k: {} for k in ACOUSTIC_KEYS}
    for key in ACOUSTIC_KEYS:
        for boundary, value in (p.get(key) or {}).items():
            faces = faces_of(key, boundary, "fluid")
            extra[f"fluid:{boundary}"] = faces
            acoustic[key][f"fluid:{boundary}"] = float(value)
            used[(key, boundary)] = faces
    sets = {k: thermal3d_natural.face_keys(f) for k, f in used.items()}
    loaded = list(used)
    for i, a in enumerate(loaded):
        for b in loaded[i + 1:]:
            if sets[a] & sets[b]:
                _refuse(f"{path}: {a[1]!r} and {b[1]!r} share mesh faces and both carry a load or an acoustic "
                        "condition; give that face one entry", path)
    mechanical = {k: f for k, f in used.items() if k[0] not in ACOUSTIC_KEYS}
    refuse_held_loads(path, mechanical, {k: traction[f"solid:{k[1]}"] for k in mechanical}, axes,
                      {key: thermal3d_natural.face_keys(faces_of("supports", key, "solid")) for key in axes})
    load_mesh = copy.copy(mesh)
    load_mesh.tagged_faces = _retagged(mesh.tagged_faces, extra)
    load_mesh.boundary = {tag: np.unique(faces) for tag, faces in load_mesh.tagged_faces.items()}
    if quadratic is not None:
        from galerkin import QuadraticMesh3D
        load_mesh = QuadraticMesh3D(load_mesh)
    body = p.get("body_force_density")
    solid_regions = [r for r, m in region_medium.items() if m == "solid"]
    fluid_regions = [r for r, m in region_medium.items() if m == "fluid"]
    kwargs = {
        "frequency": np.array(harmonic_frequencies(p), dtype=float),
        "solid_region_names": solid_regions,
        "mass_density": {r: float(materials[m]["mass_density"]) for r, m in table.items()},
        "youngs_modulus": {r: float(materials[table[r]]["youngs_modulus"]) for r in solid_regions},
        "poisson_ratio": {r: float(materials[table[r]]["poisson_ratio"]) for r in solid_regions},
        "speed_of_sound": {r: float(materials[table[r]]["speed_of_sound"]) for r in fluid_regions},
        "prescribed_displacement": {k: 0.0 for k in sorted(owned)},
        "body_force_density": None if body is None else [float(v) for v in body],
        "traction": dict(sorted(traction.items())) or None,
    }
    for key in DAMPING_KEYS:
        kwargs[key] = None if p.get(key) is None else float(p[key])
    for key in ACOUSTIC_KEYS:
        kwargs[key] = dict(sorted(acoustic[key].items())) or None
    return load_mesh, kwargs, by_key, axes


def _check_vibro_size(doc, mesh):
    """Refuse a mesh above the bounds of its order; the ``galerkin.QuadraticMesh3D`` at element_order 2, else None."""
    quadratic, space, what, bound, smaller = None, mesh, "nodes", MAXIMUM_VIBRO_UNKNOWNS, ""
    if element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = space = QuadraticMesh3D(mesh)
        what, bound, smaller = "ten-node dofs", MAXIMUM_VIBRO_UNKNOWNS_P2, " or element_order 1"
    tets = np.asarray(space.tets)
    table = t3._region_materials(doc, mesh)
    media = vibro_media(doc)
    solid_region = np.array([media[table[r]] == "solid" for r in mesh.region_names])[np.asarray(mesh.regions)]
    solid_nodes = np.unique(tets[solid_region]).size
    fluid_nodes = np.unique(tets[~solid_region]).size
    unknowns = 3 * solid_nodes + fluid_nodes
    if unknowns > bound:
        _refuse(f"mesh.element_size: {solid_nodes:,} solid {what} × 3 + {fluid_nodes:,} fluid {what} = {unknowns:,} "
                f"coupled unknowns; the limit is {bound:,}. Use a larger mesh.element_size{smaller}.",
                "mesh.element_size", "E-MESH-COUNT")
    name, p = next(iter(doc.si["physics"].items()))
    values = len(harmonic_frequencies(p)) * 4 * int(space.num_nodes)
    if values > MAXIMUM_HARMONIC_VALUES:
        where = f"physics.{name}.frequency"
        _refuse(f"{where}: {len(harmonic_frequencies(p))} frequencies on this mesh hold {values:,} complex values in "
                f"the displacement and pressure arrays, above {MAXIMUM_HARMONIC_VALUES:,}; give fewer frequencies "
                "or a coarser mesh", where, "E-DOMAIN")
    return quadratic


def run_vibroacoustic3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve_vibro(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_vibroacoustic3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.vibroacoustic3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_vibroacoustic3d", VIBRO)
    return _solve_vibro(doc, mesh, route, built, 0.0, verbose)


def check_vibroacoustic3d(document, mesh) -> None:
    """Refuse a ``mechanics.vibroacoustic3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bounds and every support, load and acoustic condition with its medium."""
    doc, mesh, _route, built = _accepted(document, mesh, "check_vibroacoustic3d", VIBRO)
    vibro_inputs(doc, mesh, built, _check_vibro_size(doc, mesh))


def _solve_vibro(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.vibroacoustics3d import solve_vibroacoustic_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = _check_vibro_size(doc, mesh)
    load_mesh, kwargs, supports, axes = vibro_inputs(doc, mesh, built, quadratic)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = f"{path}: the vibro-acoustic solve is not finite; check the materials, the loads and the frequencies"
    try:
        with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
            response = solve_vibroacoustic_3d(load_mesh, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "singular" in text:
            _refuse(f"{path}.frequency: {text} (a coupled natural frequency without damping; move the frequency, "
                    "give damping or an absorbing impedance)", f"{path}.frequency", "E-DOMAIN")
        if "not finite" in text or "floating-point range" in text or "residual" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}: the vibro-acoustic solve failed: {text}", path=path, code="E-CONTRACT") from exc
    if not all(np.isfinite(np.asarray(a)).all() for a in (response.displacement, response.acoustic_pressure)):
        _refuse(nonfinite, path, "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    result = Vibroacoustic3DRunResult(doc, mesh, response, route, supports, {"mesh": t_mesh, "solve": t_solve},
                                      built, axes, quadratic)
    printed = [doc.summary()] + [f"{f:.12g} Hz: max |u| {a:.6g} m, max |p| {b:.6g} Pa" for f, a, b in
                                 zip(response.frequency, result.maximum_displacement_amplitude,
                                     result.maximum_pressure_amplitude)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Vibroacoustic3DRunResult:
    """The result of a ``mechanics.vibroacoustic3d`` run: the mesh, the coupled complex response at each frequency
    (``galerkin.vibroacoustics3d.Vibroacoustic3DResult``) and the route."""

    result_format = RESULT_FORMAT_VIBRO
    save = _SolidResult.save

    def __init__(self, doc, mesh, response, route, supports, timings, built=None, axes=None,
                 quadratic=None):
        self.doc = doc
        self.mesh = mesh
        self.quadratic = quadratic
        self.response = response
        self.route = route
        self.supports = supports
        self.axes = axes
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_VIBRO if self.quadratic is None else FIELD_LAYOUT_VIBRO_P2

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def frequency(self):
        return self.response.frequency

    @property
    def displacement(self):
        return self.response.displacement

    @property
    def acoustic_pressure(self):
        return self.response.acoustic_pressure

    @property
    def relative_residual(self):
        return self.response.relative_residual

    @property
    def maximum_displacement_amplitude(self) -> np.ndarray:
        """m, per frequency: the largest |u| over the nodes, |u| = sqrt(sum_i |u_i|^2)."""
        return np.sqrt((np.abs(np.asarray(self.response.displacement)) ** 2).sum(axis=2)).max(axis=1)

    @property
    def maximum_pressure_amplitude(self) -> np.ndarray:
        """Pa, per frequency: the largest |p| over the nodes."""
        return np.abs(np.asarray(self.response.acoustic_pressure)).max(axis=1)

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        r = self.response
        return {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
                "tetrahedra": np.asarray((self.mesh if self.quadratic is None else self.quadratic).tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "frequency": np.asarray(r.frequency, dtype=float),
                "displacement": np.asarray(r.displacement, dtype=complex),
                "acoustic_pressure": np.asarray(r.acoustic_pressure, dtype=complex),
                "relative_residual": np.asarray(r.relative_residual, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": VIBRO_FIELDS[k][0], "location": VIBRO_FIELDS[k][1], "shape": list(a.shape),
                      "components": VIBRO_FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        media = vibro_media(doc)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": VIBRO,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "time_convention": results_common.TIME_CONVENTION,
                  "mesh_route": self.route, **mesh_file.entry(self.doc),
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "medium": media[table[r]],
                                  "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["supports"] = dict(p["supports"])
        for key in BUCKLING_LOADS + ACOUSTIC_KEYS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        for key in DAMPING_KEYS:
            result[key] = vo(0.0 if p.get(key) is None else float(p[key]), key)
        u_amp = self.maximum_displacement_amplitude
        u_node = np.sqrt((np.abs(np.asarray(self.response.displacement)) ** 2).sum(axis=2)).argmax(axis=1)
        p_amp = self.maximum_pressure_amplitude
        p_node = np.abs(np.asarray(self.response.acoustic_pressure)).argmax(axis=1)
        result["frequencies"] = [
            {"index": j + 1, "frequency": vo(float(f), "frequency"),
             "maximum_displacement_amplitude": vo(float(u_amp[j]), "displacement"),
             "maximum_displacement_node": int(u_node[j]),
             "maximum_acoustic_pressure_amplitude": vo(float(p_amp[j]), "acoustic_pressure"),
             "maximum_acoustic_pressure_node": int(p_node[j]),
             "relative_residual": float(self.response.relative_residual[j])}
            for j, f in enumerate(self.response.frequency)]
        result["maximum_relative_residual"] = float(np.max(self.response.relative_residual))
        results_common.dumps_summary(result)
        return result


def summary_vibroacoustic3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in BUCKLING_LOADS if p.get(key)]
    fluid = [key for key in ACOUSTIC_KEYS if p.get(key)]
    f = harmonic_frequencies(p)
    damping = ", ".join(f"{key} {_authored(doc, f'physics.{name}.{key}')}" for key in DAMPING_KEYS
                        if p.get(key) is not None) or "no damping"
    media = vibro_media(doc)
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the coupled harmonic response of a solid and an acoustic fluid in one 3d component at "
        f"{len(f)} frequency value(s); time convention exp(-i omega t)",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; solid materials "
        f"{[m for m, k in media.items() if k == 'solid']}, fluid materials {[m for m, k in media.items() if k == 'fluid']}",
        f"  supports {dict(p.get('supports') or {})}; solid loads {', '.join(loads) or 'none'}; fluid conditions "
        f"{', '.join(fluid) or 'none'}; {damping}; other solid faces free, other fluid faces rigid",
        *(["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else []),
        f"  result: {RESULT_FORMAT_VIBRO}; layout: "
        f"{FIELD_LAYOUT_VIBRO_P2 if p.get('element_order') == 2 else FIELD_LAYOUT_VIBRO}"])


# ============================================================================= the kind mechanics3d

def _by_type(elastic, modes, buckling, harmonic, transient, vibro):
    def pick(doc, *args, **kwargs):
        kind = _type(doc)
        fn = {MODES: modes, BUCKLING: buckling, HARMONIC: harmonic, TRANSIENT: transient,
              VIBRO: vibro}.get(kind, elastic)
        return fn(doc, *args, **kwargs)
    return pick


#: the static-stress and eigenfrequency kind of 3D solid mechanics
KIND3D = register(PhysicsKind(
    name=ELASTIC_KIND, types=frozenset({ELASTIC, MODES, BUCKLING, HARMONIC, TRANSIENT, VIBRO}), precedence=39,
    validate=_by_type(validate_elasticity3d, validate_modes3d, validate_buckling3d, validate_harmonic3d,
                      validate_transient3d, validate_vibroacoustic3d),
    run=_by_type(run_elasticity3d, run_modes3d, run_buckling3d, run_harmonic3d, run_transient3d,
                 run_vibroacoustic3d),
    summary=_by_type(summary_elasticity3d, summary_modes3d, summary_buckling3d, summary_harmonic3d,
                     summary_transient3d, summary_vibroacoustic3d),
    result_types=(Elasticity3DRunResult, Modes3DRunResult, Buckling3DRunResult, Harmonic3DRunResult,
                  Transient3DRunResult, Vibroacoustic3DRunResult),
    fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for 3D mechanics",
    slots=_slots_mechanics3d(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03_elastic, geometry_3d=True))
#: both kinds of this module, for the built-in provider
KINDS = (KIND, KIND3D)
