# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Piezoelectric modes and lossless harmonic response on a ``3d`` component (format 0.3): the kind
``piezoelectric_dynamic3d``.

``piezoelectric.modes3d`` calls ``galerkin.piezoelectric3d.solve_piezoelectric_modes_3d`` twice on one mesh: with the
terminal electrode shorted (0 V) for the resonance frequencies f_r and open (floating) for the antiresonance
frequencies f_a. The modes of the two circuits are paired by their displacement shapes; the modal assurance criterion (MAC) of the
two shapes is reported for every pair, and a pair below ``PAIRING_MAC`` gets no coupling factor. k_eff^2 = 1 - (f_r / f_a)^2.

``piezoelectric.harmonic3d`` calls ``galerkin.piezoelectric3d.solve_piezoelectric_harmonic_3d``: the lossless steady
response at a list of frequencies (phasors in exp(-i omega t)). With exactly one electrode at a nonzero voltage V,
the admittance Y = I / V (I = -i omega Q, the current into that electrode) and the impedance Z = 1 / Y are reported.
The engine refuses a frequency at an undamped resonance; that refusal is E-DOMAIN at ``physics.<n>.frequency`` with
the engine's words.

The materials (``elasticity_tensor``, ``piezoelectric_stress_coefficient``, ``relative_permittivity``) are those of
``piezoelectric.static3d`` (``simcase.piezoelectric3d``), plus ``mass_density``. Supports are optional: an unsupported
body has rigid-body modes near 0 Hz, reported as such. Supports and electrodes reach the engine as face tags, so
``element_order: 2`` holds every ten-node dof of their faces.
"""

from __future__ import annotations

import copy
import math
import time

import numpy as np

from . import _stiff_cells, mechanics3d as m3, piezoelectric3d as pz, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "piezoelectric_dynamic3d"
MODES = "piezoelectric.modes3d"
RESULT_FORMAT_MODES = "piezoelectric.modes3d-result-v1"
FIELD_LAYOUT_MODES = "piezoelectric-modes3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_MODES_P2 = "piezoelectric-modes3d-p2-node-tet-regions-v1"
MATERIAL_KEYS = pz.MATERIAL_KEYS + ("mass_density",)
MAXIMUM_MODES = 100
#: a short/open pair whose displacement shapes have a MAC below this is ambiguous: no coupling factor is given
PAIRING_MAC = 0.9
#: the MAC of one shape with all open-circuit modes sum to one (nearly, where densities differ): a partner can lie above the modes computed only
#: while these hold less than this
SMALL_PART = 0.2
#: frequencies this close are one: a mode without coupling keeps its frequency when the terminal opens
SAME_FREQUENCY = 1e-6
#: a pair whose resonance frequency is below this fraction of the largest antiresonance frequency is a rigid-body mode
RIGID_FRACTION = 1e-6
#: and so is one below this fraction of (largest wave speed) / (size of the body): with six modes or fewer a free body has only rigid ones, and the
#: largest antiresonance frequency is rounding as well. Rounding gives up to 2e-7, the first bending of a plate 40 times wider than thick 5e-2
RIGID_SCALE = 1e-5
#: pairing_status values
PAIRED, RIGID, AMBIGUOUS = 0, 1, 2
STATUS_WORDS = {PAIRED: "paired", RIGID: "rigid-body mode", AMBIGUOUS: "pairing ambiguous"}
NO_DAMPING = "the piezoelectric modes are undamped (lossless); damping is not available for them"
#: the material losses piezoelectric.harmonic3d reads (frequency independent; c^E (1 - i eta), eps^S (1 + i tan delta))
LOSS_KEYS = ("mechanical_loss_factor", "loss_tangent")
HARMONIC_DAMPING = ("piezoelectric.harmonic3d is lossless unless materials.<m> gives mechanical_loss_factor or "
                    "loss_tangent (frequency-independent material losses); viscous damping is not available")
HARMONIC = "piezoelectric.harmonic3d"
RESULT_FORMAT_HARMONIC = "piezoelectric.harmonic3d-result-v1"
FIELD_LAYOUT_HARMONIC = "piezoelectric-harmonic3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_HARMONIC_P2 = "piezoelectric-harmonic3d-p2-node-tet-regions-v1"
#: the most frequencies one document asks
MAXIMUM_FREQUENCIES = 1000
#: the values the per-frequency arrays may hold, F (3D + D + 3D) for D displacement/potential nodes
MAXIMUM_HARMONIC_VALUES = 40_000_000
HARMONIC_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "frequency": ("frequency", "frequencies", None, None),
    "displacement": ("displacement", "frequencies_nodes", None, ["x", "y", "z"]),
    "electric_potential": ("electric_potential", "frequencies_nodes", None, None),
    "reaction_force": ("reaction_force", "frequencies_nodes", None, ["x", "y", "z"]),
    "admittance": ("admittance", "frequencies", None, None),
}
MODES_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "resonant_frequency": ("resonant_frequency", "modes", None, None),
    "antiresonant_frequency": ("antiresonant_frequency", "modes", None, None),
    "electromechanical_coupling_squared": ("electromechanical_coupling_squared", "modes", None, None),
    "modal_assurance_criterion": ("modal_assurance_criterion", "modes", None, None),
    "pairing_status": (None, "modes", None, None),
    "mass_normalized_displacement": ("mass_normalized_displacement", "modes_nodes", None, ["x", "y", "z"]),
    "relative_residual": ("relative_residual", "modes", None, None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _type(doc):
    return next(iter(doc.si["physics"].values())).get("type") if doc.si is not None else None


# ----------------------------------------------------------------------------- slots

def _rows(kind, extra, refused_extra):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def lst(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)}]
    out += extra(p, q, obj, lst, refused)
    shared = {"prescribed_displacement": f"{kind} takes supports: {{boundary: \"fixed\" | \"roller\"}}",
              "prescribed_electric_potential": f"{kind} takes electrodes by boundary",
              "gravitational_acceleration": "give the weight as body_force_density",
              "force": "point loads are not supported; give a traction on a boundary",
              "plane": f"{kind} solves the 3d body; plane is a 2D key"}
    for key in ("mass_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient",
                "loss_factor", "damping_ratio"):
        shared[key] = NO_DAMPING
    out += [refused(key, message) for key, message in {**shared, **dict(refused_extra)}.items()]
    out.append(refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the "
                       "pressure above the surroundings)", "E-ABSOLUTE-AS-LOAD"))
    out += [refused(key, f"{kind} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, f"{kind} reads the full tensors elasticity_tensor, piezoelectric_stress_coefficient and "
                         "relative_permittivity from materials.<m>") for key in ("youngs_modulus", "poisson_ratio")]
    out += [refused(key, f"{kind} has no heat") for key in ("stress_free_temperature", "prescribed_temperature",
                                                           "inward_heat_flux", "convection", "heat_source_density",
                                                           "linear_expansion_coefficient")]
    return out


def _slots_modes():
    def extra(p, q, obj, lst, refused):
        return [q("mode_count", "mode_count", ("BC",), required=True),
                lst("ground_electrodes", required=True), {"pattern": f"{p}.ground_electrodes[]", "kind": "string"},
                {"pattern": f"{p}.terminal_electrode", "kind": "string", "required": True},
                lst("floating_electrodes", default=[], default_reason="structural default: no floating electrode"),
                {"pattern": f"{p}.floating_electrodes[]", "kind": "string"}]
    loads = f"{MODES} is a free-vibration (eigenvalue) study; it takes no loads"
    return _rows(MODES, extra, {"frequency": f"{MODES} computes the frequencies; a frequency belongs to "
                                             "piezoelectric.harmonic3d",
                                "electric_potential": f"{MODES} takes ground_electrodes, terminal_electrode and "
                                                      "floating_electrodes; the terminal is shorted and then opened",
                                "traction": loads, "gauge_pressure": loads, "body_force_density": loads,
                                "surface_charge_density": loads})


def _slots_harmonic():
    def extra(p, q, obj, lst, refused):
        return [q("frequency", "frequency", ("QS", "AV", "TA"), required=True),
                obj("electric_potential", required=True), q("electric_potential.*", "electric_potential"),
                lst("floating_electrodes", default=[], default_reason="structural default: no floating electrode"),
                {"pattern": f"{p}.floating_electrodes[]", "kind": "string"},
                obj("surface_charge_density"), q("surface_charge_density.*", "surface_charge_density"),
                obj("traction"), q("traction.*", "traction", ("SL", "TA")),
                obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
                q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
                  default_reason="absent: no body force (no value is assumed)")]
    words = f"{HARMONIC} answers at the given frequencies"
    damping = {key: HARMONIC_DAMPING for key in ("mass_proportional_damping_coefficient",
                                                 "stiffness_proportional_damping_coefficient", "loss_factor",
                                                 "damping_ratio", *LOSS_KEYS)}
    return _rows(HARMONIC, extra, {**damping,"mode_count": f"{words}; mode_count belongs to piezoelectric.modes3d",
                                   "ground_electrodes": f"{words}; give the electrodes' voltages in electric_potential",
                                   "terminal_electrode": f"{words}; give the electrodes' voltages in electric_potential"})


def _overrides(reads):
    results = {"save_fields": True, "plots": False}
    return [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": reads},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one study"}]


def _slots():
    return tuple(_slots_modes() + _slots_harmonic()
                 + _overrides({MODES: list(MATERIAL_KEYS), HARMONIC: list(MATERIAL_KEYS + LOSS_KEYS)}))


def _refuse_03(tree):
    physics = tree.get("physics") if isinstance(tree, dict) else None
    entry = next(iter(physics.values()), None) if isinstance(physics, dict) and physics else None
    kind = entry.get("type") if isinstance(entry, dict) and entry.get("type") in (MODES, HARMONIC) else MODES
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _validate_common(doc, kind):
    if doc.si is None:
        _refuse(f"{kind} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for key in MATERIAL_KEYS:
            if key not in materials[mname]:
                words = {"mass_density": "mass density", **pz._WORDS}[key]
                _refuse(f"{where}.{key}: {mname} gives no {words}; {kind} needs {key} for every material",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
        pz.material_tensors(doc, mname)
        if not float(materials[mname]["mass_density"]) > 0:
            _refuse(f"{where}.mass_density: must be positive", f"{where}.mass_density", "E-DOMAIN")
        for key in LOSS_KEYS if kind == HARMONIC else ():
            if key in materials[mname] and not 0 <= float(materials[mname][key]) <= 1:
                _refuse(f"{where}.{key}: a loss factor is between 0 and 1", f"{where}.{key}", "E-DOMAIN")
    for boundary in p.get("supports") or {}:
        m3._check_name(plan, comp, boundary, f"{path}.supports.{boundary}", "A support")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study.type: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")
    return name, p, path, plan, comp


def validate_modes3d(doc) -> None:
    name, p, path, plan, comp = _validate_common(doc, MODES)
    count = int(p["mode_count"])
    if not 1 <= count <= MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: give 1 to {MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    ground = list(p.get("ground_electrodes") or [])
    floating = list(p.get("floating_electrodes") or [])
    terminal = p["terminal_electrode"]
    if not ground:
        _refuse(f"{path}.ground_electrodes: give at least one electrode at 0 V (the potential needs one)",
                f"{path}.ground_electrodes", "E-KEY-MISSING")
    seen = {}
    for key, names in (("ground_electrodes", ground), ("floating_electrodes", floating)):
        for i, boundary in enumerate(names):
            where = f"{path}.{key}[{i}]"
            m3._check_name(plan, comp, boundary, where, "An electrode")
            if boundary in seen:
                _refuse(f"{where}: {boundary!r} is already in {seen[boundary]}; an electrode is listed once", where)
            seen[boundary] = key
    where = f"{path}.terminal_electrode"
    m3._check_name(plan, comp, terminal, where, "An electrode")
    if terminal in seen:
        _refuse(f"{where}: {terminal!r} is also in {seen[terminal]}; the terminal is shorted and then opened, so it is "
                "in neither list", where)
    m3.support_notes(doc, plan, comp, list(p.get("supports") or {}), path)


def harmonic_frequencies(p) -> list:
    """The physics entry's frequencies in Hz, in document order (one value or a tagged array)."""
    f = p["frequency"]
    return [float(v) for v in f] if isinstance(f, list) else [float(f)]


def validate_harmonic3d(doc) -> None:
    name, p, path, plan, comp = _validate_common(doc, HARMONIC)
    voltages = p.get("electric_potential") or {}
    if not voltages:
        _refuse(f"{path}.electric_potential: give at least one electrode with a voltage, such as {{\"z0\": "
                "\"0 V\"}} (floating electrodes do not fix the potential)", f"{path}.electric_potential",
                "E-KEY-MISSING")
    for boundary in voltages:
        m3._check_name(plan, comp, boundary, f"{path}.electric_potential.{boundary}", "An electrode")
    floating = list(p.get("floating_electrodes") or [])
    for i, boundary in enumerate(floating):
        where = f"{path}.floating_electrodes[{i}]"
        m3._check_name(plan, comp, boundary, where, "An electrode")
        if boundary in voltages:
            _refuse(f"{where}: {boundary!r} is also in electric_potential; an electrode either has a voltage or "
                    "floats", where)
        if boundary in floating[:i]:
            _refuse(f"{where}: {boundary!r} is listed twice", where)
    for boundary in p.get("surface_charge_density") or {}:
        where = f"{path}.surface_charge_density.{boundary}"
        m3._check_name(plan, comp, boundary, where, "A surface charge")
        if boundary in voltages or boundary in floating:
            _refuse(f"{where}: {boundary!r} is an electrode; an electrode's charge is a result, not a load", where)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        m3._check_name(plan, comp, boundary, f"{path}.traction.{boundary}", "A load")
        m3._vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        m3._check_name(plan, comp, boundary, f"{path}.gauge_pressure.{boundary}", "Pressure")
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        m3._vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    where = f"{path}.frequency"
    f = harmonic_frequencies(p)
    if not 1 <= len(f) <= MAXIMUM_FREQUENCIES:
        _refuse(f"{where}: give 1 to {MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", where, "E-DOMAIN")
    if any(not (v >= 0 and math.isfinite(v)) for v in f):
        _refuse(f"{where}: every frequency is finite and at least 0 Hz", where, "E-DOMAIN")
    if len(set(f)) != len(f):
        _refuse(f"{where}: each frequency once (a value is repeated)", where, "E-DOMAIN")
    if 0.0 in f and not p.get("supports"):
        _refuse(f"{where}: 0 Hz is a static solve and needs supports that hold every rigid motion; give supports "
                "or frequencies above 0 Hz", where, "E-DOMAIN")
    named = list(p.get("supports") or {}) + list(traction) + list(p.get("gauge_pressure") or {})
    m3.support_notes(doc, plan, comp, named, path)


# ----------------------------------------------------------------------------- solver inputs

def element_order(doc) -> int:
    return m3.element_order(doc)


def _tagged_inputs(doc, mesh, built, names):
    """``(mesh with a face tag for every name, {name: tag})``: a name that is a face tag of the mesh is that tag; any
    other is added as its own tag (its faces taken out of the tags they overlap), on a shallow copy. Two names that
    share a face are refused, at the second: name shared faces by one boundary."""
    name, _p = next(iter(doc.si["physics"].items()))
    extra, tags, owner = {}, {}, {}
    for key, where in names.items():
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        keys = thermal3d_natural.face_keys(faces)
        other = next((owner[f] for f in keys if f in owner), None)
        if other is not None:
            _refuse(f"{where}: {key!r} shares mesh faces with {other!r}; name the shared faces by one boundary (split the "
                    "selections so that they do not overlap, and give a shared part its conditions under one name)", where)
        owner.update(dict.fromkeys(keys, key))
        tags[key] = m3._tag(doc, mesh, built, key, extra)
    return m3.with_face_tags(mesh, extra), tags


def _support_values(doc, mesh, built, tags):
    """{tag: (u_x, u_y, u_z)}: 0 for each held component, None for a free one."""
    name, p = next(iter(doc.si["physics"].items()))
    out = {}
    for key, kind in (p.get("supports") or {}).items():
        where = f"physics.{name}.supports.{key}"
        if kind == "fixed":
            out[tags[key]] = (0.0, 0.0, 0.0)
        else:
            axis = m3._roller_axis(doc, mesh, thermal3d_natural.selection_faces(doc, mesh, built, key), where, key)
            out[tags[key]] = tuple(0.0 if c == axis else None for c in range(3))
    return out


def _held(doc, mesh, tagged, prescribed, route) -> bool:
    """Whether the supports ``{tag: (u_x, u_y, u_z)}`` hold every part of the mesh against its six rigid motions."""
    fixed = {(int(node), axis): 0.0 for tag, components in (prescribed or {}).items() for node in np.unique(tagged.faces_tagged(tag))
             for axis, value in enumerate(components) if value is not None}
    try:
        m3.check_rigid_motions(doc, mesh, fixed, route)
    except DocumentError:
        return False
    return True


def material_inputs(doc, mesh):
    table = t3._region_materials(doc, mesh)
    tensors = {r: pz.material_tensors(doc, mat) for r, mat in table.items()}
    materials = doc.si["materials"]
    return {"elasticity_tensor": {r: t[0] for r, t in tensors.items()},
            "piezoelectric_stress_coefficient": {r: t[1] for r, t in tensors.items()},
            "relative_permittivity": {r: t[2] for r, t in tensors.items()},
            "mass_density": {r: float(materials[mat]["mass_density"]) for r, mat in table.items()}}


def _check_size(doc, mesh):
    if element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, min(m3.MAXIMUM_UNKNOWNS_P2, m3.MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
        return quadratic
    m3.check_size(mesh, m3._modes_bound())
    return None


def modes_inputs(doc, mesh, built):
    """``(the mesh the tags are on, keyword arguments of solve_piezoelectric_modes_3d with the terminal shorted,
    the same with it open)``."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    names = {key: f"{path}.supports.{key}" for key in (p.get("supports") or {})}
    for key in ("ground_electrodes", "floating_electrodes"):
        names.update({b: f"{path}.{key}[{i}]" for i, b in enumerate(p.get(key) or [])})
    names[p["terminal_electrode"]] = f"{path}.terminal_electrode"
    tagged, tags = _tagged_inputs(doc, mesh, built, names)
    electrodes = {b: (tags[b], 0.0) for b in p.get("ground_electrodes") or []}
    electrodes.update({b: (tags[b], None) for b in p.get("floating_electrodes") or []})
    base = {**material_inputs(doc, mesh), "prescribed_displacement": _support_values(doc, mesh, built, tags) or None,
            "mode_count": int(p["mode_count"]), "element_order": element_order(doc)}
    terminal = p["terminal_electrode"]
    short = {**base, "electrodes": {**electrodes, terminal: (tags[terminal], 0.0)}}
    open_ = {**base, "electrodes": {**electrodes, terminal: (tags[terminal], None)}}
    return tagged, short, open_


def harmonic_inputs(doc, mesh, built):
    """``(the mesh the tags are on, keyword arguments of solve_piezoelectric_harmonic_3d)``: supports,
    electrodes, surface charge, traction and gauge pressure as face tags; a gauge pressure p on a plane face normal
    to axis a is the constant traction -p s e_a (s the outward sign along a)."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    names = {key: f"{path}.supports.{key}" for key in (p.get("supports") or {})}
    for key in ("electric_potential", "surface_charge_density", "traction", "gauge_pressure"):
        names.update({b: f"{path}.{key}.{b}" for b in (p.get(key) or {})})
    names.update({b: f"{path}.floating_electrodes[{i}]" for i, b in enumerate(p.get("floating_electrodes") or [])})
    tagged, tags = _tagged_inputs(doc, mesh, built, names)
    electrodes = {b: (tags[b], float(v)) for b, v in (p.get("electric_potential") or {}).items()}
    electrodes.update({b: (tags[b], None) for b in p.get("floating_electrodes") or []})
    traction = {tags[b]: [float(v) for v in vector] for b, vector in (p.get("traction") or {}).items()}
    for key, value in (p.get("gauge_pressure") or {}).items():
        where = f"{path}.gauge_pressure.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        axis = m3.plane_axis(mesh, faces) if len(faces) else None
        signs = m3._outward_signs(mesh, faces, axis) if axis is not None else np.zeros(0)
        if axis is None or not np.all(signs == signs[0]):
            _refuse(f"{where}: a pressure needs one plane face normal to x, y or z; {key} is not one (give a "
                    "traction)", where)
        t = [0.0, 0.0, 0.0]
        t[axis] = -float(value) * float(signs[0])
        traction[tags[key]] = t
    charge = {tags[b]: float(v) for b, v in (p.get("surface_charge_density") or {}).items()}
    body = p.get("body_force_density")
    table, materials = t3._region_materials(doc, mesh), doc.si["materials"]
    losses = {key: {r: float(materials[mat].get(key, 0.0)) for r, mat in table.items()} for key in LOSS_KEYS}
    kwargs = {**material_inputs(doc, mesh),
              **{key: value for key, value in losses.items() if any(v > 0 for v in value.values())},
              "frequency": np.array(harmonic_frequencies(p), dtype=float), "electrodes": electrodes,
              "prescribed_displacement": _support_values(doc, mesh, built, tags) or None,
              "traction": traction or None, "surface_charge_density": charge or None,
              "body_force_density": None if body is None else [float(v) for v in body],
              "element_order": element_order(doc)}
    return tagged, kwargs


def driven_electrode(p):
    """The one electrode at a nonzero voltage, or None when there are none or several (no admittance then)."""
    driven = [b for b, v in (p.get("electric_potential") or {}).items() if float(v) != 0.0]
    return driven[0] if len(driven) == 1 else None


def _check_harmonic_size(doc, mesh, quadratic):
    name, p = next(iter(doc.si["physics"].items()))
    nodes = int(mesh.num_nodes if quadratic is None else quadratic.num_nodes)
    count = len(harmonic_frequencies(p))
    values = count * 7 * nodes
    if values > MAXIMUM_HARMONIC_VALUES:
        where = f"physics.{name}.frequency"
        _refuse(f"{where}: {count} frequencies on this mesh hold {values:,} values in the displacement, potential and "
                f"reaction arrays, above {MAXIMUM_HARMONIC_VALUES:,}; give fewer frequencies or a coarser mesh",
                where, "E-DOMAIN")


def pair_modes(short_shapes, open_shapes, f_short, f_open, rigid_below=0.0):
    """``(MAC (K,), status (K,), coupling squared (K,), partner (K,), MAC of all pairs (K, K))``.

    MAC = |a.b|^2/(|a|^2 |b|^2) of the flattened displacement shapes. ``partner[k]`` is the open-circuit mode of the k-th
    short-circuit one: the pairing with the largest sum of MAC, not the order, because a strongly coupled mode passes others when the
    terminal opens. Modes of one frequency (``SAME_FREQUENCY``) have no shapes of their own, so for a mode that keeps its frequency the MAC with all
    open modes of that frequency counts. A rigid-body mode (f_r below ``RIGID_FRACTION`` of the largest f_a, or below ``rigid_below``) keeps its index; it and an
    ambiguous pair (MAC below ``PAIRING_MAC``, or f_a below f_r) get 0 for the coupling."""
    from scipy.optimize import linear_sum_assignment
    count = len(f_short)
    a = np.asarray(short_shapes, dtype=float).reshape(count, -1)
    b = np.asarray(open_shapes, dtype=float).reshape(count, -1)
    na, nb = np.einsum("kd,kd->k", a, a), np.einsum("kd,kd->k", b, b)
    # |a.b|^2 <= |a|^2 |b|^2 (Cauchy-Schwarz): a value a rounding error above 1 is 1
    every = np.clip((a @ b.T) ** 2 / np.maximum(np.outer(na, nb), np.finfo(float).tiny), 0.0, 1.0)
    f_short, f_open = np.asarray(f_short, dtype=float), np.asarray(f_open, dtype=float)
    top = float(np.max(f_open, initial=0.0))
    rigid = f_short < max(RIGID_FRACTION * top, rigid_below)
    partner = np.arange(count)
    elastic = np.flatnonzero(~rigid)
    if np.any(every[elastic, elastic] < PAIRING_MAC):
        left = np.arange(count)[int(rigid.sum()):]                  # both lists ascend: the open rigid-body modes are the first ones too
        rows, columns = linear_sum_assignment(-every[np.ix_(elastic, left)])
        partner[elastic[rows]] = left[columns]
    mac = np.einsum("kd,kd->k", a, b[partner]) ** 2 / np.maximum(na * nb[partner], np.finfo(float).tiny)
    mac = np.clip(mac, 0.0, 1.0)
    for k in elastic[mac[elastic] < PAIRING_MAC]:
        same = np.abs(f_open - f_short[k]) <= SAME_FREQUENCY * f_short[k]
        if same[partner[k]]:
            mac[k] = min(1.0, float(every[k, same].sum()))
    f_partner = f_open[partner]
    ambiguous = (mac < PAIRING_MAC) | (f_partner < f_short * (1 - SAME_FREQUENCY))
    status = np.where(rigid, RIGID, np.where(ambiguous, AMBIGUOUS, PAIRED))
    k2 = np.where(status == PAIRED, 1.0 - (f_short / np.where(f_partner > 0, f_partner, 1.0)) ** 2, 0.0)
    return mac, status.astype(np.int64), np.clip(k2, 0.0, None), partner, every


# ----------------------------------------------------------------------------- running

def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run_modes3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_modes(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_piezoelectric_modes3d(doc, mesh, verbose=True):
    """Solve a ``piezoelectric.modes3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or its
    ``mesh3d_from_arrays`` read-back); ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_piezoelectric_modes3d", MODES)
    return _solve_modes(doc, mesh, route, built, 0.0, verbose)


def check_piezoelectric_modes3d(document, mesh) -> None:
    """Refuse a ``piezoelectric.modes3d`` document on a mesh as ``run`` refuses it before the solve."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "check_piezoelectric_modes3d", MODES)
    _check_size(doc, mesh)
    modes_inputs(doc, mesh, built)


def run_harmonic3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_harmonic(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_piezoelectric_harmonic3d(doc, mesh, verbose=True):
    """Solve a ``piezoelectric.harmonic3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or its
    ``mesh3d_from_arrays`` read-back); ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_piezoelectric_harmonic3d", HARMONIC)
    return _solve_harmonic(doc, mesh, route, built, 0.0, verbose)


def check_piezoelectric_harmonic3d(document, mesh) -> None:
    """Refuse a ``piezoelectric.harmonic3d`` document on a mesh as ``run`` refuses it before the solve."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "check_piezoelectric_harmonic3d", HARMONIC)
    _check_harmonic_size(doc, mesh, _check_size(doc, mesh))
    harmonic_inputs(doc, mesh, built)


def _engine_refusal(path, exc, what):
    text = str(exc)
    if "is singular at" in text:
        _refuse(f"{path}.frequency: {text}; the solve is lossless, so move the frequency off the resonance",
                f"{path}.frequency", "E-DOMAIN")
    if "free to translate and rotate" in text or "leaves a rigid-body mode" in text:
        _refuse(f"{path}.supports: {text}", f"{path}.supports", "E-DOMAIN")
    if "mode_count must not exceed" in text:
        _refuse(f"{path}.mode_count: {text}", f"{path}.mode_count", "E-DOMAIN")
    if "nonfinite" in text or "not finite" in text:
        _refuse(f"{path}: the {what} is not finite; check the material tensors and the mass density", path, "E-DOMAIN")
    if "share the node" in text or "share a node" in text:
        _refuse(f"{path}: two electrodes share mesh nodes (adjacent boundaries); an electrode is one boundary that "
                "touches no other electrode", path)
    raise DocumentError(f"{path}: the {what} failed: {text}", path=path, code="E-CONTRACT") from exc


def _solve_modes(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.piezoelectric3d import solve_piezoelectric_modes_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = _check_size(doc, mesh)
    tagged, short, open_ = modes_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    solved = []
    for kwargs in (short, open_):
        try:                                             # the open modes are the same shapes: one diagnostic
            with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
                solved.append(solve_piezoelectric_modes_3d(tagged, **kwargs))
        except ValueError as exc:
            _engine_refusal(path, exc, "piezoelectric modal solve")
    t_solve = time.perf_counter() - t0
    stiffness, density = ([np.asarray(v, dtype=float) for v in (x.values() if isinstance(x, dict) else [x])]
                          for x in (short["elasticity_tensor"], short["mass_density"]))
    speed = np.sqrt(max(v.max() for v in stiffness) / min(v.min() for v in density))
    # a body held against every rigid motion has none, however softly it is held
    rigid_below = 0.0 if _held(doc, mesh, tagged, short["prescribed_displacement"], route) else (
        RIGID_SCALE * float(speed / np.linalg.norm(np.ptp(mesh.nodes, axis=0))))
    result = Modes3DRunResult(doc, mesh, solved[0], solved[1], route, {"mesh": t_mesh, "solve": t_solve}, built,
                              quadratic, rigid_below)
    rows = [f"  {k + 1}: f_r {fr:.10g} Hz, " + (f"pairing ambiguous: {result.unpaired_reason(k)}" if st == AMBIGUOUS else
            f"f_a {fa:.10g} Hz, MAC {mac:.6f}, " + (f"k_eff {np.sqrt(k2):.8f}" if st == PAIRED else STATUS_WORDS[int(st)] + result.only_rigid()))
            for k, (fr, fa, mac, st, k2) in enumerate(zip(result.resonant_frequency, result.antiresonant_frequency,
                                                          result.mac, result.status, result.coupling_squared))]
    printed = [doc.summary(), "modes (short circuit f_r, open circuit f_a):", *rows]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _solve_harmonic(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic = _check_size(doc, mesh)
    _check_harmonic_size(doc, mesh, quadratic)
    tagged, kwargs = harmonic_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
            response = solve_piezoelectric_harmonic_3d(tagged, **kwargs)
    except ValueError as exc:
        _engine_refusal(path, exc, "piezoelectric harmonic solve")
    if not all(np.isfinite(np.asarray(a)).all() for a in (response.displacement, response.electric_potential,
                                                           response.reaction_force)):
        _refuse(f"{path}: the harmonic solve is not finite; check the materials, the loads and the frequencies",
                path, "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    result = Harmonic3DRunResult(doc, mesh, response, route, {"mesh": t_mesh, "solve": t_solve}, built, quadratic)
    rows = []
    for j, f in enumerate(response.frequency):
        row = f"  {f:.10g} Hz: max |u| {result.maximum_displacement_amplitude[j]:.6g} m"
        if result.driven is not None:
            y = result.admittance[j]
            row += f", Y {y.real:.6g}{y.imag:+.6g}i S"
        rows.append(row)
    printed = [doc.summary(), "harmonic response:", *rows]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class Harmonic3DRunResult:
    """The result of a ``piezoelectric.harmonic3d`` run: the mesh and galerkin's ``PiezoelectricHarmonic3DResult``
    (``response``); with one electrode at a nonzero voltage, its admittance Y = I / V (I the current into it,
    -i omega Q) and impedance Z = 1 / Y."""

    result_format = RESULT_FORMAT_HARMONIC
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, response, route, timings, built=None, quadratic=None):
        self.doc, self.mesh, self.response, self.route = doc, mesh, response, route
        self.timings, self.built, self.quadratic = timings, built, quadratic
        _name, p = next(iter(doc.si["physics"].items()))
        self.driven = driven_electrode(p)
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_HARMONIC if self.quadratic is None else FIELD_LAYOUT_HARMONIC_P2

    @property
    def frequency(self):
        return np.asarray(self.response.frequency)

    @property
    def charge(self) -> dict:
        return {k: np.asarray(v) for k, v in self.response.charge.items()}

    @property
    def electrode_current(self) -> dict:
        return {k: np.asarray(v) for k, v in self.response.electrode_current.items()}

    @property
    def admittance(self):
        """S, per frequency: I / V of the driven electrode; None without exactly one driven electrode."""
        if self.driven is None:
            return None
        _name, p = next(iter(self.doc.si["physics"].items()))
        volts = float(p["electric_potential"][self.driven])
        return np.asarray(self.response.electrode_current[self.driven], dtype=complex) / volts

    @property
    def impedance(self):
        """Ohm, per frequency: 1 / Y; None where Y is 0 (at 0 Hz) or without a driven electrode."""
        y = self.admittance
        if y is None:
            return None
        return [None if v == 0 else 1.0 / v for v in y]

    @property
    def maximum_displacement_amplitude(self):
        u = np.abs(np.asarray(self.response.displacement))
        return np.sqrt(np.einsum("fdi,fdi->fd", u, u)).max(axis=1)

    def arrays(self) -> dict:
        tets = self.mesh.tets if self.quadratic is None else self.quadratic.tets
        r = self.response
        out = {"node_coordinates": np.asarray(r.dof_coordinates, dtype=float),
               "tetrahedra": np.asarray(tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "frequency": np.asarray(r.frequency, dtype=float),
               "displacement": np.asarray(r.displacement),
               "electric_potential": np.asarray(r.electric_potential),
               "reaction_force": np.asarray(r.reaction_force)}
        if self.driven is not None:
            out["admittance"] = np.asarray(self.admittance, dtype=complex)
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, cv = results_common.value_object, results_common.complex_value
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": HARMONIC_FIELDS[k][0], "location": HARMONIC_FIELDS[k][1], "time_axis": None,
                      "shape": list(a.shape), "components": HARMONIC_FIELDS[k][3]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": HARMONIC,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "time_convention": results_common.TIME_CONVENTION,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_echo(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        if self.quadratic is not None:
            result["element_order"] = 2
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["supports"] = dict(p.get("supports") or {})
        result["electric_potential"] = {b: vo(float(v), "electric_potential")
                                        for b, v in (p.get("electric_potential") or {}).items()}
        result["floating_electrodes"] = list(p.get("floating_electrodes") or [])
        result["driven_electrode"] = self.driven
        if self.driven is None:
            result["admittance_reason"] = ("no admittance: give exactly one electrode at a nonzero voltage (the "
                                           "others at 0 V or floating)")
        y, z = self.admittance, self.impedance
        amplitude = self.maximum_displacement_amplitude
        rows = []
        for j, f in enumerate(self.response.frequency):
            row = {"index": j + 1, "frequency": vo(float(f), "frequency"),
                   "maximum_displacement_amplitude": vo(float(amplitude[j]), "displacement"),
                   # a lossless solve with real inputs: the charge and the potentials are real
                   "charge": {k: vo(float(np.real(v[j])), "charge") for k, v in self.response.charge.items()},
                   "electrode_potential": {k: vo(float(np.real(v[j])), "electrode_potential")
                                           for k, v in self.response.electrode_potential.items()}}
            if y is not None:
                row["admittance"] = cv(complex(y[j]), "admittance")
                row["impedance"] = None if z[j] is None else cv(complex(z[j]), "impedance")
            rows.append(row)
        result["frequencies"] = rows
        results_common.dumps_summary(result)
        return result


def summary_harmonic3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    f = harmonic_frequencies(p)
    driven = driven_electrode(p)
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: lossless piezoelectric harmonic response at {len(f)} frequency value(s), on a 3d "
        "component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {element_order(doc)}",
        f"  supports {dict(p.get('supports') or {})}; electrodes {list(p.get('electric_potential') or {})}, floating "
        f"{list(p.get('floating_electrodes') or [])}; admittance of "
        + (repr(driven) if driven is not None else "none (not exactly one driven electrode)"),
        f"  result: {RESULT_FORMAT_HARMONIC}; layout: "
        f"{FIELD_LAYOUT_HARMONIC if element_order(doc) == 1 else FIELD_LAYOUT_HARMONIC_P2}"])


class Modes3DRunResult:
    """The result of a ``piezoelectric.modes3d`` run: the mesh, galerkin's ``PiezoelectricModes3DResult`` with the
    terminal shorted (``short``) and open (``open``), and the pairing."""

    result_format = RESULT_FORMAT_MODES
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, short, open_, route, timings, built=None, quadratic=None, rigid_below=0.0):
        self.doc, self.mesh, self.short, self.open, self.route = doc, mesh, short, open_, route
        self.timings, self.built, self.quadratic = timings, built, quadratic
        self.mac, self.status, self.coupling_squared, self.partner, self.every_mac = pair_modes(
            short.mass_normalized_displacement, open_.mass_normalized_displacement, short.frequency, open_.frequency, rigid_below)
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT_MODES if self.quadratic is None else FIELD_LAYOUT_MODES_P2

    @property
    def resonant_frequency(self):
        return np.asarray(self.short.frequency)

    @property
    def antiresonant_frequency(self):
        """f_a of the open-circuit mode paired with each resonance."""
        return np.asarray(self.open.frequency)[self.partner]

    def only_rigid(self):
        """What to do when every mode computed is a rigid motion."""
        return "; every mode computed is a rigid motion, of which a free body has six: raise mode_count" if np.all(self.status == RIGID) else ""

    def unpaired_reason(self, k):
        """Why mode ``k`` (from 0) has no partner, and what to do."""
        f_open, row = np.asarray(self.open.frequency), self.every_mac[k]
        f_short, f_partner = float(self.short.frequency[k]), float(f_open[self.partner[k]])
        if self.mac[k] >= PAIRING_MAC:
            return (f"the open-circuit mode of this shape (MAC {self.mac[k]:.2f}) lies {100*(1 - f_partner/f_short):.2g} % below it, at {f_partner:.6g} Hz: a strongly "
                    "coupled mode has passed this one and pushed it down, so its coupling is small and does not follow from these two frequencies")
        if row.sum() < SMALL_PART or abs(f_open[-1] - f_short) <= SAME_FREQUENCY*f_short:      # or the last one of several modes of one frequency
            return (f"the {len(row)} open-circuit modes computed hold {100*row.sum():.0f} % of this shape; its partner probably lies above {f_open[-1]:.6g} Hz, "
                    "the highest one computed: raise mode_count")
        parts = [f"{row[j]:.2f} at {f_open[j]:.6g} Hz" for j in np.argsort(-row, kind="stable")[:4] if row[j] > 0.05]
        return (f"opening the terminal mixes this mode with others (MAC {', '.join(parts)}; {PAIRING_MAC} is needed), so no single antiresonance belongs to it. "
                "Read the resonance and the antiresonance from the impedance of piezoelectric.harmonic3d")

    @property
    def effective_coupling_factor(self):
        """k_eff per pair; NaN where the pair is a rigid-body mode or ambiguous."""
        return np.where(self.status == PAIRED, np.sqrt(self.coupling_squared), np.nan)

    def arrays(self) -> dict:
        tets = self.mesh.tets if self.quadratic is None else self.quadratic.tets
        return {"node_coordinates": np.asarray(self.short.dof_coordinates, dtype=float),
                "tetrahedra": np.asarray(tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "resonant_frequency": np.asarray(self.short.frequency, dtype=float),
                "antiresonant_frequency": np.asarray(self.antiresonant_frequency, dtype=float),
                "electromechanical_coupling_squared": np.asarray(self.coupling_squared, dtype=float),
                "modal_assurance_criterion": np.asarray(self.mac, dtype=float),
                "pairing_status": np.asarray(self.status, dtype=np.int64),
                "mass_normalized_displacement": np.asarray(self.short.mass_normalized_displacement, dtype=float),
                "relative_residual": np.asarray(self.short.relative_residual, dtype=float)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": MODES_FIELDS[k][0], "location": MODES_FIELDS[k][1], "time_axis": None,
                      "shape": list(a.shape), "components": MODES_FIELDS[k][3]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": MODES,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_echo(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        if self.quadratic is not None:
            result["element_order"] = 2
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["supports"] = dict(p.get("supports") or {})
        result["ground_electrodes"] = list(p.get("ground_electrodes") or [])
        result["terminal_electrode"] = p["terminal_electrode"]
        result["floating_electrodes"] = list(p.get("floating_electrodes") or [])
        result["pairing"] = {"rule": "shape", "mac_threshold": PAIRING_MAC, "rigid_fraction": RIGID_FRACTION}
        modes = []
        for k in range(len(self.status)):
            status = int(self.status[k])
            item = {"index": k + 1, "resonant_frequency": vo(float(self.resonant_frequency[k]), "resonant_frequency"),
                    "antiresonant_frequency": vo(float(self.antiresonant_frequency[k]), "antiresonant_frequency"),
                    "modal_assurance_criterion": float(self.mac[k]), "pairing": STATUS_WORDS[status]}
            if status == PAIRED:
                item["electromechanical_coupling_factor"] = vo(float(np.sqrt(self.coupling_squared[k])),
                                                               "electromechanical_coupling_factor")
            else:
                item["electromechanical_coupling_factor"] = None
                item["reason"] = (f"pairing ambiguous: {self.unpaired_reason(k)}" if status == AMBIGUOUS else "rigid-body mode (no coupling factor)" + self.only_rigid())
            modes.append(item)
        result["modes"] = modes
        result["maximum_relative_residual"] = float(max(np.max(self.short.relative_residual),
                                                        np.max(self.open.relative_residual)))
        results_common.dumps_summary(result)
        return result


def summary_modes3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: piezoelectric modes, terminal {p['terminal_electrode']!r} shorted (f_r) and open (f_a), "
        f"{int(p['mode_count'])} mode(s), on a 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {element_order(doc)}",
        f"  supports {dict(p.get('supports') or {})}; ground {list(p.get('ground_electrodes') or [])}; floating "
        f"{list(p.get('floating_electrodes') or [])}",
        f"  result: {RESULT_FORMAT_MODES}; layout: "
        f"{FIELD_LAYOUT_MODES if element_order(doc) == 1 else FIELD_LAYOUT_MODES_P2}"])


# ============================================================================= the kind

def _by_type(modes, harmonic):
    def pick(doc, *args, **kwargs):
        return {MODES: modes, HARMONIC: harmonic}.get(_type(doc), modes)(doc, *args, **kwargs)
    return pick


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({MODES, HARMONIC}), precedence=55,
    validate=_by_type(validate_modes3d, validate_harmonic3d), run=_by_type(run_modes3d, run_harmonic3d),
    summary=_by_type(summary_modes3d, summary_harmonic3d),
    result_types=(Modes3DRunResult, Harmonic3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for piezoelectric.modes3d and "
                  "piezoelectric.harmonic3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
