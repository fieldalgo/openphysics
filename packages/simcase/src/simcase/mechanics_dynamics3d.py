# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Modal response of a supported ``3d`` component to a base excitation, and its vibration under static load
(format 0.3): the kind ``structural_dynamics3d``.

``mechanics.response_spectrum3d`` calls ``galerkin.response_spectrum3d.solve_response_spectrum_3d``: the peak response
to a design spectrum along one base direction, the modal peaks combined by SRSS or CQC, with an optional missing-mass
correction at the zero-period acceleration.

``mechanics.random_vibration3d`` calls ``galerkin.random_vibration3d.solve_random_vibration_3d``: the RMS response to
one random base acceleration given by its one-sided power spectral density, and the response densities at named points.
A point is a mesh node: any other place is refused with the nearest node, not moved there.

Geometry, mesh routes, supports, materials (``youngs_modulus``, ``poisson_ratio``, ``mass_density``) and the size bound
are those of ``mechanics.modes3d``. Every supported component moves with the base. The engine's arrays are saved
unchanged: a run and the direct engine call on the same mesh agree bit for bit.

``mechanics.prestressed_modes3d`` calls ``galerkin.prestressed_modes3d.solve_prestressed_modes_3d``: the natural
frequencies under the stress of static loads. The loads, the steady heat of a thermal prestress and the element orders
are those of ``mechanics.buckling3d``; ``prestress_supports`` replaces ``supports`` in the static solve.
"""

from __future__ import annotations

import math
import time

import numpy as np

from . import mechanics3d as m3, prestress_notes, thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "structural_dynamics3d"
SPECTRUM = "mechanics.response_spectrum3d"
RESULT_FORMAT_SPECTRUM = "mechanics.response_spectrum3d-result-v1"
FIELD_LAYOUT_SPECTRUM = "response-spectrum3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_SPECTRUM_P2 = "response-spectrum3d-p2-node-tet-regions-v1"      # element_order 2: every ten-node dof
RANDOM = "mechanics.random_vibration3d"
RESULT_FORMAT_RANDOM = "mechanics.random_vibration3d-result-v1"
FIELD_LAYOUT_RANDOM = "random-vibration3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_RANDOM_P2 = "random-vibration3d-p2-node-tet-regions-v1"      # element_order 2: every ten-node dof
PRESTRESSED = "mechanics.prestressed_modes3d"
RESULT_FORMAT_PRESTRESSED = "mechanics.prestressed_modes3d-result-v1"
FIELD_LAYOUT_PRESTRESSED = "prestressed-modes3d-p1-node-regions-v1"
FIELD_LAYOUT_PRESTRESSED_P2 = "prestressed-modes3d-p2-node-regions-v1"
MATERIAL_KEYS = m3.MODES_KEYS
RAYLEIGH_KEYS = m3.DAMPING_KEYS
#: galerkin's default number of integration points across the half-power bandwidth of the least damped mode
POINTS_PER_BANDWIDTH = 8
#: a response point must agree with a mesh node within this fraction of the mesh's largest extent
POINT_TOLERANCE = 1e-9
COMBINATIONS = ("srss", "cqc")
#: the doubles the per-mode arrays may hold: about 400 MB at 8 bytes each
MAXIMUM_MODAL_VALUES = 50_000_000
#: a response spectrum whose modes carry less than this share of the total mass, with no zero-period acceleration
#: (absent or 0) to correct for the rest, is reported (W-MODES-INCOMPLETE)
MASS_SHARE = 0.90
MODES_INCOMPLETE = "W-MODES-INCOMPLETE"
AXES = ("x", "y", "z")
_XYZ = list(AXES)
_T = list(m3._T)
#: the arrays both types save for the mesh: name -> (registry quantity or None, location, components)
MESH_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", _XYZ),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}
#: the engine's arrays of a response spectrum: saved name -> (the engine's name, registry quantity, location,
#: components). The saved names are registry names, so a frequency is ``frequency`` as in mechanics.modes3d, and the
#: engine's ``residual_`` arrays, the response of the mass the modes leave out, are ``missing_mass_`` (a residual
#: stress is something else)
SPECTRUM_FIELDS = {
    "frequency": ("natural_frequency", "frequency", "modes", None),
    "participation_factor": ("participation_factor", "participation_factor", "modes", None),
    "effective_mass": ("effective_mass", "effective_mass", "modes", None),
    "effective_mass_ratio": ("effective_mass_ratio", "effective_mass_ratio", "modes", None),
    "cumulative_effective_mass_ratio": ("cumulative_effective_mass_ratio", "cumulative_effective_mass_ratio", "modes",
                                        None),
    "spectral_acceleration": ("spectral_acceleration", "spectral_acceleration", "modes", None),
    "modal_coordinate": ("modal_coordinate", "modal_coordinate", "modes", None),
    "modal_displacement": ("modal_displacement", "modal_displacement", "modes_nodes", _XYZ),
    "modal_stress": ("modal_stress", "modal_stress", "modes_tetrahedra", _T),
    "modal_reaction_force": ("modal_reaction_force", "modal_reaction_force", "modes_nodes", _XYZ),
    "modal_base_shear": ("modal_base_shear", "modal_base_shear", "modes", _XYZ),
    "displacement": ("displacement", "displacement", "nodes", _XYZ),
    "stress": ("stress", "stress", "tetrahedra", [f"stress_{c}" for c in _T]),
    "reaction_force": ("reaction_force", "reaction_force", "nodes", _XYZ),
    "base_shear": ("base_shear", "base_shear", "global", _XYZ),
}
#: and those of the missing-mass correction, saved with a zero-period acceleration only
MISSING_MASS_FIELDS = {
    "missing_mass_displacement": ("residual_displacement", "missing_mass_displacement", "nodes", _XYZ),
    "missing_mass_stress": ("residual_stress", "missing_mass_stress", "tetrahedra", [f"stress_{c}" for c in _T]),
    "missing_mass_reaction_force": ("residual_reaction_force", "missing_mass_reaction_force", "nodes", _XYZ),
    "missing_mass_base_shear": ("residual_base_shear", "missing_mass_base_shear", "global", _XYZ),
}
#: the engine's arrays of a random vibration, in the same form; ``frequency`` is the integration grid
RANDOM_FIELDS = {
    "frequency": ("frequency", "frequency", "frequencies", None),
    "base_acceleration_spectral_density": ("base_acceleration_spectral_density", "base_acceleration_spectral_density",
                                           "frequencies", None),
    "modal_frequency": ("natural_frequency", "modal_frequency", "modes", None),
    "modal_damping_ratio": ("modal_damping_ratio", "modal_damping_ratio", "modes", None),
    "participation_factor": ("participation_factor", "participation_factor", "modes", None),
    "effective_mass": ("effective_mass", "effective_mass", "modes", None),
    "rms_displacement": ("rms_displacement", "rms_displacement", "nodes", _XYZ),
    "rms_acceleration": ("rms_acceleration", "rms_acceleration", "nodes", _XYZ),
    "rms_stress": ("rms_stress", "rms_stress", "tetrahedra", [f"stress_{c}" for c in _T]),
}
#: and those at the response points, saved when the document names points
POINT_FIELDS = {
    "response_node_ids": ("response_nodes", None, "response_points", None),
    "displacement_spectral_density": ("displacement_spectral_density", "displacement_spectral_density",
                                      "frequencies_response_points", _XYZ),
    "acceleration_spectral_density": ("acceleration_spectral_density", "acceleration_spectral_density",
                                      "frequencies_response_points", _XYZ),
}
#: the engine's arrays of the modes under static load
PRESTRESSED_FIELDS = {
    "frequency": ("frequency", "frequency", "modes", None),
    "mass_normalized_displacement": ("mass_normalized_displacement", "mass_normalized_displacement", "modes_nodes",
                                     _XYZ),
    "relative_residual": ("relative_residual", "relative_residual", "modes", None),
}
#: and the arrays beside the engine's: what the static solve holds, and the temperature of a thermal prestress
PRESTRESS_FIELDS = {
    "prestress_prescribed_node_ids": (None, "prestress_prescribed_dofs", None),
    "prestress_prescribed_components": (None, "prestress_prescribed_dofs", None),
    "temperature": ("temperature", "nodes", None),
}
NO_LOAD = (f"{PRESTRESSED} needs a static load: give a traction, a gauge_pressure, a body_force_density or a thermal "
           "prestress (stress_free_temperature with prescribed_temperature, inward_heat_flux, convection or "
           "heat_source_density); without a load use mechanics.modes3d")
#: what the summary says about the frequencies without the load
UNLOADED = ("this result holds the loaded frequencies only; to see what the load changed, run the same document with "
            "body_force_density [0, 0, 0] N/m^3 as its only load")
UNLOADED_P1 = "; mechanics.modes3d gives the same at element_order 1"


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _type(doc):
    return next(iter(doc.si["physics"].values())).get("type") if doc.si is not None else None


# ----------------------------------------------------------------------------- slots

def _rows(kind, extra, refused_extra):
    """The physics rows of ``kind``: the shared keys, ``extra`` rows and the refusals."""
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           q("mode_count", "mode_count", ("BC",), required=True),
           q("excitation_direction", "excitation_direction", ("SL",), required=True),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)}]
    out += extra(p, q, obj, refused)
    base = f"{kind} shakes the supports; it takes no load on the body"
    shared = {key: base for key in ("traction", "gauge_pressure", "body_force_density", "force",
                                    "gravitational_acceleration", "prescribed_displacement")}
    shared["plane"] = f"{kind} solves the 3d body; plane is a 2D key"
    out += [refused(key, message) for key, message in {**shared, **refused_extra}.items()]
    out.append(refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the "
                       "pressure above the surroundings)", "E-ABSOLUTE-AS-LOAD"))
    out += [refused(key, f"{kind} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, f"{kind} has no heat") for key in ("stress_free_temperature", "prescribed_temperature",
                                                           "inward_heat_flux", "convection", "heat_source_density",
                                                           "linear_expansion_coefficient")]
    return out


def _slots_spectrum():
    def extra(p, q, obj, refused):
        d = "design_spectrum"
        return [obj(d, required=True),
                q(f"{d}.modal_damping_ratio", "modal_damping_ratio", ("BD", "AV"), required=True),
                q(f"{d}.frequency", "frequency", ("TA",)), q(f"{d}.period", "period", ("TA",)),
                q(f"{d}.spectral_acceleration", "spectral_acceleration", ("TA",)),
                q(f"{d}.spectral_displacement", "spectral_displacement", ("TA",)),
                {"pattern": f"{p}.combination", "kind": "enum", "values": list(COMBINATIONS), "required": True},
                q("zero_period_acceleration", "zero_period_acceleration", default=None,
                  default_reason="absent: no missing-mass correction")]
    inside = f"{SPECTRUM} reads the spectrum from design_spectrum: write design_spectrum."
    rayleigh = (f"{SPECTRUM} takes every mode at the spectrum's own damping; give design_spectrum.modal_damping_ratio")
    return _rows(SPECTRUM, extra, {
        **{key: inside + key for key in ("frequency", "period", "spectral_acceleration", "spectral_displacement",
                                         "modal_damping_ratio")},
        "mass_proportional_damping_coefficient": rayleigh, "stiffness_proportional_damping_coefficient": rayleigh,
        "base_acceleration_spectral_density": f"{SPECTRUM} takes a design spectrum of peak responses, not a power "
                                              "spectral density"})


def _slots_random():
    def extra(p, q, obj, refused):
        return [q("frequency", "frequency", ("TA",), required=True),
                q("base_acceleration_spectral_density", "base_acceleration_spectral_density", ("TA",), required=True),
                q("modal_damping_ratio", "modal_damping_ratio", ("BD", "AV", "SL", "TA")),
                *[q(key, key) for key in RAYLEIGH_KEYS],
                obj("response_points"), q("response_points.*", "position", ("SL", "TA"))]
    words = f"{RANDOM} takes a power spectral density of the base acceleration"
    return _rows(RANDOM, extra, {
        **{key: f"{words}; a design spectrum belongs to {SPECTRUM}" for key in (
            "design_spectrum", "period", "spectral_acceleration", "spectral_displacement", "combination",
            "zero_period_acceleration")},
        **{key: f"{RANDOM} takes response_points: {{name: [x, y, z]}}, not mesh numbers" for key in (
            "response_nodes", "response_elements")}})


def _slots_prestressed():
    p = "physics.*{" + PRESTRESSED + "}"
    # the loads, the heat and their refusals are the rows of mechanics.buckling3d
    own = {"type", "element_order", "linear_expansion_coefficient", "plane", "prescribed_displacement",
           "gravitational_acceleration", *MATERIAL_KEYS}
    old = "physics.*{" + m3.BUCKLING + "}."
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PRESTRESSED], "required": True}]
    out += [{**row, "pattern": f"{p}.{row['pattern'][len(old):]}"} for row in m3._slots_buckling()
            if row["pattern"][len(old):] not in own]
    out += [{"pattern": f"{p}.prestress_supports", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.prestress_supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
            {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "required": True},
            {"pattern": f"{p}.accept", "kind": "accept"}]

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out += [refused("prescribed_displacement", f"{PRESTRESSED} takes supports and prestress_supports: {{boundary: "
                    "\"fixed\" | \"roller\"}; a support holds its components at zero"),
            refused("gravitational_acceleration", "give the weight as body_force_density: mass_density times the "
                    "gravitational acceleration"),
            refused("plane", f"{PRESTRESSED} solves the 3d body; plane is a 2D key"),
            refused("excitation_direction", f"{PRESTRESSED} finds free vibrations; it takes no excitation")]
    out += [refused(key, f"{PRESTRESSED} takes it from materials.<m>")
            for key in (*MATERIAL_KEYS, "linear_expansion_coefficient")]
    out += [refused(key, f"{PRESTRESSED} does not rotate the body; rotation is not taken in documents")
            for key in ("rotation", "angular_velocity")]
    return out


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
    return tuple(_slots_spectrum() + _slots_random() + _slots_prestressed()
                 + _overrides({SPECTRUM: list(MATERIAL_KEYS), RANDOM: list(MATERIAL_KEYS),
                               PRESTRESSED: list(MATERIAL_KEYS + m3.BUCKLING_THERMAL_MATERIAL_KEYS)}))


TYPES = (SPECTRUM, RANDOM, PRESTRESSED)


def _refuse_03(tree):
    physics = tree.get("physics") if isinstance(tree, dict) else None
    entry = next(iter(physics.values()), None) if isinstance(physics, dict) and physics else None
    kind = entry.get("type") if isinstance(entry, dict) and entry.get("type") in TYPES else SPECTRUM
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return m3.thermal_halves(physics, kind) if kind == PRESTRESSED else None


# ----------------------------------------------------------------------------- validation

def _validate_common(doc, kind):
    """The checks every type shares; returns ``(entry, its path, the plan)``."""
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
    m3.check_materials(doc, plan, MATERIAL_KEYS, kind)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for boundary in p["supports"]:
        m3._check_name(plan, comp, boundary, f"{path}.supports.{boundary}", "A support")
    count = p["mode_count"]
    if not 1 <= count <= m3.MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: give 1 to {m3.MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    if kind != PRESTRESSED:
        where = f"{path}.excitation_direction"
        direction = m3._vector3(p["excitation_direction"], where, "excitation_direction")
        if not math.hypot(*direction) > 0:
            _refuse(f"{where}: the direction is zero; give a vector such as [0, 0, 1]", where, "E-DOMAIN")
        m3.support_notes(doc, plan, comp, list(p["supports"]), path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study.type: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")
    return p, path, plan


def _breakpoints(values, where, what):
    """At least two positive, strictly increasing abscissae."""
    if len(values) < 2:
        _refuse(f"{where}: give at least two breakpoints", where, "E-DOMAIN")
    if not all(math.isfinite(v) and v > 0 for v in values):
        _refuse(f"{where}: every {what} is finite and above 0", where, "E-DOMAIN")
    if any(b <= a for a, b in zip(values, values[1:])):
        _refuse(f"{where}: the breakpoints must increase strictly", where, "E-DOMAIN")


def _ordinates(values, count, where, abscissa):
    if len(values) != count:
        _refuse(f"{where}: {len(values)} values for {count} breakpoints of {abscissa}; give one per breakpoint", where,
                "E-VALUE-FORM")
    if not all(math.isfinite(v) and v > 0 for v in values):
        _refuse(f"{where}: every value is finite and above 0", where, "E-DOMAIN")


def _one_of(spec, where, pair):
    given = [key for key in pair if spec.get(key) is not None]
    if len(given) != 1:
        _refuse(f"{where}: give exactly one of {pair[0]} and {pair[1]}" + (" (both are given)" if given else ""), where,
                "E-CONTRACT" if given else "E-KEY-MISSING")
    return given[0]


def validate_response_spectrum3d(doc) -> None:
    p, path, _plan = _validate_common(doc, SPECTRUM)
    where = f"{path}.design_spectrum"
    spec = p["design_spectrum"]
    if not 0 < float(spec["modal_damping_ratio"]) < 1:
        _refuse(f"{where}.modal_damping_ratio: a damping ratio lies between 0 and 1, both excluded",
                f"{where}.modal_damping_ratio", "E-DOMAIN")
    abscissa = _one_of(spec, where, ("frequency", "period"))
    ordinate = _one_of(spec, where, ("spectral_acceleration", "spectral_displacement"))
    _breakpoints(spec[abscissa], f"{where}.{abscissa}", abscissa)
    _ordinates(spec[ordinate], len(spec[abscissa]), f"{where}.{ordinate}", abscissa)
    a0 = p.get("zero_period_acceleration")
    if a0 is not None and not (math.isfinite(a0) and a0 >= 0):
        _refuse(f"{path}.zero_period_acceleration: at least 0", f"{path}.zero_period_acceleration", "E-DOMAIN")


def damping_ratios(p):
    """The entry's modal damping ratio as the engine takes it: a float, a list per mode, or None."""
    ratio = p.get("modal_damping_ratio")
    if ratio is None:
        return None
    return [float(v) for v in ratio] if isinstance(ratio, (list, tuple)) else float(ratio)


def validate_random_vibration3d(doc) -> None:
    p, path, _plan = _validate_common(doc, RANDOM)
    _breakpoints(p["frequency"], f"{path}.frequency", "frequency")
    _ordinates(p["base_acceleration_spectral_density"], len(p["frequency"]),
               f"{path}.base_acceleration_spectral_density", "frequency")
    ratio, where = damping_ratios(p), f"{path}.modal_damping_ratio"
    rayleigh = [key for key in RAYLEIGH_KEYS if p.get(key) is not None]
    if ratio is not None and rayleigh:
        _refuse(f"{where}: {rayleigh[0]} is also given; give modal_damping_ratio or the Rayleigh coefficients", where)
    for key in rayleigh:
        if not (p[key] >= 0 and math.isfinite(p[key])):
            _refuse(f"{path}.{key}: a damping coefficient is finite and at least 0", f"{path}.{key}", "E-DOMAIN")
    if ratio is None and not any(p[key] > 0 for key in rayleigh):
        _refuse(f"{path}: give modal_damping_ratio or a positive Rayleigh coefficient; an undamped random response is "
                "unbounded", path, "E-KEY-MISSING")
    if isinstance(ratio, list) and len(ratio) != p["mode_count"]:
        _refuse(f"{where}: {len(ratio)} values for {p['mode_count']} modes; give one number, or one per mode", where,
                "E-VALUE-FORM")
    if ratio is not None and any(not (math.isfinite(z) and z > 0) for z in np.atleast_1d(ratio)):
        _refuse(f"{where}: a damping ratio is finite and above 0", where, "E-DOMAIN")
    if ratio is not None and any(z >= 1 for z in np.atleast_1d(ratio)):
        _refuse(f"{where}: a damping ratio is a fraction of critical damping, below 1; write 2 % as 0.02. "
                "For 1 or more, give the Rayleigh coefficients or call galerkin's solve_random_vibration_3d", where,
                "E-DOMAIN")
    for point, position in (p.get("response_points") or {}).items():
        m3._vector3(position, f"{path}.response_points.{point}", "a response point")


def validate_prestressed_modes3d(doc) -> None:
    p, path, plan = _validate_common(doc, PRESTRESSED)
    comp = doc.component
    if "prestress_supports" in p and not p["prestress_supports"]:
        where = f"{path}.prestress_supports"
        _refuse(f"{where}: name the supports of the static solve, or leave the key out to use supports", where,
                "E-KEY-MISSING")
    named = list(p["supports"])
    for key, need in (("prestress_supports", "A support"), ("traction", "A load"), ("gauge_pressure", "Pressure")):
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
            if key != "prestress_supports":                 # a face that only the static solve holds vibrates free
                named.append(boundary)
    m3._validate_loads(p, path)
    thermal = m3.buckling_thermal(doc)
    if not (m3._mechanical_load(p) or thermal):
        _refuse(f"{path}: {NO_LOAD}", path, "E-KEY-MISSING")
    if thermal:
        m3._validate_heat_keys(doc, p, path, plan, comp, PRESTRESSED)
    m3.support_notes(doc, plan, comp, list(dict.fromkeys(named)), path)
    prestress_notes.warn_released(doc, doc.sole_physics()[0], "prestress_supports", "supports", released_supports(p))


def released_supports(p) -> dict:
    """{boundary: words for the components} that ``prestress_supports`` holds there and ``supports`` does not. A roller
    holds the component normal to its face."""
    out = {}
    for boundary, kind in (p.get("prestress_supports") or {}).items():
        vibrating = p["supports"].get(boundary)
        if vibrating is None:
            out[boundary] = list(AXES) if kind == "fixed" else ["normal"]
        elif kind == "fixed" and vibrating == "roller":
            out[boundary] = ["tangential"]
    return out


def prestress_group(p) -> str:
    """The key of the entry that holds the supports of the static solve."""
    return "prestress_supports" if "prestress_supports" in p else "supports"


# ----------------------------------------------------------------------------- solver inputs

def _solid_inputs(doc, mesh, fixed):
    """The keyword arguments both engines share: materials by region, supports, direction and mode count."""
    _name, p = next(iter(doc.si["physics"].items()))
    return {**m3.modes_inputs(doc, mesh, fixed), "excitation_direction": [float(v) for v in p["excitation_direction"]]}


def spectrum_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.response_spectrum3d.solve_response_spectrum_3d``."""
    from galerkin.response_spectrum3d import DesignSpectrum
    _name, p = next(iter(doc.si["physics"].items()))
    spec = p["design_spectrum"]
    arrays = {key: [float(v) for v in spec[key]] for key in ("frequency", "period", "spectral_acceleration",
                                                            "spectral_displacement") if spec.get(key) is not None}
    a0 = p.get("zero_period_acceleration")
    return {**_solid_inputs(doc, mesh, fixed),
            "spectrum": DesignSpectrum(modal_damping_ratio=float(spec["modal_damping_ratio"]), **arrays),
            "combination": p["combination"], "zero_period_acceleration": None if a0 is None else float(a0)}


def response_point_nodes(doc, mesh) -> dict:
    """``{point name: node}`` in document order: the mesh node at each response point, within ``POINT_TOLERANCE`` of
    the mesh's largest extent. A point that is no node is refused with the nearest node's position."""
    name, p = next(iter(doc.si["physics"].items()))
    nodes = np.asarray(mesh.nodes, dtype=float)
    tolerance = POINT_TOLERANCE * float(np.ptp(nodes, axis=0).max())
    out = {}
    for point, position in (p.get("response_points") or {}).items():
        distance = np.linalg.norm(nodes - np.asarray(position, dtype=float), axis=1)
        k = int(distance.argmin())
        if distance[k] > tolerance:
            where = f"physics.{name}.response_points.{point}"
            near = ", ".join(f"{v:.9g}" for v in nodes[k])
            _refuse(f"{where}: no mesh node is at this point; the nearest is at [{near}] m, {distance[k]:.3g} m away. "
                    "Give a node's position: the corners of the geometry are nodes", where, "E-DOMAIN")
        out[point] = k
    return out


def random_inputs(doc, mesh, fixed, points):
    """The keyword arguments of ``galerkin.random_vibration3d.solve_random_vibration_3d``."""
    _name, p = next(iter(doc.si["physics"].items()))
    return {**_solid_inputs(doc, mesh, fixed), "frequency": [float(v) for v in p["frequency"]],
            "base_acceleration_spectral_density": [float(v) for v in p["base_acceleration_spectral_density"]],
            "modal_damping_ratio": damping_ratios(p),
            **{key: None if p.get(key) is None else float(p[key]) for key in RAYLEIGH_KEYS},
            "points_per_half_power_bandwidth": POINTS_PER_BANDWIDTH, "response_nodes": list(points.values())}


def _check_modal_size(doc, mesh, per_mode):
    name, p = next(iter(doc.si["physics"].items()))
    count = int(p["mode_count"])
    if count * per_mode > MAXIMUM_MODAL_VALUES:
        where = f"physics.{name}.mode_count"
        _refuse(f"{where}: {count} modes on this mesh hold {count * per_mode:,} values in the modal arrays, above "
                f"{MAXIMUM_MODAL_VALUES:,}; ask fewer modes or use a larger mesh.element_size", where, "E-DOMAIN")


def _prepared(doc, mesh, route, built):
    """The checks before a solve, shared by ``run`` and the ``check_`` helpers: ``(fixed, supports, axes, the
    galerkin.QuadraticMesh3D of the mesh at element_order 2 or None)``. The supports and their rigid motions are
    checked on the vertices; at element_order 2 a support then holds every ten-node dof of its faces."""
    quadratic = m3.quadratic_space(doc, mesh)
    nodes, tets = int((mesh if quadratic is None else quadratic).num_nodes), int(mesh.num_tets)
    # response spectrum: modal displacement, reaction and stress; random vibration: shapes and stress
    _check_modal_size(doc, mesh, 6 * nodes + 9 * tets if _type(doc) == SPECTRUM else 3 * nodes + 9 * tets)
    fixed, supports, axes = m3.support_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    if quadratic is not None:
        fixed, supports, axes = m3.support_inputs(doc, mesh, built, quadratic)
    m3._check_mode_count(doc, mesh, fixed, quadratic)
    return fixed, supports, axes, quadratic


def _engine_refusal(path, exc, what):
    text = str(exc)
    if "automatic frequency grid would need" in text:
        _refuse(f"{path}.frequency: {text.split(';')[0]}, above the engine's limit; give more damping or a narrower "
                "band", f"{path}.frequency", "E-DOMAIN")
    if "lies outside the spectrum breakpoints" in text:
        where = f"{path}.design_spectrum"
        _refuse(f"{where}: {text}", where, "E-DOMAIN")
    if "nonfinite" in text or "not finite" in text or "floating-point range" in text:
        _refuse(f"{path}: the {what} is not finite; check the materials and the excitation", path, "E-DOMAIN")
    raise DocumentError(f"{path}: the {what} failed: {text}", path=path, code="E-CONTRACT") from exc


def _warn_incomplete(doc, message):
    """``W-MODES-INCOMPLETE`` at ``physics.<name>.mode_count``, acknowledged by the entry's ``accept``."""
    prestress_notes.warn(doc, next(iter(doc.si["physics"])), "mode_count", MODES_INCOMPLETE, message)


# ----------------------------------------------------------------------------- running

def _run(solve):
    def run(doc, verbose=True):
        doc.validate()
        doc = doc.copy()
        doc.validate()
        t0 = time.perf_counter()
        from .geometry_document import GeometryError
        try:
            mesh, route, built = t3.build(doc)
        except GeometryError as exc:
            raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
        return solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)
    return run


def solve_response_spectrum3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.response_spectrum3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_response_spectrum3d", SPECTRUM)
    return _solve_spectrum(doc, mesh, route, built, 0.0, verbose)


def check_response_spectrum3d(document, mesh) -> None:
    """Refuse a ``mechanics.response_spectrum3d`` document on a mesh as ``run`` refuses it before the solve. A mode
    outside the spectrum's breakpoints is known only after the eigenvalue solve, so ``run`` alone refuses it."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_response_spectrum3d", SPECTRUM)
    _prepared(doc, mesh, route, built)


def solve_random_vibration3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.random_vibration3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_random_vibration3d", RANDOM)
    return _solve_random(doc, mesh, route, built, 0.0, verbose)


def check_random_vibration3d(document, mesh) -> None:
    """Refuse a ``mechanics.random_vibration3d`` document on a mesh as ``run`` refuses it before the solve, the
    response points included. The integration grid's limit needs the modes' damping, so ``run`` alone refuses it."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_random_vibration3d", RANDOM)
    quadratic = _prepared(doc, mesh, route, built)[-1]
    response_point_nodes(doc, mesh if quadratic is None else quadratic)


def solve_prestressed_modes3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.prestressed_modes3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_prestressed_modes3d", PRESTRESSED)
    return _solve_prestressed(doc, mesh, route, built, 0.0, verbose)


def check_prestressed_modes3d(document, mesh) -> None:
    """Refuse a ``mechanics.prestressed_modes3d`` document on a mesh as ``run`` refuses it before the solves. Loads at
    or above the buckling load are known only from the loaded stiffness, so ``run`` alone refuses them."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_prestressed_modes3d", PRESTRESSED)
    _prepared_prestressed(doc, mesh, route, built)


def _prepared_prestressed(doc, mesh, route, built):
    """Everything before the solves: ``(quadratic mesh or None, the solve's mesh, engine keyword arguments, heat inputs
    or None, supports, prestress supports)``. The static supports carry the loads, so a load is checked against them."""
    _name, p = next(iter(doc.si["physics"].items()))
    group, quadratic = prestress_group(p), None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, min(m3.MAXIMUM_UNKNOWNS_P2, m3.MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
    else:
        m3.check_size(mesh, m3._modes_bound())
    fixed, supports, _axes = m3.support_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    held, held_by, _axes = m3.support_inputs(doc, mesh, built, supports_key=group)
    if group != "supports":
        m3.check_rigid_motions(doc, mesh, held, route, group)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, held, held_by)
    if quadratic is not None:                    # every ten-node dof of a support's faces
        fixed, supports, _axes = m3.support_inputs(doc, mesh, built, quadratic)
        held, held_by, _axes = m3.support_inputs(doc, mesh, built, quadratic, group)
    m3._check_mode_count(doc, mesh, fixed, quadratic)
    body = p.get("body_force_density")
    kwargs = {**m3.modes_inputs(doc, mesh, fixed), "traction": traction or None,
              "body_force_density": None if body is None else [float(v) for v in body],
              "prestress_displacement": held if group != "supports" else None}
    heat = m3.prestress_heat_inputs(doc, mesh, route, built, quadratic) if m3.buckling_thermal(doc) else None
    solve_mesh = load_mesh
    if quadratic is not None:
        solve_mesh = QuadraticMesh3D(load_mesh)
    return quadratic, solve_mesh, kwargs, heat, supports, held_by


def _solve_prestressed(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic, solve_mesh, kwargs, heat_inputs, supports, held_by = _prepared_prestressed(doc, mesh, route, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    heat = None
    if heat_inputs is not None:
        heat, thermal = m3.solve_prestress_heat(doc, mesh, *heat_inputs, quadratic)
        kwargs.update(thermal)
    try:
        modes = solve_prestressed_modes_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "negative eigenvalue" in text:
            _refuse(f"{path}: the loads are at or above the buckling load: the loaded stiffness is not positive "
                    "definite, so an undamped frequency does not exist. Lower the loads; mechanics.buckling3d gives the "
                    "buckling load", path, "E-DOMAIN")
        if "no positive definite stiffness" in text:
            _refuse(f"{path}: the loaded stiffness has no factorization: the loads are at the buckling load, or the "
                    "stiffness is numerically singular (very different moduli, or a nearly loose part). Change the loads; "
                    "mechanics.buckling3d gives the buckling load", path, "E-DOMAIN")
        _engine_refusal(path, exc, "eigen solve under static load")
    if not (np.isfinite(modes.frequency).all() and np.isfinite(modes.mass_normalized_displacement).all()):
        _refuse(f"{path}: the eigen solve under static load is not finite; check the materials and the loads", path,
                "E-DOMAIN")
    prestress_notes.warn_unstable(doc, name, "prestress_supports", modes.unstable_static_modes)
    result = PrestressedModes3DRunResult(doc, mesh, modes, route, supports,
                                         {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, None, held_by,
                                         quadratic, heat)
    return _finish(doc, result, ["frequencies under load " + ", ".join(f"{f:.12g}" for f in modes.frequency) + " Hz",
                                 result.unloaded_note()], verbose)


def _finish(doc, result, lines, verbose):
    printed = [doc.summary(), *lines]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _solve_spectrum(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.response_spectrum3d import solve_response_spectrum_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    fixed, supports, axes, quadratic = _prepared(doc, mesh, route, built)
    solve_mesh = mesh if quadratic is None else quadratic
    kwargs = spectrum_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        response = solve_response_spectrum_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        _engine_refusal(path, exc, "response spectrum solve")
    t_solve = time.perf_counter() - t0
    share = float(response.cumulative_effective_mass_ratio[-1])
    if share < MASS_SHARE and not response.zero_period_acceleration:        # 0 m/s^2 corrects nothing either
        _warn_incomplete(doc, f"the {len(response.natural_frequency)} modes carry {100 * share:.1f} % of the total mass "
                              f"along the excitation, below {100 * MASS_SHARE:.0f} %, and no zero_period_acceleration above 0 "
                              "corrects for the rest; the peaks can be too small. Ask more modes or give "
                              "zero_period_acceleration")
    result = ResponseSpectrum3DRunResult(doc, mesh, response, route, supports, {"mesh": t_mesh, "solve": t_solve},
                                         built, axes, quadratic)
    rows = [f"  {i + 1}: {f:.10g} Hz, effective mass {100 * r:.3f} %, Sa {sa:.6g} m/s^2"
            for i, (f, r, sa) in enumerate(zip(response.natural_frequency, response.effective_mass_ratio,
                                               response.spectral_acceleration))]
    peak = ", ".join(f"{axis} {v:.6g} m" for axis, (v, _n) in result.peak_displacement_by_axis().items())
    return _finish(doc, result, ["modes:", *rows, f"mass carried by the modes {100 * share:.3f} %",
                                 f"largest combined displacement (relative to the base): {peak}",
                                 f"largest combined stress by component: {result._stress_line()}",
                                 "combined base shear: " + ", ".join(f"{axis} {float(v):.6g} N" for axis, v in
                                                                     zip(AXES, response.base_shear))], verbose)


def _solve_random(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.random_vibration3d import solve_random_vibration_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    fixed, supports, axes, quadratic = _prepared(doc, mesh, route, built)
    solve_mesh = mesh if quadratic is None else quadratic
    points = response_point_nodes(doc, solve_mesh)
    kwargs = random_inputs(doc, mesh, fixed, points)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        response = solve_random_vibration_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        _engine_refusal(path, exc, "random vibration solve")
    t_solve = time.perf_counter() - t0
    highest, end = float(response.natural_frequency[-1]), kwargs["frequency"][-1]
    if highest < end:
        _warn_incomplete(doc, f"the highest of the {len(response.natural_frequency)} modes is at {highest:.6g} Hz, below "
                              f"the end of the excitation at {end:.6g} Hz; modes inside the band may be missing. Ask "
                              "more modes")
    result = RandomVibration3DRunResult(doc, mesh, response, route, supports, {"mesh": t_mesh, "solve": t_solve},
                                        built, axes, quadratic, points)
    rows = [f"  {i + 1}: {f:.10g} Hz, damping ratio {z:.4g}, effective mass {100 * m / response.total_mass:.3f} %"
            for i, (f, z, m) in enumerate(zip(response.natural_frequency, response.modal_damping_ratio,
                                              response.effective_mass))]
    u = ", ".join(f"{axis} {v:.6g} m" for axis, (v, _n) in result.largest_by_axis("rms_displacement").items())
    a = ", ".join(f"{axis} {v:.6g} m/s^2" for axis, (v, _n) in result.largest_by_axis("rms_acceleration").items())
    return _finish(doc, result, ["modes:", *rows, f"input RMS acceleration {response.input_rms_acceleration:.6g} m/s^2",
                                 f"largest RMS displacement (relative to the base): {u}",
                                 f"largest RMS acceleration: {a}",
                                 f"largest RMS stress by component: {result._stress_line()}"], verbose)


# ----------------------------------------------------------------------------- results

class _ModalResult:
    """What the two results share: the mesh and support arrays, the engine's arrays and the summary's common part.
    ``response`` is the engine's result; the saved names, and the engine's own, are attributes of this result."""

    save = m3._SolidResult.save

    def __init__(self, doc, mesh, response, route, supports, timings, built=None, axes=None, quadratic=None):
        self.doc, self.mesh, self.response, self.route = doc, mesh, response, route
        self.quadratic = quadratic
        self.supports, self.axes, self.timings, self.built = supports, axes, timings, built
        self.log = []

    def __getattr__(self, name):
        response = self.__dict__.get("response")
        if response is None or name.startswith("_"):
            raise AttributeError(name)
        spec = self.engine_fields().get(name)
        return getattr(response, spec[0] if spec else name)

    @property
    def field_layout(self):
        return self.layouts[0 if self.quadratic is None else 1]

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.nodal_mesh.nodes

    def engine_fields(self) -> dict:
        raise NotImplementedError

    #: the mesh whose nodes the nodal arrays are on
    @property
    def nodal_mesh(self):
        return self.mesh if self.quadratic is None else self.quadratic

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        out = {"node_coordinates": np.asarray(self.nodal_mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.nodal_mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        for key, spec in self.engine_fields().items():
            out[key] = np.asarray(getattr(self.response, spec[0]))
        out["prescribed_node_ids"] = np.array([n for n, _ in dofs], dtype=np.int64)
        out["prescribed_components"] = np.array([c for _, c in dofs], dtype=np.int64)
        return out

    def largest_by_axis(self, name) -> dict:
        """``{axis: (value, node)}``: the largest value of each component of the nodal array ``name``."""
        a = np.asarray(getattr(self, name))
        return {axis: (float(a[:, c].max()), int(a[:, c].argmax())) for c, axis in enumerate(AXES)}

    def largest_stress_by_component(self) -> dict:
        """``{"xx": (Pa, tetrahedron), ..}`` on xx, yy, zz, yz, xz, xy: the largest value of each component of the RMS
        or combined stress. They do not happen together, so no von Mises stress is formed."""
        a = np.asarray(getattr(self, self.stress_name))
        return {AXES[i] + AXES[j]: (float(a[:, i, j].max()), int(a[:, i, j].argmax()))
                for i, j in ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}

    def _stress_line(self) -> str:
        return ", ".join(f"{name} {v:.6g} Pa" for name, (v, _t) in self.largest_stress_by_component().items())

    def _stress_summary(self) -> dict:
        from .results_common import tagged_array, value_object
        nodes, tets = np.asarray(self.mesh.nodes), np.asarray(self.mesh.tets)
        return {name: {"value": value_object(v, self.stress_name), "tetrahedron": t,
                       "centroid": tagged_array(nodes[tets[t]].mean(axis=0), "position")}
                for name, (v, t) in self.largest_stress_by_component().items()}

    def _by_axis(self, name) -> dict:
        """``largest_by_axis`` as the summary writes it."""
        from .results_common import tagged_array, value_object
        return {axis: {"value": value_object(v, name), "node": n,
                       "position": tagged_array(np.asarray(self.node_coordinates)[n], "position")}
                for axis, (v, n) in self.largest_by_axis(name).items()}

    def _common_summary(self, kind):
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        table_of = {**MESH_FIELDS, **PRESTRESS_FIELDS, **{k: spec[1:] for k, spec in self.engine_fields().items()}}
        fields = {k: {"quantity": table_of[k][0], "location": table_of[k][1], "shape": list(a.shape),
                      "components": table_of[k][2]} for k, a in self.arrays().items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        r = self.response
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {g: {"material": table[g], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, g in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"},
                  "supports": dict(p["supports"]), "mode_count": int(p["mode_count"])}
        if kind == PRESTRESSED:
            return result, p
        result["excitation_direction"] = ta(p["excitation_direction"], "excitation_direction")
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["total_mass"] = vo(r.total_mass, "effective_mass")
        result["all_mode_effective_mass"] = vo(r.all_mode_effective_mass, "effective_mass")
        return result, p


class ResponseSpectrum3DRunResult(_ModalResult):
    """The result of a ``mechanics.response_spectrum3d`` run: the mesh, galerkin's ``ResponseSpectrum3DResult``
    (``response``; its arrays are also attributes of this result) and the route."""

    result_format = RESULT_FORMAT_SPECTRUM
    stress_name = "stress"
    layouts = (FIELD_LAYOUT_SPECTRUM, FIELD_LAYOUT_SPECTRUM_P2)

    def engine_fields(self) -> dict:
        corrected = self.response.zero_period_acceleration is not None
        return {**SPECTRUM_FIELDS, **(MISSING_MASS_FIELDS if corrected else {})}

    def peak_displacement_by_axis(self) -> dict:
        """``{axis: (m, node)}``: the largest combined displacement of each component. The three do not happen
        together, so no norm is formed."""
        return self.largest_by_axis("displacement")

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        result, p = self._common_summary(SPECTRUM)
        r = self.response
        spec = p["design_spectrum"]
        result["design_spectrum"] = {
            "modal_damping_ratio": vo(spec["modal_damping_ratio"], "modal_damping_ratio"),
            **{key: ta(spec[key], key) for key in ("frequency", "period", "spectral_acceleration",
                                                   "spectral_displacement") if spec.get(key) is not None}}
        result["combination"] = r.combination
        result["zero_period_acceleration"] = (None if r.zero_period_acceleration is None
                                              else vo(r.zero_period_acceleration, "zero_period_acceleration"))
        result["missing_mass"] = vo(r.missing_mass, "effective_mass")
        result["modes"] = [
            {"index": i + 1, "frequency": vo(r.natural_frequency[i], "frequency"),
             "participation_factor": vo(r.participation_factor[i], "participation_factor"),
             "effective_mass": vo(r.effective_mass[i], "effective_mass"),
             "effective_mass_ratio": vo(r.effective_mass_ratio[i], "effective_mass_ratio"),
             "cumulative_effective_mass_ratio": vo(r.cumulative_effective_mass_ratio[i],
                                                   "cumulative_effective_mass_ratio"),
             "spectral_acceleration": vo(r.spectral_acceleration[i], "spectral_acceleration")}
            for i in range(len(r.natural_frequency))]
        result["peak_displacement_by_axis"] = self._by_axis("displacement")
        result["peak_stress_by_component"] = self._stress_summary()
        result["base_shear"] = ta(r.base_shear, "base_shear")
        results_common.dumps_summary(result)
        return result


class RandomVibration3DRunResult(_ModalResult):
    """The result of a ``mechanics.random_vibration3d`` run: the mesh, galerkin's ``RandomVibration3DResult``
    (``response``; its arrays are also attributes of this result), the node of each response point (``points``) and
    the route."""

    result_format = RESULT_FORMAT_RANDOM
    stress_name = "rms_stress"
    layouts = (FIELD_LAYOUT_RANDOM, FIELD_LAYOUT_RANDOM_P2)

    def __init__(self, doc, mesh, response, route, supports, timings, built=None, axes=None, quadratic=None,
                 points=None):
        super().__init__(doc, mesh, response, route, supports, timings, built, axes, quadratic)
        self.points = dict(points or {})

    def engine_fields(self) -> dict:
        return {**RANDOM_FIELDS, **(POINT_FIELDS if self.points else {})}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        result, p = self._common_summary(RANDOM)
        r = self.response
        nodes = np.asarray(self.node_coordinates)
        result["base_excitation"] = {
            "frequency": ta(p["frequency"], "frequency"),
            "base_acceleration_spectral_density": ta(p["base_acceleration_spectral_density"],
                                                     "base_acceleration_spectral_density"),
            "rms_acceleration": vo(r.input_rms_acceleration, "rms_acceleration")}
        result["integration"] = {"rule": "trapezoid", "points": int(len(r.frequency)),
                                 "points_per_half_power_bandwidth": POINTS_PER_BANDWIDTH}
        result["modes"] = [
            {"index": i + 1, "frequency": vo(r.natural_frequency[i], "frequency"),
             "modal_damping_ratio": vo(r.modal_damping_ratio[i], "modal_damping_ratio"),
             "participation_factor": vo(r.participation_factor[i], "participation_factor"),
             "effective_mass": vo(r.effective_mass[i], "effective_mass"),
             "effective_mass_ratio": vo(r.effective_mass[i] / r.total_mass, "effective_mass_ratio")}
            for i in range(len(r.natural_frequency))]
        result["largest_rms_displacement_by_axis"] = self._by_axis("rms_displacement")
        result["largest_rms_acceleration_by_axis"] = self._by_axis("rms_acceleration")
        result["largest_rms_stress_by_component"] = self._stress_summary()
        result["response_points"] = {
            point: {"node": node, "position": ta(nodes[node], "position"),
                    "rms_displacement": ta(r.rms_displacement[node], "rms_displacement"),
                    "rms_acceleration": ta(r.rms_acceleration[node], "rms_acceleration")}
            for point, node in self.points.items()}
        results_common.dumps_summary(result)
        return result


class PrestressedModes3DRunResult(_ModalResult):
    """The result of a ``mechanics.prestressed_modes3d`` run: the mesh, galerkin's ``PrestressedModes3DResult``
    (``response``; its arrays are also attributes of this result) and the route. ``quadratic`` is the ten-node mesh of
    ``element_order`` 2, ``heat`` the steady heat result of a thermal prestress."""

    result_format = RESULT_FORMAT_PRESTRESSED

    def __init__(self, doc, mesh, response, route, supports, timings, built, axes, prestress_supports, quadratic, heat):
        super().__init__(doc, mesh, response, route, supports, timings, built, axes)
        self.prestress_supports, self.quadratic, self.heat = prestress_supports, quadratic, heat

    @property
    def field_layout(self):
        return FIELD_LAYOUT_PRESTRESSED if self.quadratic is None else FIELD_LAYOUT_PRESTRESSED_P2

    @property
    def nodal_mesh(self):
        return self.mesh if self.quadratic is None else self.quadratic

    @property
    def temperature(self):
        """K at every node (every ten-node dof at element_order 2) of the thermal prestress; None without one."""
        if self.heat is None:
            return None
        return self.heat.temperature if self.quadratic is None else self.heat.full_temperature

    def engine_fields(self) -> dict:
        return PRESTRESSED_FIELDS

    def arrays(self) -> dict:
        out = super().arrays()
        held = sorted(pair for pairs in self.prestress_supports.values() for pair in pairs)
        out["prestress_prescribed_node_ids"] = np.array([n for n, _ in held], dtype=np.int64)
        out["prestress_prescribed_components"] = np.array([c for _, c in held], dtype=np.int64)
        if self.heat is not None:
            out["temperature"] = np.asarray(self.temperature, dtype=float)
        return out

    def close_pairs(self) -> list:
        """1-based indices of consecutive modes whose frequencies agree within ``mechanics3d.CLOSE_PAIR``."""
        f = np.asarray(self.response.frequency, dtype=float)
        return [[i + 1, i + 2] for i in range(len(f) - 1) if f[i + 1] - f[i] <= m3.CLOSE_PAIR * f[i + 1]]

    def unloaded_note(self) -> str:
        return UNLOADED + (UNLOADED_P1 if self.quadratic is None else "")

    def summary(self) -> dict:
        import copy

        from . import results_common
        vo = results_common.value_object
        result, p = self._common_summary(PRESTRESSED)
        result["prestress_supports"] = dict(p[prestress_group(p)])
        for key in m3.BUCKLING_LOADS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        if self.heat is not None:
            result.update(m3.thermal_echo(p, self.temperature))
        r = self.response
        result["modes"] = [{"index": i + 1, "frequency": vo(float(f), "frequency"), "relative_residual": float(e)}
                           for i, (f, e) in enumerate(zip(r.frequency, r.relative_residual))]
        result["maximum_relative_residual"] = float(np.max(r.relative_residual))
        result["close_pairs"] = self.close_pairs()
        result["unstable_static_modes"] = int(r.unstable_static_modes)
        result["unloaded_frequencies"] = self.unloaded_note()
        results_common.dumps_summary(result)
        return result


# ----------------------------------------------------------------------------- summaries

def _summary_head(doc, kind, what):
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    return [f'{doc.si["name"]} (openphysics 0.3)',
            f"  physics {name}: {what} of a supported 3d component, from its lowest {p['mode_count']} mode(s)",
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}",
            f"  supports {dict(p['supports'])}, moving together along {[float(v) for v in p['excitation_direction']]}; "
            "other exterior faces free"], p


def summary_response_spectrum3d(doc) -> str:
    doc.validate()
    out, p = _summary_head(doc, SPECTRUM, "the peak response to a design spectrum")
    spec = p["design_spectrum"]
    abscissa = "frequency" if spec.get("frequency") is not None else "period"
    ordinate = "spectral_acceleration" if spec.get("spectral_acceleration") is not None else "spectral_displacement"
    x, unit = spec[abscissa], "Hz" if abscissa == "frequency" else "s"
    a0 = p.get("zero_period_acceleration")
    out += [f"  design spectrum: {ordinate} at {len(x)} breakpoints of {abscissa} from {x[0]:.6g} to {x[-1]:.6g} "
            f"{unit}, damping ratio {float(spec['modal_damping_ratio']):.6g}, log-log between them",
            f"  modal peaks combined by {p['combination'].upper()}; "
            + ("no missing-mass correction" if a0 is None else f"missing mass at {a0:.6g} m/s^2"),
            *(["  element_order 2 (ten-node tetrahedra)"] if m3.element_order(doc) == 2 else []),
            f"  result: {RESULT_FORMAT_SPECTRUM}; layout: "
            f"{FIELD_LAYOUT_SPECTRUM_P2 if m3.element_order(doc) == 2 else FIELD_LAYOUT_SPECTRUM}"]
    return "\n".join(out)


def summary_random_vibration3d(doc) -> str:
    doc.validate()
    out, p = _summary_head(doc, RANDOM, "the RMS response to a random base acceleration")
    f, ratio = p["frequency"], damping_ratios(p)
    if ratio is None:
        damping = ", ".join(f"{key} {p[key]:.6g}" for key in RAYLEIGH_KEYS if p.get(key) is not None)
    elif isinstance(ratio, float):
        damping = f"damping ratio {ratio:.6g}"
    else:
        damping = "damping ratios " + ", ".join(f"{z:.6g}" for z in ratio)
    points = p.get("response_points") or {}
    out += [f"  base acceleration density at {len(f)} breakpoints from {f[0]:.6g} to {f[-1]:.6g} Hz, log-log between "
            f"them; {damping}",
            "  response densities at " + ", ".join(points) if points else "  no response points: RMS fields only",
            *(["  element_order 2 (ten-node tetrahedra)"] if m3.element_order(doc) == 2 else []),
            f"  result: {RESULT_FORMAT_RANDOM}; layout: "
            f"{FIELD_LAYOUT_RANDOM_P2 if m3.element_order(doc) == 2 else FIELD_LAYOUT_RANDOM}"]
    return "\n".join(out)


def summary_prestressed_modes3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in m3.BUCKLING_LOADS if p.get(key) is not None]
    if "stress_free_temperature" in p:
        loads.append("steady heat, stress free at " + _authored(doc, f"physics.{name}.stress_free_temperature", "K"))
    static = (f"the static solve is held by prestress_supports {dict(p['prestress_supports'])}"
              if "prestress_supports" in p else "the static solve has the same supports")
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the lowest {p['mode_count']} natural frequencies of a supported 3d component under static "
        "load",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  supports {dict(p['supports'])}; {static}; other exterior faces free",
        f"  static loads: {', '.join(loads)}",
        f"  result: {RESULT_FORMAT_PRESTRESSED}; layout: "
        f"{FIELD_LAYOUT_PRESTRESSED_P2 if p['element_order'] == 2 else FIELD_LAYOUT_PRESTRESSED}"])


# ============================================================================= the kind

def _by_type(functions):
    def pick(doc, *args, **kwargs):
        return functions.get(_type(doc), functions[SPECTRUM])(doc, *args, **kwargs)
    return pick


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=65,
    validate=_by_type({SPECTRUM: validate_response_spectrum3d, RANDOM: validate_random_vibration3d,
                       PRESTRESSED: validate_prestressed_modes3d}),
    run=_by_type({SPECTRUM: _run(_solve_spectrum), RANDOM: _run(_solve_random), PRESTRESSED: _run(_solve_prestressed)}),
    summary=_by_type({SPECTRUM: summary_response_spectrum3d, RANDOM: summary_random_vibration3d,
                      PRESTRESSED: summary_prestressed_modes3d}),
    result_types=(ResponseSpectrum3DRunResult, RandomVibration3DRunResult, PrestressedModes3DRunResult),
    fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for structural dynamics documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
