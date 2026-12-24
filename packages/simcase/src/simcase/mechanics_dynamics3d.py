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
are those of ``mechanics.buckling3d``; ``prestress_supports`` and
``prestress_displacement`` replace ``supports`` and ``prescribed_displacement`` in the static solve.

``mechanics.rotating_modes3d`` calls ``galerkin.rotating_modes3d``: the frequencies, growth rates and whirl of a body
that spins at each speed of a list, its critical speeds, and its mode shapes at one speed. The mechanical loads and
supports are those of ``mechanics.prestressed_modes3d`` and turn with the body; it takes no heat.
"""

from __future__ import annotations

import math
import time
import warnings

import numpy as np

from physmat.kernels import told_apart

from . import _stiff_cells, anisotropic3d, mechanics3d as m3, mesh3d_locking, prestress_notes, thermal3d as t3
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
ROTATING = "mechanics.rotating_modes3d"
RESULT_FORMAT_ROTATING = "mechanics.rotating_modes3d-result-v1"
FIELD_LAYOUT_ROTATING = "rotating-modes3d-p1-node-regions-v1"
FIELD_LAYOUT_ROTATING_P2 = "rotating-modes3d-p2-node-regions-v1"
MATERIAL_KEYS = m3.MODES_KEYS
RAYLEIGH_KEYS = m3.DAMPING_KEYS
#: galerkin's default number of integration points across the half-power bandwidth of the least damped mode
POINTS_PER_BANDWIDTH = 8
#: a response point must agree with a mesh node within this fraction of the mesh's largest extent
POINT_TOLERANCE = 1e-9
COMBINATIONS = ("srss", "cqc")
RIGID_RESPONSES = ("lindley_yow",)
#: the doubles the per-mode arrays may hold: about 400 MB at 8 bytes each
MAXIMUM_MODAL_VALUES = 50_000_000
#: a response spectrum whose modes carry less than this share of the total mass, with no zero-period acceleration
#: (absent or 0) to correct for the rest, is reported (W-MODES-INCOMPLETE)
MASS_SHARE = 0.90
MODES_INCOMPLETE = "W-MODES-INCOMPLETE"
#: the static deformation of a spinning body is outside the range of its ``static_deformation`` form
LARGE_STATIC = "W-LARGE-STATIC-DEFORMATION"
STATIC_FORMS = ("small", "large")
MAXIMUM_SPEEDS = 100
MAXIMUM_CRITICAL_SPEEDS = 20
#: a mode is a circular whirl of the whole section, whose frequency has one value in the stationary frame, from this
#: |whirl|: a lateral whirl has 1, ring modes with two and three nodal diameters 0.8 and 0.6
CIRCULAR_WHIRL = 0.95
#: the two keys of an entry that hold the body in the static solve
STATIC_KEYS = ("prestress_supports", "prestress_displacement")
#: a component counts as along the rotation axis when the axis is within this of it (1 - cosine)
AXIS_TOLERANCE = 1e-12
#: what to do about a shaft whose ends are held across its axis only
SLIDING = ("hold that direction on one face. A shaft on two pinned ends is written as half of its length with the middle face held "
           "along the axis, and that model leaves out every mode antisymmetric about the middle, so the second and the fourth "
           "bending frequency or critical speed are missing from its results")
#: the two transverse moments of inertia of an ``axisymmetric_rotor`` agree within this fraction
INERTIA_TOLERANCE = 0.01
#: a largest value that another choice of the analysis would change by more than this is reported: the missing mass where
#: the spectrum is still amplified (W-MODES-INCOMPLETE), SRSS of close modes, and the combination of rigid modes
CHANGE = 0.05
#: the same for the quasi-static response of the modes a random vibration leaves out, an estimate: a margin below CHANGE
MISSING_MODE_CHANGE = 0.04
CLOSE_MODES = "W-CLOSE-MODES"
RIGID_MODES = "W-RIGID-MODES"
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
#: and the share of each mode that moves with the base, saved with a rigid_response only
RIGID_FIELDS = {
    "rigid_response_coefficient": ("rigid_response_coefficient", "rigid_response_coefficient", "modes", None),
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
    "static_displacement": ("static_displacement", "static_displacement", "nodes", _XYZ),
    "static_stress": ("static_stress", "static_stress", "tetrahedra", _T),
}
#: the engine's arrays of a spinning body: the sweep over the speeds,
ROTATING_FIELDS = {
    "angular_velocity": ("angular_velocity", "angular_velocity", "speeds", None),
    "frequency": ("frequency", "frequency", "speeds_modes", None),
    "growth_rate": ("growth_rate", "growth_rate", "speeds_modes", None),
    "whirl": ("whirl", "whirl", "speeds_modes", None),
}
#: the critical speeds (saved when critical_speed_count is above 0),
CRITICAL_FIELDS = {
    "critical_angular_velocity": ("angular_velocity", "critical_angular_velocity", "critical_speeds", None),
    "critical_displacement": ("critical_displacement", "critical_displacement", "critical_speeds_nodes", _XYZ),
}
#: and the solve at ``mode_shape_speed``: complex modes and the static displacement under the spin and the loads
SHAPE_FIELDS = {
    "mass_normalized_displacement": ("mass_normalized_displacement", "mass_normalized_displacement", "modes_nodes",
                                     _XYZ),
    "displacement": ("displacement", "displacement", "nodes", _XYZ),
    "relative_residual": ("relative_residual", "relative_residual", "modes", None),
}
ROTATING_FRAME = ("every frequency, growth rate and whirl is measured in the frame that turns with the body; an "
                  "instrument that stands still sees other frequencies")
ROTATING_INDEX = ("each speed is sorted on its own by |omega|, so the same index at two speeds need not be the same mode")
ROTATING_SUPPORTS = ("the supports turn with the body: a stationary bearing, isotropic or not, is not modelled")
CRITICAL_MEANING = ("a frequency in the rotating frame is zero: a force that turns with the body, such as an unbalance, is "
                    "in resonance. For an axisymmetric rotor this is the forward synchronous whirl")
STABILITY_SCOPE = ("a growth rate above 0 beyond the engine's rounding threshold is unstable; only the given speeds are "
                   "checked, so an unstable range between them is not seen")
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
           *m3.held_component_slots(p),
           q("mode_count", "mode_count", ("BC",), required=True),
           q("excitation_direction", "excitation_direction", ("SL",), required=True),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)}]
    out += extra(p, q, obj, refused)
    base = f"{kind} shakes the supports; it takes no load on the body"
    shared = {key: base for key in ("traction", "gauge_pressure", "body_force_density", "force",
                                    "gravitational_acceleration")}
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
                {"pattern": f"{p}.rigid_response", "kind": "enum", "values": list(RIGID_RESPONSES)},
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
            "zero_period_acceleration", "rigid_response")},
        **{key: f"{RANDOM} takes response_points: {{name: [x, y, z]}}, not mesh numbers" for key in (
            "response_nodes", "response_elements")}})


def _slots_prestressed():
    p = "physics.*{" + PRESTRESSED + "}"
    # the loads, the heat and their refusals are the rows of mechanics.buckling3d
    own = {"type", "accept", "element_order", "linear_expansion_coefficient", "plane", "supports", "supports.*", "prescribed_displacement",
           "gravitational_acceleration", *MATERIAL_KEYS}
    old = "physics.*{" + m3.BUCKLING + "}."
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PRESTRESSED], "required": True}]
    out += [{**row, "pattern": f"{p}.{row['pattern'][len(old):]}"} for row in m3._slots_buckling()
            if row["pattern"][len(old):] not in own]
    out += [*m3.held_component_slots(p), *m3.held_component_slots(p, STATIC_KEYS),
            {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "required": True}]

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out += [refused("gravitational_acceleration", "give the weight as body_force_density: mass_density times the "
                    "gravitational acceleration"),
            refused("plane", f"{PRESTRESSED} solves the 3d body; plane is a 2D key"),
            refused("material_axes", anisotropic3d.axes_refusal(PRESTRESSED)),
            refused("excitation_direction", f"{PRESTRESSED} finds free vibrations; it takes no excitation")]
    out += [refused(key, f"{PRESTRESSED} takes it from materials.<m>")
            for key in (*MATERIAL_KEYS, "linear_expansion_coefficient")]
    out += [refused(key, f"{PRESTRESSED} does not rotate the body; {ROTATING} does")
            for key in ("rotation", "angular_velocity")]
    return out


def _slots_rotating():
    p, old = "physics.*{" + ROTATING + "}", "physics.*{" + PRESTRESSED + "}."

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    heat = ("stress_free_temperature", *m3.BUCKLING_HEAT_KEYS)
    own = {"type", "rotation", "angular_velocity"}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [ROTATING], "required": True}]
    for row in _slots_prestressed():
        key = row["pattern"][len(old):]
        if key.split(".")[0] in heat or key == "outward_heat_flux" or key in own:
            continue
        row = {**row, "pattern": f"{p}.{key}"}
        if "message" in row:
            row["message"] = row["message"].replace(PRESTRESSED, ROTATING).replace(m3.BUCKLING, ROTATING)
        out.append(row)
    out += [refused(key, f"{ROTATING} takes no heat; a thermal prestress belongs to {PRESTRESSED}")
            for key in (*heat, "outward_heat_flux")]
    out += [q("rotation_axis", "rotation_axis", ("SL",), required=True),
            q("position", "position", ("SL", "TA"), required=True),
            q("angular_velocity", "angular_velocity", ("QS", "AV", "TA"), required=True),
            {"pattern": f"{p}.static_deformation", "kind": "enum", "values": list(STATIC_FORMS), "default": "small",
             "default_reason": "absent: vibrations about the undeformed body, with the stress of linear statics"},
            q("critical_speed_count", "critical_speed_count", ("BC",), default=0,
              default_reason="absent: no critical speeds are searched for"),
            q("mode_shape_speed", "angular_velocity", default=None,
              default_reason="absent: no mode shapes are saved"),
            {"pattern": f"{p}.axisymmetric_rotor", "kind": "bool", "default": False,
             "default_reason": "absent: no frequency is converted to the stationary frame"},
            refused("rotation", f"{ROTATING} takes rotation_axis, position and angular_velocity on the entry"),
            refused("frequency", f"{ROTATING} takes the rotation speed as angular_velocity, in rpm, deg/s or rad/s")]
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
                 + _slots_rotating()
                 + _overrides({SPECTRUM: list(MATERIAL_KEYS), RANDOM: list(MATERIAL_KEYS), ROTATING: list(MATERIAL_KEYS),
                               PRESTRESSED: list(MATERIAL_KEYS + m3.BUCKLING_THERMAL_MATERIAL_KEYS)}))


TYPES = (SPECTRUM, RANDOM, PRESTRESSED, ROTATING)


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
    held = m3.check_supports(plan, comp, p, path, kind)
    count = p["mode_count"]
    if not 1 <= count <= m3.MAXIMUM_MODES:
        _refuse(f"{path}.mode_count: give 1 to {m3.MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    if kind in (SPECTRUM, RANDOM):
        where = f"{path}.excitation_direction"
        direction = m3._vector3(p["excitation_direction"], where, "excitation_direction")
        if not math.hypot(*direction) > 0:
            _refuse(f"{where}: the direction is zero; give a vector such as [0, 0, 1]", where, "E-DOMAIN")
        m3.support_notes(doc, plan, comp, held, path)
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
    if p.get("rigid_response") is not None and not a0:
        at = f"{path}.zero_period_acceleration"
        _refuse(f"{at}: rigid_response needs it above 0: the part of a mode that moves with the base is the zero-period "
                "acceleration over the mode's spectral acceleration, and it is not guessed from the spectrum", at,
                "E-KEY-MISSING" if a0 is None else "E-DOMAIN")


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


def _validate_static(doc, p, path, plan, kind):
    """The static supports and mechanical loads of an entry; returns the boundary names of its supports and loads."""
    comp = doc.component
    empty = [key for key in STATIC_KEYS if key in p and not p[key]]
    if empty:
        where = f"{path}.{empty[0]}"
        _refuse(f"{where}: name the supports of the static solve, or leave the key out to use supports", where,
                "E-KEY-MISSING")
    if static_keys(p) == STATIC_KEYS:                       # a face that only the static solve holds vibrates free
        m3.check_supports(plan, comp, p, path, kind, STATIC_KEYS)
    named = [*(p.get("supports") or {}), *(p.get("prescribed_displacement") or {})]
    for key, need in (("traction", "A load"), ("gauge_pressure", "Pressure")):
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
            named.append(boundary)
    m3._validate_loads(p, path)
    return named


def validate_prestressed_modes3d(doc) -> None:
    p, path, plan = _validate_common(doc, PRESTRESSED)
    comp = doc.component
    named = _validate_static(doc, p, path, plan, PRESTRESSED)
    thermal = m3.buckling_thermal(doc)
    if not (m3._mechanical_load(p) or thermal):
        _refuse(f"{path}: {NO_LOAD}", path, "E-KEY-MISSING")
    if thermal:
        m3._validate_heat_keys(doc, p, path, plan, comp, PRESTRESSED)
    m3.support_notes(doc, plan, comp, list(dict.fromkeys(named)), path)
    warn_released(doc, p)


def static_keys(p) -> tuple:
    """The two keys of the entry that hold the body in the static solve: ``STATIC_KEYS`` when either is given (together
    they then replace the supports of the vibration), else those of the vibration."""
    return STATIC_KEYS if any(key in p for key in STATIC_KEYS) else m3.SUPPORT_KEYS


def given_keys(p, keys) -> list:
    return [key for key in keys if p.get(key)]


def released_supports(p, rollers=None):
    """{boundary: words for the components} that the static solve holds there and the vibration does not, compared name by
    name. A roller holds the component normal to its face. ``rollers`` is {"supports" | "prestress_supports": {boundary: axis}} on a mesh;
    without it the answer is None when a face has a roller in one solve and components in the other."""
    out = {}
    if static_keys(p) != STATIC_KEYS:
        return out

    def hold(keys, boundary):
        """"fixed", "roller", a set of components, or None."""
        word = (p.get(keys[0]) or {}).get(boundary)
        comps = (p.get(keys[1]) or {}).get(boundary)
        return word if comps is None else set(comps)

    def components(keys, boundary, held):
        return {AXES[rollers[keys[0]][boundary]]} if held == "roller" else set(AXES) if held == "fixed" else held

    for boundary in [*(p.get(STATIC_KEYS[0]) or {}), *(p.get(STATIC_KEYS[1]) or {})]:
        static, vibrating = hold(STATIC_KEYS, boundary), hold(m3.SUPPORT_KEYS, boundary)
        if vibrating is None and static == "roller":
            out[boundary] = ["normal"]
        elif isinstance(static, str) and isinstance(vibrating, str):
            if static == "fixed" and vibrating == "roller":
                out[boundary] = ["tangential"]
        else:
            if rollers is None and "roller" in (static, vibrating):
                return None
            free = components(STATIC_KEYS, boundary, static) - (
                set() if vibrating is None else components(m3.SUPPORT_KEYS, boundary, vibrating))
            if free:
                out[boundary] = [axis for axis in AXES if axis in free]
    return out


def warn_released(doc, p, rollers=None) -> None:
    """The warning of ``released_supports``: with the document, or with its mesh when a roller's axis is needed."""
    released = released_supports(p, rollers)
    if released:
        prestress_notes.warn_released(doc, doc.sole_physics()[0], given_keys(p, STATIC_KEYS), given_keys(p, m3.SUPPORT_KEYS), released)


def warn_released_on_mesh(doc, p, axes, static_axes) -> None:
    """``warn_released`` where the document alone could not tell: a roller against components, whose axis the mesh gives."""
    if released_supports(p) is None:
        warn_released(doc, p, {keys[0]: {b: held_axes[b][0] for b, word in (p.get(keys[0]) or {}).items() if word == "roller"}
                               for keys, held_axes in ((m3.SUPPORT_KEYS, axes), (STATIC_KEYS, static_axes))})


def _check_axisymmetric_supports(p, path, axis) -> None:
    """A face held by components in a declared axisymmetric rotor is held alike in every direction across the axis: its
    held directions are none, the axis, all across the axis, or all three."""
    size = math.hypot(*axis)
    for key in (*m3.SUPPORT_KEYS[1:], *STATIC_KEYS[1:]):
        for boundary, comps in (p.get(key) or {}).items():
            odd = [c for c in AXES if (c in comps) == (len(comps) == 1)]          # the one held, or the one let go
            if len(comps) < 3 and abs(axis[AXES.index(odd[0])]) < (1 - AXIS_TOLERANCE) * size:
                where = f"{path}.{key}.{boundary}"
                _refuse(f"{where}: holds {' and '.join(c for c in AXES if c in comps)}, so this support is not the same in "
                        "every direction across rotation_axis, and axisymmetric_rotor declares that it is. The support turns "
                        "with the body: it is not a stationary bearing. Hold both components across the axis, or leave "
                        "axisymmetric_rotor out", where)


def rotation_speeds(p) -> list:
    """The entry's angular velocities in rad/s, in document order (one value or a tagged array)."""
    speed = p["angular_velocity"]
    return [float(v) for v in speed] if isinstance(speed, (list, tuple)) else [float(speed)]


def critical_speed_count(p) -> int:
    return int(p.get("critical_speed_count") or 0)


def static_form(p) -> str:
    return p.get("static_deformation") or "small"


def validate_rotating_modes3d(doc) -> None:
    p, path, plan = _validate_common(doc, ROTATING)
    named = _validate_static(doc, p, path, plan, ROTATING)
    axis = m3._vector3(p["rotation_axis"], f"{path}.rotation_axis", "rotation_axis")
    if not (all(math.isfinite(v) for v in axis) and math.hypot(*axis) > 0):
        _refuse(f"{path}.rotation_axis: the direction is zero; give a vector such as [0, 0, 1]", f"{path}.rotation_axis",
                "E-DOMAIN")
    m3._vector3(p["position"], f"{path}.position", "position (a point on the axis)")
    if p.get("axisymmetric_rotor"):
        _check_axisymmetric_supports(p, path, axis)
    where, speeds = f"{path}.angular_velocity", rotation_speeds(p)
    if not 1 <= len(speeds) <= MAXIMUM_SPEEDS:
        _refuse(f"{where}: give 1 to {MAXIMUM_SPEEDS} speeds (found {len(speeds)})", where, "E-DOMAIN")
    if any(not (v >= 0 and math.isfinite(v)) for v in speeds):
        _refuse(f"{where}: every speed is finite and at least 0; to turn the other way, reverse rotation_axis", where,
                "E-DOMAIN")
    if len(set(speeds)) != len(speeds):
        _refuse(f"{where}: each speed once (a value is repeated)", where, "E-DOMAIN")
    where, count = f"{path}.critical_speed_count", critical_speed_count(p)
    if not 0 <= count <= MAXIMUM_CRITICAL_SPEEDS:
        _refuse(f"{where}: give 0 to {MAXIMUM_CRITICAL_SPEEDS} critical speeds", where, "E-DOMAIN")
    if count and static_form(p) == "large":
        _refuse(f"{where}: critical speeds are found with static_deformation \"small\" only; with \"large\", look for the "
                "speed at which the lowest frequency of the list falls to zero", where)
    where, shown = f"{path}.mode_shape_speed", p.get("mode_shape_speed")
    if shown is not None and float(shown) not in speeds:
        _refuse(f"{where}: {float(shown):.9g} rad/s is not one of the angular_velocity values; give one of them", where,
                "E-DOMAIN")
    m3.support_notes(doc, plan, doc.component, list(dict.fromkeys(named)), path)
    warn_released(doc, p)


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
            "combination": p["combination"], "zero_period_acceleration": None if a0 is None else float(a0),
            "rigid_response": p.get("rigid_response")}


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
    fixed, supports, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    if quadratic is not None:
        fixed, supports, axes = m3.displacement_inputs(doc, mesh, built, quadratic)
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


def _warn(doc, code, key, message):
    """The warning ``code`` at ``physics.<name>.<key>``, acknowledged by the entry's ``accept``."""
    prestress_notes.warn(doc, next(iter(doc.si["physics"])), key, code, message)


def _modes(count) -> str:
    return "mode" if count == 1 else f"{count} modes"


def _warn_combination(doc, mesh, response, inputs):
    """The warnings of a response spectrum's modes and their combination (``galerkin.response_spectrum3d.combination_checks``).
    ``inputs`` are the arguments of its solve on ``mesh``; the mode after the last is looked for only where it decides."""
    from galerkin.response_spectrum3d import combination_checks, next_natural_frequency, rigid_response_coefficient
    spectrum = inputs["spectrum"]
    found, count = combination_checks(response, spectrum=spectrum), len(response.natural_frequency)
    following = None
    if (found.missing_mass_change or 0) > CHANGE:
        following = next_natural_frequency(mesh, **{key: inputs[key] for key in (
            "youngs_modulus", "poisson_ratio", "mass_density", "prescribed_displacement", "mode_count")})
        found = combination_checks(response, spectrum=spectrum, frequency=following)
    share = float(response.cumulative_effective_mass_ratio[-1])
    if share < MASS_SHARE and not response.zero_period_acceleration:        # 0 m/s^2 corrects nothing either
        _warn(doc, MODES_INCOMPLETE, "mode_count",
              f"the {_modes(count)} carr{'ies' if count == 1 else 'y'} {100 * share:.1f} % of the total mass along the excitation, below "
              f"{100 * MASS_SHARE:.0f} %, and no zero_period_acceleration above 0 corrects for the rest; the peaks can be too "
              "small. Ask more modes or give zero_period_acceleration")
    elif (found.missing_mass_change or 0) > CHANGE:
        _warn(doc, MODES_INCOMPLETE, "mode_count",
              f"the next mode, at {following:.6g} Hz, lies where the spectrum is still above zero_period_acceleration, which "
              "corrects only for modes that move with the base; the modes left out can raise "
              f"a largest displacement, stress or base shear by up to {_percent(found.missing_mass_change)}. Ask more modes, "
              "up to where the spectrum comes down to zero_period_acceleration")
    if (found.close_modes_change or 0) > CHANGE:
        _warn(doc, CLOSE_MODES, "combination",
              f"natural frequencies lie close together, and \"srss\" takes their peaks as unrelated: \"cqc\" changes a "
              f"largest displacement, stress or base shear by {_percent(found.close_modes_change)}. Use \"cqc\"")
    if (found.rigid_range_change or 0) > CHANGE:
        change = _percent(found.rigid_range_change)
        if response.zero_period_acceleration:
            below = int(np.sum(rigid_response_coefficient(
                frequency=response.natural_frequency, spectrum=spectrum,
                zero_period_acceleration=response.zero_period_acceleration) == 0))
            _warn(doc, RIGID_MODES, "combination",
                  "above the peak of the spectrum a mode moves partly with the base, and those parts and the mass left out come "
                  f"together, but \"{response.combination}\" takes them as unrelated. Added with their signs they change a largest "
                  f"displacement, stress or base shear by {change}; the peaks are probably too small. Set rigid_response: "
                  "\"lindley_yow\", which adds them so"
                  + (f". It leaves the {_modes(below)} below the peak to \"{response.combination}\", and with several there the "
                     "peaks can stay too small" if below else ""))
        else:
            _warn(doc, RIGID_MODES, "combination",
                  f"{found.rigid_modes} of the {count} modes lie where the spectrum has come down to its flat end: they move with "
                  "the base and peak together, but the combination takes them as unrelated. Added with their signs they "
                  f"change a largest displacement, stress or base shear by {change}. Give zero_period_acceleration and "
                  "rigid_response: \"lindley_yow\"")


def _percent(change):
    return f"{100 * change:.0f} %" if change < 10 else f"a factor of {1 + change:.3g}"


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
    group, quadratic = static_keys(p), None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, min(m3.MAXIMUM_UNKNOWNS_P2, m3.MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
    else:
        m3.check_size(mesh, m3._modes_bound())
    fixed, supports, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route, sliding=SLIDING)
    held, held_by, static_axes = m3.displacement_inputs(doc, mesh, built, keys=group)
    if group == STATIC_KEYS:
        m3.check_rigid_motions(doc, mesh, held, route, group, sliding=SLIDING)
        warn_released_on_mesh(doc, p, axes, static_axes)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, static_axes)
    if quadratic is not None:                    # every ten-node dof of a support's faces
        fixed, supports, _axes = m3.displacement_inputs(doc, mesh, built, quadratic)
        held, held_by, _axes = m3.displacement_inputs(doc, mesh, built, quadratic, group)
    m3._check_mode_count(doc, mesh, fixed, quadratic)
    body = p.get("body_force_density")
    kwargs = {**m3.modes_inputs(doc, mesh, fixed), "traction": traction or None,
              "body_force_density": None if body is None else [float(v) for v in body],
              "prestress_displacement": held if group == STATIC_KEYS else None}
    heat = m3.prestress_heat_inputs(doc, mesh, route, built, quadratic) if m3.buckling_thermal(doc) else None
    solve_mesh = load_mesh
    if quadratic is not None:
        solve_mesh = QuadraticMesh3D(load_mesh)
    return quadratic, solve_mesh, kwargs, heat, supports, held_by


@mesh3d_locking.reported
def _solve_prestressed(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic, solve_mesh, kwargs, heat_inputs, supports, held_by = _prepared_prestressed(doc, mesh, route, built)
    if quadratic is not None:                    # linear tetrahedra are judged by the solve
        mesh3d_locking.warn(doc, quadratic, kwargs["prescribed_displacement"], m3.THIN_PLATE)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    heat = None
    if heat_inputs is not None:
        heat, thermal = m3.solve_prestress_heat(doc, mesh, *heat_inputs, quadratic)
        kwargs.update(thermal)
    try:
        with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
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
    prestress_notes.warn_unstable(doc, name, given_keys(next(iter(doc.si["physics"].values())), STATIC_KEYS), modes.unstable_static_modes)
    result = PrestressedModes3DRunResult(doc, mesh, modes, route, supports,
                                         {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, None, held_by,
                                         quadratic, heat)
    return _finish(doc, result, ["frequencies under load " + ", ".join(f"{f:.12g}" for f in modes.frequency) + " Hz",
                                 result.unloaded_note()], verbose)


def solve_rotating_modes3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.rotating_modes3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_rotating_modes3d", ROTATING)
    return _solve_rotating(doc, mesh, route, built, 0.0, verbose)


def check_rotating_modes3d(document, mesh) -> None:
    """Refuse a ``mechanics.rotating_modes3d`` document on a mesh as ``run`` refuses it before the solves. How many
    critical speeds exist, and whether a large static shape is found, only ``run`` knows."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_rotating_modes3d", ROTATING)
    _prepared_rotating(doc, mesh, route, built)


def transverse_inertia(mesh, density, axis, point):
    """The two principal values of int rho r r^T dV (kg m^2) across the axis, r measured from it, smaller first."""
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    first = np.linalg.svd(axis[None])[2][1]
    across = np.array([first, np.cross(axis, first)])
    r = (np.asarray(mesh.nodes, dtype=float) - np.asarray(point, dtype=float)) @ across.T
    corner = r[np.asarray(mesh.tets)]                                  # (T, 4, 2)
    mass = np.asarray(mesh.volumes()) * np.array([density[name] for name in mesh.region_names])[np.asarray(mesh.regions)]
    total = corner.sum(axis=1)
    second = np.einsum("t,tai,taj->ij", mass / 20, corner, corner) + np.einsum("t,ti,tj->ij", mass / 20, total, total)
    return np.linalg.eigvalsh(second)


def _prepared_rotating(doc, mesh, route, built):
    """``_prepared_prestressed`` and the engine's keyword arguments of the spin; the inertia of a declared rotor is
    checked here."""
    name, p = next(iter(doc.si["physics"].items()))
    quadratic, solve_mesh, kwargs, _heat, supports, held_by = _prepared_prestressed(doc, mesh, route, built)
    if p.get("mode_shape_speed") is not None:
        _check_modal_size(doc, mesh, 6 * int(solve_mesh.num_nodes))
    axis, point = ([float(v) for v in p[key]] for key in ("rotation_axis", "position"))
    if p.get("axisymmetric_rotor"):
        low, high = transverse_inertia(mesh, kwargs["mass_density"], axis, point)
        if high - low > INERTIA_TOLERANCE * high:
            where = f"physics.{name}.axisymmetric_rotor"
            _refuse(f"{where}: the two moments of inertia across the axis are {low:.6g} and {high:.6g} kg m^2, more than "
                    f"{100 * INERTIA_TOLERANCE:.0f} % apart: the body is not axisymmetric about rotation_axis through "
                    "position, and its frequencies have no single value in the stationary frame. Correct the axis, or leave "
                    "the key out", where)
    return quadratic, solve_mesh, {**kwargs, "rotation_axis": axis, "position": point}, supports, held_by


@mesh3d_locking.reported
def _solve_rotating(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.rotating_modes3d import (LargeStaticDeformationWarning, campbell_diagram_3d, critical_speeds_3d,
                                           solve_rotating_modes_3d)
    name, p = doc.sole_physics()[0], next(iter(doc.si["physics"].values()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic, solve_mesh, kwargs, supports, held_by = _prepared_rotating(doc, mesh, route, built)
    mesh3d_locking.warn(doc, solve_mesh, kwargs["prescribed_displacement"],
                        "use element_order 2" if quadratic is None else m3.THIN_PLATE)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    speeds, form, count = rotation_speeds(p), static_form(p), critical_speed_count(p)

    def call(solve, **more):
        """The engine's result and the texts of its static-deformation warnings; any other warning passes on."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                out = solve(solve_mesh, **{**kwargs, **more})
            except ValueError as exc:
                _rotating_refusal(path, exc)
        texts = []
        for w in caught:
            if issubclass(w.category, LargeStaticDeformationWarning):
                texts.append(str(w.message))
            else:
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
        return out, texts

    sweep, texts = call(campbell_diagram_3d, angular_velocity=speeds, static_deformation=form)
    outside = [v for v in speeds if any(text.startswith(f"at {v:.6g} rad/s ") for text in texts)]
    shapes = critical = None
    if p.get("mode_shape_speed") is not None:
        shapes, _same = call(solve_rotating_modes_3d, angular_velocity=float(p["mode_shape_speed"]),
                             static_deformation=form)
    late = []
    if count:
        critical, late = call(critical_speeds_3d, mode_count=count)
    for key, found in (("angular_velocity", texts), ("critical_speed_count", late)):
        if found:
            # the engine's own sentence for the lowest speed outside the range
            first = found[0] if key == "critical_speed_count" else next(
                text for text in found if text.startswith(f"at {min(outside):.6g} rad/s "))
            prestress_notes.warn(doc, name, key, LARGE_STATIC, first.replace('static_deformation="large"', '"static_deformation": "large"')
                  + ("" if len(found) == 1 else f" (outside the range at {len(found)} of the {len(speeds)} speeds)"))
    arrays = (sweep, shapes, critical)
    if not all(np.isfinite(getattr(part, field)).all() for part, fields in zip(arrays, (
            ROTATING_FIELDS, SHAPE_FIELDS, CRITICAL_FIELDS)) if part is not None for field in {v[0] for v in fields.values()}):
        _refuse(f"{path}: the rotating eigen solve is not finite; check the materials, the speeds and the loads", path,
                "E-DOMAIN")
    counts = [sweep.unstable_static_modes] + ([] if critical is None else [critical.unstable_static_modes])
    prestress_notes.warn_unstable(doc, name, given_keys(next(iter(doc.si["physics"].values())), STATIC_KEYS), int(max(np.max(c) for c in counts)))
    result = RotatingModes3DRunResult(doc, mesh, sweep, route, supports,
                                      {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, held_by, quadratic,
                                      shapes, critical, outside)
    return _finish(doc, result, result.report(), verbose)


def _rotating_refusal(path, exc):
    """The engine's refusals that are known only after a solve, in its own words."""
    text = str(exc)
    if "at or above the buckling load" in text:
        _refuse(f"{path}: {text}. Lower the loads; mechanics.buckling3d gives the buckling load", path, "E-DOMAIN")
    if any(words in text for words in ("critical speed", "static equilibrium")):
        _refuse(f"{path}: {text}", path, "E-DOMAIN")
    _engine_refusal(path, exc, "rotating eigen solve")


def _finish(doc, result, lines, verbose):
    printed = [doc.summary(), *lines]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


@mesh3d_locking.reported
def _solve_spectrum(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.response_spectrum3d import solve_response_spectrum_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    fixed, supports, axes, quadratic = _prepared(doc, mesh, route, built)
    solve_mesh = mesh if quadratic is None else quadratic
    mesh3d_locking.warn(doc, mesh if quadratic is None else quadratic, fixed,
                        "use element_order 2" if quadratic is None else m3.THIN_PLATE)
    kwargs = spectrum_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
            response = solve_response_spectrum_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        _engine_refusal(path, exc, "response spectrum solve")
    t_solve = time.perf_counter() - t0
    share = float(response.cumulative_effective_mass_ratio[-1])
    _warn_combination(doc, solve_mesh, response, kwargs)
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


@mesh3d_locking.reported
def _solve_random(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.random_vibration3d import solve_random_vibration_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    fixed, supports, axes, quadratic = _prepared(doc, mesh, route, built)
    mesh3d_locking.warn(doc, mesh if quadratic is None else quadratic, fixed,
                        "use element_order 2" if quadratic is None else m3.THIN_PLATE)
    solve_mesh = mesh if quadratic is None else quadratic
    points = response_point_nodes(doc, solve_mesh)
    kwargs = random_inputs(doc, mesh, fixed, points)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with _stiff_cells.engine_locking(doc, f"{path}.element_order"):
            response = solve_random_vibration_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        _engine_refusal(path, exc, "random vibration solve")
    t_solve = time.perf_counter() - t0
    highest, end = float(response.natural_frequency[-1]), kwargs["frequency"][-1]
    if highest < end:
        told = told_apart(highest, end)
        _warn(doc, MODES_INCOMPLETE, "mode_count",
              f"the highest of the {len(response.natural_frequency)} modes is at {told[0]} Hz, below the end of the "
              f"excitation at {told[1]} Hz; modes inside the band may be missing. Ask more modes")
    elif response.missing_mode_change > MISSING_MODE_CHANGE:
        share = float(np.sum(response.effective_mass)) / response.all_mode_effective_mass
        _warn(doc, MODES_INCOMPLETE, "mode_count",
              f"the {len(response.natural_frequency)} modes carry {100 * share:.1f} % of the mass that moves along the "
              "excitation; the modes left out lie above the band but still follow the base, which can change the largest RMS "
              f"displacement or stress by about {_percent(response.missing_mode_change)}. Ask more modes")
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
        for key in self.engine_fields():
            out[key] = np.asarray(getattr(self, key))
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
                  **m3.supports_echo(p)}
        if "mode_count" in p:
            result["mode_count"] = int(p["mode_count"])
        if "excitation_direction" not in p:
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
        return {**SPECTRUM_FIELDS, **(MISSING_MASS_FIELDS if corrected else {}),
                **(RIGID_FIELDS if self.response.rigid_response else {})}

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
        if r.rigid_response:
            result["rigid_response"] = r.rigid_response
        result["missing_mass"] = vo(r.missing_mass, "effective_mass")
        result["modes"] = [
            {"index": i + 1, "frequency": vo(r.natural_frequency[i], "frequency"),
             "participation_factor": vo(r.participation_factor[i], "participation_factor"),
             "effective_mass": vo(r.effective_mass[i], "effective_mass"),
             "effective_mass_ratio": vo(r.effective_mass_ratio[i], "effective_mass_ratio"),
             "cumulative_effective_mass_ratio": vo(r.cumulative_effective_mass_ratio[i],
                                                   "cumulative_effective_mass_ratio"),
             "spectral_acceleration": vo(r.spectral_acceleration[i], "spectral_acceleration"),
             **({"rigid_response_coefficient": vo(r.rigid_response_coefficient[i], "rigid_response_coefficient")}
                if r.rigid_response else {})}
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


class _PrestressResult(_ModalResult):
    """What the results under static load share: the supports of the static solve, the ten-node mesh of ``element_order``
    2 (``quadratic``, or None) and the steady heat result of a thermal prestress (``heat``, or None)."""

    layouts = ()                 # of element_order 1 and 2

    def __init__(self, doc, mesh, response, route, supports, timings, built, axes, prestress_supports, quadratic, heat):
        super().__init__(doc, mesh, response, route, supports, timings, built, axes)
        self.prestress_supports, self.quadratic, self.heat = prestress_supports, quadratic, heat

    @property
    def field_layout(self):
        return self.layouts[self.quadratic is not None]

    @property
    def nodal_mesh(self):
        return self.mesh if self.quadratic is None else self.quadratic

    def arrays(self) -> dict:
        out = super().arrays()
        held = sorted(pair for pairs in self.prestress_supports.values() for pair in pairs)
        out["prestress_prescribed_node_ids"] = np.array([n for n, _ in held], dtype=np.int64)
        out["prestress_prescribed_components"] = np.array([c for _, c in held], dtype=np.int64)
        if self.heat is not None:
            out["temperature"] = np.asarray(self.temperature, dtype=float)
        return out

    @property
    def temperature(self):
        """K at every node (every ten-node dof at element_order 2) of the thermal prestress; None without one."""
        if self.heat is None:
            return None
        return self.heat.temperature if self.quadratic is None else self.heat.full_temperature

    @property
    def static_von_mises_stress(self):
        """(T,) Pa: the von Mises stress of the static solution in each tetrahedron."""
        s = np.asarray(self.response.static_stress)
        deviator = s - np.trace(s, axis1=1, axis2=2)[:, None, None] / 3 * np.eye(3)
        return np.sqrt(1.5 * np.sum(deviator ** 2, axis=(1, 2)))

    def static_state(self) -> dict:
        """The summary's ``static_state``: where the static displacement and von Mises stress are largest."""
        from .results_common import tagged_array as ta, value_object as vo
        size, stress = np.linalg.norm(self.response.static_displacement, axis=1), self.static_von_mises_stress
        n, t = int(size.argmax()), int(stress.argmax())
        nodes = np.asarray(self.mesh.nodes)
        return {"maximum_displacement": vo(size[n], "maximum_displacement"), "node": n,
                "position": ta(np.asarray(self.nodal_mesh.nodes)[n], "position"),
                "maximum_von_mises_stress": vo(stress[t], "maximum_von_mises_stress"), "tetrahedron": t,
                "region": self.mesh.region_names[int(np.asarray(self.mesh.regions)[t])],
                "centroid": ta(nodes[np.asarray(self.mesh.tets)[t]].mean(axis=0), "position")}

    def _static_echo(self, result, p):
        """The summary's static supports, loads and element order."""
        import copy
        result.update(m3.supports_echo(p, static_keys(p), STATIC_KEYS))
        for key in m3.BUCKLING_LOADS:
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)


class PrestressedModes3DRunResult(_PrestressResult):
    """The result of a ``mechanics.prestressed_modes3d`` run: the mesh, galerkin's ``PrestressedModes3DResult``
    (``response``; its arrays are also attributes of this result) and the route. ``quadratic`` is the ten-node mesh of
    ``element_order`` 2, ``heat`` the steady heat result of a thermal prestress."""

    result_format = RESULT_FORMAT_PRESTRESSED
    layouts = (FIELD_LAYOUT_PRESTRESSED, FIELD_LAYOUT_PRESTRESSED_P2)

    def engine_fields(self) -> dict:
        return PRESTRESSED_FIELDS

    def close_pairs(self) -> list:
        """1-based indices of consecutive modes whose frequencies agree within ``mechanics3d.CLOSE_PAIR``."""
        f = np.asarray(self.response.frequency, dtype=float)
        return [[i + 1, i + 2] for i in range(len(f) - 1) if f[i + 1] - f[i] <= m3.CLOSE_PAIR * f[i + 1]]

    def unloaded_note(self) -> str:
        return UNLOADED + (UNLOADED_P1 if self.quadratic is None else "")

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        result, p = self._common_summary(PRESTRESSED)
        self._static_echo(result, p)
        if self.heat is not None:
            result.update(m3.thermal_echo(p, self.temperature))
        r = self.response
        result["modes"] = [{"index": i + 1, "frequency": vo(float(f), "frequency"), "relative_residual": float(e)}
                           for i, (f, e) in enumerate(zip(r.frequency, r.relative_residual))]
        result["maximum_relative_residual"] = float(np.max(r.relative_residual))
        result["close_pairs"] = self.close_pairs()
        result["static_state"] = self.static_state()
        result["unstable_static_modes"] = int(r.unstable_static_modes)
        result["unloaded_frequencies"] = self.unloaded_note()
        results_common.dumps_summary(result)
        return result


class RotatingModes3DRunResult(_PrestressResult):
    """The result of a ``mechanics.rotating_modes3d`` run: the mesh, galerkin's ``CampbellDiagram3DResult``
    (``response``), its ``RotatingModes3DResult`` at ``mode_shape_speed`` (``shapes``, or None) and
    ``CriticalSpeeds3DResult`` (``critical``, or None), and the speeds whose static deformation is outside the form's
    range (``outside``). The saved arrays are also attributes of this result."""

    result_format = RESULT_FORMAT_ROTATING
    layouts = (FIELD_LAYOUT_ROTATING, FIELD_LAYOUT_ROTATING_P2)

    def __init__(self, doc, mesh, sweep, route, supports, timings, built, prestress_supports, quadratic, shapes, critical,
                 outside):
        super().__init__(doc, mesh, sweep, route, supports, timings, built, None, prestress_supports, quadratic, None)
        self.shapes, self.critical, self.outside = shapes, critical, outside

    def __getattr__(self, name):
        if name.startswith("_") or "critical" not in self.__dict__:
            raise AttributeError(name)
        for part, fields in self._parts():
            if name in fields:
                return getattr(part, fields[name][0])
        raise AttributeError(name)

    def _parts(self):
        return [(part, fields) for part, fields in ((self.response, ROTATING_FIELDS), (self.shapes, SHAPE_FIELDS),
                                                    (self.critical, CRITICAL_FIELDS)) if part is not None]

    def engine_fields(self) -> dict:
        return {key: spec for _part, fields in self._parts() for key, spec in fields.items()}

    def stationary(self, s, k):
        """``(signed angular frequency in the stationary frame in rad/s, None)`` of mode ``k`` at speed ``s``, or
        ``(None, why there is none)``. A whirl of sense +-1 at omega in the rotating frame turns at Omega +- omega."""
        p = next(iter(self.doc.si["physics"].values()))
        if not p.get("axisymmetric_rotor"):
            return None, "the document does not declare axisymmetric_rotor"
        if not self.response.angular_velocity[s]:
            return None, "the body is at rest: both frames are the same"
        whirl = float(self.response.whirl[s, k])
        if abs(whirl) < CIRCULAR_WHIRL:
            return None, f"the mode is no circular whirl of the whole section (|whirl| below {CIRCULAR_WHIRL})"
        return (float(self.response.angular_velocity[s])
                + math.copysign(1.0, whirl) * 2 * math.pi * float(self.response.frequency[s, k])), None

    def unstable(self) -> np.ndarray:
        """(speed, mode) booleans: the amplitude grows. The engine's rounding threshold separates growth from none."""
        from galerkin.rotating_modes3d import STABLE
        growth = np.asarray(self.response.growth_rate)
        return growth > STABLE * np.hypot(2 * np.pi * np.asarray(self.response.frequency), growth)

    def report(self) -> list:
        """The lines of the log: the table of the speeds and the critical speeds."""
        r, unstable = self.response, self.unstable()
        out = ["frequencies in the rotating frame (Hz), each speed sorted on its own:"]
        out += [f"  {w:.9g} rad/s ({w * 30 / math.pi:.6g} rpm): " + ", ".join(
            f"{f:.9g}" + (f" (unstable, growth {g:.4g} 1/s)" if bad else "")
            for f, g, bad in zip(r.frequency[s], r.growth_rate[s], unstable[s])) for s, w in enumerate(r.angular_velocity)]
        if self.critical is not None:
            out.append("critical speeds: " + ", ".join(f"{w:.9g} rad/s ({w * 30 / math.pi:.6g} rpm)"
                                                       for w in self.critical.angular_velocity))
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        result, p = self._common_summary(ROTATING)
        self._static_echo(result, p)
        r, unstable = self.response, self.unstable()
        result["rotation_axis"] = ta(p["rotation_axis"], "rotation_axis")
        result["position"] = ta(p["position"], "position")
        result["axisymmetric_rotor"] = bool(p.get("axisymmetric_rotor"))
        result["frame"] = "rotating"
        result["notes"] = [ROTATING_FRAME, ROTATING_INDEX, ROTATING_SUPPORTS]
        rows = []
        for s, speed in enumerate(r.angular_velocity):
            modes = []
            for k in range(r.frequency.shape[1]):
                turning, why = self.stationary(s, k)
                mode = {"index": k + 1, "frequency": vo(r.frequency[s, k], "frequency"),
                        "growth_rate": vo(r.growth_rate[s, k], "growth_rate"), "stable": not bool(unstable[s, k]),
                        "whirl_in_rotating_frame": vo(r.whirl[s, k], "whirl"), "stationary_frame": None}
                if turning is None:
                    mode["stationary_frame_absent"] = why
                else:
                    mode["stationary_frame"] = {
                        "frequency": vo(abs(turning) / (2 * math.pi), "frequency"),
                        "direction": "forward" if turning > 0 else "backward" if turning < 0 else None}
                modes.append(mode)
            rows.append({"angular_velocity": vo(speed, "angular_velocity"), "stable": not bool(unstable[s].any()),
                         "static_deformation_in_range": float(speed) not in self.outside,
                         "unstable_static_modes": int(r.unstable_static_modes[s]), "modes": modes})
        result["speeds"] = rows
        result["unstable_speeds"] = {"angular_velocity": ta(np.asarray(r.angular_velocity)[unstable.any(axis=1)],
                                                            "angular_velocity"), "note": STABILITY_SCOPE}
        result["static_deformation"] = self._static_summary(static_form(p))
        shown = p.get("mode_shape_speed")
        result["mode_shape_speed"] = None if shown is None else vo(shown, "angular_velocity")
        if self.shapes is not None:
            result["maximum_relative_residual"] = float(np.max(self.shapes.relative_residual))
        result["critical_speed_count"] = critical_speed_count(p)
        if self.critical is not None:
            result["critical_speeds"] = [
                {"index": i + 1, "critical_angular_velocity": vo(w, "critical_angular_velocity"),
                 "relative_residual": float(e), "unstable_static_modes": int(n)}
                for i, (w, e, n) in enumerate(zip(self.critical.angular_velocity, self.critical.relative_residual,
                                                  self.critical.unstable_static_modes))]
            result["critical_speed_meaning"] = CRITICAL_MEANING
        results_common.dumps_summary(result)
        return result

    def _static_summary(self, form) -> dict:
        from .results_common import value_object
        first = min(self.outside) if self.outside else None
        if first is None:
            note = "the static deformation is inside the form's range at every given speed"
        elif form == "small":
            note = (f"from {first:.6g} rad/s of the given speeds on, the static loads turn or strain the body more than "
                    "this form assumes; set \"static_deformation\": \"large\"")
        else:
            note = (f"from {first:.6g} rad/s of the given speeds on, the static strain is larger than the linear "
                    "stress-strain law assumes; no form of this type covers it")
        return {"form": form, "first_speed_outside_range": None if first is None
                else value_object(first, "angular_velocity"), "note": note}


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
            f"  {m3.supports_words(p)}, moving together along {[float(v) for v in p['excitation_direction']]}; "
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
    static = (f"the static solve is held by {m3.supports_words(p, STATIC_KEYS)}"
              if static_keys(p) == STATIC_KEYS else "the static solve has the same supports")
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the lowest {p['mode_count']} natural frequencies of a supported 3d component under static "
        "load",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  {m3.supports_words(p)}; {static}; other exterior faces free",
        f"  static loads: {', '.join(loads)}",
        f"  result: {RESULT_FORMAT_PRESTRESSED}; layout: "
        f"{FIELD_LAYOUT_PRESTRESSED_P2 if p['element_order'] == 2 else FIELD_LAYOUT_PRESTRESSED}"])


def summary_rotating_modes3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp, speeds = doc.component, rotation_speeds(p)
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = [key for key in m3.BUCKLING_LOADS if p.get(key) is not None]
    static = (f"the static solve is held by {m3.supports_words(p, STATIC_KEYS)}"
              if static_keys(p) == STATIC_KEYS else "the static solve has the same supports")
    turned = f"{speeds[0]:.6g} rad/s" if len(speeds) == 1 else (
        f"{len(speeds)} speeds from {min(speeds):.6g} to {max(speeds):.6g} rad/s")
    count, turning = critical_speed_count(p), m3.supports_words(p).removeprefix("supports ")
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the {p['mode_count']} rotating-frame modes of lowest |omega| of a spinning 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  spin: {turned} about {[float(v) for v in p['rotation_axis']]} through {[float(v) for v in p['position']]} m; "
        f"static_deformation {static_form(p)}" + (f"; {count} critical speed(s)" if count else ""),
        f"  supports, turning with the body: {turning}; {static}; other exterior faces free",
        f"  static loads: the centrifugal force{''.join(', ' + key for key in loads)}",
        f"  result: {RESULT_FORMAT_ROTATING}; layout: "
        f"{FIELD_LAYOUT_ROTATING_P2 if p['element_order'] == 2 else FIELD_LAYOUT_ROTATING}"])


# ============================================================================= the kind

def _by_type(functions):
    def pick(doc, *args, **kwargs):
        return functions.get(_type(doc), functions[SPECTRUM])(doc, *args, **kwargs)
    return pick


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=65,
    validate=_by_type({SPECTRUM: validate_response_spectrum3d, RANDOM: validate_random_vibration3d,
                       PRESTRESSED: validate_prestressed_modes3d, ROTATING: validate_rotating_modes3d}),
    run=_by_type({SPECTRUM: _run(_solve_spectrum), RANDOM: _run(_solve_random), PRESTRESSED: _run(_solve_prestressed),
                  ROTATING: _run(_solve_rotating)}),
    summary=_by_type({SPECTRUM: summary_response_spectrum3d, RANDOM: summary_random_vibration3d,
                      PRESTRESSED: summary_prestressed_modes3d, ROTATING: summary_rotating_modes3d}),
    result_types=(ResponseSpectrum3DRunResult, RandomVibration3DRunResult, PrestressedModes3DRunResult,
                  RotatingModes3DRunResult),
    fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for structural dynamics documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
