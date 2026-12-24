# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.explicit_dynamics3d``: explicit finite-strain dynamics of a 3d component, with rigid contact.

The run is ``galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d``: central difference on linear tetrahedra with
the lumped mass, Neo-Hookean by default (``model`` as ``mechanics.hyperelasticity3d``, or ``j2_plasticity``: the
engine's finite-strain J2 plasticity with the yield stress and hardening of the materials), rigid planes and spheres
with Coulomb friction by penalty. The geometry, mesh routes, boundary names and supports are those of the other 3D
mechanics kinds (``simcase.mechanics3d``).

Before the solve the kind estimates the run's cost from the mesh: the stable step of the engine page's element
bound at the reference state (with the contact term), the step the run will take, the steps and the element-steps.
It gives them as ``I-EXPLICIT-COST``, warns above ``WARN_ELEMENT_STEPS`` (``W-EXPLICIT-COST``) and refuses above
``maximum_element_steps`` (``E-EXPLICIT-COST``, default ``DEFAULT_MAXIMUM_ELEMENT_STEPS``). After the run it warns
when the energy balance error passes ``ENERGY_LEVEL`` of the run's energy scale (``W-EXPLICIT-ENERGY-BALANCE``) and when a
penetration passes ``PENETRATION_FRACTION`` of the smallest contact-face edge (``W-PENETRATION``). With
``j2_plasticity`` it warns before the solve of a velocity step above the Hugoniot elastic limit's particle velocity
(``W-EXPLICIT-PLASTIC-SHOCK``); ``artificial_viscosity`` (off by default) lowers the ringing behind a step front.

Physics keys: ``model``, ``supports``, ``prescribed_displacement`` and ``prescribed_velocity`` ({boundary: {"x"?,
"y"?, "z"?: value or drive}}), ``initial_displacement`` and ``initial_velocity`` ({region: vector}), ``traction``
({boundary: load}) and ``body_force_density`` (a load), ``mass_proportional_damping_coefficient``, ``contact``
({name: {"boundary", "rigid_plane" | "rigid_sphere", "friction_coefficient", "displacement"}}),
``contact_penalty_factor``, ``artificial_viscosity`` (the engine's two factors), ``time_step``, ``safety_factor``, ``maximum_element_steps`` and ``accept``. A drive is
``em.transient_eddy2d``'s: a constant, a ``sine`` or a ``table`` waveform. A load (and a contact displacement) is a
vector, or ``{"value": vector, "factor": drive}`` with a dimensionless drive. The study is ``{"type": "transient",
"time": ...}``, the output times.
"""

from __future__ import annotations

import copy
import json
import math
import re
import time
import warnings

import numpy as np
from galerkin.explicit_dynamics3d import ENERGY_BALANCE_LEVEL

from physmat.kernels import told_apart

from . import _small_strain, mechanics3d as m3, mechanics_nonlinear3d as nl, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .em_transient_eddy2d import _check_drive, _drive_slots, waveform
from .registry import PhysicsKind, register

PHYSICS = "mechanics.explicit_dynamics3d"
RESULT_FORMAT = "mechanics.explicit_dynamics3d-result-v1"
FIELD_LAYOUT = "explicit-dynamics3d-p1-node-tet-regions-v1"
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio", "mass_density")
COMPONENTS = ("x", "y", "z")
#: the engine refuses a Poisson ratio above this (linear tetrahedra lock volumetrically), and at or below -1
MAX_POISSON_RATIO = 0.45
#: the engine's default safety factor and contact penalty factor
DEFAULT_SAFETY_FACTOR = 0.9
DEFAULT_PENALTY_FACTOR = 1.0


def _default_contact_step_limit():
    from galerkin.explicit_dynamics3d import DEFAULT_CONTACT_STEP_LIMIT
    return DEFAULT_CONTACT_STEP_LIMIT


def contact_step_limit(p):
    """The document's contact_step_limit: its value, None when written null (no cap), the engine's default when
    absent."""
    return p["contact_step_limit"] if "contact_step_limit" in p else _default_contact_step_limit()
#: element-steps (steps x tetrahedra) above which a run is warned of, and the default limit above which it is refused
WARN_ELEMENT_STEPS = 1e9
DEFAULT_MAXIMUM_ELEMENT_STEPS = 10_000_000_000
#: the rate the time estimate uses: 0.14 s per step at 105,456 tetrahedra on one thread, Neo-Hookean (the engine
#: page's machine); a rough figure a reader scales to their own
SECONDS_PER_ELEMENT_STEP = 1.4e-6
#: the most values the stored outputs may hold: times x nodes x 12 (displacement, velocity, reaction, contact force)
MAXIMUM_OUTPUT_VALUES = 50_000_000
#: W-EXPLICIT-ENERGY-BALANCE: the largest |energy_balance_error| over the steps above this fraction of the energy scale
#: (the engine's level for its EnergyBalanceWarning, taken from one place)
ENERGY_LEVEL = ENERGY_BALANCE_LEVEL
#: W-PENETRATION: the largest penetration above this fraction of the smallest edge of the contact faces
PENETRATION_FRACTION = 0.05
#: W-CONTACT-FACING: a contact boundary none of whose faces faces its surface within this angle (degrees) at the
#: start: a vertical side named for a floor is at 90; a block tilted 45 degrees and a sphere face it within it
FACING_ANGLE = 60.0
#: W-CONTACT-SPHERE-SIZE: a rigid sphere's radius below this multiple of the median edge of its contact faces
SPHERE_EDGE_FACTOR = 2.0
HISTORY_FILE = "history.csv"
_ELEMENT_CHUNK = 20_000
#: the engine's J2 plasticity: the model type, its keys, its hardening rules and the material keys each rule reads
PLASTIC_MODEL = "j2_plasticity"
MODEL_TYPES = {**nl.MODEL_TYPES, PLASTIC_MODEL: ("hardening", "nodal_volume")}
HARDENING_RULES = {"linear": ("yield_stress", "isotropic_hardening_modulus"),
                   "voce": ("yield_stress", "saturation_stress", "saturation_rate", "isotropic_hardening_modulus"),
                   "table": ("yield_stress", "flow_stress_table")}
#: the plasticity keys a material may give (the names mechanics.plasticity3d reads, and the Voce and table keys)
PLASTIC_MATERIAL_KEYS = ("yield_stress", "isotropic_hardening_modulus", "saturation_stress", "saturation_rate",
                         "flow_stress_table")
#: W-EXPLICIT-PLASTIC-SHOCK: a velocity change counts as a step when it is faster than this many element transit
#: times h_min / c_L, and warns when it exceeds this fraction of v_HEL. 18 from a measured ladder (copper in uniaxial
#: strain at 200 and 60 m/s, 1.5 and 0.75 mm): the mean plastic strain behind the shock was off by more than 10 % for
#: every ramp up to 12 h_min / c_L (a step: +15 to +44 %) and by at most 7.4 % at 18
SHOCK_TRANSIT_TIMES = 18.0
#: the ladder's words, in the warning
SHOCK_LADDER = ("on a uniaxial-strain ladder (copper, 200 and 60 m/s) a step left the plastic strain behind the "
                "shock +15 to +44 % high, a ramp over 3 h_min / c_L +14 to +39 %, over 18 h_min / c_L +3 to +7 %")
#: the sentence of the warning without and with artificial_viscosity
SHOCK_WORDS = {
    False: "Without artificial_viscosity the ringing of the central difference behind a plastic shock is locked into "
           f"equivalent_plastic_strain, and the energy balance does not show it: {SHOCK_LADDER}. artificial_viscosity "
           "lowers it.",
    True: "The artificial_viscosity of this document lowers the ringing that a plastic shock locks into "
          "equivalent_plastic_strain, but does not remove it, and the energy balance does not show it: aluminium in "
          "uniaxial strain under a 400 m/s step was +13.4, +5.8 and +3.4 % off on 100, 200 and 400 cells with the "
          "default factors, +29.7, +17.0 and +10.1 % without."}
SHOCK_FRACTION = 1.0
#: the most extrema of a sine drive the step check walks; beyond it a half period is judged alone
_SINE_EXTREMA = 1_000_000

PLASTIC_FIELDS = {
    "equivalent_plastic_strain": ("equivalent_plastic_strain", "times_tetrahedra", "time", None),
    "pressure": ("pressure", "times_tetrahedra", "time", None),
}
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "time": ("time", "times", None, None),
    "interpolated": (None, "times", None, None),
    "displacement": ("displacement", "times_nodes", "time", ["x", "y", "z"]),
    "velocity": ("velocity", "times_nodes", "time", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "times_nodes", "time", ["x", "y", "z"]),
    "contact_force": ("contact_force", "times_nodes", "time", ["x", "y", "z"]),
}
#: the history columns: (column, result attribute or None, unit)
HISTORY = (("time_s", "time"), ("interpolated", "interpolated"), ("kinetic_energy_J", "kinetic_energy"),
           ("strain_energy_J", "strain_energy"), ("external_work_J", "external_work"),
           ("dissipated_energy_J", "dissipated_energy"), ("contact_energy_J", "contact_energy"),
           ("frictional_dissipated_energy_J", "frictional_dissipated_energy"),
           ("rigid_surface_work_J", "rigid_surface_work"), ("energy_balance_error_J", "energy_balance_error"))
#: with j2_plasticity the plastic work joins the energy terms, before energy_balance_error_J
PLASTIC_HISTORY = ("plastic_dissipated_energy_J", "plastic_dissipated_energy")


#: with artificial_viscosity its work joins the energy terms too, before energy_balance_error_J
VISCOUS_HISTORY = ("viscous_dissipated_energy_J", "viscous_dissipated_energy")
#: the engine's default factors of ArtificialViscosity (linear, quadratic)
VISCOSITY_DEFAULTS = {"linear_bulk_viscosity_coefficient": 0.06, "quadratic_bulk_viscosity_coefficient": 1.2}
#: the ringing of a step front in the registered elastic bars (the page's "Step fronts ring")
RINGING = ("the front of a velocity step rings: in 31 of 32 elastic bars the largest speed at the far end was 11 to 53 % "
           "above the exact one, whatever the element size, while the mean behind the front was within 5 % in 30 of 32 bars")

#: a start that differs from the initial velocity by less than this share of the largest speed is no step
STEP_SHARE = 0.01


#: the same of stresses: the axial stress halfway along 48 other bars
STRESS_RINGING = ("in 48 elastic bars the largest axial stress halfway was 23 to 48 % above the exact one, while its mean behind the "
                  "front was within 2.2 %")


def viscosity(p):
    """The document's artificial viscosity as {coefficient: float}, the engine's defaults filled in; None without
    the key (off)."""
    given = p.get("artificial_viscosity")
    return None if given is None else {k: float(given.get(k, v)) for k, v in VISCOSITY_DEFAULTS.items()}


def viscous_step_factor(p) -> float:
    """The engine's step factor of a body at rest with the document's viscosity, sqrt(1 + C_l^2) - C_l (1 without)."""
    v = viscosity(p)
    if v is None:
        return 1.0
    c = v["linear_bulk_viscosity_coefficient"]
    return math.sqrt(1.0 + c * c) - c


#: a front is a step's when the load stays beside it for more than this many times as long as it takes
HOLD = 2.0


def stepped_front(times, values) -> float:
    """``quickest_front`` of a history that may come on in several steps: the shortest over the history, over what is left of it below
    each level that it holds from half of its largest size up, and over what stands on each level that it holds below half."""
    t, v = np.asarray(times, dtype=float), np.abs(np.asarray(values, dtype=float))
    top = v.max(initial=0.0)
    if not top > 0:
        return math.inf
    levels = np.unique(np.round(v[1:][np.abs(np.diff(v)) <= 1e-9 * top] / top, 9)) * top
    levels = levels[(levels > 0) & (levels < top * (1 - 1e-9))]
    levels = levels[np.unique(np.linspace(0, len(levels) - 1, min(len(levels), 32)).round().astype(int))] if len(levels) else levels
    parts = [np.minimum(v, level) if level >= top / 2 else np.maximum(v - level, 0.0) for level in levels]
    return min(quickest_front(t, part) for part in [values, *parts])


def quickest_front(times, values) -> float:
    """The shortest time (s) in which the size of a piecewise linear history passes between a tenth and nine tenths of
    its largest value, up or down, from zero before times[0], beside a stretch above nine tenths that is more than
    HOLD times as long; inf without such a front. (A sine stays there 0.9 and a smooth pulse 0.7 times as long as its
    front takes, so an oscillation has none.)"""
    t, v = np.asarray(times, dtype=float), np.asarray(values, dtype=float)
    t, v = np.concatenate([t[:1], t]), np.concatenate([[0.0], v])
    turn = np.flatnonzero(v[:-1] * v[1:] < 0)              # the size of a history that changes sign has a corner at zero
    t = np.insert(t, turn + 1, t[turn] + (t[turn + 1] - t[turn]) * v[turn] / (v[turn] - v[turn + 1]))
    v = np.abs(np.insert(v, turn + 1, 0.0))
    if not v.max() > 0:
        return math.inf
    v = v / v.max()
    crossed = []                                           # (level, time), in order; the history starts from zero
    for a, b, start, end in zip(v[:-1], v[1:], t[:-1], t[1:]):
        for level in (0.1, 0.9) if b > a else (0.9, 0.1):
            if min(a, b) < level <= max(a, b):
                crossed.append((level, start + (end - start) * (level - a) / (b - a)))
    best, k = math.inf, 0
    while k < len(crossed):
        if crossed[k][0] == 0.1:
            k += 1
            continue
        up, down = crossed[k][1], crossed[k + 1][1] if k + 1 < len(crossed) else t[-1]       # above nine tenths
        fronts = [up - crossed[k - 1][1]] if crossed[k - 1][0] == 0.1 else []
        if k + 2 < len(crossed) and crossed[k + 2][0] == 0.1:
            fronts.append(crossed[k + 2][1] - down)
        best = min([best] + [f for f in fronts if down - up > HOLD * f])
        k += 2
    return float(best)


def sudden_traction(doc, mesh) -> bool:
    """Whether a traction comes on or goes off (``stepped_front``) in less than a bar wave, sqrt(E/rho), takes along
    the longest edge of the mesh's tetrahedra."""
    _name, p, _path = _entry(doc)
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    edges = np.max([np.linalg.norm(x[:, a] - x[:, b], axis=1) for a in range(4) for b in range(a)], axis=0)
    regions, table, materials = np.asarray(mesh.regions), t3._region_materials(doc, mesh), doc.si["materials"]
    window = max(edges[regions == i].max(initial=0.0) * math.sqrt(float(materials[table[r]]["mass_density"])
                                                                  / float(materials[table[r]]["youngs_modulus"]))
                 for i, r in enumerate(mesh.region_names))
    times = output_times(doc)
    for value in (p.get("traction") or {}).values():
        if not np.any(_load_components(value)):
            continue
        factor = value["factor"] if _is_load(value) else 1.0
        if isinstance(factor, dict) and factor["waveform"] == "sine":       # one period, or what the run holds of it
            t = np.linspace(times[0], min(times[-1], times[0] + 1.0 / float(factor["frequency"])), 257)
            v = [waveform(factor)(s) for s in t]
        else:
            t, v = _drive_points(factor, times[0], times[-1])
        if stepped_front(t, v) < window:
            return True
    return False


def sends_step(doc, mesh, built, largest, step) -> bool:
    """Whether the document sends a step front into the body: a rigid contact, a sudden traction
    (``sudden_traction``), or a support or prescribed motion whose
    velocity at time[0] differs from the initial velocity of its nodes by more than STEP_SHARE of the run's largest
    speed. (Regions that share nodes start at one velocity, so an initial velocity alone sends none.)"""
    _name, p, _path = _entry(doc)
    if p.get("contact") or sudden_traction(doc, mesh):
        return True
    held, driven = motion_inputs(doc, mesh, built)[:2]
    start = initial_state(doc, mesh, "initial_velocity")
    t0 = output_times(doc)[0]
    for given, slope in ((held, True), (driven, False)):
        for (node, c), value in given.items():
            if not callable(value):
                v = 0.0 if slope else float(value)
            else:
                v = (value(t0 + step) - value(t0)) / step if slope else value(t0)
            if abs(v - (0.0 if start is None else float(start[node, c]))) > STEP_SHARE * largest:
                return True
    return False


def is_plastic(p) -> bool:
    """Whether a physics entry runs the engine's J2 plasticity."""
    model = p.get("model")
    return model is not None and model.get("type") == PLASTIC_MODEL


def hardening_rule(p) -> str:
    return (p.get("model") or {}).get("hardening", "linear")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def load(key, quantity):
        """A vector, or {"value": vector, "factor": a dimensionless drive}."""
        return ([q(key, quantity, ("SL", "TA", "OBJECT")), q(f"{key}.value", quantity, ("SL", "TA"), required=True)]
                + _drive_slots(f"{p}.{key}", "factor", "load_path_factor"))

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           obj("model"),
           {"pattern": f"{p}.model.type", "kind": "enum", "values": list(MODEL_TYPES), "required": True},
           {"pattern": f"{p}.model.hardening", "kind": "enum", "values": list(HARDENING_RULES)},
           {"pattern": f"{p}.model.nodal_volume", "kind": "bool"},
           q("model.c01_fraction", "c01_fraction", ("BD", "AV")),
           {"pattern": f"{p}.model.terms", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.model.terms[]", "kind": "structural", "forms": ["OBJECT"]},
           q("model.terms[].weight", "ogden_relative_weight", ("BD", "AV"), required=True),
           q("model.terms[].exponent", "ogden_exponent", ("BD", "AV"), required=True),
           obj("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)}]
    for key, quantity in (("prescribed_displacement", "displacement"), ("prescribed_velocity", "velocity")):
        out += [obj(key), obj(f"{key}.*")]
        for c in COMPONENTS:
            out += _drive_slots(f"{p}.{key}.*", c, quantity)
    for key, quantity in (("initial_displacement", "displacement"), ("initial_velocity", "velocity")):
        out += [obj(key), q(f"{key}.*", quantity, ("SL", "TA"))]
    out += [obj("traction")] + load("traction.*", "traction") + load("body_force_density", "body_force_density")
    out += [q("mass_proportional_damping_coefficient", "mass_proportional_damping_coefficient", default=None,
              default_reason="absent: no mass-proportional damping (alpha = 0)"),
            obj("contact"), obj("contact.*"),
            {"pattern": f"{p}.contact.*.boundary", "kind": "string", "required": True},
            obj("contact.*.rigid_plane"),
            q("contact.*.rigid_plane.point", "position", ("SL", "TA"), required=True),
            q("contact.*.rigid_plane.normal", "normal_direction", ("SL",), required=True),
            obj("contact.*.rigid_sphere"),
            q("contact.*.rigid_sphere.center", "position", ("SL", "TA"), required=True),
            q("contact.*.rigid_sphere.radius", "length", required=True),
            q("contact.*.friction_coefficient", "friction_coefficient", ("BD", "AV"), default=0,
              default_reason="absent: frictionless")]
    out += load("contact.*.displacement", "displacement")
    out += [q("contact_penalty_factor", "contact_penalty_factor", ("BD", "AV"), default=DEFAULT_PENALTY_FACTOR,
              default_reason="the engine's default penalty factor"),
            obj("artificial_viscosity")]
    out += [q(f"artificial_viscosity.{key}", key, ("BD", "AV"), default=value,
              default_reason="the engine's default factor, once artificial_viscosity is given")
            for key, value in VISCOSITY_DEFAULTS.items()]
    out += [q("time_step", "time_step", default=None,
              default_reason="absent: the automatic step (safety_factor times the stable-step estimate)"),
            q("safety_factor", "safety_factor", ("BD", "AV"), default=DEFAULT_SAFETY_FACTOR,
              default_reason="the engine's default safety factor"),
            q("contact_step_limit", "contact_step_limit", ("BD", "AV", "NULL"), default=0.5,
              default_reason="the engine's default cap omega_c dt <= 0.5 while contact is declared; null for none"),
            q("maximum_element_steps", "maximum_element_steps", ("BC",), default=DEFAULT_MAXIMUM_ELEMENT_STEPS,
              default_reason="the default limit of an explicit run's work")]
    out += [refused(key, f"{PHYSICS} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused("element_order", f"{PHYSICS} solves on linear tetrahedra; element_order is not taken"),
            refused("gauge_pressure", "a pressure follows the deforming face, which the explicit engine does not "
                    "model; give a nominal traction (Pa of reference area)"),
            refused("gravitational_acceleration", "give the weight as body_force_density, rho g per unit volume "
                    "(such as [\"0 N/m^3\", \"0 N/m^3\", \"-76500 N/m^3\"] for steel)"),
            refused("force", "point loads are not supported; give a traction on a boundary"),
            refused("plane", f"{PHYSICS} solves the 3d body; plane is a 2D key"),
            refused("load_steps", f"{PHYSICS} integrates in time over study.time"),
            refused("load_factors", f"{PHYSICS} integrates in time over study.time; a load's time history is its "
                    "factor drive"),
            refused("absolute_pressure", "an absolute pressure is not a load", "E-ABSOLUTE-AS-LOAD")]
    out += [refused(key, f"{PHYSICS} has no heat; it is isothermal") for key in nl._HEAT_KEYS]
    reads = list(MATERIAL_KEYS) + [k for k in PLASTIC_MATERIAL_KEYS if k != "flow_stress_table"]
    out += [row for row in nl._overrides({PHYSICS: reads}) if row["pattern"] != "study"]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{PHYSICS} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


def _is_load(value):
    return isinstance(value, dict)


def _check_load(value, where, key):
    """A vector, or {"value": vector, "factor": drive}."""
    if _is_load(value):
        extra = sorted(set(value) - {"value", "factor"})
        if extra:
            _refuse(f"{where}.{extra[0]}: a load takes value and factor", f"{where}.{extra[0]}", "E-KEY-UNKNOWN")
        if "factor" not in value:
            _refuse(f"{where}.factor: a load object gives its factor (a drive); a constant load is the vector alone",
                    f"{where}.factor", "E-KEY-MISSING")
        m3._vector3(value["value"], f"{where}.value", key)
        _check_drive(value["factor"], f"{where}.factor")
    else:
        m3._vector3(value, where, key)


def output_times(doc) -> list:
    from .transient_thermal_contract import study_times_03
    try:
        times = study_times_03(doc)
    except DocumentError as exc:
        raise DocumentError(str(exc), path=exc.path or "study.time", code="E-DOMAIN" if exc.code == "E-CONTRACT"
                            else exc.code) from None
    return [float(t) for t in times]


def validate_explicit_dynamics3d(doc) -> None:
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p, path = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {PHYSICS} (for example "5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    m3.check_materials(doc, plan, MATERIAL_KEYS, PHYSICS)
    materials = doc.si["materials"]
    for mname in dict.fromkeys(plan.regions.values()):
        spec = materials[mname]
        nu, e, rho = float(spec["poisson_ratio"]), float(spec["youngs_modulus"]), float(spec["mass_density"])
        where = f"materials.{mname}"
        if not -1 < nu <= MAX_POISSON_RATIO:
            _refuse(f"{where}.poisson_ratio: {nu:g} is outside (-1, {MAX_POISSON_RATIO}]; linear tetrahedra lock "
                    "volumetrically as the Poisson ratio approaches 0.5, so the explicit engine takes at most "
                    f"{MAX_POISSON_RATIO}", f"{where}.poisson_ratio", "E-DOMAIN")
        if not (math.isfinite(e) and e > 0):
            _refuse(f"{where}.youngs_modulus: must be positive", f"{where}.youngs_modulus", "E-DOMAIN")
        if not (math.isfinite(rho) and rho > 0):
            _refuse(f"{where}.mass_density: must be positive", f"{where}.mass_density", "E-DOMAIN")
    if p.get("model") is not None:
        _validate_model(doc, plan, path, p["model"])
    plastic_materials(doc, plan, p)
    for key in ("supports", "prescribed_displacement", "prescribed_velocity", "traction"):
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", "A boundary condition")
    for boundary in p.get("prescribed_displacement") or {}:
        if boundary in (p.get("supports") or {}):
            _refuse(f"{path}.prescribed_displacement.{boundary}: {boundary!r} also has a support; give that "
                    "boundary one entry", f"{path}.prescribed_displacement.{boundary}")
    for key in ("prescribed_displacement", "prescribed_velocity"):
        for boundary, comps in (p.get(key) or {}).items():
            where = f"{path}.{key}.{boundary}"
            if not comps:
                _refuse(f"{where}: give at least one of x, y and z", where, "E-KEY-MISSING")
            for c, spec in comps.items():
                _check_drive(spec, f"{where}.{c}")
    regions = set(plan.regions)
    for key in ("initial_displacement", "initial_velocity"):
        for region, vector in (p.get(key) or {}).items():
            where = f"{path}.{key}.{region}"
            if region not in regions:
                _refuse(f"{where}: {region!r} is not a region of the mesh (the regions: {sorted(regions)})", where,
                        "E-SELECTION-UNKNOWN")
            m3._vector3(vector, where, key)
    for boundary, value in (p.get("traction") or {}).items():
        _check_load(value, f"{path}.traction.{boundary}", "traction")
    if p.get("body_force_density") is not None:
        _check_load(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    damping = p.get("mass_proportional_damping_coefficient")
    if damping is not None and not (math.isfinite(damping) and damping >= 0):
        _refuse(f"{path}.mass_proportional_damping_coefficient: finite and at least 0",
                f"{path}.mass_proportional_damping_coefficient", "E-DOMAIN")
    for cname, entry in (p.get("contact") or {}).items():
        _check_contact(plan, comp, path, cname, entry)
    kappa = float(p.get("contact_penalty_factor", DEFAULT_PENALTY_FACTOR))
    if not (math.isfinite(kappa) and kappa > 0):
        _refuse(f"{path}.contact_penalty_factor: must be positive", f"{path}.contact_penalty_factor", "E-DOMAIN")
    for key, value in (viscosity(p) or {}).items():
        if not (math.isfinite(value) and value >= 0):
            _refuse(f"{path}.artificial_viscosity.{key}: finite and at least 0",
                    f"{path}.artificial_viscosity.{key}", "E-DOMAIN")
    safety = float(p.get("safety_factor", DEFAULT_SAFETY_FACTOR))
    if not 0 < safety <= 1:
        _refuse(f"{path}.safety_factor: must lie in (0, 1]", f"{path}.safety_factor", "E-DOMAIN")
    if p.get("time_step") is not None and not (math.isfinite(p["time_step"]) and p["time_step"] > 0):
        _refuse(f"{path}.time_step: a fixed step is positive", f"{path}.time_step", "E-DOMAIN")
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study.type: {PHYSICS} takes {{"type": "transient", "time": {{"unit": "s", "values": [...]}}}}, the '
                "output times", "study.type")
    output_times(doc)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")
    moving = [k for k in ("initial_displacement", "initial_velocity", "traction", "prescribed_displacement",
                          "prescribed_velocity") if p.get(k)]
    if p.get("body_force_density") is not None:
        moving.append("body_force_density")
    if any(e.get("displacement") is not None for e in (p.get("contact") or {}).values()):
        moving.append("contact displacement")
    if not moving:
        _refuse(f"{path}: nothing would move: give an initial velocity or displacement, a load, a prescribed motion "
                "or a moving contact surface", path)
    named = [k for key in ("supports", "prescribed_displacement", "prescribed_velocity", "traction")
             for k in p.get(key) or {}] + [e["boundary"] for e in (p.get("contact") or {}).values()]
    m3.support_notes(doc, plan, comp, list(dict.fromkeys(named)), path)


def _check_contact(plan, comp, path, cname, entry):
    where = f"{path}.contact.{cname}"
    m3._check_name(plan, comp, entry["boundary"], f"{where}.boundary", "A contact")
    shapes = [s for s in ("rigid_plane", "rigid_sphere") if entry.get(s) is not None]
    if not shapes:
        _refuse(f"{where}: give rigid_plane {{point, normal}} or rigid_sphere {{center, radius}}", f"{where}.rigid_plane",
                "E-KEY-MISSING")
    if len(shapes) == 2:
        _refuse(f"{where}: one contact entry is one surface; give rigid_plane or rigid_sphere, not both",
                f"{where}.rigid_sphere")
    if shapes[0] == "rigid_plane":
        plane = entry["rigid_plane"]
        m3._vector3(plane["point"], f"{where}.rigid_plane.point", "position")
        normal = np.array([float(v) for v in plane["normal"]], dtype=float)
        if normal.shape != (3,) or not np.all(np.isfinite(normal)) or not np.linalg.norm(normal) > 0:
            _refuse(f"{where}.rigid_plane.normal: three finite components, not all zero",
                    f"{where}.rigid_plane.normal", "E-DOMAIN")
    else:
        sphere = entry["rigid_sphere"]
        m3._vector3(sphere["center"], f"{where}.rigid_sphere.center", "position")
        if not (math.isfinite(sphere["radius"]) and sphere["radius"] > 0):
            _refuse(f"{where}.rigid_sphere.radius: must be positive", f"{where}.rigid_sphere.radius", "E-DOMAIN")
    mu = float(entry.get("friction_coefficient", 0))
    if not (math.isfinite(mu) and mu >= 0):
        _refuse(f"{where}.friction_coefficient: finite and at least 0", f"{where}.friction_coefficient", "E-DOMAIN")
    if entry.get("displacement") is not None:
        _check_load(entry["displacement"], f"{where}.displacement", "displacement")


# ----------------------------------------------------------------------------- J2 plasticity

def _validate_model(doc, plan, path, model):
    """The keys of the model's type; a hyperelastic model goes on to ``mechanics.hyperelasticity3d``'s checks."""
    where = f"{path}.model"
    kind = model["type"]
    for key in model:
        if key == "type" or key in MODEL_TYPES[kind]:
            continue
        if kind == PLASTIC_MODEL or key in MODEL_TYPES[PLASTIC_MODEL]:
            taken = ", ".join(MODEL_TYPES[kind]) or "no other key"
            _refuse(f"{where}.{key}: the {kind} model does not take {key} (it takes {taken})", f"{where}.{key}",
                    "E-KEY-UNKNOWN")
    if kind != PLASTIC_MODEL:
        nl._validate_model(doc, plan, path, model)


def _unused(doc, where, words):
    from physmat.units import Diagnostic
    if not any(d.code == "I-UNUSED-PROPERTY" and d.path == where for d in doc.diagnostics):
        doc.diagnostics.append(Diagnostic("I-UNUSED-PROPERTY", where, words))


def _table(spec):
    """(equivalent plastic strains, flow stresses in Pa) of a flow_stress_table."""
    return (np.array([float(v) for v in spec["equivalent_plastic_strain"]], dtype=float),
            np.array([float(v) for v in spec["flow_stress"]], dtype=float))


def plastic_values(spec, rule) -> dict:
    """The plasticity values of one material record that the hardening rule reads, in SI: {key: float or arrays};
    an absent hardening modulus is 0 (perfect plasticity)."""
    out = {}
    for key in HARDENING_RULES[rule]:
        if key == "flow_stress_table":
            out[key] = _table(spec[key])
        elif key == "isotropic_hardening_modulus":
            out[key] = float(spec.get(key, 0.0))
        else:
            out[key] = float(spec[key])
    return out


def _same(a, b) -> bool:
    if isinstance(a, tuple):
        return all(x.shape == y.shape and np.array_equal(x, y) for x, y in zip(a, b))
    return a == b


def plastic_materials(doc, plan, p) -> None:
    """The materials of the moving body (the regions the mesh solves, ``plan.regions``) against the J2 plasticity,
    before meshing: each gives the values its hardening rule reads, in the engine's terms, and all of them give the
    same values (the engine takes one law for the body). A region outside the body is not compared. Without
    plasticity, a material's plasticity keys are checked by the reader and not used (``I-UNUSED-PROPERTY``)."""
    materials = doc.si["materials"]
    body = list(dict.fromkeys(plan.regions.values()))
    if not is_plastic(p):
        for mname in body:
            for key in PLASTIC_MATERIAL_KEYS:
                if key in materials[mname]:
                    _unused(doc, f"materials.{mname}.{key}", f"{key} is read with model j2_plasticity only; this "
                            "run is elastic, so it is checked and not used")
        return
    rule = hardening_rule(p)
    if rule not in HARDENING_RULES:
        _refuse(f"physics: model.hardening is one of {', '.join(HARDENING_RULES)}", "physics")
    first = None
    for mname in body:
        spec = materials[mname]
        where = f"materials.{mname}"
        for key in HARDENING_RULES[rule]:
            if key == "isotropic_hardening_modulus":
                continue
            if key not in spec:
                _refuse(f"{where}.{key}: {mname} gives no {key.replace('_', ' ')}; the j2_plasticity model with "
                        f"hardening {rule} needs {key} for every material of the body", f"{where}.{key}",
                        "E-PROPERTY-MISSING")
        for key in PLASTIC_MATERIAL_KEYS:
            if key in spec and key not in HARDENING_RULES[rule]:
                _unused(doc, f"{where}.{key}", f"{key} is not read by hardening {rule}; it is checked and not used")
        y = float(spec["yield_stress"])
        if not (math.isfinite(y) and y > 0):
            _refuse(f"{where}.yield_stress: must be positive", f"{where}.yield_stress", "E-DOMAIN")
        if y > float(spec["youngs_modulus"]):
            _refuse(f"{where}.yield_stress: {y:.6g} Pa is above {mname}'s Young's modulus "
                    f"{float(spec['youngs_modulus']):.6g} Pa (a yield strain above 1); check its unit",
                    f"{where}.yield_stress", "E-DOMAIN")
        for key in ("isotropic_hardening_modulus", "saturation_stress", "saturation_rate"):
            if key in spec and key in HARDENING_RULES[rule] and not (math.isfinite(float(spec[key]))
                                                                      and float(spec[key]) >= 0):
                _refuse(f"{where}.{key}: must not be negative (no softening)", f"{where}.{key}", "E-DOMAIN")
        if rule == "table":
            at = f"{where}.flow_stress_table"
            e, sf = _table(spec["flow_stress_table"])
            if e.size < 2 or sf.size != e.size:
                _refuse(f"{at}: equivalent_plastic_strain and flow_stress give the same number of points, at least "
                        f"two (here {e.size} and {sf.size})", f"{at}.flow_stress", "E-DOMAIN")
            if not (np.all(np.isfinite(e)) and e[0] == 0 and np.all(np.diff(e) > 0)):
                _refuse(f"{at}.equivalent_plastic_strain: starts at 0 and increases strictly",
                        f"{at}.equivalent_plastic_strain", "E-DOMAIN")
            if not (np.all(np.isfinite(sf)) and np.all(np.diff(sf) >= 0)):
                _refuse(f"{at}.flow_stress: must not decrease (no softening)", f"{at}.flow_stress", "E-DOMAIN")
            if sf[0] != y:
                _refuse(f"{at}.flow_stress: its first value {sf[0]:.9g} Pa is the yield stress, and {mname}'s "
                        f"yield_stress is {y:.9g} Pa", f"{at}.flow_stress", "E-DOMAIN")
        values = plastic_values(spec, rule)
        if first is None:
            first = (mname, values)
            continue
        for key in HARDENING_RULES[rule]:
            if not _same(values[key], first[1][key]):
                r1 = next(r for r, m in plan.regions.items() if m == first[0])
                r2 = next(r for r, m in plan.regions.items() if m == mname)
                _refuse(f"{where}.{key}: regions {r1!r} (material {first[0]!r}) and {r2!r} (material {mname!r}) "
                        f"give different {key}; the explicit engine takes one plasticity law for the whole body, so "
                        "every material of the body gives the same plasticity values", f"{where}.{key}")


def plasticity_model(doc, mesh):
    """galerkin's ``J2Plasticity`` of the document: the values of the body's materials (one law; checked equal)."""
    from galerkin.explicit_dynamics3d import J2Plasticity, LinearHardening, TabularHardening, VoceHardening
    name, p, path = _entry(doc)
    rule = hardening_rule(p)
    table = t3._region_materials(doc, mesh)
    values = plastic_values(doc.si["materials"][table[mesh.region_names[0]]], rule)
    if rule == "linear":
        hardening = LinearHardening(isotropic_hardening_modulus=values["isotropic_hardening_modulus"])
    elif rule == "voce":
        hardening = VoceHardening(saturation_stress=values["saturation_stress"],
                                  saturation_rate=values["saturation_rate"],
                                  isotropic_hardening_modulus=values["isotropic_hardening_modulus"])
    else:
        e, sf = values["flow_stress_table"]
        hardening = TabularHardening(equivalent_plastic_strain=e, flow_stress=sf)
    return J2Plasticity(yield_stress=values["yield_stress"], hardening=hardening,
                        nodal_volume=bool(p["model"].get("nodal_volume", True)))


def _gradients(nodes, tets):
    """(T, 4, 3): the gradients of the four shape functions of each linear tetrahedron."""
    x = nodes[tets]
    jac = np.transpose(x[:, 1:] - x[:, :1], (0, 2, 1))
    inv = np.linalg.inv(jac)
    return np.concatenate([-inv.sum(axis=1, keepdims=True), inv], axis=1)


def start_equivalent_stress(mesh, u0, shear):
    """(T,): the von Mises equivalent of the Hencky trial stress of F = I + grad u0 per tetrahedron, with the shear
    modulus per tetrahedron and no plastic strain yet: sqrt(3/2) |2 mu dev(1/2 ln b)|, b = F F^T (the engine's
    trial state at the start)."""
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    out = np.empty(len(tets))
    for start in range(0, len(tets), _ELEMENT_CHUNK):
        part = slice(start, start + _ELEMENT_CHUNK)
        grads = _gradients(nodes, tets[part])
        h = np.einsum("tai,taj->tij", u0[tets[part]], grads)          # du_i / dX_j
        excess = h + np.swapaxes(h, 1, 2) + h @ np.swapaxes(h, 1, 2)   # b - I
        e = 0.5 * np.log1p(np.linalg.eigvalsh(0.5 * (excess + np.swapaxes(excess, 1, 2))))
        dev = e - e.mean(axis=1, keepdims=True)
        out[part] = math.sqrt(1.5) * 2.0 * shear[part] * np.sqrt(np.einsum("ta,ta->t", dev, dev))
    return out


def check_yielding_start(doc, mesh, kwargs, law, by_key):
    """Refuse a start beyond yield before the solve (``E-DOMAIN``): the engine would return it at time[0], and the
    plastic work of that return is not booked. The start is the engine's: the initial displacement with each
    prescribed component at its value at time[0]."""
    name, p, path = _entry(doc)
    u0 = np.zeros((mesh.num_nodes, 3)) if kwargs["initial_displacement"] is None \
        else np.array(kwargs["initial_displacement"], dtype=float)
    t0 = float(kwargs["time"][0])
    for (node, comp), value in (kwargs["prescribed_displacement"] or {}).items():
        u0[node, comp] = float(value(t0)) if callable(value) else float(value)
    if not np.any(u0):
        return
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    e = np.array([float(materials[table[r]]["youngs_modulus"]) for r in mesh.region_names])[regions]
    nu = np.array([float(materials[table[r]]["poisson_ratio"]) for r in mesh.region_names])[regions]
    stress = start_equivalent_stress(mesh, u0, e / (2 * (1 + nu)))
    k = int(np.argmax(stress))
    if not stress[k] > law.yield_stress:
        return
    region = mesh.region_names[regions[k]]
    given = p.get("initial_displacement") or {}
    held = set(np.asarray(mesh.tets)[k].tolist())
    moved = [b for b in (p.get("prescribed_displacement") or {})
             if held & {node for node, _c in by_key.get(b, ())}]
    if region in given or not moved:
        where = f"{path}.initial_displacement.{region if region in given else next(iter(given))}"
    else:
        where = f"{path}.prescribed_displacement.{moved[0]}"
    _refuse(f"{where}: the start is beyond yield: tetrahedron {k} (region {region!r}) has an equivalent stress of "
            f"{stress[k]:.6g} Pa at time[0], above the yield stress {law.yield_stress:.6g} Pa. The engine would "
            "return it plastically before time[0], and the work of that return is not booked, so the energy balance "
            "would not hold. Start within yield, or reach the displacement by a prescribed motion in time",
            where, "E-DOMAIN")


def hugoniot_limit(yield_stress, youngs_modulus, poisson_ratio, mass_density) -> dict:
    """The Hugoniot elastic limit of a uniaxial-strain step, exact for linear elasticity up to yield:
    sigma_HEL = sigma_y (1 - nu) / (1 - 2 nu), c_L = sqrt(E (1 - nu) / ((1 + nu)(1 - 2 nu) rho)) and its particle
    velocity v_HEL = sigma_HEL / (rho c_L)."""
    y, e, nu, rho = float(yield_stress), float(youngs_modulus), float(poisson_ratio), float(mass_density)
    stress = y * (1 - nu) / (1 - 2 * nu)
    speed = math.sqrt(e * (1 - nu) / ((1 + nu) * (1 - 2 * nu) * rho))
    return {"stress": stress, "speed": speed, "velocity": stress / (rho * speed)}


def smallest_edge(mesh) -> float:
    """The smallest edge of the mesh's tetrahedra (m)."""
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    return float(min(np.linalg.norm(x[:, a] - x[:, b], axis=1).min() for a, b in pairs))


def _drive_points(spec, t0, t1):
    """(times, values) of a drive on [t0, t1], exact between the points (linear), with the sine's extrema as points;
    None for a sine with more than _SINE_EXTREMA extrema in the run."""
    if not isinstance(spec, dict):
        return np.array([t0, t1]), np.array([float(spec)] * 2)
    f = waveform(spec)
    if spec["waveform"] == "table":
        times = np.asarray(spec["time"], dtype=float)
        inside = times[(times > t0) & (times < t1)]
        t = np.concatenate([[t0], inside, [t1]])
    else:
        freq, phase = float(spec["frequency"]), float(spec.get("phase", 0.0))
        first = math.ceil((2 * math.pi * freq * t0 + phase - math.pi / 2) / math.pi)
        last = math.floor((2 * math.pi * freq * t1 + phase - math.pi / 2) / math.pi)
        if last - first > _SINE_EXTREMA:
            return None
        k = np.arange(first, last + 1)
        extrema = (math.pi / 2 + k * math.pi - phase) / (2 * math.pi * freq)
        t = np.concatenate([[t0], extrema[(extrema > t0) & (extrema < t1)], [t1]])
    return t, np.array([f(x) for x in t])


def fastest_change(times, values, window):
    """The largest change of a piecewise linear history over a time shorter than ``window``, within one monotone run
    of it (flat parts do not end a run), between its points: (change, time) or (0, None). A change that takes
    ``window`` or longer is a ramp."""
    best, at = 0.0, None
    n = len(times)
    start = 0
    while start < n - 1:
        end = start + 1
        direction = np.sign(values[end] - values[start])
        while end + 1 < n:
            step = np.sign(values[end + 1] - values[end])
            if direction == 0:
                direction = step
            elif step not in (0, direction):
                break
            end += 1
        for i in range(start, end):
            for j in range(i + 1, end + 1):
                if times[j] - times[i] >= window:
                    break
                change = abs(values[j] - values[i])
                if change > best:
                    best, at = change, float(times[i])
        start = end
    return best, at


def plastic_shock(doc, mesh, built, law):
    """W-EXPLICIT-PLASTIC-SHOCK, before the solve: a velocity step above v_HEL (``hugoniot_limit``) of a region
    the body's J2 plasticity runs in. A step is a velocity change faster than SHOCK_TRANSIT_TIMES h_min / c_L.
    Checked: an initial velocity's component toward a rigid contact surface of its region; each component of a
    prescribed velocity (its drive), of a prescribed displacement (the slopes of its drive) and of a support (held at
    0), with its jump at time[0] from the initial velocity of the regions it touches; and a traction's magnitude
    (its factor) against sigma_HEL, applied at time[0] from no load. Not seen: a rigid surface that moves onto a
    body, a body force, and the shock a contact with a moving surface drives."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, p, path = _entry(doc)
    accepted = ((doc.data.get("physics") or {}).get(name, {}).get("accept")) or {}
    ringing = SHOCK_WORDS[any((viscosity(p) or {}).values())]
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    tets = np.asarray(mesh.tets)
    limit = {r: hugoniot_limit(law.yield_stress, *(materials[table[r]][k] for k in MATERIAL_KEYS)) for r in names}
    h_min = smallest_edge(mesh)
    region_nodes = {r: set(np.unique(tets[regions == i]).tolist()) for i, r in enumerate(names)}
    x = np.asarray(mesh.nodes, dtype=float)
    times = output_times(doc)
    found = []

    def words(v, lim, what, advice):
        return (f"{what} {v:.6g} m/s, above the Hugoniot elastic limit's particle velocity v_HEL = "
                f"{lim['velocity']:.6g} m/s (sigma_HEL = sigma_y (1 - nu)/(1 - 2 nu) = {lim['stress']:.6g} Pa, "
                f"c_L = {lim['speed']:.6g} m/s). {ringing} {advice}")

    for region, vector in (p.get("initial_velocity") or {}).items():
        v = np.array([float(c) for c in vector], dtype=float)
        lim = limit[region]
        worst = 0.0
        for entry in (p.get("contact") or {}).values():
            nodes = sorted(set(np.unique(thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"]))
                               .tolist()) & region_nodes[region])
            if not nodes:
                continue
            if entry.get("rigid_plane") is not None:
                n = np.array([float(c) for c in entry["rigid_plane"]["normal"]], dtype=float)
                worst = max(worst, float(-v @ (n / np.linalg.norm(n))))
            else:
                d = x[nodes] - np.array([float(c) for c in entry["rigid_sphere"]["center"]], dtype=float)
                d /= np.linalg.norm(d, axis=1, keepdims=True)
                worst = max(worst, float(np.max(-d @ v)))
        if worst > SHOCK_FRACTION * lim["velocity"]:
            found.append((f"{path}.initial_velocity.{region}",
                          words(worst, lim, f"region {region!r} meets a rigid contact surface at a normal velocity of",
                                "Ramp the impact (give the motion as a prescribed "
                                "velocity ramped over at least "
                                f"{SHOCK_TRANSIT_TIMES * h_min / lim['speed']:.3g} s = {SHOCK_TRANSIT_TIMES:g} h_min "
                                "/ c_L), or read the plastic strain behind the shock as an upper bound")))
    initial = p.get("initial_velocity") or {}
    t0, t1 = times[0], times[-1]
    axes = motion_inputs(doc, mesh, built)[3]

    def touching(boundary):
        """The regions a boundary's nodes belong to, their lowest limit and the window of the lowest c_L."""
        nodes = set(np.unique(thermal3d_natural.selection_faces(doc, mesh, built, boundary)).tolist())
        touched = [r for r in names if region_nodes[r] & nodes]
        lim = min((limit[r] for r in touched), key=lambda q: q["velocity"])
        return touched, lim, SHOCK_TRANSIT_TIMES * h_min / min(limit[r]["speed"] for r in touched)

    def fastest(points, sine, window, start, before):
        """(change, time) of a history: its fastest change (``fastest_change``; a sine with too many extrema to
        walk is a step of 2 x amplitude when its half period is under the window) and its jump at time[0] from each
        value in ``before``."""
        if points is None:
            change = 2 * abs(float(sine["amplitude"])) if 0.5 / float(sine["frequency"]) < window else 0.0
            at = t0
        else:
            change, at = fastest_change(*points, window)
        for value in before:
            if abs(start - value) > change:
                change, at = abs(start - value), t0
        return change, at

    def velocity_history(key, spec):
        """(points, sine spec or None, value at time[0]) of a component's velocity: a prescribed velocity's drive, or
        the slope of a prescribed displacement's (a support holds 0)."""
        if key == "prescribed_velocity":
            drive = waveform(spec)
            return _drive_points(spec, t0, t1), spec, drive(t0) if callable(drive) else float(drive)
        if key == "supports" or not isinstance(spec, dict):
            return (np.array([t0, t1]), np.zeros(2)), None, 0.0
        if spec["waveform"] == "sine":
            amplitude, f = float(spec["amplitude"]), float(spec["frequency"])
            phase = float(spec.get("phase", 0.0))
            sine = {"waveform": "sine", "amplitude": amplitude * 2 * math.pi * f, "frequency": f,
                    "phase": phase + math.pi / 2}
            return _drive_points(sine, t0, t1), sine, amplitude * 2 * math.pi * f * math.cos(2 * math.pi * f * t0 + phase)
        drive = waveform(spec)
        inner = np.asarray(spec["time"], dtype=float)
        cuts = np.unique(np.concatenate([[t0, t1], inner[(inner > t0) & (inner < t1)]]))
        slopes = [(drive(b) - drive(a)) / (b - a) for a, b in zip(cuts[:-1], cuts[1:])]
        t = np.repeat(cuts, 2)[1:-1]
        return (t, np.repeat(slopes, 2)), None, slopes[0]

    motions = [("prescribed_velocity", b, c, spec) for b, comps in (p.get("prescribed_velocity") or {}).items()
               for c, spec in comps.items()]
    motions += [("prescribed_displacement", b, c, spec) for b, comps in (p.get("prescribed_displacement") or {}).items()
                for c, spec in comps.items()]
    motions += [("supports", b, COMPONENTS[k], None) for b in (p.get("supports") or {}) for k in axes.get(b, ())]
    worst = {}
    for key, boundary, c, spec in motions:
        touched, lim, window = touching(boundary)
        k = COMPONENTS.index(c)
        points, sine, start = velocity_history(key, spec)
        change, at = fastest(points, sine, window, start, [float(initial.get(r, (0.0, 0.0, 0.0))[k]) for r in touched])
        if change > SHOCK_FRACTION * lim["velocity"] and change > worst.get((key, boundary), (0.0,))[0]:
            worst[(key, boundary)] = (change, c, at, lim, window)
    what = {"prescribed_velocity": "velocity", "prescribed_displacement": "velocity (the slope of its displacement)",
            "supports": "held velocity, against the initial velocity of the body,"}
    for (key, boundary), (change, c, at, lim, window) in worst.items():
        found.append((f"{path}.{key}.{boundary}",
                      words(change, lim, f"the {c} {what[key]} of {boundary!r} changes at t = {at:.6g} s within less "
                            f"than {window:.3g} s ({SHOCK_TRANSIT_TIMES:g} h_min / c_L, h_min {h_min:.3g} m) by",
                            f"Ramp the motion over at least {window:.3g} s" if key != "supports" else
                            "Start the body at rest and bring it to its speed by a prescribed velocity ramped over at "
                            f"least {window:.3g} s")))
    for boundary, value in (p.get("traction") or {}).items():
        touched, lim, window = touching(boundary)
        load = value["value"] if _is_load(value) else value
        magnitude = float(np.linalg.norm([float(v) for v in load]))
        factor = value["factor"] if _is_load(value) else 1.0
        drive = waveform(factor)
        points = _drive_points(factor, t0, t1)
        scaled = None if points is None else (points[0], magnitude * points[1])
        sine = None if not isinstance(factor, dict) or factor["waveform"] != "sine" else \
            {"amplitude": magnitude * float(factor["amplitude"]), "frequency": factor["frequency"]}
        start = magnitude * (drive(t0) if callable(drive) else float(drive))
        change, at = fastest(scaled, sine, window, start, [0.0])
        if change > SHOCK_FRACTION * lim["stress"]:
            found.append((f"{path}.traction.{boundary}",
                          f"the traction of {boundary!r} changes at t = {at:.6g} s within less than {window:.3g} s "
                          f"({SHOCK_TRANSIT_TIMES:g} h_min / c_L) by {change:.6g} Pa, above the Hugoniot elastic "
                          f"limit sigma_HEL = sigma_y (1 - nu)/(1 - 2 nu) = {lim['stress']:.6g} Pa (c_L = "
                          f"{lim['speed']:.6g} m/s): it drives a plastic shock. {ringing} Ramp "
                          f"the traction's factor over at least {window:.3g} s"))
    for where, message in found:
        diagnostic = Diagnostic("W-EXPLICIT-PLASTIC-SHOCK", where, message)
        reason = accepted.get("W-EXPLICIT-PLASTIC-SHOCK")
        doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))
    return found


# ----------------------------------------------------------------------------- the engine's inputs

def _history(spec):
    """A drive as a number or a callable t -> value."""
    return waveform(spec)


def _load_components(value):
    """The vector of a load, without its history."""
    return [float(v) for v in (value["value"] if _is_load(value) else value)]


def _vector_load(value):
    """A load as the engine takes it: a list of three floats, or callable(points, t) -> (3,)."""
    if not _is_load(value):
        return [float(v) for v in value]
    vector = np.array([float(v) for v in value["value"]], dtype=float)
    factor = waveform(value["factor"])
    if not callable(factor):
        return [float(v) for v in vector * float(factor)]

    def field(points, t, vector=vector, factor=factor):
        return vector * factor(t)
    return field


def _surface_displacement(value):
    """A rigid surface's translation: None, a list of three floats or callable(t) -> (3,)."""
    if value is None:
        return None
    if not _is_load(value):
        return [float(v) for v in value]
    vector = np.array([float(v) for v in value["value"]], dtype=float)
    factor = waveform(value["factor"])
    if not callable(factor):
        return [float(v) for v in vector * float(factor)]

    def history(t, vector=vector, factor=factor):
        return vector * factor(t)
    return history


def motion_inputs(doc, mesh, built):
    """``(prescribed_displacement, prescribed_velocity, by_key, axes)``: the engine's {(node, component): value or
    callable} maps over ``supports`` (0), ``prescribed_displacement`` and ``prescribed_velocity``, in document order.
    A (node, component) two names hold is taken once when their specs agree and refused (``E-CONTRACT`` at the later
    name) when they differ; one that a displacement and a velocity both hold is refused."""
    name, p, path = _entry(doc)
    if p.get("supports"):
        fixed, by_key, axes = m3.support_inputs(doc, mesh, built)
    else:
        fixed, by_key, axes = {}, {}, {}
    specs = {pair: 0.0 for pair in fixed}
    owner = {pair: key for key, pairs in by_key.items() for pair in pairs}
    maps = {"prescribed_displacement": dict(fixed), "prescribed_velocity": {}}
    kind_of = {pair: "prescribed_displacement" for pair in fixed}
    for key in ("prescribed_displacement", "prescribed_velocity"):
        for boundary, comps in (p.get(key) or {}).items():
            where = f"{path}.{key}.{boundary}"
            faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
            if not len(faces):
                _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
            nodes = np.unique(faces).tolist()
            held = tuple(sorted(COMPONENTS.index(c) for c in comps))
            axes[boundary] = held
            mine = []
            for c in held:
                spec = comps[COMPONENTS[c]]
                value = _history(spec)
                for node in nodes:
                    pair = (node, c)
                    if pair in owner:
                        if kind_of[pair] != key:
                            _refuse(f"{where}: holds the {COMPONENTS[c]} {key.split('_')[1]} of a node whose "
                                    f"{kind_of[pair].split('_')[1]} {owner[pair]!r} holds; a component takes a "
                                    "prescribed displacement or a prescribed velocity, not both", where)
                        if specs[pair] != spec:
                            _refuse(f"{where}: sets the {COMPONENTS[c]} {key.split('_')[1]} of a node that "
                                    f"{owner[pair]!r} also holds, to a different value or history; the two names "
                                    "must agree where they meet", where)
                        continue
                    specs[pair], owner[pair], kind_of[pair] = copy.deepcopy(spec), boundary, key
                    maps[key][pair] = value
                    mine.append(pair)
            by_key[boundary] = mine
    pd = dict(sorted(maps["prescribed_displacement"].items()))
    pv = dict(sorted(maps["prescribed_velocity"].items()))
    return pd, pv, by_key, axes


def initial_state(doc, mesh, key):
    """The (N, 3) initial array of ``key`` by region, or None when the document gives none. A node of two regions
    with different values is refused; a region the document does not name starts at 0."""
    name, p, path = _entry(doc)
    given = p.get(key) or {}
    if not given:
        return None
    out = np.zeros((mesh.num_nodes, 3))
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    tets = np.asarray(mesh.tets)
    owner = np.full(mesh.num_nodes, -1)
    for r, rname in enumerate(names):
        nodes = np.unique(tets[regions == r])
        value = np.array([float(v) for v in given.get(rname, (0.0, 0.0, 0.0))], dtype=float)
        seen = nodes[owner[nodes] >= 0]
        clash = seen[np.any(out[seen] != value, axis=1)]
        if clash.size:
            other = names[int(owner[clash[0]])]
            at = f"{path}.{key}.{rname if rname in given else other}"
            _refuse(f"{at}: regions {other!r} and {rname!r} share {clash.size} node(s) but start with different "
                    f"{key.replace('_', ' ')}s (a region not named starts at 0); a shared node has one value", at)
        out[nodes] = value
        owner[nodes[owner[nodes] < 0]] = r
    return out


def _with_face_tags(doc, mesh, built, keys):
    """``(mesh with every key a face tag, {key: tag})``: a key that is not a face tag of the mesh is added as a tag of
    a shallow copy (the nodes and tetrahedra are shared), as the static kinds add their load tags."""
    extra, tags = {}, {}
    faces = {key: thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, key)) for key in dict.fromkeys(keys)}
    names, path = list(faces), _entry(doc)[2]
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if faces[a] & faces[b]:
                _refuse(f"{path}: {a!r} and {b!r} share {len(faces[a] & faces[b])} mesh faces and both carry a traction or a contact; the later one "
                        "would take the faces from the first. Give those faces one name", path)
    for key in keys:
        if key not in tags:
            tags[key] = m3._tag(doc, mesh, built, key, extra)
    if not extra:
        return mesh, tags
    out = copy.copy(mesh)
    out.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
    out.boundary = {tag: np.unique(faces) for tag, faces in out.tagged_faces.items()}
    return out, tags


def explicit_inputs(doc, mesh, built):
    """``(the mesh the engine runs on, its keyword arguments, {contact name: tag}, by_key, axes)``."""
    from galerkin.explicit_dynamics3d import RigidPlane3D, RigidSphere3D
    name, p, path = _entry(doc)
    pd, pv, by_key, axes = motion_inputs(doc, mesh, built)
    contact = p.get("contact") or {}
    traction = p.get("traction") or {}
    for key, entry in [(k, None) for k in traction] + [(e["boundary"], e) for e in contact.values()]:
        where = (f"{path}.contact" if entry is not None else f"{path}.traction.{key}")
        if not len(thermal3d_natural.selection_faces(doc, mesh, built, key)):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
    m3.refuse_held_loads(path, {("traction", k): thermal3d_natural.selection_faces(doc, mesh, built, k) for k in traction},
                         {("traction", k): _load_components(v) for k, v in traction.items()}, axes,
                         {k: thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, k)) for k in axes})
    run_mesh, tags = _with_face_tags(doc, mesh, built, list(traction) + [e["boundary"] for e in contact.values()])
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    kwargs = {key: {r: float(materials[m][key]) for r, m in table.items()} for key in MATERIAL_KEYS}
    kwargs["time"] = np.array(output_times(doc), dtype=float)
    kwargs["model"] = plasticity_model(doc, mesh) if is_plastic(p) else nl.hyperelastic_model(p)
    kwargs["prescribed_displacement"] = pd or None
    kwargs["prescribed_velocity"] = pv or None
    kwargs["initial_displacement"] = initial_state(doc, mesh, "initial_displacement")
    kwargs["initial_velocity"] = initial_state(doc, mesh, "initial_velocity")
    kwargs["body_force_density"] = (None if p.get("body_force_density") is None
                                    else _vector_load(p["body_force_density"]))
    kwargs["traction"] = {tags[k]: _vector_load(v) for k, v in traction.items()} or None
    kwargs["mass_proportional_damping_coefficient"] = p.get("mass_proportional_damping_coefficient")
    kwargs["time_step"] = None if p.get("time_step") is None else float(p["time_step"])
    kwargs["safety_factor"] = float(p.get("safety_factor", DEFAULT_SAFETY_FACTOR))
    surfaces, contact_tags = {}, {}
    for cname, entry in contact.items():
        tag = tags[entry["boundary"]]
        contact_tags[cname] = tag
        mu = float(entry.get("friction_coefficient", 0))
        moved = _surface_displacement(entry.get("displacement"))
        if entry.get("rigid_plane") is not None:
            plane = entry["rigid_plane"]
            surface = RigidPlane3D([float(v) for v in plane["point"]], [float(v) for v in plane["normal"]],
                                   displacement=moved, friction_coefficient=mu)
        else:
            sphere = entry["rigid_sphere"]
            surface = RigidSphere3D([float(v) for v in sphere["center"]], radius=float(sphere["radius"]),
                                    displacement=moved, friction_coefficient=mu)
        surfaces.setdefault(tag, []).append(surface)
    kwargs["contact"] = ({tag: (s[0] if len(s) == 1 else s) for tag, s in surfaces.items()} or None)
    kwargs["contact_penalty_factor"] = float(p.get("contact_penalty_factor", DEFAULT_PENALTY_FACTOR))
    beta = contact_step_limit(p)
    kwargs["contact_step_limit"] = None if beta is None else float(beta)
    visc = viscosity(p)
    if visc is not None:
        from galerkin.explicit_dynamics3d import ArtificialViscosity
        kwargs["artificial_viscosity"] = ArtificialViscosity(**visc)
    return run_mesh, kwargs, contact_tags, by_key, axes


# ----------------------------------------------------------------------------- the cost estimate

def element_bounds(nodes, tets, mu, lam, rho):
    """omega_e^2 of every tetrahedron at F = I: (4 / rho_e) lambda_max((I x G^1/2) A (I x G^1/2)), the engine page's
    element bound, with the isotropic tangent A of mu and lambda per element; a batched symmetric 9 x 9 eigenvalue."""
    out = np.empty(len(tets))
    eye = np.eye(3)
    for start in range(0, len(tets), _ELEMENT_CHUNK):
        part = slice(start, start + _ELEMENT_CHUNK)
        x = nodes[tets[part]]
        jac = np.transpose(x[:, 1:] - x[:, :1], (0, 2, 1))           # columns: the edges from node 0
        inv = np.linalg.inv(jac)                                       # rows: the gradients of N1, N2, N3
        grads = np.concatenate([-inv.sum(axis=1, keepdims=True), inv], axis=1)
        g = np.einsum("tai,taj->tij", grads, grads)
        w, v = np.linalg.eigh(g)
        b = np.einsum("tij,tj,tkj->tik", v, np.sqrt(np.clip(w, 0.0, None)), v)    # G^1/2
        m, l = mu[part][:, None, None, None, None], lam[part][:, None, None, None, None]
        # rows (i, M), columns (k, N): mu d_ik G_MN + mu B_Mk B_Ni + lambda B_Mi B_Nk, B = G^1/2 at F = I
        a = (m * np.einsum("ik,tMN->tiMkN", eye, g) + m * np.einsum("tMk,tNi->tiMkN", b, b)
             + l * np.einsum("tMi,tNk->tiMkN", b, b)).reshape(-1, 9, 9)
        top = np.linalg.eigvalsh(0.5 * (a + np.transpose(a, (0, 2, 1))))[:, -1]
        out[part] = 4.0 * top / rho[part]
    return out


def estimate(doc, mesh, built, kwargs=None):
    """The kind's cost estimate of a run on ``mesh`` (a dict): dt_est, the step dt_p, the predicted steps, the
    element-steps, the stored output values and the estimated seconds."""
    name, p, path = _entry(doc)
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    props = {key: np.array([float(materials[table[r]][key]) for r in mesh.region_names])[regions]
             for key in MATERIAL_KEYS}
    e, nu, rho = props["youngs_modulus"], props["poisson_ratio"], props["mass_density"]
    mu, lam = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
    bound = float(element_bounds(np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets), mu, lam, rho).max())
    kappa = float(p.get("contact_penalty_factor", DEFAULT_PENALTY_FACTOR))
    count = np.zeros(mesh.num_nodes, dtype=np.int64)
    for entry in (p.get("contact") or {}).values():
        faces = thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"])
        count[np.unique(faces)] += 1
    pairs = int(count.max(initial=0))
    # the engine cuts its element bound by the viscosity's factor, and its penalty springs follow that cut bound
    factor = viscous_step_factor(p)
    spring = bound / factor ** 2
    dt_est = 2.0 / math.sqrt(bound + kappa * spring * pairs) * factor
    from galerkin.explicit_dynamics3d import contact_step_cap
    beta = contact_step_limit(p)
    omega_c, cap = contact_step_cap(spring, pairs, contact_penalty_factor=kappa,
                                    contact_step_limit=None if beta is None else float(beta))
    times = np.array(output_times(doc), dtype=float)
    gaps = np.diff(times)
    if p.get("time_step") is not None:
        dt_p, automatic = float(p["time_step"]), False
    else:
        limit = min(float(p.get("safety_factor", DEFAULT_SAFETY_FACTOR)) * dt_est, cap)
        median = float(np.median(gaps))
        dt_p, automatic = median / math.ceil(median / limit), True
    ratio = gaps / dt_p
    whole = np.abs(ratio - np.round(ratio)) <= 1e-9 * np.maximum(1.0, ratio)
    steps = int(np.sum(np.where(whole, np.round(ratio), np.ceil(ratio))))
    work = steps * int(mesh.num_tets)
    return {"stable_time_step": dt_est, "time_step": dt_p, "automatic": automatic, "steps": steps,
            "contact_step_cap": cap, "contact_step_limit": None if beta is None else float(beta),
            "contact_omega": omega_c, "viscous": viscosity(p) is not None,
            "viscous_step_ratio": dt_est / (2.0 / math.sqrt(bound + kappa * bound * pairs)),
            "contact_step_limited": bool(automatic and cap < float(p.get("safety_factor", DEFAULT_SAFETY_FACTOR)) * dt_est),
            "element_steps": work, "tetrahedra": int(mesh.num_tets), "pairs_per_node": pairs,
            "output_values": len(times) * int(mesh.num_nodes) * 12, "outputs": len(times), "nodes": int(mesh.num_nodes), "seconds": work * SECONDS_PER_ELEMENT_STEP,
            "span": float(times[-1] - times[0]),
            "reference_state": initial_state(doc, mesh, "initial_displacement") is not None}


def _cost_words(cost, model):
    minutes = cost["seconds"] / 60
    shown = f"{minutes:.3g} min" if minutes < 120 else f"{minutes / 60:.3g} h"
    words = (f"stable step {cost['stable_time_step']:.6g} s, step {cost['time_step']:.6g} s "
             f"({'automatic' if cost['automatic'] else 'fixed'}"
             f"{', set by the contact step cap omega_c dt <= ' + format(cost['contact_step_limit'], 'g') if cost.get('contact_step_limited') else ''}"
             f"), about {cost['steps']:,} steps on "
             f"{cost['tetrahedra']:,} tetrahedra = {cost['element_steps']:,} element-steps; roughly {shown} at "
             f"{SECONDS_PER_ELEMENT_STEP:g} s per element-step (one thread, Neo-Hookean, the engine page's machine; "
             "scale by your own rate)")
    if model is not None and model.get("type") == PLASTIC_MODEL:
        words += ("; J2 plasticity takes longer per step, and the engine's later estimates (the elastic tangent at "
                  "the deformed plastic state) can lower the step")
    elif model is not None:
        words += "; Mooney-Rivlin and Ogden take longer per step"
    if cost["viscous"]:
        words += (f"; artificial_viscosity makes the stable step {cost['viscous_step_ratio']:.3g} times what it is "
                  "without it at rest, less in compression, and a step up to 1.25 times as long to compute")
    if cost["reference_state"]:
        words += "; the step is estimated at the reference state, not the given initial displacement"
    return words


def check_cost(doc, cost):
    """The cost diagnostics and refusals, before the solve."""
    from physmat.units import Diagnostic
    name, p, path = _entry(doc)
    words = _cost_words(cost, p.get("model"))
    doc.diagnostics.append(Diagnostic("I-EXPLICIT-COST", "study.time", words))
    if p.get("time_step") is not None and float(p["time_step"]) > cost["stable_time_step"]:
        told = told_apart(float(p['time_step']), cost['stable_time_step'])
        _refuse(f"{path}.time_step: {told[0]} s is above the stable-step estimate "
                f"{told[1]} s; the central difference would grow without bound. Give a smaller "
                "step, or leave time_step out for the automatic one", f"{path}.time_step", "E-DOMAIN")
    if p.get("time_step") is not None and float(p["time_step"]) > cost["contact_step_cap"]:
        told = told_apart(float(p['time_step']), cost['contact_step_cap'])
        _refuse(f"{path}.time_step: {told[0]} s is above the contact step cap "
                f"{told[1]} s (contact_step_limit {cost['contact_step_limit']:g} over omega_c "
                f"{cost['contact_omega']:.6g} 1/s); a one-sided penalty spring gains energy each time it opens or "
                "closes, more steeply at a larger omega_c dt. Give a smaller step, leave time_step out, or set "
                f"{path}.contact_step_limit", f"{path}.time_step", "E-DOMAIN")
    limit = int(p.get("maximum_element_steps", DEFAULT_MAXIMUM_ELEMENT_STEPS))
    if cost["element_steps"] > limit:
        _refuse(f"study.time: the run would take {cost['element_steps']:,} element-steps ({cost['steps']:,} steps on "
                f"{cost['tetrahedra']:,} tetrahedra), above maximum_element_steps = {limit:,}; {words}. Shorten the "
                "run (the last output time) or coarsen mesh.element_size, or set "
                f"physics.{name}.maximum_element_steps to at least {cost['element_steps']:,} to run it",
                "study.time", "E-EXPLICIT-COST")
    if cost["element_steps"] > WARN_ELEMENT_STEPS:
        doc.diagnostics.append(Diagnostic("W-EXPLICIT-COST", "study.time", f"a long explicit run: {words}"))
    if cost["output_values"] > MAXIMUM_OUTPUT_VALUES:
        _refuse(f"study.time: {cost['outputs']:,} outputs × {cost['nodes']:,} nodes × 12 = {cost['output_values']:,} "
                f"stored values, above {MAXIMUM_OUTPUT_VALUES:,}; give fewer output times or a larger "
                "mesh.element_size", "study.time", "E-MESH-COUNT")


def _initial_contact(doc, mesh, built, kwargs):
    """Refuse a contact boundary that starts inside its surface or whose every node is held in all three
    components, before the solve."""
    name, p, path = _entry(doc)
    held = {}
    for node, comp in list(kwargs["prescribed_displacement"] or {}) + list(kwargs["prescribed_velocity"] or {}):
        held[node] = held.get(node, 0) + 1
    u0 = kwargs["initial_displacement"]
    for cname, entry in (p.get("contact") or {}).items():
        where = f"{path}.contact.{cname}"
        nodes = np.unique(thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"]))
        full = [int(n) for n in nodes if held.get(int(n)) == 3]
        if full:
            _refuse(f"{where}: {len(full)} node(s) of {entry['boundary']!r} have all three displacement components "
                    "prescribed and cannot respond to contact; give the contact a boundary that can move", where)
        x = np.asarray(mesh.nodes, dtype=float)[nodes] + (0.0 if u0 is None else u0[nodes])
        moved = _surface_displacement(entry.get("displacement"))
        t0 = float(output_times(doc)[0])
        d = np.zeros(3) if moved is None else np.asarray(moved(t0) if callable(moved) else moved, dtype=float)
        if entry.get("rigid_plane") is not None:
            plane = entry["rigid_plane"]
            n = np.array([float(v) for v in plane["normal"]])
            n /= np.linalg.norm(n)
            gap = (x - np.array([float(v) for v in plane["point"]]) - d) @ n
        else:
            sphere = entry["rigid_sphere"]
            gap = np.linalg.norm(x - np.array([float(v) for v in sphere["center"]]) - d, axis=1) - float(sphere["radius"])
        inside = gap < 0
        if inside.any():
            _refuse(f"{where}: {int(inside.sum())} node(s) of {entry['boundary']!r} start inside the surface (the "
                    f"deepest by {float(-gap.min()):.6g} m); start every contact node on or outside it", where)


def _surface_gap(entry, x, d):
    """The gap (..., ) of points x (..., 3) to a contact entry's rigid surface translated by d (3,) or (..., 3), and the
    unit direction (..., 3) from each point toward the surface (minus the plane's normal; toward a sphere's centre)."""
    if entry.get("rigid_plane") is not None:
        plane = entry["rigid_plane"]
        n = np.array([float(v) for v in plane["normal"]])
        n /= np.linalg.norm(n)
        gap = (x - np.array([float(v) for v in plane["point"]]) - d) @ n
        return gap, np.broadcast_to(-n, x.shape)
    sphere = entry["rigid_sphere"]
    r = np.array([float(v) for v in sphere["center"]]) + d - x
    dist = np.linalg.norm(r, axis=-1)
    return dist - float(sphere["radius"]), r / np.maximum(dist, 1e-300)[..., None]


def _surface_shift(entry, t):
    """The translation (3,) of a contact entry's surface at time t."""
    moved = _surface_displacement(entry.get("displacement"))
    if moved is None:
        return np.zeros(3)
    return np.asarray(moved(t) if callable(moved) else moved, dtype=float)


def _outward_normals(mesh, faces):
    """Unit outward normals (F, 3) and centroids (F, 3) of exterior triangles (F, 3): each oriented away from the
    fourth vertex of its tetrahedron."""
    x = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    n = len(x)
    tri_all = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 2, 3]], tets[:, [0, 1, 3]], tets[:, [0, 1, 2]]])
    opposite = np.concatenate([tets[:, 0], tets[:, 1], tets[:, 2], tets[:, 3]])
    srt = np.sort(tri_all, axis=1)
    keys = (srt[:, 0] * n + srt[:, 1]) * n + srt[:, 2]
    order = np.argsort(keys)
    f = np.sort(np.asarray(faces, dtype=np.int64), axis=1)
    want = (f[:, 0] * n + f[:, 1]) * n + f[:, 2]
    at = order[np.searchsorted(keys[order], want)]
    a, b, c = x[faces[:, 0]], x[faces[:, 1]], x[faces[:, 2]]
    normal = np.cross(b - a, c - a)
    centroid = (a + b + c) / 3.0
    flip = np.einsum("fi,fi->f", normal, x[opposite[at]] - centroid) > 0
    normal[flip] *= -1.0
    return normal / np.linalg.norm(normal, axis=1, keepdims=True), centroid


def contact_facing(doc, mesh, built, kwargs):
    """W-CONTACT-FACING, before the solve: a contact boundary none of whose faces turns toward its surface within
    FACING_ANGLE at the start (a vertical side named for a floor: only its lower edge can touch, and the body passes
    through the surface beside it)."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    name, p, path = _entry(doc)
    accepted = ((doc.data.get("physics") or {}).get(name, {}).get("accept")) or {}
    u0 = kwargs["initial_displacement"]
    t0 = float(output_times(doc)[0])
    for cname, entry in (p.get("contact") or {}).items():
        faces = np.asarray(thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"]))
        if not len(faces):
            continue
        normal, centroid = _outward_normals(mesh, faces)
        if u0 is not None:
            centroid = centroid + np.asarray(u0, dtype=float)[faces].mean(axis=1)
        _, toward = _surface_gap(entry, centroid, _surface_shift(entry, t0))
        best = float(np.degrees(np.arccos(np.clip(np.max(np.einsum("fi,fi->f", normal, toward)), -1.0, 1.0))))
        if best > FACING_ANGLE:
            where = f"{path}.contact.{cname}.boundary"
            found = Diagnostic("W-CONTACT-FACING", where,
                               f"no face of {entry['boundary']!r} turns toward the surface of contact {cname!r} "
                               f"within {FACING_ANGLE:g} degrees at the start (the closest is {best:.3g} degrees "
                               "away): only its edge can touch, and the rest of the body passes through the surface "
                               "unseen. Name the face that meets the surface (a layers body's faces: left and right "
                               "at x min and max, bottom and top at y min and max, z0 and z1 at z min and max)")
            reason = accepted.get("W-CONTACT-FACING")
            doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def sphere_sizes(doc, mesh, built):
    """W-CONTACT-SPHERE-SIZE, before the solve: a rigid sphere whose radius is below SPHERE_EDGE_FACTOR times the
    median edge of its boundary's faces. Node-to-surface contact checks the nodes only, so such a sphere can sit
    between face nodes; the engine then checks it against the faces too, but on so coarse a face the force is far too
    large (the engine's case: 2,693 N against 913 N on a resolved mesh)."""
    from physmat.units import Diagnostic
    _name, p, path = _entry(doc)
    for cname, entry in (p.get("contact") or {}).items():
        if entry.get("rigid_sphere") is None:
            continue
        radius = float(entry["rigid_sphere"]["radius"])
        faces = np.asarray(thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"]))
        x = np.asarray(mesh.nodes, dtype=float)[faces]
        edge = float(np.median(np.linalg.norm(x - np.roll(x, 1, axis=1), axis=2)))
        if radius < SPHERE_EDGE_FACTOR * edge:
            where = f"{path}.contact.{cname}.rigid_sphere.radius"
            doc.diagnostics.append(Diagnostic(
                "W-CONTACT-SPHERE-SIZE", where,
                f"the rigid sphere's radius {radius:.6g} m is below {SPHERE_EDGE_FACTOR:g} times the "
                f"median edge {edge:.6g} m of the faces of {entry['boundary']!r}; the sphere can sit "
                "between the face nodes, and the engine's check of the faces then gives a force far "
                "too large on so coarse a face (about 3 times the resolved force in the engine's "
                               "case). Give that boundary an element size below "
                f"{radius / SPHERE_EDGE_FACTOR:.3g} m"))


#: the engine's contact warnings, as the kind's codes
_SPHERE_ON = re.compile(r"on contact\[(?P<tag>.+?)\] is below")
_SURFACE_PATCH = re.compile(r"rigid surface (?P<k>[0-9]+) \((?P<kind>sphere|plane)\) on contact\[")
_SURFACE_MOVES = re.compile(r"^rigid surface (?P<k>[0-9]+) moves ")


def engine_warnings(doc, caught, contact_tags, engine):
    """The engine's ContactResolutionWarning and ContactStepWarning as the kind's diagnostics, at the document's paths:
    W-CONTACT-RESOLUTION at the sphere's radius (none for a sphere the kind's W-CONTACT-SPHERE-SIZE already names:
    one warning per sphere), W-CONTACT-STEP at contact_penalty_factor or at the moving surface's displacement. The
    engine's EnergyBalanceWarning becomes the kind's W-EXPLICIT-ENERGY-BALANCE, made from the same judgement (the
    result's largest_energy_balance_error and energy_scale). Its LockingWarning becomes W-P1-LOCKING and
    its WavelengthWarning W-WAVELENGTH-MESH. Any other warning is raised again as it came."""
    from physmat.units import Diagnostic
    _name, p, path = _entry(doc)
    contact = p.get("contact") or {}
    # the engine's surfaces in its order: the tags in order of first use, each tag's surfaces in the document's order
    order = [c for tag in dict.fromkeys(contact_tags.values()) for c, t in contact_tags.items() if t == tag]
    sized = {d.path for d in doc.diagnostics if d.code == "W-CONTACT-SPHERE-SIZE"}

    def add(code, where, words):
        doc.diagnostics.append(Diagnostic(code, where, words))
    for w in caught:
        words = str(w.message)
        if issubclass(w.category, engine.ContactResolutionWarning):
            # the engine names the surface by its index (the order above): only that entry, a sphere at its
            # radius and a plane at its entry; an older message names the tag only, and then every sphere on it
            indexed = _SURFACE_PATCH.search(words)
            if indexed and int(indexed.group("k")) < len(order):
                c = order[int(indexed.group("k"))]
                names = [c]
            else:
                found = _SPHERE_ON.search(words)
                tag = found.group("tag").strip("'\"") if found else None
                names = [c for c in order if str(contact_tags[c]) == tag and contact[c].get("rigid_sphere") is not None]
            for c in names or [None]:
                if c is None:
                    where = f"{path}.contact"
                elif contact[c].get("rigid_sphere") is not None:
                    where = f"{path}.contact.{c}.rigid_sphere.radius"
                else:
                    where = f"{path}.contact.{c}"
                if where not in sized:
                    add("W-CONTACT-RESOLUTION", where, words)
        elif issubclass(w.category, engine.ContactStepWarning):
            moving = _SURFACE_MOVES.search(words)
            if moving and int(moving.group("k")) < len(order):
                add("W-CONTACT-STEP", f"{path}.contact.{order[int(moving.group('k'))]}.displacement", words)
            elif "contact_penalty_factor" in words:
                add("W-CONTACT-STEP", f"{path}.contact_penalty_factor", words)
            else:
                add("W-CONTACT-STEP", f"{path}.contact", words)
        elif issubclass(w.category, engine.EnergyBalanceWarning):
            pass        # the kind names the engine's judgement itself (W-EXPLICIT-ENERGY-BALANCE): one warning per run
        elif w.category.__name__ == "LockingWarning":
            _small_strain.add(doc, "W-P1-LOCKING", "mesh.element_size", words)
        elif issubclass(w.category, engine.WavelengthWarning):
            add("W-WAVELENGTH-MESH", "mesh.element_size", words)
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)


def contact_edge(doc, mesh, built):
    """The smallest edge of the contact boundaries' faces (m), or None without contact."""
    name, p, path = _entry(doc)
    edges = []
    for entry in (p.get("contact") or {}).values():
        faces = np.asarray(thermal3d_natural.selection_faces(doc, mesh, built, entry["boundary"]))
        x = np.asarray(mesh.nodes, dtype=float)[faces]
        edges.append(np.linalg.norm(x - np.roll(x, 1, axis=1), axis=2).min())
    return float(min(edges)) if edges else None


def explicit_dynamics3d_cost(document, mesh=None) -> dict:
    """The cost estimate of a ``mechanics.explicit_dynamics3d`` document without solving: dt_est (s), the step, the
    predicted steps, the element-steps, the stored output values and the estimated seconds (roughly, at
    ``SECONDS_PER_ELEMENT_STEP``). ``mesh`` is ``build_thermal3d_mesh``'s result for it, or None to mesh it here."""
    if mesh is None:
        from .schema import Document
        doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
        doc.validate()
        doc = doc.copy()
        doc.validate()
        mesh, _route, built = nl._build(doc)
    else:
        doc, mesh, _route, built = m3._accepted(document, mesh, "explicit_dynamics3d_cost", PHYSICS)
    out = estimate(doc, mesh, built)
    out["words"] = _cost_words(out, _entry(doc)[1].get("model"))
    return out


def check_explicit_dynamics3d(document, mesh) -> dict:
    """``explicit_dynamics3d_cost`` on ``mesh`` after the checks made before the solve, in its order and words: the
    mesh size, the inputs (a component prescribed twice, nothing that moves), a fixed step above the estimate,
    ``maximum_element_steps``, the stored outputs and a contact node that starts inside its surface. Nothing is
    solved."""
    out = explicit_dynamics3d_cost(document, mesh)
    doc, accepted, _route, built = m3._accepted(document, mesh, "check_explicit_dynamics3d", PHYSICS)
    m3.check_size(accepted)
    _run_mesh, kwargs, *_rest = explicit_inputs(doc, accepted, built)
    check_cost(doc, out)
    _initial_contact(doc, accepted, built, kwargs)
    return out


# ----------------------------------------------------------------------------- running

def run_explicit_dynamics3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = nl._build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_explicit_dynamics3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.explicit_dynamics3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_explicit_dynamics3d", PHYSICS)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _stopped(path, exc, mesh=None):
    partial = exc.result
    reached = float(partial.time[-1])
    outputs = [float(t) for t in partial.time]
    last = outputs[-2] if len(outputs) > 1 and outputs[-1] > outputs[-2] else outputs[-1]
    element = "" if exc.element is None else f"; tetrahedron {int(exc.element)} inverted"
    node = re.search(r"node (\d+) has a nodal volume ratio", str(exc))
    if node is not None and mesh is not None:
        # the nodal-volume plasticity's failure: a nodal volume ratio J_a <= 0 at a node, in its regions
        k = int(node.group(1))
        tets = np.asarray(mesh.tets)
        held = sorted({mesh.region_names[int(r)] for r in np.asarray(mesh.regions)[np.any(tets == k, axis=1)]})
        element = f"; node {k} (region {', '.join(repr(r) for r in held)}) has a nodal volume ratio J_a <= 0"
    _refuse(f"{path}: the run stopped at t = {reached:.6g} s (the last output reached: {last:.6g} s){element}. "
            f"No result is returned. The engine: {exc}", path, "E-SOLVE-STOPPED")


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin import explicit_dynamics3d as engine
    name, p, path = _entry(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    m3.check_size(mesh)
    run_mesh, kwargs, contact_tags, by_key, axes = explicit_inputs(doc, mesh, built)
    cost = estimate(doc, mesh, built, kwargs)
    check_cost(doc, cost)
    _initial_contact(doc, mesh, built, kwargs)
    sphere_sizes(doc, mesh, built)
    if is_plastic(p):
        check_yielding_start(doc, mesh, kwargs, kwargs["model"], by_key)
        plastic_shock(doc, mesh, built, kwargs["model"])
    contact_facing(doc, mesh, built, kwargs)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", engine.ContactResolutionWarning)
            warnings.simplefilter("always", engine.ContactStepWarning)
            warnings.simplefilter("always", engine.EnergyBalanceWarning)
            warnings.simplefilter("always", engine.LockingWarning)
            warnings.simplefilter("always", engine.WavelengthWarning)
            solved = engine.solve_explicit_dynamics_3d(run_mesh, **kwargs)
    except engine.ExplicitDynamicsError as exc:
        _stopped(path, exc, mesh)
    except (ValueError, TypeError) as exc:
        raise DocumentError(f"{path}: the explicit engine refused the run: {exc}", path=path, code="E-VALUE") from exc
    t_solve = time.perf_counter() - t0
    engine_warnings(doc, caught, contact_tags, engine)
    result = ExplicitDynamics3DRunResult(doc, mesh, solved, route, built, by_key, axes, cost,
                                         contact_edge(doc, mesh, built), {"mesh": t_mesh, "solve": t_solve})
    result.law = kwargs["model"] if is_plastic(p) else None
    result.check_warnings()
    printed = [doc.summary(), f"cost before the run: {_cost_words(cost, p.get('model'))}",
               f"{solved.step_count} steps ({solved.rollback_count} rollbacks) over {len(solved.time)} outputs; "
               f"energy balance {result.energy_ratio:.3g} of the energy scale"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class ExplicitDynamics3DRunResult:
    """The result of a ``mechanics.explicit_dynamics3d`` run: ``solved`` (galerkin's ``ExplicitDynamics3DResult``),
    the mesh, the kind's ``cost`` estimate and the run's warnings in ``doc.diagnostics``."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solved, route, built, by_key, axes, cost, edge, timings):
        self.doc, self.mesh, self.solved, self.route, self.built = doc, mesh, solved, route, built
        self.supports, self.axes, self.cost, self.contact_edge, self.timings = by_key, axes, cost, edge, timings
        self.log = []
        self.law = None

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    @property
    def time(self):
        return self.solved.time

    @property
    def displacement(self):
        return self.solved.displacement

    @property
    def velocity(self):
        return self.solved.velocity

    @property
    def has_contact(self) -> bool:
        return bool(_entry(self.doc)[1].get("contact"))

    # the engine's judgement of the balance, over every step it took (one rule for the engine and the kind)
    @property
    def plastic(self) -> bool:
        return is_plastic(_entry(self.doc)[1])

    @property
    def energy_scale(self) -> float:
        return float(self.solved.energy_scale)

    @property
    def energy_error(self) -> float:
        return float(self.solved.largest_energy_balance_error)

    @property
    def energy_ratio(self) -> float:
        scale = self.energy_scale
        return self.energy_error / scale if scale > 0 else 0.0

    @property
    def energy_judged(self) -> bool:
        return self.solved.energy_balance_status == "judged"

    @property
    def penetration(self) -> float:
        """The largest penetration over the outputs (m), 0 without one."""
        if not self.has_contact:
            return 0.0
        return max(0.0, float(-np.nanmin(np.asarray(self.solved.minimum_gap))))

    @property
    def penetration_ratio(self):
        return None if self.contact_edge is None else self.penetration / self.contact_edge

    def contact_force_total(self):
        """(S, 3) N: the total contact force on the body at each output."""
        return np.asarray(self.solved.contact_force).sum(axis=1)

    def averaging_time(self) -> float:
        """One period of the oscillation of the element row at the contact faces (s): 2 pi h / c, h the mean height
        of their elements and c the fastest dilatational speed of the materials (the face nodes ring against the
        penalty springs and the row behind them at about c / h)."""
        name, p, path = _entry(self.doc)
        x = np.asarray(self.mesh.nodes, dtype=float)
        tets = np.asarray(self.mesh.tets, dtype=np.int64)
        heights = []
        for entry in (p.get("contact") or {}).values():
            faces = np.asarray(thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, entry["boundary"]))
            normal, centroid = _outward_normals(self.mesh, faces)
            a, b, c = x[faces[:, 0]], x[faces[:, 1]], x[faces[:, 2]]
            area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
            # the element of each face: its fourth vertex is the one farthest inside along the inward normal
            tri_all = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 2, 3]], tets[:, [0, 1, 3]], tets[:, [0, 1, 2]]])
            opposite = np.concatenate([tets[:, 0], tets[:, 1], tets[:, 2], tets[:, 3]])
            n = len(x)
            srt = np.sort(tri_all, axis=1)
            keys = (srt[:, 0] * n + srt[:, 1]) * n + srt[:, 2]
            order = np.argsort(keys)
            f = np.sort(faces.astype(np.int64), axis=1)
            at = order[np.searchsorted(keys[order], (f[:, 0] * n + f[:, 1]) * n + f[:, 2])]
            heights.append(np.abs(np.einsum("fi,fi->f", x[opposite[at]] - centroid, normal)))
        h = float(np.mean(np.concatenate(heights)))
        speeds = []
        for name in set(t3._region_materials(self.doc, self.mesh).values()):     # not a material that no region uses
            e, nu, rho = (float(self.doc.si["materials"][name][k]) for k in MATERIAL_KEYS)
            speeds.append(math.sqrt(e * (1 - nu) / ((1 + nu) * (1 - 2 * nu)) / rho))
        return 2.0 * math.pi * h / max(speeds)

    def averaged_force(self, window):
        """(S, 3) N: the total contact force averaged over a window of `window` s centred on each output (shortened
        at the ends of the run): the change of the engine's contact impulse over the window, divided by it. The
        impulse is integrated every step, so the average does not depend on the output spacing beyond its linear
        interpolation between outputs."""
        t = np.asarray(self.time, dtype=float)
        impulse = np.asarray(self.solved.contact_impulse, dtype=float)
        lo, hi = np.clip(t - window / 2, t[0], t[-1]), np.clip(t + window / 2, t[0], t[-1])
        at = lambda q: np.stack([np.interp(q, t, impulse[:, i]) for i in range(3)], axis=1)
        return (at(hi) - at(lo)) / np.maximum(hi - lo, 1e-300)[:, None]

    def surface_checks(self):
        """Per contact entry: (the nodes outside its boundary behind its surface: count, depth (m), time (s)), and,
        when its boundary never carried a force, (the boundary's least gap at the end (m), its closing speed (m/s))."""
        name, p, path = _entry(self.doc)
        contact = p.get("contact") or {}
        x0 = np.asarray(self.mesh.nodes, dtype=float)
        u = np.asarray(self.solved.displacement)
        v = np.asarray(self.solved.velocity)
        force = np.linalg.norm(np.asarray(self.solved.contact_force), axis=2)
        nodes_of = {c: np.unique(thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, e["boundary"]))
                    for c, e in contact.items()}
        spec = lambda e: json.dumps({k: e.get(k) for k in ("rigid_plane", "rigid_sphere", "displacement")},
                                    sort_keys=True, default=str)
        out = {}
        for cname, entry in contact.items():
            # the nodes another entry presses against the same surface are covered there
            covered = np.unique(np.concatenate([nodes_of[c] for c, e in contact.items() if spec(e) == spec(entry)]))
            others = np.setdiff1d(np.arange(len(x0)), covered)
            shifts = np.array([_surface_shift(entry, float(t)) for t in self.time])
            gap, _ = _surface_gap(entry, x0[others][None] + u[:, others], shifts[:, None, :])
            limit = -PENETRATION_FRACTION * (self.contact_edge or 0.0)
            behind = gap < limit
            outside = None
            if behind.any():
                k, i = np.unravel_index(int(np.argmin(gap)), gap.shape)
                outside = (int(np.any(behind, axis=0).sum()), float(-gap[k, i]), float(self.time[k]))
            untouched = None
            mine = nodes_of[cname]
            if not np.any(force[:, mine] > 0):
                g, toward = _surface_gap(entry, x0[mine] + u[-1, mine], shifts[-1])
                j = int(np.argmin(g))
                step = float(self.time[-1] - self.time[-2]) if len(self.time) > 1 else 0.0
                surface_v = (shifts[-1] - shifts[-2]) / step if step > 0 else np.zeros(3)
                closing = float((v[-1, mine[j]] - surface_v) @ toward[j])
                untouched = (float(g[j]), closing)
            out[cname] = (outside, untouched)
        return out

    def check_warnings(self):
        from physmat.units import Diagnostic
        _name, p, path = _entry(self.doc)

        def add(code, where, words):
            self.doc.diagnostics.append(Diagnostic(code, where, words))
        contact = p.get("contact") or {}
        for cname, (outside, untouched) in (self.surface_checks().items() if contact else ()):
            boundary = contact[cname]["boundary"]
            if outside is not None:
                count, depth, when = outside
                add("W-CONTACT-OUTSIDE-FACE", f"{path}.contact.{cname}.boundary",
                    f"{count} node(s) of the body outside {boundary!r} pass behind the surface of contact {cname!r}, "
                    f"the deepest by {depth:.6g} m at t = {when:.6g} s: only {boundary!r} is pressed against that "
                    "surface, so the body passes through it there, and smallest_gap (of the named faces only) does "
                    "not show it. Name the face that meets the surface, or add a contact entry for the faces that "
                    "reach it")
            if untouched is not None:
                gap, closing = untouched
                end = float(self.time[-1])
                when = (f"at that speed it would touch at about t = {end + gap / closing:.6g} s"
                        if closing > 0 else "it is not closing on the surface")
                add("I-CONTACT-NOT-TOUCHED", f"{path}.contact.{cname}",
                    f"the surface of contact {cname!r} was never touched: at the end (t = {end:.6g} s) {boundary!r} "
                    f"is {gap:.6g} m from it, closing at {closing:.6g} m/s; {when}")
        if self.energy_judged and self.energy_ratio > ENERGY_LEVEL:
            add("W-EXPLICIT-ENERGY-BALANCE", path,
                f"the largest |energy_balance_error| over the steps is {self.energy_error:.6g} J at "
                f"t = {float(self.solved.largest_energy_balance_error_time):.6g} s, {self.energy_ratio:.3g} of the "
                f"energy scale {self.energy_scale:.6g} J (the largest stored energy K + W + E_c over the steps), "
                f"above {ENERGY_LEVEL:g}, the engine's ENERGY_BALANCE_LEVEL: an error of this size changes the "
                f"energies, and what follows from them, by about {self.energy_ratio:.1%}")
        ratio = self.penetration_ratio
        if ratio is not None and ratio > PENETRATION_FRACTION:
            add("W-PENETRATION", f"{path}.contact",
                f"the largest penetration is {self.penetration:.6g} m, {ratio:.3g} of the smallest contact-face edge "
                f"{self.contact_edge:.6g} m, above {PENETRATION_FRACTION:g}; a penalty contact force is low by about "
                "the penetration over the motion that drives the contact, so double contact_penalty_factor and "
                "compare")

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(s.time, dtype=float), "interpolated": np.asarray(s.interpolated, dtype=bool),
               "displacement": np.asarray(s.displacement), "velocity": np.asarray(s.velocity),
               "reaction_force": np.asarray(s.reaction_force)}
        if self.has_contact:
            out["contact_force"] = np.asarray(s.contact_force)
        if self.plastic:
            out["equivalent_plastic_strain"] = np.asarray(s.equivalent_plastic_strain)
            out["pressure"] = np.asarray(s.pressure)
        return out

    def history_rows(self):
        s = self.solved
        force = self.contact_force_total()
        gap = np.asarray(s.minimum_gap)
        header = [c for c, _ in HISTORY] + ["contact_force_x_N", "contact_force_y_N", "contact_force_z_N",
                                            "minimum_gap_m", "linear_momentum_x_kg_m_per_s",
                                            "linear_momentum_y_kg_m_per_s", "linear_momentum_z_kg_m_per_s",
                                            "stable_time_step_s", "time_step_s"]
        columns = list(HISTORY)
        if self.plastic:
            columns.insert(len(columns) - 1, PLASTIC_HISTORY)
            header.insert(len(HISTORY) - 1, PLASTIC_HISTORY[0])
        if viscosity(_entry(self.doc)[1]) is not None:
            header.insert(len(columns) - 1, VISCOUS_HISTORY[0])
            columns.insert(len(columns) - 1, VISCOUS_HISTORY)
        rows = []
        for k in range(len(s.time)):
            row = []
            for _c, attr in columns:
                v = np.asarray(getattr(s, attr))[k]
                row.append("true" if v is np.True_ or v is True else "false" if v is np.False_ or v is False
                           else repr(float(v)))
            row += [repr(float(v)) for v in force[k]]
            row.append("" if not np.isfinite(gap[k]) else repr(float(gap[k])))
            row += [repr(float(v)) for v in np.asarray(s.linear_momentum)[k]]
            row += [repr(float(np.asarray(s.stable_time_step)[k])), repr(float(np.asarray(s.time_step)[k]))]
            rows.append(row)
        return header, rows

    def history_csv(self) -> str:
        header, rows = self.history_rows()
        return "\n".join([",".join(header)] + [",".join(r) for r in rows]) + "\n"

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        s = self.solved
        doc = self.doc
        name, p, path = _entry(doc)
        arrays = self.arrays()
        spec = {**FIELDS, **PLASTIC_FIELDS}
        fields = {k: {"quantity": spec[k][0], "location": spec[k][1], "time_axis": spec[k][2],
                      "shape": list(a.shape), "components": spec[k][3]} for k, a in arrays.items()}
        table = t3._region_materials(doc, self.mesh)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(np.asarray(self.mesh.regions) == i))}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets)},
                  "model": "neo_hookean" if p.get("model") is None else p["model"]["type"]}
        c = self.cost
        result["cost"] = {"stable_time_step": vo(c["stable_time_step"], "stable_time_step"),
                          "time_step": vo(c["time_step"], "time_step"), "automatic_step": c["automatic"],
                          "predicted_steps": c["steps"], "element_steps": c["element_steps"],
                          "pairs_per_node": c["pairs_per_node"]}
        result["step_count"] = int(s.step_count)
        result["rollback_count"] = int(s.rollback_count)
        result["engine_stable_time_step"] = vo(float(np.asarray(s.stable_time_step)[0]), "stable_time_step")
        result["outputs"] = len(s.time)
        result["interpolated_outputs"] = int(np.sum(np.asarray(s.interpolated)))
        result["energy"] = {"largest_balance_error": vo(self.energy_error, "energy_balance_error"),
                            "scale": vo(self.energy_scale, "kinetic_energy"), "ratio": self.energy_ratio,
                            "level": ENERGY_LEVEL, "status": self.solved.energy_balance_status}
        result["final_energy"] = {key: vo(float(np.asarray(getattr(s, key))[-1]), key) for key in
                                  ("kinetic_energy", "strain_energy", "external_work", "dissipated_energy",
                                   "contact_energy", "frictional_dissipated_energy", "rigid_surface_work",
                                   "energy_balance_error")}
        result["final_linear_momentum"] = ta(np.asarray(s.linear_momentum)[-1].tolist(), "linear_momentum")
        result["final_angular_momentum"] = ta(np.asarray(s.angular_momentum)[-1].tolist(), "angular_momentum")
        u = np.linalg.norm(np.asarray(s.displacement), axis=2)
        v = np.linalg.norm(np.asarray(s.velocity), axis=2)
        result["maximum_displacement"] = vo(float(u.max()), "maximum_displacement")
        result["maximum_velocity"] = vo(float(v.max()), "velocity")
        visc = viscosity(p)
        if visc is not None:
            result["artificial_viscosity"] = {
                **{k: vo(value, k) for k, value in visc.items()},
                "final_dissipated_energy": vo(float(np.asarray(s.viscous_dissipated_energy)[-1]),
                                              "viscous_dissipated_energy")}
        if sends_step(doc, self.mesh, self.built, float(v.max()), c["time_step"]):
            result["maximum_velocity_note"] = (
                f"the largest nodal speed of the outputs; {RINGING}. The same holds for a stress taken from the "
                f"displacements: {STRESS_RINGING}. " +
                ("artificial_viscosity lowers the ringing, and lowers a short smooth pulse with it"
                 if visc is None else
                 f"This run has artificial_viscosity (linear {visc['linear_bulk_viscosity_coefficient']:g}): 0.06 "
                 "about halved the ringing and 0.3 nearly removed it") +
                ". Read a level behind the front as a mean over time")
        if self.has_contact:
            force = self.contact_force_total()
            k = int(np.argmax(np.linalg.norm(force, axis=1)))
            window = self.averaging_time()
            averaged = self.averaged_force(window)
            j = int(np.argmax(np.linalg.norm(averaged, axis=1)))
            spacing = float(np.max(np.diff(np.asarray(self.time, dtype=float)))) if len(self.time) > 1 else 0.0
            result["contact"] = {"peak_total_force": ta(force[k].tolist(), "contact_force"),
                                 "peak_time": vo(float(self.time[k]), "time"),
                                 "peak_averaged_total_force": ta(averaged[j].tolist(), "contact_force"),
                                 "peak_averaged_time": vo(float(self.time[j]), "time"),
                                 "averaging_time": vo(window, "time"),
                                 "averaging_note": ("peak_averaged_total_force is the total contact force averaged "
                                                    "over averaging_time, one period 2 pi h / c of the element row "
                                                    "at the contact faces, from the contact impulse; "
                                                    "peak_total_force is the largest single output, which carries "
                                                    "the penalty chatter" + ("" if spacing <= window else
                                                    f"; the outputs are {spacing:.3g} s apart, coarser than "
                                                    "averaging_time, so the average is taken over at least that "
                                                    "spacing")),
                                 "smallest_gap": vo(float(np.nanmin(np.asarray(s.minimum_gap))), "length"),
                                 "largest_penetration": vo(self.penetration, "length"),
                                 "smallest_contact_face_edge": vo(self.contact_edge, "length"),
                                 "penetration_ratio": self.penetration_ratio,
                                 "penetration_level": PENETRATION_FRACTION,
                                 "note": "the sampled contact force on unstructured faces chatters at the penalty "
                                         "frequency; its impulse (the momentum change) is the quantity to use"}
        if self.plastic:
            result["plasticity"] = self.plasticity_summary()
            if "maximum_velocity_note" in result:
                result["plasticity"]["pressure_note"] = (
                    f"the ends of pressure_range are single values of one tetrahedron and carry the ringing of a step front: "
                    f"{STRESS_RINGING} (elastic, without artificial_viscosity). Read a level as a mean over time behind the front")
        result["supports"] = dict(p.get("supports") or {})
        results_common.dumps_summary(result)
        return result

    def plasticity_summary(self) -> dict:
        """The J2 plasticity's results: the law, the final plastic work and its ratio to the energy scale, the
        largest equivalent plastic strain with its time, tetrahedron and region, and the pressure range."""
        from . import results_common
        vo = results_common.value_object
        s = self.solved
        p = _entry(self.doc)[1]
        ep = np.asarray(s.equivalent_plastic_strain)
        pressure = np.asarray(s.pressure)
        k, t = np.unravel_index(int(np.argmax(ep)), ep.shape)
        work = float(np.asarray(s.plastic_dissipated_energy)[-1])
        scale = self.energy_scale
        return {"hardening": hardening_rule(p), "nodal_volume": bool(p["model"].get("nodal_volume", True)),
                "yield_stress": vo(float(self.law.yield_stress), "yield_stress"),
                "final_plastic_work": vo(work, "plastic_dissipated_energy"),
                "plastic_work_ratio": work / scale if scale > 0 else 0.0,
                "largest_equivalent_plastic_strain": {
                    "value": vo(float(ep[k, t]), "equivalent_plastic_strain"), "time": vo(float(self.time[k]), "time"),
                    "tetrahedron": int(t), "region": self.mesh.region_names[int(np.asarray(self.mesh.regions)[t])]},
                "pressure_range": {"minimum": vo(float(pressure.min()), "pressure"),
                                   "maximum": vo(float(pressure.max()), "pressure")},
                "note": ("without artificial_viscosity the ringing of the central difference behind a strong shock is "
                         "locked into equivalent_plastic_strain" if viscosity(p) is None else
                         "artificial_viscosity lowers the ringing that a strong shock locks into "
                         "equivalent_plastic_strain, but does not remove it") + " (W-EXPLICIT-PLASTIC-SHOCK)"}

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``history.csv``, ``model.json`` and ``log.txt``."""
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
            history = self.history_csv().encode("utf-8")
            owned.write(HISTORY_FILE, lambda f: f.write(history))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def _model_words(p) -> str:
    if is_plastic(p):
        nodal = "nodal volume" if p["model"].get("nodal_volume", True) else "element volume"
        return f"J2 plasticity ({hardening_rule(p)} hardening, {nodal})"
    return nl.model_words(p) if p.get("model") else "Neo-Hookean"


def summary_explicit_dynamics3d(doc) -> str:
    from .thermal import _authored
    doc.validate()
    name, p, path = _entry(doc)
    comp = doc.component
    times = output_times(doc)
    contact = p.get("contact") or {}
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: explicit dynamics of a 3d component from {times[0]:.6g} to {times[-1]:.6g} s, "
        f"{len(times)} outputs; {_model_words(p)}",
        f"  component {comp.name}: {len(comp.features)} feature(s); element_size {_authored(doc, 'mesh.element_size')}",
        f"  supports {dict(p.get('supports') or {})}; contact {len(contact)} surface(s); the cost is estimated after "
        "meshing, before the solve",
        f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}"])


#: the kind this module registers
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=86,
    validate=validate_explicit_dynamics3d, run=run_explicit_dynamics3d, summary=summary_explicit_dynamics3d,
    result_types=(ExplicitDynamics3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.explicit_dynamics3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
