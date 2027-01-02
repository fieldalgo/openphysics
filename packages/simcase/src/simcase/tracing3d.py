# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.charged_particles3d``, ``flow.particles3d`` and ``em.rays3d``: particles and light rays followed through a
``3d`` component: charges in an electric and a magnetic field, small spheres with drag in a flow, rays of geometrical
optics through regions of constant refractive index.

A format 0.3 document with one version 1 component of dimension ``3d``, meshed by ``mesh.element_size`` on the
route of ``thermal.steady3d`` (``thermal3d.build``), is traced with ``galerkin.particle_tracing`` or
``galerkin.ray_tracing``. The one physics entry holds the field and the particles or rays:

- ``em.charged_particles3d`` (``trace_charged_particles_3d``): the electric field is solved first, on the same mesh,
  from ``prescribed_electric_potential`` (exactly the ``em.electrostatics3d`` solve of the same boundaries), or is the
  uniform ``electric_field``, or is absent; the magnetic field is the uniform ``magnetic_flux_density``, or absent;
- ``flow.particles3d`` (``trace_drag_particles_3d``): the flow is solved first from ``flow_model``,
  ``prescribed_velocity`` and ``traction`` (exactly the ``flow.stokes3d`` or ``flow.navier_stokes3d`` solve, on whose
  mesh the particles then move), or is the uniform ``advection_velocity``; the drag law, gravity with buoyancy and a
  uniform ``electric_field`` act on the spheres. Particles do not act on the flow;
- ``em.rays3d`` (``trace_rays_3d``): each region has the constant real ``refractive_index`` of its material
  (``"physmat:vacuum"`` is 1); rays bend by Snell's law where it changes and reflect totally where they must;
- ``releases`` names groups (``position`` points or a ``grid``) with one starting velocity or direction and one set
  of properties each;
- ``wall_actions`` gives a boundary ``escape``, ``stop`` or ``reflect``; every other exterior face lets them
  escape, reported as ``I-DEFAULT-BOUNDARY``.

For particles ``study.time`` holds the output times, the first being the start, and ``steps_per_interval`` the equal
steps between two of them; rays have no time and take the single study. The summary counts how every path ended and,
per boundary, the arrivals with their times and speeds, or their optical path lengths. A warning of the engine becomes
a ``W-TRACE-LIMITED`` diagnostic.
See docs/packages/simcase/tracing3d.md.
"""

from __future__ import annotations

import copy
import time
import warnings
from dataclasses import dataclass, field

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import em_electrostatics3d as electrostatics
from . import creeping_inertia, flow2d, flow3d
from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .transient_thermal_contract import study_times_03

CHARGED = "em.charged_particles3d"
DRAG = "flow.particles3d"
RAYS = "em.rays3d"
PARTICLES = (CHARGED, DRAG)
TYPES = (CHARGED, DRAG, RAYS)
RESULT_FORMATS = {CHARGED: "em.charged_particles3d-result-v1", DRAG: "flow.particles3d-result-v1",
                  RAYS: "em.rays3d-result-v1"}
FIELD_LAYOUTS = {CHARGED: "tracing3d-charged-particles-v1", DRAG: "tracing3d-drag-particles-v1",
                 RAYS: "tracing3d-rays-v1"}
POTENTIAL = "prescribed_electric_potential"
#: the most particles or rays of one document
MAXIMUM_TRACED = 10_000
#: the most stored points: particles times output times
MAXIMUM_STORED_POINTS = 2_000_000
#: the most steps: ``steps_per_interval`` times the intervals of ``study.time``
MAXIMUM_STEPS = 100_000
#: a charge's step is reported as coarse above this rotation about the magnetic field (rad): 0.5 % of the gyration
#: radius per turn
COARSE_ROTATION = 0.1
#: and above this velocity change by a solved electric field, relative to the charge's largest speed: about 1.5 % of
#: the arrival speed behind a jump of the field. A uniform field is integrated exactly at any step
COARSE_VELOCITY_CHANGE = 0.05
#: ... or whose energy, kinetic and potential, varies along the path by more than this share of its largest kinetic
#: energy: a step that jumps over a thin layer reads the field on either side of it only. Set after the first cases were
#: measured (0.07 to 0.34 where a layer was missed, up to 0.02 where none was).
COARSE_ENERGY = 0.03
ACTIONS = ("escape", "stop", "reflect")
#: how a path can end, in the order of the ``final_status`` codes (``galerkin.particle_tracing``, ``.ray_tracing``)
STATUSES = {CHARGED: ("completed", "stopped", "escaped", "reflection_limit", "speed_limit", "lost"),
            DRAG: ("completed", "stopped", "escaped", "reflection_limit", "lost"),
            RAYS: ("stopped", "escaped", "path_limit", "interaction_limit", "lost")}
ARRIVED = ("stopped", "escaped")
_GRID = ("origin", "first_edge", "second_edge")
#: what a release gives beside its points: {key: required}
RELEASE_KEYS = {CHARGED: {"initial_velocity": True, "particle_charge": True, "particle_mass": True},
                DRAG: {"initial_velocity": True, "particle_diameter": True, "particle_density": True,
                       "particle_charge": False},
                RAYS: {"ray_direction": True}}
#: those keys that are vectors
_VECTORS = ("initial_velocity", "ray_direction")
#: ``flow_model`` -> the document type that solves the flow
FLOW_MODELS = {"stokes": flow3d.STOKES, "navier_stokes": flow3d.NAVIER_STOKES}
FLOW_KEYS = ("flow_model", "prescribed_velocity", "traction")
DRAG_LAWS = ("schiller_naumann", "stokes")
FLUID_KEYS = ("dynamic_viscosity", "mass_density")
#: the uniform vectors each type takes
UNIFORM = {CHARGED: ("electric_field", "magnetic_flux_density"),
           DRAG: ("advection_velocity", "electric_field", "gravitational_acceleration"), RAYS: ()}
SURFACE_NORMALS = ("facet", "smooth")
_FLOW = f"{CHARGED} follows charges in vacuum; it takes no flow"
_NO_FIELD = f"{RAYS} follows light rays; it takes no field"
_REFUSED = {
    CHARGED: {
        "advection_velocity": _FLOW, "prescribed_velocity": _FLOW, "traction": _FLOW, "flow_model": _FLOW,
        "drag_law": _FLOW,
        "gravitational_acceleration": f"{CHARGED} follows charges under the electric and magnetic force only",
        "relative_permittivity": f"{CHARGED} takes relative_permittivity from materials.<m>",
        "capacitance_matrix": f"{CHARGED} gives no capacitance matrix; use em.electrostatics3d",
    },
    DRAG: {
        "magnetic_flux_density": f"{DRAG} takes no magnetic field; use {CHARGED} for charges in vacuum",
        POTENTIAL: f"{DRAG} takes a uniform electric_field only; a solved one is not taken in documents (use "
                   "galerkin.particle_tracing.trace_drag_particles_3d)",
        "body_force_density": f"{DRAG} solves the flow without a body force; gravitational_acceleration acts on the "
                              "particles",
        **{key: f"{DRAG} takes it from materials.<m>" for key in FLUID_KEYS},
    },
    RAYS: {
        "step_length": f"{RAYS} takes a constant index per region, where paths are straight and need no step; graded "
                       "media are not taken in documents (use galerkin.ray_tracing.trace_rays_3d)",
        "steps_per_interval": f"{RAYS} has no time steps",
        "check_steps": f"{RAYS} has no steps to halve: its paths are straight in each region",
        "refractive_index": f"{RAYS} takes refractive_index from materials.<m>",
        **{key: _NO_FIELD for key in (POTENTIAL, *UNIFORM[CHARGED], *FLOW_KEYS, "advection_velocity",
                                      "gravitational_acceleration", "drag_law")},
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
            "default_reason": "absent: every exterior face lets what reaches it escape"},
           {"pattern": f"{p}.wall_actions.*", "kind": "enum", "values": list(ACTIONS)}]
    out += _release_slots(p, type_name)
    if type_name == CHARGED:
        out += [{"pattern": f"{p}.{POTENTIAL}", "kind": "structural", "forms": ["OBJECT"], "default": None,
                 "default_reason": "absent: no electric field is solved"},
                {"pattern": f"{p}.{POTENTIAL}.*", "kind": "quantity", "quantity": POTENTIAL, "forms": ["QS", "AV"]},
                {"pattern": f"{p}.magnetic_flux_density", "kind": "quantity", "quantity": "magnetic_flux_density",
                 "forms": ["SL", "TA"], "default": None, "default_reason": "absent: no magnetic field"}]
    elif type_name == DRAG:
        out += [{"pattern": f"{p}.flow_model", "kind": "enum", "values": list(FLOW_MODELS), "default": None,
                 "default_reason": "absent: no flow is solved"},
                *({"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], "default": None,
                   "default_reason": f"absent: no {key}"} for key in FLOW_KEYS[1:]),
                {"pattern": f"{p}.prescribed_velocity.*", "kind": "quantity", "quantity": "velocity",
                 "forms": ["SL", "TA"]},
                {"pattern": f"{p}.traction.*", "kind": "quantity", "quantity": "traction", "forms": ["SL", "TA"]},
                {"pattern": f"{p}.advection_velocity", "kind": "quantity", "quantity": "advection_velocity",
                 "forms": ["SL", "TA"], "default": None, "default_reason": "absent: the flow is solved"},
                {"pattern": f"{p}.gravitational_acceleration", "kind": "quantity",
                 "quantity": "gravitational_acceleration", "forms": ["SL", "TA"], "default": None,
                 "default_reason": "absent: no gravity (no value is assumed)"},
                {"pattern": f"{p}.drag_law", "kind": "enum", "values": list(DRAG_LAWS), "default": DRAG_LAWS[0],
                 "default_reason": "model default: Schiller-Naumann, which tends to Stokes drag at small Re"}]
    else:
        out += [{"pattern": f"{p}.surface_normals", "kind": "enum", "values": list(SURFACE_NORMALS),
                 "default": SURFACE_NORMALS[0], "default_reason": "model default: the plane normal of each mesh face"},
                {"pattern": f"{p}.maximum_path_length", "kind": "quantity", "quantity": "maximum_path_length",
                 "forms": ["QS", "AV"], "default": None,
                 "default_reason": "absent: 100 diagonals of the mesh's bounding box"}]
    if type_name in PARTICLES:
        out += [{"pattern": f"{p}.electric_field", "kind": "quantity", "quantity": "electric_field",
                 "forms": ["SL", "TA"], "default": None, "default_reason": "absent: no uniform electric field"},
                {"pattern": f"{p}.steps_per_interval", "kind": "index", "default": 1,
                 "default_reason": "numerical default: one step per output interval"},
                {"pattern": f"{p}.check_steps", "kind": "bool", "default": False,
                 "default_reason": "the paths are not traced again with half the step; the summary says so"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED[type_name].items()]
    return out


def tracing3d_slots():
    """The physics slots of the 3D tracing types (``simcase.slots``), data only."""
    out = []
    for type_name in TYPES:
        out += _entry_slots(type_name)
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {CHARGED: ["relative_permittivity"], DRAG: list(FLUID_KEYS), RAYS: ["refractive_index"]}},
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
    """The ``em.electrostatics3d``, ``flow.stokes3d`` or ``flow.navier_stokes3d`` document that solves this one's
    field (same geometry, mesh and entry name, so paths are unchanged), or None when nothing is solved."""
    from .schema import Document
    _name, p, _path = common.entry(doc)
    data = copy.deepcopy(doc.data)
    (name, entry), = data["physics"].items()
    if p.get(POTENTIAL) is not None:
        data["physics"] = {name: {"type": electrostatics.TYPE, POTENTIAL: entry[POTENTIAL]}}
    elif p.get("flow_model") is not None:
        solver = FLOW_MODELS[p["flow_model"]]
        data["physics"] = {name: {"type": solver, **{k: entry[k] for k in FLOW_KEYS[1:] if k in entry}}}
        unread = set(FLUID_KEYS) - set(flow3d.MATERIAL_KEYS[solver])
        data["materials"] = {m: {k: v for k, v in spec.items() if k not in unread}
                             for m, spec in data["materials"].items()}
    else:
        return None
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
            if spec.get(key) is None:                       # particle_charge: every release has it or none
                continue
            value = _vector(spec[key], f"{at}.{key}", key) if key in _VECTORS else float(spec[key])
            values.setdefault(key, []).append(np.broadcast_to(value, (len(points),) + np.shape(value)))
    return names, np.concatenate(index), np.concatenate(position), {k: np.concatenate(v) for k, v in values.items()}


def _check_releases(p, path):
    """The number of particles, refused above the limit before any point is made."""
    if not p.get("releases"):
        _refuse(f"{path}.releases: name at least one group", f"{path}.releases", "E-KEY-MISSING")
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
            told = told_apart(speed, SPEED_LIMIT)
            _refuse(f"{at}: {told[0]} m/s is above a tenth of the speed of light ({told[1]} m/s); the "
                    "solve is not relativistic", at, "E-DOMAIN")


def _check_charged(doc, p, path, plan):
    _check_speed(p, path)
    if p.get(POTENTIAL) is not None and p.get("electric_field") is not None:
        _refuse(f"{path}.electric_field: the electric field is solved from {POTENTIAL} or is the uniform "
                "electric_field, not both", f"{path}.electric_field")
    electrostatics._check_materials(doc, plan)


def fluid(doc, regions):
    """``{"dynamic_viscosity", "mass_density"}`` of the one fluid that fills ``regions`` ({region: material}).
    The engine takes one value of each, so regions that differ are refused."""
    materials, out, first = doc.si.get("materials") or {}, {}, {}
    for region, mname in regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give; {DRAG} "
                    "needs a fluid in every region", where, "E-MATERIAL-UNKNOWN")
        for key in FLUID_KEYS:
            at = f"{where}.{key}"
            if key not in materials[mname]:
                _refuse(f"{at}: {DRAG} needs {key} for every material", at, "E-PROPERTY-MISSING")
            value = float(materials[mname][key])
            if value != out.setdefault(key, value):
                told = told_apart(value, out[key])
                _refuse(f"{at}: {told[0]} differs from the {told[1]} of material {first[key]!r}; {DRAG} takes the "
                        "same fluid in every region", at)
            first.setdefault(key, mname)
    return out


def _check_drag(doc, p, path, plan):
    given = [key for key in FLOW_KEYS if p.get(key) is not None]
    if p.get("advection_velocity") is not None and given:
        at = f"{path}.advection_velocity"
        _refuse(f"{at}: the flow is solved from {', '.join(given)} or is the uniform advection_velocity, not both", at)
    if p.get("advection_velocity") is None and p.get("flow_model") is None:
        at = f"{path}.flow_model"
        _refuse(f"{at}: {DRAG} needs a flow: flow_model ({' or '.join(FLOW_MODELS)}) with prescribed_velocity, or a "
                "uniform advection_velocity ([0, 0, 0] m/s is a fluid at rest)", at, "E-KEY-MISSING")
    density = fluid(doc, plan.regions)["mass_density"]
    for name, spec in p["releases"].items():
        at = f"{path}.releases.{name}"
        if spec["particle_density"] < density:
            told = told_apart(spec['particle_density'], density)
            _refuse(f"{at}.particle_density: {told[0]} kg/m^3 is below the fluid's {told[1]}; a "
                    "particle lighter than the fluid needs the added mass, which is not modelled",
                    f"{at}.particle_density", "E-DOMAIN")
        if p.get("electric_field") is not None and spec.get("particle_charge") is None:
            _refuse(f"{at}.particle_charge: required with electric_field (0 C for a neutral particle)",
                    f"{at}.particle_charge", "E-KEY-MISSING")
        if p.get("electric_field") is None and spec.get("particle_charge") is not None:
            _refuse(f"{at}.particle_charge: has no effect without electric_field; give the field or drop the charge",
                    f"{at}.particle_charge")


def refractive_indices(doc, regions):
    """``{region: index}`` of ``regions`` ({region: material}): real constants of at least 1."""
    materials, out = doc.si.get("materials") or {}, {}
    for region, mname in regions.items():
        if mname == common.VACUUM:
            out[region] = 1.0
            continue
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which is not \"{common.VACUUM}\" or a name "
                    "of materials", where, "E-MATERIAL-UNKNOWN")
        at = f"{where}.refractive_index"
        value = materials[mname].get("refractive_index")
        if value is None:
            _refuse(f"{at}: {RAYS} needs a refractive_index for every material", at, "E-PROPERTY-MISSING")
        if isinstance(value, dict):
            _refuse(f"{at}: {RAYS} takes one constant number; a dispersion model needs a wavelength, which these "
                    "documents do not have", at, "E-VALUE-FORM")
        if common.authored_is_complex(doc, mname, "refractive_index") or np.iscomplexobj(value) and np.imag(value):
            _refuse(f"{at}: {RAYS} takes a real refractive_index (rays carry no absorption); write one number", at,
                    "E-VALUE-FORM")
        out[region] = float(np.real(value))
        if not out[region] >= 1:
            _refuse(f"{at}: must be at least 1 (got {out[region]:g})", at, "E-DOMAIN")
    return out


def _check_rays(doc, p, path, plan):
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {RAYS} supports only {{"type": "single"}}', "study.type")
    for name, spec in p["releases"].items():
        at = f"{path}.releases.{name}.ray_direction"
        direction = _vector(spec["ray_direction"], at, "ray_direction")
        with np.errstate(over="ignore", under="ignore"):
            length = float(np.sqrt((direction * direction).sum()))
        if not 0 < length < np.inf:
            _refuse(f"{at}: the direction is zero, or its length is outside the range of floating-point numbers", at,
                    "E-DOMAIN")
    limit = p.get("maximum_path_length")
    if limit is not None and not limit > 0:
        _refuse(f"{path}.maximum_path_length: must be > 0", f"{path}.maximum_path_length", "E-DOMAIN")
    refractive_indices(doc, plan.regions)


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


def _take_defaults(doc, view):
    """The boundaries the field's own document reports as unnamed, once each on this document."""
    for d in view.diagnostics:
        if d.code == "I-DEFAULT-BOUNDARY":
            _note(doc, d.code, d.path, d.message)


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
    if kind != CHARGED:                     # the shared default of a property this type does not read
        doc.defaults_applied[:] = [d for d in doc.defaults_applied if not d["path"].endswith(".relative_permittivity")]
    total = _check_releases(p, path)
    if kind in PARTICLES:
        _check_times(doc, p, path, total)
    release_table(doc)
    for key in UNIFORM[kind]:
        if p.get(key) is not None:
            _vector(p[key], f"{path}.{key}", key)
    plan = t3._plan(doc, kind=kind)
    comp = doc.component
    {CHARGED: _check_charged, DRAG: _check_drag, RAYS: _check_rays}[kind](doc, p, path, plan)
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
        _take_defaults(doc, view)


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


def _point(names, index, k):
    """``"point n of release 'name'"`` of path ``k`` over all releases."""
    return f"point {k - int(np.flatnonzero(index == index[k])[0])} of release {names[index[k]]!r}"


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
    _refuse(f"{at}: {_point(names, index, first)} starts outside the mesh, at {position[first].tolist()} m "
            f"({len(outside)} of {len(position)} starting points do)", at, "E-DOMAIN")


@dataclass
class SolvedField:
    """The field a tracing document solved: ``arrays`` to save, ``specs`` of them, and ``summary`` entries."""
    solved: object = None
    #: the mesh it was solved on (a ``Mesh3D`` or ``QuadraticMesh3D``)
    mesh: object = None
    arrays: dict = field(default_factory=dict)
    specs: dict = field(default_factory=dict)
    lines: list = field(default_factory=list)
    summary: dict = field(default_factory=dict)


def _flag_potential_jump(doc, faces_by):
    """``W-POTENTIAL-JUMP`` where the faces of two names at different potentials share a node. The electric field there
    is the jump over the distance, at a common vertex as along a common edge."""
    _name, p, path = common.entry(doc)
    volts = {tag: float(v) for tag, v in p[POTENTIAL].items()}
    held = {tag: (np.unique(np.asarray(faces_by[tag], dtype=np.int64)).tolist(), v) for tag, v in volts.items()}
    common.warn_potential_jump(
        doc, f"{path}.{POTENTIAL}", common.meeting_potentials(held), volts, "electric field",
        "the largest field and the path of a particle that passes close to the corner",
        "release and collect the particles away from the corner")


def _solve_potential(doc, view, mesh, built):
    """The electrostatic field of ``prescribed_electric_potential``, solved as an ``em.electrostatics3d`` document."""
    from galerkin.electrostatics3d import solve_electrostatics_3d
    _name, _p, path = common.entry(doc)
    electrostatics.check_size(mesh)
    kwargs, _matrix, taken, faces = electrostatics.solver_arguments(view, mesh, built)
    electrostatics._insulated(view, mesh, faces)
    _flag_potential_jump(doc, faces)
    _take_defaults(doc, view)
    try:
        solved = solve_electrostatics_3d(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    vo = results_common.value_object
    potential, e = np.asarray(solved.electric_potential), np.asarray(solved.electric_field)
    largest = float(np.linalg.norm(e, axis=1).max())
    return SolvedField(
        solved, mesh, {"electric_potential": potential, "electric_field": e},
        {"electric_potential": ("electric_potential", "nodes", None),
         "electric_field": ("electric_field", "tetrahedra", ["x", "y", "z"])},
        [f"solved field: potential {float(potential.min()):.8g} to {float(potential.max()):.8g} V, |E| up to "
         f"{largest:.8g} V/m"],
        {"type": electrostatics.TYPE, "corner_nodes_taken_from": taken,
         "minimum_electric_potential": vo(float(potential.min()), "electric_potential"),
         "maximum_electric_potential": vo(float(potential.max()), "electric_potential"),
         "maximum_electric_field": vo(largest, "electric_field")})


def _solve_flow(doc, view, mesh, route, built):
    """The flow of ``flow_model``, solved as a ``flow.stokes3d`` or ``flow.navier_stokes3d`` document."""
    solve_mesh, quadratic, _materials, kwargs, taken, split, tag_of = flow3d.prepare(view, mesh, route, built)
    solved = flow3d.solve_reported(view, quadratic, kwargs, tag_of)
    for d in view.diagnostics:
        if d.code in FLOW_CODES:
            _note(doc, d.code, d.path, d.message)
    jump = flow3d.corner_maxima(view, taken, tag_of)
    if jump is not None:
        _note(doc, jump.code, f"{common.entry(doc)[2]}.prescribed_velocity", jump.message)
    duct, inertia = _flow_limits(doc, view, solve_mesh, _materials, tag_of, solved)
    vo = results_common.value_object
    velocity, pressure = np.asarray(solved.velocity), np.asarray(solved.pressure)
    rate = {b: float(solved.volumetric_flow_rate[t]) for b, t in tag_of.items() if t in solved.volumetric_flow_rate}
    return SolvedField(
        solved, solve_mesh, {"edges": np.asarray(solved.edges, dtype=np.int64), "advection_velocity": velocity,
                             "pressure": pressure},
        {"edges": (None, "edge_connectivity", None),
         "advection_velocity": ("advection_velocity", "p2_nodes_then_edge_midpoints", ["x", "y", "z"]),
         "pressure": ("pressure", "nodes", None)},
        [f"solved flow: speed up to {float(np.linalg.norm(velocity, axis=1).max()):.8g} m/s; {split} corner tetrahedra "
         "split; outward flow rate " + ", ".join(f"{b} {v:.8g} m^3/s" for b, v in rate.items())],
        {"type": common.entry(view)[1]["type"], "corner_points_taken_from": taken, "split_corner_tetrahedra": split,
         "minimum_pressure": vo(float(pressure.min()), "pressure"),
         "maximum_pressure": vo(float(pressure.max()), "pressure"),
         "volumetric_flow_rate": {b: vo(v, "volumetric_flow_rate") for b, v in rate.items()},
         **({} if duct is None else {"duct_flow": {"judged": False, "reason": duct["reason"]}} if "reason" in duct
            else flow2d.duct_summary(duct)),
         **({} if inertia is None else {"inertia_check": creeping_inertia.summary_entry(inertia)})})


#: the codes of the inner flow document's own checks that the particle document reports (the laminar limit is judged
#: here, in this kind's words: ``_flow_limits``)
FLOW_CODES = ("W-CELLS-ACROSS",)


def _flow_limits(doc, view, mesh, region_materials, tag_of, solved):
    """``(duct, inertia)`` of the solved flow, each None when not judged (the duct ``{"reason": ...}`` when its check
    failed), with ``W-LAMINAR-LIMIT`` and ``W-CREEPING-INERTIA`` at the physics entry: ``flow.navier_stokes3d``'s and
    ``flow.stokes3d``'s checks, with the density of this document's fluid (the inner document reads none for Stokes).
    The inertia check costs 3 % of the shipped duct's run, above the 1 % registered for it, and is made all the same."""
    _name, p, path = common.entry(doc)
    velocities = flow3d.document_velocities(view, tag_of)
    fluid = flow3d.fluid_of(doc, region_materials)
    try:
        duct = flow3d.solved_duct_flow(fluid, mesh, velocities, solved.edges, solved.velocity)     # one fluid: the reader
    except Exception as exc:                          # noqa: BLE001 - the flow is solved; only this check is lost, and it says so
        flow2d.laminar_check_failed(doc, path, exc)
        duct = {"reason": f"the check failed, {type(exc).__name__}: {exc}"}
    duct = duct or None
    if duct is not None and "reason" not in duct and duct["reynolds_number"] > flow2d.LAMINAR_LIMIT:
        _note(doc, "W-LAMINAR-LIMIT", path, (
            f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean speed "
            f"{duct['mean_speed']:.4g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.4g} m), above "
            f"{flow2d.LAMINAR_LIMIT:g}, where the real flow is usually turbulent, and there is no turbulence model "
            "here: the laminar flow solved here, and the paths of the particles it carries, may not be the real ones"))
    inertia = None
    if p["flow_model"] == "stokes":
        inertia = creeping_inertia.kept(lambda _self: flow3d.creeping_check(
            p, region_materials, doc.si.get("materials") or {}, mesh, velocities, solved))(None)
        creeping_inertia.flag(doc, inertia, '"flow_model": "navier_stokes"', path, "; the particles follow that flow")
    return duct, inertia


# ----------------------------------------------------------------------------- running

def _traced(doc, path, where, function, *args, **kwargs):
    """``function(*args, **kwargs)`` with each warning of the engine as one ``W-TRACE-LIMITED`` diagnostic. The engine
    counts paths over all releases; ``where(number)`` names the release and the point of the first one meant."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            traced = function(*args, **kwargs)
        except ValueError as exc:
            common.solver_refusal(exc, path)
    for w in caught:
        if issubclass(w.category, RuntimeWarning):
            text = str(w.message)
            for status in np.unique(traced.status).tolist():
                if f"(status {status!r})" in text:
                    text += f", {where(int(np.flatnonzero(traced.status == status)[0]))}"
            _note(doc, "W-TRACE-LIMITED", path, text)
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return traced


def step_fineness(traced, solved_field):
    """``(rotation in rad, velocity change by the field relative to the largest speed)`` of the coarsest step of any
    charge; the second is 0 in a uniform field, which a step of any length integrates exactly."""
    speed = np.linalg.norm(traced.velocity, axis=2).max(axis=0)
    change = np.divide(traced.step_velocity_change, speed, out=np.zeros(len(speed)), where=speed > 0)
    return float(traced.step_resolution.max()), float(change.max()) if solved_field else 0.0


def energy_variation(mesh, potential, traced, ratio):
    """(P,): how much the energy of each charge varies over the stored times, relative to its largest kinetic energy.

    ``ratio`` (P,) is q/m. In a static electric field and any magnetic field ``v**2/2 + (q/m) phi`` is constant, so what
    varies is an error of the trace. The potential is linear in each tetrahedron, as the field it was traced in is its
    gradient; a point that no tetrahedron holds is left out."""
    from galerkin.coupling.transfer3d import SourceIndex, locate
    kinetic = 0.5 * np.sum(traced.velocity ** 2, axis=2)
    index, low, high = SourceIndex(mesh), np.full(len(ratio), np.inf), np.full(len(ratio), -np.inf)
    for x, energy in zip(traced.position, kinetic):
        at = locate(mesh, x, index=index)
        held = np.asarray(at.tet) >= 0
        phi = np.sum(np.asarray(at.bary)[held] * potential[mesh.tets[np.asarray(at.tet)[held]]], axis=1)
        total = energy[held] + ratio[held] * phi
        low[held], high[held] = np.minimum(low[held], total), np.maximum(high[held], total)
    largest = kinetic.max(axis=0)
    return np.divide(high - low, largest, out=np.zeros(len(ratio)), where=(largest > 0) & (high > low))


def _steps_across(mesh, traced, steps):
    """The steps per interval with which no step is longer than half the smallest height of a tetrahedron."""
    x = np.asarray(mesh.nodes)[mesh.tets]
    faces = np.stack([np.cross(x[:, b] - x[:, a], x[:, c] - x[:, a]) for a, b, c in ((1, 2, 3), (0, 2, 3), (0, 1, 3),
                                                                                     (0, 1, 2))], axis=1)
    volume = np.abs(np.sum((x[:, 0] - x[:, 1]) * faces[:, 0], axis=1))
    height = float((volume / np.linalg.norm(faces, axis=2).max(axis=1)).min())
    longest = float(np.linalg.norm(traced.velocity, axis=2).max() * np.diff(traced.time).max()) / steps
    return int(np.ceil(steps * longest / (0.5 * height)))


def _check_fineness(doc, p, path, traced, solved, ratio):
    """``W-TRACE-LIMITED`` when a charge's steps are too coarse, with the number of steps that would not be. ``solved``:
    the ``SolvedField`` whose electric field the charges crossed, or None."""
    rotation, change = step_fineness(traced, solved is not None)
    energy = 0.0
    if solved is not None:
        energy = float(energy_variation(solved.mesh, solved.arrays["electric_potential"], traced, ratio).max())
    factor = max(rotation / COARSE_ROTATION, change / COARSE_VELOCITY_CHANGE)
    if factor <= 1 and energy <= COARSE_ENERGY:
        return
    found = [f"one step turns a charge by up to {rotation:.3g} rad about the magnetic field"] * (
        rotation > COARSE_ROTATION)
    found += [f"one step changes a charge's velocity by up to {change:.3g} of its largest speed"] * (
        change > COARSE_VELOCITY_CHANGE)
    found += [f"the energy of a charge varies along its path by up to {energy:.3g} of its largest kinetic energy, as "
              "it does when steps jump over a thin layer of the field"] * (energy > COARSE_ENERGY)
    steps = int(np.ceil(p["steps_per_interval"] * max(factor, 1.0)))
    if energy > COARSE_ENERGY:
        steps = max(steps, _steps_across(solved.mesh, traced, p["steps_per_interval"]), 2 * p["steps_per_interval"])
    intervals = len(traced.time) - 1
    _note(doc, "W-TRACE-LIMITED", f"{path}.steps_per_interval",
          f"{' and '.join(found)}, so the paths may be wrong; give steps_per_interval at least {steps:,} "
          f"(limits {COARSE_ROTATION:g} rad, {COARSE_VELOCITY_CHANGE:g} and {COARSE_ENERGY:g}) and compare with a "
          "finer run, in which a step is shorter than the thinnest layer"
          + (f". That is above {MAXIMUM_STEPS:,} steps in all: shorten study.time" if steps * intervals > MAXIMUM_STEPS
             else ""))


def _constant(p, key):
    return None if p.get(key) is None else tuple(float(v) for v in p[key])


def _trace(doc, p, path, where, mesh, released, tag_of, materials, solved):
    """``(the engine's keyword arguments, its result)`` for the validated document on ``mesh``."""
    from galerkin import QuadraticMesh3D, particle_tracing, ray_tracing
    from galerkin.particle_tracing import ParticleField
    kwargs = {**released, "wall_actions": {tag_of[b]: a for b, a in (p.get("wall_actions") or {}).items()}}
    if p["type"] == RAYS:
        limit = p.get("maximum_path_length")
        kwargs.update(refractive_index=refractive_indices(doc, materials), surface_normals=p["surface_normals"],
                      maximum_path_length=None if limit is None else float(limit))
        return kwargs, _traced(doc, path, where, ray_tracing.trace_rays_3d, mesh, **kwargs)
    kwargs.update(time=np.array(study_times_03(doc), dtype=float), steps_per_interval=p["steps_per_interval"],
                  check_steps=bool(p.get("check_steps")), **{key: _constant(p, key) for key in UNIFORM[p["type"]]})
    if p["type"] == CHARGED:
        if solved.solved is not None:
            kwargs["electric_field"] = ParticleField(solved.solved.electric_field, "element")
        return kwargs, _traced(doc, path, where, particle_tracing.trace_charged_particles_3d, mesh, **kwargs)
    kwargs.update(fluid(doc, materials), drag_law=p["drag_law"])
    if solved.solved is not None:                           # the flow is known at the P2 nodes of the solve's mesh
        kwargs["advection_velocity"] = ParticleField(solved.solved.velocity, "p2_node")
        mesh = QuadraticMesh3D(mesh)
    return kwargs, _traced(doc, path, where, particle_tracing.trace_drag_particles_3d, mesh, **kwargs)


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
    trace_mesh, tag_of = wall_mesh(doc, mesh, built)        # refuses a wall name before a field is solved
    t_mesh = time.perf_counter() - t0
    start = time.perf_counter()
    view = field_document(doc)
    if view is None:
        solved = SolvedField(mesh=mesh)
    elif p["type"] == CHARGED:
        solved = _solve_potential(doc, view, mesh, built)
    else:
        solved = _solve_flow(doc, view, mesh, route, built)
        trace_mesh, tag_of = wall_mesh(doc, mesh, built, solved.mesh)
    materials = t3._region_materials(doc, mesh)
    kwargs, traced = _trace(doc, p, path, lambda k: _point(names, index, k), trace_mesh,
                            {"position": position, **values}, tag_of, materials, solved)
    if p["type"] == CHARGED:
        _check_fineness(doc, p, path, traced, None if view is None else solved,
                        values["particle_charge"] / values["particle_mass"])
    kind = RayTracing3DRunResult if p["type"] == RAYS else ParticleTracing3DRunResult
    result = kind(doc, trace_mesh, route, materials, kwargs, tag_of, names, index, solved, traced,
                  {"mesh": t_mesh, "solve": time.perf_counter() - start})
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
class _Tracing3DRunResult:
    """A tracing result in SI: ``traced`` is the result of galerkin's trace; ``mesh`` is the
    document's mesh, or the one its flow was solved on, with the wall boundaries as face tags; ``solved`` is the field
    solved before it (``SolvedField``)."""
    doc: object
    mesh: object
    route: str
    region_materials: dict
    #: what the engine was given beside the mesh
    solver_arguments: dict
    #: boundary name of wall_actions -> the face tag the engine was given
    tag_of: dict
    #: release names, and the release of every path as an index into them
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

    @property
    def statuses(self) -> tuple:
        return STATUSES[self.physics_type]

    @property
    def boundary_names(self) -> list:
        """The boundaries of the arrival table: the names of wall_actions, then the other face tags."""
        named = set(self.tag_of.values())
        return [*self.tag_of, *sorted(t for t in self.mesh.tagged_faces if t not in named)]

    @property
    def final_status(self) -> np.ndarray:
        """(P,) how each path ended, as an index into ``statuses``."""
        return np.array([self.statuses.index(s) for s in self.traced.status.tolist()], dtype=np.int64)

    @property
    def arrival_boundary(self) -> np.ndarray:
        """(P,) where each path ended, as an index into ``boundary_names``; -1 when it arrived nowhere."""
        code = {self.tag_of.get(b, b): i for i, b in enumerate(self.boundary_names)}
        code[""] = -1
        return np.array([code[t] for t in self.traced.wall_tag.tolist()], dtype=np.int64)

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

    def _mesh_specs(self) -> dict:
        return {"node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
                "tetrahedra": (None, "tetrahedron_connectivity", None),
                "tetrahedron_regions": (None, "tetrahedra", None), **self.solved.specs}

    def _mesh_arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64), **self.solved.arrays}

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


@dataclass
class ParticleTracing3DRunResult(_Tracing3DRunResult):
    """A particle tracing result: ``traced`` is galerkin's ``ParticleTrajectories3DResult``."""

    _what = "particles"

    def _arrival_values(self) -> dict:
        speed = np.linalg.norm(self.traced.velocity[-1], axis=1)
        return {"arrival_time": (self.traced.end_time, "end_time"), "arrival_speed": (speed, "particle_speed")}

    def arrays(self) -> dict:
        r = self.traced
        return {**self._mesh_arrays(), "release_index": self.release_index, "time": r.time,
                "position": r.position, "velocity": r.velocity,
                "final_status": self.final_status, "arrival_boundary": self.arrival_boundary, "end_time": r.end_time,
                "reflection_count": r.reflection_count, "final_tetrahedron": r.final_tetrahedron,
                **({"step_rotation": r.step_resolution, "step_velocity_change": r.step_velocity_change}
                   if self.physics_type == CHARGED else
                   {"steps_per_relaxation_time": r.step_resolution,
                    "particle_reynolds_number": r.maximum_reynolds_number}),
                **({} if r.half_step_change is None else {"half_step_change": r.half_step_change})}

    def _specs(self) -> dict:
        xyz = ["x", "y", "z"]
        return {**self._mesh_specs(), "release_index": (None, "particles", None), "time": ("time", "times", None),
                "position": ("position", "particles", xyz),
                "velocity": ("velocity", "particles", xyz),
                "final_status": (None, "particles", None), "arrival_boundary": (None, "particles", None),
                "end_time": ("end_time", "particles", None), "reflection_count": (None, "particles", None),
                "final_tetrahedron": (None, "particles", None),
                **{key: (key, "particles", None)
                   for key in ("step_rotation", "step_velocity_change", "steps_per_relaxation_time",
                               "particle_reynolds_number")},
                "half_step_change": ("length", "particles", None)}

    _time_axes = {"position": "time", "velocity": "time"}

    def result_lines(self) -> list:
        change = self.traced.half_step_change
        return super().result_lines() + [
            "steps: not checked against half of them (check_steps)" if change is None else
            f"steps: with half of them the paths move by up to {float(change.max()):.3g} m"]

    def _study(self) -> dict:
        p = common.entry(self.doc)[1]
        return {"type": "transient", "time": results_common.tagged_array(self.traced.time.tolist(), "time"),
                "steps_per_interval": int(p["steps_per_interval"])}

    def _uniform(self) -> dict:
        p = common.entry(self.doc)[1]
        return {f"uniform_{key}": results_common.tagged_array(_constant(p, key), key)
                for key in UNIFORM[p["type"]] if p.get(key) is not None}

    def _limits(self) -> dict:
        vo = results_common.value_object
        r = self.traced
        check = {"step_check": "not checked" if r.half_step_change is None else "checked with half the step",
                 "largest_half_step_change": None if r.half_step_change is None else vo(float(r.half_step_change.max()), "length")}
        if self.physics_type == CHARGED:
            return {**check, "step_rotation": vo(float(r.step_resolution.max()), "step_rotation"),
                    "step_velocity_change": vo(float(r.step_velocity_change.max()), "step_velocity_change")}
        given = self.solver_arguments
        return {**check, "drag_law": given["drag_law"], **{key: vo(given[key], key) for key in FLUID_KEYS},
                "steps_per_relaxation_time": vo(float(r.step_resolution.min()), "steps_per_relaxation_time"),
                "particle_reynolds_number": vo(float(r.maximum_reynolds_number.max()), "particle_reynolds_number")}


@dataclass
class RayTracing3DRunResult(_Tracing3DRunResult):
    """A ray tracing result: ``traced`` is galerkin's ``RayPaths3DResult``."""

    _what = "rays"
    _time_axes = {}

    def _arrival_values(self) -> dict:
        return {"optical_path_length": (self.traced.optical_path_length, "optical_path_length")}

    def arrays(self) -> dict:
        r = self.traced
        return {**self._mesh_arrays(), "release_index": self.release_index, "position": r.position,
                "ray_direction": r.ray_direction, "final_status": self.final_status,
                "arrival_boundary": self.arrival_boundary, "path_length": r.path_length,
                "optical_path_length": r.optical_path_length, "refraction_count": r.refraction_count,
                "reflection_count": r.reflection_count, "facet_normal_count": r.facet_normal_count,
                "final_tetrahedron": r.final_tetrahedron, "path_position": r.path_points,
                "path_offsets": r.path_offsets}

    def _specs(self) -> dict:
        xyz = ["x", "y", "z"]
        counts = ("release_index", "final_status", "arrival_boundary", "refraction_count", "reflection_count",
                  "facet_normal_count", "final_tetrahedron")
        return {**self._mesh_specs(), **{key: (None, "rays", None) for key in counts},
                "position": ("position", "rays", xyz), "ray_direction": ("ray_direction", "rays", xyz),
                "path_length": ("path_length", "rays", None),
                "optical_path_length": ("optical_path_length", "rays", None),
                "path_position": ("path_position", "path_vertices", xyz), "path_offsets": (None, "ray_offsets", None)}

    def _study(self) -> dict:
        return {"type": "single"}

    def _uniform(self) -> dict:
        return {}

    def _limits(self) -> dict:
        r = self.traced
        index = {k: results_common.value_object(v, "refractive_index")
                 for k, v in self.solver_arguments["refractive_index"].items()}
        return {"refractive_index_by_region": index, "surface_normals": self.solver_arguments["surface_normals"],
                "refraction_count": int(r.refraction_count.sum()), "reflection_count": int(r.reflection_count.sum()),
                "facet_normal_count": int(r.facet_normal_count.sum())}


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
    if p.get("flow_model") is not None:
        fields.append(f"flow solved as {FLOW_MODELS[p['flow_model']]} from " + ", ".join(
            f"{key} at {b}" for key in FLOW_KEYS[1:] for b in p.get(key) or {}))
    fields += [f"uniform {key} {list(_constant(p, key))} {results_common.value_object(0.0, key)['unit']}"
               for key in UNIFORM[p["type"]] if p.get(key) is not None]
    what = ("charged particles in a 3d component, Boris steps" if p["type"] == CHARGED else
            f"small spheres with {p.get('drag_law')} drag in a 3d component, exponential steps")
    if p["type"] == RAYS:
        what = "rays of geometrical optics in a 3d component"
        used = refractive_indices(doc, {m: m for m in t3._plan(doc, kind=RAYS).regions.values()})
        fields = ["refractive index " + ", ".join(f"{m} {n:g}" for m, n in used.items())]
        limit = p.get("maximum_path_length")
        how = (f"{total} rays in {len(p['releases'])} release(s); {p['surface_normals']} normals; paths up to "
               f"{'100 mesh diagonals' if limit is None else format(limit, 'g') + ' m'}")
        output = "end points and directions, path and optical path lengths (m), arrivals per boundary, count per status"
    else:
        times = study_times_03(doc)
        how = (f"{total} particles in {len(p['releases'])} release(s); {len(times)} output times from {times[0]:g} to "
               f"{times[-1]:g} s, {p['steps_per_interval']} step(s) per interval")
        output = "position (m) and velocity (m/s) at the output times, arrivals per boundary, count per status"
    walls = ", ".join(f"{b} {a}" for b, a in (p.get("wall_actions") or {}).items())
    return "\n".join([
        f"{doc.si['name']} (openphysics 0.3)",
        f"  physics {name}: {p['type']}, {what}",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{shown(doc, 'mesh.element_size')}",
        f"  field: {'; '.join(fields) or 'none (straight paths)'}",
        f"  {how}",
        f"  walls: {walls + '; ' if walls else ''}other exterior faces: escape",
        f"  output: {output}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="tracing3d", types=frozenset(TYPES), precedence=70,
    validate=validate, run=run, summary=summary_text, fresh_output=True,
    result_types=(ParticleTracing3DRunResult, RayTracing3DRunResult),
    stage_refusal="{stage} is not a tracing stage; use run(document) for 3D particle and ray tracing",
    slots=tracing3d_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
