# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.richards2d``: 2D variably saturated flow in soils (the Richards equation), per metre of depth (headless).

A format 0.3 document for ``galerkin.richards``: the study chooses the engine call, ``{"type": "transient", "time":
...}`` ``solve_richards`` (backward Euler) and ``{"type": "single"}`` ``solve_steady_richards`` (Newton). Two
geometry forms, as ``flow.darcy2d`` reads them:

- a rectangle (``mesh.subdivision_count [nx, ny]``, ``galerkin.rectangle_mesh``, sides ``left``, ``right``,
  ``bottom``, ``top``), whose soil is on the physics entry (``soil_model``, ``specific_storage``);
- one version 1 ``2d`` component (regions, voids, ``boundary_tags``, ``mesh.element_size``), whose regions take their
  soil from ``materials.<m>``.

A soil is a ``soil_model`` record: ``van_genuchten_mualem`` or ``exponential_gardner`` with the engine's registry-named
parameters. ``gravity_direction`` is required (a unit vector, or [0, 0]). Boundaries: ``prescribed_pressure_head``,
``inward_volumetric_flux`` and ``rainfall_rate`` ({name: value}; a constant or, transient, a time table),
``free_drainage`` and ``seepage_face`` (lists); each name takes one condition and an untagged edge carries no flow
(``I-DEFAULT-BOUNDARY``). Rain R is a rate along gravity per horizontal area: it enters an edge of outward normal n as
R max(0, -g.n). A time table of a flux or of rain is a ``TableFlux`` with the exact integral the engine takes as each
step's flux (its mean over the step); a head table is read at the end of each step. The engine has no ponding: an
infiltration that raises the head above 10 x head_tolerance on upward-facing edges is warned
(``W-RICHARDS-PONDING``; the flux is still forced in, so the head there is not physical), the engine's warning at the
document's path. Front resolution is not judged: a run that takes water into unsaturated soil says so in its summary
text (FRONT_NOTE) and, without ``resolution_check``, with ``I-RICHARDS-FRONT-NOT-JUDGED`` at the physics entry. Rain
on an edge along gravity is zero (``I-RICHARDS-RAIN-SIDEWAYS`` at the name). Steps the engine halves are reported
(``I-RICHARDS-SUBSTEPS``). A solve that does not converge is ``E-DOMAIN`` at the physics entry; any other engine
refusal ``E-CONTRACT``. ``atmospheric_boundary`` ({name: {rainfall_rate, potential_outward_volumetric_flux,
critical_pressure_head, ponding_pressure_head}}) gives the engine's switching atmospheric condition with rain per
horizontal area projected onto each edge, as the top-level rainfall_rate is, minus the evaporation potential per area of
the surface, and ``water_level_elevation`` ({name: m}) a free
water surface along -gravity_direction from the coordinate origin (held below, seepage above); a name held at a limit
is ``I-RICHARDS-ATMOSPHERIC-LIMIT``, or ``W-RICHARDS-RUNOFF-NOT-JUDGED`` where it ran off and resolution_check is off
(post hoc, review: the runoff is too low on a mesh coarse at the surface). Post hoc (review): a table that a step sees only in part is
``W-RICHARDS-STEP-PEAK`` or ``W-RICHARDS-SIGN-CHANGE`` before the solve, a level that starts away from the initial state
``I-RICHARDS-LEVEL-START``, and an evaporation held at its critical head on thick surface elements
``W-RICHARDS-EVAPORATION-RESOLUTION`` (else ``I-``, with the measured estimate).
See docs/packages/simcase/richards2d.md.
"""

from __future__ import annotations

import functools
import inspect
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from . import richards2d_solute
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

KIND_NAME = "richards2d"
TYPE = "flow.richards2d"
RESULT_FORMAT = f"{TYPE}-result-v1"
FIELD_LAYOUTS = {"transient": f"{TYPE}-p1-v1", "single": f"{TYPE}-steady-p1-v1"}
SIDES = ("left", "right", "bottom", "top")
MAXIMUM_TIMES = 20001
MAX_TRIANGLES = 400_000
#: the estimated size of the fields a run holds, 8 (S+1)(3N + 2M) + (S+1) N bytes, is refused above this
MAXIMUM_FIELD_BYTES = 2 * 1024 ** 3
#: the engine's rule for gravity_direction: unit length to this tolerance, or exactly zero
GRAVITY_UNIT_TOLERANCE = 1e-12
#: an edge faces along (> this) or against (< -this) gravity: the engine's _DRAINAGE_FACING_UP
FACING = 1e-12
#: the engine's documented value of head_tolerance=None (m); used for the ponding threshold only
ENGINE_HEAD_TOLERANCE = 1e-8
#: W-RICHARDS-PONDING fires above this multiple of head_tolerance (galerkin.richards' rule, 14.4 and 14.9)
PONDING_FACTOR = 10.0
#: the summary's sentence on a run that takes water into unsaturated soil (the engine's amendment 3, 15.10: no
#: single-run measure judged the front's resolution reliably, so none is applied)
#: W-RICHARDS-RESOLUTION fires above this relative change of the infiltrated amount on the refined run (amendment 4:
#: stated, not tuned; with first-order convergence the coarse run's error is about twice the change)
RESOLUTION_CHANGE_LIMIT = 0.05
#: what the change means (review 5, post hoc): on the registered loam columns it was 0.38 to 0.51 of the true error
RESOLUTION_ERROR_NOTE = "the run on this mesh may be off by about 2 to 3 times this change"
#: post hoc (review, R1): the runoff of an atmospheric name is compared relative to the larger of the refined runoff and
#: this share of the name's rain, so that a runoff that is a small part of the rain does not warn on noise
RUNOFF_RAIN_SHARE = 0.05
RUNOFF_NOTE = ("on a mesh coarse at the surface the runoff comes out too low and the water balance does not reveal it "
               "(measured, post hoc: 1 m columns of clay loam, sandy loam and loam under 15 to 90 mm/h, free drainage, "
               "against a one-dimensional finite-volume reference: 51 to 66 % low with 0.1 m surface elements, 28 to "
               "36 % with 0.05 m, 13 to 17 % with 0.025 m, 6 to 7 % with 0.0125 m and 2 to 3 % with 0.00625 m); make "
               "the surface elements smaller (element_size, or subdivision_count across the surface) or set "
               "resolution_check: true, which compares the runoff on the mesh refined once")
FRONT_NOTE = ("front resolution not judged: water enters unsaturated soil in this run, and the infiltrated amount on a "
              "mesh too coarse across the wetting front can be tens of percent too high, and the water "
              "balance does not reveal this error (it closes to 4e-15 in a run 43 % too high); compare with the same "
              "document on a mesh refined across the front, with the time steps halved, or set resolution_check")
#: a run whose water all comes from given fluxes or rain (160 columns of five soils, elements of 0.04 to 0.6 of the depth)
FRONT_FLUX_NOTE = ("front resolution not judged: the given flux fixes how much water enters unsaturated soil, and a coarse mesh "
                   "changes where it is: on 160 columns with elements of 0.04 to 0.6 of the wet depth that depth was off "
                   "by at most 5 %, but the depth at which the pressure head is halfway by up to 56 %; read the front from the "
                   "water content, or compare with a mesh refined once across it")
#: rain on an edge whose normal is perpendicular to gravity (|g_hat . n| at most this) is zero
SIDEWAYS = 1e-12
#: W-RICHARDS-STEP-PEAK (registered after the re-check, before the code): a rate table whose part above the soil's
#: saturated conductivity that the steps' means hide is above this share of the table's (projected) total
STEP_HIDDEN_SHARE = 0.01
#: W-RICHARDS-STEP-PEAK for a level or head table (read at the end of each step): a value inside a step beyond the
#: two end values by more than this fraction of the table's range
STEP_LEVEL_FRACTION = 0.1
#: the most table times W-RICHARDS-STEP-PEAK lists as study times to add
STEP_PEAK_KNOTS = 12
#: W-RICHARDS-EVAPORATION-RESOLUTION (post hoc, review) above this estimated relative excess of the evaporated amount
#: of a name held at its critical head; I-RICHARDS-EVAPORATION-RESOLUTION with the estimate below it
EVAPORATION_EXCESS_LIMIT = 0.10
#: the measured rule (post hoc, review; the table of docs/packages/simcase/richards2d.md): each time a surface node
#: dries to its critical head, the run evaporates about (top element height) x (its wettest water content since the
#: last time minus the water content at the critical head) per length too much, first order in the height; on 256
#: one-dimensional cases (four soils, top elements 0.01 to 0.1 m) the true excess was this range of times the
#: estimate; the warning takes the upper end
EVAPORATION_RULE_RANGE = (0.0, 1.76)
#: soil_model.type -> (engine class name, required parameters, optional parameters)
SOIL_LAWS = {
    "van_genuchten_mualem": ("VanGenuchtenMualem",
                             ("residual_water_content", "saturated_water_content", "van_genuchten_alpha",
                              "van_genuchten_exponent", "saturated_hydraulic_conductivity"), ("pore_connectivity", "air_entry_head")),
    "exponential_gardner": ("ExponentialGardner",
                            ("residual_water_content", "saturated_water_content", "gardner_alpha",
                             "saturated_hydraulic_conductivity"), ())}
#: every soil parameter and its value forms
SOIL_PARAMETERS = {"residual_water_content": ("BD", "AV"), "saturated_water_content": ("BD", "AV"),
                   "van_genuchten_alpha": ("QS", "AV"), "van_genuchten_exponent": ("BD", "AV"),
                   "pore_connectivity": ("BD", "AV"), "gardner_alpha": ("QS", "AV"),
                   "saturated_hydraulic_conductivity": ("QS", "AV"), "air_entry_head": ("QS", "AV")}
MAP_KEYS = ("prescribed_pressure_head", "inward_volumetric_flux", "rainfall_rate")
LIST_KEYS = ("free_drainage", "seepage_face")
#: the atmospheric boundary and the water level (the engine's atmospheric registration, section 4 and amendment 1)
ATMOSPHERIC_KEY, LEVEL_KEY = "atmospheric_boundary", "water_level_elevation"
#: the keys of an atmospheric_boundary entry: the rain (per horizontal area, projected; post hoc, review) and the
#: evaporation potential (per area of the surface), and the two limits
ATMOSPHERIC_RATES = ("rainfall_rate", "potential_outward_volumetric_flux")
ATMOSPHERIC_LIMITS = ("critical_pressure_head", "ponding_pressure_head")
BOUNDARY_KEYS = MAP_KEYS + LIST_KEYS + (ATMOSPHERIC_KEY, LEVEL_KEY)
TRANSIENT_OPTIONS = ("nonlinear_solver", "head_tolerance", "residual_tolerance", "iteration_limit", "step_halvings",
                     "seepage_passes")
STEADY_OPTIONS = ("head_tolerance", "residual_tolerance", "iteration_limit", "continuation_steps", "seepage_passes")
#: the count options and their smallest values (the engine's)
COUNT_OPTIONS = {"iteration_limit": 1, "step_halvings": 0, "seepage_passes": 1, "continuation_steps": 1}
NO_FLOW = ("has no condition: it carries no flow (an impermeable boundary or a water divide); name it in a boundary "
           "key to give it one")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _note(doc, code, path, text):
    """Add the warning once per (code, path); acknowledged when the physics entry's ``accept`` names its code."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    found = Diagnostic(code, path, text)
    reason = None
    for entry in (doc.data.get("physics") or {}).values():
        if isinstance(entry, dict) and entry.get("type") == TYPE and isinstance(entry.get("accept"), dict):
            reason = entry["accept"].get(code)
    if reason is not None:
        found = acknowledge(found, reason)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- slots

def _value_slots(pattern, quantity):
    """A boundary value: a constant, or a time table (a steady study refuses tables)."""
    return [{"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", "OBJECT"]},
            {"pattern": f"{pattern}.waveform", "kind": "enum", "values": ["table"], "required": True},
            {"pattern": f"{pattern}.time", "kind": "quantity", "quantity": "time", "forms": ["TA"], "required": True},
            {"pattern": f"{pattern}.values", "kind": "quantity", "quantity": quantity, "forms": ["TA"],
             "required": True}]


def soil_slots(prefix):
    """``<prefix>.soil_model``: the law (required) and every parameter of both laws (the kind refuses the other law's
    parameters, E-UNREAD, and asks for a missing one of the law, E-PROPERTY-MISSING)."""
    m = f"{prefix}.soil_model"
    out = [{"pattern": m, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{m}.type", "kind": "enum", "values": list(SOIL_LAWS), "required": True}]
    out += [{"pattern": f"{m}.{key}", "kind": "material_property", "quantity": key, "forms": list(forms)}
            for key, forms in SOIL_PARAMETERS.items()]
    out.append({"pattern": f"{prefix}.specific_storage", "kind": "material_property", "quantity": "specific_storage",
                "forms": ["QS", "AV"]})
    return out


def richards_slots():
    """The physics slots of ``flow.richards2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def index(key):
        return {"pattern": f"{p}.{key}", "kind": "index"}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           *soil_slots(p),
           {"pattern": f"{p}.gravity_direction", "kind": "quantity", "quantity": "gravity_direction", "forms": ["SL"],
            "required": True}]
    for key, quantity in (("prescribed_pressure_head", "prescribed_pressure_head"),
                          ("inward_volumetric_flux", "inward_volumetric_flux"), ("rainfall_rate", "rainfall_rate")):
        out += [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"]},
                *_value_slots(f"{p}.{key}.*", quantity)]
    for key in LIST_KEYS:
        out += [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"]},
                {"pattern": f"{p}.{key}[]", "kind": "string"}]
    a = f"{p}.{ATMOSPHERIC_KEY}.*"
    out += [{"pattern": f"{p}.{ATMOSPHERIC_KEY}", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": a, "kind": "structural", "forms": ["OBJECT"]},
            *_value_slots(f"{a}.rainfall_rate", "rainfall_rate"),
            *_value_slots(f"{a}.potential_outward_volumetric_flux", "potential_outward_volumetric_flux"),
            {"pattern": f"{a}.critical_pressure_head", "kind": "quantity", "quantity": "critical_pressure_head",
             "forms": ["QS", "AV"]},
            {"pattern": f"{a}.ponding_pressure_head", "kind": "quantity", "quantity": "ponding_pressure_head",
             "forms": ["QS", "AV"]},
            refused(f"{ATMOSPHERIC_KEY}.*.evaporation_rate", "write potential_outward_volumetric_flux (the potential "
                    "evaporation, >= 0, per area of the surface, such as \"0.3 mm/h\")", "E-KEY-UNKNOWN"),
            refused(f"{ATMOSPHERIC_KEY}.*.potential_evaporation_rate", "write potential_outward_volumetric_flux (the "
                    "potential evaporation, >= 0, per area of the surface, such as \"0.3 mm/h\")",
                    "E-KEY-UNKNOWN"),
            refused(f"{ATMOSPHERIC_KEY}.*.ponding_depth", "write ponding_pressure_head (m, 0 to 0.1 m): a head limit "
                    "of the surface; water above the surface is not stored", "E-KEY-UNKNOWN"),
            refused(f"{ATMOSPHERIC_KEY}.*.runoff", "runoff is a result (runoff_volumetric_flow_rate_per_depth in the "
                    "summary), not an input", "E-KEY-UNKNOWN"),
            {"pattern": f"{p}.{LEVEL_KEY}", "kind": "structural", "forms": ["OBJECT"]},
            *_value_slots(f"{p}.{LEVEL_KEY}.*", "water_level_elevation"),
            refused("water_level", "write water_level_elevation: the elevation of the free water surface along "
                    "-gravity_direction from the coordinate origin, m, negative below it", "E-KEY-UNKNOWN"),
            refused("water_level_height", "write water_level_elevation: a water level is a signed elevation along "
                    "-gravity_direction from the coordinate origin (m, negative below it), not a height",
                    "E-KEY-UNKNOWN")]
    out += [{"pattern": f"{p}.initial_pressure_head", "kind": "quantity", "quantity": "initial_pressure_head",
             "forms": ["QS", "AV"]},
            {"pattern": f"{p}.initial_water_table", "kind": "quantity", "quantity": "position", "forms": ["SL"]},
            {"pattern": f"{p}.nonlinear_solver", "kind": "enum", "values": ["picard", "newton"]},
            {"pattern": f"{p}.resolution_check", "kind": "bool"},
            {"pattern": f"{p}.step_check", "kind": "bool"},
            {"pattern": f"{p}.head_tolerance", "kind": "quantity", "quantity": "head_tolerance", "forms": ["QS", "AV"]},
            {"pattern": f"{p}.residual_tolerance", "kind": "quantity", "quantity": "residual_tolerance",
             "forms": ["BD", "AV"]},
            index("iteration_limit"), index("step_halvings"), index("seepage_passes"), index("continuation_steps"),
            refused("gravitational_acceleration", "a pressure-head document takes gravity_direction, a unit vector; the "
                                                  "magnitude of g does not enter the head form", "E-KEY-UNKNOWN"),
            refused("rain", "write rainfall_rate (a rate along gravity per horizontal area, such as \"10 mm/h\")",
                    "E-KEY-UNKNOWN"),
            refused("outward_volumetric_flux", "inputs are inward_: write inward_volumetric_flux (positive into the "
                                               "body)", "E-KEY-UNKNOWN"),
            refused("prescribed_pore_pressure", "a Richards document is in pressure head: write "
                                                "prescribed_pressure_head, m", "E-KEY-UNKNOWN"),
            refused("prescribed_pressure", "a Richards document is in pressure head: write prescribed_pressure_head, m",
                    "E-KEY-UNKNOWN"),
            refused("initial_pore_pressure", "a Richards document is in pressure head: write initial_pressure_head, m, "
                                             "or initial_water_table", "E-KEY-UNKNOWN"),
            refused("element_order", f"{TYPE} is P1 only (row-sum lumping of P2 triangles gives zero vertex masses, "
                                     "and the monotonicity of the lumped scheme is a P1 property)"),
            refused("time_integration", f"{TYPE} takes backward Euler only (steps are halved on failure and seepage "
                                        "switches per step)"),
            refused("mass", "documents use lumped storage, the engine's monotone default; consistent mass is for the "
                            "engine's saturated-limit checks"),
            refused("fluid_source_density", "the engine has no source term (no root uptake or wells)")]
    out += soil_slots("materials.*")
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["soil_model", "specific_storage"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of Richards documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of Richards documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of Richards documents (headless)"}]
    out += richards2d_solute.slots(p)
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    if isinstance(g, dict) and "components" in g:
        comps = g.get("components")
        if not isinstance(comps, dict) or len(comps) != 1:
            return ("geometry", f"a {TYPE} document takes one version 1 component of dimension 2d, or a rectangle")
        (cname, comp), = comps.items()
        if not isinstance(comp, dict) or comp.get("dimension") != "2d":
            return (f"geometry.components.{cname}.dimension", f"a {TYPE} document takes a 2d component (planar flow "
                    "per metre of depth; axisymmetric and 3D forms are not part of this release)")
    return None


# ----------------------------------------------------------------------------- tables

def _check_value(spec, where):
    """A constant (finite) or a time table: at least two points, one number per time, strictly increasing times."""
    if not isinstance(spec, dict):
        if not np.isfinite(float(spec)):
            _refuse(f"{where}: the value is finite", where, "E-DOMAIN")
        return
    extra = sorted(set(spec) - {"waveform", "time", "values"})
    if extra:
        _refuse(f"{where}.{extra[0]}: a table takes waveform, time and values", f"{where}.{extra[0]}",
                "E-KEY-UNKNOWN")
    t, v = list(spec["time"]), list(spec["values"])
    if any(isinstance(x, (list, tuple)) for x in v):
        _refuse(f"{where}.values: one number per time", f"{where}.values", "E-VALUE-FORM")
    if len(t) < 2 or len(t) != len(v):
        _refuse(f"{where}.values: a table gives at least two points and one value per time ({len(t)} times, "
                f"{len(v)} values)", f"{where}.values", "E-VALUE-FORM")
    if any(not (b > a) for a, b in zip(t, t[1:])):
        _refuse(f"{where}.time: the table's times increase strictly", f"{where}.time", "E-DOMAIN")


def _table(spec):
    """``(times, values)`` of a table in SI, as float arrays."""
    return np.asarray(spec["time"], dtype=float), np.asarray(spec["values"], dtype=float)


def head_value(spec):
    """A prescribed head as the engine takes it: a float, or the two-parameter callback (points, t) of a table
    (the engine reads a one-parameter callback as (points))."""
    if not isinstance(spec, dict):
        return float(spec)
    times, values = _table(spec)

    def head(points, t):
        return np.full(len(points), float(np.interp(float(t), times, values)))
    return head


class TableFlux:
    """A piecewise-linear time table of an inward flux, held at both ends, times a factor per edge (1, or the rain
    projection max(0, -g.n)): ``(points, normals, t)`` gives the value at t and ``integral(points, normals, t0, t1)``
    its exact integral over [t0, t1], which galerkin.richards takes as the step's flux (amendment 2, 14.2)."""

    def __init__(self, times, values, gravity=None):
        self.times = np.asarray(times, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self.gravity = None if gravity is None else (float(gravity[0]), float(gravity[1]))

    def factor(self, points, normals):
        if self.gravity is None:
            return np.ones(len(points))
        return rain_factor(normals, self.gravity)

    def table_integral(self, t0, t1) -> float:
        """The exact integral of the table over [t0, t1]: the trapezoid rule on t0, the table's times between and t1
        (exact for a piecewise-linear function whose kinks are those times)."""
        t0, t1 = float(t0), float(t1)
        inner = self.times[(self.times > t0) & (self.times < t1)]
        knots = np.concatenate([[t0], inner, [t1]])
        f = np.interp(knots, self.times, self.values)
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(knots)))

    def __call__(self, points, normals, t):
        return float(np.interp(float(t), self.times, self.values)) * self.factor(points, normals)

    def integral(self, points, normals, t0, t1):
        return self.table_integral(t0, t1) * self.factor(points, normals)


def rain_factor(normals, gravity):
    """max(0, -g.n) per edge normal, the dot product element by element: R times it is the flux rain R (along g, per
    horizontal area) puts through an edge of outward normal n."""
    gx, gy = gravity
    n = np.asarray(normals, dtype=float)
    return np.maximum(-(n[:, 0] * gx + n[:, 1] * gy), 0.0)


def flux_value(spec):
    """An inward flux as the engine takes it: a float, or a ``TableFlux`` with its exact integral."""
    if not isinstance(spec, dict):
        return float(spec)
    return TableFlux(*_table(spec))


class AtmosphericPotential:
    """The potential of an atmospheric_boundary entry, ``R(t) max(0, -g.n) - E(t)`` per unit length of the boundary:
    rain per horizontal area, projected onto each edge as the top-level rainfall_rate is, and the evaporation potential
    per area of the surface, not projected (post hoc, review: one key, one meaning). Each part is a constant or a time
    table (held at both ends): ``(points, normals, t)`` gives its value and ``integral(points, normals, t0, t1)`` its
    exact integral, which galerkin.richards takes as each step's potential (14.2)."""

    def __init__(self, rain, evaporation, gravity):
        self.parts = [(1.0, rain), (-1.0, evaporation)]
        self.gravity = (float(gravity[0]), float(gravity[1]))

    @staticmethod
    def _part_integral(spec, t0, t1):
        if isinstance(spec, TableFlux):
            return spec.table_integral(t0, t1)
        return float(spec) * (float(t1) - float(t0))

    def table_integral(self, t0, t1) -> float:
        return math.fsum(sign * self._part_integral(spec, t0, t1) for sign, spec in self.parts)

    @staticmethod
    def _part_value(spec, t) -> float:
        return float(np.interp(float(t), spec.times, spec.values)) if isinstance(spec, TableFlux) else float(spec)

    def value(self, t, factor=1.0) -> float:
        """R(t) factor - E(t): the potential on an edge whose rain projection is ``factor``."""
        (_s, rain), (_e, evaporation) = self.parts
        return math.fsum((factor * self._part_value(rain, t), -self._part_value(evaporation, t)))

    def knots(self):
        """The times of the tables (where R - E may change slope)."""
        return sorted({float(x) for _sign, spec in self.parts if isinstance(spec, TableFlux) for x in spec.times})

    def __call__(self, points, normals, t):
        (_s, rain), (_e, evaporation) = self.parts
        return (self._part_value(rain, t) * rain_factor(normals, self.gravity)
                - np.full(len(points), self._part_value(evaporation, t)))

    def integral(self, points, normals, t0, t1):
        (_s, rain), (_e, evaporation) = self.parts
        return (self._part_integral(rain, t0, t1) * rain_factor(normals, self.gravity)
                - np.full(len(points), self._part_integral(evaporation, t0, t1)))


def atmospheric_potential(entry, gravity):
    """An entry's potential as the engine takes it: rain projected by max(0, -g.n) minus the evaporation potential;
    a callback (points, normals) when both are constant (taken as it is, steady or transient), else an
    AtmosphericPotential with its exact integral."""
    rain, evaporation = entry.get("rainfall_rate", 0.0), entry.get("potential_outward_volumetric_flux", 0.0)
    if not isinstance(rain, dict) and not isinstance(evaporation, dict):
        r, e = float(rain), float(evaporation)
        return lambda points, normals: r * rain_factor(normals, gravity) - np.full(len(points), e)
    return AtmosphericPotential(flux_value(rain), flux_value(evaporation), gravity)


def sign_change_steps(potential, times, factors=(1.0,)):
    """The steps (1-based) with a table time strictly inside them over which the table potential R f - E takes both
    signs, on an edge of any of the rain projections ``factors`` of the name (a step without a table time inside
    sees one straight piece of the table, which a study time at a table time cannot split)."""
    if not isinstance(potential, AtmosphericPotential):
        return []
    knots = potential.knots()
    out = []
    for k in range(1, len(times)):
        t0, t1 = float(times[k - 1]), float(times[k])
        inner = [x for x in knots if t0 < x < t1]
        if not inner:
            continue
        instants = [t0, *inner, t1]
        for f in factors:
            values = [potential.value(t, f) for t in instants]
            if any(v > 0 for v in values) and any(v < 0 for v in values):
                out.append(k)
                break
    return out


def level_value(spec):
    """A water level as the engine takes it: a float, or the callback (t) of a table read at the end of each step."""
    if not isinstance(spec, dict):
        return float(spec)
    times, values = _table(spec)

    def level(t):
        return float(np.interp(float(t), times, values))
    return level


def rain_value(spec, gravity):
    """Rain R (m/s along gravity, per horizontal area) as an inward flux R max(0, -g.n): a constant as the callback
    (points, normals) (no time, so the engine takes it as it is, steady or transient), a table as a ``TableFlux``."""
    if not isinstance(spec, dict):
        rate = float(spec)
        return lambda points, normals: rate * rain_factor(normals, gravity)
    return TableFlux(*_table(spec), gravity=gravity)


# ----------------------------------------------------------------------------- the document

def _entry(doc):
    return common.entry(doc)


def is_rectangle(doc) -> bool:
    """A rectangle document: the flat block, or a homogeneous version 1 2d component compiled to it."""
    return doc.geometry_flat is not None or not doc.is_version_1


def is_steady(doc) -> bool:
    return (doc.si.get("study") or {}).get("type") == "single"


def _depth(doc):
    """A depth other than null is refused: every integrated output is per metre of depth."""
    if is_rectangle(doc):
        from .steady_boundary_contract import rect_geometry_03
        base, _flat, depth = rect_geometry_03(doc)
        where = f"{base}.depth"
    else:
        cname = doc.component.name
        depth = (doc.si["geometry"]["components"][cname] or {}).get("depth")
        where = f"geometry.components.{cname}.depth"
    if depth is not None:
        _refuse(f"{where}: a {TYPE} document reports every integrated output per metre of depth; write \"depth\": "
                "null (a depth the summary ignored would be read as a total)", where)


def _rectangle(doc):
    from .steady_boundary_contract import rect_geometry_03
    base, flat, _depth = rect_geometry_03(doc)
    dom = flat["domain"]
    extra = sorted(set(dom) - {"xmin", "xmax", "ymin", "ymax"})
    if extra:
        _refuse(f"{base}.domain: unsupported keys {extra}; a {TYPE} rectangle is 2D", f"{base}.domain")
    for axis in "xy":
        if not doc.pm(f"{base}.domain.{axis}min") < doc.pm(f"{base}.domain.{axis}max"):
            _refuse(f"{base}.domain.{axis} extent: expected a positive extent (xmin < xmax, ymin < ymax)",
                    f"{base}.domain.{axis}max")
    mesh = doc.si.get("mesh") or {}
    if "subdivision_count" not in mesh:
        _refuse(f"mesh.subdivision_count: a {TYPE} rectangle needs [nx, ny] (regions take a version 1 component with "
                "mesh.element_size)", "mesh.subdivision_count", "E-KEY-MISSING")
    extra = sorted(set(doc.data.get("mesh") or {}) - {"subdivision_count"})
    if extra:
        _refuse(f"mesh: a {TYPE} rectangle takes subdivision_count only, got {extra}", f"mesh.{extra[0]}",
                "E-KEY-UNKNOWN")
    counts = mesh["subdivision_count"]
    if len(counts) != 2 or min(int(c) for c in counts) < 1:
        _refuse("mesh.subdivision_count: expected [nx, ny], each at least 1", "mesh.subdivision_count", "E-DOMAIN")
    if 2 * int(counts[0]) * int(counts[1]) > MAX_TRIANGLES:
        _refuse(f"mesh.subdivision_count: at most {MAX_TRIANGLES} triangles supported", "mesh.subdivision_count",
                "E-DOMAIN")
    if doc.data.get("materials"):
        _refuse(f"materials: a {TYPE} rectangle gives its soil on the physics entry (soil_model); regions take a "
                "version 1 component with materials", "materials")


def _soil(model, where):
    """A soil_model record: the parameters of its law, none of the other's, and theta_r < theta_s."""
    law = model["type"]
    _cls, required, optional = SOIL_LAWS[law]
    for key in model:
        if key != "type" and key not in required and key not in optional:
            other = next(name for name, (_c, req, opt) in SOIL_LAWS.items() if key in req or key in opt)
            _refuse(f"{key} is a parameter of the {other} law; a {law} soil does not read it", f"{where}.{key}",
                    "E-UNREAD")
    for key in required:
        if key not in model:
            _refuse(f"a {law} soil needs {key}", f"{where}.{key}", "E-PROPERTY-MISSING")
    if "air_entry_head" in model and float(model["air_entry_head"]) < -0.1:
        _refuse(f"air_entry_head {float(model['air_entry_head']):g} m is below -0.1 m: larger air-entry heads make a "
                "different soil model, not a regularisation of this one", f"{where}.air_entry_head", "E-DOMAIN")
    if not float(model["residual_water_content"]) < float(model["saturated_water_content"]):
        _refuse(f"residual_water_content ({float(model['residual_water_content']):g}) must be below "
                f"saturated_water_content ({float(model['saturated_water_content']):g})",
                f"{where}.residual_water_content", "E-DOMAIN")


def _validate_regions(doc, p, path):
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    for key in ("soil_model", "specific_storage"):
        if key in p:
            _refuse(f"{path}.{key}: a region document gives {key} in materials.<m>", f"{path}.{key}")
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {TYPE} needs a background material (the soil); an impermeable body is a "
                "void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname not in materials:
            _refuse(f"{where}: material {mname!r} is not a name of materials", "materials", "E-MATERIAL-UNKNOWN")
        record = materials[mname]
        if "soil_model" not in record:
            _refuse(f"material {mname!r} gives no soil_model; {TYPE} needs one", f"materials.{mname}.soil_model",
                    "E-PROPERTY-MISSING")
        _soil(record["soil_model"], f"materials.{mname}.soil_model")
    return h


def _gravity(p, path):
    g = p["gravity_direction"]
    at = f"{path}.gravity_direction"
    if not isinstance(g, (list, tuple)) or len(g) != 2:
        _refuse("gravity_direction is two numbers [g_x, g_y], such as [0, -1] when y is up", at, "E-VALUE-FORM")
    gx, gy = float(g[0]), float(g[1])
    norm = math.hypot(gx, gy)
    if norm != 0 and abs(norm - 1.0) > GRAVITY_UNIT_TOLERANCE:
        _refuse(f"gravity_direction [{gx:g}, {gy:g}] has length {norm:.17g}; give a unit vector (to "
                f"{GRAVITY_UNIT_TOLERANCE:g}) or [0, 0] for no gravity", at, "E-DOMAIN")
    return gx, gy


def _study(doc):
    """True for a steady study; checks the transient times."""
    study = doc.si.get("study")
    if not isinstance(study, dict) or "type" not in study:
        _refuse(f'study: {TYPE} takes {{"type": "single"}} (steady) or {{"type": "transient", "time": ...}}', "study",
                "E-KEY-MISSING")
    if study["type"] == "single":
        if study != {"type": "single"}:
            _refuse(f'study: a steady {TYPE} study is {{"type": "single"}}', "study")
        return True
    if study["type"] != "transient":
        _refuse(f'study: {TYPE} takes {{"type": "single"}} (steady) or {{"type": "transient", "time": ...}}',
                "study.type")
    from .transient_thermal_contract import study_times_03
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {TYPE} takes at most {MAXIMUM_TIMES}", "study.time", "E-DOMAIN")
    return False


def _boundaries(p, path, allowed, interior, steady):
    """``{name: key}`` of the boundary keys, checked: a name of the geometry, one condition per name."""
    owner = {}
    for key in MAP_KEYS:
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, None, what=key, interior=interior)
            if bname in owner:
                _refuse(f"{at}: boundary {bname!r} is also under {owner[bname]}; a boundary takes one condition", at)
            owner[bname] = key
            if isinstance(value, dict) and steady:
                _refuse(f"{at}: a steady study takes constant boundary values; a time table belongs to a transient "
                        "study", at, "E-VALUE-FORM")
            _check_value(value, at)
    for key in LIST_KEYS:
        for i, bname in enumerate(p.get(key) or []):
            at = f"{path}.{key}[{i}]"
            common.check_boundary_name(bname, at, allowed, None, what=key, interior=interior)
            if bname in owner:
                again = "listed twice" if owner[bname] == key else f"also under {owner[bname]}"
                _refuse(f"{at}: boundary {bname!r} is {again}; a boundary takes one condition", at)
            owner[bname] = key
    for bname, entry in (p.get(ATMOSPHERIC_KEY) or {}).items():
        at = f"{path}.{ATMOSPHERIC_KEY}.{bname}"
        common.check_boundary_name(bname, at, allowed, None, what=ATMOSPHERIC_KEY, interior=interior)
        if bname in owner:
            _refuse(f"{at}: boundary {bname!r} is also under {owner[bname]}; a boundary takes one condition", at)
        owner[bname] = ATMOSPHERIC_KEY
        _atmospheric_entry(entry, at, steady)
    for bname, value in (p.get(LEVEL_KEY) or {}).items():
        at = f"{path}.{LEVEL_KEY}.{bname}"
        common.check_boundary_name(bname, at, allowed, None, what=LEVEL_KEY, interior=interior)
        if bname in owner:
            _refuse(f"{at}: boundary {bname!r} is also under {owner[bname]}; a boundary takes one condition", at)
        owner[bname] = LEVEL_KEY
        if isinstance(value, dict) and steady:
            _refuse(f"{at}: a steady study takes constant boundary values; a time table belongs to a transient "
                    "study", at, "E-VALUE-FORM")
        _check_value(value, at)
    return owner


def _atmospheric_entry(entry, at, steady):
    """R52-R55, R58: an entry gives rain, evaporation or both (each >= 0, a constant or, transient, a table), and its
    limits within the engine's ranges."""
    from galerkin.richards import CRITICAL_PRESSURE_HEAD_MINIMUM, PONDING_PRESSURE_HEAD_MAXIMUM
    if not any(key in entry for key in ATMOSPHERIC_RATES):
        _refuse(f"{at}: an atmospheric_boundary entry gives rainfall_rate, potential_outward_volumetric_flux or both "
                "(an absent rate is 0)", at, "E-KEY-MISSING")
    for key in ATMOSPHERIC_RATES:
        if key not in entry:
            continue
        where, value = f"{at}.{key}", entry[key]
        if isinstance(value, dict) and steady:
            _refuse(f"{where}: a steady study takes constant boundary values; a time table belongs to a transient "
                    "study", where, "E-VALUE-FORM")
        _check_value(value, where)
        values = [float(v) for v in value["values"]] if isinstance(value, dict) else [float(value)]
        if min(values) < 0:
            _refuse(f"{where}: {key} is >= 0 (got {min(values):g} m/s): rain and evaporation are each given as a "
                    "nonnegative rate; the potential is their difference", where, "E-DOMAIN")
    pond = float(entry.get("ponding_pressure_head", 0.0))
    crit = float(entry.get("critical_pressure_head", -150.0))
    if "ponding_pressure_head" in entry and not 0.0 <= pond <= PONDING_PRESSURE_HEAD_MAXIMUM:
        _refuse(f"{at}.ponding_pressure_head: {pond:g} m is outside [0, {PONDING_PRESSURE_HEAD_MAXIMUM:g}] m: it is a "
                "head limit of the surface, not a stored depth (water above the surface is not stored)",
                f"{at}.ponding_pressure_head", "E-DOMAIN")
    if "critical_pressure_head" in entry and not (CRITICAL_PRESSURE_HEAD_MINIMUM <= crit < 0.0 and crit < pond):
        _refuse(f"{at}.critical_pressure_head: {crit:g} m is outside [{CRITICAL_PRESSURE_HEAD_MINIMUM:g}, 0) m or not "
                f"below ponding_pressure_head ({pond:g} m)", f"{at}.critical_pressure_head", "E-DOMAIN")


def _default_boundary_notes(doc, h, owner, name):
    """``I-DEFAULT-BOUNDARY`` for each side or tag no key names (part by part where a selection covers a part)."""
    if h is None:
        unheld = [(side, True) for side in SIDES if side not in owner]
    else:
        from ._unheld_boundaries import unheld_boundaries
        unheld = unheld_boundaries(h, set(owner))
    for side, whole in unheld:
        text = f"boundary {side!r} {NO_FLOW}" if whole else f"a part of boundary {side!r} {NO_FLOW}"
        _note(doc, "I-DEFAULT-BOUNDARY", f"physics.{name}.{side}", text)


def _storage_given(doc, p):
    """``[(path, value)]`` of every specific_storage the document gives (the physics entry or the used materials)."""
    if is_rectangle(doc):
        return [(f"{_entry(doc)[2]}.specific_storage", p["specific_storage"])] if "specific_storage" in p else []
    materials = doc.si.get("materials") or {}
    return [(f"materials.{m}.specific_storage", r["specific_storage"]) for m, r in materials.items()
            if isinstance(r, dict) and "specific_storage" in r]


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'a {TYPE} document reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    _depth(doc)
    if is_rectangle(doc):
        _rectangle(doc)
        if "soil_model" not in p:
            _refuse(f"a {TYPE} rectangle gives its soil on the physics entry: soil_model", f"{path}.soil_model",
                    "E-PROPERTY-MISSING")
        _soil(p["soil_model"], f"{path}.soil_model")
        h, allowed, interior = None, set(SIDES), frozenset()
    else:
        h = _validate_regions(doc, p, path)
        allowed, _axis = common.boundary_choices(h)
        interior = common.interior_selections(h)
    gravity = _gravity(p, path)
    steady = _study(doc)
    owner = _boundaries(p, path, allowed, interior, steady)
    if p.get("rainfall_rate") and gravity == (0.0, 0.0):
        _refuse(f"{path}.rainfall_rate: rain falls along gravity_direction, which is [0, 0] (no direction of fall); "
                "give inward_volumetric_flux instead", f"{path}.rainfall_rate")
    for key, why in ((ATMOSPHERIC_KEY, "ponding and the evaporation limit are pressure heads at a surface, whose "
                      "level needs gravity"), (LEVEL_KEY, "a water level is an elevation along -gravity_direction")):
        if p.get(key) and gravity == (0.0, 0.0):
            _refuse(f"{path}.{key}: gravity_direction is [0, 0]; {why}", f"{path}.{key}")
    initial, table = p.get("initial_pressure_head"), p.get("initial_water_table")
    if initial is not None and table is not None:
        _refuse(f"{path}.initial_pressure_head: give initial_pressure_head or initial_water_table, not both",
                f"{path}.initial_pressure_head")
    if not steady and initial is None and table is None:
        _refuse(f"a transient {TYPE} study needs its initial state: initial_pressure_head (m) or initial_water_table "
                "(a point [x, y] on a hydrostatic water table); no head is assumed", f"{path}.initial_pressure_head",
                "E-KEY-MISSING")
    if table is not None and len(table) != 2:
        _refuse("initial_water_table is a point [x, y] on the water table", f"{path}.initial_water_table",
                "E-VALUE-FORM")
    if steady:
        for key in ("nonlinear_solver", "step_halvings"):
            if key in p:
                _refuse(f"{path}.{key}: a steady solve is Newton with continuation in the boundary data; {key} is a "
                        "key of a transient study", f"{path}.{key}")
        if not (p.get("prescribed_pressure_head") or p.get("seepage_face") or p.get("free_drainage")
                or p.get(ATMOSPHERIC_KEY) or p.get(LEVEL_KEY)):
            _refuse(f"{path}: a steady study needs a prescribed_pressure_head, seepage_face, free_drainage, "
                    "atmospheric_boundary or water_level_elevation name: without one the head has no level", path)
        for at, _value in _storage_given(doc, p):
            _note(doc, "I-UNUSED-PROPERTY", at, "a steady solve has no storage term; specific_storage is checked and "
                                                "not used")
    elif "continuation_steps" in p:
        _refuse(f"{path}.continuation_steps: continuation in the boundary data is a key of a steady study",
                f"{path}.continuation_steps")
    if p.get("step_check"):
        if steady:
            _refuse(f"{path}.step_check: a steady solve has no time step; step_check is a key of a transient study",
                    f"{path}.step_check")
        if richards2d_solute.KEY in p:
            _refuse(f"{path}.step_check: the step check is not offered with a solute block: the transport would need "
                    "its own time-step check, which is not gated; remove the solute block to judge the flow's steps",
                    f"{path}.step_check")
    for key, lower in COUNT_OPTIONS.items():
        if p.get(key) is not None and int(p[key]) < lower:
            _refuse(f"{key}: an integer >= {lower}", f"{path}.{key}", "E-DOMAIN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")
    richards2d_solute.validate(doc, p, path, steady)
    richards2d_solute.notes(doc, p, path, _note)
    if not steady:
        richards2d_solute.check_concentration_tables(doc, p, path, _note, rain_factor)
    _default_boundary_notes(doc, h, owner, name)


# ----------------------------------------------------------------------------- the mesh and its checks

def build_mesh(doc):
    """``(mesh in metres, {region: material} or None, seconds)``: the rectangle grid or the region mesh."""
    if is_rectangle(doc):
        from .mechanics import build_rectangle
        start = time.perf_counter()
        return build_rectangle(doc), None, time.perf_counter() - start
    return common.mesh(doc)


def outward_normals(mesh, tag):
    """(E, 2) outward unit normals of the edges of ``tag``, from the third vertex of each edge's triangle."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    wanted = {(min(a, b), max(a, b)) for a, b in edges.tolist()}
    third = {}
    for t in np.asarray(mesh.triangles, dtype=int).tolist():
        for i in range(3):
            a, b, c = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
            key = (min(a, b), max(a, b))
            if key in wanted:
                third[key] = c
    out = np.empty((len(edges), 2))
    for k, (a, b) in enumerate(edges.tolist()):
        d = nodes[b] - nodes[a]
        n = np.array([d[1], -d[0]]) / math.hypot(d[0], d[1])
        if float(np.dot(n, nodes[third[(min(a, b), max(a, b))]] - nodes[a])) > 0:
            n = -n
        out[k] = n
    return out


def initial_head(doc, mesh):
    """The initial head (or the steady guess) as the engine takes it: a float, an (N,) array on a hydrostatic water
    table h0 = g.(x - p), element by element, or None (a steady document without one: the engine's guess)."""
    _name, p, path = _entry(doc)
    if p.get("initial_pressure_head") is not None:
        return float(p["initial_pressure_head"])
    if p.get("initial_water_table") is None:
        return None
    gx, gy = (float(v) for v in p["gravity_direction"])
    px, py = (float(v) for v in p["initial_water_table"])
    nodes = np.asarray(mesh.nodes, dtype=float)
    return gx * (nodes[:, 0] - px) + gy * (nodes[:, 1] - py)


def _check_levels(p, path, mesh, gx, gy):
    """R59 (amendment 1, 16.8 (8)): a water level is an elevation within the body's height range, the smallest and
    largest node elevation -g_hat . x (inclusive, to the engine's WATER_LEVEL_TOLERANCE); a table's every value."""
    if not p.get(LEVEL_KEY):
        return
    from galerkin.richards import WATER_LEVEL_TOLERANCE
    nodes = np.asarray(mesh.nodes, dtype=float)
    z = -(nodes[:, 0] * gx + nodes[:, 1] * gy)
    low, high = float(z.min()) + 0.0, float(z.max()) + 0.0
    delta = WATER_LEVEL_TOLERANCE * max(high - low, float(np.max(np.abs(nodes))))
    for bname, spec in p[LEVEL_KEY].items():
        at = f"{path}.{LEVEL_KEY}.{bname}"
        values = [float(v) for v in spec["values"]] if isinstance(spec, dict) else [float(spec)]
        outside = [v for v in values if not low - delta <= v <= high + delta]
        if outside:
            _refuse(f"{at}: the water level {outside[0]:g} m is outside the body's height range [{low:.6g}, "
                    f"{high:.6g}] m (the node elevations along -gravity_direction, measured from the coordinate "
                    "origin); a level is an elevation within the body", at, "E-DOMAIN")


def field_bytes(steps, nodes, triangles):
    """The estimated bytes of the fields a run holds: 8 (S+1)(3N + 2M) + (S+1) N."""
    instants = steps + 1
    return 8 * instants * (3 * nodes + 2 * triangles) + instants * nodes


def check_after_meshing(doc, mesh, region_materials=None):
    """What needs the mesh, before the solve: names without edges, rain on an edge facing down, free drainage on an
    edge facing up, a transient start the engine refuses, the size of the fields, and the notes on tables the steps
    see only in part (W-RICHARDS-STEP-PEAK, W-RICHARDS-SIGN-CHANGE) and on a level that starts away from the initial
    state (I-RICHARDS-LEVEL-START)."""
    _name, p, path = _entry(doc)
    for key in MAP_KEYS + (ATMOSPHERIC_KEY, LEVEL_KEY):
        for bname in p.get(key) or {}:
            if bname not in mesh.boundary_edges:
                at = f"{path}.{key}.{bname}"
                _refuse(f"{at}: no mesh edge lies on {bname!r} (a side that borders a void only, or a selection without "
                        "mesh edges)", at, "E-SELECTION-UNKNOWN")
    for key in LIST_KEYS:
        for i, bname in enumerate(p.get(key) or []):
            if bname not in mesh.boundary_edges:
                at = f"{path}.{key}[{i}]"
                _refuse(f"{at}: no mesh edge lies on {bname!r} (a side that borders a void only, or a selection without "
                        "mesh edges)", at, "E-SELECTION-UNKNOWN")
    from ._shared_boundaries import refuse_contradictions
    refuse_contradictions(mesh.boundary_edges.__getitem__, p.get("prescribed_pressure_head") or {},
                          f"{path}.prescribed_pressure_head")
    gx, gy = (float(v) for v in p["gravity_direction"])
    tolerance = ENGINE_HEAD_TOLERANCE if p.get("head_tolerance") is None else float(p["head_tolerance"])
    for bname in p.get("prescribed_pressure_head") or {}:
        # amendment 3 (15.4): one head over a side that is not level is not a pool (a pool holds h = z_w - z)
        nodes = np.asarray(mesh.nodes, dtype=float)[np.unique(np.asarray(mesh.boundary_edges[bname], dtype=int))]
        depth = gx * nodes[:, 0] + gy * nodes[:, 1]
        span = float(depth.max() - depth.min()) if len(depth) else 0.0
        if span > PONDING_FACTOR * tolerance:
            _note(doc, "W-RICHARDS-HEAD-NOT-LEVEL", f"{path}.prescribed_pressure_head.{bname}",
                  f"one pressure head is held along {bname!r}, whose height spans {span:.4g} m: water standing "
                  f"against that side would hold h = z_w - z, which varies by {span:.4g} m along it, so this is not a "
                  "pool or a water table; split the side into level parts, or give a head that is right for the "
                  "condition meant (a water-level form is not offered yet)")
    rain_names = [(bname, f"{path}.rainfall_rate.{bname}") for bname in p.get("rainfall_rate") or {}]
    rain_names += [(bname, f"{path}.{ATMOSPHERIC_KEY}.{bname}.rainfall_rate")
                   for bname, entry in (p.get(ATMOSPHERIC_KEY) or {}).items() if "rainfall_rate" in entry]
    for bname, at in rain_names:                      # an atmospheric rain is projected as the top-level one (post hoc)
        n = outward_normals(mesh, bname)
        gn = n[:, 0] * gx + n[:, 1] * gy
        if np.any(gn > FACING):
            _refuse(f"{at}: rain cannot fall on a surface that faces down: an edge of {bname!r} faces along gravity "
                    "(an overhang or a ceiling)", at)
        side = int(np.sum(np.abs(gn) <= SIDEWAYS))
        if side:
            # review 4 (post hoc): rain falls along gravity, so an edge parallel to it (a vertical side) takes none
            whole = ("so the name takes no rain at all" if side == len(gn)
                     else "so only its other edges take rain")
            _note(doc, "I-RICHARDS-RAIN-SIDEWAYS", at,
                  f"{side} of {len(gn)} edges of {bname!r} lie along gravity_direction (a vertical side): rain falls "
                  f"along gravity and a surface takes R max(0, -g_hat . n) per its length, which is 0 there, {whole}; "
                  "give inward_volumetric_flux for water entering a side")
    _check_levels(p, path, mesh, gx, gy)
    for i, bname in enumerate(p.get("free_drainage") or []):
        n = outward_normals(mesh, bname)
        if np.any(n[:, 0] * gx + n[:, 1] * gy < -FACING):
            at = f"{path}.free_drainage[{i}]"
            _refuse(f"{at}: free_drainage name {bname!r} has an edge facing against gravity (g_hat . n < 0): free "
                    "drainage there would be an inflow", at)
    steady = is_steady(doc)
    if not steady:
        h0 = initial_head(doc, mesh)
        storage = [float(v) for _at, v in _storage_given(doc, p)]
        if (not p.get("prescribed_pressure_head") and not p.get("seepage_face") and not p.get(ATMOSPHERIC_KEY)
                and not p.get(LEVEL_KEY) and not any(v > 0 for v in storage) and bool(np.all(np.asarray(h0) >= 0))):
            key = "initial_pressure_head" if p.get("initial_pressure_head") is not None else "initial_water_table"
            _refuse(f"{path}.{key}: the soil starts saturated everywhere with specific_storage 0 and no "
                    "prescribed_pressure_head or seepage_face: the storage has no derivative and the head has no level",
                    f"{path}.{key}")
    if not steady:
        check_step_tables(doc, mesh, region_materials)
        check_level_start(doc, mesh)
    steps = 0 if steady else len(doc.si["study"]["time"]) - 1
    size = field_bytes(steps, len(mesh.nodes), len(mesh.triangles))
    if size > MAXIMUM_FIELD_BYTES:
        _refuse(f"{path}: the run's fields would take about {size / 1024 ** 3:.3g} GiB ({steps + 1:,} instants, "
                f"{len(mesh.nodes):,} nodes, {len(mesh.triangles):,} triangles); the limit is "
                f"{MAXIMUM_FIELD_BYTES / 1024 ** 3:g} GiB. Take fewer study times or a coarser mesh.", path, "E-DOMAIN")


_GAUSS_U, _GAUSS_W = np.polynomial.legendre.leggauss(64)


def supply_height(law, head, critical, gamma, demand):
    """The height Z over which a steady upward flux ``demand`` (m/s) takes the pressure head from ``head`` to
    ``critical`` in ``law``: the integral of dh / (gamma + demand / K(h)) from ``critical`` to ``head`` (0 when
    head <= critical), gamma the gravity component along the surface's outward normal. 64-point Gauss-Legendre in
    log |h| (a head at or above zero is taken as -1e-9 m)."""
    h = min(float(head), -1e-9)
    if h <= critical:
        return 0.0
    u0, u1 = math.log(-h), math.log(-critical)
    u = 0.5 * (u1 - u0) * _GAUSS_U + 0.5 * (u1 + u0)
    hh = -np.exp(u)
    k = np.asarray(law.conductivity(pressure_head=hh), dtype=float)
    with np.errstate(divide="ignore"):
        f = np.where(k > 0, 1.0 / (gamma + demand / np.where(k > 0, k, 1.0)), 0.0)
    return float(0.5 * (u1 - u0) * np.sum(_GAUSS_W * f * np.exp(u)))


def edge_cells(mesh, tag):
    """``(triangles, heights)`` of the edges of ``tag``: the triangle of each edge and its height over the edge (twice
    its area over the edge's length), the thickness of the layer of elements at the boundary."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    wanted = {(min(a, b), max(a, b)): k for k, (a, b) in enumerate(edges.tolist())}
    cells = np.full(len(edges), -1, dtype=int)
    heights = np.zeros(len(edges))
    for i, t in enumerate(np.asarray(mesh.triangles, dtype=int).tolist()):
        for j in range(3):
            a, b, c = t[j], t[(j + 1) % 3], t[(j + 2) % 3]
            k = wanted.get((min(a, b), max(a, b)))
            if k is not None:
                d, e = nodes[b] - nodes[a], nodes[c] - nodes[a]
                cells[k] = i
                heights[k] = abs(d[0] * e[1] - d[1] * e[0]) / math.hypot(d[0], d[1])
    return cells, heights


def _soil_models(doc, mesh, region_materials, cells):
    """The soil_model records of the triangles ``cells`` (one record for a rectangle)."""
    _name, p, _path = _entry(doc)
    if region_materials is None or mesh.regions is None:
        return [p["soil_model"]]
    materials = doc.si.get("materials") or {}
    names = [mesh.region_names[int(r)] for r in np.unique(np.asarray(mesh.regions)[cells])]
    return [materials[region_materials[r]]["soil_model"] for r in dict.fromkeys(names)]


def _instants(times, t0, t1):
    return [t0, *[float(x) for x in times if t0 < x < t1], t1]


def _positive_part_integral(times, values, t0, t1):
    """The exact integral over [t0, t1] of max(v, 0), v the piecewise-linear function (held at both ends) through
    ``(times, values)``: each linear piece split where it crosses zero."""
    knots = np.concatenate([[t0], times[(times > t0) & (times < t1)], [t1]])
    v = np.interp(knots, times, values)
    total = 0.0
    for a, b, dt in zip(v[:-1], v[1:], np.diff(knots)):
        if a >= 0 and b >= 0:
            total += 0.5 * (a + b) * dt
        elif a > 0 or b > 0:
            top = max(a, b)
            total += 0.5 * top * top / (abs(a) + abs(b)) * dt
    return float(total)


def hidden_parts(spec, times, factor, conductivity):
    """``(hidden, total)`` of a rate table over the study ``times``: per step, the exact integral of
    max(f R - K, 0) less dt max(f mean - K, 0), the water above the soil's saturated conductivity K that the step's
    mean hides (>= 0), and the table's total f x integral of R over the study."""
    table = TableFlux(*_table(spec))
    tt, scaled = table.times, factor * table.values - conductivity
    hidden = []
    for k in range(1, len(times)):
        t0, t1 = float(times[k - 1]), float(times[k])
        mean = factor * table.table_integral(t0, t1) / (t1 - t0)
        hidden.append(max(_positive_part_integral(tt, scaled, t0, t1) - (t1 - t0) * max(mean - conductivity, 0.0),
                          0.0))
    total = factor * table.table_integral(float(times[0]), float(times[-1]))
    return np.array(hidden), total


def level_peaks(spec, times):
    """``[(step, t0, t1, excursion, inner table times)]`` of a level or head table read at the end of each step: each
    step inside which the table goes beyond both end values by more than STEP_LEVEL_FRACTION of the table's range;
    the excursion is the largest distance beyond them (m)."""
    tt, values = _table(spec)
    span = float(values.max() - values.min())
    out = []
    for k in range(1, len(times)):
        t0, t1 = float(times[k - 1]), float(times[k])
        inner = [float(x) for x in tt if t0 < x < t1]
        if not inner or span <= 0:
            continue
        ends = np.interp([t0, t1], tt, values)
        inside = np.interp(inner, tt, values)
        excursion = max(float(inside.max() - ends.max()), float(ends.min() - inside.min()))
        if excursion > STEP_LEVEL_FRACTION * span:
            out.append((k, t0, t1, excursion, inner))
    return out


def _knots_text(knots):
    shown = sorted(set(knots))
    text = ", ".join(f"{x:.6g}" for x in shown[:STEP_PEAK_KNOTS])
    return text + (f" and {len(shown) - STEP_PEAK_KNOTS} more" if len(shown) > STEP_PEAK_KNOTS else "")


def check_step_tables(doc, mesh, region_materials=None):
    """Post hoc (review): the engine takes a rate table's mean over each step and reads a level or head table at
    each step's end, so what a table does inside a step is not seen. W-RICHARDS-STEP-PEAK at a rain or inward-flux
    table whose part above the saturated conductivity of the soil that the steps' means hide (hidden_parts, edge
    by edge with the edge's projection and its element's soil, summed over the edges' lengths) is above
    STEP_HIDDEN_SHARE of its total (registered after the re-check), and at a level or head table that goes beyond
    its step-end values inside a step; W-RICHARDS-SIGN-CHANGE at an atmospheric name whose R - E changes sign inside
    a step. Each names the steps and the table times to add as study times (the study's times are not changed)."""
    _name, p, path = _entry(doc)
    times = [float(v) for v in doc.si["study"]["time"]]
    gravity = tuple(float(v) for v in p["gravity_direction"])
    rates = [(b, f"{path}.inward_volumetric_flux.{b}", v, False)
             for b, v in (p.get("inward_volumetric_flux") or {}).items()]
    rates += [(b, f"{path}.rainfall_rate.{b}", v, True) for b, v in (p.get("rainfall_rate") or {}).items()]
    rates += [(b, f"{path}.{ATMOSPHERIC_KEY}.{b}.rainfall_rate", e["rainfall_rate"], True)
              for b, e in (p.get(ATMOSPHERIC_KEY) or {}).items() if "rainfall_rate" in e]
    for bname, at, spec, rain in rates:
        if not isinstance(spec, dict):
            continue
        # per edge (addendum 1 of the re-check): its projection and the K_s of its element's soil
        cells, _heights = edge_cells(mesh, bname)
        nodes = np.asarray(mesh.nodes, dtype=float)
        edges = np.asarray(mesh.boundary_edges[bname], dtype=int).reshape(-1, 2)
        lengths = np.hypot(*(nodes[edges[:, 1]] - nodes[edges[:, 0]]).T)
        factors = rain_factor(outward_normals(mesh, bname), gravity) if rain else np.ones(len(edges))
        ks = np.array([float(_soil_models(doc, mesh, region_materials, np.array([c]))[0]
                             ["saturated_hydraulic_conductivity"]) for c in cells.tolist()])
        groups = {}
        for f, k, length in zip(np.round(factors, 12).tolist(), ks.tolist(), lengths.tolist()):
            groups[(f, k)] = groups.get((f, k), 0.0) + length
        hidden, total = np.zeros(len(times) - 1), 0.0
        for (f, k), length in groups.items():
            part, whole_part = hidden_parts(spec, times, f, k)
            hidden += length * part
            total += length * whole_part
        whole = float(np.sum(hidden))
        if not (total > 0 and whole > STEP_HIDDEN_SHARE * total):
            continue
        k = int(np.argmax(hidden)) + 1
        t0, t1 = times[k - 1], times[k]
        tt, values = _table(spec)
        peak = float(max(np.interp(_instants(tt, t0, t1), tt, values)))
        mean = TableFlux(tt, values).table_integral(t0, t1) / (t1 - t0)
        steps = [j + 1 for j in np.flatnonzero(hidden > 0).tolist()]
        knots = _knots_text([float(x) for j in steps for x in tt if times[j - 1] < x < times[j]])
        what = "rain" if rain else "inward flux"
        conductivity = (f"{ks.min():.4g} m/s" if ks.min() == ks.max()
                        else f"{ks.min():.4g} to {ks.max():.4g} m/s on its edges")
        _note(doc, "W-RICHARDS-STEP-PEAK", at,
              f"the steps' means hide {whole:.4g} m^2 per m of the {what} table of {bname!r} above the soil's "
              f"saturated conductivity ({conductivity}), {100 * whole / total:.3g} % of its {total:.4g} m^2 per m "
              f"(above {100 * STEP_HIDDEN_SHARE:g} %), which the engine does not see: the water the surface could not "
              f"take (runoff, or the ponding warning) is lost; most at step {k} ({t0:.6g} to {t1:.6g} s), "
              f"{float(hidden[k - 1]):.4g} m^2 per m, the table reaching {peak:.4g} m/s against a step mean of "
              f"{mean:.4g} m/s; {len(steps)} step(s) hide some; take shorter steps there"
              + (f", with study times at the table's times inside them ({knots} s)" if knots else ""))
    levels = [(b, f"{path}.{LEVEL_KEY}.{b}", v, "water level") for b, v in (p.get(LEVEL_KEY) or {}).items()]
    levels += [(b, f"{path}.prescribed_pressure_head.{b}", v, "pressure head")
               for b, v in (p.get("prescribed_pressure_head") or {}).items()]
    for bname, at, spec, what in levels:
        if not isinstance(spec, dict):
            continue
        found = level_peaks(spec, times)
        if not found:
            continue
        k, t0, t1, excursion, _inner = max(found, key=lambda r: r[3])
        knots = _knots_text(sum((r[4] for r in found), []))
        _note(doc, "W-RICHARDS-STEP-PEAK", at,
              f"the {what} table of {bname!r} goes beyond its values at the step ends inside {len(found)} step(s), "
              f"and the engine reads it at each step's end only: at step {k} ({t0:.6g} to {t1:.6g} s) by "
              f"{excursion:.4g} m, so that rise or fall is not seen; put study times at the table's times inside those "
              f"steps ({knots} s)")
    for bname, entry in (p.get(ATMOSPHERIC_KEY) or {}).items():
        potential = atmospheric_potential(entry, gravity)
        if not isinstance(potential, AtmosphericPotential):
            continue
        factors = sorted({float(f) for f in np.round(rain_factor(outward_normals(mesh, bname), gravity), 12)})
        steps = sign_change_steps(potential, times, factors)
        if not steps:
            continue
        knots = [x for k in steps for x in potential.knots() if times[k - 1] < x < times[k]]
        _note(doc, "W-RICHARDS-SIGN-CHANGE", f"{path}.{ATMOSPHERIC_KEY}.{bname}",
              f"rain minus evaporation of {bname!r} changes sign inside {len(steps)} step(s) (first step {steps[0]}, "
              f"{times[steps[0] - 1]:.6g} to {times[steps[0]]:.6g} s): each step takes only the mean of the potential, "
              "so a step from rain to evaporation sees their net, and neither the rain's runoff nor the evaporation "
              "limit of that step is seen; put study times at the table's times inside those steps "
              f"({_knots_text(knots)} s)")


def check_level_start(doc, mesh):
    """F3 (post hoc, review): I-RICHARDS-LEVEL-START at a water level whose value at the first time would hold its
    nodes below it at a head other than the initial one (by more than 10 x head_tolerance): the first step starts
    from the initial state and holds those nodes at once."""
    _name, p, path = _entry(doc)
    if not p.get(LEVEL_KEY):
        return
    h0 = initial_head(doc, mesh)
    if h0 is None:
        return
    gx, gy = (float(v) for v in p["gravity_direction"])
    nodes = np.asarray(mesh.nodes, dtype=float)
    z = -(nodes[:, 0] * gx + nodes[:, 1] * gy)
    h0 = np.broadcast_to(np.asarray(h0, dtype=float), (len(nodes),))
    t0 = float(doc.si["study"]["time"][0])
    tolerance = PONDING_FACTOR * (ENGINE_HEAD_TOLERANCE if p.get("head_tolerance") is None
                                  else float(p["head_tolerance"]))
    for bname, spec in p[LEVEL_KEY].items():
        level = level_value(spec)
        zw = float(level(t0)) if callable(level) else float(level)
        on = np.unique(np.asarray(mesh.boundary_edges[bname], dtype=int))
        below = on[z[on] < zw]
        if not len(below):
            continue
        gap = float(np.max(np.abs(h0[below] - (zw - z[below]))))
        if gap > tolerance:
            _note(doc, "I-RICHARDS-LEVEL-START", f"{path}.{LEVEL_KEY}.{bname}",
                  f"the water level of {bname!r} at the first time ({zw:.6g} m) holds its {len(below)} node(s) below "
                  f"it at h = z_w - z, up to {gap:.4g} m from the initial pressure head there: the first step starts "
                  "from the initial state and holds those nodes at once, so its inflow or outflow there is a jump; "
                  "start from a state with that level (initial_water_table) to avoid it")


# ----------------------------------------------------------------------------- the engine call

def _soil_object(model):
    from galerkin import richards as engine
    cls_name, _required, _optional = SOIL_LAWS[model["type"]]
    return getattr(engine, cls_name)(**{k: float(v) for k, v in model.items() if k != "type"})


def soils(doc, mesh, region_materials):
    """One soil (a rectangle), or ``{region: soil}`` over ``mesh.region_names``, one object per material."""
    _name, p, _path = _entry(doc)
    if region_materials is None:
        return _soil_object(p["soil_model"])
    materials = doc.si.get("materials") or {}
    objects = {}
    for m in dict.fromkeys(region_materials[r] for r in mesh.region_names):
        objects[m] = _soil_object(materials[m]["soil_model"])
    return {r: objects[region_materials[r]] for r in mesh.region_names}


def _storage(doc, mesh, region_materials):
    """S_s as the engine takes it: a float (a rectangle), ``{region: value}`` over ``mesh.region_names`` with 0 for a
    material without one, or None when no soil gives one (the engine's None, 0)."""
    _name, p, _path = _entry(doc)
    if region_materials is None:
        return float(p["specific_storage"]) if "specific_storage" in p else None
    materials = doc.si.get("materials") or {}
    values = {r: materials[region_materials[r]].get("specific_storage") for r in mesh.region_names}
    if all(v is None for v in values.values()):
        return None
    return {r: (0.0 if v is None else float(v)) for r, v in values.items()}


def _options(p, steady):
    """The engine's options the document gives (absent ones keep the engine's defaults)."""
    out = {}
    for key in STEADY_OPTIONS if steady else TRANSIENT_OPTIONS:
        if p.get(key) is None:
            continue
        value = p[key]
        if key in COUNT_OPTIONS:
            value = int(value)
        elif key in ("head_tolerance", "residual_tolerance"):
            value = float(value)
        out[key] = value
    return out


def solver_arguments(doc, mesh, region_materials) -> dict:
    """The keyword arguments of the engine call (SI; tables as the engine's two- and three-parameter callbacks)."""
    _name, p, _path = _entry(doc)
    steady = is_steady(doc)
    gravity = tuple(float(v) for v in p["gravity_direction"])
    out = {"soil": soils(doc, mesh, region_materials), "gravity_direction": gravity}
    if not steady:
        out["time"] = np.asarray(doc.si["study"]["time"], dtype=float)
    heads = {b: head_value(v) for b, v in (p.get("prescribed_pressure_head") or {}).items()}
    if heads:
        out["prescribed_pressure_head"] = heads
    flux = {b: flux_value(v) for b, v in (p.get("inward_volumetric_flux") or {}).items()}
    flux.update({b: rain_value(v, gravity) for b, v in (p.get("rainfall_rate") or {}).items()})
    if flux:
        out["inward_volumetric_flux"] = flux
    if p.get(ATMOSPHERIC_KEY):
        from galerkin.richards import AtmosphericBoundary
        out[ATMOSPHERIC_KEY] = {
            b: AtmosphericBoundary(potential_inward_volumetric_flux=atmospheric_potential(entry, gravity),
                                   critical_pressure_head=(None if "critical_pressure_head" not in entry
                                                           else float(entry["critical_pressure_head"])),
                                   ponding_pressure_head=(None if "ponding_pressure_head" not in entry
                                                          else float(entry["ponding_pressure_head"])))
            for b, entry in p[ATMOSPHERIC_KEY].items()}
    if p.get(LEVEL_KEY):
        out[LEVEL_KEY] = {b: level_value(v) for b, v in p[LEVEL_KEY].items()}
    for key in LIST_KEYS:
        if p.get(key):
            out[key] = tuple(p[key])
    h0 = initial_head(doc, mesh)
    if h0 is not None:
        out["initial_pressure_head"] = h0
    if not steady:
        storage = _storage(doc, mesh, region_materials)
        if storage is not None:
            out["specific_storage"] = storage
    out.update(_options(p, steady))
    if p.get("step_check") and not steady:
        out["step_check"] = True
    return out


def engine_function(steady):
    from galerkin import richards as engine
    return engine.solve_steady_richards if steady else engine.solve_richards


class SolverArguments(dict):
    """The flow's keyword arguments; ``solute_result`` holds the RichardsSoluteResult of a document with a solute
    block (None without one)."""
    solute_result = None


def solve(doc, mesh, region_materials, solute=True):
    """``(engine result, keyword arguments)`` for a validated document on its mesh. A solve that does not converge
    (``RichardsConvergenceError``) is E-DOMAIN at the physics entry; any other engine refusal E-CONTRACT there. With
    a solute block (and ``solute``), the flow is solve_richards_solute's, the same as solve_richards', and the
    returned arguments carry its result as ``solute_result``."""
    from galerkin.richards import RichardsConvergenceError
    _name, _p, path = _entry(doc)
    check_after_meshing(doc, mesh, region_materials)
    try:
        kwargs = SolverArguments(solver_arguments(doc, mesh, region_materials))
        if solute and richards2d_solute.KEY in _p and not is_steady(doc):
            from galerkin.richards_solute import solve_richards_solute
            gravity = tuple(float(v) for v in _p["gravity_direction"])
            res = solve_richards_solute(mesh, **kwargs,
                                        **richards2d_solute.arguments(doc, _p, gravity, atmospheric_potential))
            kwargs.solute_result = res
            return res.flow, kwargs
        return engine_function(is_steady(doc))(mesh, **kwargs), kwargs
    except RichardsConvergenceError as exc:
        tag = getattr(exc, "evaporation_tag", None)
        if tag is not None:                       # amendment 3 (15.3): the soil cannot supply a forced outflow
            key = "inward_volumetric_flux" if tag in (_p.get("inward_volumetric_flux") or {}) else "rainfall_rate"
            raise DocumentError(f"{path}.{key}.{tag}: {exc}", path=f"{path}.{key}.{tag}", code="E-DOMAIN") from exc
        raise DocumentError(f"{path}: the Richards solve did not converge: {exc}", path=path, code="E-DOMAIN") from exc
    except DocumentError:
        raise
    except ValueError as exc:
        common.solver_refusal(exc, path)


def refined_data(doc) -> dict:
    """The document of the resolution check (amendment 4, 16.1): the mesh refined once (``subdivision_count`` doubled,
    or ``element_size`` halved, in SI metres) and each study interval's midpoint inserted (in SI seconds); the
    ``resolution_check`` key removed, everything else as given."""
    import copy
    data = copy.deepcopy(doc.data)
    name, _p, _path = _entry(doc)
    data["physics"][name].pop("resolution_check", None)
    # with the step check, the returned run already has the halved steps: the refined run takes them as well (the
    # midpoints below), without its own check, so the resolution check compares the mesh alone
    data["physics"][name].pop("step_check", None)
    mesh = data.setdefault("mesh", {})
    if is_rectangle(doc):
        mesh["subdivision_count"] = [2 * int(k) for k in doc.si["mesh"]["subdivision_count"]]
    else:
        mesh["element_size"] = f"{float(doc.si['mesh']['element_size']) / 2.0!r} m"
    if not is_steady(doc):
        t = [float(v) for v in doc.si["study"]["time"]]
        values = [t[0]]
        for a, b in zip(t[:-1], t[1:]):
            values += [a + 0.5 * (b - a), b]
        data["study"]["time"] = {"unit": "s", "values": values}
    return data


def infiltrated(solved, steady, names=None) -> float:
    """The infiltrated amount (16.1): the sum over ``names`` (default every name) with inflow of their cumulative
    inflow at the last instant (m^2 per m), or, steady, of their inward rates (m^2/s per m)."""
    if steady:
        rates = solved.outward_flow_rate_per_depth
        return float(sum(-float(q) for t, q in rates.items() if (names is None or t in names) and float(q) < 0))
    inflow = solved.cumulative_inflow_per_depth
    return float(sum(float(c[-1]) for t, c in inflow.items() if (names is None or t in names) and float(c[-1]) > 0))


def evaporated(solved, steady, names) -> float:
    """The evaporated amount (post hoc, review): over ``names``, the sum of each step's outflow (m^2 per m), or, steady,
    of their outward rates (m^2/s per m)."""
    rates = solved.outward_flow_rate_per_depth
    if steady:
        return float(sum(max(float(rates[t]), 0.0) for t in names))
    dt = np.diff(np.asarray(solved.time, dtype=float))
    return float(sum(math.fsum(np.maximum(np.asarray(rates[t], dtype=float)[1:], 0.0) * dt) for t in names))


def rain_amount(solved, steady, name) -> float:
    """The rain of an atmospheric name (post hoc, review R1): the sum of each step's positive potential inflow (m^2 per
    m), or, steady, the positive potential inflow rate (m^2/s per m)."""
    rates = np.asarray(solved.potential_inflow_rate_per_depth[name], dtype=float)
    if steady:
        return float(max(float(np.atleast_1d(rates)[-1]), 0.0))
    dt = np.diff(np.asarray(solved.time, dtype=float))
    return float(math.fsum(np.maximum(rates[1:], 0.0) * dt))


def runoff_amount(solved, steady, name) -> float:
    """The cumulative runoff of an atmospheric name at the last instant (m^2 per m), or, steady, its rate (m^2/s per
    m)."""
    if steady:
        return float(solved.runoff_rate_per_depth[name])
    return float(solved.cumulative_runoff_per_depth[name][-1])


def _change(coarse, fine):
    return abs(coarse - fine) / abs(fine) if fine else float("inf")


#: the head of a steady run counts as uniform where its range is below this share of its largest |h| (registered
#: with the two-mesh head: P1 holds uniform flow exactly, so the head changes by rounding only)
HEAD_UNIFORM_SHARE = 1e-3
#: what a change of the steady head means (the registered development cases S1-S7)
HEAD_ERROR_NOTE = "on the registered steady cases the head's error was 1.3 to 3.8 times this change"


def values_at(mesh, values, points):
    """The P1 field ``values`` of ``mesh`` at ``points``: at a node of the mesh its value, else barycentric in the
    triangle that holds the point (found among the triangles around its nearest nodes; the nearest triangle when the
    point lies outside the mesh by rounding)."""
    from scipy.spatial import cKDTree
    nodes = np.asarray(mesh.nodes, dtype=float)
    tris = np.asarray(mesh.triangles, dtype=int)
    values = np.asarray(values, dtype=float)
    points = np.asarray(points, dtype=float)
    tree = cKDTree(nodes)
    dist, near = tree.query(points, k=min(6, len(nodes)))
    dist, near = np.atleast_2d(dist), np.atleast_2d(near)
    around = [[] for _ in range(len(nodes))]
    for t, tri in enumerate(tris.tolist()):
        for n in tri:
            around[n].append(t)
    span = float(np.ptp(nodes, axis=0).max())
    out = np.empty(len(points))
    for i, p in enumerate(points):
        if dist[i, 0] <= 1e-12 * span:
            out[i] = values[near[i, 0]]
            continue
        best, weights = None, None
        for t in dict.fromkeys(t for n in near[i].tolist() for t in around[n]):
            a, b, c = nodes[tris[t]]
            det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
            l1 = ((p[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (p[1] - a[1])) / det
            l2 = ((b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1])) / det
            w = np.array([1.0 - l1 - l2, l1, l2])
            if best is None or w.min() > weights.min():
                best, weights = t, w
            if w.min() >= -1e-12:
                break
        out[i] = float(weights @ values[tris[best]])
    return out


def check_resolution(result):
    """Amendment 4: the opt-in resolution check, with the shared two-mesh verdict (compare_meshes). Records
    ``result.resolution`` and raises W-RICHARDS-RESOLUTION when a quantity changes by more than
    RESOLUTION_CHANGE_LIMIT. Watched: the inflow through the names whose inflow the solution sets (prescribed heads,
    water levels and atmospheric names), the outflow through the atmospheric names held at their critical head, the
    cumulative runoff (steady: the runoff rate) of each atmospheric name that ran off, relative to the larger of the
    refined runoff and RUNOFF_RAIN_SHARE of its rain (post hoc, review R1), and, in a steady run, the pressure head
    (the largest change at the run's nodes over the refined head's range; registered with the two-mesh head: a
    moving front's head does not converge pointwise, so a transient run does not watch it). A transient run with no
    such amount is not judged without a second solve; a quantity that changes by less than 1e-9 is not judged."""
    from ._two_meshes import compare_meshes
    doc = result.doc
    _name, p, path = _entry(doc)
    if not p.get("resolution_check"):
        return
    at = f"{path}.resolution_check"
    steady = result.steady
    limits = result.atmospheric_limits()
    limited = [b for b, r in limits.items() if r["limited_steps"] > 0]
    # post hoc (review R1): the runoff of an atmospheric name depends on the mesh at the surface
    ran_off = [b for b in limits if runoff_amount(result.solved, steady, b) > 0]
    heads = set(p.get("prescribed_pressure_head") or {})
    held = heads | set(p.get(LEVEL_KEY) or {}) | set(p.get(ATMOSPHERIC_KEY) or {})
    # post hoc (review 6): steady, with one head name and no drainage or seepage, that name's inflow is the given
    # outflow on any mesh, so the amount is not compared (the head is, below)
    single = (steady and len(heads) == 1 and held == heads and not p.get("free_drainage")
              and not p.get("seepage_face"))
    entering = (not single and result.infiltrates_unsaturated()
                and infiltrated(result.solved, steady, held) > 0)
    if not steady and not entering and not limited and not ran_off:
        if not result.infiltrates_unsaturated():
            reason = "no water enters unsaturated soil and no evaporation is held at its critical head"
        else:
            reason = ("not judged: the infiltrated amount is fixed by the given flux (fluxes and rain): no prescribed "
                      "head, water level or atmospheric name takes water in or runs off and no evaporation is held "
                      "at its critical head, and the pressure head of a moving front does not converge point by "
                      "point, so no compared quantity can judge this mesh; instead, compare the depth of the front "
                      "on three meshes, each refined once, or put the rain on an atmospheric_boundary, whose runoff "
                      "and hidden rain (W-RICHARDS-STEP-PEAK) are judged")
        result.resolution = {"applicable": False, "reason": reason}
        return
    fine_doc = Document.from_dict(refined_data(doc))
    try:
        fine_doc.validate()
        mesh, materials, _seconds = build_mesh(fine_doc)
        fine, _kwargs = solve(fine_doc, mesh, materials, solute=False)
    except DocumentError as exc:
        raise DocumentError(f"{at}: the refined run of the resolution check is refused: {exc}", path=at,
                            code="E-DOMAIN") from exc
    if len(mesh.nodes) < 1.5 * len(result.mesh.nodes):
        raise DocumentError(f"{at}: the refined mesh is not finer ({len(mesh.nodes)} nodes against "
                            f"{len(result.mesh.nodes)}): the mesh is set by the geometry, not by element_size; give a "
                            "smaller element_size", path=at, code="E-DOMAIN")
    record, quantities = {}, {}
    if entering:
        coarse_amount, fine_amount = infiltrated(result.solved, steady, held), infiltrated(fine, steady, held)
        record.update(coarse=coarse_amount, refined=fine_amount)
        quantities["the infiltrated amount"] = (coarse_amount, fine_amount)
    if limited:
        coarse_out, fine_out = evaporated(result.solved, steady, limited), evaporated(fine, steady, limited)
        record.update(evaporated_coarse=coarse_out, evaporated_refined=fine_out,
                      evaporated_relative_change=_change(coarse_out, fine_out))
        quantities["the evaporated amount"] = (coarse_out, fine_out)
    if ran_off:
        runoff = {}
        for b in ran_off:
            coarse_ro, fine_ro = runoff_amount(result.solved, steady, b), runoff_amount(fine, steady, b)
            scale = max(abs(fine_ro), RUNOFF_RAIN_SHARE * rain_amount(fine, steady, b))
            quantities[f"the runoff of {b!r}"] = (coarse_ro, fine_ro, scale)
            change_ro = abs(coarse_ro - fine_ro) / scale if scale else _change(coarse_ro, fine_ro)
            runoff[b] = {"coarse": coarse_ro, "refined": fine_ro, "relative_change": change_ro}
        record["runoff"] = runoff
    if steady:
        h = np.asarray(fine.pressure_head, dtype=float)
        at_nodes = values_at(mesh, h, np.asarray(result.mesh.nodes, dtype=float))
        scale = max(float(at_nodes.max() - at_nodes.min()), HEAD_UNIFORM_SHARE * float(np.max(np.abs(at_nodes))))
        change = float(np.max(np.abs(np.asarray(result.solved.pressure_head, dtype=float) - at_nodes)))
        record.update(head_change=change, head_scale=scale)
        quantities["the largest change of the pressure head"] = (change, 0.0, scale)
    verdict = compare_meshes(quantities, RESOLUTION_CHANGE_LIMIT)
    record.update(applicable=verdict["applicable"], changes=verdict["changes"], not_judged=verdict["not_judged"],
                  quantity=verdict["quantity"], resolved=verdict["resolved"], compared=list(quantities),
                  refined_nodes=int(len(mesh.nodes)), refined_steps=0 if steady else int(len(fine.time) - 1))
    if "reason" in verdict:
        record["reason"] = verdict["reason"]
    # relative_change is the infiltrated amount's (the front's) where it is compared, else the verdict's
    record["relative_change"] = (verdict["changes"]["the infiltrated amount"] if entering
                                 else verdict["relative_change"])
    result.resolution = record
    if verdict["resolved"] is False:
        over = sorted(((name, c) for name, c in verdict["changes"].items()
                       if name not in verdict["not_judged"] and c > RESOLUTION_CHANGE_LIMIT), key=lambda nc: -nc[1])
        said = "; ".join(f"{name} changes by {100 * c:.3g} %" for name, c in over)
        meanings = []
        if any(name.endswith("pressure head") for name, _c in over):
            meanings.append(HEAD_ERROR_NOTE)
        if any(name.endswith("amount") for name, _c in over):
            meanings.append(f"{RESOLUTION_ERROR_NOTE} (on the registered loam columns the change was 0.38 to 0.51 of "
                            "the error of the infiltrated amount)")
        if any(name.startswith("the runoff") for name, _c in over):
            meanings.append(f"a runoff is compared relative to the larger of the refined runoff and "
                            f"{100 * RUNOFF_RAIN_SHARE:g} % of the rain and is too low on the coarser mesh (post hoc, "
                            "review: on four 1 m columns its error was 1.6 to 1.8 times its change); make the surface "
                            "elements smaller (element_size, or subdivision_count across the surface) until the change "
                            "is below the limit")
        _note(doc, "W-RICHARDS-RESOLUTION", at,
              f"{said} (above {100 * RESOLUTION_CHANGE_LIMIT:g} %) on the same document with the mesh refined once "
              f"and the time steps halved; {'; '.join(meanings)}; refine the mesh across the front, at the drying "
              "surface or where the head changes most, and take smaller steps")


def richards2d_mesh(doc):
    """``(mesh in metres, {region: material} or None, seconds)``: the mesh ``run`` solves on, checked as ``run`` checks
    it after meshing (an overhang under rain, a start with nowhere for water to go, the size of the fields). ``doc`` is
    a Document or its dict; with ``solve_richards2d`` it is the split route of ``run``, so that a caller (Studio's 2D
    page) can bound the mesh before solving."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, seconds = build_mesh(doc)
    check_after_meshing(doc, mesh, region_materials)
    return mesh, region_materials, seconds


def solve_richards2d(doc, meshed, verbose=False):
    """Solve a document on ``meshed`` = ``richards2d_mesh(doc)``: what ``run`` returns on the same mesh (equal arrays,
    and the summary equal but for the timing), the resolution check's second solve included."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, mesh_seconds = meshed
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = build_mesh(doc)
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    start = time.perf_counter()
    solved, kwargs = solve(doc, mesh, region_materials)
    result = Richards2DRunResult(doc, mesh, region_materials, dict(kwargs), solved,
                                 {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [],
                                 solute=kwargs.solute_result)
    if result.solute is not None:
        richards2d_solute.solute_notes(doc, result.solute, _entry(doc)[2], _note)
    result.check_substeps()
    result.check_ponding()
    result.check_atmospheric()
    result.check_evaporation_resolution()
    check_resolution(result)
    result.check_front()
    result.check_steps()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class Richards2DRunResult:
    """A variably saturated flow in SI, per metre of depth: ``solved`` is galerkin's ``RichardsResult`` (transient;
    index 0 of every per-instant array is the first time) or ``SteadyRichardsResult``."""
    doc: Document
    mesh: object
    region_materials: dict | None
    solver_arguments: dict
    solved: object
    timings: dict
    log: list
    resolution: dict | None = None
    solute: object = None

    @property
    def physics_type(self) -> str:
        return TYPE

    @property
    def steady(self) -> bool:
        return is_steady(self.doc)

    @property
    def result_format(self) -> str:
        return RESULT_FORMAT

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS["single" if self.steady else "transient"]

    def __getattr__(self, name):
        if name.startswith("_") or name in ("doc", "mesh", "solved", "solver_arguments", "region_materials"):
            raise AttributeError(name)
        arrays = self.arrays()
        if name in arrays:
            return arrays[name]
        raise AttributeError(name)

    # -- the engine's records ----------------------------------------------------------------------------------

    def ponding_threshold(self) -> float:
        """10 x head_tolerance (the document's, else the engine's default), in m: the engine's rule (14.4, 14.9)."""
        given = self.solver_arguments.get("head_tolerance")
        return PONDING_FACTOR * (ENGINE_HEAD_TOLERANCE if given is None else float(given))

    def ponding(self) -> dict:
        """``{name: record}`` of every rain and flux name whose upward-facing edges took an infiltration while the head
        there rose above the threshold (the engine's ``infiltration_head``, NaN where there was none): the key, the
        largest head and, transient, the first time and the number of such steps. Nothing is estimated of the water
        that could not have entered."""
        _name, p, _path = _entry(self.doc)
        s = self.solved
        threshold = self.ponding_threshold()
        out = {}
        for key in ("rainfall_rate", "inward_volumetric_flux"):
            for bname in p.get(key) or {}:
                heads = np.atleast_1d(np.asarray(s.infiltration_head[bname], dtype=float))
                above = [k for k in range(len(heads)) if np.isfinite(heads[k]) and heads[k] > threshold]
                if not above:
                    continue
                record = {"key": key, "maximum_pressure_head": float(max(heads[k] for k in above))}
                if not self.steady:
                    record.update(first_time=float(s.time[above[0]]), steps=len(above))
                out[bname] = record
        return out

    def check_ponding(self):
        """``W-RICHARDS-PONDING`` at each rain or flux name of ``ponding()``: the engine's warning at the document's
        paths. There is no front warning (the engine's amendment 3, 15.10)."""
        _name, _p, path = _entry(self.doc)
        threshold = self.ponding_threshold()
        for bname, r in self.ponding().items():
            when = ("at the steady state" if self.steady else
                    f"first at t = {r['first_time']:.6g} s, at {r['steps']} step(s)")
            _note(self.doc, "W-RICHARDS-PONDING", f"{path}.{r['key']}.{bname}",
                  f"Infiltration through {bname!r} raises the pressure head on its upward-facing edges to "
                  f"{r['maximum_pressure_head']:.4g} m ({when}; above {threshold:g} m): the soil cannot take the given "
                  "water there and would pond. Ponding is not modelled: the flux is still forced in whatever the head "
                  "becomes, so the head there is not physical (it is not a ponding depth). The water that could not "
                  "have entered is not estimated: that needs a second solve with a head condition on that surface.")

    def atmospheric_limits(self) -> dict:
        """``{name: record}`` of each atmospheric name with a node ponded or limited (transient: at some step from
        the first on): the steps and the most nodes in each state, the cumulative runoff (transient) or the runoff
        rate (steady), from the engine's arrays."""
        s = self.solved
        out = {}
        for bname, state in s.atmospheric_state.items():
            st = np.asarray(state)
            if not self.steady:
                st = st[1:]
            st = np.atleast_2d(st)
            ponded, limited = np.sum(st == 1, axis=1), np.sum(st == -1, axis=1)
            if not (np.any(ponded) or np.any(limited)):
                continue
            record = {"ponded_steps": int(np.sum(ponded > 0)), "most_ponded_nodes": int(ponded.max()),
                      "limited_steps": int(np.sum(limited > 0)), "most_limited_nodes": int(limited.max())}
            if self.steady:
                record["runoff"] = float(s.runoff_rate_per_depth[bname])
            else:
                record["cumulative_runoff"] = float(s.cumulative_runoff_per_depth[bname][-1])
            out[bname] = record
        return out

    def check_atmospheric(self):
        """``I-RICHARDS-ATMOSPHERIC-LIMIT`` at each atmospheric name with a node held at its ponding or critical
        head (the engine's states); W-RICHARDS-RUNOFF-NOT-JUDGED in its place where the name ran off and the
        resolution check is off (post hoc, review R1)."""
        _name, p, path = _entry(self.doc)
        for bname, r in self.atmospheric_limits().items():
            unit = "steady state" if self.steady else "steps"
            if self.steady:
                ran = f"runoff {r['runoff']:.6g} m^2/s per m"
                counts = (f"{r['most_ponded_nodes']} node(s) ponded and {r['most_limited_nodes']} limited at the "
                          "steady state")
            else:
                ran = f"cumulative runoff {r['cumulative_runoff']:.6g} m^2 per m"
                counts = (f"ponded nodes at {r['ponded_steps']} {unit} (at most {r['most_ponded_nodes']}), limited "
                          f"nodes at {r['limited_steps']} {unit} (at most {r['most_limited_nodes']})")
            statement = (f"{bname!r} was held at its ponding or critical pressure head: {counts}; {ran}. A ponded "
                         "node takes in less than the potential and the rest runs off at once (no surface storage, no "
                         "run-on); a limited node gives less than the evaporation potential.")
            amount = runoff_amount(self.solved, self.steady, bname)
            if amount > 0 and not p.get("resolution_check"):
                # post hoc (review R1): the runoff is not judged without the resolution check
                rain = rain_amount(self.solved, self.steady, bname)
                share = f" ({100 * amount / rain:.3g} % of its rain)" if rain > 0 else ""
                _note(self.doc, "W-RICHARDS-RUNOFF-NOT-JUDGED", f"{path}.{ATMOSPHERIC_KEY}.{bname}",
                      f"{statement} The runoff{share} is not judged: {RUNOFF_NOTE}.")
            else:
                _note(self.doc, "I-RICHARDS-ATMOSPHERIC-LIMIT", f"{path}.{ATMOSPHERIC_KEY}.{bname}", statement)

    def edge_potential_means(self, bname):
        """(S, E) step means of the atmospheric potential (per length, inward) on each edge of ``bname``, in the
        order of ``mesh.boundary_edges``: constant along an edge, as the rain projection is."""
        _name, p, _path = _entry(self.doc)
        gravity = tuple(float(v) for v in p["gravity_direction"])
        normals = outward_normals(self.mesh, bname)
        points = np.zeros((len(normals), 2))
        potential = atmospheric_potential(p[ATMOSPHERIC_KEY][bname], gravity)
        t = np.asarray(self.solved.time, dtype=float)
        if not isinstance(potential, AtmosphericPotential):
            return np.tile(np.asarray(potential(points, normals), dtype=float), (len(t) - 1, 1))
        return np.array([potential.integral(points, normals, t[k - 1], t[k]) / (t[k] - t[k - 1])
                         for k in range(1, len(t))])

    def evaporation_excess(self) -> dict:
        """``{name: record}`` of each atmospheric name whose evaporation the surface elements may overstate
        (transient). Per node: length share l (half of each edge), height d (the element over the edge,
        length-weighted) and gamma (the length-weighted max(0, -g . n)).

        - Nodes that reach the limit (post hoc, review): at each step that enters the limited state,
          l d (theta_wet - theta(h_crit)), theta_wet the node's largest water content since the start or its previous
          limited step; ``estimated_excess`` their sum, ``excess_bound`` the upper end of EVAPORATION_RULE_RANGE
          times it.
        - Nodes that do not (registered after the re-check, before the code): at each step ending in the flux state
          with an evaporation demand E = -b_i / l, the height Z over which a steady upward flux E takes the head from
          the node's to h_crit, Z = integral of dh / (gamma + E / K(h)); where Z < d / 2 the node-step is
          under-resolved and its l E dt is ``at_risk``.

        ``relative_excess`` is (at_risk + excess_bound) / (amount - at_risk - excess_bound)."""
        if self.steady:
            return {}
        s = self.solved
        _name, p, _path = _entry(self.doc)
        soil = self.solver_arguments["soil"]
        gx, gy = (float(v) for v in p["gravity_direction"])
        nodes_xy = np.asarray(self.mesh.nodes, dtype=float)
        theta = np.asarray(s.water_content, dtype=float)
        heads = np.asarray(s.pressure_head, dtype=float)
        dt = np.diff(np.asarray(s.time, dtype=float))
        held = set()
        for tag, nodes in s.water_level_nodes.items():
            held |= set(np.asarray(nodes, dtype=int)[np.any(np.asarray(s.water_level_held[tag]), axis=0)].tolist())
        out = {}
        for bname, nodes in s.atmospheric_nodes.items():
            nodes = np.asarray(nodes, dtype=int)
            st = np.asarray(s.atmospheric_state[bname])
            entry = p[ATMOSPHERIC_KEY][bname]
            hcrit = float(entry.get("critical_pressure_head", -150.0))
            edges = np.asarray(self.mesh.boundary_edges[bname], dtype=int).reshape(-1, 2)
            cells, heights = edge_cells(self.mesh, bname)
            normals = outward_normals(self.mesh, bname)
            q = self.edge_potential_means(bname)                        # (S, E) per length
            share, weighted, crit, gamma, law_of, load = {}, {}, {}, {}, {}, {}
            for e, ((a, b), cell, d) in enumerate(zip(edges.tolist(), cells.tolist(), heights.tolist())):
                half = 0.5 * float(np.hypot(*(nodes_xy[b] - nodes_xy[a])))
                law = soil if not isinstance(soil, dict) else soil[self.mesh.region_names[int(self.mesh.regions[cell])]]
                up = max(0.0, -(normals[e, 0] * gx + normals[e, 1] * gy))
                for n in (a, b):
                    share[n] = share.get(n, 0.0) + half
                    weighted[n] = weighted.get(n, 0.0) + half * d
                    gamma[n] = gamma.get(n, 0.0) + half * up
                    load[n] = load.get(n, 0.0) + half * q[:, e]
                    crit[n] = max(crit.get(n, -1.0), float(law.water_content(pressure_head=np.array([hcrit]))[0]))
                    ks = float(law.conductivity(pressure_head=np.array([0.0]))[0])
                    if n not in law_of or ks > law_of[n][0]:
                        law_of[n] = (ks, law)
            excess, episodes, tallest = 0.0, 0, 0.0
            at_risk, under, shortest = 0.0, 0, float("inf")
            for j, n in enumerate(nodes.tolist()):
                if n not in share or n in held:
                    continue
                d = weighted[n] / share[n]
                g = gamma[n] / share[n]
                wet = float(theta[0, n])
                for k in range(1, len(st)):
                    if st[k, j] == -1 and st[k - 1, j] != -1:
                        excess += share[n] * d * max(wet - crit[n], 0.0)
                        episodes += 1
                        tallest = max(tallest, d)
                        wet = float(theta[k, n])
                    else:
                        wet = max(wet, float(theta[k, n]))
                    demand = -float(load[n][k - 1]) / share[n]
                    if st[k, j] != 0 or demand <= 0:
                        continue
                    z = supply_height(law_of[n][1], float(heads[k, n]), hcrit, g, demand)
                    if z < 0.5 * d:
                        at_risk += share[n] * demand * float(dt[k - 1])
                        under += 1
                        shortest = min(shortest, z)
                        tallest = max(tallest, d)
            if episodes == 0 and under == 0:
                continue
            amount = evaporated(s, False, [bname])
            bound = EVAPORATION_RULE_RANGE[1] * excess
            risk = bound + at_risk
            relative = risk / (amount - risk) if amount > risk else float("inf")
            out[bname] = {"estimated_excess": excess, "excess_bound": bound, "at_risk": at_risk, "evaporated": amount,
                          "relative_excess": relative, "top_element_height": tallest, "episodes": episodes,
                          "under_resolved_node_steps": under,
                          "smallest_supply_height": shortest if under else None}
        return out

    def check_evaporation_resolution(self):
        """W-RICHARDS-EVAPORATION-RESOLUTION at an atmospheric name whose evaporated amount the surface elements may
        overstate by more than EVAPORATION_EXCESS_LIMIT (evaporation_excess), else I-RICHARDS-EVAPORATION-RESOLUTION
        with its size."""
        _name, _p, path = _entry(self.doc)
        low, high = EVAPORATION_RULE_RANGE
        for bname, r in self.evaporation_excess().items():
            rel = r["relative_excess"]
            size = "more than the amount less it" if not math.isfinite(rel) else f"{100 * rel:.3g} % of the rest"
            parts = []
            if r["episodes"]:
                parts.append(f"{r['episodes']} node episode(s) reached the critical head after the top element dried "
                             f"whole, which adds up to {r['excess_bound']:.4g} m^2 per m (the measured rule, first "
                             f"order in the element height: the true excess was {low:g} to {high:g} times its "
                             f"estimate {r['estimated_excess']:.4g} m^2 per m)")
            if r["under_resolved_node_steps"]:
                parts.append(f"at {r['under_resolved_node_steps']} node-step(s) the surface evaporated the whole "
                             f"potential while a steady upward flux at that rate would reach the critical head within "
                             f"{r['smallest_supply_height']:.3g} m, less than half the element there, so a resolved "
                             f"surface would be limited: {r['at_risk']:.4g} m^2 per m of evaporation at risk")
            base = (f"the evaporated amount of {bname!r}, {r['evaporated']:.4g} m^2 per m on surface elements up to "
                    f"{r['top_element_height']:.4g} m high, may be too high by up to "
                    f"{r['excess_bound'] + r['at_risk']:.4g} m^2 per m ({size}): " + "; ".join(parts))
            if rel > EVAPORATION_EXCESS_LIMIT:
                _note(self.doc, "W-RICHARDS-EVAPORATION-RESOLUTION", f"{path}.{ATMOSPHERIC_KEY}.{bname}",
                      f"{base}; refine the elements at that surface (the excess is first order in their height), or "
                      "set resolution_check, which compares the evaporated amount on a refined mesh")
            else:
                _note(self.doc, "I-RICHARDS-EVAPORATION-RESOLUTION", f"{path}.{ATMOSPHERIC_KEY}.{bname}", base)

    def sign_changes(self) -> dict:
        """``{name: steps}`` of each atmospheric name whose table potential R - E changes sign strictly inside a step
        (the engine sees only its step mean; approved answer 9)."""
        if self.steady:
            return {}
        _name, p, _path = _entry(self.doc)
        out = {}
        gravity = tuple(float(v) for v in p["gravity_direction"])
        for bname, entry in (p.get(ATMOSPHERIC_KEY) or {}).items():
            factors = sorted({float(f) for f in np.round(rain_factor(outward_normals(self.mesh, bname), gravity), 12)})
            steps = sign_change_steps(atmospheric_potential(entry, gravity), self.solved.time, factors)
            if steps:
                out[bname] = steps
        return out

    def sign_change_note(self):
        """One line naming the atmospheric names and the steps inside which R - E changes sign, or None."""
        found = self.sign_changes()
        if not found:
            return None
        parts = "; ".join(f"{b!r} at step(s) {', '.join(str(k) for k in steps)}" for b, steps in found.items())
        return (f"rain minus evaporation changes sign inside a step on {parts}: each step takes only the mean of "
                "the potential over the step, so a step from rain to evaporation sees their net; put a study time at "
                "the table's change to see each")

    def check_substeps(self):
        """``I-RICHARDS-SUBSTEPS`` when some interval was solved in more than one substep (transient)."""
        if self.steady:
            return
        _name, _p, path = _entry(self.doc)
        sub = np.asarray(self.solved.substeps, dtype=int)
        halved = [k for k in range(1, len(sub)) if sub[k] > 1]
        if not halved:
            return
        t = np.asarray(self.solved.time, dtype=float)
        _note(self.doc, "I-RICHARDS-SUBSTEPS", path,
              f"{len(halved)} of {len(sub) - 1} steps were solved in substeps (at most {int(sub.max())} in one step, "
              f"first at t = {float(t[halved[0]]):.6g} s); their rates are the dt-weighted means of the substeps. "
              "Modified Picard can alternate for a strong flux into dry soil; nonlinear_solver \"newton\" may avoid "
              "the halving.")

    def check_front(self):
        """``W-RICHARDS-FRONT-RESOLUTION`` where the infiltrated amount of a boundary with a given head is estimated more than
        ``richards_front.LIMIT`` off, and ``I-RICHARDS-FRONT-NOT-JUDGED`` at the physics entry when water enters unsaturated soil
        elsewhere, or a soil that the front has passed leaves the estimate unsure; neither where the document's resolution check compared the amount (review 4, post hoc)."""
        from . import richards_front
        _name, p, path = _entry(self.doc)
        if self.front_judged() or not self.infiltrates_unsaturated():
            return
        for name, front in self.fronts.items():
            if richards_front.total(front) > richards_front.LIMIT:
                key = "prescribed_pressure_head" if name in (p.get("prescribed_pressure_head") or {}) else LEVEL_KEY
                message = richards_front.text(name, front)
                _note(self.doc, "W-RICHARDS-FRONT-RESOLUTION", f"{path}.{key}.{name}", f"{message[0].upper()}{message[1:]}; the "
                      "water balance does not reveal this error. The estimate is rough, in three of four cases between half and twice "
                      "the error: to check it set resolution_check: true, which solves once more on a finer mesh with half the steps "
                      "and compares.")
        for name, front in self.fronts.items():
            if richards_front.unsure(front):
                message = richards_front.unsure_text(name, front)
                _note(self.doc, "I-RICHARDS-FRONT-NOT-JUDGED", path, f"{message[0].upper()}{message[1:]}.")
        note = self.unjudged_front()
        if note is not None:
            _note(self.doc, "I-RICHARDS-FRONT-NOT-JUDGED", path, note[0].upper() + note[1:] + ".")

    def check_steps(self):
        """The step check (registered before the code). Off, a transient run carries ``I-RICHARDS-STEP-NOT-JUDGED``
        at the physics entry. On, the engine's step-check sentences become ``W-RICHARDS-STEP-ERROR`` (an estimate
        above STEP_CHECK_LIMIT) or ``I-RICHARDS-STEP-NOT-JUDGED`` (the check could not compare) at ``step_check``."""
        if self.steady:
            return
        from galerkin.richards import STEP_CHECK_NOT_JUDGED, STEP_CHECK_SENTENCE
        _name, p, path = _entry(self.doc)
        if not p.get("step_check"):
            _note(self.doc, "I-RICHARDS-STEP-NOT-JUDGED", path,
                  "The time-step error of this run is not judged; set step_check: true, which solves once more with "
                  "every step halved, returns that run and estimates its time-step error (about three times the "
                  "work).")
            return
        at = f"{path}.step_check"
        for sentence in self.solved.warnings:
            if sentence.startswith(STEP_CHECK_SENTENCE):
                _note(self.doc, "W-RICHARDS-STEP-ERROR", at, sentence[0].upper() + sentence[1:] + ".")
            elif sentence.startswith(STEP_CHECK_NOT_JUDGED):
                _note(self.doc, "I-RICHARDS-STEP-NOT-JUDGED", at, sentence[0].upper() + sentence[1:] + ".")

    @functools.cached_property
    def fronts(self) -> dict:
        """The fronts whose error is estimated (``richards_front.fronts``); none in a steady run."""
        from . import richards_front
        return {} if self.steady else richards_front.fronts(self)

    def unjudged_front(self):
        """The note on the water that enters unsaturated soil without an estimate, or None."""
        if self.steady:
            return FRONT_NOTE
        p = _entry(self.doc)[1]
        given = {*(p.get("inward_volumetric_flux") or {}), *(p.get("rainfall_rate") or {})}
        entering = {n for n, c in self.solved.cumulative_inflow_per_depth.items() if float(np.max(c)) > 0} - set(self.fronts)
        return None if not entering else FRONT_FLUX_NOTE if entering <= given else FRONT_NOTE

    def engine_options(self) -> dict:
        """Every option as used: the document's, else the engine function's own default read from its signature now
        (``head_tolerance`` null is the engine's default, documented as 1e-8 m)."""
        keys = STEADY_OPTIONS if self.steady else TRANSIENT_OPTIONS
        parameters = inspect.signature(engine_function(self.steady)).parameters
        return {k: self.solver_arguments[k] if k in self.solver_arguments else parameters[k].default for k in keys}

    # -- fields ------------------------------------------------------------------------------------------------

    def seepage_active(self) -> np.ndarray:
        """(S+1, N) (steady: (N,)) bool, true at an active seepage node."""
        s = self.solved
        n = len(self.mesh.nodes)
        shape = (n,) if self.steady else (len(s.time), n)
        out = np.zeros(shape, dtype=bool)
        for tag, nodes in s.seepage_nodes.items():
            out[..., np.asarray(nodes, dtype=int)] |= np.asarray(s.seepage_active[tag], dtype=bool)
        return out

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64)}
        if self.mesh.regions is not None:
            out["triangle_regions"] = np.asarray(self.mesh.regions, dtype=np.int64)
        if not self.steady:
            out["time"] = np.asarray(s.time, dtype=float)
        out["pressure_head"] = np.asarray(s.pressure_head, dtype=float)
        out["hydraulic_head"] = out["pressure_head"] + self.elevation()
        out["water_content"] = np.asarray(s.water_content, dtype=float)
        out["degree_of_saturation"] = np.asarray(s.saturation, dtype=float)
        out["darcy_velocity"] = np.asarray(s.darcy_flux, dtype=float)
        out["seepage_active"] = self.seepage_active()
        if self.solved.atmospheric_nodes:                       # documents without one keep their fields
            out["atmospheric_state"] = self.atmospheric_state()
        if self.solute is not None:
            out.update(richards2d_solute.field_arrays(self.solute))
        return out

    def elevation(self) -> np.ndarray:
        """(N,) m: each node's elevation z = -g_hat . x along -gravity_direction from the coordinate origin, the level
        water_level_elevation counts from (0 with gravity_direction [0, 0])."""
        _name, p, _path = _entry(self.doc)
        gx, gy = (float(v) for v in p["gravity_direction"])
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        return -(nodes[:, 0] * gx + nodes[:, 1] * gy)

    def atmospheric_state(self) -> np.ndarray:
        """(S+1, N) (steady: (N,)) int8: 0 flux (and every node not on an atmospheric name), 1 ponded, -1 limited."""
        s = self.solved
        n = len(self.mesh.nodes)
        out = np.zeros((n,) if self.steady else (len(s.time), n), dtype=np.int8)
        for tag, nodes in s.atmospheric_nodes.items():
            out[..., np.asarray(nodes, dtype=int)] = np.asarray(s.atmospheric_state[tag], dtype=np.int8)
        return out

    def field_specs(self) -> dict:
        a = self.arrays()
        t = "" if self.steady else "times_"
        timed = {} if self.steady else {"time_axis": "time"}
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes",
                                    "shape": list(a["node_coordinates"].shape), "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": list(a["triangles"].shape)}}
        if "triangle_regions" in a:
            out["triangle_regions"] = {"quantity": None, "location": "triangles",
                                       "shape": list(a["triangle_regions"].shape)}
        if not self.steady:
            out["time"] = {"quantity": "time", "location": "times", "shape": list(a["time"].shape)}
        for key in ("pressure_head", "hydraulic_head", "water_content", "degree_of_saturation"):
            out[key] = {"quantity": key, "location": t + "nodes", "shape": list(a[key].shape), **timed}
        out["darcy_velocity"] = {"quantity": "darcy_velocity", "location": t + "triangles",
                                 "shape": list(a["darcy_velocity"].shape), "components": ["x", "y"], **timed}
        out["seepage_active"] = {"quantity": None, "location": t + "nodes", "shape": list(a["seepage_active"].shape),
                                 **timed}
        if "atmospheric_state" in a:
            out["atmospheric_state"] = {"quantity": None, "location": t + "nodes",
                                        "shape": list(a["atmospheric_state"].shape), **timed}
        if "concentration" in a:
            out["concentration"] = {"quantity": "concentration", "location": t + "nodes",
                                    "shape": list(a["concentration"].shape),
                                    "components": list(self.solute.concentration), **timed}
        return out

    # -- summary and log ---------------------------------------------------------------------------------------

    def seepage_summary(self) -> dict:
        s = self.solved
        out = {}
        for tag, nodes in s.seepage_nodes.items():
            active = np.asarray(s.seepage_active[tag], dtype=bool)
            if self.steady:
                out[tag] = {"nodes": int(len(nodes)), "active_nodes": int(active.sum())}
                continue
            counts = [int(c) for c in active.sum(axis=1)]
            first = next((k for k, c in enumerate(counts) if c > 0), None)
            out[tag] = {"nodes": int(len(nodes)), "active_nodes": counts,
                        "first_active_time": (None if first is None else
                                              results_common.value_object(float(s.time[first]), "time"))}
        return out

    def atmospheric_summary(self) -> dict:
        """``{name: row}``: the engine's atmospheric arrays, unchanged (counts per instant, rates and the cumulative
        runoff)."""
        vo, ta = results_common.value_object, results_common.tagged_array
        s = self.solved
        out = {}
        for tag, nodes in s.atmospheric_nodes.items():
            st = np.asarray(s.atmospheric_state[tag])
            names = (("potential_inward_volumetric_flow_rate_per_depth", s.potential_inflow_rate_per_depth),
                     ("runoff_volumetric_flow_rate_per_depth", s.runoff_rate_per_depth),
                     ("unmet_evaporation_volumetric_flow_rate_per_depth", s.unmet_evaporation_rate_per_depth))
            if self.steady:
                row = {"nodes": int(len(nodes)), "ponded_nodes": int(np.sum(st == 1)),
                       "limited_nodes": int(np.sum(st == -1))}
                row.update({key: vo(float(v[tag]), key) for key, v in names})
            else:
                row = {"nodes": int(len(nodes)), "ponded_nodes": [int(c) for c in np.sum(st == 1, axis=1)],
                       "limited_nodes": [int(c) for c in np.sum(st == -1, axis=1)]}
                row.update({key: ta(v[tag], key) for key, v in names})
                row["runoff_fluid_volume_per_depth"] = ta(s.cumulative_runoff_per_depth[tag],
                                                          "runoff_fluid_volume_per_depth")
            out[tag] = row
        return out

    def water_level_summary(self) -> dict:
        """``{name: row}``: held nodes, seepage nodes, the seepage part of the outflow and the active nodes, from the
        engine's arrays."""
        vo, ta = results_common.value_object, results_common.tagged_array
        s = self.solved
        out = {}
        for tag, held in s.water_level_held.items():
            held = np.asarray(held, dtype=bool)
            active = np.asarray(s.seepage_active[tag], dtype=bool)
            key = "seepage_volumetric_flow_rate_per_depth"
            if self.steady:
                out[tag] = {"held_nodes": int(held.sum()), "seepage_nodes": int(len(s.seepage_nodes[tag])),
                            key: vo(float(s.seepage_outflow_rate_per_depth[tag]), key),
                            "active_nodes": int(active.sum())}
            else:
                out[tag] = {"held_nodes": [int(c) for c in held.sum(axis=1)],
                            "seepage_nodes": int(len(s.seepage_nodes[tag])),
                            key: ta(s.seepage_outflow_rate_per_depth[tag], key),
                            "active_nodes": [int(c) for c in active.sum(axis=1)]}
        return out

    def ponding_summary(self) -> dict:
        vo = results_common.value_object
        out = {}
        for bname, r in self.ponding().items():
            item = {"key": r["key"], "maximum_pressure_head": vo(r["maximum_pressure_head"], "maximum_pressure_head")}
            if not self.steady:
                item["first_time"] = vo(r["first_time"], "time")
                item["steps"] = int(r["steps"])
            out[bname] = item
        return out

    def infiltrates_unsaturated(self) -> bool:
        """Whether water enters the body through some tag while some node is unsaturated (h < 0) in the run."""
        s = self.solved
        heads = np.asarray(s.pressure_head)
        if self.steady:
            entering = any(float(q) < 0 for q in s.outward_flow_rate_per_depth.values())
        else:
            entering = any(float(np.max(c)) > 0 for c in s.cumulative_inflow_per_depth.values())
        return bool(entering and np.min(heads) < 0)

    def front_judged(self) -> bool:
        """Whether the resolution check compared the infiltrated amount (the front's resolution was judged)."""
        r = self.resolution
        return bool(r and r.get("applicable") and "coarse" in r
                    and "the infiltrated amount" not in r.get("not_judged", ()))

    def front_note(self):
        """FRONT_NOTE when the run takes water into unsaturated soil, else None; with the resolution check, its
        result instead (amendment 4)."""
        if not self.infiltrates_unsaturated():
            return None
        if self.front_judged():
            relative = self.resolution["relative_change"]
            limit = f"{100 * RESOLUTION_CHANGE_LIMIT:g} %"
            verdict = (f"the change stayed below {limit}" if relative <= RESOLUTION_CHANGE_LIMIT
                       else f"the change exceeds {limit} (W-RICHARDS-RESOLUTION)")
            return (f"front resolution check: {verdict}: the infiltrated amount changes by {100.0 * relative:.3g} % on "
                    f"the same document with the mesh refined once and the time steps halved; {RESOLUTION_ERROR_NOTE}")
        from . import richards_front
        parts = [(richards_front.unsure_text if richards_front.unsure(front) else richards_front.text)(name, front)
                 for name, front in self.fronts.items()]
        return "; ".join([*parts, *([note] if (note := self.unjudged_front()) else [])])

    def result_lines(self) -> list:
        s = self.solved
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles"]
        if self.steady:
            lines[0] += f"; steady (Newton, {int(s.iterations)} iterations)"
            lines.append(f"stored water {float(s.stored_water_per_depth):.8g} m^2 per m")
            for tag, q in s.outward_flow_rate_per_depth.items():
                lines.append(f"{tag}: outward flow {float(q):.8g} m^2/s per m")
            lines.append(f"balance residual {float(s.balance_residual):.3g}")
            for tag in s.atmospheric_nodes:
                lines.append(f"{tag}: potential inflow {float(s.potential_inflow_rate_per_depth[tag]):.8g}, runoff "
                             f"{float(s.runoff_rate_per_depth[tag]):.8g}, evaporation deficit "
                             f"{float(s.unmet_evaporation_rate_per_depth[tag]):.8g} m^2/s per m")
            if self.front_note():
                lines.append(self.front_note())
            return lines
        sub = np.asarray(s.substeps, dtype=int)
        lines[0] += (f"; {len(s.time) - 1} steps to {float(s.time[-1]):.8g} s "
                     f"({int(np.sum(sub[1:] > 1))} solved in substeps)")
        lines.append(f"stored water {float(s.stored_water_per_depth[-1]):.8g} m^2 per m at the last time")
        for tag, q in s.outward_flow_rate_per_depth.items():
            lines.append(f"{tag}: outward flow {float(q[-1]):.8g} m^2/s per m at the last time; cumulative inflow "
                         f"{float(s.cumulative_inflow_per_depth[tag][-1]):.8g} m^2 per m")
        lines.append(f"largest |fluid balance residual| {float(np.max(np.abs(s.mass_balance_residual))):.3g}")
        for tag in s.atmospheric_nodes:
            lines.append(f"{tag}: potential inflow {float(s.potential_inflow_rate_per_depth[tag][-1]):.8g}, runoff "
                         f"{float(s.runoff_rate_per_depth[tag][-1]):.8g}, evaporation deficit "
                         f"{float(s.unmet_evaporation_rate_per_depth[tag][-1]):.8g} m^2/s per m at the last time; "
                         f"cumulative runoff {float(s.cumulative_runoff_per_depth[tag][-1]):.8g} m^2 per m")
        if self.sign_change_note():
            lines.append(self.sign_change_note())
        if self.front_note():
            lines.append(self.front_note())
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solved
        name, _p, _path = _entry(doc)
        names = list(self.mesh.region_names or [])
        regions = np.asarray(self.mesh.regions) if self.mesh.regions is not None else None
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "region_names": names,
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(names)} if self.region_materials is not None else {},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "other_boundaries": "no flow",
               "study_type": "single" if self.steady else "transient"}
        rates = s.outward_flow_rate_per_depth
        if self.steady:
            out["fluid_volume_per_depth"] = vo(float(s.stored_water_per_depth), "fluid_volume_per_depth")
            out["outward_volumetric_flow_rate_per_depth"] = {
                t: vo(float(q), "outward_volumetric_flow_rate_per_depth") for t, q in rates.items()}
            out["balance_residual"] = vo(float(s.balance_residual), "balance_residual")
            out["iteration_count"] = int(s.iterations)
            out["seepage_passes"] = int(s.seepage_passes)
            out["maximum_pressure_head"] = {t: vo(float(h), "maximum_pressure_head")
                                            for t, h in s.max_flux_tag_head.items()}
        else:
            out["time"] = ta(s.time, "time")
            out["steps"] = int(len(s.time) - 1)
            out["substep_count"] = [int(k) for k in s.substeps]
            out["iteration_count"] = [int(k) for k in s.iterations]
            out["seepage_passes"] = [int(k) for k in s.seepage_passes]
            out["fluid_volume_per_depth"] = ta(s.stored_water_per_depth, "fluid_volume_per_depth")
            out["outward_volumetric_flow_rate_per_depth"] = {
                t: ta(q, "outward_volumetric_flow_rate_per_depth") for t, q in rates.items()}
            out["cumulative_inflow_per_depth"] = {t: ta(q, "cumulative_inflow_per_depth")
                                                  for t, q in s.cumulative_inflow_per_depth.items()}
            out["fluid_balance_residual"] = ta(s.mass_balance_residual, "fluid_balance_residual")
            out["fluid_balance_step_residual"] = ta(s.mass_balance_step_residual, "relative_conservation_residual")
            out["maximum_pressure_head"] = {t: ta(h, "maximum_pressure_head") for t, h in s.max_flux_tag_head.items()}
        out["seepage"] = self.seepage_summary()
        out["ponding"] = self.ponding_summary()
        if s.atmospheric_nodes:                                 # documents without these keys keep their summary
            out["atmospheric"] = self.atmospheric_summary()
        if s.water_level_nodes:
            out["water_level"] = self.water_level_summary()
        if self.sign_change_note():
            out["atmospheric_sign_change_note"] = self.sign_change_note()
        out["front_resolution"] = float(s.front_resolution)
        out["front_conductivity_ratio"] = float(s.front_conductivity_ratio)
        out["front_resolution_judged"] = self.front_judged()
        if self.fronts:
            from . import richards_front
            out["estimated_infiltration_error"] = {n: richards_front.total(f) for n, f in self.fronts.items()}
        if self.front_note():
            out["front_resolution_note"] = self.front_note()
        if self.resolution is not None:
            r = dict(self.resolution)
            if r.get("applicable"):
                unit = "fluid_volume_per_depth" if not self.steady else "outward_volumetric_flow_rate_per_depth"
                for key in ("coarse", "refined", "evaporated_coarse", "evaporated_refined"):
                    if key in r:
                        r[key] = vo(r[key], unit)
                for key in ("head_change", "head_scale"):
                    if key in r:
                        r[key] = vo(r[key], "pressure_head")
                r["meaning"] = RESOLUTION_ERROR_NOTE
            out["resolution_check"] = r
        out["engine_warnings"] = list(s.warnings)
        if getattr(s, "step_check", None) is not None:
            c = s.step_check
            out["step_check"] = {
                "steps_asked": c["steps_asked"], "steps_solved": c["steps_solved"],
                "note": (f"the results are those of the run with the {c['steps_asked']} steps asked for halved "
                         f"({c['steps_solved']} steps), solved for the check; without step_check the run takes "
                         "the steps asked for and gives a different answer"),
                "estimates": {k: v for k, v in c["estimates"].items()}, "largest_estimate": c["largest_estimate"],
                "limit": c["limit"], "advised_steps": c["advised_steps"], "not_judged": c["not_judged"],
                "intervals_halved_as_far_by_the_run": c["intervals_halved_as_far_by_the_run"],
                "same_step_shares": {k: v for k, v in c["same_step_shares"].items()}}
        if self.solute is not None:
            out["solute"] = richards2d_solute.summary(self.solute, vo, ta)
        out["engine_options"] = self.engine_options()
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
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
    doc.validate()
    name, p, path = _entry(doc)
    steady = is_steady(doc)
    parts = []
    for key in BOUNDARY_KEYS:
        if p.get(key):
            parts.append(f"{key} on " + ", ".join(p[key]))
    g = p["gravity_direction"]
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {TYPE}, {'steady' if steady else 'transient'} variably saturated flow (Richards "
             f"equation, P1), per metre of depth; gravity_direction [{float(g[0]):g}, {float(g[1]):g}]",
             f"  {'; '.join(parts) or 'no boundary condition'}; other boundaries no flow"]
    if not steady:
        times = doc.si["study"]["time"]
        lines.append(f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s (backward Euler)")
    lines.append("  mesh: " + (f"subdivision_count {doc.si['mesh']['subdivision_count']}" if is_rectangle(doc)
                               else f"element_size {common.shown(doc, 'mesh.element_size')}"))
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=84,
    validate=validate, run=run, summary=summary_text, result_types=(Richards2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of flow.richards2d; use run(document)",
    slots=richards_slots(), forms_03=frozenset({"rect", "v1"}), refuse_03=_refuse_03))
