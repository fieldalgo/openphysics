# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.compressible2d``: 2D compressible inviscid flow of an ideal gas (the Euler equations), as a document.

A format 0.3 document with one version 1 component of dimension ``2d`` (planar, per metre of depth) or
``axisymmetric`` ((r, z), no swirl, totals over the full revolution; the side on r = 0 is the symmetry axis, which
takes no condition), meshed by
``mesh.element_size`` on the region route of ``flow.stokes2d`` (``thermal_regions.build_region_mesh_03``), is solved
by ``galerkin.compressible_flow.solve_compressible_flow_2d``: cell-centred finite volumes, one value per triangle,
explicit SSP Runge-Kutta 3 time stepping. Study ``single`` is the steady use (march to the entry's ``end_time`` and
keep the last state); study ``transient`` keeps the state at its times, the last of which is the end time.

The gas is one material record with ``heat_capacity_ratio`` and ``specific_gas_constant`` (every region the same
local record). The entry gives the initial state (``initial``, or ``initial_per_region``), the boundary maps
``supersonic_inflow``, ``supersonic_outflow``, ``subsonic_inflow``, ``subsonic_outflow``, ``slip_wall`` and
``periodic``, each mapped one to one to an engine condition, the ``scheme`` (the engine's defaults), ``end_time``,
``max_steps``, ``maximum_cell_steps`` and ``accept``. Every boundary (domain sides, ``outer``, ``boundary_tags``) is
in exactly one map; there is no default wall.

Misuse of the in- and outflow conditions: what the document alone proves is an error before meshing (on a domain
side) or after meshing and before the first step (any boundary); what depends on the evolving flow is a warning from
the engine's misuse counts, per boundary tag. The predicted step count and work are reported before the first step
(``I-EXPLICIT-COST``), warned above 2e5 steps or 2e8 cell-steps and refused above ``maximum_cell_steps``.

A single (steady) study is judged by its last tenth: misuse that ended before it is ``I-STARTUP-MISUSE``, and
``W-NOT-STEADY`` warns when the boundaries' mass flow or force still drift or oscillate there (``steady_measures``);
a single study in which no inflow is possible is refused (``no_inflow``).

The viscous keys (``no_slip_wall`` and the transport keys) are refused by name: they need the engine's viscous stage.
Headless (Python and the CLI). See docs/packages/simcase/compressible_flow2d.md.
"""

from __future__ import annotations

import math
import re
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register

PHYSICS = "flow.compressible2d"
KIND_NAME = "compressible_flow2d"
RESULT_FORMAT = "flow.compressible2d-result-v1"
FIELD_LAYOUT = "compressible2d-p0-v1"
#: (planar, axisymmetric) field layouts: the totals of an axisymmetric run are over the revolution
FIELD_LAYOUTS = {"2d": FIELD_LAYOUT, "axisymmetric": "compressible-axisymmetric-p0-v1"}
ENGINE = "galerkin.compressible_flow.solve_compressible_flow_2d"

#: the boundary maps, in the order the engine's conditions are built
MAPS = ("supersonic_inflow", "supersonic_outflow", "subsonic_inflow", "subsonic_outflow", "slip_wall", "periodic")
#: the maps that are lists of boundary names (the others are objects keyed by boundary, ``periodic`` a list of pairs)
LIST_MAPS = ("supersonic_outflow", "slip_wall")
STATE_KEYS = ("mass_density", "velocity", "pressure")
#: the engine's defaults of the scheme, echoed in defaults_applied
SCHEME_DEFAULTS = {"courant_number": 0.5, "riemann_solver": "hllc", "carbuncle_remedy": True,
                   "reconstruction": "linear", "limiter": "venkatakrishnan"}
#: the engine's five boundary-misuse counts, read from its result per boundary tag
MISUSE_COUNTS = ("extrapolated_inflow_edge_stages", "clipped_inflow_edge_stages",
                 "ignored_outflow_pressure_edge_stages", "outflow_backflow_edge_stages", "shocked_inflow_edge_stages")
#: count -> (warning code, map) of the run-time misuse warnings
MISUSE_WARNINGS = {"extrapolated_inflow_edge_stages": ("W-EXTRAPOLATED-INFLOW", "supersonic_outflow"),
                   "clipped_inflow_edge_stages": ("W-INFLOW-CLIPPED", "subsonic_inflow"),
                   "ignored_outflow_pressure_edge_stages": ("W-OUTFLOW-PRESSURE-IGNORED", "subsonic_outflow"),
                   "outflow_backflow_edge_stages": ("W-OUTFLOW-BACKFLOW", "subsonic_outflow"),
                   "shocked_inflow_edge_stages": ("W-INFLOW-SHOCKED", "supersonic_inflow")}
ENTERING = 1e-3              # inward speed over the sound speed that counts as gas entering (the engine's)
LOW_MACH = 0.2               # the engine's low-Mach bound
DISTURBED_RATIO = 1.2        # the engine's bound of a disturbed supersonic inflow edge (disturbed_inflow_by_tag)
WEAK_SHOCK_RATIO = 1.3       # below this pressure ratio a jump is weak for the default limiter
#: W-STAGNATION-LOW: a stagnation cell of a wall that a supersonic stream meets head on is further than this from
#: Rayleigh's pitot pressure of the inflow, either way (between the 1 % that counts as right and the 5 % that counts as
#: wrong; the engine's front_stagnation_by_tag)
STAGNATION_TOLERANCE = 0.03
#: ... and this for the cells at the corner of the axis (or a symmetry wall) and the face, which scatter by 1-4 % on
#: right runs (the cells near a vertex read off); the landing rule is 5 %
STAGNATION_CORNER_TOLERANCE = 0.05
#: ... and this for the cells at a tilted nose (a wall blunter than the attached-shock limit, not head on), where the
#: cell at the axis reads about 4.5 % low even on a fine mesh (chosen on fine runs before judging, A7)
STAGNATION_NOSE_TOLERANCE = 0.08
HELD_BAND = 1.03             # with the carbuncle remedy, a back pressure up to ~1.03 x the normal-shock pressure
                             # leaves the shock held at the exit (the engine page's Limitations)
SECONDS_PER_CELL_STEP = 4.8e-6   # the Euler rate of the engine page's R1 at h = 1/400 (84 s, 16,000 triangles)
WARN_STEPS = 200_000
WARN_CELL_STEPS = 200_000_000
DEFAULT_MAXIMUM_CELL_STEPS = 2_000_000_000
MAXIMUM_TIMES = 20_001
#: a steady (single) study is judged on its last tenth: misuse there is warned, earlier misuse is start-up
STEADY_FRACTION = 0.1
#: W-NOT-STEADY: the drift of the window means and the domain's mass storage, over the last two tenths, and the
#: range inside the last tenth (peak to peak), each against the largest boundary value of the last tenth
STEADY_DRIFT = 1e-2
STEADY_AMPLITUDE = 2e-2
#: a steady verdict needs at least this many acoustic transits t_a = L / (|u| + a)_max (amendment 1 of the review)
ACOUSTIC_TRANSITS = 10
#: above this ratio of the run's largest |u| + c to the assumed one the words say that t_a was too long
SIGNAL_SPEED_RATIO = 2.0
#: the floor of a boundary's mass-flow scale, as a fraction of rho0 c0 L_open (amendment 2)
MASS_FLOW_FLOOR = 1e-6
STEP_FACTOR = 3              # max_steps default: 3 x the predicted steps ...
STEP_FACTOR_AT_REST = 6      # ... and 6 x when a region of the initial state is at rest (amendment 1, A4)
#: the viscous keys of the engine's stage 2, refused by name until it is merged
_VISCOUS = "needs the engine's viscous stage (galerkin.compressible_flow stage 2), which this release does not have"
VISCOUS_KEYS = ("no_slip_wall", "transport", "transport_model")
VISCOUS_MATERIAL_KEYS = ("dynamic_viscosity", "thermal_conductivity")
GAS_KEYS = ("heat_capacity_ratio", "specific_gas_constant")
_SIDE_NORMALS = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _refuse_at_run(message, path, code):
    """A refusal after meshing (before or during the engine's run): its text names the path and the code, as the
    command line prints it (``<path>: <message> (<code>)``)."""
    from physmat.units import Diagnostic
    from .diagnostics import DocumentError
    if code != "E-CONTRACT" and path and message.startswith(path + ": "):
        message = message[len(path) + 2:]
    raise DocumentError(message, diagnostics=[Diagnostic(code, path, message)])


def _absolute_pressure(at, value, what):
    """``E-DOMAIN`` at ``at`` unless ``value`` (Pa) is > 0: the document's pressures are absolute."""
    if not value > 0:
        _refuse(f"{at}: {what} must be > 0 Pa; pressures are absolute, not gauge (got {value:g} Pa)", at, "E-DOMAIN")


# ----------------------------------------------------------------------------- slots

def compressible_slots():
    """The physics slots of ``flow.compressible2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + PHYSICS + "}"
    obj = lambda pattern, **extra: {"pattern": f"{p}.{pattern}", "kind": "structural", "forms": ["OBJECT"], **extra}
    lst = lambda pattern, **extra: {"pattern": f"{p}.{pattern}", "kind": "structural", "forms": ["LIST"], **extra}
    q = lambda pattern, quantity, forms=("QS", "AV"), **extra: {"pattern": f"{p}.{pattern}", "kind": "quantity",
                                                                "quantity": quantity, "forms": list(forms), **extra}
    enum = lambda pattern, values, **extra: {"pattern": f"{p}.{pattern}", "kind": "enum", "values": list(values),
                                             **extra}
    out = [enum("type", [PHYSICS], required=True)]
    for at in ("initial", "initial_per_region.*"):
        out += [obj(at), q(f"{at}.mass_density", "initial_mass_density", required=True),
                q(f"{at}.velocity", "initial_velocity", ("SL", "TA"), required=True),
                q(f"{at}.pressure", "initial_pressure", required=True)]
    out += [obj("initial_per_region"),
            obj("supersonic_inflow"), obj("supersonic_inflow.*"),
            q("supersonic_inflow.*.mass_density", "mass_density", required=True),
            q("supersonic_inflow.*.prescribed_velocity", "prescribed_velocity", ("SL", "TA"), required=True),
            q("supersonic_inflow.*.pressure", "prescribed_pressure", required=True),
            lst("supersonic_outflow"), {"pattern": f"{p}.supersonic_outflow[]", "kind": "string"},
            obj("subsonic_inflow"), obj("subsonic_inflow.*"),
            q("subsonic_inflow.*.total_pressure", "total_pressure", required=True),
            q("subsonic_inflow.*.total_temperature", "total_temperature", required=True),
            q("subsonic_inflow.*.flow_direction", "flow_direction", ("SL",), required=True),
            obj("subsonic_outflow"), obj("subsonic_outflow.*"),
            q("subsonic_outflow.*.pressure", "prescribed_pressure", required=True),
            lst("slip_wall"), {"pattern": f"{p}.slip_wall[]", "kind": "string"},
            lst("periodic"), obj("periodic[]"),
            lst("periodic[].tags", required=True), {"pattern": f"{p}.periodic[].tags[]", "kind": "string"},
            q("periodic[].translation", "translation", ("SL", "TA"), required=True),
            obj("scheme", default={}, default_reason="the engine's scheme"),
            q("scheme.courant_number", "courant_number", ("BD", "AV"), default=SCHEME_DEFAULTS["courant_number"],
              default_reason="the engine's default Courant number"),
            enum("scheme.riemann_solver", ["hllc", "hlle"], default="hllc",
                 default_reason="the engine's default numerical flux"),
            {"pattern": f"{p}.scheme.carbuncle_remedy", "kind": "bool", "default": True,
             "default_reason": "the engine's default: HLLE on the edges of cells next to a pressure ratio above 1.5"},
            enum("scheme.reconstruction", ["linear", "constant"], default="linear",
                 default_reason="the engine's default: second order"),
            enum("scheme.limiter", ["venkatakrishnan", "barth_jespersen", "none"], default="venkatakrishnan",
                 default_reason="the engine's default limiter (see W-WEAK-SHOCK-LIMITER for weak shocks)"),
            q("end_time", "end_time"),
            q("max_steps", "maximum_steps", ("BC",), default=None,
              default_reason="absent: 3 x the predicted steps (6 x with a region at rest)"),
            q("maximum_cell_steps", "maximum_cell_steps", ("BC",), default=DEFAULT_MAXIMUM_CELL_STEPS,
              default_reason="the default limit of an explicit run's work (about 2.7 h at the Euler rate)")]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": f"{key} {_VISCOUS}"}
            for key in VISCOUS_KEYS]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {PHYSICS: list(GAS_KEYS)}}]
    return tuple(out + common.common_slots("compressible flow documents", True))


def _refuse_03(tree):
    """A compressible flow document has a version 1 block with one ``2d`` or ``axisymmetric`` component."""
    message = (f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 2d (planar) or "
               "axisymmetric ((r, z), no swirl)")
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", message)
    return None


def is_axisymmetric(doc):
    """The document's component is axisymmetric: (r, z) = (x, y), totals over the full revolution."""
    return doc.component.dimension == "axisymmetric"


def _on_axis_sides(doc):
    """The domain sides that touch the symmetry axis r = 0 (``bottom`` and ``top`` of an axisymmetric domain from
    r = 0), where an inflow with a radial velocity would put gas through the axis."""
    from .thermal_regions import handoff_03
    if not is_axisymmetric(doc) or handoff_03(doc).domain["xmin"] != 0:
        return ()
    return ("bottom", "top")


# ----------------------------------------------------------------------------- reading

def _note(doc, code, where, message, run_time=False):
    """Add a diagnostic once per (code, path); a warning the entry's ``accept`` names is acknowledged. A
    ``run_time`` warning (from the engine's counts or words) is added beside a load-time one at the same path
    (once per message)."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    found = Diagnostic(code, where, message)
    if any(d.code == found.code and d.path == found.path and (not run_time or d.message == found.message)
           for d in doc.diagnostics):
        return
    name = common.entry(doc)[0]
    reason = (((doc.data.get("physics") or {}).get(name, {}).get("accept")) or {}).get(code)
    doc.diagnostics.append(found if reason is None or not code.startswith("W-") else acknowledge(found, reason))


def gas(doc):
    """``(heat_capacity_ratio, specific_gas_constant, material name)`` of the document's one gas."""
    from .thermal_regions import handoff_03
    h = handoff_03(doc)
    used = [h.background.get("material")] + [r["material"] for r in h.regions() if r["material"] is not None]
    mname = used[0]
    record = (doc.si.get("materials") or {})[mname]
    return float(record["heat_capacity_ratio"]), float(record["specific_gas_constant"]), mname


def _state(record):
    """``(rho, u, v, p)`` in SI of an initial-state record."""
    return (float(record["mass_density"]), float(record["velocity"][0]), float(record["velocity"][1]),
            float(record["pressure"]))


def _initial_states(doc, mesh):
    """``{region: (rho, u, v, p)}`` of the mesh's regions."""
    names = list(mesh.region_names)
    return dict(zip(names, region_states(doc, names)))


def region_states(doc, region_names):
    """The initial state ``(rho, u, v, p)`` of each region of ``region_names``, in that order."""
    _name, p, _path = common.entry(doc)
    if p.get("initial") is not None:
        return [_state(p["initial"]) for _ in region_names]
    return [_state(p["initial_per_region"][r]) for r in region_names]


def _sound(state, g):
    return math.sqrt(g * state[3] / state[0])


def boundary_names_of(p):
    """``{boundary: (map, path)}`` of every name the entry's maps give a condition to (a periodic pair twice)."""
    out = {}
    for key in MAPS:
        value = p.get(key)
        if value is None:
            continue
        if key in LIST_MAPS:
            for i, b in enumerate(value):
                out.setdefault(b, []).append((key, f"{key}[{i}]"))
        elif key == "periodic":
            for i, pair in enumerate(value):
                for j, b in enumerate(pair["tags"]):
                    out.setdefault(b, []).append((key, f"periodic[{i}].tags[{j}]"))
        else:
            for b in value:
                out.setdefault(b, []).append((key, f"{key}.{b}"))
    return out


def required_boundaries(h):
    """The boundaries a document must give a condition to: the domain sides (but a side whose every edge a
    ``boundary_tags`` entry retags), ``outer`` when the component has a void, and the ``boundary_tags`` names."""
    from .thermal_regions import boundary_names, exterior_sides
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    gone = retagged_sides(h)
    return [*(b for b in exterior_sides(h)[1] if b not in gone), *tags]


def retagged_sides(h):
    """``{side: [tags]}`` of the domain sides whose every curve a ``boundary_tags`` entry gives another tag."""
    curves = [c for c in h.complex().curves if c.tag is not None]
    out = {}
    for b in _SIDE_NORMALS:
        on_side = [c for c in curves if f"domain.{b}" in c.provenance]
        if on_side and all(c.tag != b for c in on_side):
            out[b] = sorted({c.tag for c in on_side})
    return out


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{PHYSICS} takes a version 1 geometry block with exactly one 2d or axisymmetric component",
                "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {PHYSICS} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {PHYSICS} needs a background material (the gas); an obstacle is a "
                "void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {PHYSICS} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    _check_gas(doc, h, where)
    regions = sorted({"background"} | {r["name"] for r in h.regions() if r["material"] is not None})
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")
    end = _check_study(doc, p, path)
    states = _check_initial(doc, p, path, regions)
    g, R, _m = gas(doc)
    _check_boundaries(doc, h, p, path)
    _check_conditions(doc, p, path, g)
    _check_axisymmetric(doc, p, path)
    _check_sides(doc, p, path, g, states if p.get("initial") is not None else None)
    blocked = _check_no_inflow(doc, p, path, states)
    _check_low_mach(doc, p, path, g, R, blocked)
    _check_short_end_time(doc, p, path, g, R, states, end)
    _check_weak_shock(doc, p, path, states, g)


def _check_gas(doc, h, where):
    """One gas: every region's material is the same local record, with heat_capacity_ratio and
    specific_gas_constant; a ``physmat:`` reference and the viscous properties are refused by name."""
    from .thermal_regions import region_materials_table_03
    used = [h.background.get("material")] + [r["material"] for r in h.regions() if r["material"] is not None]
    names = list(dict.fromkeys(used))
    for mname in names:
        if mname.startswith("physmat:"):
            _refuse(f"{where}: {mname!r} is a library material; {PHYSICS} takes its gas as a local record in "
                    "materials (heat_capacity_ratio, specific_gas_constant)", "materials")
    if len(names) > 1:
        _refuse(f"{where}: the regions use the materials {names}; {PHYSICS} solves one gas: give every region the "
                "same material record", f"{where}.features")
    region_materials_table_03(doc, h, GAS_KEYS, f"{PHYSICS} (the ideal gas)", "gas properties")
    record = (doc.si.get("materials") or {}).get(names[0]) or {}
    for key in VISCOUS_MATERIAL_KEYS:
        if key in record:
            _refuse(f"materials.{names[0]}.{key}: {key} {_VISCOUS}", f"materials.{names[0]}.{key}")


def _check_study(doc, p, path):
    """The end time (s): the entry's ``end_time`` in study ``single``, the last study time in ``transient``."""
    from .transient_thermal_contract import study_times_03
    study = doc.si["study"]
    if study.get("type") == "transient":
        times = study_times_03(doc)
        if len(times) > MAXIMUM_TIMES:
            _refuse(f"study.time: {len(times):,} instants; at most {MAXIMUM_TIMES:,} are kept", "study.time",
                    "E-DOMAIN")
        if p.get("end_time") is not None:
            _refuse(f"{path}.end_time: a transient study ends at its last study time; leave end_time out",
                    f"{path}.end_time")
        if not times[-1] > 0:
            _refuse("study.time: the last time must be > 0", "study.time", "E-DOMAIN")
        return float(times[-1])
    if study != {"type": "single"}:
        _refuse(f'study: {PHYSICS} takes {{"type": "single"}} (march to end_time, keep the last state) or '
                '{"type": "transient", "time": ...}', "study.type")
    if p.get("end_time") is None:
        _refuse(f"{path}.end_time: a single study marches to the entry's end_time (for example \"3 ms\")",
                f"{path}.end_time", "E-KEY-MISSING")
    return float(p["end_time"])


def _check_initial(doc, p, path, regions):
    """Exactly one of ``initial`` and ``initial_per_region`` (every region once); density and pressure > 0.
    Returns ``{region: state}``."""
    one, per = p.get("initial"), p.get("initial_per_region")
    if (one is None) == (per is None):
        if one is None:
            _refuse(f"{path}.initial: give the initial state (initial, or initial_per_region with one state per "
                    f"region {regions})", f"{path}.initial", "E-KEY-MISSING")
        _refuse(f"{path}.initial_per_region: give initial or initial_per_region, not both",
                f"{path}.initial_per_region")
    if per is not None:
        for r in per:
            if r not in regions:
                _refuse(f"{path}.initial_per_region.{r}: {r!r} is not a material region (its regions: {regions})",
                        f"{path}.initial_per_region.{r}", "E-SELECTION-UNKNOWN")
        missing = [r for r in regions if r not in per]
        if missing:
            _refuse(f"{path}.initial_per_region: give a state for every region (missing {missing})",
                    f"{path}.initial_per_region", "E-KEY-MISSING")
    states = {}
    for r in regions:
        at, record = (f"{path}.initial", one) if one is not None else (f"{path}.initial_per_region.{r}", per[r])
        if len(record["velocity"]) != 2:
            _refuse(f"{at}.velocity: two components [x, y]", f"{at}.velocity", "E-VALUE-FORM")
        _absolute_pressure(f"{at}.pressure", float(record["pressure"]), "an initial pressure")
        states[r] = _state(record)
    return states


def _check_boundaries(doc, h, p, path):
    """Every boundary in exactly one map, every name a boundary of the component."""
    from .thermal_regions import boundary_names
    required = required_boundaries(h)
    tags, outside, inside = boundary_names(h)
    allowed = set(required) | tags
    named = boundary_names_of(p)
    _check_retagged_sides(h, named, path)
    axis = common.boundary_choices(h)[1] if is_axisymmetric(doc) else None
    for b, held in named.items():
        key, rel = held[0]
        at = f"{path}.{rel}"
        if axis is not None and b == axis:
            _refuse(f"{at}: {b!r} is the symmetry axis r = 0, which takes no condition in an axisymmetric document "
                    "(no flux crosses it); name the other boundaries only", at)
        if b in inside or b in outside:
            _refuse(f"{at}: {b!r} is a boundary selection; {PHYSICS} takes its conditions on the domain sides, outer "
                    "and the boundary_tags names (each boundary edge in exactly one condition)", at)
        if b not in allowed:
            _refuse(f"{at}: {b!r} is not a boundary of the component (its boundaries: {sorted(required)})", at,
                    "E-SELECTION-UNKNOWN")
        if len(held) > 1:
            _other_key, other_rel = held[1]
            _refuse(f"{path}.{other_rel}: {b!r} is also in {key}; give each boundary exactly one condition",
                    f"{path}.{other_rel}")
    missing = [b for b in required if b not in named]
    if missing:
        _refuse(f"{path}: the boundaries {missing} have no condition; give every boundary (the domain sides, outer "
                "and the boundary_tags names) one of supersonic_inflow, supersonic_outflow, subsonic_inflow, "
                "subsonic_outflow, slip_wall or periodic (there is no default wall)", path, "E-KEY-MISSING")
    for i, pair in enumerate(p.get("periodic") or []):
        at = f"{path}.periodic[{i}]"
        if len(pair["tags"]) != 2 or pair["tags"][0] == pair["tags"][1]:
            _refuse(f"{at}.tags: a periodic pair is two different boundaries", f"{at}.tags")
        if len(pair["translation"]) != 2:
            _refuse(f"{at}.translation: two components [x, y]", f"{at}.translation", "E-VALUE-FORM")


def _check_retagged_sides(h, named, path):
    """A domain side named in a map whose every curve a ``boundary_tags`` entry has retagged: its condition would
    reach no edge (the tag's condition holds them), so it is refused, as one edge under two names is."""
    gone = retagged_sides(h)
    for b, held in named.items():
        if b in gone:
            others = gone[b]
            at = f"{path}.{held[0][1]}"
            _refuse(f"{at}: every edge of the side {b!r} is under the boundary tag(s) {others} (boundary_tags), whose "
                    f"condition holds them, so this condition would reach no edge; give each boundary edge exactly "
                    f"one condition (remove {b!r} from {held[0][0]})", at)


def _check_conditions(doc, p, path, g):
    """The state of each ``supersonic_inflow`` (|u| >= c) and the direction of each ``subsonic_inflow``."""
    for b, s in (p.get("supersonic_inflow") or {}).items():
        at = f"{path}.supersonic_inflow.{b}"
        if len(s["prescribed_velocity"]) != 2:
            _refuse(f"{at}.prescribed_velocity: two components [x, y]", f"{at}.prescribed_velocity", "E-VALUE-FORM")
        _absolute_pressure(f"{at}.pressure", float(s["pressure"]), "an inflow pressure")
        rho, u, v, pr = float(s["mass_density"]), *map(float, s["prescribed_velocity"]), float(s["pressure"])
        c = math.sqrt(g * pr / rho)
        speed = math.hypot(u, v)
        if speed < c:
            m2 = (speed / c) ** 2
            t = pr / (rho * gas(doc)[1])
            p0 = pr * (1 + (g - 1) / 2 * m2) ** (g / (g - 1))
            t0 = t * (1 + (g - 1) / 2 * m2)
            _refuse(f"{at}: the state is subsonic (Mach {speed / c:.4g}): no edge can be a supersonic inlet, and "
                    "every variable would be fixed where a subsonic inlet takes three. Give it as a subsonic_inflow "
                    f"with total_pressure \"{p0:.6g} Pa\", total_temperature \"{t0:.6g} K\" and flow_direction "
                    f"[{u / speed if speed else 1:.6g}, {v / speed if speed else 0:.6g}]", at, "E-INFLOW-SUBSONIC")
    for b, s in (p.get("subsonic_outflow") or {}).items():
        _absolute_pressure(f"{path}.subsonic_outflow.{b}.pressure", float(s["pressure"]), "a back pressure")
    for b, s in (p.get("subsonic_inflow") or {}).items():
        _absolute_pressure(f"{path}.subsonic_inflow.{b}.total_pressure", float(s["total_pressure"]),
                           "a total pressure")
        at = f"{path}.subsonic_inflow.{b}.flow_direction"
        if len(s["flow_direction"]) != 2:
            _refuse(f"{at}: two components [x, y]", at, "E-VALUE-FORM")
        if math.hypot(*map(float, s["flow_direction"])) == 0:
            _refuse(f"{at}: a direction must be nonzero", at, "E-DOMAIN")


def _check_axisymmetric(doc, p, path):
    """An axisymmetric document: a periodic pair translates along z only, and an inflow on a side that touches the
    axis r = 0 has no radial component (gas would cross the axis)."""
    if not is_axisymmetric(doc):
        return
    for i, pair in enumerate(p.get("periodic") or []):
        if float(pair["translation"][0]) != 0.0:
            at = f"{path}.periodic[{i}].translation"
            _refuse(f"{at}: an axisymmetric periodic pair translates along z only ([0, dz]); a radial translation "
                    "does not map the flow onto itself", at, "E-DOMAIN")
    touching = _on_axis_sides(doc)
    for key, field_ in (("supersonic_inflow", "prescribed_velocity"), ("subsonic_inflow", "flow_direction")):
        for b, s in (p.get(key) or {}).items():
            if b in touching and float(s[field_][0]) != 0.0:
                at = f"{path}.{key}.{b}.{field_}"
                _refuse(f"{at}: the side {b!r} touches the symmetry axis r = 0, where an inflow with a radial "
                        f"component ({float(s[field_][0]):.6g}) would put gas through the axis; give [0, w]", at,
                        "E-INFLOW-DIRECTION")


def _inward(vector, normal):
    """The component of ``vector`` along the inward normal (-``normal``, ``normal`` outward)."""
    return -(vector[0] * normal[0] + vector[1] * normal[1])


def _check_sides(doc, p, path, g, states):
    """The load-time checks on straight domain sides: the subsonic inflow direction, the supersonic inflow's normal
    speed, and the uniform initial state (``states`` when ``initial`` is one state) at each outflow side."""
    for b, s in (p.get("subsonic_inflow") or {}).items():
        if b in _SIDE_NORMALS and _inward(tuple(map(float, s["flow_direction"])), _SIDE_NORMALS[b]) <= 0:
            at = f"{path}.subsonic_inflow.{b}.flow_direction"
            _refuse(f"{at}: {list(map(float, s['flow_direction']))} does not point into the domain through "
                    f"{b!r} (outward normal {list(_SIDE_NORMALS[b])})", at, "E-INFLOW-DIRECTION")
    for b, s in (p.get("supersonic_inflow") or {}).items():
        if b in _SIDE_NORMALS:
            state = (float(s["mass_density"]), *map(float, s["prescribed_velocity"]), float(s["pressure"]))
            _inflow_edges_note(doc, path, b, state, [_SIDE_NORMALS[b]], g)
    if states is None:
        return
    state = next(iter(states.values()))
    c = _sound(state, g)
    for i, b in enumerate(p.get("supersonic_outflow") or []):
        if b not in _SIDE_NORMALS:
            continue
        un = _inward(state[1:3], _SIDE_NORMALS[b])
        _extrapolated_check(doc, path, i, b, un, c, "the initial state")
    for b, s in (p.get("subsonic_outflow") or {}).items():
        if b not in _SIDE_NORMALS:
            continue
        un = _inward(state[1:3], _SIDE_NORMALS[b])
        _outflow_checks(doc, path, b, float(s["pressure"]), state, un, c, g, bool(p["scheme"]["carbuncle_remedy"]))


def _inflow_edges_note(doc, path, b, state, normals, g, on_mesh=False):
    """``E-INFLOW-DIRECTION`` when the supersonic inflow state enters at none of ``normals`` (outward) and leaves at
    some (by more than 1e-3 c), and ``W-INFLOW-SUBSONIC-EDGES`` when it enters some at a normal speed between 1e-3 c
    and c. A state along the boundary (a far-field side) is neither."""
    c = math.sqrt(g * state[3] / state[0])
    entering = [_inward(state[1:3], n) for n in normals]
    leaving = sum(1 for un in entering if un < -ENTERING * c)
    if leaving and not any(un > ENTERING * c for un in entering):
        at = f"{path}.supersonic_inflow.{b}.prescribed_velocity"
        where = (f"at {leaving} of its {len(normals)} edges and enters at none" if on_mesh else
                 f"(outward normal {[float(x) for x in normals[0]]})")
        message = (f"{[float(x) for x in state[1:3]]} m/s leaves the domain through {b!r} {where}: a supersonic "
                   "inflow fixes every variable of gas that enters; check the sign of the velocity")
        (_refuse_at_run if on_mesh else _refuse)(f"{at}: {message}", at, "E-INFLOW-DIRECTION")
    slow = [un for un in entering if ENTERING * c < un < c]
    if slow:
        _note(doc, "W-INFLOW-SUBSONIC-EDGES", f"{path}.supersonic_inflow.{b}",
              ("on the mesh, " if on_mesh else "")
              + f"the state enters {b!r} at a normal Mach number of {min(slow) / c:.4g} at {len(slow)} of "
              f"{len(normals)} edge(s), below 1 (|u|/c = {math.hypot(*state[1:3]) / c:.4g}): every variable is fixed "
              "there, where a subsonic inlet takes three (give subsonic_inflow on such a boundary)", run_time=on_mesh)


def _extrapolated_check(doc, path, i, b, un, c, what):
    """``E-EXTRAPOLATED-INFLOW`` (normal Mach >= 1 inward) or ``W-EXTRAPOLATED-INFLOW`` (1e-3 c to c) at a
    supersonic outflow side."""
    at = f"{path}.supersonic_outflow[{i}]"
    if un >= c:
        _refuse(f"{at}: {what} enters {b!r} at a normal Mach number of {un / c:.4g}: the flux there would be the "
                "extrapolated ghost's (the boundary cell's average), not a given inflow. Give the state with "
                "supersonic_inflow there", at, "E-EXTRAPOLATED-INFLOW")
    if un > ENTERING * c:
        _note(doc, "W-EXTRAPOLATED-INFLOW", at,
              f"{what} enters {b!r} at a normal Mach number of {un / c:.4g}: gas entering through a supersonic "
              "outflow takes the extrapolated ghost, which is not exact on triangles; give subsonic_outflow or the "
              "inflow state there")


def _driving_words(remedy):
    """The back pressure that drives a shock upstream from a supersonic exit (the engine's behaviour)."""
    if remedy:
        return (f"a pressure above about {HELD_BAND:g} times the normal-shock pressure drives a shock upstream (with "
                "the carbuncle remedy on, HLLE holds the shock at the exit below that)")
    return "a pressure above the normal-shock pressure drives a shock upstream"


def _outflow_checks(doc, path, b, p_out, state, un, c, g, remedy=True):
    """The load-time ``W-OUTFLOW-PRESSURE-IGNORED`` and ``W-OUTFLOW-BACKFLOW`` of a subsonic outflow side. The
    pressure is ignored at or below the normal-shock pressure of a supersonic exit, and with the carbuncle remedy on
    also up to ``HELD_BAND`` times it, where the remedy's HLLE holds the shock at the exit (uncounted by the
    engine)."""
    leaving = -un
    if leaving >= c:
        shock = state[3] * (1 + 2 * g / (g + 1) * ((leaving / c) ** 2 - 1))
        at = f"{path}.subsonic_outflow.{b}.pressure"
        head = (f"the initial state leaves {b!r} at a normal Mach number of {leaving / c:.4g} and the pressure "
                f"{p_out:.6g} Pa is ")
        if p_out <= shock:
            _note(doc, "W-OUTFLOW-PRESSURE-IGNORED", at,
                  head + f"not above its normal-shock pressure {shock:.6g} Pa, so it has no effect while the exit "
                  f"stays supersonic; give supersonic_outflow for a supersonic exit; {_driving_words(remedy)}")
        elif remedy and p_out <= HELD_BAND * shock:
            _note(doc, "W-OUTFLOW-PRESSURE-IGNORED", at,
                  head + f"{p_out / shock:.4g} times its normal-shock pressure {shock:.6g} Pa, within about "
                  f"{HELD_BAND:g} times it: with the carbuncle remedy on, HLLE holds the shock at the exit and the "
                  "engine counts nothing (the engine page's Limitations); give a pressure above "
                  f"{HELD_BAND * shock:.6g} Pa, or scheme.carbuncle_remedy false, to drive the shock upstream")
    if un > ENTERING * c:
        _note(doc, "W-OUTFLOW-BACKFLOW", f"{path}.subsonic_outflow.{b}",
              f"the initial state enters {b!r} (a subsonic outflow) at a normal Mach number of {un / c:.4g}: gas "
              "entering through an outflow takes the inside entropy, not a given inflow state")


def _inflow_mach(p, g, R):
    """The largest inflow Mach number: |u|/c of each supersonic_inflow state, and for each subsonic_inflow the
    isentropic M from its total pressure and the lowest subsonic_outflow pressure; None without an inflow."""
    out = []
    for s in (p.get("supersonic_inflow") or {}).values():
        c = math.sqrt(g * float(s["pressure"]) / float(s["mass_density"]))
        out.append(math.hypot(*map(float, s["prescribed_velocity"])) / c)
    outflow = [float(s["pressure"]) for s in (p.get("subsonic_outflow") or {}).values()]
    for s in (p.get("subsonic_inflow") or {}).values():
        if not outflow:
            continue
        ratio = float(s["total_pressure"]) / min(outflow)
        out.append(math.sqrt(2 / (g - 1) * (ratio ** ((g - 1) / g) - 1)) if ratio > 1 else 0.0)
    return max(out) if out else None


def no_inflow(p, states):
    """``(inflow name, total pressure, lowest outlet pressure)`` when no inflow is possible (registration A2): every
    subsonic_inflow's total pressure is at most the lowest subsonic_outflow pressure, there is no supersonic_inflow,
    and every initial state is at rest; else None. Without a subsonic_outflow (a supersonic exit) it does not
    apply."""
    inflow = p.get("subsonic_inflow") or {}
    outflow = [float(s["pressure"]) for s in (p.get("subsonic_outflow") or {}).values()]
    if not inflow or not outflow or p.get("supersonic_inflow") or p.get("supersonic_outflow"):
        return None
    if any(s[1] != 0 or s[2] != 0 for s in states.values()):
        return None
    lowest = min(outflow)
    if any(float(s["total_pressure"]) > lowest for s in inflow.values()):
        return None
    b = max(inflow, key=lambda k: float(inflow[k]["total_pressure"]))
    return b, float(inflow[b]["total_pressure"]), lowest


def _no_inflow_words(found):
    b, p0, lowest = found
    return (f"the total pressure p0 = {p0:.6g} Pa of {b!r} is not above the lowest outlet pressure {lowest:.6g} Pa: "
            "no steady inflow is possible (an isentropic inflow needs p0 > p_out); raise the total pressure or lower "
            "the outlet pressure")


def _check_no_inflow(doc, p, path, states):
    found = no_inflow(p, states)
    if found is None:
        return None
    if doc.si["study"].get("type") != "transient":
        at = f"{path}.subsonic_inflow.{found[0]}.total_pressure"
        _refuse(f"{at}: {_no_inflow_words(found)}", at, "E-DOMAIN")
    return found


def _check_low_mach(doc, p, path, g, R, blocked=None):
    mach = _inflow_mach(p, g, R)
    if mach is not None and mach < LOW_MACH:
        head = (f"no steady inflow: {_no_inflow_words(blocked)}; " if blocked is not None else
                f"the largest inflow Mach number is {mach:.4g}, below {LOW_MACH}: ")
        _note(doc, "W-LOW-MACH", path,
              head + "the scheme has no low-Mach correction, and its pressure error grows as the Mach number falls "
              "(see the engine page's Limitations)")


def _inflow_speed(p, g, R):
    """The largest inflow speed (m/s), as ``_inflow_mach`` estimates it; None without one."""
    out = []
    for s in (p.get("supersonic_inflow") or {}).values():
        out.append(math.hypot(*map(float, s["prescribed_velocity"])))
    outflow = [float(s["pressure"]) for s in (p.get("subsonic_outflow") or {}).values()]
    for s in (p.get("subsonic_inflow") or {}).values():
        if not outflow:
            continue
        ratio = float(s["total_pressure"]) / min(outflow)
        m = math.sqrt(2 / (g - 1) * (ratio ** ((g - 1) / g) - 1)) if ratio > 1 else 0.0
        t = float(s["total_temperature"]) / (1 + (g - 1) / 2 * m * m)
        out.append(m * math.sqrt(g * R * t))
    return max(out) if out else None


def acoustic_transit(doc, p, g, R, states):
    """``(t_a, speed, length)``: the acoustic transit time of the domain's longer side at the largest |u| + a of the
    initial states and the inflow states (a supersonic inflow's |u| + c; a subsonic inflow's estimated speed plus its
    sound speed, as the cost prediction estimates them)."""
    length = _domain_length(doc)
    speeds = [math.hypot(s[1], s[2]) + _sound(s, g) for s in states.values()]
    for s in (p.get("supersonic_inflow") or {}).values():
        c = math.sqrt(g * float(s["pressure"]) / float(s["mass_density"]))
        speeds.append(math.hypot(*map(float, s["prescribed_velocity"])) + c)
    outflow = [float(s["pressure"]) for s in (p.get("subsonic_outflow") or {}).values()]
    for s in (p.get("subsonic_inflow") or {}).values():
        ratio = float(s["total_pressure"]) / min(outflow) if outflow else 1.0
        m = math.sqrt(2 / (g - 1) * (ratio ** ((g - 1) / g) - 1)) if ratio > 1 else 0.0
        t = float(s["total_temperature"]) / (1 + (g - 1) / 2 * m * m)
        speeds.append((m + 1) * math.sqrt(g * R * t))
    speed = max(speeds)
    return length / speed, speed, length


def transit_judged(end, t_a):
    """True when a single study ran for at least ``ACOUSTIC_TRANSITS`` acoustic transits."""
    return end >= ACOUSTIC_TRANSITS * t_a


def _domain_length(doc):
    from physmat import units
    scale = float(units.q(f"1 {doc.component.length_unit}", "length"))
    d = {k: float(v) * scale for k, v in doc.domain.items()}
    return max(d["xmax"] - d["xmin"], d["ymax"] - d["ymin"])


def _check_short_end_time(doc, p, path, g, R, states, end):
    """``W-SHORT-END-TIME`` (amendment 1, A4) in a single (steady) study."""
    if doc.si["study"].get("type") == "transient":
        return
    length = _domain_length(doc)
    speed = _inflow_speed(p, g, R)
    how = "the inflow speed"
    if not speed:
        speed = max(math.hypot(s[1], s[2]) + _sound(s, g) for s in states.values())
        how = "the largest initial |u| + c"
    transit = length / speed
    if end < transit:
        _note(doc, "W-SHORT-END-TIME", f"{path}.end_time",
              f"end_time {end:.6g} s is shorter than one transit of the domain's length {length:.6g} m at {how} "
              f"{speed:.6g} m/s ({transit:.6g} s): the last state may not be steady")


#: the share of the density that may still change in one transit at the end of a single (steady) study
STEADY_LIMIT = 0.03
#: the RMS Mach number up to which the gas is at rest, its speed rounding: it crosses the domain in no time worth the name
AT_REST = 1e-6


def wall_changes(solved, walls, window, mesh) -> dict:
    """{wall tag: the mean pressure on it (Pa) and the gas's force on it (N per metre of depth, [x, y]; in an axisymmetric
    result N over the revolution, [r, z]) at the end, each with its value a ``window`` (s) before and its range since, and the
    wall's length (m; axisymmetric: its area of revolution, m^2)}, for the ``walls``."""
    last = np.flatnonzero(solved.step_time >= solved.step_time[-1] - window)
    axisymmetric = getattr(solved, "coordinate_system", "cartesian") == "axisymmetric"
    out = {}
    for j, tag in enumerate(solved.boundary_tags):
        if tag in walls:
            ends = mesh.nodes[mesh.boundary_edges[tag]]                                  # (E, 2, 2)
            ds = np.linalg.norm(np.diff(ends, axis=1)[:, 0], axis=1)
            if axisymmetric:
                length = float(2.0 * np.pi * np.sum(ds * ends[:, :, 0].mean(axis=1)))
                pressure, force = solved.boundary_pressure_integral[last, j] / length, solved.boundary_force[last, j]
            else:
                length = float(ds.sum())
                pressure, force = solved.boundary_pressure_integral_per_depth[last, j] / length, solved.boundary_force_per_depth[last, j]
            out[tag] = {"pressure": float(pressure[-1]), "pressure_before": float(pressure[0]), "pressure_range": float(np.ptp(pressure)),
                        "force": force[-1].tolist(), "force_before": force[0].tolist(), "force_range": np.ptp(force, axis=0).tolist(),
                        "length": length, "axes": "rz" if axisymmetric else "xy",
                        "unit": "N over the revolution" if axisymmetric else "N per metre of depth"}
    return out


def percent(share) -> str:
    """``share`` in percent, two digits below 100 and whole numbers above."""
    return f"{100 * share:.0f}" if 100 * share >= 99.5 else f"{100 * share:.2g}"


def _still_moving(changes, window) -> str:
    """The wall whose pressure or force changed the most over the ``window``, in words with numbers. The force's change counts against
    the pressure times the wall's length (its area of revolution, axisymmetric): the force itself can cancel to nothing, as on two facing
    walls of one name."""
    def share(c):
        return max(c["pressure_range"], max(c["force_range"]) / c["length"]) / abs(c["pressure"])
    changes = {t: c for t, c in changes.items() if c["pressure"]}
    if not changes:
        return ""
    tag = max(changes, key=lambda t: share(changes[t]))
    c = changes[tag]
    parts = [f"the mean pressure on wall {tag!r} went from {c['pressure_before']:.4g} to {c['pressure']:.4g} Pa"]
    size = math.hypot(*c["force"])
    for axis in (0, 1):
        if abs(c["force"][axis]) > 0.01 * size:
            parts.append(f"{'its force' if len(parts) == 1 else 'the one'} along {c.get('axes', 'xy')[axis]} from {c['force_before'][axis]:.4g} to {c['force'][axis]:.4g} {c.get('unit', 'N per metre of depth')}")
    return (f" In the last {window:.3g} s {', '.join(parts[:-1])}{' and ' if len(parts) > 1 else ''}{parts[-1]} (a range of up to "
            f"{percent(share(c))} % of the pressure, or of the pressure times the wall's length); what is left to change can be several times that.")


def _still_changing(doc, path, solved, mesh) -> str:
    """What the inside of a single study says of its steadiness, "" when it is steady: the largest d(rho)/dt of the last eighth of the
    steps, over one transit of the domain's length at the last speed, against the last density (area-weighted RMS each). The measures
    of ``CompressibleRunResult.steady_state`` see the boundaries only."""
    residual = np.asarray(solved.density_residual, dtype=float)
    area = np.asarray(mesh.areas(), dtype=float)
    rms = lambda values: math.sqrt(float(np.sum(area * values)) / float(np.sum(area)))     # noqa: E731
    speed, density = rms(np.sum(np.asarray(solved.velocity[-1]) ** 2, axis=1)), rms(np.asarray(solved.density[-1]) ** 2)
    if not len(residual) or not rms(np.asarray(solved.mach_number[-1]) ** 2) > AT_REST:
        return ""
    transit = _domain_length(doc) / speed
    share = float(residual[-max(1, len(residual) // 8):].max()) * transit / density
    if not share > STEADY_LIMIT:
        return ""
    end = float(solved.time[-1])
    entry = doc.si["physics"][path.split(".")[1]]
    window = min(transit, end / 2)
    moving = _still_moving(wall_changes(solved, entry.get("slip_wall") or (), window, mesh), window)
    return (f"the flow is still changing at end_time {end:.6g} s: at the last rate the density would change by {percent(share)} % while the "
            f"gas crosses the domain once ({transit:.3g} s), so the last state is not yet the steady one."
            f"{moving} Give a longer end_time and compare; {2 * max(end, 4 * transit):.2g} s is often enough. A flow that sheds "
            "vortices or oscillates never becomes steady: use a transient study")


def _star_pressure(left, right, g):
    """The pressure between the two waves of the exact 1D Riemann problem of ``left`` and ``right``, each
    ``(rho, u, p)`` with u along the line from left to right (Toro, ch. 4); 0.0 when the waves leave a vacuum."""
    (rl, ul, pl), (rr, ur, pr) = left, right
    cl, cr = math.sqrt(g * pl / rl), math.sqrt(g * pr / rr)
    if ur - ul >= 2 * (cl + cr) / (g - 1):
        return 0.0

    def f(pk, rk, ck, x):
        if x > pk:
            return (x - pk) * math.sqrt(2 / ((g + 1) * rk) / (x + (g - 1) / (g + 1) * pk))
        return 2 * ck / (g - 1) * ((x / pk) ** ((g - 1) / (2 * g)) - 1)

    def total(x):
        return f(pl, rl, cl, x) + f(pr, rr, cr, x) + ur - ul
    lo, hi = 1e-12 * min(pl, pr), max(pl, pr)
    while total(hi) < 0:
        hi *= 2
    for _ in range(200):                       # bisection in log p: total() increases with p
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if total(mid) < 0 else (lo, mid)
        if hi / lo - 1 < 1e-12:
            break
    return math.sqrt(lo * hi)


def _inflow_shock_ratio(inflow, state, g):
    """The pressure ratio of the normal shock a supersonic inflow state ``(rho, u, v, p)`` drives into the gas
    ``state`` next to it, along the inflow's direction; None when no shock enters that gas."""
    speed = math.hypot(inflow[1], inflow[2])
    n = (inflow[1] / speed, inflow[2] / speed)
    star = _star_pressure((inflow[0], speed, inflow[3]), (state[0], state[1] * n[0] + state[2] * n[1], state[3]), g)
    return star / state[3] if star > state[3] * (1 + 1e-9) else None


def _weak_shock_note(doc, path, ratio, what):
    _note(doc, "W-WEAK-SHOCK-LIMITER", f"{path}.scheme.limiter",
          f"{what}: a weak shock of pressure ratio {ratio:.4g}, below {WEAK_SHOCK_RATIO}: with the default "
          "Venkatakrishnan limiter a weak shock over- and undershoots by 0.04-0.15 of its jump (the engine page); "
          "limiter \"barth_jespersen\" keeps it within 0.014")


def _check_weak_shock(doc, p, path, states, g):
    """``W-WEAK-SHOCK-LIMITER`` (amendment 1, A6) with the default limiter: two initial regions whose pressures
    differ with a ratio below 1.3 (an initial discontinuity; equal pressures are a contact, not a shock), or, with
    one initial state, a supersonic inflow whose normal shock into that state has a pressure ratio below 1.3 (a
    strong inflow, as Mach 2 into gas at rest, is not warned). With ``initial_per_region`` the inflow is checked
    after meshing, against the states of the cells next to its edges."""
    if p["scheme"]["limiter"] != "venkatakrishnan":
        return
    full = list(dict.fromkeys(states.values()))
    for i, a in enumerate(full):
        for b in full[i + 1:]:
            ratio = max(a[3], b[3]) / min(a[3], b[3])
            if 1 + 1e-9 < ratio < WEAK_SHOCK_RATIO:
                _weak_shock_note(doc, path, ratio, "two initial regions differ in pressure")
                return
    if p.get("initial") is not None:
        _check_inflow_shocks(doc, p, path, {name: full for name in (p.get("supersonic_inflow") or {})}, g)


def _check_inflow_shocks(doc, p, path, adjacent, g, on_mesh=False):
    """The inflow half of ``_check_weak_shock``: ``adjacent`` is ``{inflow boundary: states next to it}``."""
    if p["scheme"]["limiter"] != "venkatakrishnan":
        return
    for name, s in (p.get("supersonic_inflow") or {}).items():
        inflow = (float(s["mass_density"]), *map(float, s["prescribed_velocity"]), float(s["pressure"]))
        for st in adjacent.get(name, ()):
            ratio = _inflow_shock_ratio(inflow, tuple(float(x) for x in st), g)
            if ratio is not None and ratio < WEAK_SHOCK_RATIO:
                what = f"supersonic_inflow {name!r} drives a normal shock into the initial state next to it"
                _weak_shock_note(doc, path, ratio, ("on the mesh, " if on_mesh else "") + what)
                return


# ----------------------------------------------------------------------------- solving

def condition(key, record):
    """The engine condition of one map entry."""
    from galerkin import compressible_flow as cf
    if key == "supersonic_inflow":
        return cf.SupersonicInflow(mass_density=float(record["mass_density"]),
                                   prescribed_velocity=tuple(float(v) for v in record["prescribed_velocity"]),
                                   pressure=float(record["pressure"]))
    if key == "subsonic_inflow":
        return cf.SubsonicInflow(total_pressure=float(record["total_pressure"]),
                                 total_temperature=float(record["total_temperature"]),
                                 flow_direction=tuple(float(v) for v in record["flow_direction"]))
    if key == "subsonic_outflow":
        return cf.SubsonicOutflow(pressure=float(record["pressure"]))
    if key == "supersonic_outflow":
        return cf.SupersonicOutflow()
    if key == "slip_wall":
        return cf.SlipWall()
    return cf.Periodic(tags=tuple(record["tags"]), translation=tuple(float(v) for v in record["translation"]))


def boundary_conditions(doc, mesh=None):
    """``{boundary tag: engine condition}`` of a validated document, in the order of ``MAPS``; with ``mesh``, a
    domain side without mesh edges (bordered by a void only) is left out."""
    _name, p, _path = common.entry(doc)
    have = None if mesh is None else set(mesh.boundary_edges or {})
    out = {}
    for key in MAPS:
        value = p.get(key)
        if value is None:
            continue
        if key in LIST_MAPS:
            items = [(b, None) for b in value]
        elif key == "periodic":
            items = [(b, pair) for pair in value for b in pair["tags"]]
        else:
            items = list(value.items())
        for b, record in items:
            if have is not None and b not in have and b in _SIDE_NORMALS:
                continue
            out[b] = condition(key, record)
    return out


def solver_arguments(doc, mesh):
    """The keyword arguments of ``solve_compressible_flow_2d`` for a validated document on its mesh (SI)."""
    from galerkin import compressible_flow as cf
    _name, p, _path = common.entry(doc)
    g, R, _m = gas(doc)
    kwargs = {"gas": cf.IdealGas(heat_capacity_ratio=g, specific_gas_constant=R)}
    if p.get("initial") is not None:
        rho, u, v, pr = _state(p["initial"])
        kwargs.update(initial_mass_density=rho, initial_velocity=(u, v), initial_pressure=pr)
    else:
        rho, vel, pr = per_triangle_state(doc, mesh)
        kwargs.update(initial_mass_density=rho, initial_velocity=vel, initial_pressure=pr)
    kwargs["boundary_conditions"] = boundary_conditions(doc, mesh)
    if doc.si["study"].get("type") == "transient":
        times = np.asarray(doc.si["study"]["time"], dtype=float)
        kwargs.update(end_time=float(times[-1]), output_times=times)
    else:
        kwargs["end_time"] = float(p["end_time"])
    kwargs.update({k: p["scheme"][k] for k in SCHEME_DEFAULTS})
    kwargs["courant_number"] = float(kwargs["courant_number"])
    kwargs["carbuncle_remedy"] = bool(kwargs["carbuncle_remedy"])
    if is_axisymmetric(doc):
        kwargs["coordinate_system"] = "axisymmetric"
    return kwargs


def per_triangle_state(doc, mesh):
    """``(rho (T,), velocity (T, 2), p (T,))`` of ``initial_per_region`` on the mesh's triangles."""
    names = list(mesh.region_names)
    states = np.asarray(region_states(doc, names), dtype=float)          # (regions, 4), in region-index order
    per = states[np.asarray(mesh.regions, dtype=int)]
    return per[:, 0].copy(), per[:, 1:3].copy(), per[:, 3].copy()


def compressible_flow2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``flow.compressible2d`` document: the region mesh ``run`` solves on."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    return mesh, region_materials


def _boundary_edges(mesh):
    """``{tag: (outward unit normals (E, 2), owner triangles (E,))}`` of the mesh's tagged boundary edges."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    owner = {}
    for k, t in enumerate(tri.tolist()):
        for a, b, c in ((t[0], t[1], t[2]), (t[1], t[2], t[0]), (t[2], t[0], t[1])):
            owner.setdefault((min(a, b), max(a, b)), []).append((k, c))
    out = {}
    for tag, edges in (mesh.boundary_edges or {}).items():
        e = np.asarray(edges, dtype=int).reshape(-1, 2)
        normals, cells = [], []
        for a, b in e.tolist():
            k, c = owner[(min(a, b), max(a, b))][0]
            d = nodes[b] - nodes[a]
            n = np.array([d[1], -d[0]]) / np.hypot(*d)
            if np.dot(n, nodes[c] - nodes[a]) > 0:
                n = -n
            normals.append(n)
            cells.append(k)
        out[tag] = (np.asarray(normals).reshape(-1, 2), np.asarray(cells, dtype=int))
    return out


def _check_mesh(doc, mesh):
    """After meshing, before the first step: every named boundary has mesh edges (a domain side bordered by a void
    only is left out), and the checks of ``_check_sides`` on every edge with the state of the cell next to it."""
    _name, p, path = common.entry(doc)
    have = set(mesh.boundary_edges or {})
    for b, held in boundary_names_of(p).items():
        if b not in have and b not in _SIDE_NORMALS:
            at = f"{path}.{held[0][1]}"
            _refuse(f"{at}: no mesh edge lies on {b!r} (a boundary without mesh edges)", at, "E-SELECTION-UNKNOWN")
    g, _R, _m = gas(doc)
    edges = _boundary_edges(mesh)
    states = np.asarray(region_states(doc, list(mesh.region_names)), dtype=float)[np.asarray(mesh.regions, int)]
    for b, s in (p.get("subsonic_inflow") or {}).items():
        if b not in edges:
            continue
        normals, _cells = edges[b]
        d = np.asarray(s["flow_direction"], dtype=float)
        bad = int(np.sum(-(normals @ d) <= 0))
        if bad:
            at = f"{path}.subsonic_inflow.{b}.flow_direction"
            _refuse(f"{at}: {d.tolist()} does not point into the domain at {bad} of the {len(normals)} edges of "
                    f"{b!r}", at, "E-INFLOW-DIRECTION")
    for b, s in (p.get("supersonic_inflow") or {}).items():
        if b in edges:
            state = (float(s["mass_density"]), *map(float, s["prescribed_velocity"]), float(s["pressure"]))
            _inflow_edges_note(doc, path, b, state, list(edges[b][0]), g, on_mesh=True)
    if p.get("initial") is None:
        _check_inflow_shocks(doc, p, path, {b: [tuple(q) for q in np.unique(states[edges[b][1]], axis=0)]
                                            for b in (p.get("supersonic_inflow") or {}) if b in edges}, g,
                             on_mesh=True)
    for i, b in enumerate(p.get("supersonic_outflow") or []):
        if b not in edges:
            continue
        normals, cells = edges[b]
        q = states[cells]
        c = np.sqrt(g * q[:, 3] / q[:, 0])
        un = -np.einsum("ij,ij->i", q[:, 1:3], normals)
        k = int(np.argmax(un / c))
        if un[k] >= c[k]:
            _extrapolated_check(doc, path, i, b, float(un[k]), float(c[k]), "the initial state next to it")


# ----------------------------------------------------------------------------- cost

def inscribed_radii(mesh):
    """The inscribed radius 2A/perimeter of every triangle (m), as the engine's time step takes it."""
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles, dtype=int)]
    area = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                        - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
    perimeter = np.linalg.norm(x - np.roll(x, -1, axis=1), axis=2).sum(axis=1)
    return 2.0 * area / perimeter


def predicted_cost(doc, mesh, kwargs):
    """The predicted steps of §5: ``end_time / dt0`` per output interval, with dt0 the engine's limit
    ``C min r_in / (|u| + c)`` at the initial states of the cells and at the boundary states (a supersonic inflow's
    |u| + c, a subsonic inflow's estimated speed plus its sound speed) on the smallest cell."""
    g, R, _m = gas(doc)
    _name, p, _path = common.entry(doc)
    r = inscribed_radii(mesh)
    states = np.asarray(region_states(doc, list(mesh.region_names)), dtype=float)[np.asarray(mesh.regions, int)]
    speed = np.hypot(states[:, 1], states[:, 2]) + np.sqrt(g * states[:, 3] / states[:, 0])
    dt0 = float(np.min(r / speed))
    boundary = []
    for s in (p.get("supersonic_inflow") or {}).values():
        boundary.append(math.hypot(*map(float, s["prescribed_velocity"]))
                        + math.sqrt(g * float(s["pressure"]) / float(s["mass_density"])))
    outflow = [float(s["pressure"]) for s in (p.get("subsonic_outflow") or {}).values()]
    for s in (p.get("subsonic_inflow") or {}).values():
        ratio = float(s["total_pressure"]) / min(outflow) if outflow else 1.0
        m = min(1.0, math.sqrt(2 / (g - 1) * (ratio ** ((g - 1) / g) - 1))) if ratio > 1 else 0.0
        t = float(s["total_temperature"]) / (1 + (g - 1) / 2 * m * m)
        boundary.append((1 + m) * math.sqrt(g * R * t))
    if boundary:
        dt0 = min(dt0, float(r.min()) / max(boundary))
    dt0 *= kwargs["courant_number"]
    times = [0.0] + ([] if kwargs.get("output_times") is None else [float(t) for t in kwargs["output_times"]])
    times = sorted(set(times + [kwargs["end_time"]]))
    steps = int(sum(math.ceil((b - a) / dt0 * (1 - 1e-12)) for a, b in zip(times, times[1:]) if b > a))
    at_rest = bool(np.any(np.hypot(states[:, 1], states[:, 2]) == 0))
    return {"time_step": dt0, "steps": steps, "triangles": int(len(r)), "cell_steps": steps * int(len(r)),
            "seconds": steps * len(r) * SECONDS_PER_CELL_STEP, "at_rest": at_rest,
            "max_steps": steps * (STEP_FACTOR_AT_REST if at_rest else STEP_FACTOR)}


def _cost_words(cost):
    minutes = cost["seconds"] / 60
    shown = f"{cost['seconds']:.3g} s" if minutes < 1 else (f"{minutes:.3g} min" if minutes < 120
                                                             else f"{minutes / 60:.3g} h")
    return (f"initial step {cost['time_step']:.6g} s, about {cost['steps']:,} steps on {cost['triangles']:,} "
            f"triangles = {cost['cell_steps']:,} cell-steps; roughly {shown} at {SECONDS_PER_CELL_STEP:g} s per "
            "cell-step (one thread, the Euler rate of the engine page; scale by your own rate)")


def check_cost(doc, cost):
    """``I-EXPLICIT-COST``, ``W-EXPLICIT-COST`` and ``E-EXPLICIT-COST``, before the first step."""
    name, p, path = common.entry(doc)
    at = "study.time" if doc.si["study"].get("type") == "transient" else f"{path}.end_time"
    words = _cost_words(cost)
    _note(doc, "I-EXPLICIT-COST", at, words)
    limit = int(p.get("maximum_cell_steps", DEFAULT_MAXIMUM_CELL_STEPS))
    if cost["cell_steps"] > limit:
        _refuse(f"{at}: the run would take {cost['cell_steps']:,} cell-steps, above maximum_cell_steps = {limit:,}; "
                f"{words}. Shorten the run or coarsen mesh.element_size, or set {path}.maximum_cell_steps to at "
                f"least {cost['cell_steps']:,} to run it", at, "E-EXPLICIT-COST")
    if cost["steps"] > WARN_STEPS or cost["cell_steps"] > WARN_CELL_STEPS:
        _note(doc, "W-EXPLICIT-COST", at, f"a long explicit run (above {WARN_STEPS:,} steps or {WARN_CELL_STEPS:,} "
                                          f"cell-steps): {words}")


# ----------------------------------------------------------------------------- run

def _engine_solve(mesh, kwargs):
    from galerkin import compressible_flow as cf
    return cf.solve_compressible_flow_2d(mesh, **kwargs)


def engine_path(p, path, text):
    """The document path of an engine refusal whose words name a boundary (``Periodic('a', 'b'): ...``,
    ``SubsonicInflow 'a': ...``): the periodic pair's translation (its tags when the tags are at fault) or the
    boundary's entry in its map; ``path`` (the entry) when they name none."""
    for i, pair in enumerate(p.get("periodic") or []):
        a, b = (list(pair["tags"]) + [None, None])[:2]
        if f"Periodic({a!r}, {b!r})" in text or f"Periodic({b!r}, {a!r})" in text:
            at = f"{path}.periodic[{i}]"
            return at + (".translation" if "translation" in text or "do not match" in text else ".tags")
    for b, held in boundary_names_of(p).items():
        if repr(b) in text:
            key, rel = held[0]
            return f"{path}.{rel}" + (".flow_direction" if key == "subsonic_inflow" and "flow_direction" in text
                                      else "")
    return path


def run(doc, verbose=True):
    from galerkin import compressible_flow as cf
    from .diagnostics import DocumentError
    doc.validate()
    name, p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    try:
        _check_mesh(doc, mesh)
        try:
            kwargs = solver_arguments(doc, mesh)
        except ValueError as exc:                  # an engine condition refused its value
            if isinstance(exc, DocumentError):
                raise
            at = engine_path(p, path, str(exc))
            _refuse(f"{at}: {exc}", at, "E-VALUE")
        cost = predicted_cost(doc, mesh, kwargs)
        check_cost(doc, cost)
    except DocumentError as exc:                   # after meshing: the words name the path and the code
        if len(exc.diagnostics) != 1:
            raise
        _refuse_at_run(exc.message, exc.path, exc.code)
    given = p.get("max_steps")
    kwargs["max_steps"] = int(given) if given is not None else max(1, int(cost["max_steps"]))
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        try:
            solved = _engine_solve(mesh, kwargs)
        except cf.CompressibleFlowPositivityError as exc:
            cause = getattr(exc, "cause", "") or ""
            _refuse_at_run(f"the {exc.quantity} of the cell at ({exc.centroid[0]:.6g}, {exc.centroid[1]:.6g}) m "
                           f"reached zero or below after stage {exc.stage} of step {exc.step} (t = {exc.time:.6g} "
                           "s); the run stops instead of clipping and returns no result. " +
                           (cause.rstrip(".") if cause else "Lower scheme.courant_number or refine the mesh"),
                           path, "E-SOLVE-STOPPED")
        except cf.CompressibleFlowCollapseError as exc:
            _refuse_at_run(f"{exc} No result is returned", engine_path(p, path, str(exc)), "E-SOLVE-STOPPED")
        except ValueError as exc:
            if "max_steps" in str(exc):
                blocked = no_inflow(p, _initial_states(doc, mesh))
                advice = (f"; {_no_inflow_words(blocked)}" if blocked is not None else
                          "; give a larger max_steps if the flow needs more")
                _refuse_at_run(f"{exc} before the end time; the run stops and returns no result (the prediction "
                               f"was {cost['steps']:,} steps){advice}", f"{path}.max_steps", "E-SOLVE-STOPPED")
            _refuse_at_run(str(exc), engine_path(p, path, str(exc)), "E-VALUE")
    seconds = time.perf_counter() - start
    low_mach = broken = None
    held = []
    for w in caught:
        text = str(w.message)
        if issubclass(w.category, RuntimeWarning) and text.startswith("low Mach number"):
            low_mach = text
        elif issubclass(w.category, RuntimeWarning) and _HELD.match(text):
            held.append((_HELD.match(text).group(1), text))
        elif issubclass(w.category, RuntimeWarning) and _BROKEN.match(text):
            broken = text
        elif issubclass(w.category, RuntimeWarning) and _COUNTED.match(text):
            continue                       # the ignored pressure and the backflow: from their counts, per tag, below
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if low_mach is not None:
        _note(doc, "W-LOW-MACH", path, f"the engine at the end of the run: {low_mach}", run_time=True)
    if broken is not None:
        _note(doc, "W-FLOW-BROKE-UP", path, f"the engine at the end of the run: {broken}; the state that broke up "
              "came back inside the bounds, and the answer may depend on the step", run_time=True)
    for tag, text in held:
        _note(doc, "W-OUTFLOW-SHOCK-HELD", _misuse_path(p, path, "ignored_outflow_pressure_edge_stages",
                                                        "subsonic_outflow", tag),
              f"the engine at the end of the run: {text}; the shock's place is then not the physical one",
              run_time=True)
    steady = doc.si["study"].get("type") != "transient"
    last = misuse_in_last_tenth(solved) if steady else misuse_in_last_interval(solved)
    result = CompressibleRunResult(doc, mesh, region_materials, kwargs, solved, cost,
                                   {"mesh": mesh_seconds, "solve": seconds}, [], last)
    end = float(solved.time[-1])
    last_time = solved.misuse_last_time_by_tag or {}
    for count in MISUSE_COUNTS:
        code, key = MISUSE_WARNINGS[count]
        words = _MISUSE_WORDS[count]
        if count == "ignored_outflow_pressure_edge_stages":
            words += "; " + _driving_words(kwargs["carbuncle_remedy"])
        for tag, n in result.misuse_by_tag().get(count, {}).items():
            if count == "shocked_inflow_edge_stages":
                words = _MISUSE_WORDS[count] + result.shocked_inflow_words(tag)
            if count == "outflow_backflow_edge_stages":
                words = _MISUSE_WORDS[count] + _net_inflow_words(solved, tag)
            t_last = float((last_time.get(count) or {}).get(tag, end))
            when = f"last at t = {t_last:.6g} s ({t_last / end:.3g} of the run)" if end > 0 else ""
            at = _misuse_path(p, path, count, key, tag)
            if steady and t_last <= (1 - STEADY_FRACTION) * end:
                _note(doc, "I-STARTUP-MISUSE", at,
                      f"{n:,} edge-stages of {tag!r} ({count}) while the run started, {when}: not in the last tenth, "
                      f"which is judged ({words})", run_time=True)
            else:
                judged = ", in the judged last tenth" if steady else ""
                _note(doc, code, at, f"{n:,} edge-stages of {tag!r} ({count}), {when}{judged}: {words}",
                      run_time=True)
    if steady:
        _front_stagnation_notes(doc, p, path, solved)
        _disturbed_inflow_notes(doc, p, path, solved, result)
        m = result.steady_state()
        words = [] if m["settled"] is True else [m["words"]]
        inside = _still_changing(doc, path, solved, mesh)
        if inside:
            words.append(inside if words else f"the boundaries have settled, but {inside}")
        if words:
            _note(doc, "W-NOT-STEADY", f"{path}.end_time", ". ".join(w[0].upper() + w[1:] if k else w for k, w in enumerate(words)), run_time=True)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _front_stagnation_notes(doc, p, path, solved):
    """W-STAGNATION-LOW from the engine's front_stagnation_by_tag (a steady study, the state at the end): a
    stagnation cell of a wall that the supersonic stream meets head on (or a tilted nose blunter than the
    attached-shock limit) is off Rayleigh's pitot pressure of the inflow by more than STAGNATION_TOLERANCE, above or
    below (STAGNATION_CORNER_TOLERANCE at the corner with the axis or a symmetry wall, STAGNATION_NOSE_TOLERANCE at a
    tilted nose); or such a wall could not be judged because the shock before it is not resolved on this mesh."""
    for tag, (status, worst, cells, ratios, kinds, extra) in (solved.front_stagnation_by_tag or {}).items():
        at = _misuse_path(p, path, "", "slip_wall", tag)
        if not status.startswith("judged"):
            from galerkin import compressible_flow as cf
            if extra.get("unresolved") and not cf.INJECT["no_unresolved_words"]:
                across, element = extra.get("elements_across"), extra.get("element")
                size = ""
                if across and element:
                    size = (f" The wall is {across:.2g} elements across (elements of {element:.3g} m); try an element "
                            f"size of at most {min(0.5 * element, element * across / 8):.3g} m.")
                _note(doc, "W-STAGNATION-LOW", at,
                      f"the stagnation pressure of the wall {tag!r}, which the supersonic stream meets blunt, could not "
                      f"be checked on this mesh ({status[len('not judged: '):]}): do not use this pressure or the "
                      f"wall's load until it is.{size} A finer mesh does not always give a better value, and a run at "
                      "another size may not reach a steady state", run_time=True)
            continue
        limits = [STAGNATION_NOSE_TOLERANCE if "nose" in kind else
                  STAGNATION_CORNER_TOLERANCE if "corner" in kind else STAGNATION_TOLERANCE for kind in kinds]
        over = [j for j, (r, lim) in enumerate(zip(ratios, limits)) if abs(r - 1.0) > lim]
        if not over:
            continue
        k = max(over, key=lambda j: abs(ratios[j] - 1.0))          # the one furthest off, of those over their limit
        worst = ratios[k] - 1.0
        side = "above" if worst > 0 else "below"
        listed = ", ".join(f"{100 * (r - 1):+.1f} %" for r in ratios)
        _note(doc, "W-STAGNATION-LOW", at,
              f"the pressure at the stagnation point of the wall {tag!r}, which the supersonic stream meets blunt, "
              f"is {100 * abs(worst):.1f} % {side} the exact value, Rayleigh's pitot pressure of the inflow, at "
              f"{kinds[k]} (the stagnation cells: {listed}): do not use this pressure or the wall's load. On a coarse "
              "mesh this solve can settle in front of a blunt face in a wrong state (a bubble, or a jet along the "
              "axis); a finer mesh does not always give a better value, and a run at another size may not reach a "
              "steady state", run_time=True)


def _disturbed_inflow_notes(doc, p, path, solved, result):
    """W-INFLOW-SHOCKED for a supersonic inflow that a shock or an expansion reached by the end (steady study)."""
    already = set((result.misuse_by_tag().get("shocked_inflow_edge_stages") or {}))
    for tag, (k, e, first, worst) in (solved.disturbed_inflow_by_tag or {}).items():
        if not k or tag in already:
            continue
        at = _misuse_path(p, path, "", "supersonic_inflow", tag)
        where = f" from ({first[0]:.4g}, {first[1]:.4g}) m" if first is not None else ""
        _note(doc, "W-INFLOW-SHOCKED", at,
              f"at the end the pressure next to {k} of the {e} edges of {tag!r} differs from the prescribed one by "
              f"more than a ratio of {DISTURBED_RATIO:g} (up to {worst:.3g}): a shock or an expansion from inside "
              f"has reached this supersonic inflow{where}, where it no longer is the flow outside. The values "
              "downstream of that point along the inflow are not those of the given inflow; move the boundary "
              "further out", run_time=True)


_HELD = re.compile(r"SubsonicOutflow '([^']*)': a shock driven by its pressure may be held at the exit")
_BROKEN = re.compile(r"the computed flow was found broken up at t = ")


def _net_inflow_words(solved, tag):
    """The sentence a backflow warning adds when gas still flows in on the whole over the last tenth of the run."""
    inflow = (getattr(solved, "outflow_net_inflow_by_tag", None) or {}).get(tag)
    if inflow is None:
        return ""
    unit = "kg/s" if getattr(solved, "coordinate_system", "cartesian") == "axisymmetric" else "kg/(s m)"
    return (f"; over the last tenth of the run gas still flows in on the whole ({inflow:.3g} {unit}): this answer is "
            "not determined")
# the engine's warnings that the kind reports from the misuse counts instead (named in full, so that any other
# SubsonicOutflow warning still reaches the caller)
_COUNTED = re.compile(r"SubsonicOutflow '[^']*': (the outflow was supersonic and the given pressure was not above the "
                      r"normal-shock pressure|gas entered through the outflow)"
                      r"|SupersonicInflow '[^']*': at \d+ edge-stages the gas next to it was not supersonic")

_MISUSE_WORDS = {
    "extrapolated_inflow_edge_stages": "gas entered through this supersonic outflow, whose extrapolated ghost is not "
                                       "exact on triangles; give the inflow state there",
    "clipped_inflow_edge_stages": "the gas inside pushed outward through this subsonic inflow, and its inflow speed "
                                  "was clipped at zero",
    "ignored_outflow_pressure_edge_stages": "the exit was supersonic and the pressure was not above the normal-shock "
                                            "pressure, so it had no effect there; use supersonic_outflow for a "
                                            "supersonic exit",
    "outflow_backflow_edge_stages": "gas entered through this subsonic outflow, which fixes only the pressure, so "
                                    "the temperature and speed of the gas that enters are not determined and the "
                                    "result depends on them; move the outflow further away, or make that side an "
                                    "inflow; or give a pressure at which the gas leaves (where a supersonic flow "
                                    "reaches it, a pressure above the normal-shock pressure drives a shock upstream, "
                                    "and the gas behind that shock still leaves only below the pressure that brings "
                                    "it to rest; below the normal-shock pressure the pressure has no effect)",
    "shocked_inflow_edge_stages": "the gas next to this supersonic inflow was not supersonic into the domain: a shock "
                                  "reached it (a duct that cannot swallow this inflow, or a back pressure that drives "
                                  "a shock out), so the fixed state is not the flow upstream; start the domain far "
                                  "enough upstream that the shock can stand inside it"}


def _misuse_path(p, path, count, key, tag):
    """The path of a run-time misuse warning: the boundary's entry in its map (the pressure of an ignored one)."""
    if key in LIST_MAPS and tag in (p.get(key) or []):
        return f"{path}.{key}[{list(p[key]).index(tag)}]"
    if tag not in (p.get(key) or {}):
        return f"{path}.{key}"
    return f"{path}.{key}.{tag}" + (".pressure" if count == "ignored_outflow_pressure_edge_stages" else "")


def misuse_in_last_tenth(solved):
    """The misuse counts that grew in the last tenth of a single (steady) study, in ``MISUSE_COUNTS`` order, from the
    engine's ``misuse_last_time_by_tag``."""
    end = float(solved.time[-1])
    last = solved.misuse_last_time_by_tag or {}
    return [c for c in MISUSE_COUNTS if any(float(t) > (1 - STEADY_FRACTION) * end for t in (last.get(c) or {}).values())]


def _window_means(times, values, lo, hi):
    """``(time-weighted mean over the steps ending in (lo, hi], step count, the values of those steps)``."""
    t = np.asarray(times, dtype=float)
    dt = np.diff(np.concatenate([[0.0], t]))
    inside = (t > lo) & (t <= hi)
    v = np.asarray(values, dtype=float)[inside]
    w = dt[inside]
    if not inside.any() or w.sum() <= 0:
        return None, int(inside.sum()), v
    return np.tensordot(w, v, axes=(0, 0)) / w.sum(), int(inside.sum()), v


def steady_window(end, t_a=0.0):
    """The judged window's length w = max(T/10, 2 t_a): a tenth of the run, at least one acoustic round trip
    (amendment 2)."""
    return max(STEADY_FRACTION * end, 2.0 * t_a)


def steady_measures(step_time, mass_flow, force, end, open_tags=None, pressure=None, t_a=0.0, mass_floor=0.0):
    """The registered steady-state measures (A3, its answer at approval and amendment 2) over W1 = (T - 2w, T - w]
    and W2 = (T - w, T], w = ``steady_window(T, t_a)``: ``{name: value or None}`` plus ``"settled"`` (True, False
    or None when not judged), ``"reason"`` and ``"words"``.

    mass_flow (S, B) kg/(s m), force (S, B, 2) N/m and pressure (S, B) N/m (each boundary's integral of p) per
    step, out of the domain positive. Each boundary's force change and per-component range is over its own pressure
    integral in W2 (default: |F| when no pressure record); each open boundary's mass flow change and range over
    max(|its mean mass flow in W2|, mass_floor), the imbalance over the largest of those. open_tags: (B,) bools, the
    boundaries gas can cross (default all)."""
    w = steady_window(end, t_a)
    a, b = end - 2 * w, end - w
    names = ("mass_flow_drift", "mass_imbalance", "mass_flow_amplitude", "force_drift", "force_amplitude")
    out = {k: None for k in names}
    out["windows"] = [[a, b], [b, end]]
    out["window_length"] = w
    if 2 * w > 0.5 * end:
        out.update(steps_in_windows=[0, 0], settled=None, reason="window",
                   words=f"not judged: the judged windows (2 x {w:.6g} s, at least one acoustic round trip each) "
                         f"cover more than half of the run; march to at least {4 * w:.6g} s")
        return out
    q1, n1, _ = _window_means(step_time, mass_flow, a, b)
    q2, n2, qv = _window_means(step_time, mass_flow, b, end)
    f1, _, _ = _window_means(step_time, force, a, b)
    f2, _, fv = _window_means(step_time, force, b, end)
    out["steps_in_windows"] = [n1, n2]
    if n1 < 2 or n2 < 2:
        out.update(settled=None, reason="too few steps in the windows",
                   words=f"not judged: too few steps in the judged windows ({n1} and {n2}); march longer")
        return out
    is_open = np.ones(len(q2), dtype=bool) if open_tags is None else np.asarray(open_tags, dtype=bool)
    if is_open.any():
        own = np.maximum(np.abs(q2[is_open]), mass_floor)
        scale = float(np.max(own))
        if scale > 0:
            out["mass_flow_drift"] = float(np.max(np.abs(q2 - q1)[is_open] / own))
            out["mass_imbalance"] = abs(float(np.sum(q2[is_open]))) / scale
            out["mass_flow_amplitude"] = float(np.max(np.ptp(qv[:, is_open], axis=0) / own))
    if pressure is not None:
        p2, _, _ = _window_means(step_time, pressure, b, end)
        own_f = np.asarray(p2, dtype=float)
    else:
        own_f = np.linalg.norm(f2, axis=-1) if len(f2) else np.zeros(0)
    keep = own_f > 0
    if keep.any():
        out["force_drift"] = float(np.max(np.linalg.norm(f2 - f1, axis=-1)[keep] / own_f[keep]))
        out["force_amplitude"] = float(np.max(np.ptp(fv[:, keep, :], axis=0) / own_f[keep, None]))
    limits = {"mass_flow_drift": STEADY_DRIFT, "mass_imbalance": STEADY_DRIFT, "force_drift": STEADY_DRIFT,
              "mass_flow_amplitude": STEADY_AMPLITUDE, "force_amplitude": STEADY_AMPLITUDE}
    if all(out[k] is None for k in names):
        out.update(settled=None, reason="nothing to measure",
                   words="not judged: no boundary to measure (all periodic, or no open boundary and no wall force)")
        return out
    over = [k for k in names if out[k] is not None and out[k] > limits[k]]
    out["settled"] = not over
    out["reason"] = None if not over else ", ".join(over)
    shown = ", ".join(f"{k} {out[k]:.3g} (limit {limits[k]:g})" for k in over)
    out["words"] = ("" if not over else
                    f"the flow has not settled over the judged windows (t > {b:.6g} s): {shown}; march "
                    "longer, or the flow is unsteady")
    return out


def misuse_in_last_interval(solved):
    """The misuse counts that grew in the last output interval (amendment 1, A6), in ``MISUSE_COUNTS`` order: the
    engine's per-tag counts at the last two kept instants (``misuse_edge_stages_by_tag_at_times``, cumulative from
    the start), summed over the tags. A single study is one interval (from t = 0)."""
    at = solved.misuse_edge_stages_by_tag_at_times
    if len(at) < 2:
        return []
    total = lambda counts, c: sum(int(n) for n in (counts.get(c) or {}).values())     # noqa: E731
    return [c for c in MISUSE_COUNTS if total(at[-1], c) > total(at[-2], c)]


# ----------------------------------------------------------------------------- results

@dataclass
class CompressibleRunResult:
    """A ``flow.compressible2d`` result in SI, per metre of depth (planar) or over the full revolution
    (axisymmetric): ``solved`` is galerkin's ``CompressibleFlow2DResult`` or ``CompressibleFlowAxisymmetricResult``."""
    doc: object
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    cost: dict
    timings: dict
    log: list
    #: the misuse counts that grew in the last output interval
    last_interval: list = field(default_factory=list)

    result_format = RESULT_FORMAT

    @property
    def axisymmetric(self) -> bool:
        return self.solver_arguments.get("coordinate_system") == "axisymmetric"

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS["axisymmetric" if self.axisymmetric else "2d"]

    def records(self):
        """``(mass flow (S, B), force (S, B, 2), pressure integral (S, B), impulse (B, 2), names)``: per metre of
        depth (planar) or over the revolution (axisymmetric), with their quantity names."""
        s = self.solved
        if self.axisymmetric:
            return (s.boundary_mass_flow, s.boundary_force, s.boundary_pressure_integral, s.boundary_impulse,
                    {"mass_flow": "boundary_mass_flow", "force": "boundary_force", "impulse": "boundary_impulse"})
        return (s.boundary_mass_flow_per_depth, s.boundary_force_per_depth, s.boundary_pressure_integral_per_depth,
                s.boundary_impulse_per_depth,
                {"mass_flow": "boundary_mass_flow_per_depth", "force": "boundary_force_per_depth",
                 "impulse": "boundary_impulse_per_depth"})

    def edge_weights(self, tag):
        """``(edges (E, 2), weights (E,))`` of a boundary tag: the edge lengths (planar) or the areas of revolution
        2 pi r_mid ds (axisymmetric)."""
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        edges = np.asarray(self.mesh.boundary_edges[tag], dtype=np.int64).reshape(-1, 2)
        length = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
        if self.axisymmetric:
            length = 2.0 * math.pi * 0.5 * (nodes[edges[:, 0], 0] + nodes[edges[:, 1], 0]) * length
        return edges, length

    def window(self):
        """The judged window of the per-boundary means: the last tenth of a single study, the last output interval
        of a transient one."""
        t = np.asarray(self.solved.time, dtype=float)
        if self.doc.si["study"].get("type") == "transient":
            return float(t[-2]), float(t[-1]), "the last output interval"
        g, R, _m = gas(self.doc)
        _n, p, _path = common.entry(self.doc)
        t_a = acoustic_transit(self.doc, p, g, R, _initial_states(self.doc, self.mesh))[0]
        w = steady_window(float(t[-1]), t_a)
        return float(t[-1]) - w, float(t[-1]), "the judged window (max(T/10, 2 t_a))"

    def steady_state(self) -> dict:
        """The steady-state measures of a single study (None for a transient one)."""
        if self.doc.si["study"].get("type") == "transient":
            return None
        s = self.solved
        conditions = self.solver_arguments["boundary_conditions"]
        is_open = [type(conditions[t]).__name__ not in ("SlipWall", "Periodic") for t in s.boundary_tags]
        end = float(s.time[-1])
        g, R, _m = gas(self.doc)
        _n, p, _path = common.entry(self.doc)
        states = _initial_states(self.doc, self.mesh)
        t_a, speed, length = acoustic_transit(self.doc, p, g, R, states)
        rho0 = max(st[0] for st in states.values())
        c0 = max(_sound(st, g) for st in states.values())
        open_length = sum(float(np.sum(self.edge_weights(t)[1])) for t, o in zip(s.boundary_tags, is_open) if o)
        mass, force, pressure, _impulse, _names = self.records()
        m = steady_measures(s.step_time, mass, force, end, is_open, pressure=pressure, t_a=t_a,
                            mass_floor=MASS_FLOW_FLOOR * rho0 * c0 * open_length)
        largest = float(np.max(s.step_signal_speed)) if s.step_signal_speed is not None and len(s.step_signal_speed) \
            else speed
        ratio = largest / speed
        m.update(acoustic_transit_time=t_a, acoustic_transits=end / t_a, signal_speed_ratio=ratio)
        faster = (f"; the flow became {ratio:.3g} times faster than the transit time assumes (largest |u| + c "
                  f"{largest:.6g} m/s against {speed:.6g} m/s), so t_a is too long by that factor"
                  if ratio > SIGNAL_SPEED_RATIO else "")
        if not transit_judged(end, t_a):
            m["settled"], m["reason"] = None, "not judged"
            m["words"] = (f"not judged: the run is shorter than {ACOUSTIC_TRANSITS} acoustic transits (t_a = "
                          f"{t_a:.6g} s = {length:.6g} m / {speed:.6g} m/s; end_time = {end / t_a:.3g} t_a); march to "
                          f"at least {ACOUSTIC_TRANSITS * t_a:.6g} s{faster}")
        elif m["words"]:
            m["words"] += faster
        m["faster"] = faster
        return m

    def boundary_means(self) -> dict:
        """Per boundary tag: the mean mass flow and force out over ``window()`` and at the last step, and for an
        open boundary (not a slip wall or periodic) the edge-length-weighted mean pressure and Mach number of the
        boundary cells at the last kept instant (the cell values next to the edges, not the face states; weighted by
        the area of revolution when axisymmetric)."""
        s = self.solved
        lo, hi, _what = self.window()
        mass, force, _pressure, _impulse, _names = self.records()
        q, _n, _ = _window_means(s.step_time, mass, lo, hi)
        f, _n, _ = _window_means(s.step_time, force, lo, hi)
        owner = {}
        for k, tri in enumerate(np.asarray(self.mesh.triangles, dtype=np.int64).tolist()):
            for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                owner[(min(a, b), max(a, b))] = k
        conditions = self.solver_arguments["boundary_conditions"]
        out = {}
        for i, tag in enumerate(s.boundary_tags):
            row = {"mass_flow": None if q is None else float(q[i]),
                   "mass_flow_last_step": float(mass[-1, i]) if len(s.step_time) else None,
                   "force": None if f is None else [float(c) for c in f[i]],
                   "mean_pressure": None, "mean_mach_number": None}
            if type(conditions[tag]).__name__ not in ("SlipWall", "Periodic"):
                edges, length = self.edge_weights(tag)
                cells = np.array([owner[(min(a, b), max(a, b))] for a, b in edges.tolist()], dtype=np.int64)
                row["mean_pressure"] = float(np.sum(length * np.asarray(s.pressure)[-1, cells]) / length.sum())
                row["mean_mach_number"] = float(np.sum(length * np.asarray(s.mach_number)[-1, cells]) / length.sum())
            out[tag] = row
        return out

    def inflow_mass_flow_ratio(self, tag):
        """A supersonic inflow side's mean mass flow over the judged window over the prescribed state's (the
        prescribed rho u.n summed over the side's edges, weighted as the totals are), or None."""
        record = ((common.entry(self.doc)[1].get("supersonic_inflow")) or {}).get(tag)
        mean = self.boundary_means().get(tag, {}).get("mass_flow")
        if record is None or mean is None:
            return None
        normals, _cells = _boundary_edges(self.mesh)[tag]
        _edges, length = self.edge_weights(tag)                # lengths, or 2 pi r ds when axisymmetric
        given = float(np.sum(float(record["mass_density"]) * (normals @ np.asarray(record["prescribed_velocity"],
                                                                                   dtype=float)) * length))
        return mean / given if given != 0 else None

    def shocked_inflow_words(self, tag):
        """``W-INFLOW-SHOCKED``'s numbers: the share of the side's supersonically entering edges that fail at the end,
        and its mass flow against the prescribed state's."""
        k, e = (self.solved.shocked_inflow_edges_at_end_by_tag or {}).get(tag, (0, 0))
        ratio = self.inflow_mass_flow_ratio(tag)
        flow = f"; its mass flow over {self.window()[2]} is {ratio:.4g} of the prescribed state's" if ratio else ""
        return f" ({k} of its {e} supersonically entering edges at the end{flow})"

    def inflow_shocked(self) -> bool:
        """A supersonic inflow's shocked count grew in the judged part, or one is disturbed at the end
        (W-INFLOW-SHOCKED is a warning)."""
        disturbed = any(k for k, _e, _f, _w in (self.solved.disturbed_inflow_by_tag or {}).values())
        return "shocked_inflow_edge_stages" in (self.last_interval or []) or disturbed

    def misuse_by_tag(self) -> dict:
        """``{count: {tag: edge-stages}}`` of the counts in ``MISUSE_COUNTS`` (tags with none left out)."""
        by_tag = self.solved.misuse_edge_stages_by_tag
        return {c: {t: int(n) for t, n in by_tag.get(c, {}).items()} for c in MISUSE_COUNTS}

    def result_lines(self) -> list:
        s = self.solved
        last = -1
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (one value per triangle)",
                 f"steps: {s.step_count:,} (predicted {self.cost['steps']:,}, ratio {self.step_ratio():.4g}); "
                 f"first-order cell-stages {s.first_order_cell_stages:,}",
                 f"at t = {float(s.time[last]):.6g} s: density {float(s.density[last].min()):.8g} to "
                 f"{float(s.density[last].max()):.8g} kg/m^3, pressure {float(s.pressure[last].min()):.8g} to "
                 f"{float(s.pressure[last].max()):.8g} Pa, Mach up to {float(s.mach_number[last].max()):.6g}",
                 f"density residual last/first {self.residual_drop():.3g}",
                 "misuse counts: " + ", ".join(f"{c} {int(getattr(s, c))}" for c in MISUSE_COUNTS)]
        if s.step_time is not None and len(s.step_time):
            lo, hi, what = self.window()
            flows = ", ".join(f"{t} {r['mass_flow']:.6g}" for t, r in self.boundary_means().items()
                              if r["mass_flow"] is not None and abs(r["mass_flow"]) > 0 and
                              type(self.solver_arguments["boundary_conditions"][t]).__name__ != "SlipWall")
            if flows:
                unit = "kg/s, over the revolution" if self.axisymmetric else "kg/(s m)"
                lines.append(f"mass flow out over {what} ({unit}): {flows}")
            m = self.steady_state()
            if m is not None:
                lines.append("steady state: " + self._steady_summary()["line"])
        return lines

    def step_ratio(self) -> float:
        return float(self.solved.step_count) / self.cost["steps"] if self.cost["steps"] else float("nan")

    def residual_drop(self) -> float:
        r = np.asarray(self.solved.density_residual, dtype=float)
        return float(r[-1] / r[0]) if len(r) and r[0] > 0 else float("nan")

    def arrays(self) -> dict:
        """The mesh, ``centroid`` (T, 2), ``time`` (K,), ``mass_density``, ``pressure``, ``temperature`` and
        ``mach_number`` (K, T), ``velocity`` (K, T, 2) per triangle at every kept instant (0 first) and
        ``density_residual`` (steps,)."""
        s = self.solved
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "centroid": np.asarray(s.cell_centroids, dtype=float),
                "time": np.asarray(s.time, dtype=float),
                "mass_density": np.asarray(s.density, dtype=float),
                "velocity": np.asarray(s.velocity, dtype=float),
                "pressure": np.asarray(s.pressure, dtype=float),
                "temperature": np.asarray(s.temperature, dtype=float),
                "mach_number": np.asarray(s.mach_number, dtype=float),
                "density_residual": np.asarray(s.density_residual, dtype=float)}

    def field_specs(self) -> dict:
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        xy = ["r", "z"] if self.axisymmetric else ["x", "y"]
        k = len(self.solved.time)
        per = lambda q: {"quantity": q, "location": "triangles", "shape": [k, m], "time_axis": "time"}
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                     "components": xy},
                "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                "centroid": {"quantity": "centroid", "location": "triangles", "shape": [m, 2],
                             "components": xy},
                "time": {"quantity": "time", "location": "kept_instants", "shape": [k]},
                "mass_density": per("mass_density"),
                "velocity": {"quantity": "velocity", "location": "triangles", "shape": [k, m, 2], "time_axis": "time",
                             "components": xy},
                "pressure": per("pressure"), "temperature": per("temperature"), "mach_number": per("mach_number"),
                "density_residual": {"quantity": "density_residual", "location": "steps",
                                     "shape": [len(self.solved.density_residual)]}}

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        s = self.solved
        _g, _R, mname = gas(doc)
        steps = int(s.step_count)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "engine": ENGINE,
               "coordinate_system": "axisymmetric" if self.axisymmetric else "cartesian",
               "gas": {"material": mname},
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "conditions": {tag: type(c).__name__ for tag, c in self.solver_arguments["boundary_conditions"].items()},
               "scheme": {k: self.solver_arguments[k] for k in SCHEME_DEFAULTS},
               "study": doc.si["study"].get("type"),
               "step_count": steps,
               "predicted_step_count": int(self.cost["steps"]),
               "step_ratio": self.step_ratio(),
               "max_steps": int(self.solver_arguments["max_steps"]),
               "predicted_cell_steps": int(self.cost["cell_steps"]),
               "seconds_per_cell_step": (self.timings["solve"] / (steps * len(self.mesh.triangles))
                                         if steps else None),
               "first_order_cell_stages": int(s.first_order_cell_stages),
               "first_order_cells": int(s.first_order_cells),
               **{c: int(getattr(s, c)) for c in MISUSE_COUNTS},
               "misuse_edge_stages_by_tag": self.misuse_by_tag(),
               "misuse_in_last_interval": list(self.last_interval),
               "misuse_judged_part": ("the last output interval" if doc.si["study"].get("type") == "transient"
                                      else "the last tenth of the run"),
               "misuse_last_time": {c: {t: vo(float(v), "time") for t, v in (s.misuse_last_time_by_tag or {})
                                        .get(c, {}).items()} for c in MISUSE_COUNTS},
               self.records()[4]["impulse"]: {tag: results_common.tagged_array(v, self.records()[4]["impulse"])
                                              for tag, v in zip(s.boundary_tags, np.asarray(self.records()[3]))},
               "minimum_mass_density": vo(float(np.min(s.density)), "mass_density"),
               "minimum_pressure": vo(float(np.min(s.pressure)), "pressure"),
               "maximum_mach_number": float(np.max(s.mach_number)),
               "density_residual_drop": self.residual_drop(),
               **self._boundary_summary(),
               "steady_state": self._steady_summary(),
               "save_fields": doc.si["results"]["save_fields"]}
        if not math.isfinite(out["step_ratio"]):
            out["step_ratio"] = None
        if not math.isfinite(out["density_residual_drop"]):
            out["density_residual_drop"] = None
        results_common.dumps_summary(out)
        return out

    def _boundary_summary(self) -> dict:
        vo = results_common.value_object
        means = self.boundary_means()
        lo, hi, what = self.window()
        names = self.records()[4]

        def value(v, q):
            return None if v is None else vo(v, q)
        return {"boundary_window": {"from": vo(lo, "time"), "to": vo(hi, "time"), "part": what},
                names["mass_flow"]: {t: {"mean": value(r["mass_flow"], names["mass_flow"]),
                                         "last_step": value(r["mass_flow_last_step"], names["mass_flow"])}
                                     for t, r in means.items()},
                names["force"]: {t: (None if r["force"] is None else
                                     results_common.tagged_array(np.asarray(r["force"]), names["force"]))
                                 for t, r in means.items()},
                "boundary_mean_pressure": {t: vo(r["mean_pressure"], "pressure") for t, r in means.items()
                                           if r["mean_pressure"] is not None},
                "boundary_mean_mach_number": {t: r["mean_mach_number"] for t, r in means.items()
                                              if r["mean_mach_number"] is not None}}

    def _steady_summary(self):
        m = self.steady_state()
        if m is None:
            return None
        out = {k: m[k] for k in ("mass_flow_drift", "mass_imbalance", "mass_flow_amplitude", "force_drift",
                                 "force_amplitude", "settled", "reason", "steps_in_windows", "acoustic_transit_time",
                                 "acoustic_transits", "signal_speed_ratio")}
        out["minimum_acoustic_transits"] = ACOUSTIC_TRANSITS
        vo = results_common.value_object
        out["windows"] = [{"from": vo(lo, "time"), "to": vo(hi, "time")} for lo, hi in m["windows"]]
        out["limits"] = {"drift": STEADY_DRIFT, "imbalance": STEADY_DRIFT, "amplitude": STEADY_AMPLITUDE}
        why = {"not judged": f"shorter than {ACOUSTIC_TRANSITS} acoustic transits",
               "window": "the judged windows cover more than half of the run",
               "too few steps in the windows": "too few steps in the judged windows",
               "nothing to measure": "no boundary to measure"}
        out["window_length"] = vo(m["window_length"], "time")
        out["inflow_shocked"] = self.inflow_shocked()
        out["line"] = ("the mass flow and the force on the boundaries have settled to 1e-2 over the judged windows; "
                       "the flow inside is not judged" if m["settled"] else
                       f"not judged: {why.get(m['reason'], m['reason'])}" if m["settled"] is None else
                       f"not settled ({m['reason']})") + m["faster"]
        if out["inflow_shocked"]:
            out["line"] += ("; but a supersonic inflow is shocked (W-INFLOW-SHOCKED): this is not the flow of the given "
                            "inflow")
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{PHYSICS} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    g, R, mname = gas(doc)
    transient = doc.si["study"].get("type") == "transient"
    marched = "transient" if transient else "marched to end_time " + shown(doc, f"{path}.end_time")
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {PHYSICS}, inviscid ideal gas {mname!r} (gamma {g:g}, R {R:g} J/(kg K)), "
             + ("axisymmetric (r, z), totals over the full revolution" if is_axisymmetric(doc) else "planar per depth")
             + f", one value per triangle, {marched}"]
    def mach(state, velocity):
        speed = math.sqrt(sum(float(v) ** 2 for v in state[velocity]))
        return f" (Mach {speed / math.sqrt(g * state['pressure'] / state['mass_density']):.4g})"
    if p.get("initial") is not None:
        lines.append("  initial state: one state" + mach(p["initial"], "velocity"))
    else:
        lines.append("  initial state per region: " + ", ".join(r + mach(s, "velocity") for r, s in p["initial_per_region"].items()))
    for key in MAPS:
        value = p.get(key)
        if not value:
            continue
        names = ([b + mach(s, "prescribed_velocity") for b, s in value.items()] if key == "supersonic_inflow" else
                 list(value) if key not in ("periodic",) else
                 [" <-> ".join(pair["tags"]) for pair in value])
        lines.append(f"  {key} on " + ", ".join(names))
    lines.append("  scheme: " + ", ".join(f"{k} {p['scheme'][k]}" for k in SCHEME_DEFAULTS))
    lines.append(f"  element_size {shown(doc, 'mesh.element_size')}")
    lines.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUTS[doc.component.dimension]}")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=106,
    validate=validate, run=run, summary=summary_text, result_types=(CompressibleRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a compressible flow stage; use run(document) for flow.compressible2d",
    slots=compressible_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
