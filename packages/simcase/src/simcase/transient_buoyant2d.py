# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient_buoyant2d``: laminar natural convection (Boussinesq) in time, in fluid regions, with heat
conduction in solid regions, solved together.

The document is that of ``thermal.buoyant2d`` (a format 0.3 document with one version 1 ``2d`` component, fluid
and solid regions, the fluid–solid wall ``interface``), with a transient study: ``study.time`` holds uniformly
spaced instants. It is solved by ``galerkin.transient_buoyant_flow.solve_transient_buoyant_flow`` (Taylor–Hood
P2/P1, P2 temperature, backward Euler in the first step and BDF2 after) from rest, with ``initial_temperature``
(a temperature, the affine object of ``thermal.transient2d`` or one value per region). ``prescribed_temperature``
per boundary and ``heat_source_density`` may be one value per study time, linear in time between instants. A solid
stores heat: its material gives ``volumetric_heat_capacity``, or ``specific_heat_capacity`` with its
``mass_density``, as a fluid's does; a solid named in ``quasi_static_solids`` stores none (heat capacity 0).

The run is solved in chunks that end at the output instants (``results.output_times``, default the first and the
last), each continuing BDF2 from the one before (``initial=``): fields are kept at those instants only, series at
every step, and ``results.probes`` are sampled at every step. Before the solve the kind states its estimate of the
wall time and the peak memory (``I-RUN-ESTIMATE``) and refuses a run beyond 24 h or 8 GB (``E-RUN-ESTIMATE``). A
step that does not converge is ``E-STEP-STOPPED``; the instants reached before it are kept with the error
(``error.partial``, which ``simcase run`` saves with ``"complete": false``). See
docs/packages/simcase/transient_buoyant_flow.md.
"""

from __future__ import annotations

import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import buoyant2d as steady
from . import conjugate_heat2d as heat2d
from . import em_axisymmetric as common
from . import flow2d, results_common
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.transient_buoyant2d"
RESULT_FORMAT = "thermal.transient_buoyant2d-result-v1"
FIELD_LAYOUT = "transient-buoyant2d-p2-temperature-taylor-hood-flow-v1"
INTERFACE = steady.INTERFACE
BETA_KEY = steady.BETA_KEY
#: an output instant names the study time within this share of the step (the unit conversion of the instants)
OUTPUT_MATCH = 1e-9

#: the run estimate: single-thread measurements of the engine (graded and uniform 8:1 meshes, two Newton solves a
#: step): 2.2 s per BDF2 step and a peak resident memory of 0.56 GB at 29,475 unknowns, scaled as N^1.5 and N^1.25
#: (5.2 s and 17.8 s per step at 52,603 and 118,827 unknowns, against the measured 5.0 s and 17.6 s)
ESTIMATE_UNKNOWNS = 29475
ESTIMATE_STEP_SECONDS = 2.2
ESTIMATE_PEAK_BYTES = 0.56e9
ESTIMATE_TIME_EXPONENT = 1.5
ESTIMATE_MEMORY_EXPONENT = 1.25
#: the bounds of a document kind: a run estimated beyond them belongs in a script
WALL_TIME_LIMIT = 24 * 3600.0
MEMORY_LIMIT = 8e9

LIMITS = ("constant properties at the reference temperature, laminar, Boussinesq buoyancy, planar 2d, uniform time "
          "steps from rest; flux, convection, velocities, traction and body force constant in time "
          "(thermal.transient_buoyant2d solves the flow and the heat together in time)")
REFUSED = {
    "element_order": "the engine's temperature is P2 (quadratic) only",
    "model": "the flow is always Boussinesq Navier–Stokes; there is no flow model to choose",
    "density_model": "the density is Boussinesq (constant but in the buoyancy); a non-Boussinesq density is not taken",
    "radiation": "surface radiation is not in this kind",
    "enclosure_radiation": "radiation exchange is not in this kind",
    "natural_convection": "natural convection is solved here, not modelled by a coefficient",
    "turbulence": "the flow is laminar: no turbulence model is solved here",
    "thermal_conductivity": "a region document takes thermal_conductivity from materials.<m>",
    "volumetric_heat_capacity": "a region document takes volumetric_heat_capacity from materials.<m>",
    "load_step_count": "gravity continuation belongs to the steady kind; here the run starts from rest and is "
                       "stepped in time by study.time",
    "iteration_limit": "the Newton iterations of a step are the engine's (at most 10 per step); the steps are "
                       "study.time's",
    "initial_velocity": "the run starts from rest: an initial velocity other than rest is not taken",
    "initial": "a restart from an earlier run is not taken (the run starts from initial_temperature at rest)",
    "restart": "a restart from an earlier run is not taken (the run starts from initial_temperature at rest)",
}


# ----------------------------------------------------------------------------- slots

def transient_slots():
    """The physics slots of the entry (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = list(steady.buoyant_slots(TYPE, refused=REFUSED, limits=LIMITS, transient=True))

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}
    out += [q("initial_temperature", "initial_temperature", ("QS", "AV", "OBJECT"), required=True),
            {"pattern": f"{p}.initial_temperature.type", "kind": "enum", "values": ["affine"]},
            q("initial_temperature.reference_temperature", "reference_temperature"),
            q("initial_temperature.temperature_gradient", "temperature_gradient", ("SL", "TA")),
            q("initial_temperature.*", "initial_temperature"),
            {"pattern": f"{p}.{steady.QUASI_STATIC_KEY}", "kind": "structural", "forms": ["LIST"]},
            {"pattern": f"{p}.{steady.QUASI_STATIC_KEY}[]", "kind": "string"},
            {"pattern": "results.output_times", "kind": "quantity", "quantity": "time", "forms": ["TA"],
             "physics_kind": TYPE},
            {"pattern": "results.probes", "kind": "structural", "forms": ["OBJECT"], "physics_kind": TYPE},
            {"pattern": "results.probes.*", "kind": "structural", "forms": ["LIST"], "physics_kind": TYPE},
            {"pattern": "results.probes.*[]", "kind": "shape", "physics_kind": TYPE}]
    return tuple(out)


#: what a time-dependent value of a key that the engine takes constant is refused with
CONSTANT_IN_TIME = ("{key}: the engine takes {what} constant in time (only prescribed_temperature and "
                    "heat_source_density may be one value per study time); give one value")


def _per_time(value, size):
    """Whether an authored value is a series (a tagged array or list of more than ``size`` numbers, or nested)."""
    if isinstance(value, dict) and "values" in value:
        value = value["values"]
    if not isinstance(value, list):
        return False
    return len(value) != size or any(isinstance(v, (list, dict)) for v in value)


def _refuse_03(tree):
    """The geometry form of the steady kind, then the keys this kind takes constant in time, refused by name."""
    out = steady._refuse_03(tree, TYPE)
    if out is not None:
        return out
    physics = tree.get("physics") if isinstance(tree, dict) else None
    for name, entry in (physics.items() if isinstance(physics, dict) else ()):
        if not isinstance(entry, dict) or entry.get("type") != TYPE:
            continue
        at = f"physics.{name}"
        for tag, value in (entry.get("inward_heat_flux") or {}).items() if isinstance(
                entry.get("inward_heat_flux"), dict) else ():
            if _per_time(value, 1) or isinstance(value, list):
                return (f"{at}.inward_heat_flux.{tag}", CONSTANT_IN_TIME.format(key="inward_heat_flux",
                                                                               what="an inward heat flux"))
        for tag, value in (entry.get("convection") or {}).items() if isinstance(entry.get("convection"), dict) else ():
            for key in ("heat_transfer_coefficient", "ambient_temperature"):
                item = value.get(key) if isinstance(value, dict) else None
                if _per_time(item, 1) or isinstance(item, list):
                    return (f"{at}.convection.{tag}.{key}", CONSTANT_IN_TIME.format(key="convection",
                                                                                    what="a convection"))
        flow = entry.get("flow") if isinstance(entry.get("flow"), dict) else {}
        for key, what in (("prescribed_velocity", "a prescribed velocity"), ("traction", "a traction")):
            for tag, value in (flow.get(key) or {}).items() if isinstance(flow.get(key), dict) else ():
                where, series = f"{at}.flow.{key}.{tag}", _per_time(value, 2)
                if isinstance(value, dict) and "profile" in value:       # values over the boundary; its mean is a vector
                    mean = value.get("mean_velocity")
                    where, series = f"{where}.mean_velocity", _per_time(mean, 2) or isinstance(mean, dict) \
                        and "values" not in mean
                if series:
                    return (where, CONSTANT_IN_TIME.format(key=f"flow.{key}", what=what))
        if _per_time(flow.get("body_force_density"), 2):
            return (f"{at}.flow.body_force_density", CONSTANT_IN_TIME.format(key="flow.body_force_density",
                                                                            what="a body force"))
    study = tree.get("study") if isinstance(tree, dict) else None
    for key in (study if isinstance(study, dict) else ()):
        if key not in ("type", "time"):
            return (f"study.{key}", f"study.{key}: {TYPE} steps uniformly over study.time (the engine has no "
                                    "adaptive or non-uniform steps and no restart); a transient study takes type and "
                                    "time")
    return None


# ----------------------------------------------------------------------------- validation

def study_times(doc):
    """The study instants (s), at least two, strictly increasing and uniformly spaced by the engine's rule."""
    from galerkin.kernels import uniform_step
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        common.refuse(f'study: {TYPE} takes {{"type": "transient", "time": ...}}', "study.type")
    times = np.asarray(study_times_03(doc), dtype=float)
    try:
        uniform_step(times)
    except ValueError as exc:
        steps = np.diff(times)
        common.refuse(f"study.time: {exc}; the steps here run from {steps.min():.12g} s to {steps.max():.12g} s. The "
                      "engine steps uniformly (BDF2 with one fixed step, no adaptivity): give uniformly spaced "
                      "instants, or split the run into documents of uniform steps", "study.time", "E-CONTRACT")
    return times


def output_indices(doc, times):
    """The indices into the study times of ``results.output_times`` (default the first and the last)."""
    given = doc.si["results"].get("output_times")
    if given is None:
        return [0, len(times) - 1]
    dt = float(times[1] - times[0])
    out = []
    for i, t in enumerate(given):
        k = int(np.argmin(np.abs(times - float(t))))
        at = f"results.output_times.values[{i}]"
        if abs(times[k] - float(t)) > OUTPUT_MATCH * dt:
            common.refuse(f"{at}: {float(t):.12g} s is not a study time; the nearest study time is {times[k]:.12g} s "
                          f"(index {k}). Fields are saved at study times only", at, "E-CONTRACT")
        if out and k <= out[-1]:
            common.refuse(f"{at}: output times must be strictly increasing study times", at, "E-CONTRACT")
        out.append(k)
    return out


def _series_or_value(value, times, where, what):
    """A constant, or a list of one value per study time (checked here)."""
    if isinstance(value, list):
        if len(value) != len(times):
            common.refuse(f"{where}: give one {what} per study time ({len(times)} values), or one constant; this "
                          f"table has {len(value)}", where, "E-VALUE-FORM")
        return [float(v) for v in value]
    return value


def validate(doc) -> None:
    if doc.si is None:
        common.refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    steady.validate_entry(doc, TYPE)
    name, p, path = common.entry(doc)
    times = study_times(doc)
    output_indices(doc, times)
    for tag, value in (p.get("prescribed_temperature") or {}).items():
        _series_or_value(value, times, f"{path}.prescribed_temperature.{tag}", "temperature")
    if isinstance(p.get("heat_source_density"), list):
        _series_or_value(p["heat_source_density"], times, f"{path}.heat_source_density", "heat source density")
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        where = f"{path}.initial_temperature"
        if "type" in initial or "reference_temperature" in initial or "temperature_gradient" in initial:
            for key in ("type", "reference_temperature", "temperature_gradient"):
                if key not in initial:
                    common.refuse(f"{where}.{key}: the affine initial temperature takes type \"affine\", "
                                  "reference_temperature and temperature_gradient (K/m, [x, y])", f"{where}.{key}",
                                  "E-KEY-MISSING")
            extra = sorted(set(initial) - {"type", "reference_temperature", "temperature_gradient"})
            if extra:
                common.refuse(f"{where}.{extra[0]}: the affine initial temperature takes type, reference_temperature "
                              "and temperature_gradient only; a temperature per region is the other form",
                              f"{where}.{extra[0]}", "E-CONTRACT")
            if len(initial["temperature_gradient"]) != 2:
                common.refuse(f"{where}.temperature_gradient: two components (x, y), in K/m",
                              f"{where}.temperature_gradient", "E-VALUE-FORM")
        elif not initial:
            common.refuse(f"{where}: give a temperature, the affine object or one temperature per region", where,
                          "E-VALUE-FORM")
    probe_points(doc)
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- preparing

def probe_points(doc):
    """``{name: (x, y)}`` in m: ``results.probes`` are points [x, y] in the component's length_unit."""
    from physmat import units
    scale = None
    out = {}
    for pname, point in (doc.si["results"].get("probes") or {}).items():
        at = f"results.probes.{pname}"
        if len(point) != 2 or not all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in point):
            common.refuse(f"{at}: a probe is one point [x, y] of two numbers in the geometry's length unit", at,
                          "E-VALUE-FORM")
        if scale is None:
            scale = units.convert(f"1 {doc.component.length_unit}", "length").value
        out[pname] = (float(point[0]) * scale, float(point[1]) * scale)
    return out


def table_callback(times, values):
    """The prescribed temperature of one tag: ``values`` per study time, linear in time between instants."""
    times, values = np.asarray(times, dtype=float), np.asarray(values, dtype=float)

    def temperature(x, y, t):
        return np.full(np.shape(x), float(np.interp(t, times, values)))
    return temperature


def source_callback(times, values):
    """The heat source density: ``values`` per study time (W/m^3), uniform, linear in time between instants."""
    times, values = np.asarray(times, dtype=float), np.asarray(values, dtype=float)

    def source(points, t):
        return np.full(len(points), float(np.interp(t, times, values)))
    return source


def dof_coordinates(mesh):
    """(N + E, 2) the P2 temperature dofs of ``mesh``: its nodes, then the midpoints of p2_space's edges."""
    from galerkin.kernels import p2_space
    edges = p2_space(mesh).edges
    nodes = np.asarray(mesh.nodes, dtype=float)
    return np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])


def initial_temperature(doc, mesh):
    """(N + E,) K at the P2 dofs: one value; the affine field from the lower-left corner of the mesh (its smallest
    x and y, in m); or one value per region, a dof shared by regions taking the mean of their values."""
    from galerkin.kernels import p2_space
    _name, p, path = common.entry(doc)
    spec = p["initial_temperature"]
    coords = dof_coordinates(mesh)
    if not isinstance(spec, dict):
        return np.full(len(coords), float(spec))
    if spec.get("type") == "affine":
        corner = np.asarray(mesh.nodes, dtype=float).min(axis=0)
        gx, gy = (float(v) for v in spec["temperature_gradient"])
        return (float(spec["reference_temperature"]) + gx * (coords[:, 0] - corner[0])
                + gy * (coords[:, 1] - corner[1]))
    names = list(mesh.region_names)
    for region in spec:
        if region not in names:
            at = f"{path}.initial_temperature.{region}"
            common.refuse(f"{at}: no region of that name in the meshed geometry; its regions are {names}", at,
                          "E-SELECTION-UNKNOWN")
    missing = [r for r in names if r not in spec]
    if missing:
        at = f"{path}.initial_temperature.{missing[0]}"
        common.refuse(f"{at}: an initial temperature per region gives every region one; {missing} has none", at,
                      "E-KEY-MISSING")
    cells = p2_space(mesh).cells
    regions = np.asarray(mesh.regions)
    total, count = np.zeros(len(coords)), np.zeros(len(coords))
    for i, r in enumerate(names):
        dofs = np.unique(cells[regions == i])
        total[dofs] += float(spec[r])
        count[dofs] += 1
    return total / count


@dataclass
class TransientPrepared:
    """The steady kind's preparation (split mesh, materials, the engine's constant arguments) plus the time data."""
    steady: object
    kwargs: dict
    times: np.ndarray
    outputs: list
    initial_temperature: np.ndarray
    probes: dict
    tables: dict

    def __getattr__(self, name):                       # mesh, fluid_mesh, region_materials, material_values, ...
        if name == "steady":
            raise AttributeError(name)
        return getattr(self.steady, name)

    @property
    def held_temperatures(self):
        return self.steady.held_temperatures

    @property
    def heat_kwargs(self):
        return {**self.steady.heat_kwargs, "prescribed_temperature": self.kwargs["prescribed_temperature"]}


def prepare(doc, meshed=None) -> TransientPrepared:
    """The engine's arguments; ``meshed`` = ``steady.buoyant2d_mesh(doc)`` reuses a region mesh."""
    from galerkin.transient_buoyant_flow import MATCH
    _name, p, path = common.entry(doc)
    base = steady.prepare(doc, meshed, timed=True)
    kwargs = dict(base.kwargs)
    for key in ("continuation_steps", "newton_iterations"):
        kwargs.pop(key)
    # the corner rule's callbacks (x, y) hold a corner point at the value of the name written first; the engine's
    # callbacks take (x, y, t): the same values at every instant
    kwargs["prescribed_velocity"] = {tag: (_in_time(v) if callable(v) else v)
                                     for tag, v in kwargs["prescribed_velocity"].items()}
    times = study_times(doc)
    outputs = output_indices(doc, times)
    initial = initial_temperature(doc, base.mesh)
    prescribed, tables, free = {}, {}, {}
    from galerkin.kernels import p2_space
    space = p2_space(base.mesh)
    for tag, value in kwargs["prescribed_temperature"].items():
        dofs = _tag_dofs(base.mesh, space, tag)
        if tag not in base.held_temperatures:                            # an inlet: its points on a solid are free
            held = np.isin(dofs, [d for d in base.held_temperatures if not isinstance(d, str)])
            free[tag], dofs = dofs[~held], dofs[held]
        if isinstance(value, tuple):
            tables[tag] = value
            prescribed[tag] = table_callback(times, value)
            first = float(value[0])
            worst = int(np.argmax(np.abs(initial[dofs] - first)))
            there = float(initial[dofs][worst])
            if abs(there - first) > MATCH * max(abs(there), abs(first)):
                at = f"{path}.prescribed_temperature.{tag}"
                common.refuse(f"{at}: the table's first value {first!r} K is not the initial temperature on {tag!r} "
                              f"({there!r} K at x = {space_point(base.mesh, space, dofs[worst])}); at the first "
                              "study time they must agree (to 1e-12 relative, the engine's rule for two "
                              "temperatures of one dof). Start the table at the initial temperature, or give "
                              f"{tag!r} a constant: a constant prescribed temperature may step from the initial "
                              "state at once", at, "E-CONTRACT")
        else:
            prescribed[tag] = value
    kwargs["prescribed_temperature"] = prescribed
    if free:
        kwargs["free_temperature_dofs"] = free
    if isinstance(kwargs["heat_source_density"], tuple):
        tables["heat_source_density"] = kwargs["heat_source_density"]
        kwargs["heat_source_density"] = source_callback(times, kwargs["heat_source_density"])
    probes = probe_points(doc)
    _refuse_probes_outside(base.mesh, probes)
    if probes:
        kwargs["probes"] = probes
    return TransientPrepared(base, kwargs, times, outputs, initial, probes, tables)


def _in_time(callback):
    def velocity(x, y, t):
        return callback(x, y)
    return velocity


def _tag_dofs(mesh, space, tag):
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    mids = [space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()]
    return np.array(sorted(set(edges.ravel().tolist()) | set(mids)), dtype=int)


def space_point(mesh, space, dof):
    x = dof_coordinates(mesh)[dof]
    return f"({x[0]:.6g}, {x[1]:.6g}) m"


def _refuse_probes_outside(mesh, probes):
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    det = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
    for name, (x, y) in probes.items():
        l1 = ((x - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (y - a[:, 1])) / det
        l2 = ((b[:, 0] - a[:, 0]) * (y - a[:, 1]) - (x - a[:, 0]) * (b[:, 1] - a[:, 1])) / det
        if not np.any((l1 >= -1e-10) & (l2 >= -1e-10) & (1 - l1 - l2 >= -1e-10)):
            at = f"results.probes.{name}"
            common.refuse(f"{at}: ({x:.6g}, {y:.6g}) m is outside the meshed geometry", at, "E-SELECTION-UNKNOWN")


# ----------------------------------------------------------------------------- the run estimate

def unknowns(prep):
    """(velocity, pressure, temperature) unknowns: 2 per fluid P2 dof, 1 per fluid node, 1 per P2 dof."""
    def p2_count(mesh):
        tri = np.asarray(mesh.triangles, dtype=int)
        edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [0, 2]]]), axis=1), axis=0)
        return len(mesh.nodes) + len(edges)
    fluid = prep.fluid_mesh
    return 2 * p2_count(fluid), len(fluid.nodes), p2_count(prep.mesh)


def run_estimate(prep):
    """{"unknowns", "steps", "wall_time" (s), "peak_memory" (bytes)} by the model of ESTIMATE_*."""
    n = sum(unknowns(prep))
    steps = len(prep.times) - 1
    per_step = ESTIMATE_STEP_SECONDS * (n / ESTIMATE_UNKNOWNS) ** ESTIMATE_TIME_EXPONENT
    memory = ESTIMATE_PEAK_BYTES * (n / ESTIMATE_UNKNOWNS) ** ESTIMATE_MEMORY_EXPONENT + 8.0 * 4 * n * len(prep.outputs)
    return {"unknowns": int(n), "steps": int(steps), "step_seconds": float(per_step),
            "wall_time": float(per_step * steps), "peak_memory": float(memory)}


def _estimate_text(e):
    return (f"{e['unknowns']} unknowns (velocity, pressure and temperature), {e['steps']} steps: estimated "
            f"{e['wall_time']:.3g} s of wall time ({e['step_seconds']:.3g} s per step, single thread) and "
            f"{e['peak_memory'] / 1e9:.3g} GB of peak memory")


def check_estimate(doc, prep):
    """I-RUN-ESTIMATE, or E-RUN-ESTIMATE beyond WALL_TIME_LIMIT or MEMORY_LIMIT (before any solve)."""
    from physmat.units import Diagnostic
    e = run_estimate(prep)
    over = [what for what, value, limit in (("wall time", e["wall_time"], WALL_TIME_LIMIT),
                                            ("memory", e["peak_memory"], MEMORY_LIMIT)) if value > limit]
    if over:
        raise DocumentError(f"study.time: {_estimate_text(e)}, beyond the bound of this document kind for "
                            f"{' and '.join(over)} ({WALL_TIME_LIMIT / 3600:g} h of wall time, {MEMORY_LIMIT / 1e9:g} "
                            "GB of memory). Coarsen the mesh, take fewer steps or output instants, or run the study "
                            "as a script on galerkin.transient_buoyant_flow", path="study.time", code="E-RUN-ESTIMATE")
    note = Diagnostic("I-RUN-ESTIMATE", "study.time", _estimate_text(e))
    doc.diagnostics.append(note)
    return e, note


# ----------------------------------------------------------------------------- solving

class StepStoppedError(DocumentError):
    """``E-STEP-STOPPED``: a time step did not converge. ``partial`` is the result of the instants reached before it
    (``"complete": false``), or None; ``step`` and ``time`` name the failed step."""
    partial = None
    step = None
    time = None

    def __reduce__(self):
        state = {key: value for key, value in self.__dict__.items() if key != "partial"}
        return (_step_stopped, (self.message, self.path), state)


def _step_stopped(message, path):
    return StepStoppedError(message, path=path, code="E-STEP-STOPPED")


def solve_chunks(prep):
    """Solve in chunks that end at the output instants (and the last instant), each continuing BDF2 from the one
    before; returns what was gathered (``_Collected``). A failed step raises the engine's error with ``collected``
    (what was reached, the failed chunk's partial levels included) and ``step`` (its index into the study times)."""
    from galerkin.transient_buoyant_flow import TransientBuoyantFlowConvergenceError, solve_transient_buoyant_flow
    t = prep.times
    last = len(t) - 1
    ends = sorted(set(k for k in prep.outputs if k > 0) | {last})
    collected = _Collected(prep)
    previous, start = None, 0
    for end in ends:
        kwargs = dict(prep.kwargs)
        chunk_time = t[start:end + 1]
        if previous is None:
            kwargs["initial_temperature"] = prep.initial_temperature
        else:
            kwargs.update(continued_from(previous))
        kwargs["field_interval"] = len(chunk_time)            # level 0 and the last two
        try:
            result = solve_transient_buoyant_flow(prep.mesh, time=chunk_time, **kwargs)
        except TransientBuoyantFlowConvergenceError as exc:
            if exc.partial is not None:
                collected.add(exc.partial, start)
            exc.collected, exc.step = collected, start + exc.time_index
            raise
        collected.add(result, start)
        previous, start = result, end
    return collected


def continued_from(previous):
    """The engine's arguments that continue a chunk from the one before: its last two levels (BDF2 goes on)."""
    return {"initial": previous}


class _Collected:
    """The levels at the output instants and the series at every step, gathered over the chunks."""

    def __init__(self, prep):
        self.prep = prep
        self.levels = {}                               # study index -> (velocity, pressure, temperature)
        self.series = {}
        self.warnings = []                             # (text, first step, last step) per chunk
        self.rayleigh = {}
        self.last_level = None                         # (study index, velocity, pressure, temperature)
        self.geometry = None                           # fluid_mesh, velocity_edges, fluid_nodes, fluid_parts, edges
        self.time_step = None
        self.steps_done = 0

    def add(self, result, start):
        r = result
        if self.geometry is None:
            self.geometry = SimpleNamespace(fluid_mesh=r.fluid_mesh, velocity_edges=np.asarray(r.velocity_edges),
                                            fluid_nodes=np.asarray(r.fluid_nodes), fluid_parts=r.fluid_parts,
                                            edges=np.asarray(r.edges), mesh=r.mesh)
            self.time_step = float(r.time_step)
        steps = np.asarray(r.field_steps)
        for i, n in enumerate(steps.tolist()):
            k = start + n
            if k in self.prep.outputs and k not in self.levels:
                self.levels[k] = (np.asarray(r.velocity[i]), np.asarray(r.pressure[i]), np.asarray(r.temperature[i]))
        if len(steps):
            n = int(steps[-1])
            self.last_level = (start + n, np.asarray(r.velocity[-1]), np.asarray(r.pressure[-1]),
                               np.asarray(r.temperature[-1]))
        first = not self.series
        for name in ("time", "stored_heat_per_depth", "kinetic_energy_per_depth"):
            values = np.asarray(getattr(r, name), dtype=float)
            self.series.setdefault(name, []).append(values if first else values[1:])
        for name in ("heat_storage_rate_per_depth", "generated_heat_rate_per_depth", "prescribed_heat_rate_per_depth",
                     "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
                     "advective_heat_rate_per_depth", "residual_heat_rate_per_depth",
                     "heat_rate_imbalance_per_depth", "relative_energy_balance", "enthalpy_outflow_per_depth",
                     "divergence_heat_defect_per_depth", "relative_heat_defect", "newton_solves",
                     "stopped_at_rounding"):
            self.series.setdefault(name, []).append(np.asarray(getattr(r, name)))
        for tag, values in r.reaction_heat_rate_per_depth.items():
            self.series.setdefault(("reaction", tag), []).append(np.asarray(values, dtype=float))
        for kind in ("velocity", "temperature", "pressure"):
            for name, values in getattr(r, f"probe_{kind}").items():
                values = np.asarray(values, dtype=float)
                self.series.setdefault((f"probe_{kind}", name), []).append(
                    values if (first or kind == "pressure") else values[1:])
        self.steps_done = start + len(r.time) - 1
        for text in r.warnings:
            self.warnings.append((_global_step(text, start), start + 1, start + len(r.time) - 1))
        for name, ra in r.rayleigh_number.items():
            self.rayleigh[name] = max(float(ra), self.rayleigh.get(name, float(ra)))

    def array(self, key):
        parts = self.series.get(key)
        return np.concatenate(parts) if parts else np.zeros(0)


_STEP = re.compile(r"time step (\d+) \(t = ")


def _global_step(text, start):
    """An engine warning with its chunk's step numbers counted from the start of the run."""
    return _STEP.sub(lambda m: f"time step {int(m.group(1)) + start} (t = ", text)


#: the step references of an engine warning: the step it names and the instant of a largest value
_STEP_REFERENCE = re.compile(r"at time step \d+ \(t = [^)]*\)\s*")
_LARGEST_AT = re.compile(r"\s*\(the largest over the steps, at t = [^)]*\)")
_NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def without_steps(text):
    """An engine warning with its step references taken out."""
    return _LARGEST_AT.sub("", _STEP_REFERENCE.sub("", text))


def step_ranges(ranges):
    """``[(first, last)]`` step ranges, sorted and joined where they meet: "time steps 3–7 and 12–15"."""
    joined = []
    for first, last in sorted(ranges):
        if joined and first <= joined[-1][1] + 1:
            joined[-1][1] = max(joined[-1][1], last)
        else:
            joined.append([first, last])
    parts = [f"{a}" if a == b else f"{a}–{b}" for a, b in joined]
    single = len(joined) == 1 and joined[0][0] == joined[0][1]
    words = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]
    return ("time step " if single else "time steps ") + words


def merged_warnings(warnings):
    """One text per warning of the run from ``[(text, first step, last step)]``, one entry per chunk that gave it.
    A warning given in one chunk is the engine's text (its steps counted from the start of the run). One given in
    several chunks (the same text once its step references are taken out, other figures aside) is that text, from
    the last chunk that gave it, naming the step ranges of those chunks and, when the figures differ, whose they
    are."""
    groups = {}
    for text, first, last in warnings:
        plain = without_steps(text)
        groups.setdefault((warning_code(plain), _NUMBER.sub("#", plain)), []).append((text, plain, first, last))
    out = []
    for found in groups.values():
        if len(found) == 1:
            out.append(found[0][0])
            continue
        _text, plain, first, last = found[-1]
        figures = (f"; the figures are those of {step_ranges([(first, last)])}"
                   if len({p for _t, p, _f, _l in found}) > 1 else "")
        out.append(f"{plain} (in {step_ranges([(f, l) for _t, _p, f, l in found])}{figures})")
    return out


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


def solve_transient_buoyant2d(doc, meshed, verbose=False):
    """Solve a document on ``meshed`` = ``buoyant2d.buoyant2d_mesh(doc)``, as ``run`` does."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return _finish(doc, prepare(doc, meshed), verbose)


def _finish(doc, prep, verbose):
    _name, _p, path = common.entry(doc)
    from galerkin.transient_buoyant_flow import TransientBuoyantFlowConvergenceError
    estimate, _note = check_estimate(doc, prep)
    start = time.perf_counter()
    try:
        collected = solve_chunks(prep)
    except TransientBuoyantFlowConvergenceError as exc:
        _stopped(doc, prep, exc, estimate, time.perf_counter() - start)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = TransientBuoyantRunResult(doc, prep, collected, {"mesh": prep.mesh_seconds,
                                                              "solve": time.perf_counter() - start}, estimate)
    result.add_warnings()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


#: a failed step up to this index gets the advice of a shorter first step or a ramp (a choice, not measured: the
#: first backward Euler step and the first two BDF2 steps)
EARLY_STEPS = 3


def _stopped(doc, prep, exc, estimate, seconds):
    collected = getattr(exc, "collected", None)
    step, at_time = int(exc.step), float(exc.time)
    reason = str(exc)
    partial = None
    advice = ""
    if collected is not None and collected.last_level is not None:
        partial = TransientBuoyantRunResult(doc, prep, collected, {"mesh": prep.mesh_seconds, "solve": seconds},
                                            estimate, stopped={"step": step, "time": at_time, "reason": reason})
        partial.add_warnings()
        advice = steady.inflow_advice(partial.inflow_at_last_level())
        partial.log = [results_common.log_header(doc).rstrip("\n"), *partial.result_lines()]
    kept = (f"; the output instants reached before it ({', '.join(f'{prep.times[k]:.6g} s' for k in partial.instants)}"
            f" and the series up to t = {prep.times[collected.steps_done]:.6g} s) are kept with this error "
            "(error.partial; simcase run saves them, marked incomplete)" if partial is not None and partial.instants
            else "; no output instant was reached before it")
    early = (f" A step this early (step {step} of {len(prep.times) - 1}) can fail because the run starts at once from "
             "rest across the full temperature difference: ramp the prescribed temperature over the first steps (a "
             "tagged array, as the transient_buoyant_glazing_warmup example does), or take a shorter first step (the "
             "study's steps are uniform, so this shortens every step)" if step <= EARLY_STEPS else "")
    _name, _p, path = common.entry(doc)
    stated = steady.stated_reference_advice(prep.steady, path)
    error = StepStoppedError(
        f"study.time: time step {step} (t = {at_time:.6g} s) did not converge ({reason}){kept}. In the document: "
        + (f"{stated}. Then, if it still stops: " if stated else "")
        + (advice if advice else "take a smaller step (more study times over the same span)")
        + (f".{early}" if early else ""), path=f"{path}.reference_temperature" if stated else "study.time",
        code="E-STEP-STOPPED")
    error.partial, error.step, error.time = partial, step, at_time
    raise error from exc


# ----------------------------------------------------------------------------- results

class _Instant(steady.BuoyantRunResult):
    """One saved level, as the steady kind's post-processing reads it (heat rates, region temperatures, boundary
    flows, the gap Nusselt number)."""

    def __init__(self, doc, prep, geometry, level, reactions, step, generated=0.0):
        velocity, pressure, temperature = level
        flow = SimpleNamespace(mesh=geometry.fluid_mesh, velocity=velocity, edges=geometry.velocity_edges,
                               pressure=pressure)
        heat = SimpleNamespace(temperature=temperature, element_order=2,
                               reaction_heat_rate_per_depth=np.zeros(len(temperature)))
        engine = SimpleNamespace(fluid_mesh=geometry.fluid_mesh, temperature=temperature,
                                 fluid_nodes=geometry.fluid_nodes, fluid_parts=geometry.fluid_parts,
                                 velocity=velocity, pressure=pressure)
        super().__init__(doc, prep, flow, heat, {}, [], engine=engine)
        self.reactions, self.step, self.generated = reactions, step, generated

    def heat_by_tag(self):
        """Per heat boundary name: the heat entering through it at this instant (W/m); a prescribed temperature's
        is the engine's reaction of the step that reaches it, mass term included (at the first instant, none)."""
        out = heat2d.ConjugateRunResult.heat_by_tag(self)
        for tag in self.prepared.kwargs["prescribed_temperature"]:
            out[tag] = float(self.reactions[tag]) if self.reactions is not None else 0.0
        return out

    def freed_inlets(self):
        time = float(self.prepared.times[self.step])
        return {t: float(v(np.zeros(1), np.zeros(1), time)[0]) if callable(v) else v
                for t, v in heat2d.ConjugateRunResult.freed_inlets(self).items()}

    def largest_heat_rate(self):
        return max(abs(self.generated), *map(abs, self.heat_by_tag().values()), np.finfo(float).tiny)

    def inlet_heat(self, tags):
        """The engine gives the heat of a whole boundary at an instant: that of a boundary on a solid too is counted as the
        solid's, the fluid's part in it."""
        from .conjugate_common import sides_held
        heat = self.heat_by_tag()
        held = {t: all(sides_held(self.mesh, t, self.prepared.fluid_regions, 2)) for t in tags}
        return {t: {"solid": heat[t] if held[t] else 0.0, "fluid": 0.0 if held[t] else heat[t]} for t in tags}


@dataclass
class TransientBuoyantRunResult:
    """A thermal.transient_buoyant2d result in SI, per metre of depth: the fields at the output instants reached and
    the series at every step. ``stopped`` (a failed step) marks a partial result."""
    doc: Document
    prepared: TransientPrepared
    collected: _Collected
    timings: dict
    estimate: dict
    stopped: dict | None = None
    log: list = field(default_factory=list)
    warnings: list = field(default_factory=list)

    physics_type = TYPE
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def mesh(self):
        return self.prepared.mesh

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def instants(self) -> list:
        """The study indices of the saved output instants."""
        return sorted(self.collected.levels)

    @property
    def output_times(self) -> np.ndarray:
        return self.prepared.times[self.instants]

    @property
    def time(self) -> np.ndarray:
        return self.collected.array("time")

    def field(self, name) -> np.ndarray:
        """``velocity`` (F, n_f + e_f, 2), ``pressure`` (F, n_f) or ``temperature`` (F, N + E) at the instants."""
        index = {"velocity": 0, "pressure": 1, "temperature": 2}[name]
        return np.stack([self.collected.levels[k][index] for k in self.instants])

    def series(self, name):
        """A series over the run: ``time`` and the energies (S+1,), the engine's per-step rates (S,); ``("reaction",
        tag)`` and ``("probe_velocity", name)`` and the like as the engine's mappings."""
        return self.collected.array(name)

    def _reactions_at(self, k):
        if k == 0:
            return None
        return {tag: float(self.collected.array(("reaction", tag))[k - 1])
                for tag in self.prepared.kwargs["prescribed_temperature"]}

    def instant(self, k) -> _Instant:
        return _Instant(self.doc, self.prepared, self.collected.geometry, self.collected.levels[k],
                        self._reactions_at(k), k,
                        float(self.collected.array("generated_heat_rate_per_depth")[k - 1]) if k > 0 else 0.0)

    def inflow_at_last_level(self) -> dict:
        """The borders without a prescribed temperature where fluid enters at the last level computed."""
        k, velocity, pressure, _temperature = self.collected.last_level
        last = {"velocity": velocity, "velocity_edges": self.collected.geometry.velocity_edges, "pressure": pressure}
        return steady.inflow_without_temperature(self.prepared, last)

    # warnings ---------------------------------------------------------------------------------------------------

    def warning_path(self, code):
        _name, p, path = common.entry(self.doc)
        if code == "W-INPUT-JUMP":                     # the source's path when it is the only table
            only_source = list(self.prepared.tables) == ["heat_source_density"]
            return f"{path}.heat_source_density" if only_source else f"{path}.prescribed_temperature"
        return {"W-NON-BOUSSINESQ": f"{path}.reference_temperature",
                "W-TURBULENCE-LIKELY": f"{path}.gravitational_acceleration",
                "W-ROUNDING-RESOLUTION": f"{path}.prescribed_temperature",
                "W-HEAT-DEFECT": "study.time", "W-NEWTON-RESIDUAL": "study.time",
                steady.ENGINE_WARNING: path}[code]

    def add_warnings(self):
        from physmat.units import Diagnostic
        _name, p, path = common.entry(self.doc)
        notes = []
        for text in dict.fromkeys(merged_warnings(self.collected.warnings)):
            code = warning_code(text)
            text = document_advice(code, text)
            if code == "W-NON-BOUSSINESQ":
                text = steady.ideal_gas_advice(text, self.prepared.steady, transient=True)
            notes.append(Diagnostic(code, self.warning_path(code), text))
        if self.instants and self.instants[-1] > 0:     # the first instant is at rest, whatever the inlet prescribes
            last = self.instant(self.instants[-1])
            notes += flow2d.flow_rate_notes(last.prescribed_flow(), f"{path}.flow")
            notes += last.inlet_notes(last.boundary_flows(), path)
        entering, reference = {}, {}
        for k in self.instants:
            instant = self.instant(k)
            for tag, v in instant.backflow(instant.boundary_flows()).items():
                entering.setdefault(tag, []).append((float(self.prepared.times[k]), v["share"]))
            for found in instant.open_reference():
                if not found["warned"]:
                    continue
                reference.setdefault(found["part"], []).append((float(self.prepared.times[k]), found))
        for part, found in sorted(reference.items()):
            times = ", ".join(f"{t:.6g}" for t, _f in found)
            when = (f" at t = {times} s" if len(found) == 1 else
                    f" at t = {times} s (the numbers are those at t = {found[-1][0]:.6g} s)")
            notes.append(Diagnostic("W-OPEN-REFERENCE", f"{path}.reference_temperature",
                                    steady.open_reference_message(found[-1][1], path, when)))
        for tag, found in entering.items():
            at = ", ".join(f"t = {t:.6g} s ({share:.3g} of its flow)" for t, share in found)
            notes.append(Diagnostic("W-BACKFLOW-TEMPERATURE", f"{path}.flow",
                                    f"fluid enters through {tag!r} at {at}, and {tag!r} has no prescribed_temperature: "
                                    "the temperature of the entering fluid there is what the outflow condition (zero "
                                    "conductive flux) gives, not reference_temperature nor a value you chose"))
        notes += steady.material_notes(self.doc, self.prepared.steady, "a solid here (conduction and stored heat)",
                                       read=True)
        self.warnings = notes
        self.doc.diagnostics.extend(notes)

    # output -----------------------------------------------------------------------------------------------------

    def result_lines(self) -> list:
        times = self.prepared.times
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles "
                 f"({self.prepared.split} corner triangle(s) split); flow on {', '.join(self.prepared.fluid_regions)} "
                 f"({len(self.collected.geometry.fluid_parts)} part(s)); temperature P2, "
                 f"{self.prepared.kwargs['stabilization']}",
                 f"time: {len(times) - 1} steps of {self.collected.time_step:.6g} s from {times[0]:.6g} s to "
                 f"{times[-1]:.6g} s; " + _estimate_text(self.estimate),
                 "output instants: " + ", ".join(f"{times[k]:.6g} s" for k in self.instants)]
        if self.instants:
            k = self.instants[-1]
            instant = self.instant(k)
            speed = np.linalg.norm(self.collected.levels[k][0], axis=1)
            lines += ["at t = " + f"{times[k]:.6g} s: temperature " + "; ".join(
                          f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K" for r, v in
                          instant.region_temperatures().items()) + f"; largest |u| {float(speed.max()):.4g} m/s",
                      "heat in per boundary: " + ", ".join(f"{t} {v:.6g} W/m" for t, v in instant.heat_by_tag().items())]
        defect = self.collected.array("relative_heat_defect")
        if len(defect):
            lines.append(f"largest relative heat defect {float(defect.max()):.3g}; Newton solves per step "
                         f"{int(self.collected.array('newton_solves').min())} to "
                         f"{int(self.collected.array('newton_solves').max())}")
        if self.stopped:
            lines.append(f"stopped: time step {self.stopped['step']} (t = {self.stopped['time']:.6g} s) did not "
                         "converge; the result is incomplete")
        return lines

    def arrays(self) -> dict:
        g = self.collected.geometry
        from scipy.spatial import cKDTree
        part = np.full(len(g.fluid_mesh.nodes), -1, dtype=np.int64)
        for i, entry in enumerate(g.fluid_parts):
            part[np.asarray(entry["nodes"])] = i
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "edges": np.asarray(g.edges, dtype=np.int64),
               "flow_triangles": np.asarray(g.fluid_mesh.triangles, dtype=np.int64),
               "flow_node_to_node": np.asarray(cKDTree(np.asarray(self.mesh.nodes, dtype=float)).query(
                   np.asarray(g.fluid_mesh.nodes))[1], dtype=np.int64),
               "flow_edges": np.asarray(g.velocity_edges, dtype=np.int64),
               "flow_node_part": part,
               "output_times": np.asarray(self.output_times, dtype=float)}
        if self.instants:
            out.update(temperature=self.field("temperature"), velocity=self.field("velocity"),
                       pressure=self.field("pressure"))
        return out

    def field_specs(self) -> dict:
        g = self.collected.geometry
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        nt = n + len(g.edges)
        fn, fm, fe = len(g.fluid_mesh.nodes), len(g.fluid_mesh.triangles), len(g.velocity_edges)
        f = len(self.instants)
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                      "components": ["x", "y"]},
                 "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                 "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                 "edges": {"quantity": None, "location": "edge_connectivity", "shape": [nt - n, 2]},
                 "flow_triangles": {"quantity": None, "location": "flow_triangle_connectivity", "shape": [fm, 3]},
                 "flow_node_to_node": {"quantity": None, "location": "flow_nodes", "shape": [fn]},
                 "flow_edges": {"quantity": None, "location": "flow_edge_connectivity", "shape": [fe, 2]},
                 "flow_node_part": {"quantity": None, "location": "flow_nodes", "shape": [fn]},
                 "output_times": {"quantity": "time", "location": "output_times", "shape": [f]}}
        if self.instants:
            specs.update({
                "temperature": {"quantity": "temperature", "location": "p2_nodes_then_edge_midpoints",
                                "shape": [f, nt], "time_axis": "output_times"},
                "velocity": {"quantity": "velocity", "location": "flow_p2_nodes_then_edge_midpoints",
                             "shape": [f, fn + fe, 2], "time_axis": "output_times", "components": ["x", "y"]},
                "pressure": {"quantity": "pressure", "location": "flow_nodes", "shape": [f, fn],
                             "time_axis": "output_times"}})
        return specs

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, prep, c = self.doc, self.prepared, self.collected
        name, p, _path = common.entry(doc)
        times = prep.times
        regions = np.asarray(self.mesh.regions)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "complete": self.complete,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r],
                               "role": "fluid" if r in prep.fluid_regions else "solid",
                               "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "flow_nodes": int(len(c.geometry.fluid_mesh.nodes)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "element_order": 2, "stabilization": prep.kwargs["stabilization"],
               "split_corner_triangles": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "reference_temperature": vo(float(p["reference_temperature"]), "reference_temperature"),
               "material_values": steady.material_summary(prep.material_values),
               "fluid_parts": [{"regions": list(part["regions"]), "flow_nodes": int(len(part["nodes"])),
                                "enclosed": bool(part["enclosed"])} for part in c.geometry.fluid_parts],
               "pressure_note": steady.PRESSURE_NOTE + "; at the first instant the pressure is not defined (NaN in "
                                "the fields)",
               "rayleigh_number": dict(c.rayleigh),
               "rayleigh_number_note": "the largest over the steps",
               "time_step": vo(c.time_step, "time_step"), "step_count": int(len(times) - 1),
               "steps_computed": int(c.steps_done),
               "saved_times": ta(self.output_times, "time"),
               "run_estimate": {"unknowns": self.estimate["unknowns"], "steps": self.estimate["steps"],
                                "wall_time": vo(self.estimate["wall_time"], "wall_time"),
                                "peak_memory_bytes": self.estimate["peak_memory"]}}
        if self.stopped:
            out["stopped_at_step"] = {"step": self.stopped["step"], "time": vo(self.stopped["time"], "time"),
                                      "reason": self.stopped["reason"]}
        if self.instants:
            k = self.instants[-1]
            instant = self.instant(k)
            speed = np.linalg.norm(c.levels[k][0], axis=1)
            nusselt, note = instant.gap_nusselt()
            flows = {t: v for t, v in instant.boundary_flows().items() if t != INTERFACE}
            out["last_instant"] = {
                "time": vo(float(times[k]), "time"),
                "maximum_speed": vo(float(speed.max()) if len(speed) else 0.0, "velocity"),
                "temperature_by_region": {r: {key: vo(v, "temperature") for key, v in t.items()}
                                          for r, t in instant.region_temperatures().items()},
                "inward_heat_rate_per_depth": {t: vo(v, "heat_rate_per_depth")
                                               for t, v in instant.heat_by_tag().items()},
                "nusselt_number_by_part": nusselt,
                "outward_enthalpy_flow_per_depth": {t: vo(v["enthalpy_flow"], "heat_rate_per_depth")
                                                    for t, v in flows.items()},
                "volumetric_flow_rate_per_depth": {t: vo(v["flow"], "volumetric_flow_rate_per_depth")
                                                   for t, v in flows.items()}}
            if k > 0:
                out["last_instant"]["prescribed_flow"] = flow2d.flow_rate_values(instant.prescribed_flow(flows))
            out["last_instant"]["open_boundary_reference"] = steady.open_reference_values(instant.open_reference())
            if note:
                out["last_instant"]["nusselt_number_note"] = note
        defect = c.array("relative_heat_defect")
        if len(defect):
            worst = int(np.argmax(defect))
            out["largest_relative_heat_defect"] = {"value": float(defect[worst]), "step": worst + 1,
                                                   "time": vo(float(times[worst + 1]), "time")}
        series = {"time": ta(self.time, "time"),
                  "stored_heat_per_depth": ta(c.array("stored_heat_per_depth"), "stored_heat_per_depth"),
                  "kinetic_energy_per_depth": ta(c.array("kinetic_energy_per_depth"), "kinetic_energy_per_depth"),
                  "inward_heat_rate_per_depth": {tag: ta(c.array(("reaction", tag)), "heat_rate_per_depth")
                                                 for tag in prep.kwargs["prescribed_temperature"]},
                  "inward_flux_heat_rate_per_depth": ta(-c.array("outward_prescribed_heat_rate_per_depth"),
                                                        "heat_rate_per_depth"),
                  "inward_convective_heat_rate_per_depth": ta(-c.array("outward_convective_heat_rate_per_depth"),
                                                              "heat_rate_per_depth"),
                  "generated_heat_rate_per_depth": ta(c.array("generated_heat_rate_per_depth"),
                                                      "heat_rate_per_depth"),
                  "heat_storage_rate_per_depth": ta(c.array("heat_storage_rate_per_depth"), "heat_rate_per_depth"),
                  "prescribed_heat_rate_per_depth": ta(c.array("prescribed_heat_rate_per_depth"),
                                                       "heat_rate_per_depth"),
                  "advective_heat_rate_per_depth": ta(c.array("advective_heat_rate_per_depth"),
                                                      "heat_rate_per_depth"),
                  "residual_heat_rate_per_depth": ta(c.array("residual_heat_rate_per_depth"),
                                                     "heat_rate_per_depth"),
                  "outward_enthalpy_flow_per_depth": ta(c.array("enthalpy_outflow_per_depth"),
                                                        "heat_rate_per_depth"),
                  "relative_energy_balance": [float(v) for v in c.array("relative_energy_balance")],
                  "relative_heat_defect": [float(v) for v in defect],
                  "newton_solves": [int(v) for v in c.array("newton_solves")]}
        if prep.probes:
            series["probes"] = {
                pname: {"point": ta(point, "position"),
                        "velocity": {"unit": "m/s", "values": [[float(a), float(b)] for a, b in
                                                              c.array(("probe_velocity", pname)).reshape(-1, 2)]},
                        "temperature": ta(c.array(("probe_temperature", pname)), "temperature"),
                        "pressure": ta(c.array(("probe_pressure", pname)), "pressure")}
                for pname, point in prep.probes.items()}
        out["series"] = series
        out["series_note"] = ("time, stored_heat_per_depth, kinetic_energy_per_depth and the probes' velocity and "
                              "temperature at every study time reached; the rates, the balances, the Newton solves "
                              "and the probes' pressure per step, at the instant it reaches")
        out["warnings"] = [d.code for d in self.warnings]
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
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT), metadata_json=results_common.metadata_json(summary))
        return outdir


#: the engine's warnings, by their first words, and the codes they become
WARNING_CODES = (("non-Boussinesq", "W-NON-BOUSSINESQ"), ("turbulence likely", "W-TURBULENCE-LIKELY"),
                 ("rounding limits the resolution", "W-ROUNDING-RESOLUTION"),
                 ("time-dependent inputs jump", "W-INPUT-JUMP"), ("heat balance", "W-HEAT-DEFECT"),
                 ("Newton's residual", "W-NEWTON-RESIDUAL"))


def warning_code(text):
    """The code of one engine warning; a warning whose first words have no code is W-BUOYANT-ENGINE."""
    for prefix, code in WARNING_CODES:
        if text.startswith(prefix):
            return code
    return steady.ENGINE_WARNING


def document_advice(code, text):
    """An engine warning whose advice names an argument of its own, with what a document can do instead."""
    from galerkin import transient_buoyant_flow as engine
    replaced = {"W-INPUT-JUMP": (engine.JUMP_ADVICE, "Take a smaller step (more study times over the same span) or ramp "
                                 "the values over several steps; a document cannot restart from a run's last level"),
                "W-HEAT-DEFECT": (engine.DEFECT_ADVICE, "refine the mesh for the first (a smaller element_size); no "
                                  "document key changes the second"),
                "W-NEWTON-RESIDUAL": (f" (newton_tolerance {engine.TOLERANCE:g})", "")}
    return text.replace(*replaced[code]) if code in replaced else text


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    shown = common.shown
    times = doc.si["study"]["time"]
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, laminar natural convection (Boussinesq) in time, flow and heat solved "
            "together\n"
            f"  reference_temperature {shown(doc, f'{path}.reference_temperature')}, gravitational_acceleration "
            f"{shown(doc, f'{path}.gravitational_acceleration')}; initial_temperature "
            f"{shown(doc, f'{path}.initial_temperature')} at rest\n"
            f"  {len(times) - 1} uniform steps from {float(times[0]):.6g} s to {float(times[-1]):.6g} s (backward Euler, "
            f"then BDF2); temperature P2, stabilization {p.get('stabilization', 'supg')}; element_size "
            f"{shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa) at the output instants; heat rates, energies and "
            "probes at every step")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=95,
    validate=validate, run=run, summary=summary_text, result_types=(TransientBuoyantRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a transient buoyant flow stage; use run(document)", slots=transient_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
