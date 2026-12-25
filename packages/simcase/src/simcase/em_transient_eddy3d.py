# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.transient_eddy3d``: 3D eddy currents in the time domain on a ``3d`` component (format 0.3, headless).

On the mesh of ``thermal.steady3d`` (``simcase.thermal3d``: the same routes, boundary names and selectors, as
``em.eddy_current3d``) the kind integrates ``galerkin.transient_eddy_current3d.solve_transient_eddy_current_3d``
from rest over the study's uniform times (``study: {"type": "transient", "time": ...}``), with ``time_integration``
``"bdf2"`` (the default) or ``"backward_euler"``; ``backward_euler_steps`` (default 1) backward-Euler steps start BDF2
(2 for a current step from rest).

Ports, at most 8, conductors first then coils, each in document order:

- ``conductors: {name: {"region": r, "terminals": [inflow, outflow], "current": drive | "voltage": drive}}``, solid
  conductors between two terminal boundaries that lie on ``flux_walls``;
- ``coils: {name: {solenoid geometry as em.eddy_current3d, "current": drive | "voltage": drive, "resistance": R}}``,
  stranded solenoids (``simcase.coils3d``) driven by their current or by a terminal voltage through a resistance
  (required then).

A drive is as in ``em.transient_eddy2d``: a constant (acting from the first step), a ``sine`` or a ``table`` waveform.
Every port names exactly one drive. With a ``circuit`` (``simcase.em_circuit``) the ports have ``nodes: [positive,
negative]`` instead, and ``galerkin.circuit_eddy_current3d`` solves the field and the circuit together, with linear
materials only. Materials give ``electrical_conductivity`` (default 0 S/m) and a real
``relative_permeability`` (default 1), or a ``bh_model`` (saturable iron, as ``em.magnetostatics3d`` takes it: the
engine's ``magnetic_material``; the iron may conduct). Outer faces named in ``flux_walls`` carry n x A = 0; every other outer face is
natural (n x H = 0). See ``docs/packages/simcase/em_transient_eddy3d.md``.
"""

from __future__ import annotations

import time
from types import SimpleNamespace

import numpy as np

from . import em_circuit
from . import em_magnetic3d as em3
from . import thermal3d as t3
from . import thermal3d_natural
from .coils3d import MAXIMUM_PORTS, check_coil, coil_current_densities, coil_slots
from .diagnostics import DocumentError, acknowledge
from .em_transient_eddy2d import _check_drive, _drive_slots, _stack, waveform
from .registry import PhysicsKind, register
from .skin_depth import warn_skin_depth

TYPE = "em.transient_eddy3d"
RESULT_FORMAT = "em.transient_eddy3d-result-v1"
FIELD_LAYOUT = "em-transient-eddy3d-p1-tet-v1"
#: the layout of a run with a circuit: the circuit's arrays as well
CIRCUIT_LAYOUT = "em-transient-eddy3d-circuit-p1-tet-v1"
SCHEMES = ("bdf2", "backward_euler")
DRIVES = ("current", "voltage")
#: the most instants a document asks (as em.transient_eddy2d)
MAXIMUM_TIMES = 20001
#: the time series held in memory, 8 (K + 1)(3 E + 6 T) bytes, may not exceed this
MAXIMUM_BYTES = 2 * 1024 ** 3
ENTRY_KEYS = frozenset({"type", "coils", "conductors", "flux_walls", "time_integration", "backward_euler_steps", "accept",
                        em_circuit.BLOCK})
_REFUSED = {
    "frequency": "a transient run takes the study's times; a single frequency is em.eddy_current3d",
    "bh_model": f"{TYPE} takes bh_model from materials.<m>",
    "remanent_flux_density": "permanent magnets are not taken (em.magnetostatics3d solves them at DC)",
    "element_order": f"{TYPE} solves on linear tetrahedra (lowest-order Nedelec edges); element_order is not taken",
    "prescribed_temperature": f"{TYPE} has no heat; induction heating is em.induction_heating3d",
    "initial_magnetic_vector_potential": "the run starts from rest (A = 0 at the first time)",
    "electrical_conductivity": f"{TYPE} takes electrical_conductivity from materials.<m>",
    "relative_permeability": f"{TYPE} takes relative_permeability from materials.<m>",
}
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "relative_permeability": ("relative_permeability", "tetrahedron_centroids", None),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "time": ("time", "times", None),
    "magnetic_flux_density": ("magnetic_flux_density", "times_tetrahedra", ["x", "y", "z"]),
    "current_density": ("current_density", "times_tetrahedra", ["x", "y", "z"]),
    "current": ("current", "times_ports", None),
    "electric_potential": ("electric_potential", "times_ports", None),
    "joule_power": ("joule_power", "times", None),
    "magnetic_energy": ("magnetic_energy", "times", None),
}
#: the arrays a document with a bh_model adds
NONLINEAR_FIELDS = {
    "magnetic_coenergy": ("magnetic_coenergy", "times", None),
    "iteration_count": ("iteration_count", "times", None),
    "maximum_magnetic_flux_density": ("maximum_magnetic_flux_density", "times", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def all_slots():
    """The physics slots of em.transient_eddy3d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    c, k = f"{p}.conductors.*", f"{p}.coils.*"
    coils = [s for s in coil_slots(p, required=False) if not s["pattern"].endswith(".current")]
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.time_integration", "kind": "enum", "values": list(SCHEMES), "default": "bdf2",
            "default_reason": "second-order backward differences (one backward Euler step first)"},
           {"pattern": f"{p}.backward_euler_steps", "kind": "quantity", "quantity": "backward_euler_step_count",
            "forms": ["BC"], "default": 1,
            "default_reason": "BDF2 after one backward Euler step (2 for a current step from rest)"},
           *coils,
           {"pattern": f"{k}.resistance", "kind": "quantity", "quantity": "resistance", "forms": ["QS", "AV"]},
           {"pattern": f"{p}.conductors", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": c, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{c}.region", "kind": "string", "required": True},
           {"pattern": f"{c}.terminals", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{c}.terminals[]", "kind": "string"},
           {"pattern": f"{p}.flux_walls", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.flux_walls[]", "kind": "string"}]
    for prefix in (c, k):
        out += _drive_slots(prefix, "current", "current")
        out += _drive_slots(prefix, "voltage", "electric_potential")
        out += em_circuit.nodes_slots(prefix)
    out += em_circuit.circuit_slots(p, _drive_slots)
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability", "bh_model"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of 3d documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _drive(spec, where, port, circuit):
    """The key of a port's drive, checked: exactly one of current and voltage, or none beside a circuit."""
    if circuit:
        for key in (*DRIVES, "resistance"):
            if key in spec:
                _refuse(f"{where}.{key}: with a circuit the {port} is driven through its nodes; put a source or a "
                        "resistor in the circuit", f"{where}.{key}")
        return None
    if "nodes" in spec:
        _refuse(f"{where}.nodes: nodes belong to a circuit; this document has none", f"{where}.nodes")
    given = [d for d in DRIVES if d in spec]
    if len(given) > 1:
        _refuse(f"{where}: give current or voltage, not both", f"{where}.voltage")
    if not given:
        _refuse(f"{where}: a {port} names its drive, \"current\" (A) or \"voltage\" (V)", f"{where}.current",
                "E-KEY-MISSING")
    _check_drive(spec[given[0]], f"{where}.{given[0]}")
    return given[0]


def _branches(p, path) -> dict:
    """``{port: document path}``, conductors then coils, in document order."""
    return {name: f"{path}.{group}.{name}" for group in ("conductors", "coils") for name in p.get(group) or {}}


def validate(doc) -> None:
    from .transient_thermal_contract import study_times_03
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    extra = sorted(set(p) - ENTRY_KEYS)
    if extra:
        _refuse(f"{TYPE} does not take {extra[0]}; it takes {t3.plain(sorted(ENTRY_KEYS - {'type'}))}",
                f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    circuit = em_circuit.BLOCK in p
    if circuit and "backward_euler_steps" in doc.data["physics"][name]:
        _refuse("with a circuit BDF2 always starts after one backward Euler step; remove backward_euler_steps",
                f"{path}.backward_euler_steps")
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'required by {TYPE} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, TYPE)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        m = materials[mname]
        if "remanent_flux_density" in m:
            _refuse(f"{TYPE} does not take permanent magnets: {_REFUSED['remanent_flux_density']}",
                    f"{where}.remanent_flux_density")
        if "bh_model" in m:
            if circuit:
                _refuse("a circuit is solved with linear materials only; give relative_permeability",
                        f"{where}.bh_model")
            if "relative_permeability" in m:
                _refuse("a material with a bh_model takes its permeability from the curve; remove "
                        "relative_permeability", f"{where}.relative_permeability")
            em3._bh_model(TYPE, f"{where}.bh_model", m["bh_model"])
        mu = complex(m.get("relative_permeability", 1.0))
        if mu.imag != 0:
            _refuse(f"{TYPE} takes a real relative_permeability; a magnetic loss is not taken",
                    f"{where}.relative_permeability")
        if not mu.real > 0:
            _refuse("must be positive", f"{where}.relative_permeability", "E-DOMAIN")
        sigma = m.get("electrical_conductivity", 0.0)
        if isinstance(sigma, dict):
            _refuse(f"{TYPE} takes a constant electrical_conductivity; a model is not taken",
                    f"{where}.electrical_conductivity")
        if float(sigma) < 0:
            _refuse("must not be negative", f"{where}.electrical_conductivity", "E-DOMAIN")
    conductors, coils = em3._ports(p)
    ports = len(conductors) + len(coils)
    if ports == 0:
        _refuse(f"{TYPE} needs a port: give coils or conductors", f"{path}.coils", "E-KEY-MISSING")
    if ports > MAXIMUM_PORTS:
        _refuse(f"at most {MAXIMUM_PORTS} ports (coils and conductors together)", f"{path}.coils", "E-DOMAIN")
    for coil, spec in coils:
        where = f"{path}.coils.{coil}"
        check_coil(where, {**spec, "current": 1.0})
        key = _drive(spec, where, "coil", circuit)
        if "resistance" in spec and not float(spec["resistance"]) > 0:
            _refuse("a winding resistance is above 0 Ohm", f"{where}.resistance", "E-DOMAIN")
        if key == "voltage" and "resistance" not in spec:
            _refuse("a voltage-driven coil needs its winding resistance (> 0 Ohm)", f"{where}.resistance",
                    "E-KEY-MISSING")
    walls = list(p.get("flux_walls") or [])
    for key in walls:
        em3._check_key(plan, comp, key, f"{path}.flux_walls", "Flux wall")
    for cname, spec in conductors:
        where = f"{path}.conductors.{cname}"
        if spec["region"] not in plan.regions:
            _refuse(f"no region of that name; the regions are {t3.plain(sorted(plan.regions))}", f"{where}.region",
                    "E-SELECTION-UNKNOWN")
        terminals = spec["terminals"]
        if len(terminals) != 2 or terminals[0] == terminals[1]:
            _refuse("give two distinct boundary names [inflow, outflow]", f"{where}.terminals")
        for i, key in enumerate(terminals):
            em3._check_key(plan, comp, key, f"{where}.terminals[{i}]", "Terminal")
        if not walls:
            _refuse("a conductor's terminals must lie on flux walls; give flux_walls", f"{path}.flux_walls",
                    "E-KEY-MISSING")
        if "resistance" in spec:
            _refuse("a solid conductor's resistance comes from its conductivity; resistance is a coil key",
                    f"{where}.resistance", "E-KEY-UNKNOWN")
        _drive(spec, where, "conductor", circuit)
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {TYPE} takes {{"type": "transient", "time": ...}} with uniformly spaced times',
                "study.type")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {TYPE} takes at most {MAXIMUM_TIMES}", "study.time", "E-DOMAIN")
    from galerkin.kernels import uniform_step
    try:
        uniform_step(np.asarray(times, dtype=float))
    except ValueError as error:
        _refuse(f"study.{error}; the engine steps at one fixed time step", "study.time", "E-DOMAIN")
    start = p.get("backward_euler_steps", 1)              # a count: the document layer refuses a fraction
    if not 1 <= int(start) <= len(times) - 1:
        _refuse(f"backward_euler_steps is from 1 to the number of steps ({len(times) - 1})",
                f"{path}.backward_euler_steps", "E-DOMAIN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")
    if circuit:
        em_circuit.check(p, path, _branches(p, path), _check_drive, [float(t) for t in times])
        return
    _current_steps(doc, path, p, conductors, coils, float(times[0]), int(start))


def _conducting_iron(doc):
    """The materials with a bh_model and a conductivity above 0 that a region of the component uses."""
    materials = doc.si["materials"]
    used = set(t3._plan(doc, TYPE).regions.values())
    return sorted(m for m in used if m in materials and "bh_model" in materials[m]
                  and float(materials[m].get("electrical_conductivity", 0.0)) > 0)


def _current_steps(doc, path, p, conductors, coils, t0, start):
    """``W-CURRENT-STEP`` at each current-driven port whose drive is not 0 at the first time (a step from rest): when
    BDF2 starts after a single backward-Euler step (the defaults), naming backward_euler_steps; and, whatever the step
    rule, when a bh_model material conducts, with the guidance for a step into conducting saturating iron."""
    from physmat.units import Diagnostic
    undershoot = p.get("time_integration", "bdf2") == "bdf2" and start == 1
    iron = _conducting_iron(doc)
    if not undershoot and not iron:
        return
    for kind, ports in (("conductors", conductors), ("coils", coils)):
        for pname, spec in ports:
            if "current" not in spec:
                continue
            drive = waveform(spec["current"])
            value = float(drive(t0) if callable(drive) else drive)
            if value == 0:
                continue
            where = f"{path}.{kind}.{pname}.current"
            text = [f"a current step from rest ({value:.6g} A at the first time)"]
            if undershoot:
                text.append("with BDF2 started after one backward-Euler step the voltage after the step undershoots; "
                            f"set {path}.backward_euler_steps to 2")
            if iron:
                text.append(f"the step into conducting saturating iron ({t3.plain(iron)}) is not resolved in time "
                            "unless the time step falls below the diffusion time mu_d sigma h^2 of the saturated "
                            "surface cells (mu_d the differential permeability there); drive a short ramp instead, or "
                            "do not read the first steps' loss and the energy balance at the run's accuracy")
            found = Diagnostic("W-CURRENT-STEP", where, "; ".join(text[:2]) + (f". Also, {text[2]}"
                                                                                 if len(text) == 3 else ""))
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                reason = (doc.data["physics"][path.split(".", 1)[1]].get("accept") or {}).get(found.code)
                doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


# ----------------------------------------------------------------------------- solver inputs

def solver_inputs(doc, mesh, built) -> SimpleNamespace:
    """The engine's arguments for a validated document on its mesh: the solver mesh (flux walls tagged), the
    per-tetrahedron conductivity and permeability, galerkin ``Conductor`` and ``StrandedCoil`` entries, the drives
    (numbers or callables of t, SI) keyed by port index, and the study times."""
    from galerkin.eddy_current3d import Conductor, StrandedCoil
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    sigma = np.zeros(mesh.num_tets)
    mur = np.ones(mesh.num_tets)
    curves = {}
    iron = np.zeros(mesh.num_tets, dtype=bool)
    for i, r in enumerate(mesh.region_names):
        m = materials[table[r]]
        mur[regions == i] = complex(m.get("relative_permeability", 1.0)).real
        sigma[regions == i] = float(m.get("electrical_conductivity", 0.0))
        if "bh_model" in m:
            curves[r] = em3._bh_model(TYPE, f"materials.{table[r]}.bh_model", m["bh_model"])
            iron[regions == i] = True
    densities, space = coil_current_densities(doc, mesh, sigma)
    walls = {key: thermal3d_natural.selection_faces(doc, mesh, built, key) for key in p.get("flux_walls") or []}
    for key, faces in walls.items():
        if not len(faces):
            _refuse("selects no mesh face", f"{path}.flux_walls", "E-SELECTION-UNKNOWN")
    wall_faces = set().union(*(em3._faces_key(f) for f in walls.values())) if walls else set()
    smesh = thermal3d_natural.tagged(mesh, walls) if walls else mesh
    conductors, coils = em3._ports(p)
    entries, port_names = [], []
    drives = {"conductor_current": {}, "conductor_voltage": {}, "coil_current": {}, "coil_voltage": {}}
    for j, (cname, spec) in enumerate(conductors):
        where = f"{path}.conductors.{cname}"
        pair = []
        for i, key in enumerate(spec["terminals"]):
            faces = thermal3d_natural.selection_faces(doc, mesh, built, key, f"{where}.terminals[{i}]")
            if not len(faces):
                _refuse("selects no mesh face", f"{where}.terminals[{i}]", "E-SELECTION-UNKNOWN")
            if not em3._faces_key(faces) <= wall_faces:
                _refuse(f"terminal {key} is not on a flux wall; a conductor's current enters and leaves through "
                        "flux walls (name the boundary, or the boundary it lies on, in flux_walls)",
                        f"{where}.terminals[{i}]")
            pair.append(np.asarray(faces))
        entries.append(Conductor(spec["region"], tuple(pair)))
        port_names.append(cname)
        if em_circuit.BLOCK in p:
            continue
        key = "current" if "current" in spec else "voltage"
        drives[f"conductor_{key}"][j] = waveform(spec[key])
    em3.check_conductors_once(path, mesh, conductors,
                              {c: e.terminals for (c, _spec), e in zip(conductors, entries)})
    stranded = []
    for j, (coil, spec) in enumerate(coils):
        stranded.append(StrandedCoil(densities[coil], float(spec.get("resistance", 0.0))))
        port_names.append(coil)
        if em_circuit.BLOCK in p:
            continue
        key = "current" if "current" in spec else "voltage"
        drives[f"coil_{key}"][j] = waveform(spec[key])
    circuit = em_circuit.build(p, _branches(p, path), path, waveform) if em_circuit.BLOCK in p else None
    return SimpleNamespace(mesh=smesh, flux_walls=list(walls), relative_permeability=mur,
                           electrical_conductivity=sigma, conductors=entries, stranded_coils=stranded,
                           port_names=port_names, drives=drives, space=space if smesh is mesh else None,
                           time=np.asarray(doc.si["study"]["time"], dtype=float),
                           time_integration=p.get("time_integration", "bdf2"),
                           backward_euler_steps=int(p.get("backward_euler_steps", 1)),
                           curves=curves, iron=iron, circuit=circuit)


def _size_guard(doc, inputs):
    name = next(iter(doc.si["physics"]))
    mesh = inputs.mesh
    tets = np.asarray(mesh.tets)
    edges = len(np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1),
                          axis=0))
    steps = len(inputs.time)
    need = 8 * steps * (3 * edges + 6 * mesh.num_tets)
    if inputs.circuit is not None:                         # current, voltage and power per element, and the nodes
        need += 8 * steps * (3 * len(inputs.circuit.elements) + len(inputs.circuit.nodes))
    if need > MAXIMUM_BYTES:
        _refuse(f"physics.{name}: the time series would hold {need / 1024 ** 3:.2f} GiB ({steps} instants, {edges} "
                f"edges, {mesh.num_tets} tetrahedra); {TYPE} holds at most {MAXIMUM_BYTES / 1024 ** 3:.0f} GiB. Take "
                "fewer study times or a coarser mesh", f"physics.{name}")


def solve_engine(inputs):
    """galerkin's transient result for ``solver_inputs``."""
    if inputs.circuit is not None:
        from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
        split = len(inputs.conductors)
        return solve_circuit_eddy_current_3d(
            inputs.mesh, time=inputs.time, circuit=inputs.circuit,
            conductors=dict(zip(inputs.port_names[:split], inputs.conductors)) or None,
            coils=dict(zip(inputs.port_names[split:], inputs.stranded_coils)) or None,
            electrical_conductivity=inputs.electrical_conductivity,
            relative_permeability=inputs.relative_permeability, flux_walls=inputs.flux_walls,
            time_integration=inputs.time_integration, space=inputs.space)
    from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
    d = inputs.drives
    return solve_transient_eddy_current_3d(
        inputs.mesh, time=inputs.time, electrical_conductivity=inputs.electrical_conductivity,
        relative_permeability=inputs.relative_permeability, flux_walls=inputs.flux_walls,
        conductors=inputs.conductors, stranded_coils=inputs.stranded_coils,
        conductor_current=d["conductor_current"] or None, conductor_voltage=d["conductor_voltage"] or None,
        coil_current=d["coil_current"] or None, coil_voltage=d["coil_voltage"] or None,
        time_integration=inputs.time_integration, space=inputs.space,
        backward_euler_steps=inputs.backward_euler_steps, magnetic_material=inputs.curves or None)


# ----------------------------------------------------------------------------- running

def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def build_transient_eddy3d_mesh(document, component: str | None = None):
    """The mesh ``em.transient_eddy3d`` solves a document's ``3d`` component on: ``build_thermal3d_mesh``'s."""
    return t3.build_thermal3d_mesh(document, component)


def solve_transient_eddy3d(doc, mesh, verbose=False):
    """Solve an ``em.transient_eddy3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for the
    document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for bit, with no
    mesh time."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    name, p = doc.sole_physics()
    if p.get("type") != TYPE:
        raise DocumentError(f"solve_transient_eddy3d solves {TYPE} documents, not {p.get('type')}",
                            path=f"physics.{name}.type", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _stopped(message):
    """Whether galerkin's ValueError is its saturable-iron Newton stopping (no tolerance within the iterates, a
    nonfinite residual, or a line search without decrease), not a refusal of the inputs."""
    body = message.split("): ", 1)[1] if message.startswith("step ") and "): " in message else message
    return body.startswith(("Newton did not reach", "nonfinite residual at Newton iteration",
                            "the line search found no decrease"))


#: the estimated error of the loss or the voltage of a settled sine above which the time step is reported (W-TIME-STEP)
TIME_ERROR_LIMIT = 0.05
#: ``harmonic_error`` of conducting saturable iron above which it is reported: chosen on 8 documents at 7 steps each
PULSE_ERROR_LIMIT = 0.1


def _sine_frequencies(p) -> list:
    """The frequencies in Hz of the entry's sine drives, conductors first."""
    drives = [spec.get("current", spec.get("voltage")) for ports in em3._ports(p) for _name, spec in ports]
    return [float(d["frequency"]) for d in drives if isinstance(d, dict) and d.get("waveform") == "sine"]


def harmonic_error(result, steps, second_order) -> float:
    """The part of the loss that a scheme may get wrong in the last ``steps`` instants, one period: harmonic k of the current density
    turns by theta = 2 pi k / steps in a step, and its loss is counted with 2 theta^2 / 3 (BDF2) or theta / 2, at most 1."""
    sigma = np.asarray(result.inputs.electrical_conductivity, dtype=float)
    metal = np.flatnonzero(sigma > 0)
    weight = np.asarray(result.mesh.volumes())[metal] / sigma[metal]
    power = np.zeros(steps // 2 + 1)
    for part in np.array_split(np.arange(len(metal)), max(len(metal) // 4096, 1)):
        wave = np.fft.rfft(np.asarray(result.current_density)[-steps:, metal[part]], axis=0)
        power += np.einsum("ktd,t->k", np.abs(wave) ** 2, weight[part])
    power[1:(steps + 1) // 2] *= 2.0                                 # the harmonics that a real series has twice
    theta = 2.0 * np.pi * np.arange(len(power)) / steps
    if not power.sum() > 0:
        return 0.0
    return float(power @ np.minimum(2.0 * theta ** 2 / 3.0 if second_order else theta / 2.0, 1.0) / power.sum())


def _check_time_step(doc, inputs, result) -> None:
    """``W-TIME-STEP`` at ``study.time`` when the steps are long for one of the sine drives.

    In the settled state a scheme solves the harmonic problem with its symbol in place of i omega. For a round rod in a coil,
    theta = omega dt the phase of a step, the loss of BDF2 is then up to 2 theta^2 / 3 high, and the voltage of backward Euler
    up to theta / 2 off. A wire that is the only metal has its loss off by less, but driven by a current the voltage of its flux
    by theta^2 / 3 and theta / 2. A voltage gives a current that is off as well: through a resistance, with backward Euler, the
    loss in the rod is up to 0.84 theta off, the largest over the sizes of rod, gap and resistance. No constant is fitted.

    In conducting saturable iron the loss comes in pulses as the flux reverses: each of its harmonics counts for itself
    (``harmonic_error``), which gave 2 to 5 times the error on 8 documents."""
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    p = next(iter(doc.si["physics"].values()))
    second_order = p.get("time_integration", "bdf2") == "bdf2"
    conductors, coils = em3._ports(p)
    metal = np.unique(np.asarray(inputs.mesh.regions)[np.asarray(inputs.electrical_conductivity) > 0])
    wire = not coils and len(conductors) == 1 and len(metal) == 1
    power, step = 2 if second_order else 1, float(np.diff(np.asarray(inputs.time, dtype=float)).max())
    error = 0.0
    for _name, spec in [*conductors, *coils]:
        by_current = "current" in spec
        drive = spec.get("current", spec.get("voltage"))                     # a port of a circuit has neither
        if not isinstance(drive, dict) or drive.get("waveform") != "sine":
            continue
        if second_order:
            factor, quantity = (1.0 / 3.0, "voltage") if wire and by_current else (2.0 / 3.0, "loss")
        elif by_current or wire:
            factor, quantity = 0.5, "voltage" if by_current else "current"
        else:
            factor, quantity = 0.84, "loss"
        theta = 2.0 * np.pi * float(drive["frequency"]) * step
        if factor * theta ** power > error:
            error, worst = factor * theta ** power, (factor, quantity, float(drive["frequency"]), theta)
    if error > 0 and _conducting_iron(doc):
        slowest = min(_sine_frequencies(p))
        steps = min(int(round(1.0 / (slowest * step))), len(inputs.time) - 1)
        pulses = harmonic_error(result, steps, second_order) if steps > 1 else 1.0
        if pulses > PULSE_ERROR_LIMIT:
            report_late(doc, Diagnostic("W-TIME-STEP", "study.time", (
                f"{steps} steps in a period of the {slowest:.6g} Hz drive do not follow the pulses in which saturable iron takes its "
                f"loss: harmonics that they get wrong carry up to {pulses:.0%} of it. Take twice as many steps, compare the losses, "
                "and go on until they agree")))
            return
    if error <= TIME_ERROR_LIMIT:
        return
    factor, quantity, frequency, theta = worst
    needed = int(np.ceil(2.0 * np.pi * (factor / TIME_ERROR_LIMIT) ** (1.0 / power)))
    report_late(doc, Diagnostic("W-TIME-STEP", "study.time", (
        f"{2.0 * np.pi / theta:.3g} steps in a period of the {frequency:.6g} Hz drive: the {quantity} may be off by about "
        f"{min(error, 1.0):.0%}. Take {needed} or more a period" + ("" if second_order else ', or time_integration "bdf2"'))))


def _check_skin_depth(doc, mesh, inputs, result) -> None:
    """``W-SKIN-DEPTH`` at the highest frequency of the sine drives, weighted by the loss summed over the study's times. Other
    drives have no one skin depth and are not judged."""
    p = next(iter(doc.si["physics"].values()))
    frequencies = _sine_frequencies(p)
    if not frequencies:
        return
    sigma = np.asarray(inputs.electrical_conductivity, dtype=float)
    square = np.sum(result.current_density ** 2, axis=(0, 2))
    loss = np.divide(square, sigma, out=np.zeros_like(square), where=sigma > 0)
    warn_skin_depth(doc, mesh, sigma, inputs.relative_permeability, 2.0 * np.pi * max(frequencies), loss)


def _check_saturation(doc, mesh, inputs, result) -> None:
    """``W-SATURATION`` (``saturation``) of the regions without a bh_model, each at its worst instant."""
    from .saturation import saturation_notes
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    constant = {r: float(inputs.relative_permeability[np.argmax(regions == i)]) for i, r in enumerate(names)
                if r not in inputs.curves and np.any(regions == i)}
    doc.diagnostics.extend(saturation_notes(
        result.magnetic_flux_density, constant, np.asarray(mesh.volumes()), np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1),
        regions, names, t3._region_materials(doc, mesh), axes=("x", "y", "z"), moments=[f"t = {t:.6g} s" for t in np.asarray(result.time)],
        advice="An inrush current can be far larger. Give the material its B-H curve instead (bh_model)"))


def _solve(doc, mesh, route, built, t_mesh, verbose):
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    inputs = solver_inputs(doc, mesh, built)
    _size_guard(doc, inputs)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solved = (solve_engine(inputs) if inputs.circuit is None else
                  em_circuit.solve(lambda: solve_engine(inputs), doc, p, path, _branches(p, path)))
    except DocumentError:
        raise
    except ValueError as exc:
        if inputs.curves and _stopped(str(exc)):
            raise DocumentError(
                f"{path}: the saturable-iron Newton of the {TYPE} solve stopped; no result is returned. The engine: "
                f"{exc}. Next step: take more study times around that time (a smaller time step), so that the "
                "step starts nearer its solution", path=path,
                code="E-SOLVE-STOPPED") from exc
        raise DocumentError(f"{path}: the {TYPE} solve refused the document: {exc}", path=path,
                            code="E-CONTRACT") from exc
    from ._late_notes import note_skin_of_sines
    note_skin_of_sines(doc, inputs)
    kind = TransientEddy3DRunResult if inputs.circuit is None else CircuitTransientEddy3DRunResult
    result = kind(doc, mesh, inputs, solved, route, {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built)
    _check_time_step(doc, inputs, result)
    _check_skin_depth(doc, mesh, inputs, result)
    _check_saturation(doc, mesh, inputs, result)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class TransientEddy3DRunResult:
    """An em.transient_eddy3d result in SI: ``solved`` is galerkin's ``TransientEddyCurrent3DResult``; index 0 of
    every per-instant array is the rest state at the first time. Ports are the conductors, then the coils."""

    field_layout = FIELD_LAYOUT
    result_format = RESULT_FORMAT
    physics_type = TYPE

    def __init__(self, doc, mesh, inputs, solved, route, timings, built=None):
        self.doc = doc
        self.mesh = mesh
        self.inputs = inputs
        self.solved = solved
        self.route = route
        self.timings = timings
        self.built = built
        self.log = []
        self._current_density = None

    @property
    def port_names(self) -> list:
        return list(self.inputs.port_names)

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.solved.time)

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        """(K + 1, T, 3) T per tetrahedron."""
        return np.asarray(self.solved.magnetic_flux_density)

    @property
    def current_density(self) -> np.ndarray:
        """(K + 1, T, 3) A/m^2: sigma E at the tetrahedra (stranded coil currents not included)."""
        if self._current_density is None:
            from galerkin.eddy_current3d import electric_field_at_centroids
            view = SimpleNamespace(mesh=self.solved.mesh, space=self.solved.space,
                                   electric_field=np.asarray(self.solved.electric_field).T)
            E = np.moveaxis(electric_field_at_centroids(view), 2, 0)
            self._current_density = self.inputs.electrical_conductivity[None, :, None] * E
        return self._current_density

    @property
    def current(self) -> np.ndarray:
        """(K + 1, ports) A, conductors then coils."""
        return np.hstack([np.asarray(self.solved.conductor_current), np.asarray(self.solved.coil_current)])

    @property
    def voltage(self) -> np.ndarray:
        """(K + 1, ports) V, conductors then coils."""
        return np.hstack([np.asarray(self.solved.conductor_voltage), np.asarray(self.solved.coil_voltage)])

    @property
    def joule_power(self) -> np.ndarray:
        return np.asarray(self.solved.joule_power)

    @property
    def magnetic_energy(self) -> np.ndarray:
        return np.asarray(self.solved.magnetic_energy)

    @property
    def nonlinear(self) -> bool:
        """True for a document with a bh_model (saturable iron)."""
        return bool(self.inputs.curves)

    @property
    def magnetic_coenergy(self) -> np.ndarray | None:
        """(K + 1,) J, with a bh_model; None for a linear document."""
        return None if not self.nonlinear else np.asarray(self.solved.magnetic_coenergy)

    @property
    def iteration_count(self) -> np.ndarray | None:
        """(K + 1,) Newton iterates per step (0 at rest), with a bh_model; None for a linear document."""
        return None if not self.nonlinear else np.asarray(self.solved.newton_iterations)

    @property
    def maximum_magnetic_flux_density(self) -> np.ndarray | None:
        """(K + 1,) T: the largest |B| over the tetrahedra of the bh_model materials; None for a linear document."""
        if not self.nonlinear:
            return None
        return np.linalg.norm(self.magnetic_flux_density[:, self.inputs.iron], axis=2).max(axis=1)

    def magnetic_field(self) -> np.ndarray:
        """(K + 1, T, 3) A/m: B / (mu0 mu_r), and H(|B|) of the curve on the bh_model materials."""
        from scipy.constants import mu_0
        H = self.magnetic_flux_density / (mu_0 * self.inputs.relative_permeability[None, :, None])
        if self.nonlinear:
            regions = np.asarray(self.mesh.regions)
            for r, curve in self.inputs.curves.items():
                mask = regions == list(self.mesh.region_names).index(r)
                B = self.magnetic_flux_density[:, mask]
                b = np.linalg.norm(B, axis=2)
                h = em3.curve_h(curve, b)
                H[:, mask] = np.where(b[..., None] > 0, B * (h / np.where(b > 0, b, 1.0))[..., None], 0.0)
        return H

    def arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "relative_permeability": np.asarray(self.inputs.relative_permeability, dtype=float),
                "electrical_conductivity": np.asarray(self.inputs.electrical_conductivity, dtype=float),
                "time": np.asarray(self.time, dtype=float),
                "magnetic_flux_density": np.ascontiguousarray(self.magnetic_flux_density, dtype=float),
                "current_density": np.ascontiguousarray(self.current_density, dtype=float),
                "current": np.ascontiguousarray(self.current, dtype=float),
                "electric_potential": np.ascontiguousarray(self.voltage, dtype=float),
                "joule_power": np.asarray(self.joule_power, dtype=float),
                "magnetic_energy": np.asarray(self.magnetic_energy, dtype=float),
                **({"magnetic_coenergy": np.asarray(self.magnetic_coenergy, dtype=float),
                    "iteration_count": np.asarray(self.iteration_count, dtype=np.int64),
                    "maximum_magnetic_flux_density": np.asarray(self.maximum_magnetic_flux_density, dtype=float)}
                   if self.nonlinear else {})}

    def result_lines(self) -> list:
        lines = [(f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} tetrahedra, "
                  f"{self.solved.space.num_edges} edges; {len(self.time) - 1} steps of "
                  f"{float(self.time[1] - self.time[0]):.8g} s ({self.inputs.time_integration})")]
        for j, name in enumerate(self.port_names):
            lines.append(f"{name}: current {float(self.current[-1, j]):.8g} A, voltage {float(self.voltage[-1, j]):.8g} "
                         f"V at the last time; largest current {float(np.abs(self.current[:, j]).max()):.8g} A")
        lines.append(f"Joule loss {float(self.joule_power[-1]):.8g} W at the last time, largest "
                     f"{float(self.joule_power.max()):.8g} W")
        if self.nonlinear:
            lines.append(f"saturable iron: largest |B| {float(self.maximum_magnetic_flux_density.max()):.8g} T; at most "
                         f"{int(self.iteration_count.max())} Newton iterates per step; coenergy "
                         f"{float(self.magnetic_coenergy[-1]):.8g} J at the last time")
        return lines

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        spec = {**FIELDS, **NONLINEAR_FIELDS}
        fields = {k: {"quantity": spec[k][0], "location": spec[k][1], "shape": list(a.shape),
                      "components": spec[k][2],
                      "time_axis": "time" if spec[k][1].startswith("times") and k != "time" else None}
                  for k, a in arrays.items() if k in spec}
        maps = results_common.field_maps({**fields, **self._circuit_fields()})
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        conductors, coils = em3._ports(p)
        ports = {}
        for j, (pname, spec) in enumerate([*conductors, *coils]):
            row = ({"kind": "conductor", "region": spec["region"], "terminals": list(spec["terminals"])}
                   if j < len(conductors) else
                   {"kind": "coil", "type": spec["type"], "turns": int(spec["turns"])})
            if "resistance" in spec:
                row["resistance"] = vo(float(spec["resistance"]), "resistance")
            row.update({"drive": next((d for d in DRIVES if d in spec), "circuit"),
                        "current_at_end": vo(float(self.current[-1, j]), "current"),
                        "largest_current": vo(float(np.abs(self.current[:, j]).max()), "current"),
                        "voltage_at_end": vo(float(self.voltage[-1, j]), "electric_potential"),
                        "largest_voltage": vo(float(np.abs(self.voltage[:, j]).max()), "electric_potential")})
            ports[pname] = row
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "time_integration": self.inputs.time_integration,
               "steps": len(self.time) - 1,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                               "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                           for i, r in enumerate(self.mesh.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "edges": int(self.solved.space.num_edges), "boundary_tags": sorted(self.mesh.tagged_faces)},
               "flux_walls": list(p.get("flux_walls") or []),
               "other_boundaries": "natural (n x H = 0)",
               "ports": ports,
               "joule_power_at_end": vo(float(self.joule_power[-1]), "joule_power"),
               "largest_joule_power": vo(float(self.joule_power.max()), "joule_power"),
               "magnetic_energy_at_end": vo(float(self.magnetic_energy[-1]), "magnetic_energy"),
               "save_fields": doc.si["results"]["save_fields"]}
        self._add_energies(out)
        if self.inputs.backward_euler_steps != 1:
            out["backward_euler_steps"] = self.inputs.backward_euler_steps
        if self.nonlinear:
            out["saturable_iron"] = {
                "regions": sorted(self.inputs.curves),
                "magnetic_coenergy_at_end": vo(float(self.magnetic_coenergy[-1]), "magnetic_coenergy"),
                "maximum_magnetic_flux_density": vo(float(self.maximum_magnetic_flux_density.max()), "magnetic_flux_density"),
                "largest_iteration_count": int(self.iteration_count.max())}
        results_common.dumps_summary(out)
        return out

    def _circuit_fields(self) -> dict:
        return {}

    def _add_energies(self, out):
        from .results_common import value_object as vo
        work = float(self.solved.source_work[-1])
        scale = float(np.max(np.abs(self.solved.source_work)))        # the largest |work| of the run
        balance = None if scale == 0 else float(
            (work - self.magnetic_energy[-1] - np.trapezoid(self.joule_power, self.time)) / scale)
        out["source_work_at_end"] = vo(work, "source_work")
        out["relative_energy_balance"] = vo(balance, "relative_energy_balance")

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, written as ``em.eddy_current3d`` writes
        them."""
        return em3._Magnetic3DResult.save(self, outdir)

    def _array_items(self):
        yield from self.arrays().items()


class CircuitTransientEddy3DRunResult(TransientEddy3DRunResult):
    """An em.transient_eddy3d result with a circuit: ``solved`` is galerkin's ``CircuitEddyCurrent3DResult``;
    ``circuit_columns`` names the columns of the circuit's arrays."""

    field_layout = CIRCUIT_LAYOUT

    @property
    def current(self) -> np.ndarray:
        """(K + 1, ports) A, conductors then coils."""
        return _stack(self.solved.current, self.port_names, len(self.time))

    @property
    def voltage(self) -> np.ndarray:
        """(K + 1, ports) V, conductors then coils."""
        return _stack(self.solved.electric_potential, self.port_names, len(self.time))

    @property
    def circuit_columns(self) -> dict:
        return em_circuit.columns(self.solved)

    def arrays(self) -> dict:
        return {**super().arrays(), **em_circuit.arrays(self.solved, _stack)}

    def _circuit_fields(self) -> dict:
        return {k: {**v, "time_axis": "time"} for k, v in em_circuit.field_specs(self.solved).items()}

    def _add_energies(self, out):
        from .results_common import value_object
        out["circuit"] = em_circuit.summary(self.solved, self.inputs.circuit.ground, value_object)


def summary_text(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    conductors, coils = em3._ports(p)
    times = doc.si["study"]["time"]

    def drive(kind, pname, spec):
        if "nodes" in spec:
            return f"nodes {spec['nodes'][0]} to {spec['nodes'][1]}"
        key = "current" if "current" in spec else "voltage"
        value = spec[key]
        text = (_authored(doc, f"{where}.{kind}.{pname}.{key}") if not isinstance(value, dict)
                else f"{value['waveform']} waveform")
        return f"{key} {text}"
    nonlinear = sorted(m for m in doc.si["materials"] if "bh_model" in doc.si["materials"][m])
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: 3D transient eddy currents ({p.get('time_integration', 'bdf2')}"
           + (f", BDF2 after {int(p['backward_euler_steps'])} backward Euler steps"
              if int(p.get("backward_euler_steps", 1)) != 1 else "")
           + (f"; bh_model {t3.plain(nonlinear)}" if nonlinear else "") + "), on a 3d component",
           (f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}"),
           f"  study: {len(times)} times from {float(times[0]):.6g} s to {float(times[-1]):.6g} s"]
    ports = [f"conductor {c}: {s['region']}, {drive('conductors', c, s)}" for c, s in conductors]
    ports += [f"coil {c}: {int(s['turns'])} turn(s), {drive('coils', c, s)}" for c, s in coils]
    out.append("  ports " + "; ".join(ports))
    if em_circuit.BLOCK in p:
        out.append("  circuit " + ", ".join(f"{n} ({e['element']})" for n, e in p["circuit"]["elements"].items()))
    if p.get("flux_walls"):
        out.append(f"  flux_walls {t3.plain(p['flux_walls'])}; other outer faces natural (n x H = 0)")
    else:
        out.append("  outer faces natural (n x H = 0)")
    out.append(f"  result: {RESULT_FORMAT}; layout: {CIRCUIT_LAYOUT if em_circuit.BLOCK in p else FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=62,
    validate=validate, run=run, summary=summary_text, fresh_output=True,
    result_types=(TransientEddy3DRunResult, CircuitTransientEddy3DRunResult),
    stage_refusal="{stage} is not a stage of em.transient_eddy3d; use run(document)",
    slots=all_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
