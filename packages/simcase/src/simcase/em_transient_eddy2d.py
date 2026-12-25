# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.transient_eddy2d``: eddy currents in the time domain on 2D material regions (headless).

A format 0.3 document with one version 1 component of dimension ``2d`` (the planar potential A_z per metre of
depth) or ``axisymmetric`` (the hoop potential A_phi on (r, z), over the full revolution), meshed by
``mesh.element_size`` on the region route of ``thermal.steady2d``, is solved with
``galerkin.transient_eddy_current`` on linear (P1) triangles from rest, over the study's uniform times
(``study: {"type": "transient", "time": ...}``), with ``time_integration`` ``"bdf2"`` (the default) or
``"backward_euler"``.

- Planar: ``conductors: {name: {"region": r, "current": I | "electric_field": E}}``, solid conductors driven by
  their net current or by their longitudinal field (V/m); ``prescribed_magnetic_vector_potential: {boundary:
  Wb/m}``, the flux walls (required: the return path).
- Axisymmetric: ``coils: {name: {"region": r, "turn_count": N, "current": I | "electric_potential": V,
  "resistance": R}}``, stranded coils driven by their current or by a terminal voltage through their winding
  resistance (required then); ``prescribed_magnetic_vector_potential`` optional (A_phi = 0 on the axis).

- With a ``circuit`` (``simcase.em_circuit``) the coils, or the planar ``conductors`` and stranded ``windings: {name:
  {"sides": {region: {"turn_count": N, "direction": "+z" | "-z"}}}}``, have ``nodes: [positive, negative]`` in place of
  a drive, and ``galerkin.circuit_eddy_current`` solves the field and the circuit together; a planar component then
  gives its ``depth``, the length along z.

A drive is a constant (acting from the first step), ``{"waveform": "sine", "amplitude", "frequency", "phase"}``
(amplitude sin(2 pi f t + phase)) or ``{"waveform": "table", "time": [...], "values": [...]}`` (piecewise linear,
held at its first value before its first time and at its last value after its last time). A conductor or coil with
neither drive carries 0 A. Materials give ``electrical_conductivity`` (default 0 S/m) and a real
``relative_permeability`` (default 1); a coil's material has no conductivity. An optional ``core_loss`` block adds the core
loss of named regions over the last period (``simcase.em_core_loss``). The engine's own refusals (a time
grid that is not uniform, ...) come after meshing as ``E-CONTRACT`` at the physics entry, in its words.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import em_circuit
from . import em_core_loss as core
from . import em_harmonic as harmonic
from . import results_common
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.transient_eddy2d"
RESULT_FORMAT = "em.transient_eddy2d-result-v1"
FIELD_LAYOUTS = {"2d": "em-transient-eddy2d-p1-v1", "axisymmetric": "em-transient-eddy-axisymmetric-p1-v1"}
#: the layouts of a run with a circuit: totals over the depth, and the circuit's arrays
CIRCUIT_LAYOUTS = {"2d": "em-transient-eddy2d-circuit-p1-v1",
                   "axisymmetric": "em-transient-eddy-axisymmetric-circuit-p1-v1"}
KEY = "prescribed_magnetic_vector_potential"
DIRECTIONS = {"+z": 1.0, "-z": -1.0}
SCHEMES = ("bdf2", "backward_euler")
#: the fewest steps in a period of a sine drive without W-WAVEFORM-SAMPLING, for a drive by (current, voltage or electric field):
#: those that keep the loss and the voltage or current within 5 % in the steady state of a rod in a coil. With t = 2 pi / steps, bdf2
#: makes the induced field t^2 / 3 and its loss 2 t^2 / 3 too large (23 steps). Backward Euler turns a voltage by t / 2 (63 steps) and
#: takes up to 0.9 t / 2 of the loss; under a voltage through a resistance the current is off as well, and the loss by up to 0.8 t (107)
STEPS_PER_PERIOD = {"bdf2": (25, 25), "backward_euler": (63, 107)}
#: the part of its final current that a coil switched onto a constant voltage may reach in the first step: with n steps per time
#: constant L/R it is 1/(1 + n); between these the current is up to 20 % of the final one off
FIRST_STEP = (0.25, 0.95)
WAVEFORMS = ("sine", "table")
#: the most instants a document asks (the per-instant arrays hold every node and triangle at each)
MAXIMUM_TIMES = 20001
#: planar drives: (key, quantity); axisymmetric drives
PLANAR_DRIVES = (("current", "current"), ("electric_field", "electric_field"))
AXISYMMETRIC_DRIVES = (("current", "current"), ("electric_potential", "electric_potential"))
_REFUSED = {
    "frequency": "a transient run takes the study's times; a single frequency is em.eddy_current_axisymmetric",
    "magnetic_material": "nonlinear B-H materials are not taken (the engine is linear)",
    "element_order": f"{TYPE} solves on linear (P1) triangles only",
    "initial_magnetic_vector_potential": "the run starts from rest (A = 0 at the first time)",
}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _drive_slots(prefix, key, quantity, required=False):
    q = {"pattern": f"{prefix}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", "OBJECT"]}
    return [q,
            {"pattern": f"{prefix}.{key}.waveform", "kind": "enum", "values": list(WAVEFORMS), "required": True},
            {"pattern": f"{prefix}.{key}.amplitude", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"]},
            {"pattern": f"{prefix}.{key}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV"]},
            {"pattern": f"{prefix}.{key}.phase", "kind": "quantity", "quantity": "phase_shift", "forms": ["QS", "AV"]},
            {"pattern": f"{prefix}.{key}.time", "kind": "quantity", "quantity": "time", "forms": ["TA"]},
            {"pattern": f"{prefix}.{key}.values", "kind": "quantity", "quantity": quantity, "forms": ["TA"]}]


def transient_slots():
    """The physics slots of em.transient_eddy2d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    c, k = f"{p}.conductors.*", f"{p}.coils.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.time_integration", "kind": "enum", "values": list(SCHEMES), "default": "bdf2",
            "default_reason": "second-order backward differences (one backward Euler step first)"},
           {"pattern": f"{p}.conductors", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": c, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{c}.region", "kind": "string", "required": True},
           {"pattern": f"{p}.coils", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": k, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{k}.region", "kind": "string", "required": True},
           {"pattern": f"{k}.turn_count", "kind": "quantity", "quantity": "turn_count", "forms": ["BC"],
            "required": True},
           {"pattern": f"{k}.resistance", "kind": "quantity", "quantity": "resistance", "forms": ["QS", "AV"]},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": "prescribed_magnetic_vector_potential",
            "forms": ["QS", "AV"]}]
    for key, quantity in PLANAR_DRIVES:
        out += _drive_slots(c, key, quantity)
    for key, quantity in AXISYMMETRIC_DRIVES:
        out += _drive_slots(k, key, quantity)
    out += core.slots(p, period=True)
    w = f"{p}.windings.*"
    out += [*em_circuit.nodes_slots(c), *em_circuit.nodes_slots(k), *em_circuit.nodes_slots(w),
            {"pattern": f"{p}.windings", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": w, "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{w}.sides", "kind": "structural", "forms": ["OBJECT"], "required": True},
            {"pattern": f"{w}.sides.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{w}.sides.*.turn_count", "kind": "quantity", "quantity": "turn_count", "forms": ["BC"],
             "required": True},
            {"pattern": f"{w}.sides.*.direction", "kind": "enum", "values": list(DIRECTIONS), "required": True},
            *em_circuit.circuit_slots(p, _drive_slots)]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability"]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": f"structural default of {TYPE} documents"},
            {"pattern": "study.time", "kind": "override", "forms": ["AV", "TA"]},           # accept for the warnings of its steps
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": f"structural default of {TYPE} documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": f"structural default of {TYPE} documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension "
                            "2d or axisymmetric")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d or axisymmetric component")
    return None


# ----------------------------------------------------------------------------- drives

def waveform(spec):
    """A drive as the engine takes it: a number (a constant) or a callable t -> value (SI)."""
    if not isinstance(spec, dict):
        return float(spec)
    if spec["waveform"] == "sine":
        amplitude, f, phase = float(spec["amplitude"]), float(spec["frequency"]), float(spec.get("phase", 0.0))

        def sine(t):
            return amplitude * math.sin(2.0 * math.pi * f * float(t) + phase)
        return sine
    times = np.asarray(spec["time"], dtype=float)
    values = np.asarray(spec["values"], dtype=float)

    def table(t):
        return float(np.interp(float(t), times, values))           # held at both ends
    return table


def _check_drive(spec, where):
    if not isinstance(spec, dict):
        if not math.isfinite(float(spec)):
            _refuse(f"{where}: the value is finite", where, "E-DOMAIN")
        return
    kind = spec["waveform"]
    keys = {"sine": {"waveform", "amplitude", "frequency", "phase"}, "table": {"waveform", "time", "values"}}[kind]
    extra = sorted(set(spec) - keys)
    if extra:
        _refuse(f"{where}.{extra[0]}: a {kind} waveform takes {', '.join(sorted(keys - {'waveform'}))}",
                f"{where}.{extra[0]}", "E-KEY-UNKNOWN")
    if kind == "sine":
        for key in ("amplitude", "frequency"):
            if key not in spec:
                _refuse(f"{where}.{key}: a sine waveform needs its {key}", f"{where}.{key}", "E-KEY-MISSING")
        if not float(spec["frequency"]) > 0:
            _refuse(f"{where}.frequency: above 0 Hz", f"{where}.frequency", "E-DOMAIN")
        return
    for key in ("time", "values"):
        if key not in spec:
            _refuse(f"{where}.{key}: a table waveform needs its {key}", f"{where}.{key}", "E-KEY-MISSING")
    t, v = list(spec["time"]), list(spec["values"])
    if len(t) < 2 or len(t) != len(v):
        _refuse(f"{where}.values: a table gives at least two points and one value per time ({len(t)} times, "
                f"{len(v)} values)", f"{where}.values", "E-VALUE-FORM")
    if any(not (b > a) for a, b in zip(t, t[1:])):
        _refuse(f"{where}.time: the table's times increase strictly", f"{where}.time", "E-DOMAIN")


# ----------------------------------------------------------------------------- validation

def _sources(doc, h, p, path, axisymmetric):
    """``{name: spec}`` of the conductors (planar) or coils (axisymmetric), checked; refuses the other key."""
    key, other = ("coils", "conductors") if axisymmetric else ("conductors", "coils")
    if p.get(other):
        shape = "an axisymmetric" if axisymmetric else "a planar"
        _refuse(f"{path}.{other}: {shape} document drives {key}, not {other}", f"{path}.{other}")
    sources = p.get(key) or {}
    circuit = em_circuit.BLOCK in p
    if "windings" in p and (axisymmetric or not circuit):
        _refuse(f"{path}.windings: " + ("an axisymmetric document winds coils, not windings" if axisymmetric else
                                        "a planar winding is driven by a circuit; give one, or use conductors"),
                f"{path}.windings")
    if circuit:
        for name, spec in sources.items():
            for d in ("current", "electric_field", "electric_potential", "resistance"):
                if d in spec:
                    _refuse(f"{path}.{key}.{name}.{d}: with a circuit, {name!r} is driven through its nodes; put a "
                            "source or a resistor in the circuit", f"{path}.{key}.{name}.{d}")
        if not sources and not p.get("windings"):
            _refuse(f"{path}.{key}: a circuit needs at least one " + ("coil" if axisymmetric else
                    "conductor or winding") + " of the field to join", f"{path}.{key}", "E-KEY-MISSING")
    elif not sources and not axisymmetric:
        _refuse(f"{path}.conductors: name at least one conductor ({{\"<name>\": {{\"region\": .., \"current\": ..}}}})",
                f"{path}.conductors", "E-KEY-MISSING")
    names = {r["name"] for r in h.regions() if r["material"] is not None} | {"background"}
    materials = {r["name"]: r["material"] for r in h.regions()}
    materials["background"] = h.background.get("material")
    drives = AXISYMMETRIC_DRIVES if axisymmetric else PLANAR_DRIVES
    owner = {}
    for name, spec in sources.items():
        at = f"{path}.{key}.{name}"
        region = spec["region"]
        if region not in names:
            _refuse(f"{at}.region: {region!r} is not a material region of the component (its regions: "
                    f"{sorted(names)})", f"{at}.region", "E-SELECTION-UNKNOWN")
        if region in owner:
            _refuse(f"{at}.region: region {region!r} is also {owner[region]!r}; two sources do not share a region",
                    f"{at}.region")
        owner[region] = name
        if "nodes" in spec and not circuit:
            _refuse(f"{at}.nodes: nodes belong to a circuit; this document has none", f"{at}.nodes")
        given = [d for d, _q in drives if d in spec]
        if len(given) > 1:
            _refuse(f"{at}: give {given[0]} or {given[1]}, not both", f"{at}.{given[1]}")
        for d in given:
            _check_drive(spec[d], f"{at}.{d}")
        if axisymmetric:
            if not spec["turn_count"] >= 1:
                _refuse(f"{at}.turn_count: a coil has at least one turn", f"{at}.turn_count", "E-DOMAIN")
            if "resistance" in spec and not float(spec["resistance"]) > 0:
                _refuse(f"{at}.resistance: a winding resistance is above 0 Ohm", f"{at}.resistance", "E-DOMAIN")
            if "electric_potential" in spec and "resistance" not in spec:
                _refuse(f"{at}.resistance: a voltage-driven coil needs its winding resistance (> 0 Ohm)",
                        f"{at}.resistance", "E-KEY-MISSING")
            material = materials[region]
            if common.material_value(doc, material, "electrical_conductivity", 0.0) != 0:
                _refuse(f"materials.{material}.electrical_conductivity: material {material!r} is the winding of coil "
                        f"{name!r}; a stranded coil carries no eddy currents, so its material has "
                        "electrical_conductivity 0 (give the winding its own material)",
                        f"materials.{material}.electrical_conductivity")
    if circuit:
        _check_circuit(doc, h, p, path, axisymmetric, sources, owner, names, materials)
    return sources


def _check_circuit(doc, h, p, path, axisymmetric, sources, owner, names, materials):
    """The planar windings, the depth and the circuit block of a document with one."""
    def conductivity(region):
        return common.material_value(doc, materials[region], "electrical_conductivity", 0.0)
    windings = p.get("windings") or {}
    for name, spec in windings.items():
        at = f"{path}.windings.{name}"
        if name in sources:
            _refuse(f"{at}: {name!r} is also a conductor; every name is used once", at)
        if not spec["sides"]:
            _refuse(f"{at}.sides: a winding names at least one side region", f"{at}.sides", "E-KEY-MISSING")
        for region in spec["sides"]:
            side = f"{at}.sides.{region}"
            if region not in names:
                _refuse(f"{side}: {region!r} is not a material region of the component (its regions: "
                        f"{sorted(names)})", side, "E-SELECTION-UNKNOWN")
            if region in owner:
                _refuse(f"{side}: region {region!r} is the conductor {owner[region]!r}", side)
            if conductivity(region) != 0:
                _refuse(f"materials.{materials[region]}.electrical_conductivity: region {region!r} is a side of "
                        f"winding {name!r}; a stranded winding carries no eddy currents, so its material has "
                        "electrical_conductivity 0 (give the winding its own material)",
                        f"materials.{materials[region]}.electrical_conductivity")
    if not axisymmetric:
        where = f"geometry.components.{doc.component.name}.depth"
        if _depth(doc) is None:
            _refuse(f"{where}: a planar document with a circuit gives its depth, the length along z the circuit's "
                    "currents and voltages are over", where, "E-KEY-MISSING")
        for region in sorted(names - set(owner)):
            if materials.get(region) is not None and conductivity(region) != 0:
                _refuse(f"{path}.conductors: region {region!r} conducts; name it a conductor (a passive body has one node "
                        "nothing else uses)", f"{path}.conductors", "E-KEY-MISSING")
    from .transient_thermal_contract import study_times_03
    if doc.si["study"].get("type") != "transient":
        return                                                       # validate refuses the study in its own words
    em_circuit.check(p, path, _branches(p, path), _check_drive, [float(t) for t in study_times_03(doc)])


def _depth(doc):
    from .thermal_regions import depth_03
    return depth_03(doc)


def _branches(p, path) -> dict:
    """``{name: document path}`` of the sources a circuit joins, in the order of the result's columns."""
    return {name: f"{path}.{key}.{name}" for key in ("coils", "conductors", "windings") for name in p.get(key) or {}}


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    from .transient_thermal_contract import study_times_03
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{TYPE} takes a version 1 geometry block with one 2d or axisymmetric component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    axisymmetric = comp.dimension == "axisymmetric"
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {TYPE} needs a background material (the medium around the "
                "conductors; air is \"physmat:vacuum\")", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname == common.VACUUM:
            continue
        if mname not in materials:
            _refuse(f"{where}: material {mname!r} is not \"{common.VACUUM}\" or a name of materials", "materials",
                    "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}"
        if common.authored_is_complex(doc, mname, "relative_permeability"):
            _refuse(f"{at}.relative_permeability: {TYPE} takes a real relative_permeability; write one number",
                    f"{at}.relative_permeability", "E-VALUE-FORM")
        if not float(np.real(materials[mname].get("relative_permeability", 1))) > 0:
            _refuse(f"{at}.relative_permeability: must be > 0", f"{at}.relative_permeability", "E-DOMAIN")
        if not float(materials[mname].get("electrical_conductivity", 0.0)) >= 0:
            _refuse(f"{at}.electrical_conductivity: must not be negative", f"{at}.electrical_conductivity",
                    "E-DOMAIN")
    core.refuse_conducting(doc, h, p, path)
    _sources(doc, h, p, path, axisymmetric)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for bname in (p.get(KEY) or {}):
        common.check_boundary_name(bname, f"{path}.{KEY}.{bname}", allowed, axis, what=KEY, interior=interior)
    if not axisymmetric and not p.get(KEY):
        _refuse(f"{path}.{KEY}: a planar document names at least one flux wall (0 Wb/m), the return path of the "
                "conductors' currents", f"{path}.{KEY}", "E-KEY-MISSING")
    if doc.si["study"].get("type") != "transient":
        _refuse(f'study: {TYPE} takes {{"type": "transient", "time": ...}} with uniformly spaced times',
                "study.type")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {TYPE} takes at most {MAXIMUM_TIMES}", "study.time", "E-DOMAIN")
    if core.KEY in p and em_circuit.BLOCK in p:
        _refuse(f"{path}.{core.KEY}: the core loss checks its period against the drives of the coils and conductors, and "
                "with a circuit there are none; it does not read a circuit yet", f"{path}.{core.KEY}")
    core.validate(doc, h, p, path)
    if core.KEY in p:
        core.check_sampling(doc, p, path)
    _check_period(doc, p)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")
    _current_steps(doc, path, p, np.asarray(times, dtype=float))


#: a start is a step when it is at least this part of the drive's largest later change per time step
STEP_SHARE = 0.1
#: a table's change is too fast for the time step when half the step sees a change per second this many times as large
STEEPER = 1.1


def _later_jump(spec, times):
    """``(time, change)`` where a table changes faster than the time step follows, or None: half the step would see a change
    per second ``STEEPER`` times as large, or a 64th of a step already changes ``STEP_SHARE`` of the largest change per step."""
    if not isinstance(spec, dict) or spec["waveform"] != "table":
        return None

    def largest(parts):
        t = np.linspace(times[0], times[-1], (len(times) - 1) * parts + 1)
        change = np.abs(np.diff(np.interp(t, np.asarray(spec["time"], float), np.asarray(spec["values"], float))))
        at = int(np.argmax(change))
        return float(change[at]), float(t[at])
    (step, _), (half, _), (fine, when) = largest(1), largest(2), largest(64)
    if fine > 0 and (2 * half >= STEEPER * step or fine >= STEP_SHARE * step):
        inside = min(int(np.searchsorted(times, when, side="right")), len(times) - 1)
        ends = np.interp(times[inside - 1:inside + 1], np.asarray(spec["time"], float), np.asarray(spec["values"], float))
        return when, max(abs(float(ends[1] - ends[0])), fine)
    return None


def _current_steps(doc, path, p, times):
    """``W-CURRENT-STEP`` at each current drive that is not 0 at the first time: the run starts from rest, so the current is
    switched on within the first time step and its field is about L i / dt. A start below ``STEP_SHARE`` of the largest later
    change per step is left alone; then a table is looked at for a later jump (judged on random documents, 2026-12-24: see the
    page)."""
    from physmat.units import Diagnostic
    for kind in ("conductors", "coils"):
        for name, spec in (p.get(kind) or {}).items():
            if "current" not in spec:
                continue
            drive = waveform(spec["current"])
            values = np.array([float(drive(t)) for t in times]) if callable(drive) else np.full(len(times), float(drive))
            if values[0] == 0 or abs(values[0]) < STEP_SHARE * np.abs(np.diff(values)).max(initial=0.0):
                jump = _later_jump(spec["current"], times)
                if jump is not None:
                    found = Diagnostic("W-CURRENT-STEP", f"{path}.{kind}.{name}.current", f"the current changes by {jump[1]:.6g} A "
                                       f"within one time step near {jump[0]:.6g} s, faster than the step follows: the electric "
                                       "field or potential there is about L di / dt with the study's dt, so the largest values "
                                       "of the summary (field, potential, Joule power) depend on the time step. Give the change "
                                       "the length it has and several time steps, or do not read the largest values")
                    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                        doc.diagnostics.append(found)
                continue
            found = Diagnostic("W-CURRENT-STEP", f"{path}.{kind}.{name}.current", f"the current starts at {values[0]:.6g} A from "
                               "rest, so it is switched on within the first time step: the electric field or potential of that "
                               "step is about L i / dt, and the largest values of the summary (field, potential, Joule power) "
                               "depend on the time step. Start the drive at 0 (a sine without a phase, a table that begins at "
                               "0), or do not read the largest values and the first steps")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)


def _sines(p) -> dict:
    """``{drive: frequency}`` of the sine drives of conductors and coils."""
    return {where: float(spec["frequency"]) for where, spec in core._drives(p)
            if isinstance(spec, dict) and spec["waveform"] == "sine"}


def _check_period(doc, p):
    """``W-WAVEFORM-SAMPLING`` for the sine drive that is furthest below its steps in a period, found before the solve."""
    sines = _sines(p)
    if not sines:
        return
    scheme = p.get("time_integration", "bdf2")
    least = {where: STEPS_PER_PERIOD[scheme][not where.endswith(".current")] for where in sines}
    name = max(sines, key=lambda where: sines[where] * least[where])
    step = float(np.max(np.diff(np.asarray(doc.si["study"]["time"], dtype=float))))
    if step * sines[name] * least[name] > 1.0 + 1e-9:
        harmonic.warn(doc, "W-WAVEFORM-SAMPLING", "study.time", (
            f"the time step, {step:.4g} s, leaves {1.0 / (step * sines[name]):.3g} steps in a period of {name} "
            f"({sines[name]:.6g} Hz): the induced field, the loss and the voltages are those of a coarser wave. Take at least "
            f"{least[name]} steps in a period with {scheme}" + ("" if scheme == "bdf2" else f", or {STEPS_PER_PERIOD['bdf2'][0]} with bdf2")))


def _check_switched_on(doc, p, solved):
    """``W-WAVEFORM-SAMPLING`` when a coil on a constant voltage takes most of its rise in the first step, or ``doc``."""
    found = []
    for name, spec in (p.get("coils") or {}).items():
        volts, ohms = spec.get("electric_potential"), spec.get("resistance", 0.0)
        if isinstance(volts, dict) or not volts or not ohms:
            continue
        part = float(np.asarray(solved.current[name])[1]) * float(ohms) / float(volts)
        if FIRST_STEP[0] < part < FIRST_STEP[1]:
            found.append(f"{name!r} reaches {100 * part:.3g} % of its final current in the first step, "
                         f"a step of {part / (1.0 - part):.2g} time constants L/R")
    if found:
        doc = doc.copy()
        harmonic.warn(doc, "W-WAVEFORM-SAMPLING", "study.time", (
            f"coil {'; coil '.join(found)}: the rise of the current after the voltage is switched on is not followed. Take a step of "
            "a third of the time constant or less"))
    return doc


def _check_saturation(doc, mesh, region_materials, kwargs, solved):
    """``doc``, or a copy with ``W-SATURATION`` (``saturation``), each region at its worst instant."""
    from .saturation import report_planar
    noted = doc.copy()                               # a finding of this run belongs to its result only
    report_planar(noted, solved.magnetic_flux_density, kwargs["relative_permeability"], mesh.nodes, mesh.triangles, mesh.regions,
                  mesh.region_names, region_materials, axisymmetric=doc.component.dimension == "axisymmetric",
                  advice="An inrush current can be far larger. This document takes no B-H curve: em.transient_eddy3d does (bh_model), "
                         "and galerkin.magnetostatics.solve_magnetostatics for a steady current (magnetic_material)",
                  moments=[f"t = {t:.6g} s" for t in np.asarray(solved.time)])
    return noted


# ----------------------------------------------------------------------------- solving

def solver_arguments(doc, mesh, region_materials) -> dict:
    """The keyword arguments of the engine's planar or axisymmetric transient solve (drives as numbers or
    callables)."""
    from .thermal_regions import handoff_03
    _name, p, path = common.entry(doc)
    axisymmetric = doc.component.dimension == "axisymmetric"
    sources = _sources(doc, handoff_03(doc), p, path, axisymmetric)
    kwargs = {"time": np.asarray(doc.si["study"]["time"], dtype=float),
              "electrical_conductivity": {r: float(v) for r, v in
                                          common.region_table(doc, region_materials, "electrical_conductivity",
                                                              0.0).items()},
              "relative_permeability": {r: float(np.real(v)) for r, v in
                                        common.region_table(doc, region_materials, "relative_permeability",
                                                            1.0).items()},
              "prescribed_magnetic_vector_potential": {t: float(v) for t, v in (p.get(KEY) or {}).items()} or None,
              "time_integration": p.get("time_integration", "bdf2")}
    if em_circuit.BLOCK in p:
        kwargs["circuit"] = em_circuit.build(p, _branches(p, path), path, waveform)
        if axisymmetric:
            kwargs["coils"] = {c: (spec["region"], float(spec["turn_count"])) for c, spec in sources.items()}
            return kwargs
        kwargs["length"] = float(_depth(doc))
        kwargs["conductors"] = {c: spec["region"] for c, spec in sources.items()} or None
        kwargs["windings"] = {w: {r: DIRECTIONS[s["direction"]] * float(s["turn_count"])
                                  for r, s in spec["sides"].items()}
                              for w, spec in (p.get("windings") or {}).items()} or None
        if not sources:
            kwargs["electrical_conductivity"] = None                # the engine takes it with solid conductors only
        return kwargs
    if axisymmetric:
        kwargs["coils"] = {c: (spec["region"], float(spec["turn_count"])) for c, spec in sources.items()}
        kwargs["current"] = {c: waveform(s["current"]) for c, s in sources.items() if "current" in s} or None
        kwargs["electric_potential"] = ({c: waveform(s["electric_potential"]) for c, s in sources.items()
                                         if "electric_potential" in s} or None)
        kwargs["resistance"] = {c: float(s["resistance"]) for c, s in sources.items() if "resistance" in s} or None
    else:
        kwargs["conductors"] = {c: spec["region"] for c, spec in sources.items()}
        kwargs["current"] = {c: waveform(s["current"]) for c, s in sources.items() if "current" in s} or None
        kwargs["electric_field"] = ({c: waveform(s["electric_field"]) for c, s in sources.items()
                                     if "electric_field" in s} or None)
    return kwargs


def _refuse_after_meshing(doc, mesh):
    _name, p, path = common.entry(doc)
    for tag in p.get(KEY) or {}:
        if tag not in mesh.boundary_edges:
            at = f"{path}.{KEY}.{tag}"
            _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without "
                    "mesh edges)", at, "E-SELECTION-UNKNOWN")
    key = "coils" if doc.component.dimension == "axisymmetric" else "conductors"
    for name, spec in (p.get(key) or {}).items():
        if spec["region"] not in mesh.region_names:
            at = f"{path}.{key}.{name}.region"
            _refuse(f"{at}: region {spec['region']!r} has no triangle in the mesh (covered by later features)", at,
                    "E-SELECTION-UNKNOWN")
    for name, spec in (p.get("windings") or {}).items():
        for region in spec["sides"]:
            if region not in mesh.region_names:
                at = f"{path}.windings.{name}.sides.{region}"
                _refuse(f"{at}: region {region!r} has no triangle in the mesh (covered by later features)", at,
                        "E-SELECTION-UNKNOWN")


def solve(doc, mesh, region_materials):
    """The engine's result for a validated document on its mesh."""
    from galerkin.transient_eddy_current import (solve_transient_axisymmetric_eddy_current,
                                                 solve_transient_eddy_current)
    _name, p, path = common.entry(doc)
    _refuse_after_meshing(doc, mesh)
    kwargs = solver_arguments(doc, mesh, region_materials)
    axisymmetric = doc.component.dimension == "axisymmetric"
    if "circuit" in kwargs:
        from galerkin.circuit_eddy_current import (solve_circuit_axisymmetric_eddy_current,
                                                   solve_circuit_eddy_current)
        engine = solve_circuit_axisymmetric_eddy_current if axisymmetric else solve_circuit_eddy_current
    else:
        engine = solve_transient_axisymmetric_eddy_current if axisymmetric else solve_transient_eddy_current
    try:
        if "circuit" in kwargs:
            return em_circuit.solve(lambda: engine(mesh, **kwargs), doc, p, path, _branches(p, path)), kwargs
        return engine(mesh, **kwargs), kwargs
    except DocumentError:
        raise
    except ValueError as exc:
        common.solver_refusal(exc, path)


def transient_eddy2d_mesh(doc):
    """``(mesh, {region: material})`` of an ``em.transient_eddy2d`` document: the region mesh ``run`` solves on."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = common.mesh(doc)
    return mesh, region_materials


def solve_transient_eddy2d(doc, meshed, verbose=False):
    """Solve an ``em.transient_eddy2d`` document on ``meshed`` = ``transient_eddy2d_mesh(doc)``; the arrays equal
    ``run``'s on the same mesh."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    if p["type"] != TYPE:
        _refuse(f"solve_transient_eddy2d solves {TYPE} documents, not {p['type']}", f"{path}.type")
    mesh, region_materials = meshed
    return _finish(doc, mesh, region_materials, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    start = time.perf_counter()
    if em_circuit.BLOCK in common.entry(doc)[1]:
        doc = doc.copy()                             # a warning of this run belongs to its result only
    solved, kwargs = solve(doc, mesh, region_materials)
    _name, p, path = common.entry(doc)
    core_loss = None
    if core.KEY in p:
        from .thermal_regions import depth_03
        doc = doc.copy()                             # the findings of this run belong to its result only
        core_loss = core.transient(doc, p, path, mesh, solved, doc.component.dimension == "axisymmetric", depth_03(doc))
    if em_circuit.BLOCK not in p:
        if _sines(p):
            doc = harmonic.with_skin_depth_warnings(doc, mesh, kwargs, max(_sines(p).values()))
        doc = _check_switched_on(doc, p, solved)
    doc = _check_saturation(doc, mesh, region_materials, kwargs, solved)
    kind = CircuitTransientEddy2DRunResult if "circuit" in kwargs else TransientEddy2DRunResult
    result = kind(doc, mesh, region_materials, kwargs, solved,
                  {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [], core_loss)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class TransientEddy2DRunResult:
    """An em.transient_eddy2d result in SI: ``solved`` is galerkin's ``TransientEddyCurrentResult`` (planar, per
    metre of depth) or ``TransientAxisymmetricEddyCurrentResult`` (over the full revolution); index 0 of every
    per-instant array is the rest state at the first time."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: object
    timings: dict
    log: list
    #: the ``em_core_loss.CoreLoss`` of a document that asks for it
    core_loss: object = None

    @property
    def axisymmetric(self) -> bool:
        return self.doc.component.dimension == "axisymmetric"

    @property
    def totals(self) -> bool:
        """Whether powers and energies are totals (W, J) and drives are voltages, not per metre of depth."""
        return self.axisymmetric

    @property
    def result_format(self) -> str:
        return RESULT_FORMAT

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS["axisymmetric" if self.axisymmetric else "2d"]

    @property
    def sources(self) -> list:
        """The conductor (planar) or coil (axisymmetric) names, in document order."""
        return list(self.solver_arguments["coils" if self.axisymmetric else "conductors"])

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.solved.time)

    @property
    def magnetic_vector_potential(self) -> np.ndarray:
        return np.asarray(self.solved.magnetic_vector_potential)

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        return np.asarray(self.solved.magnetic_flux_density)

    @property
    def current_density(self) -> np.ndarray:
        return np.asarray(self.solved.current_density)

    @property
    def current(self) -> np.ndarray:
        """(S+1, K) A per source, in ``sources`` order."""
        return _stack(self.solved.current, self.sources, len(self.time))

    @property
    def drive(self) -> np.ndarray:
        """(S+1, K): the planar conductors' longitudinal field (V/m) or the coils' terminal voltage (V)."""
        values = self.solved.electric_potential if self.totals else self.solved.electric_field
        return _stack(values, self.sources, len(self.time))

    @property
    def joule_power(self) -> np.ndarray:
        """(S+1,) W (axisymmetric) or W/m (planar): the instantaneous induced loss."""
        s = self.solved
        return np.asarray(s.joule_power if self.totals else s.joule_power_per_depth)

    @property
    def magnetic_energy(self) -> np.ndarray:
        """(S+1,) J (axisymmetric) or J/m (planar)."""
        s = self.solved
        return np.asarray(s.magnetic_energy if self.totals else s.magnetic_energy_per_depth)

    def _names(self):
        if self.totals:
            return {"drive": ("electric_potential", "electric_potential"), "current": "current",
                    "joule_power": ("joule_power", "joule_power"),
                    "magnetic_energy": ("magnetic_energy", "magnetic_energy")}
        return {"drive": ("electric_field", "electric_field"), "current": "current",
                "joule_power": ("joule_power_per_depth", "joule_power_per_depth"),
                "magnetic_energy": ("magnetic_energy_per_depth", "magnetic_energy_per_depth")}

    def arrays(self) -> dict:
        n = self._names()
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(self.time, dtype=float),
               "magnetic_vector_potential": np.asarray(self.magnetic_vector_potential, dtype=float),
               "magnetic_flux_density": np.asarray(self.magnetic_flux_density, dtype=float),
               "current_density": np.asarray(self.current_density, dtype=float),
               n["current"]: np.asarray(self.current, dtype=float),
               n["drive"][0]: np.asarray(self.drive, dtype=float),
               n["joule_power"][0]: np.asarray(self.joule_power, dtype=float),
               n["magnetic_energy"][0]: np.asarray(self.magnetic_energy, dtype=float)}
        return out if self.core_loss is None else {**out, **self.core_loss.arrays()}

    def field_specs(self) -> dict:
        comps = ["r", "z"] if self.axisymmetric else ["x", "y"]
        n, m, s, k = len(self.mesh.nodes), len(self.mesh.triangles), len(self.time), len(self.sources)
        names = self._names()
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                    "components": comps},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
               "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
               "time": {"quantity": "time", "location": "times", "shape": [s]},
               "magnetic_vector_potential": {"quantity": "magnetic_vector_potential", "location": "times_nodes",
                                             "shape": [s, n]},
               "magnetic_flux_density": {"quantity": "magnetic_flux_density", "location": "times_triangles",
                                         "shape": [s, m, 2], "components": comps},
               "current_density": {"quantity": "current_density", "location": "times_triangles", "shape": [s, m]},
               names["current"]: {"quantity": "current", "location": "times_sources", "shape": [s, k]},
               names["drive"][0]: {"quantity": names["drive"][1], "location": "times_sources", "shape": [s, k]},
               names["joule_power"][0]: {"quantity": names["joule_power"][1], "location": "times", "shape": [s]},
               names["magnetic_energy"][0]: {"quantity": names["magnetic_energy"][1], "location": "times",
                                             "shape": [s]}}
        return out if self.core_loss is None else {**out, **self.core_loss.field_specs()}

    def result_lines(self) -> list:
        unit = "W" if self.totals else "W/m"
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1); "
                 f"{len(self.time) - 1} steps of {float(self.time[1] - self.time[0]):.8g} s "
                 f"({self.solver_arguments['time_integration']})"]
        for j, name in enumerate(self.sources):
            lines.append(f"{name}: current {float(self.current[-1, j]):.8g} A at the last time, largest "
                         f"{float(np.abs(self.current[:, j]).max()):.8g} A")
        lines.append(f"Joule loss {float(self.joule_power[-1]):.8g} {unit} at the last time, largest "
                     f"{float(self.joule_power.max()):.8g} {unit}")
        if self.core_loss is not None:
            lines += self.core_loss.result_lines()
        return lines

    def _source_row(self, spec, _name) -> dict:
        return {"region": spec["region"],
                "drive": next((d for d in ("current", "electric_field", "electric_potential") if d in spec), None)}

    def _source_groups(self, key, rows) -> dict:
        return {key: rows}

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        names = self._names()
        drive_unit = "V" if self.totals else "V/m"
        key = "coils" if self.axisymmetric else "conductors"
        sources = {}
        for j, s in enumerate(self.sources):
            spec = (p.get(key) or {}).get(s)
            row = {**self._source_row(spec, s),
                   "current_at_end": vo(float(self.current[-1, j]), "current"),
                   "largest_current": vo(float(np.abs(self.current[:, j]).max()), "current"),
                   f"{names['drive'][1]}_at_end": {"value": float(self.drive[-1, j]), "unit": drive_unit},
                   f"largest_{names['drive'][1]}": {"value": float(np.abs(self.drive[:, j]).max()),
                                                    "unit": drive_unit}}
            if self.axisymmetric:
                row["turn_count"] = int(spec["turn_count"])
            sources[s] = row
        groups = self._source_groups(key, sources)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "axisymmetric" if self.axisymmetric else "cartesian",
               "time_integration": self.solver_arguments["time_integration"],
               "steps": len(self.time) - 1,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               **groups,
               "other_boundaries": "natural (zero tangential H)",
               f"{names['joule_power'][1]}_at_end": vo(float(self.joule_power[-1]), names["joule_power"][1]),
               f"largest_{names['joule_power'][1]}": vo(float(self.joule_power.max()), names["joule_power"][1]),
               f"{names['magnetic_energy'][1]}_at_end": vo(float(self.magnetic_energy[-1]),
                                                           names["magnetic_energy"][1]),
               "save_fields": doc.si["results"]["save_fields"]}
        if self.core_loss is not None:
            out["core_loss"] = self.core_loss.summary()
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


class CircuitTransientEddy2DRunResult(TransientEddy2DRunResult):
    """An em.transient_eddy2d result with a circuit: ``solved`` is galerkin's ``CircuitEddyCurrentResult`` (planar,
    totals over the component's depth) or ``CircuitAxisymmetricEddyCurrentResult``. ``drive`` is each source's voltage;
    ``circuit_columns`` names the columns of the circuit's arrays."""

    @property
    def totals(self) -> bool:
        return True

    @property
    def field_layout(self) -> str:
        return CIRCUIT_LAYOUTS["axisymmetric" if self.axisymmetric else "2d"]

    @property
    def sources(self) -> list:
        """The coils, or the conductors and then the windings, in document order."""
        a = self.solver_arguments
        return [n for key in ("coils", "conductors", "windings") for n in a.get(key) or {}]

    @property
    def circuit_columns(self) -> dict:
        return em_circuit.columns(self.solved)

    def arrays(self) -> dict:
        return {**super().arrays(), **em_circuit.arrays(self.solved, _stack)}

    def field_specs(self) -> dict:
        return {**super().field_specs(), **em_circuit.field_specs(self.solved)}

    def _source_row(self, spec, name) -> dict:
        if spec is not None:
            return {"region": spec["region"], "drive": "circuit"}
        return {"sides": dict(self.solver_arguments["windings"][name]), "drive": "circuit"}

    def _source_groups(self, key, rows) -> dict:
        windings = self.solver_arguments.get("windings") or {}
        out = {key: {n: r for n, r in rows.items() if n not in windings}}
        if windings:
            out["windings"] = {n: rows[n] for n in windings}
        out["circuit"] = em_circuit.summary(self.solved, self.solver_arguments["circuit"].ground,
                                            results_common.value_object)
        if not self.axisymmetric:
            out["depth"] = results_common.value_object(self.solver_arguments["length"], "depth")
        return out


def _stack(values, names, count) -> np.ndarray:
    values = values or {}
    return np.column_stack([np.asarray(values[n], dtype=float) if n in values else np.zeros(count)
                            for n in names]) if names else np.zeros((count, 0))


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    axisym = doc.component.dimension == "axisymmetric"
    key = "coils" if axisym else "conductors"
    times = doc.si["study"]["time"]
    parts = [f"{key} " + ", ".join(f"{c} (region {s['region']})" for c, s in (p.get(key) or {}).items())]
    if em_circuit.BLOCK in p:
        if not p.get(key):
            parts = []
        if p.get("windings"):
            parts.append("windings " + ", ".join(p["windings"]))
        parts.append("circuit " + ", ".join(f"{n} ({e['element']})" for n, e in p["circuit"]["elements"].items()))
    if p.get(KEY):
        parts.append("prescribed A " + ", ".join(f"{t} {shown(doc, f'{path}.{KEY}.{t}')}" for t in p[KEY]))
    if core.KEY in p:
        parts.append("core loss of " + ", ".join(f"{r} ({s['law']})" for r, s in p[core.KEY]["regions"].items())
                     + f" over the last {shown(doc, f'{path}.{core.KEY}.period')}")
    planar = "planar A_z, " + ("over the depth" if em_circuit.BLOCK in p else "per depth")
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, linear eddy currents in the time domain from rest "
            f"({'axisymmetric A_phi (r, z), full revolution' if axisym else planar}), P1\n"
            f"  {'; '.join(parts)}; other boundaries natural\n"
            f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s ({p.get('time_integration', 'bdf2')}); "
            f"element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: A (Wb/m), B (T), J (A/m^2) per instant; currents, drives, loss and energy per instant")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=58,
    validate=validate, run=run, summary=summary_text,
    result_types=(TransientEddy2DRunResult, CircuitTransientEddy2DRunResult), fresh_output=True,
    stage_refusal="{stage} is not a stage of em.transient_eddy2d; use run(document)",
    slots=transient_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
