# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.transient_electroquasistatic2d`` and ``em.electroquasistatic2d``: conduction and polarization together on 2D
material regions, in time or at given frequencies.

A format 0.3 document with one version 1 component of dimension ``2d`` (per metre of depth, with totals for its
``depth``) or ``axisymmetric`` ((r, z), totals over the full revolution), meshed as ``em.electrostatics2d`` is, is solved
with ``galerkin.electroquasistatic`` on linear (P1) triangles:
``div(sigma grad V + d/dt(eps0 eps_r grad V)) = 0``. Magnetic induction is not in this model.

Materials give ``electrical_conductivity`` (default 0 S/m) and ``relative_permittivity`` (default 1; at a frequency also
complex with ``Im >= 0``). ``prescribed_electric_potential`` holds the conductors: ``{boundary: volts}``, each name one
conductor, its shared nodes as in ``em.electrostatics2d``. Every other boundary carries no current.

- Transient: a potential is a constant or a waveform of ``em.transient_eddy2d``; ``study: {"type": "transient", "time":
  ...}`` with any spacing. The body is uncharged before the first time, and the potentials act at it: index 0 is the state
  just after.
- Harmonic: a potential is a peak value or ``{"amplitude", "phase"}`` (``simcase.em_harmonic``), ``frequency`` one value
  or several, and ``admittance_matrix: {"ground": [names]}`` asks for the matrix of the other conductors.

``W-CHARGE-REVERSAL`` passes on the engine's warning of a step that reverses the sign of a relaxing charge.
``W-QUASISTATIC`` marks a size at which the missing induction or wave propagation matters (``quasistatic_findings``).
See docs/packages/simcase/em_electroquasistatic2d.md.
"""

from __future__ import annotations

import cmath
import math
import time as clock
import warnings
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from . import _contact_currents
from . import em_axisymmetric as common
from . import em_harmonic as harmonic
from . import em_transient_eddy2d as drives
from . import results_common
from ._electroquasistatic_errors import SMALL, harmonic_mesh_errors, transient_mesh_errors
from ._shared_boundaries import refuse_contradictions
from .diagnostics import SOLVE_FAILED, not_checked
from .em_electrostatics2d import conductor_nodes
from .registry import PhysicsKind, register
from .schema import Document

TRANSIENT = "em.transient_electroquasistatic2d"
HARMONIC = "em.electroquasistatic2d"
RESULT_FORMATS = {TRANSIENT: "em.transient_electroquasistatic2d-result-v1", HARMONIC: "em.electroquasistatic2d-result-v1"}
FIELD_LAYOUTS = {(TRANSIENT, False): "em-transient-electroquasistatic2d-p1-v1",
                 (TRANSIENT, True): "em-transient-electroquasistatic-axisymmetric-p1-v1",
                 (HARMONIC, False): "em-electroquasistatic2d-p1-v1",
                 (HARMONIC, True): "em-electroquasistatic-axisymmetric-p1-v1"}
KEY = "prescribed_electric_potential"
MATRIX = "admittance_matrix"
SCHEMES = ("sdirk2", "backward_euler")
#: the most instants and frequencies a document asks, and the most bytes its series may hold
MAXIMUM_TIMES = 20001
MAXIMUM_FREQUENCIES = 1000
MAXIMUM_BYTES = 2 * 1024 ** 3
#: the model's longest side over the wavelength in a dielectric above which W-QUASISTATIC is given: the static input
#: impedance of an open line of that length is 3.4 % off
WAVELENGTH_PART = 1 / 20
#: the estimated part of the terminals' impedance that the missing inductance of a conductor makes
IMPEDANCE_PART = 0.05
#: the estimated error of the time steps above which W-CHARGE-TIME-STEP is given: 5 % must not pass unseen
TIME_ERROR = 0.03
#: the time error that the named division of the steps aims at, and the orders of the two schemes
TIME_AIM, ORDERS = 0.01, {"sdirk2": 2, "backward_euler": 1}
#: the estimated error of the mesh above which W-FIELD-RESOLUTION is given: an estimate may be less than half the error
FIELD_ERROR = 0.02
#: the error that the named element size aims at, and the order it counts on: the error falls with the second power of the size
#: at smooth fields, and with 4/3 and 1 at the corner and the edge of a conductor
FIELD_AIM, FIELD_ORDER = 0.015, 4 / 3
#: the element sizes of shapes and controls that the message lists
MOST_SIZES = 6
#: the change in one step, over the largest value, up to which the time error is small without a look at half the steps
QUIET_CHANGE = {"sdirk2": 0.2, "backward_euler": 0.04}
#: the fewest steps in a period of a sine without W-WAVEFORM-SAMPLING
STEPS_PER_PERIOD = 20
CURRENT_NOTE = ("current is the conduction current alone; the charge a conductor delivers contains the displacement "
                "current, and its difference over a step divided by the step is the mean total current")
LIMIT_NOTE = ("no magnetic induction: no skin effect, no inductance and no wave propagation; no breakdown or discharge")
_REFUSED = {
    "free_charge_density": "free charge is not taken in documents: a run starts uncharged, and charge gathers by "
                           "conduction; use galerkin.electroquasistatic for an initial charge",
    "initial_electric_potential": "a run starts uncharged at 0 V; use galerkin.electroquasistatic for another start",
    "reference_electric_potential": "a reference potential is not taken; every connected part needs a conductor at a "
                                    "prescribed potential",
    "element_order": "the electroquasistatic kinds solve on linear (P1) elements only",
    "open_boundary": "an open boundary is not taken; bound the domain with conductors or insulated sides",
}


def in_time(kind) -> bool:
    """Whether a kind of this family, 2D or 3D, runs in time (else at given frequencies)."""
    return kind.startswith("em.transient_")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _other_keys(kind) -> dict:
    """The keys of the kind's counterpart, which this one refuses by name."""
    if in_time(kind):
        other = kind.replace("transient_", "")
        return {"frequency": f"a transient run takes the study's times; a run at given frequencies is {other}",
                MATRIX: f"the admittance matrix belongs to a frequency; use {other}"}
    return {"time_integration": f"{kind} is time-harmonic; a run in time is {kind.replace('em.', 'em.transient_')}"}


def _slots(kind):
    p = "physics.*{" + kind + "}"
    v = f"{p}.{KEY}.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"], "required": True}]
    if in_time(kind):
        out += drives._drive_slots(f"{p}.{KEY}", "*", KEY)
        out.append({"pattern": f"{p}.time_integration", "kind": "enum", "values": list(SCHEMES), "default": "sdirk2",
                    "default_reason": "two stages, second order, L-stable"})
    else:
        out += harmonic.phasor_slots(v, KEY)
        out += [{"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV", "TA"],
                 "required": True},
                {"pattern": f"{p}.{MATRIX}", "kind": "structural", "forms": ["OBJECT"]},
                {"pattern": f"{p}.{MATRIX}.ground", "kind": "structural", "forms": ["LIST"], "required": True},
                {"pattern": f"{p}.{MATRIX}.ground[]", "kind": "string"}]
    if in_time(kind):
        out.append({"pattern": "study.time", "kind": "override", "forms": ["AV", "TA"]})      # accept for a run's warnings
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in {**_REFUSED, **_other_keys(kind)}.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {kind: ["electrical_conductivity", "relative_permittivity",
                              *(() if in_time(kind) else ("relative_permeability",))]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: vacuum (relative_permittivity 1)"}]
    if not in_time(kind):
        out.append({"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
                    "default_reason": "dimensionless default: vacuum (relative_permeability 1); read for W-QUASISTATIC alone"})
    shared = common.common_slots(kind, True)
    return tuple(out + (shared if not in_time(kind) else [s for s in shared if s["pattern"] != "study"]))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "the 2D electroquasistatic types take a version 1 geometry block with exactly one component, of "
                            "dimension 2d or axisymmetric")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", "the 2D electroquasistatic types take a 2d or axisymmetric "
                                                          "component")
    return None


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import boundary_names, exterior_sides, handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{TRANSIENT} and {HARMONIC} read format 0.3 documents only ("openphysics": "0.3")', "openphysics",
                "E-FORMAT")
    name, p, path = common.entry(doc)
    kind = p["type"]
    if not doc.is_version_1:
        _refuse(f"{kind} takes a version 1 geometry block with one 2d or axisymmetric component", "geometry")
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {kind} needs a background material (the medium between the conductors); an "
                "electrode is a void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {kind} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    common._check_materials(doc, h, where)
    _check_materials(doc, harmonic.region_materials(h).values(), kind)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    if not p.get(KEY):
        _refuse(f"{path}.{KEY}: name at least one boundary held at a potential (a grounded electrode is 0 V)",
                f"{path}.{KEY}", "E-KEY-MISSING")
    for bname, spec in p[KEY].items():
        at = f"{path}.{KEY}.{bname}"
        common.check_boundary_name(bname, at, allowed, axis, what=KEY, interior=interior)
        (drives._check_drive if in_time(kind) else harmonic.check_phasor)(spec, at)
    _check_run(doc, p, path)
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    _default_insulated(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags)


def _check_run(doc, p, path):
    """The study or the frequencies, the admittance matrix and ``results.plots``."""
    if in_time(p["type"]):
        _check_study(doc, p["type"])
        _flag_sampling(doc, p, doc.si["study"]["time"])
    else:
        _check_frequency(doc, p, path)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {p['type']} is headless; set results.plots to false", "results.plots")


def _check_study(doc, kind):
    from .transient_thermal_contract import study_times_03
    if (doc.si.get("study") or {}).get("type") != "transient":
        _refuse(f'study: {kind} takes {{"type": "transient", "time": ...}}, its increasing instants', "study.type")
    if "maximum_step" in doc.si["study"]:
        _refuse(f"study.maximum_step: {kind} steps from one study time to the next; give more times",
                "study.maximum_step")
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {kind} takes at most {MAXIMUM_TIMES}", "study.time", "E-DOMAIN")


def _check_frequency(doc, p, path):
    frequencies = common.frequencies(p)
    if not frequencies or any(not f > 0 for f in frequencies):
        _refuse(f"{path}.frequency: at least one frequency, each above 0 Hz (at 0 Hz only conduction is left: use a steady conduction kind)",
                f"{path}.frequency", "E-DOMAIN")
    if len(frequencies) > MAXIMUM_FREQUENCIES:
        _refuse(f"{path}.frequency: {len(frequencies)} frequencies; {p['type']} takes at most {MAXIMUM_FREQUENCIES}",
                f"{path}.frequency", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {p['type']} supports only {{"type": "single"}}; give several frequencies as a tagged array in the '
                "physics entry", "study.type")
    if MATRIX not in p:
        return
    ground = list(p[MATRIX].get("ground") or [])
    if not ground:
        _refuse(f"{path}.{MATRIX}.ground: name at least one boundary of {KEY} as the ground", f"{path}.{MATRIX}.ground",
                "E-KEY-MISSING")
    for i, g in enumerate(ground):
        at = f"{path}.{MATRIX}.ground[{i}]"
        if g not in p[KEY]:
            _refuse(f"{at}: {g!r} is not a name of {KEY} (its names: {sorted(p[KEY])})", at, "E-SELECTION-UNKNOWN")
        if g in ground[:i]:
            _refuse(f"{at}: {g!r} is listed twice", at)
    if len(ground) == len(p[KEY]):
        _refuse(f"{path}.{MATRIX}.ground: every name of {KEY} is ground; the matrix needs another conductor",
                f"{path}.{MATRIX}.ground")


def _check_materials(doc, names, kind):
    materials = doc.si.get("materials") or {}
    for mname in dict.fromkeys(names):
        if mname == common.VACUUM:
            continue
        at = f"materials.{mname}"
        eps, sigma = materials[mname].get("relative_permittivity", 1), materials[mname].get("electrical_conductivity", 0.0)
        if isinstance(sigma, dict):
            _refuse(f"{at}.electrical_conductivity: {kind} takes a constant electrical_conductivity; a temperature table or "
                    "model is not taken", f"{at}.electrical_conductivity")
        if not float(sigma) >= 0:
            _refuse(f"{at}.electrical_conductivity: must not be negative", f"{at}.electrical_conductivity", "E-DOMAIN")
        if isinstance(eps, dict):
            _refuse(f"{at}.relative_permittivity: {kind} takes one number", f"{at}.relative_permittivity", "E-VALUE-FORM")
        if in_time(kind) and (common.authored_is_complex(doc, mname, "relative_permittivity") or np.imag(eps) != 0):
            _refuse(f"{at}.relative_permittivity: a loss tangent belongs to one frequency, and a run in time has none; give "
                    "a real relative_permittivity and the loss as electrical_conductivity", f"{at}.relative_permittivity",
                    "E-VALUE-FORM")
        if not float(np.real(eps)) > 0 or float(np.imag(eps)) < 0:
            _refuse(f"{at}.relative_permittivity: a real part above 0 and, under exp(-i omega t), an imaginary part that is "
                    f"not negative (got {eps})", f"{at}.relative_permittivity", "E-DOMAIN")


def _default_insulated(doc, name, p, sides):
    from physmat.units import Diagnostic
    for side in sides:
        where = f"physics.{name}.{KEY}.{side}"
        if side not in p[KEY] and not any(d.code == "I-DEFAULT-BOUNDARY" and d.path == where for d in doc.diagnostics):
            doc.diagnostics.append(Diagnostic("I-DEFAULT-BOUNDARY", where, (
                f"boundary {side!r} has no potential: no current crosses it; name it to hold it at a potential")))


# ----------------------------------------------------------------------------- solving

def _tables(doc, region_materials, kind):
    eps = common.region_table(doc, region_materials, "relative_permittivity", 1.0)
    return {"relative_permittivity": {r: complex(v) if not in_time(kind) and np.imag(v) != 0 else float(np.real(v))
                                      for r, v in eps.items()},
            "electrical_conductivity": {r: float(v) for r, v in common.region_table(
                doc, region_materials, "electrical_conductivity", 0.0).items()}}


def _refuse_after_meshing(p, path, mesh, nodes=None):
    for tag in p[KEY]:
        at = f"{path}.{KEY}.{tag}"
        if tag not in mesh.boundary_edges:
            _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection without mesh "
                    "edges)", at, "E-SELECTION-UNKNOWN")
    # the first name keeps a corner node; whole edges under two names take one potential
    refuse_contradictions(mesh.boundary_edges.__getitem__, p[KEY], f"{path}.{KEY}")
    for tag in p[KEY]:
        at = f"{path}.{KEY}.{tag}"
        if nodes is not None and not len(nodes[tag][0]):
            _refuse(f"{at}: every node of {tag!r} is held by a name written before it; it holds no node of its own", at)


def _signal(kind):
    """The reader of one prescribed potential: a waveform of time, or a peak phasor."""
    return drives.waveform if in_time(kind) else harmonic.phasor


def _steps(doc, p):
    """The instants and the scheme of a run in time, nothing at a frequency."""
    return {"time": np.asarray(doc.si["study"]["time"], dtype=float),
            "time_integration": p.get("time_integration", "sdirk2")} if in_time(p["type"]) else {}


def solver_arguments(doc, mesh, region_materials):
    """``(arguments of the galerkin call, corner nodes taken)``: a harmonic document's without its frequency."""
    _name, p, _path = common.entry(doc)
    kind = p["type"]
    conductors, taken = conductor_nodes(mesh, {tag: _signal(kind)(spec) for tag, spec in p[KEY].items()})
    kwargs = {**_tables(doc, region_materials, kind), "conductors": conductors,
              "coordinate_system": "axisymmetric" if doc.component.dimension == "axisymmetric" else "cartesian"}
    return {**kwargs, **_steps(doc, p)}, taken


def _size_guard(doc, p, path, nodes, cells, dimension):
    """Refuse a run whose series would pass ``MAXIMUM_BYTES``."""
    if in_time(p["type"]):
        each, count, what, where = 8 * (2 * nodes + dimension * cells), len(doc.si["study"]["time"]), "instants", "study.time"
    else:
        each, count = 16 * (nodes + 2 * dimension * cells), len(common.frequencies(p))
        what, where = "frequencies", f"{path}.frequency"
    if each * count > MAXIMUM_BYTES:
        _refuse(f"{where}: the results of {count} {what} on {nodes} nodes and {cells} elements would hold "
                f"{each * count / 1024 ** 3:.2f} GiB; {p['type']} holds at most {MAXIMUM_BYTES // 1024 ** 3} GiB. Take fewer "
                f"{what} or a larger element_size", where, "E-DOMAIN")


def _touching(doc, mesh, p):
    """``{name: its nodes off the symmetry axis}``: two names meet where they share one."""
    off = np.asarray(mesh.nodes)[:, 0] > 0 if doc.component.dimension == "axisymmetric" else np.ones(len(mesh.nodes), bool)
    out = {}
    for tag in p[KEY]:
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int))
        out[tag] = set(nodes[off[nodes]].tolist())
    return out


def _flag_jumps(doc, held, p, path, values):
    """``W-POTENTIAL-JUMP`` where two names share a part of ``held`` {name: set} and differ at any instant; ``values`` is
    ``{name: (S,) volts}``, or phasors, compared at the instant of their largest difference. The admittance matrix holds
    its conductors 1 V apart whatever potentials are written, so there every pair that meets is named, but two grounds."""
    names = list(held)
    pairs = [(a, b) for k, b in enumerate(names) for a in names[:k] if not held[a].isdisjoint(held[b])]
    for a, b in pairs:
        j = int(np.argmax(np.abs(values[a] - values[b])))
        turn = cmath.exp(-1j * cmath.phase(complex(values[a][j] - values[b][j])))
        volts = {n: float((complex(values[n][j]) * turn).real) if np.iscomplexobj(values[n]) else float(values[n][j])
                 for n in (a, b)}
        common.warn_potential_jump(doc, f"{path}.{KEY}", common.meeting_potentials(
            {n: (held[n], volts[n]) for n in (a, b)}), volts, "charge",
            "their charges and currents, the loss and the largest field")
    ground = (p.get(MATRIX) or {}).get("ground")
    apart = [(a, b) for a, b in pairs if ground and not {a, b} <= set(ground)]
    if apart:
        harmonic.warn(doc, "W-POTENTIAL-JUMP", f"{path}.{MATRIX}", (
            "these conductors meet with no gap between them: " + ", ".join(f"{a!r} and {b!r}" for a, b in apart)
            + ". The matrix holds them 1 V apart, and the current near their common edge grows without bound as the elements "
              "shrink, so their admittances are values of this mesh, not of the problem. Leave a gap between them, or put "
              "both in the ground"))


def _region_extents(x, cells, mesh, axisymmetric=False):
    """``({region: shortest side}, longest side)`` of the bounding boxes in metres; a body of revolution that reaches the
    axis is as wide as its diameter."""
    regions = np.asarray(mesh.regions)

    def sides(points):
        low, high = points.min(axis=0), points.max(axis=0)
        out = high - low
        if axisymmetric and low[0] == 0:
            out[0] = 2.0 * high[0]
        return out
    whole = max(2.0 * x[:, 0].max(), np.ptp(x[:, 1])) if axisymmetric else np.ptp(x, axis=0).max()
    return {name: float(min(sides(x[np.unique(cells[regions == i])])))
            for i, name in enumerate(mesh.region_names) if np.any(regions == i)}, float(whole)


def _permeability(doc, region_materials) -> dict:
    """``{region: relative permeability}`` for W-QUASISTATIC, which is all that reads it: the largest of several values, 1 for
    a material model."""
    return {r: 1.0 if isinstance(v, dict) else float(np.max(np.abs(np.real(np.asarray(v))))) for r, v in
            common.region_table(doc, region_materials, "relative_permeability", 1.0).items()}


def missing_reactance(x, cells, held, axisymmetric, permeability=1.0):
    """The function ``J (M, 2) -> int mu_r |H|^2 dV`` of the magnetic field that the solved currents make in the plane (per metre
    of depth; in a revolution, of the whole of it).

    The total current density has no divergence, so its stream function is that field: ``J = curl H`` in a plane, and
    ``J = curl (I / 2 pi r)`` with I the current through the circle of radius r in a revolution. It is found by least
    squares on the P1 mesh, up to one constant per connected part. In a revolution I is 0 on the axis. Without an axis the
    field is 0 outside one of the insulated sides; of those the one of the smallest energy is taken. ``held`` are the
    conductors' nodes."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    from galerkin.kernels import splu
    p, n = x[cells], len(x)
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    edge = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)
    grad, area = np.stack([edge[..., 1], -edge[..., 0]], axis=2) / area2[:, None, None], np.abs(area2) / 2.0
    radius = 2.0 * np.pi * p[..., 0].mean(axis=1) if axisymmetric else np.ones(len(cells))
    rows, columns = np.repeat(cells, 3, axis=1).ravel(), np.tile(cells, 3).ravel()
    stiffness = sp.csc_matrix(((np.einsum("tad,tbd->tab", grad, grad) * area[:, None, None]).ravel(), (rows, columns)), (n, n))
    parts, label = connected_components(stiffness, directed=False)
    free = np.setdiff1d(np.arange(n), [np.flatnonzero(label == k)[0] for k in range(parts)])
    factor = splu(stiffness[free][:, free])
    sides = np.sort(np.concatenate([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]), axis=1)
    sides, times = np.unique(sides, axis=0, return_counts=True)
    outer = sides[times == 1]
    on_axis = np.flatnonzero(x[:, 0] == 0) if axisymmetric else np.zeros(0, dtype=int)
    insulated = np.unique(outer[~np.isin(outer, held).all(axis=1)])
    part_of, weight = label[cells[:, 0]], permeability * area / radius
    local = weight[:, None, None] * (np.ones((3, 3)) + np.eye(3)) / 12.0        # the P1 mass matrix of each triangle

    def energy(current_density):
        turned = np.stack([current_density[:, 1], -current_density[:, 0]], axis=1) * radius[:, None]       # grad I, or -grad H
        load = np.zeros(n, dtype=complex)
        np.add.at(load, cells, np.einsum("tad,td->ta", grad, turned) * area[:, None])
        h = np.zeros(n, dtype=complex)
        h[free] = factor.solve(load[free].real) + 1j * factor.solve(load[free].imag)
        total = 0.0
        for k in range(parts):
            mine = part_of == k
            v, m = h[cells[mine]], local[mine]
            square = float(np.einsum("ta,tab,tb->", v.real, m, v.real) + np.einsum("ta,tab,tb->", v.imag, m, v.imag))
            mean, size = np.einsum("tab,tb->", m, v), float(m.sum())
            nodes = on_axis[label[on_axis] == k]
            nodes = nodes if len(nodes) else insulated[label[insulated] == k]
            zero = h[nodes] if len(nodes) else np.array([mean / size])
            zero = zero[np.argmin(np.abs(zero - mean / size))]
            total += square - 2.0 * float(zero.real * mean.real + zero.imag * mean.imag) + float(np.abs(zero) ** 2) * size
        return total
    return energy


def quasistatic_findings(tables, extents, longest, frequency, loss, apparent, inductance=True):
    """``{region: reason}`` of the sizes at which what this model leaves out matters at ``frequency``; without
    ``inductance`` the second of the three below is left to the caller, who has a better estimate over the limit.

    ``tables`` may hold ``relative_permeability`` (default 1). The loss of a complex permittivity conducts too: sigma is
    ``sigma + omega eps''``. A conducting region (sigma above omega eps) with its shortest side w over its skin depth delta: its loss and current
    distribution are wrong (at w = delta by 0.1 to 0.6 %, growing as the fourth power). One whose missing reactance,
    estimated as (w/2 delta)^2 (1/4 + ln(2 L/w)) times its resistance, is over ``IMPEDANCE_PART`` of the terminals'
    impedance: ``loss`` is the region's and ``apparent`` the terminals' |S|. Any other region with the model's longest side L
    over ``WAVELENGTH_PART`` of the wavelength in it."""
    from scipy.constants import c, epsilon_0
    out, omega = {}, 2.0 * math.pi * frequency
    for region, w in extents.items():
        eps, sigma = complex(tables["relative_permittivity"][region]), tables["electrical_conductivity"][region]
        mu, sigma = tables.get("relative_permeability", {}).get(region, 1.0), sigma + omega * epsilon_0 * eps.imag
        if sigma > omega * epsilon_0 * eps.real:
            depth = harmonic.skin_depth(frequency, sigma, mu)
            if w > depth:
                out[region] = (f"its shortest side, {w:.4g} m, is {w / depth:.3g} skin depths ({depth:.4g} m): its loss and "
                               "current distribution are those without the skin effect")
                continue
            part = (w / (2.0 * depth)) ** 2 * (0.25 + math.log(2.0 * longest / w)) * loss[region] / apparent \
                if apparent > 0 else 0.0
            if inductance and part > IMPEDANCE_PART:
                out[region] = (f"the inductance of a current through it, which is left out, is about {100 * part:.2g} % of "
                               "the impedance between the conductors")
        else:
            wavelength = c / (frequency * math.sqrt(eps.real * mu))
            if longest > WAVELENGTH_PART * wavelength:
                out[region] = (f"the model's longest side, {longest:.4g} m, is {longest / wavelength:.3g} wavelengths in it "
                               f"({wavelength:.4g} m): the field is no longer the same phase everywhere")
    return out


def _parallel(admittance, frequency):
    """``(G, C)`` of ``Y = G - i omega C``, without a zero of negative sign."""
    return admittance.real + 0.0, (1j * admittance).real / (2 * np.pi * frequency) + 0.0


def run(doc, verbose=True):
    doc.validate()
    _name, p, path = common.entry(doc)
    kind = p["type"]
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_after_meshing(p, path, mesh)
    kwargs, taken = solver_arguments(doc, mesh, region_materials)
    _refuse_after_meshing(p, path, mesh, kwargs["conductors"])
    _size_guard(doc, p, path, len(mesh.nodes), len(mesh.triangles), 2)
    from galerkin import electroquasistatic as engine
    solve, args = (_solve_transient, (engine.solve_transient_electroquasistatic, TransientElectroquasistatic2DRunResult)) \
        if in_time(kind) else (_solve_harmonic, (engine.solve_harmonic_electroquasistatic, engine.admittance_matrix,
                                                 HarmonicElectroquasistatic2DRunResult))
    start = clock.perf_counter()
    result = solve(doc, mesh, region_materials, kwargs, taken, _touching(doc, mesh, p), *args)
    result.timings = {"mesh": mesh_seconds, "solve": clock.perf_counter() - start}
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _solve_transient(doc, mesh, region_materials, kwargs, taken, touching, solve, result_class):
    _name, p, path = common.entry(doc)
    steps = _contact_currents.Steps(mesh, kwargs)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solved = solve(mesh, **kwargs, on_step=steps.watch)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    for w in caught:
        if issubclass(w.category, RuntimeWarning) and "reverse the sign" in str(w.message):
            _warn_reversal(doc, kwargs, str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    t = kwargs["time"]
    values = {n: np.array([v(s) if callable(v) else v for s in t], dtype=float)
              for n, (_ids, v) in kwargs["conductors"].items()}
    _flag_jumps(doc, touching, p, path, values)
    result = result_class(doc, mesh, region_materials, kwargs, taken, solved, {}, [], values)
    result.metal_start = _metal_start(result)
    _warn_metal_start(doc, result)
    result.time_error, result.time_check = _time_error(result, solve)
    if result.time_error is not None and result.time_error > TIME_ERROR:
        harmonic.warn(doc, "W-CHARGE-TIME-STEP", "study.time", (
            f"with every step halved a charge or a conduction current differs by so much that its largest error is about "
            f"{_percent(min(result.time_error, 1.0))} of its largest value: the steps are too long for {kwargs['time_integration']!r} "
            f"where the charge changes fast. Try steps {_step_divisor(result)} times shorter there, and see "
            "that this warning goes" + (
                "; or take 'sdirk2', which is of second order" if kwargs["time_integration"] == "backward_euler" else "")))
    _flag_field(doc, result, transient_mesh_errors)
    steps.flag(doc, t)
    return result


#: a region that relaxes in less than this part of the first step is metal for the steps: above it sdirk2 warns of a reversal
METAL_RELAXATION = 1e-3
#: a current that carries less than this part of the largest charge in a step is the rounding of a metal's
ROUNDING_CURRENT = 1e-9
#: its loss at the first instant is named above this part of the largest later loss of the model
METAL_LOSS = 0.05
#: a scheme divides what a metal still carries by at least step / (RESIDUE x its relaxation time) a step
RESIDUE = 10.0


def _metal_start(result) -> tuple:
    """``([regions], {conductor: index})``: metal whose charge has not moved yet at the first instant, so that the loss and every conduction
    current mean nothing there, and the conductors that touch it, whose conduction current is what the metal still carries until ``index``."""
    from scipy.constants import epsilon_0
    a, t, loss = result.solver_arguments, result.time, result.region_joule_power
    if len(t) < 2:
        return [], {}
    later, first = np.max(np.sum(loss[1:], axis=1), initial=0.0), METAL_RELAXATION * (t[1] - t[0])
    regions, nodes = [], np.zeros(len(result.mesh.nodes), dtype=bool)
    for i, (name, own) in enumerate(zip(result.mesh.region_names, result._region_nodes())):
        sigma = a["electrical_conductivity"][name]
        if sigma > 0 and epsilon_0 * a["relative_permittivity"][name] / sigma < first and loss[0, i] > METAL_LOSS * later:
            regions.append(name)
            nodes[own] = True
    return regions, {n: _first_current(result, result.conductors.index(n)) for n, (ids, _v) in a["conductors"].items()
                     if regions and nodes[np.asarray(ids)].any()}


def _first_current(result, j) -> int:
    """The first index at which the conduction current of a conductor on metal is not what is left of the first instant: that part is
    below 0.2 % of the largest current from there on, or ``ROUNDING_CURRENT``. The metal's relaxation time in this body is the charge that
    it conducts in the first step, all that is on the conductor then, over the current that it begins with."""
    charge, step = result.charge[:, j], np.diff(result.time)
    largest = float(np.max(np.abs(charge))) or 1.0
    relaxation = abs(charge[1]) / max(abs(float(result.current[0, j])), 1e-300)
    carried = np.abs(result.current[1:, j]) * step / largest                     # charge a step, by the largest
    left = 2 * RESIDUE * np.cumprod(np.concatenate([[1.0], np.minimum(RESIDUE * relaxation / step[1:], 1.0)]))
    after = np.maximum.accumulate(carried[::-1])[::-1]
    fine = np.flatnonzero(left[1:] <= np.maximum(0.002 * after[1:], ROUNDING_CURRENT))
    return int(fine[0]) + 2 if len(fine) else len(result.time)


def _warn_metal_start(doc, result) -> None:
    regions, touched = result.metal_start
    if not regions:
        return
    until = [f"{n!r} {'at index 1' if first == 2 else f'up to index {first - 1}'}" for n, first in touched.items()]
    current = f", and nor does that of {', '.join(until)}" if touched else ""
    harmonic.warn(doc, "W-METAL-START", "study.time", (
        f"region {', '.join(map(repr, regions))} is metal for these steps: its charge moves in far less than the first one, and has not moved "
        f"yet at the first instant. The loss ({float(result.joule_power[0]):.3g} W{'' if result.totals else '/m'}) and the conduction currents at "
        f"index 0 mean nothing{current}; the charge and the energy at index 0 are those with an insulator in its place. Read them later on. "
        "From index 1 on the charge of the conductors is right, and its difference over a step gives the total current. A voltage that starts from 0 V avoids this"))


def _step_divisor(result) -> int:
    """How many times shorter steps should bring the time error to ``TIME_AIM``, by the scheme's order."""
    return math.ceil((result.time_error / TIME_AIM) ** (1.0 / ORDERS[result.solver_arguments["time_integration"]]))


def _time_error(result, solve):
    """``(the estimated largest error of the charges and conduction currents over their largest values, how it was found)``.

    Every step is halved and the run repeated; a scheme of order p leaves 2^p/(2^p - 1) of the difference as the error. Nothing
    is repeated when no step changes any of them by more than ``QUIET_CHANGE``."""
    kwargs, t = result.solver_arguments, result.time

    def judged(r):
        signed = [column for pair in r.interface_charge_by_sign.values() for column in pair]
        current = np.array(r.current)
        if result.metal_start[0]:                               # without the instants of W-METAL-START
            for columns, first in ((slice(None), 1), *((result.conductors.index(n), k) for n, k in result.metal_start[1].items())):
                keep = int(np.searchsorted(r.time, t[min(first, len(t) - 1)]))
                current[:keep, columns] = current[keep, columns]
                if first >= len(t):                             # nothing but what the metal carries
                    current[:, columns] = 0.0
        return np.concatenate([r.charge, current, *[c[:, None] for c in signed]], axis=1)
    mine = judged(result)
    largest, n = np.max(np.abs(mine), axis=0), len(result.conductors)
    current = (np.arange(len(largest)) >= n) & (np.arange(len(largest)) < 2 * n)
    step = np.diff(t, prepend=2 * t[0] - t[min(1, len(t) - 1)])
    carried = np.ones(len(largest), dtype=bool)
    carried[n:2 * n] = np.any(np.abs(mine[:, n:2 * n]) * step[:, None] > ROUNDING_CURRENT * np.max(np.abs(result.charge)), axis=0)

    def counted(size):
        """Charges and currents are judged apart: one that is small against the largest of its kind is not judged."""
        return carried & (size > SMALL * np.where(current, np.max(size[current], initial=0.0), np.max(size[~current], initial=0.0)))
    counts = counted(largest)
    if not counts.any():
        return 0.0, "nothing moves"
    if np.max(np.abs(np.diff(mine[:, counts], axis=0)) / largest[counts]) <= QUIET_CHANGE[kwargs["time_integration"]]:
        return None, "not repeated: no step changes a charge or a current much"
    fine = np.empty(2 * len(t) - 1)
    fine[::2], fine[1::2] = t, 0.5 * (t[1:] + t[:-1])
    size = result.node_coordinates.shape
    if 8 * len(fine) * (2 * size[0] + size[1] * len(result.cells)) > MAXIMUM_BYTES:
        return None, "not checked: the run with half the steps would hold too much"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            halved = judged(replace(result, solved=solve(result.mesh, **{**kwargs, "time": fine})))[::2]
        except SOLVE_FAILED as exc:                             # the result stands; its check does not
            not_checked(result.doc, "study.time", "the error of the time steps", exc)
            return None, f"not checked: the run with half the steps was refused: {exc}"
    order = ORDERS[kwargs["time_integration"]]
    # a sign of an interface's charge may show in one of the two runs alone
    largest = np.maximum(largest, np.max(np.abs(halved), axis=0))
    counts = counted(largest)
    difference = np.max(np.abs(mine - halved)[:, counts] / largest[counts])
    return float(difference) * 2 ** order / (2 ** order - 1), "from a run with every step halved"


def _flag_field(doc, result, estimate):
    """``W-FIELD-RESOLUTION`` for the ``estimate`` of ``_electroquasistatic_errors``; keeps the largest in ``result``."""
    try:
        found = estimate(result)
    except SOLVE_FAILED as exc:                                 # refused, singular, no memory: the result stands, its check does not
        result.field_error_of = f"not estimated: {type(exc).__name__}: {exc}"
        not_checked(doc, "mesh.element_size", "the error that the mesh leaves in the field", exc)
        return
    result.field_error, result.field_error_of, region, share = max(found.values(), default=(0.0, None, None, 0.0))
    over = [f"{what} {_about(part)}" for part, what, *_where in sorted(found.values(), reverse=True) if part > FIELD_ERROR]
    if over:
        size = float(doc.si["mesh"]["element_size"])
        times = (result.field_error / FIELD_AIM) ** (1.0 / FIELD_ORDER)
        nodes = len(result.node_coordinates) * times ** result.node_coordinates.shape[1]
        own, path = _own_sizes(doc, region if share > 0.5 else None)
        # a shape keeps its own size whatever mesh.element_size is: each has to shrink
        also = "" if not own else ", and in the same proportion " + ", ".join(
            f"{name} {_rounded_down(h / times)} m" for name, h in own[:MOST_SIZES]) + (
            f" and {len(own) - MOST_SIZES} more" if len(own) > MOST_SIZES else "")
        where = f" Region {region!r} makes {share:.0%} of the largest error." if own else ""
        where += _meeting(result)
        harmonic.warn(doc, "W-FIELD-RESOLUTION", path, (
            f"the field changes much from element to element: because of the mesh {' and '.join(over)}. An element_size of about "
            f"{_rounded_down(size / times)} m{also} (some {float(f'{nodes:.1g}'):,.0f} nodes) should bring this to about "
            f"{100 * FIELD_AIM:g} %; see that this warning goes.{where}"))


def _meeting(result) -> str:
    """What to add where two parts that the field prefers (good conductors, good dielectrics, iron) meet along an edge or at a point only
    (``contact_without_area``): smaller elements bring the error there down slowly or not at all."""
    from scipy.constants import epsilon_0

    from .contact_without_area import Contacts
    arguments, mesh = result.solver_arguments, result.mesh
    of = lambda key: np.array([arguments[key][name] for name in mesh.region_names])[np.asarray(mesh.regions)]     # noqa: E731
    if "relative_permittivity" not in arguments:
        cases = [np.asarray(result.solved.relative_permeability, dtype=float)]
    elif "electrical_conductivity" not in arguments:
        cases = [np.abs(of("relative_permittivity"))]
    else:
        steps = getattr(result, "frequency", None)
        rates = (2 * np.pi * np.ravel(steps)[[0, -1]] if steps is not None else
                 1.0 / np.array([result.time[-1] - result.time[0], np.diff(result.time).min()]))
        cases = [np.abs(of("electrical_conductivity") + 1j * rate * epsilon_0 * of("relative_permittivity")) for rate in rates]
    contacts = Contacts(mesh)
    for level in (level for case in cases for level in contacts.levels(case)):
        for keys, width, _label, mine, broken, rows in contacts.at(*level):
            one, other = mine[broken[0]], mine[broken[0] + 1]
            left, right, at = contacts.place(keys[one], width, rows[one // width], rows[other // width])
            how, share = ("along an edge or at a point", "face") if len(at) == 3 else ("at a point", "side")
            who = f"Two parts of region {left!r}" if left == right else f"The regions {left!r} and {right!r}"
            return (f" {who} meet only {how} near ({', '.join(f'{float(v):.4g}' for v in at)}) m: smaller elements bring an error from there "
                    f"down slowly or not at all. Let them overlap or share a {share} there, or leave a gap between them")
    return ""


def _own_sizes(doc, region):
    """``([(what gives an element size besides mesh.element_size, the size in m)], the key that sizes region)``."""
    (name, comp), = doc.geometry_model.components.items()
    at, out, path, finest = f"geometry.components.{name}", [], "mesh.element_size", math.inf
    given = [("the background", f"{at}.background.element_size", comp.background.get("mesh_size"), "background")]
    given += [(repr(f.name), f"{at}.features[{i}].element_size", f.mesh_size, f.region) for i, f in enumerate(comp.features)]
    for what, key, size, of in given:
        if size is not None:
            out.append((what, float(size) * 1e-12))
            if region is not None and of == region and size < finest:
                path, finest = key, size
    mesh = doc.si["mesh"]
    for where, entry in [("mesh.grading", mesh.get("grading") or {}),
                         *((f"mesh.controls[{i}]", c) for i, c in enumerate(mesh.get("controls") or []))]:
        out += [(f"{where}.{key}", float(entry[key])) for key in ("element_size", "near", "far") if key in entry]
    return out, path


def _percent(part) -> str:
    return f"{float(f'{100 * part:.2g}'):g} %"


def _about(part) -> str:
    return f"is off by about {_percent(part)}" if part < 1 else "is off by as much as its size"


def _rounded_down(value) -> str:
    """``value`` with two digits, not above it."""
    step = 10.0 ** (math.floor(math.log10(value)) - 1)
    return f"{math.floor(value / step * (1 + 1e-12)) * step:.2g}"


def _flag_sampling(doc, p, time):
    """``W-WAVEFORM-SAMPLING`` for the sine whose period holds the fewest of the longest steps, before the solve."""
    sines = {n: float(s["frequency"]) for n, s in p[KEY].items() if isinstance(s, dict) and s["waveform"] == "sine"}
    if not sines:
        return
    name = max(sines, key=sines.get)
    step = float(np.max(np.diff(time)))
    if step * sines[name] * STEPS_PER_PERIOD > 1.0 + 1e-9 and "W-WAVEFORM-SAMPLING" not in [d.code for d in doc.diagnostics]:
        harmonic.warn(doc, "W-WAVEFORM-SAMPLING", "study.time", (
            f"the longest step, {step:.4g} s, leaves {1.0 / (step * sines[name]):.3g} steps in a period of {name!r} "
            f"({sines[name]:.6g} Hz): the wave is read at the instants alone, and the charges and currents between them are "
            f"not followed. Take at least {STEPS_PER_PERIOD} steps in a period"))


def _warn_reversal(doc, kwargs, message):
    from scipy.constants import epsilon_0
    eps, sigma = kwargs["relative_permittivity"], kwargs["electrical_conductivity"]
    regions = [r for r in eps if sigma[r] > 0 and f"({epsilon_0 * eps[r] / sigma[r]:.3g} s)" in message]
    harmonic.warn(doc, "W-CHARGE-REVERSAL", "study.time",
                  f"region {', '.join(repr(r) for r in regions)}: {message}")


def _solve_harmonic(doc, mesh, region_materials, kwargs, taken, touching, solve, matrix, result_class):
    _name, p, path = common.entry(doc)
    frequencies, solved, matrices = common.frequencies(p), [], None
    names = [n for n in kwargs["conductors"] if n not in (p.get(MATRIX) or {}).get("ground", [])]
    try:
        solved = [solve(mesh, frequency=f, **kwargs) for f in frequencies]
        if MATRIX in p:
            nodes = {n: ids for n, (ids, _v) in kwargs["conductors"].items()}
            ground = np.concatenate([nodes[n] for n in p[MATRIX]["ground"]])
            matrices = np.stack([matrix(mesh, **{**kwargs, "conductors": {n: nodes[n] for n in names}}, ground=ground,
                                        frequency=f) for f in frequencies])
    except ValueError as exc:
        common.solver_refusal(exc, path)
    volts = {n: np.array([v], dtype=complex) for n, (_ids, v) in kwargs["conductors"].items()}
    _flag_jumps(doc, touching, p, path, volts)
    result = result_class(doc, mesh, region_materials, kwargs, taken, solved, {}, [],
                          {n: complex(v[0]) for n, v in volts.items()}, np.array(frequencies), matrices,
                          names if matrices is not None else [])
    result.relative_permeability = _permeability(doc, region_materials)
    _flag_field(doc, result, harmonic_mesh_errors)
    _contact_currents.flag_harmonic(doc, result)
    _flag_quasistatic(doc, result, f"{path}.frequency", lambda volts: solve(mesh, frequency=max(frequencies), **{
        **kwargs, "conductors": {n: (ids, volts[n]) for n, (ids, _v) in kwargs["conductors"].items()}}))
    return result


def _flag_quasistatic(doc, result, path, solve_top):
    """``W-QUASISTATIC`` for each region, and for the whole model, at the highest frequency at which it applies.

    The written potentials may drive little or no current through what the admittance matrix describes, so a matrix is judged
    by its own columns too: ``solve_top(volts)`` solves one, at the highest frequency, where the missing part is largest."""
    mesh, tables = result.mesh, {**result.solver_arguments, "relative_permeability": result.relative_permeability}
    extents, longest = _region_extents(result.node_coordinates, result.cells, mesh, result.axisymmetric)
    worst, failed = {}, []
    try:
        reactive = result.inductive_part()
    except SOLVE_FAILED as exc:
        failed.append(exc)

    def estimate(solved, frequency):
        """The reactive power left out, 0 where its own solve failed: the regions are judged all the same."""
        if failed:
            return 0.0
        try:
            return reactive(solved, frequency)
        except SOLVE_FAILED as exc:
            failed.append(exc)
            return 0.0

    def judge(r, k, driven=""):
        f, apparent = float(r.frequency[k]), r.apparent_power(k)
        part = estimate(r.solved[k], f) / apparent if apparent > 0 else 0.0
        found = quasistatic_findings(tables, extents, longest, f, dict(zip(mesh.region_names, r.region_joule_power[k])),
                                     apparent, inductance=part <= IMPEDANCE_PART)
        if part > IMPEDANCE_PART:
            found[None] = result.INDUCTANCE.format(100 * part)
        for region, reason in found.items():
            if f >= worst.get(region, (0.0, ""))[0]:
                worst[region] = (f, reason + driven)
    for k in range(len(result.frequency)):
        judge(result, k)
    top = float(np.max(result.frequency))
    for one in result.matrix_conductors:
        if worst.get(None, (0.0, ""))[0] == top:
            break
        volts = {n: complex(n == one) for n in result.conductors}
        try:
            alone = solve_top(volts)
        except SOLVE_FAILED as exc:
            not_checked(doc, path, f"whether the admittance matrix holds without magnetic induction, with {one!r} alone at 1 V,", exc)
            break
        judge(replace(result, solved=[alone], voltages=volts, frequency=np.array([top])), 0,
              f" (in the admittance matrix, with {one!r} alone at 1 V)")
    if failed:
        not_checked(doc, path, "how much of the impedance the missing magnetic field would make", failed[0])
    for region, (f, reason) in worst.items():
        where = "the model" if region is None else f"region {region!r}"
        harmonic.warn(doc, "W-QUASISTATIC", path, (
            f"{where} at {f:.6g} Hz: {reason}. This model has no magnetic induction; use an eddy-current or a full-wave kind, "
            "or a lower frequency"))


# ----------------------------------------------------------------------------- results

@dataclass
class _Electroquasistatic2DRunResult:
    """What both results share: ``solved`` is galerkin's result (one per frequency in a list, when harmonic)."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    corner_nodes_taken_from: dict
    solved: object
    timings: dict
    log: list
    #: {conductor: volts}: (S,) at the study's times, or a complex peak phasor
    voltages: dict

    kind = ""
    #: the largest estimated relative error that the mesh leaves in a charge, a current, a loss or an admittance, and of which
    field_error, field_error_of = None, None
    #: the element's name in arrays and summaries, singular and plural
    CELL = ("triangle", "triangles")

    @property
    def axisymmetric(self) -> bool:
        return self.solver_arguments.get("coordinate_system") == "axisymmetric"

    @property
    def totals(self) -> bool:
        """Whether integrated values are totals; else they are per metre of depth."""
        return self.axisymmetric

    @property
    def cells(self) -> np.ndarray:
        """(M, 3) the corners of the triangles."""
        return np.asarray(self.mesh.triangles)

    @property
    def conductors(self) -> list:
        """The conductors in document order: the columns of the per-conductor arrays."""
        return list(self.solver_arguments["conductors"])

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.kind]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.kind, self.axisymmetric]

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    def _q(self, name) -> str:
        """The name of an integrated quantity: a total, or per metre of depth."""
        return name if self.totals else f"{name}_per_depth"

    def _measure(self) -> np.ndarray:
        """(M,) the triangles' areas, times 2 pi r at the centroid in a revolution."""
        area = np.asarray(self.mesh.areas(), dtype=float)
        return area * 2 * np.pi * self.node_coordinates[self.mesh.triangles, 0].mean(axis=1) if self.axisymmetric else area

    def _region_sum(self, density) -> np.ndarray:
        """(..., R) the integral of (..., M) triangle values over each region."""
        regions, weighted = np.asarray(self.mesh.regions), np.asarray(density) * self._measure()
        return np.stack([weighted[..., regions == i].sum(axis=-1) for i in range(len(self.mesh.region_names))], axis=-1)

    def _region_nodes(self) -> list:
        t, regions = self.cells, np.asarray(self.mesh.regions)
        return [np.unique(t[regions == i]) for i in range(len(self.mesh.region_names))]

    def _mesh_arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates, self.CELL[1]: np.asarray(self.cells, dtype=np.int64),
                f"{self.CELL[0]}_regions": np.asarray(self.mesh.regions, dtype=np.int64)}

    def _specs(self, extra) -> dict:
        """The field specs of ``extra`` {array: (quantity, location, components, series axis)} after the mesh's."""
        comps = ["r", "z"] if self.axisymmetric else ["x", "y", "z"][:self.node_coordinates.shape[1]]
        cell, cells = self.CELL
        shapes = {k: list(v.shape) for k, v in self.arrays().items()}
        rows = {"node_coordinates": ("node_coordinates", "nodes", comps, None),
                cells: (None, f"{cell}_connectivity", None, None),
                f"{cell}_regions": (None, cells, None, None), **extra}
        out = {}
        for key, (quantity, location, components, axis) in rows.items():
            out[key] = {"quantity": quantity, "location": location, "shape": shapes[key]}
            if components is not None:
                out[key]["components"] = comps if components == "axes" else components
            if axis is not None:
                out[key]["time_axis"] = axis
        return out

    def _boundary_tags(self) -> list:
        return sorted(self.mesh.boundary_edges)

    def _head(self) -> dict:
        doc = self.doc
        name, _p, _path = common.entry(doc)
        regions = np.asarray(self.mesh.regions)
        return {"name": doc.si["name"], "physics_name": name, "physics_type": self.kind,
                **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                          timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                **results_common.field_maps(self.field_specs()),
                "coordinate_system": "axisymmetric" if self.axisymmetric else "cartesian",
                "region_names": list(self.mesh.region_names),
                "mesh": {"nodes": len(self.mesh.nodes), self.CELL[1]: len(self.cells),
                         "boundary_tags": self._boundary_tags()},
                "corner_nodes_taken_from": self.corner_nodes_taken_from,
                "estimated_mesh_error": self.field_error, "estimated_mesh_error_of": self.field_error_of,
                "other_boundaries": "insulated (no current crosses them)", "limits": LIMIT_NOTE,
                f"region_{self.CELL[1]}": {r: int(np.sum(regions == i)) for i, r in enumerate(self.mesh.region_names)}}

    def _amount(self, value, name) -> dict:
        """``{name: ..}`` of an integrated value, with its total for the component's depth when there is one."""
        from .thermal_regions import depth_03
        out = {self._q(name): results_common.value_object(value, self._q(name))}
        if not self.totals:
            results_common.add_depth_totals(out, depth_03(self.doc))
        return out

    def save(self, outdir) -> Path:
        """``summary.json``, ``model.json``, ``log.txt`` and ``fields.npz`` in a folder without earlier results."""
        return harmonic.save(self, self.kind, outdir)


@dataclass
class TransientElectroquasistatic2DRunResult(_Electroquasistatic2DRunResult):
    """An em.transient_electroquasistatic2d result in SI; index 0 is the state just after the potentials act. Planar
    charges, currents, powers and energies are per metre of depth."""

    kind = TRANSIENT
    #: the estimated error of the time steps, or None, and how it was found (``_time_error``)
    time_error, time_check = None, ""
    #: ``_metal_start``
    metal_start = ((), {})

    @property
    def time(self) -> np.ndarray:
        return np.asarray(self.solved.time)

    def _solved(self, name):
        return getattr(self.solved, self._q(name))

    def _columns(self, name) -> np.ndarray:
        values = self._solved(name)
        return np.stack([np.asarray(values[n]) for n in self.conductors], axis=1)

    @property
    def electric_potential(self) -> np.ndarray:
        """(S, N) V at the nodes."""
        return np.asarray(self.solved.electric_potential)

    @property
    def electric_field(self) -> np.ndarray:
        """(S, M, 2) V/m per element, or 3 in 3D."""
        return np.asarray(self.solved.electric_field)

    @property
    def free_charge(self) -> np.ndarray:
        """(S, N) C (per metre of depth: C/m) gathered at each node, zero at conductor nodes."""
        return np.asarray(self._solved("free_charge"))

    @property
    def charge(self) -> np.ndarray:
        """(S, conductors) the charge each has delivered since before the first time."""
        return self._columns("charge")

    @property
    def current(self) -> np.ndarray:
        """(S, conductors) the conduction current each feeds into the body, without the displacement current."""
        return self._columns("current")

    @property
    def joule_power(self) -> np.ndarray:
        return np.asarray(self._solved("joule_power"))

    @property
    def stored_energy(self) -> np.ndarray:
        return np.asarray(self._solved("stored_energy"))

    @property
    def region_joule_power(self) -> np.ndarray:
        """(S, regions) the loss in each region."""
        sigma = np.array([self.solver_arguments["electrical_conductivity"][r]
                          for r in self.mesh.region_names])[np.asarray(self.mesh.regions)]
        return self._region_sum(sigma * np.sum(self.electric_field ** 2, axis=2))

    @property
    def region_electric_potential_range(self) -> tuple:
        """((S, regions) smallest, (S, regions) largest) potential; the same in a conductor without a current."""
        nodes, v = self._region_nodes(), self.electric_potential
        return (np.stack([v[:, n].min(axis=1) for n in nodes], axis=1),
                np.stack([v[:, n].max(axis=1) for n in nodes], axis=1))

    def _interface_nodes(self) -> dict:
        """{(regions that meet, in the mesh's order): their common nodes}, without the conductors' nodes."""
        member = np.zeros((len(self.mesh.nodes), len(self.mesh.region_names)), dtype=bool)
        for i, nodes in enumerate(self._region_nodes()):
            member[nodes, i] = True
        held = np.concatenate([ids for ids, _v in self.solver_arguments["conductors"].values()])
        shared = np.setdiff1d(np.flatnonzero(member.sum(axis=1) > 1), held)
        out = {}
        for row in np.unique(member[shared], axis=0)[::-1]:
            nodes = shared[np.all(member[shared] == row, axis=1)]
            out[tuple(r for r, there in zip(self.mesh.region_names, row) if there)] = nodes
        return out

    @property
    def interface_charge(self) -> dict:
        """{(regions that meet, in the mesh's order): (S,) free charge on their common nodes}, conductors' nodes left out:
        with uncharged starts all free charge gathers there. It adds up over the whole interface, so the opposite charges on
        two faces of a body cancel in it: see ``interface_charge_by_sign``."""
        q = self.free_charge
        return {names: q[:, nodes].sum(axis=1) for names, nodes in self._interface_nodes().items()}

    @property
    def interface_charge_by_sign(self) -> dict:
        """{regions: ((S,) the sum over the nodes with a positive charge, (S,) over those with a negative one)}."""
        q = self.free_charge
        return {names: (np.maximum(q[:, nodes], 0.0).sum(axis=1), np.minimum(q[:, nodes], 0.0).sum(axis=1))
                for names, nodes in self._interface_nodes().items()}

    def arrays(self) -> dict:
        low, high = self.region_electric_potential_range
        interfaces, signs = self.interface_charge, self.interface_charge_by_sign.values()
        q = self._q

        def stacked(columns):
            columns = list(columns)
            return np.stack(columns, axis=1) if columns else np.zeros((len(self.time), 0))
        return {**self._mesh_arrays(), "time": self.time, "electric_potential": self.electric_potential,
                "electric_field": self.electric_field, q("free_charge"): self.free_charge, q("charge"): self.charge,
                q("current"): self.current, q("joule_power"): self.joule_power, q("stored_energy"): self.stored_energy,
                q("region_joule_power"): self.region_joule_power, "minimum_electric_potential": low,
                "maximum_electric_potential": high,
                q("interface_free_charge"): stacked(interfaces.values()),
                q("interface_positive_free_charge"): stacked(plus for plus, _minus in signs),
                q("interface_negative_free_charge"): stacked(minus for _plus, minus in signs)}

    def field_specs(self) -> dict:
        q, regions = self._q, list(self.mesh.region_names)
        interfaces = [" | ".join(names) for names in self._interface_nodes()]
        return self._specs({
            "time": ("time", "times", None, None),
            "electric_potential": ("electric_potential", "times_nodes", None, "time"),
            "electric_field": ("electric_field", f"times_{self.CELL[1]}", "axes", "time"),
            q("free_charge"): (q("free_charge"), "times_nodes", None, "time"),
            q("charge"): (q("charge"), "times_conductors", self.conductors, "time"),
            q("current"): (q("current"), "times_conductors", self.conductors, "time"),
            q("joule_power"): (q("joule_power"), "times", None, "time"),
            q("stored_energy"): (q("stored_energy"), "times", None, "time"),
            q("region_joule_power"): (q("region_joule_power"), "times_regions", regions, "time"),
            "minimum_electric_potential": ("minimum_electric_potential", "times_regions", regions, "time"),
            "maximum_electric_potential": ("maximum_electric_potential", "times_regions", regions, "time"),
            **{q(name): (q(name), "times_interfaces", interfaces, "time") for name in (
                "interface_free_charge", "interface_positive_free_charge", "interface_negative_free_charge")}})

    def result_lines(self) -> list:
        unit = "C" if self.totals else "C/m"
        return [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.cells)} {self.CELL[1]} (P1); {len(self.time) - 1} steps "
                f"to {self.time[-1]:.6g} s ({self.solver_arguments['time_integration']})",
                "charge delivered at the end: " + ", ".join(
                    f"{n} {self.charge[-1, j]:.8g} {unit}" for j, n in enumerate(self.conductors)),
                *(f"free charge on {' | '.join(names)}: {plus[-1]:.8g} and {minus[-1]:.8g} {unit}"
                  for names, (plus, minus) in self.interface_charge_by_sign.items())]

    def summary(self) -> dict:
        vo = results_common.value_object
        low, high = self.region_electric_potential_range
        loss, end, signs = self.region_joule_power, {}, self.interface_charge_by_sign
        for j, n in enumerate(self.conductors):
            ids, _v = self.solver_arguments["conductors"][n]
            end[n] = {"nodes": int(len(ids)), "electric_potential_at_end": vo(self.voltages[n][-1], "electric_potential"),
                      **{f"{k}_at_start": v for k, v in self._amount(self.charge[0, j], "charge").items()},
                      **{f"{k}_at_end": v for k, v in self._amount(self.charge[-1, j], "charge").items()},
                      **{f"{k}_at_end": v for k, v in self._amount(self.current[-1, j], "current").items()}}
        out = {**self._head(), "time_integration": self.solver_arguments["time_integration"],
               "steps": len(self.time) - 1,
               "estimated_time_error": self.time_error, "time_error_check": self.time_check, "start": "uncharged; index 0 is the state just after the potentials act",
               "current_meaning": CURRENT_NOTE, "conductors": end,
               "regions": {r: {"material": self.region_materials[r],
                               "minimum_electric_potential_at_end": vo(low[-1, i], "electric_potential"),
                               "maximum_electric_potential_at_end": vo(high[-1, i], "electric_potential"),
                               **{f"{k}_at_end": v for k, v in self._amount(loss[-1, i], "joule_power").items()}}
                           for i, r in enumerate(self.mesh.region_names)},
               "interfaces": [{"regions": list(names),
                               **{f"{k}_at_end": v for k, v in self._amount(q[-1], "free_charge").items()},
                               **{f"positive_{k}_at_end": v
                                  for k, v in self._amount(signs[names][0][-1], "free_charge").items()},
                               **{f"negative_{k}_at_end": v
                                  for k, v in self._amount(signs[names][1][-1], "free_charge").items()}}
                              for names, q in self.interface_charge.items()],
               **{f"{k}_at_end": v for k, v in self._amount(self.joule_power[-1], "joule_power").items()},
               **{f"{k}_at_end": v for k, v in self._amount(self.stored_energy[-1], "stored_energy").items()},
               "save_fields": self.doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out


@dataclass
class HarmonicElectroquasistatic2DRunResult(_Electroquasistatic2DRunResult):
    """An em.electroquasistatic2d result in SI: complex peak phasors under exp(-i omega t), the frequency first in every
    array but the mesh. Planar currents, losses and admittances are per metre of depth."""
    frequency: np.ndarray
    #: (F, K, K) the admittance of ``matrix_conductors`` against the ground names, or None
    admittance: np.ndarray | None
    matrix_conductors: list
    #: {region: value}, read for W-QUASISTATIC alone
    relative_permeability: dict = field(default_factory=dict)

    kind = HARMONIC
    #: what W-QUASISTATIC says of ``inductive_part``, in per cent
    INDUCTANCE = ("the inductance of its currents, which is left out, makes a reactance of about {:.2g} % of the impedance "
                  "between the conductors")

    def apparent_power(self, k) -> float:
        """|S| of the terminals at frequency k, W (planar: W/m)."""
        return abs(0.5 * np.vdot(self.current[k], [self.voltages[n] for n in self.conductors]))

    def inductive_part(self):
        """``(solved, frequency) ->`` the reactive power of the magnetic field of a solution's currents, to compare with the
        terminals' |S| (``missing_reactance``)."""
        from scipy.constants import mu_0
        held = np.concatenate([ids for ids, _v in self.solver_arguments["conductors"].values()])
        mu = np.array([self.relative_permeability.get(r, 1.0) for r in self.mesh.region_names])[np.asarray(self.mesh.regions)]
        energy = missing_reactance(self.node_coordinates, self.cells, held, self.axisymmetric, mu)
        return lambda solved, frequency: np.pi * frequency * mu_0 * energy(np.asarray(solved.current_density))

    def _fields(self, name) -> np.ndarray:
        return np.stack([np.asarray(getattr(s, name)) for s in self.solved])

    @property
    def electric_potential(self) -> np.ndarray:
        """(F, N) V, complex."""
        return self._fields("electric_potential")

    @property
    def electric_field(self) -> np.ndarray:
        """(F, M, 2) V/m, complex."""
        return self._fields("electric_field")

    @property
    def current_density(self) -> np.ndarray:
        """(F, M, 2) A/m^2, complex: conduction and displacement."""
        return self._fields("current_density")

    @property
    def current(self) -> np.ndarray:
        """(F, conductors) the total current each feeds into the body, complex."""
        return np.array([[getattr(s, self._q("current"))[n] for n in self.conductors] for s in self.solved])

    @property
    def joule_power(self) -> np.ndarray:
        """(F,) the time-averaged loss."""
        return np.array([getattr(s, self._q("joule_power")) for s in self.solved])

    @property
    def region_joule_power(self) -> np.ndarray:
        """(F, regions) the time-averaged loss in each region."""
        from scipy.constants import epsilon_0
        regions, names = np.asarray(self.mesh.regions), self.mesh.region_names
        sigma = np.array([self.solver_arguments["electrical_conductivity"][r] for r in names])
        lossy = np.array([np.imag(self.solver_arguments["relative_permittivity"][r]) for r in names]) * epsilon_0
        total = sigma + 2 * np.pi * self.frequency[:, None] * lossy
        return self._region_sum(0.5 * total[:, regions] * np.sum(np.abs(self.electric_field) ** 2, axis=2))

    @property
    def region_electric_potential(self) -> np.ndarray:
        """(F, regions) the mean of each region's nodal potentials, complex: a floating conductor's potential."""
        return np.stack([self.electric_potential[:, n].mean(axis=1) for n in self._region_nodes()], axis=1)

    @property
    def region_electric_potential_deviation(self) -> np.ndarray:
        """(F, regions) the largest distance of a region's potential from its mean, V."""
        mean = self.region_electric_potential
        return np.stack([np.abs(self.electric_potential[:, n] - mean[:, [i]]).max(axis=1)
                         for i, n in enumerate(self._region_nodes())], axis=1)

    @property
    def terminals(self) -> dict:
        """``{potential: [the conductors held at it]}``, in the order of the document. Potentials that differ by rounding are one."""
        out, near = {}, 1e-12 * max(abs(v) for v in self.voltages.values())
        for n in self.conductors:
            same = next((v for v in out if abs(v - self.voltages[n]) <= near), self.voltages[n])
            out.setdefault(same, []).append(n)
        return out

    @property
    def two_terminal(self) -> dict | None:
        """The admittance between two conductors at different potentials and its parallel equivalent, per frequency:
        ``admittance`` (F,), ``conductance``, ``capacitance``, ``loss_tangent``. Conductors at one potential count as one.
        None with any other number of potentials."""
        terminals = self.terminals
        if len(terminals) != 2:
            return None
        (first, names), (second, _others) = terminals.items()
        y = self.current[:, [self.conductors.index(n) for n in names]].sum(axis=1) / (first - second)
        conductance, capacitance = _parallel(y, self.frequency)
        return {"admittance": y, "conductance": conductance, "capacitance": capacitance,
                "loss_tangent": conductance / (2 * np.pi * self.frequency * capacitance) + 0.0}

    @property
    def conductance_capacitance(self) -> tuple | None:
        """((F, K, K) conductance, (F, K, K) capacitance) matrices of ``Y = G - i omega C``, or None."""
        return None if self.admittance is None else _parallel(self.admittance, self.frequency[:, None, None])

    def arrays(self) -> dict:
        q = self._q
        out = {**self._mesh_arrays(), "frequency": self.frequency, "electric_potential": self.electric_potential,
               "electric_field": self.electric_field, "current_density": self.current_density, q("current"): self.current,
               q("joule_power"): self.joule_power, q("region_joule_power"): self.region_joule_power}
        if self.admittance is not None:
            out[q("admittance")] = self.admittance
        return out

    def field_specs(self) -> dict:
        q, regions = self._q, list(self.mesh.region_names)
        extra = {"frequency": ("frequency", "frequencies", None, None),
                 "electric_potential": ("electric_potential", "frequencies_nodes", None, None),
                 "electric_field": ("electric_field", f"frequencies_{self.CELL[1]}", "axes", None),
                 "current_density": ("current_density", f"frequencies_{self.CELL[1]}", "axes", None),
                 q("current"): (q("current"), "frequencies_conductors", self.conductors, None),
                 q("joule_power"): (q("joule_power"), "frequencies", None, None),
                 q("region_joule_power"): (q("region_joule_power"), "frequencies_regions", regions, None)}
        if self.admittance is not None:
            extra[q("admittance")] = (q("admittance"), "frequencies_conductors_conductors", self.matrix_conductors, None)
        return self._specs(extra)

    def result_lines(self) -> list:
        unit = "" if self.totals else "/m"
        out = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.cells)} {self.CELL[1]} (P1); {len(self.frequency)} "
               "frequency value(s); peak phasors, not rms, exp(-i omega t)"]
        two = self.two_terminal
        for k, f in enumerate(self.frequency):
            line = f"{f:.8g} Hz: mean loss {self.joule_power[k]:.8g} W{unit}"
            if two is not None:
                line += (f"; parallel conductance {two['conductance'][k]:.8g} S{unit}, capacitance "
                         f"{two['capacitance'][k]:.8g} F{unit}, tan d {two['loss_tangent'][k]:.6g}")
            out.append(line)
        return out

    def _two_terminal_summary(self, k):
        from .thermal_regions import depth_03
        two, vo = self.two_terminal, results_common.value_object
        depth = 1.0 if self.totals else depth_03(self.doc)
        out = {"between": [names[0] if len(names) == 1 else names for names in self.terminals.values()],
               "loss_tangent": vo(two["loss_tangent"][k], "loss_tangent")}
        if not self.totals:
            out["conductance_per_depth"] = vo(two["conductance"][k], "conductance_per_depth")
            out["capacitance_per_depth"] = vo(two["capacitance"][k], "capacitance_per_depth")
        if depth is not None:
            y = complex(two["admittance"][k]) * depth
            out["impedance"] = results_common.complex_value(1.0 / y + 0.0, "impedance")
            out["parallel_resistance"] = vo(1.0 / y.real, "resistance") if y.real != 0 else None
            out["parallel_capacitance"] = vo(two["capacitance"][k] * depth, "capacitance")
        return out

    def summary(self) -> dict:
        vo, cv = results_common.value_object, results_common.complex_value
        mean, spread, loss = (self.region_electric_potential, self.region_electric_potential_deviation,
                              self.region_joule_power)
        points = []
        for k, f in enumerate(self.frequency):
            point = {"frequency": vo(f, "frequency"), **self._amount(self.joule_power[k], "joule_power"),
                     self._q("current"):
                         {n: cv(self.current[k, j], self._q("current")) for j, n in enumerate(self.conductors)},
                     "regions": {r: {"mean_electric_potential": cv(mean[k, i], "electric_potential"),
                                     "largest_electric_potential_deviation": vo(spread[k, i], "electric_potential"),
                                     **self._amount(loss[k, i], "joule_power")}
                                 for i, r in enumerate(self.mesh.region_names)}}
            if self.two_terminal is not None:
                point["two_terminal"] = self._two_terminal_summary(k)
            points.append(point)
        out = {**self._head(), "phasors": harmonic.PHASE,
               "conductors": {n: {"nodes": int(len(self.solver_arguments["conductors"][n][0])),
                                  "electric_potential": cv(self.voltages[n], "electric_potential")}
                              for n in self.conductors},
               "region_materials": {r: self.region_materials[r] for r in self.mesh.region_names}, "frequencies": points,
               "save_fields": self.doc.si["results"]["save_fields"]}
        if self.two_terminal is None:
            count = len(self.terminals)
            out["two_terminal_note"] = (
                f"no impedance: the conductors are at {count} different potentials, and an impedance is that between two; "
                f"{MATRIX} describes more" if count > 2 else "no impedance: every conductor is at the same potential")
        if self.admittance is not None:
            conductance, capacitance = self.conductance_capacitance
            per = "" if self.totals else "/m"
            out[MATRIX] = {"conductors": self.matrix_conductors, "ground": list(common.entry(self.doc)[1][MATRIX]["ground"]),
                           "conductance": {"unit": f"S{per}", "values": conductance.tolist()},
                           "capacitance": {"unit": f"F{per}", "values": capacitance.tolist()},
                           "layout": "[frequency][i][j]: the current of conductor i for 1 V on j, the others at 0 V; "
                                     "Y = G - i omega C"}
        results_common.dumps_summary(out)
        return out


# ----------------------------------------------------------------------------- summary text

def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    kind = p["type"]
    shape = {"axisymmetric": "axisymmetric (r, z), full revolution", "3d": "3d"}.get(doc.component.dimension,
                                                                                     "planar, per depth")

    def held(tag, spec):
        at = f"{path}.{KEY}.{tag}"
        if not in_time(kind):
            return f"{tag} {harmonic.shown_phasor(doc, spec, at)}"
        if not isinstance(spec, dict):
            return f"{tag} {shown(doc, at)}"
        if spec["waveform"] == "sine":
            return f"{tag} sine {shown(doc, at + '.amplitude')} at {shown(doc, at + '.frequency')}"
        return f"{tag} table of {len(spec['time'])} points"
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {kind}, conduction and polarization on material regions ({shape}), P1",
             "  conductors: " + ", ".join(held(t, s) for t, s in p[KEY].items()) + "; no current crosses other boundaries"]
    if in_time(kind):
        t = doc.si["study"]["time"]
        lines.append(f"  {len(t) - 1} steps from {t[0]:g} s to {t[-1]:g} s ({p.get('time_integration', 'sdirk2')}), from an "
                     "uncharged body")
    else:
        lines.append(f"  frequency {shown(doc, f'{path}.frequency')}")
    lines.append(f"  element_size {shown(doc, 'mesh.element_size')}; {LIMIT_NOTE}")
    lines.append("  output: potential, E, charges, currents, loss" + (", energy per instant" if in_time(kind)
                                                                    else ", impedance per frequency"))
    return "\n".join(lines)


def _kind(name, precedence, result):
    return register(PhysicsKind(
        name=name, types=frozenset({name}), precedence=precedence,
        validate=validate, run=run, summary=summary_text, result_types=(result,), fresh_output=True,
        stage_refusal="{stage} is not a stage of " + name + "; use run(document)",
        slots=_slots(name), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))


#: the kinds this module registers; the built-in provider openphysics-fem reads them here
KIND = _kind(TRANSIENT, 108, TransientElectroquasistatic2DRunResult)
KINDS = (KIND,
         _kind(HARMONIC, 109, HarmonicElectroquasistatic2DRunResult))
