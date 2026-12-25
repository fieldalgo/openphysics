# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change3d``: melting and freezing by the enthalpy method on a ``3d`` component (format 0.3).

The geometry, the mesh routes (``meshine.extrude`` for a lone slab ``layers`` component, otherwise ``build_mesh3d``)
and the boundary selector rules are those of ``thermal.transient3d`` (``simcase.thermal3d``). Each region's material
is a phase-change record (``materials.<m>.phase_change``, the record of ``thermal.phase_change2d``) or an inert
record (``thermal_conductivity``, a constant or a temperature table, and ``volumetric_heat_capacity``); it is handed
to the engine as the 2D region form's material dict (``phase_change2d_regions.engine_material``).

The physics entry takes ``initial_temperature`` (uniform, or one value per region), ``prescribed_temperature`` per
boundary (a constant, or one value per study time), constant ``inward_heat_flux``, ``convection`` and ``radiation``
per boundary, one constant ``heat_source_density`` and ``mass`` (``"lumped"``, the default, or ``"consistent"``);
every other exterior face is insulated. The study is ``{"type": "transient", "time": ...}``.

The solve is ``galerkin.phase_change3d.solve_phase_change_heat_3d`` (P1, every study time stored). The result
(``thermal.phase_change3d-result-v1``) gives the nodal temperature, liquid fraction and enthalpy, the heat flux per
tetrahedron, the engine's nodal step rates and per-step totals, the stored heat and, per region, its latent and
sensible parts and the melted volume, the heat gained since the first time and the melted share. ``W-PHASE-INEXACT``
warns when a step took an inexact Newton direction, ``W-PHASE-BOUNDS`` passes on the engine's bound warning and
``I-PHASE-CONDUCTION-ONLY`` notes that a melt is modelled by conduction alone. Headless (Python and CLI). See docs/packages/simcase/thermal_phase_change3d.md.
"""
from __future__ import annotations

import math
import time
import warnings as _warnings

import numpy as np

from . import thermal3d, thermal3d_natural
from .diagnostics import DocumentError
from .phase_change2d import PHASE_KEYS, _agree, _plain, _validate_record, melting_range
from .phase_change2d_regions import engine_material
from .registry import PhysicsKind, register

PHYSICS = "thermal.phase_change3d"
KIND_NAME = "thermal_phase_change3d"
RESULT_FORMAT = "thermal.phase_change3d-result-v1"
FIELD_LAYOUT = "thermal-phase-change3d-p1-node-tet-regions-v1"
ENGINE = "galerkin.phase_change3d.solve_phase_change_heat_3d"
ENTRY_KEYS = frozenset({"type", "initial_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
                        "radiation", "heat_source_density", "mass", "time_step_check"})
INERT_KEYS = ("thermal_conductivity", "volumetric_heat_capacity")
#: the most study times a document takes, and the most saved values a run holds: times x (nodes + 3 x tetrahedra),
#: the nodal temperature history and the heat flux per tetrahedron (the numbers of thermal.transient3d)
MAXIMUM_TIMES = 200
MAXIMUM_VALUES = 20_000_000
NATURAL = thermal3d_natural.NATURAL
NATURAL_RADIATING = {**NATURAL, "radiation": "Radiation"}
RATES = ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "heat_storage_rate",
         "outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate")
#: array name -> (registry quantity or None (structural), location, time axis or None, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "time": ("time", "requested_times", "time", None),
    "temperature": ("temperature", "nodes", "time", None),
    "liquid_fraction": ("liquid_fraction", "nodes", "time", None),
    "volumetric_enthalpy": ("volumetric_enthalpy", "nodes", "time", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", "time", ["x", "y", "z"]),
    **{name: (name, "nodes", "time[1:]", None) for name in RATES},
    "heat_rate_imbalance": ("heat_rate_imbalance", "domain", "time[1:]", None),
    "heat_rate_magnitude": ("heat_rate_magnitude", "domain", "time[1:]", None),
    "iteration_count": ("iteration_count", "domain", "time[1:]", None),
    "linear_iterations": ("linear_iterations", "domain", "time[1:]", None),
    "inexact_directions": ("inexact_directions", "domain", "time[1:]", None),
    "stored_heat": ("stored_heat", "domain", "time", None),
    "latent_heat": ("latent_heat", "regions", "time", None),
    "sensible_heat": ("sensible_heat", "regions", "time", None),
    "melted_volume": ("melted_volume", "regions", "time", None),
}
BALANCE_EQUATION = ("heat_rate_imbalance = sum(heat_storage_rate) - sum(generated_heat_rate) - sum(reaction_heat_rate) "
                    "+ sum(outward_prescribed_heat_rate) + sum(outward_convective_heat_rate) "
                    "+ sum(outward_radiative_heat_rate), per step; heat_rate_magnitude is the sum of the absolute "
                    "nodal values of those six rates")
LATENT_DEFINITION = ("per region r and time: latent_heat = sum_i w_i^r L_r f_r,i (w^r the lumped nodal volumes V/4 of "
                     "the region's tetrahedra, f the liquid fraction); sensible_heat = the region's stored heat "
                     "sum_i w_i^r H_r,i minus that; stored_heat = the sum over regions")
MELTED_DEFINITION = ("melted_volume = sum_i w_i^r f_r,i (m^3) per melting region, 0 for an inert region; at a node "
                     "shared by regions all share one temperature")
HEAT_GAINED_DEFINITION = ("heat_gained = stored_heat - stored_heat at the first time: the heat put in since then (net "
                          "of what left); stored_heat itself is relative to the enthalpy datum, not the heat put in")
#: the words of I-PHASE-CONDUCTION-ONLY
CONDUCTION_ONLY = ("the melt is modelled by conduction alone, with no flow in the liquid: a melt heated from the side or "
                   "from below can melt several times faster than this result by natural convection. The document "
                   "gives no viscosity or expansion coefficient, so no Rayleigh number is formed")
#: the enthalpy datum the engine uses (stored_heat is relative to it)
ENTHALPY_DATUM = ("H = 0 at a melting region's solidus_temperature (its melting_temperature when isothermal), solid; "
                  "H = 0 at an inert region's own initial temperature")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           q("initial_temperature", "initial_temperature", ("QS", "AV", "OBJECT"), required=True),
           q("initial_temperature.*", "initial_temperature"),
           obj("prescribed_temperature", default={},
               default_reason="structural default: no fixed temperature; every exterior face without a condition "
                              "is insulated"),
           q("prescribed_temperature.*", "prescribed_temperature", ("QS", "AV", "TA")),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           obj("radiation"), obj("radiation.*"),
           q("radiation.*.emissivity", "emissivity", ("BD", "AV"), required=True),
           q("radiation.*.ambient_temperature", "ambient_temperature", required=True),
           q("heat_source_density", "heat_source_density"),
           {"pattern": f"{p}.mass", "kind": "enum", "values": ["lumped", "consistent"], "default": "lumped",
            "default_reason": "the engine's default: a lumped mass keeps a sharp front monotone"},
           {"pattern": f"{p}.time_step_check", "kind": "bool"},
           refused("element_order", f"{PHYSICS} solves on four-node (P1) tetrahedra only")]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["thermal_conductivity", "volumetric_heat_capacity"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of heat documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of heat documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of heat documents (headless)"}]
    return tuple(out)


#: physics keys of the other heat kinds this solve does not take, refused by name (before the slots)
NOT_TAKEN = {"heat_source_window": "galerkin's 3D phase-change solve takes one constant source; a source window is "
                                   "not taken",
             "natural_convection": "galerkin's 3D phase-change solve takes constant convection only",
             "enclosure_radiation": "galerkin's 3D phase-change solve takes surface radiation to the surroundings "
                                    "only; radiation between surfaces is not taken"}


def refuse_03(tree):
    """Before the slots, by name: the keys this solve does not take, an initial temperature with a type, k or c on the
    entry, a source per region, ``results.plots: true``, ``mesh.element_order`` 2 and a 2d or axisymmetric component."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    for name, entry in (physics.items() if isinstance(physics, dict) else ()):
        if not (isinstance(entry, dict) and entry.get("type") == PHYSICS):
            continue
        at = f"physics.{name}"
        for key, why in NOT_TAKEN.items():
            if key in entry:
                return (f"{at}.{key}", f"{at}.{key}: {PHYSICS} does not take {key}; {why}")
        initial = entry.get("initial_temperature")
        if isinstance(initial, dict) and "type" in initial:
            return (f"{at}.initial_temperature",
                    f"{PHYSICS} takes a uniform initial temperature or one per region; an {initial['type']!r} "
                    "initial_temperature is not taken")
        for key in ("thermal_conductivity", "volumetric_heat_capacity"):
            if key in entry:
                return (f"{at}.{key}", f"{PHYSICS} reads {key} from each region's material (materials.<m>, or the "
                                       "solid and liquid of its phase_change object); remove it here")
        source = entry.get("heat_source_density")
        if isinstance(source, dict) and not ({"value", "unit"} & set(source)):
            return (f"{at}.heat_source_density",
                    f"{PHYSICS} takes one constant heat_source_density for the whole body (galerkin's 3D "
                    "phase-change solve takes no source per region here)")
    results = tree.get("results") if isinstance(tree, dict) else None
    if isinstance(results, dict) and results.get("plots") is True:
        return ("results.plots", f"results.plots: {PHYSICS} is headless; plots=true is not supported")
    mesh = tree.get("mesh") if isinstance(tree, dict) else None
    if isinstance(mesh, dict) and "element_order" in mesh and mesh["element_order"] != 1:
        return ("mesh.element_order", f"mesh.element_order: {PHYSICS} solves on four-node (P1) tetrahedra only; "
                                      "galerkin's 3D phase-change solve is P1")
    geometry = tree.get("geometry") if isinstance(tree, dict) else None
    components = geometry.get("components") if isinstance(geometry, dict) else None
    if not isinstance(components, dict) or len(components) != 1:
        return ("geometry", f"{PHYSICS} is three-dimensional: give one 3d component (a version 1 geometry block with "
                            "exactly one component)")
    (cname, comp), = components.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{PHYSICS} is three-dimensional: give one 3d component (thermal.phase_change2d takes 2d ones)")
    return None


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    extra = sorted(set(p) - ENTRY_KEYS)
    if extra:
        _refuse(f"{PHYSICS} does not take {extra[0]}; it takes {', '.join(sorted(ENTRY_KEYS - {'type'}))}",
                f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    return name, p, path


def study_times(doc):
    from .transient_thermal_contract import study_times_03
    times = study_times_03(doc)
    check_times(len(times))
    return times


def check_times(count):
    """Refuse more than ``MAXIMUM_TIMES`` study times."""
    if count > MAXIMUM_TIMES:
        _refuse(f"study.time: {count} times; {PHYSICS} takes at most {MAXIMUM_TIMES}", "study.time")


def check_values(times, nodes, tetrahedra):
    """Refuse, before the solve, a run whose saved values, times x (nodes + 3 x tetrahedra) (the temperature history
    and the heat flux per tetrahedron), exceed ``MAXIMUM_VALUES``."""
    values = int(times) * (int(nodes) + 3 * int(tetrahedra))
    if values > MAXIMUM_VALUES:
        _refuse(f"{times} times × ({nodes:,} nodes + 3 × {tetrahedra:,} tetrahedra) = {values:,} saved values (the "
                f"temperature history and the heat flux per tetrahedron); the limit is {MAXIMUM_VALUES:,}. Use fewer "
                "study times or a larger mesh.element_size.", "study.time")
    return values


def material_kind(doc, mname) -> str:
    record = (doc.si.get("materials") or {}).get(mname) or {}
    return "phase_change" if "phase_change" in record else "inert"


def _validate_materials(doc, plan):
    materials = doc.si.get("materials") or {}
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        record = materials[mname]
        has_pc = "phase_change" in record
        has_inert = any(k in record for k in INERT_KEYS)
        if has_pc and has_inert:
            _refuse(f"{where}: give a phase_change object (a melting material) or thermal_conductivity and "
                    "volumetric_heat_capacity (an inert one), not both", where)
        if has_pc:
            _check_melting_form(doc, mname)
            _validate_record(doc, mname)
            for phase in ("solid", "liquid"):
                k = record["phase_change"][phase]["thermal_conductivity"]
                if isinstance(k, dict):
                    _refuse(f"{where}.phase_change.{phase}.thermal_conductivity: {PHYSICS} takes one constant k per "
                            "phase (tables of k by phase are not taken in documents)",
                            f"{where}.phase_change.{phase}.thermal_conductivity")
            continue
        for key in INERT_KEYS:
            if key not in record:
                _refuse(f"{where}.{key}: " + thermal3d.property_missing(
                    key, mname, region, PHYSICS, "or give a phase_change object for a melting material"),
                        f"{where}.{key}")


def _check_melting_form(doc, mname):
    """The melting form of a phase-change record, refused in thermal.phase_change2d's words: neither or both of
    melting_temperature and the solidus-liquidus pair, a pair with one end, and solidus_temperature >=
    liquidus_temperature."""
    pc = doc.si["materials"][mname]["phase_change"]
    at = f"materials.{mname}.phase_change"
    has_melt = "melting_temperature" in pc
    has_range = "solidus_temperature" in pc or "liquidus_temperature" in pc
    if has_melt == has_range:
        _refuse(f"{at}: give melting_temperature (isothermal) or solidus_temperature and liquidus_temperature (a mushy "
                "range), not both and not neither", f"{at}.melting_temperature" if has_melt else at)
    if has_range:
        for key in ("solidus_temperature", "liquidus_temperature"):
            if key not in pc:
                _refuse(f"{at}.{key}: a mushy range needs both ends", f"{at}.{key}")
        if not float(pc["solidus_temperature"]) < float(pc["liquidus_temperature"]):
            _refuse(f"{at}.liquidus_temperature: must be above solidus_temperature (equal values: give "
                    "melting_temperature)", f"{at}.liquidus_temperature")


def _isothermal_melting(doc, plan) -> dict:
    """``{melting temperature: [regions]}`` of the isothermal phase-change regions."""
    out = {}
    for region, mname in plan.regions.items():
        if material_kind(doc, mname) == "phase_change":
            solidus, liquidus = melting_range(doc.si["materials"][mname]["phase_change"])
            if solidus == liquidus:
                out.setdefault(solidus, []).append(region)
    return out


def _check_name(plan, comp, key, where, label):
    from .thermal_transient3d import _check_name as check
    check(plan, comp, key, where, label)


def prescribed_values(p, times) -> dict:
    """``{boundary: [K per study time]}`` of an SI entry's ``prescribed_temperature`` (lengths unchecked)."""
    return {key: ([float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times))
            for key, value in (p.get("prescribed_temperature") or {}).items()}


def validate_phase_change3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    times = study_times(doc)
    plan = thermal3d._plan(doc, PHYSICS)
    comp = doc.component
    _validate_materials(doc, plan)
    regions = list(plan.regions)
    if p.get("mass", "lumped") == "consistent":
        for region, mname in plan.regions.items():
            if material_kind(doc, mname) != "phase_change":
                continue
            pc = doc.si["materials"][mname]["phase_change"]
            solidus, liquidus = melting_range(pc)
            if float(pc["volumetric_latent_heat"]) != 0.0 or solidus != liquidus:
                _refuse(f"{path}.mass: a consistent mass is taken only without latent heat and without a melting "
                        f"range; region {region} (material {mname}) has "
                        + ("latent heat" if float(pc["volumetric_latent_heat"]) != 0.0 else "a melting range")
                        + ' (galerkin refuses it). Use "lumped"', f"{path}.mass")
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        unknown = [r for r in initial if r not in regions]
        missing = [r for r in regions if r not in initial]
        if unknown:
            _refuse(f"{path}.initial_temperature.{unknown[0]}: no region of that name; the regions are {regions}",
                    f"{path}.initial_temperature.{unknown[0]}")
        if missing:
            _refuse(f"{path}.initial_temperature: give a value for every region; missing {missing}",
                    f"{path}.initial_temperature")
        starts = {r: float(initial[r]) for r in regions}
    else:
        starts = {r: float(initial) for r in regions}
    melting = _isothermal_melting(doc, plan)
    for T, at in melting.items():
        for region in at:
            if starts[region] == T:
                where = f"{path}.initial_temperature" + (f".{region}" if isinstance(initial, dict) else "")
                _refuse(f"{where}: {_plain(T)} K is the melting temperature of region {region!r}; the melted share is "
                        "not determined. Give a temperature just below (solid) or above (liquid)", where)
    prescribed = p.get("prescribed_temperature") or {}
    samples = prescribed_values(p, times)
    for key, value in prescribed.items():
        where = f"{path}.prescribed_temperature.{key}"
        _check_name(plan, comp, key, where, "Fixed temperature")
        if isinstance(value, list) and len(value) != len(times):
            _refuse(f"{where}: give one value per study time ({len(times)})", where, "E-VALUE-FORM")
    groups = NATURAL_RADIATING if p.get("radiation") else NATURAL
    named = set(prescribed)
    for kind, label in groups.items():
        for key in p.get(kind) or {}:
            where = f"{path}.{kind}.{key}"
            _check_name(plan, comp, key, where, label)
            if key in prescribed:
                _refuse(f"{where}: {key} has a fixed temperature; a {label.lower()} cannot act on a fully "
                        "prescribed-temperature face", where)
            named.add(key)
    for key, c in (p.get("radiation") or {}).items():
        where = f"{path}.radiation.{key}"
        if not 0.0 <= float(c["emissivity"]) <= 1.0:
            _refuse(f"{where}.emissivity: must lie in [0, 1]", f"{where}.emissivity", "E-DOMAIN")
        if not float(c["ambient_temperature"]) > 0.0:
            _refuse(f"{where}.ambient_temperature: an absolute temperature above 0 K", f"{where}.ambient_temperature",
                    "E-DOMAIN")
    for key, c in (p.get("convection") or {}).items():
        if not float(c["heat_transfer_coefficient"]) >= 0:
            _refuse("must not be negative", f"{path}.convection.{key}.heat_transfer_coefficient", "E-DOMAIN")
    steps = np.diff(np.asarray(times, dtype=float))
    sizes = distinct_step_sizes(steps)
    if sizes > 1:
        found = Diagnostic("I-STEP-SIZES", "study.time",
                           f"{sizes} distinct step sizes (sizes that differ only by rounding count as one); galerkin's "
                           "phase-change solve factors its Newton matrices per iteration, whatever the step size")
        if not any(d.code == found.code for d in doc.diagnostics):
            doc.diagnostics.append(found)
    for tag, what in thermal3d.open_tags(plan, comp, named, path):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"{what} has no condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    for code in NOT_RAISED:
        accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
        if code in (accepts.get(path) or {}):
            found = Diagnostic("I-ACCEPT-UNUSED", f"{path}.accept.{code}",
                               f"{code} is not raised by {PHYSICS}, so this accept acknowledges nothing; remove it")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


#: codes other kinds of phase change raise and this kind does not (an accept of one gives I-ACCEPT-UNUSED)
NOT_RAISED = ("W-PHASE-STEP",)


def distinct_step_sizes(steps) -> int:
    """The number of step sizes that differ by more than rounding (32 eps of the larger)."""
    out = []
    for dt in sorted(float(s) for s in steps):
        if not out or abs(dt - out[-1]) > 32 * np.finfo(float).eps * max(dt, out[-1]):
            out.append(dt)
    return len(out)


# ----------------------------------------------------------------------------- the solve

def _table_lookup(times, values, where):
    table = dict(zip(map(float, times), values))

    def value(t):
        try:
            return table[float(t)]
        except KeyError:
            raise ValueError(f"{where}: the prescribed temperature is given at the study times only; {float(t)!r} s "
                             "is not one") from None
    return value


def prescribed_callbacks(doc, fixed, by_key) -> dict:
    """The engine's ``prescribed_temperature``: node -> K, or callback(time) for a boundary with one value per study
    time (it raises at a time that is not a study time)."""
    name, p, path = _entry(doc)
    times = [float(t) for t in doc.si["study"]["time"]]
    entries = {}
    out = {}
    for node, value in fixed.items():
        if not isinstance(value, list):
            out[node] = float(value)
            continue
        values = tuple(float(v) for v in value)
        if values not in entries:
            key = next(k for k, nodes in by_key.items() if node in set(nodes.tolist()))
            entries[values] = _table_lookup(times, values, f"{path}.prescribed_temperature.{key}")
        out[node] = entries[values]
    return out


def initial_argument(p, mesh):
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        return {r: float(initial[r]) for r in mesh.region_names}
    return np.full(mesh.num_nodes, float(initial))


def canonical_faces(faces) -> np.ndarray:
    """A face set in the form the engine is called with: each triangle rotated (its winding kept) to start at its
    smallest node, the rows in increasing order."""
    rows = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    if not len(rows):
        return rows
    shift = np.argmin(rows, axis=1)
    rows = np.take_along_axis(rows, (shift[:, None] + np.arange(3)[None, :]) % 3, axis=1)
    return rows[np.lexsort(rows.T[::-1])]


def solver_inputs(doc, mesh, built):
    """``(solver mesh, keyword arguments of solve_phase_change_heat_3d, fixed nodes by key, natural faces,
    {region: material})``."""
    from galerkin.mesh3d import Mesh3D
    name, p, path = _entry(doc)
    table = thermal3d._region_materials(doc, mesh)
    try:
        fixed, by_key = thermal3d.prescribed_nodes(doc, mesh, built)
        groups = NATURAL_RADIATING if p.get("radiation") else NATURAL
        tagged, faces_of = thermal3d_natural.natural(doc, mesh, built, groups=groups)
    except DocumentError as exc:
        if exc.code == "E-SELECTION-UNKNOWN" and str(exc).startswith("selects no mesh"):
            _refuse(f"{exc.path}: {exc} (a boundary name without faces on this mesh)", exc.path)
        raise
    solver_mesh = Mesh3D(np.array(tagged.nodes, dtype=float), np.array(tagged.tets, dtype=int),
                         regions=tagged.regions, region_names=tagged.region_names,
                         tagged_faces={k: canonical_faces(f) for k, f in tagged.tagged_faces.items()},
                         interior_faces=tagged.interior_faces)
    faces_of = {k: canonical_faces(f) for k, f in faces_of.items()}
    times = np.array(doc.si["study"]["time"], dtype=float)
    kw = {"regions": {r: engine_material(doc, table[r]) for r in mesh.region_names},
          "time": times, "initial_temperature": initial_argument(p, mesh),
          "prescribed_temperature": prescribed_callbacks(doc, fixed, by_key),
          "heat_source_density": float(p["heat_source_density"]) if "heat_source_density" in p else None,
          "inward_heat_flux": ({k: float(v) for k, v in p["inward_heat_flux"].items()}
                               if p.get("inward_heat_flux") else None),
          "convection": ({k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                          for k, c in p["convection"].items()} if p.get("convection") else None),
          "radiation": ({k: (float(c["emissivity"]), float(c["ambient_temperature"]))
                         for k, c in p["radiation"].items()} if p.get("radiation") else None),
          "lumped_mass": p.get("mass", "lumped") == "lumped"}
    return solver_mesh, kw, by_key, faces_of, table


def check_radiating_temperatures(doc, mesh, kw, by_key) -> None:
    """Refuse, before the solve, a temperature at or below 0 K on a radiating node: the initial temperature of a
    region holding one, or a prescribed value, at any study time, of a boundary holding one."""
    if not kw.get("radiation"):
        return
    name, p, path = _entry(doc)
    nodes = np.unique(np.concatenate([np.asarray(mesh.tagged_faces[k]).ravel() for k in kw["radiation"]]))
    initial = kw["initial_temperature"]
    if isinstance(initial, dict):
        tets, regions = np.asarray(mesh.tets), np.asarray(mesh.regions)
        held = {mesh.region_names[int(r)] for r in np.unique(regions[np.any(np.isin(tets, nodes), axis=1)])}
        low = [r for r in mesh.region_names if r in held and not initial[r] > 0.0]
        if low:
            where = f"{path}.initial_temperature.{low[0]}"
            _refuse(f"{where}: region {low[0]} holds radiating nodes and starts at {_plain(initial[low[0]])} K; "
                    "radiation needs absolute temperatures above 0 K", where)
    elif np.any(~(np.asarray(initial)[nodes] > 0.0)):
        _refuse(f"{path}.initial_temperature: radiation needs absolute temperatures above 0 K on the radiating nodes",
                f"{path}.initial_temperature")
    radiating = set(nodes.tolist())
    for key, values in prescribed_values(p, doc.si["study"]["time"]).items():
        if radiating & set(np.asarray(by_key.get(key, ()), dtype=int).tolist()) and any(not v > 0.0 for v in values):
            where = f"{path}.prescribed_temperature.{key}"
            _refuse(f"{where}: {key} holds radiating nodes; radiation needs absolute temperatures above 0 K", where)


def node_regions(mesh):
    """Per node, the set of region names of the tetrahedra that hold it."""
    tets, reg = np.asarray(mesh.tets), np.asarray(mesh.regions)
    names = list(mesh.region_names)
    out = [set() for _ in range(mesh.num_nodes)]
    for corner in range(4):
        for node, r in zip(tets[:, corner].tolist(), reg.tolist()):
            out[node].add(names[r])
    return out


def check_wall_melting(doc, regions_of, by_key, table) -> None:
    """A prescribed value equal to the isothermal melting temperature of a region is refused when the boundary touches
    a node of that region (a fixed node there has no single enthalpy); regions the boundary does not touch are not
    asked."""
    name, p, path = _entry(doc)
    times = doc.si["study"]["time"]
    materials = doc.si["materials"]
    for key, values in prescribed_values(p, times).items():
        touched = set().union(*(regions_of[int(n)] for n in np.asarray(by_key[key], dtype=int)))
        for region in sorted(touched):
            record = materials[table[region]]
            if "phase_change" not in record:
                continue
            solidus, liquidus = melting_range(record["phase_change"])
            if solidus == liquidus and any(v == solidus for v in values):
                where = f"{path}.prescribed_temperature.{key}"
                _refuse(f"{where}: {_plain(solidus)} K is the isothermal melting temperature of {table[region]!r} "
                        f"(region {region!r}, which the boundary touches); a fixed node there has no single enthalpy. "
                        "Hold it slightly above or below", where)


def check_wall_starts(doc, regions_of, by_key) -> None:
    """A constant prescribed temperature must agree (32 eps) with the start of every region touching the boundary's
    nodes; otherwise it is refused with the per-time array to write, as thermal.phase_change2d refuses it."""
    name, p, path = _entry(doc)
    times = doc.si["study"]["time"]
    initial = p["initial_temperature"]
    for key, value in (p.get("prescribed_temperature") or {}).items():
        if isinstance(value, list):
            continue                                  # one value per time: its first value is the engine's to check
        value = float(value)
        touched = set().union(*(regions_of[int(n)] for n in np.asarray(by_key[key], dtype=int)))
        starts = {r: float(initial[r] if isinstance(initial, dict) else initial) for r in sorted(touched)}
        if all(_agree(v, value) for v in starts.values()):
            continue
        where = f"{path}.prescribed_temperature.{key}"
        common = set(starts.values())
        if len(common) == 1:
            start = common.pop()
            array = [_plain(start)] + [_plain(value)] * (len(times) - 1)
            shown = array if len(array) <= 6 else [*array[:4], "...", array[-1]]
            advice = (f'To step {key} at t = 0, write "{key}": {{"unit": "K", "values": [{", ".join(shown)}]}} with '
                      f"one value per study time ({len(times)}), starting at the initial temperature")
        else:
            advice = (f"The regions touching {key} start at different temperatures, so no wall value agrees with all "
                      "of them at t = 0: give those regions one initial temperature")
        given = ", ".join(f"{r} {_plain(v)} K" for r, v in starts.items())
        _refuse(f"{where}: initial t0 mismatch (32 eps bound); no projection. {key} is held at {_plain(value)} K and "
                f"touches regions starting at {given}: at t = 0 they must agree. {advice}", where)


def run_phase_change3d(doc, verbose=True):
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = thermal3d.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(given, doc, mesh, route, built, time.perf_counter() - t0, verbose)


def _solve(given, doc, mesh, route, built, t_mesh, verbose):
    from galerkin.phase_change3d import PhaseChange3DConvergenceError, solve_phase_change_heat_3d
    name, p, path = _entry(doc)
    for d in thermal3d.mesh_diagnostics(doc, mesh, route, built):
        doc.diagnostics.append(d)
        if d not in given.diagnostics:
            given.diagnostics.append(d)
    check_values(len(doc.si["study"]["time"]), mesh.num_nodes, mesh.num_tets)
    t0 = time.perf_counter()
    solver_mesh, kw, by_key, faces_of, table = solver_inputs(doc, mesh, built)
    check_radiating_temperatures(doc, solver_mesh, kw, by_key)
    regions_of = node_regions(solver_mesh)
    check_wall_melting(doc, regions_of, by_key, table)
    check_wall_starts(doc, regions_of, by_key)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    caught, bounds = [], []
    try:
        with _warnings.catch_warnings(record=True) as caught:
            _warnings.simplefilter("always")
            solved = solve_phase_change_heat_3d(solver_mesh, **kw)
    except PhaseChange3DConvergenceError as exc:
        _refuse(f"study.time: the phase-change step ending at time index {exc.time_index} ({exc.time:.6g} s) did not "
                f"converge: {exc.reason}", "study.time", "E-SOLVE")
    except ValueError as exc:
        _refuse(f"{path}: the 3D phase-change solve refused the document: {exc}", path)
    finally:
        bounds = bound_warnings(caught, path)
    result = PhaseChange3DRunResult(doc, solver_mesh, solved, route, kw, table, by_key,
                                    {"mesh": t_mesh, "solve": time.perf_counter() - t0})
    said = []

    def say(line):
        said.append(line)
        if verbose:
            print(line)
    checked = time_check(result, p, path, say)
    found = [*bounds, *(w for w in (result.inexact_warning(), result.conduction_note(), result.heat_step_note())
                        if w is not None), *result.not_reached_notes(), *checked]
    for warning in found:
        for target in (given, doc):
            target.diagnostics.append(warning)
    melted = result.region_arrays()["melted_volume"][-1]
    printed = [doc.summary(), f"phase change in 3D: {mesh.num_nodes} nodes, {mesh.num_tets} tetrahedra, regions "
               f"{list(mesh.region_names)}, {len(kw['time']) - 1} steps; melted volume "
               + ", ".join(f"{r} {float(v):.6g} m^3" for r, v in zip(mesh.region_names, melted)),
               *said, *(w.message for w in found)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def time_check(result, p, path, say=None) -> list:
    """The time-step check (``phase_time_check``): a second solve with every two steps joined, or every step split
    when joined steps would skip a prescribed value; it sets ``result.time_step_check`` and gives its diagnostics."""
    from functools import partial

    from galerkin.phase_change3d import PhaseChange3DConvergenceError, solve_phase_change_heat_3d
    from . import phase_time_check
    result.time_step_check, notes = phase_time_check.check(
        solved=result.solved, inputs=result.inputs, p=p, path=path,
        solve=partial(solve_phase_change_heat_3d, result.mesh), failures=(PhaseChange3DConvergenceError, ValueError),
        cells=result.mesh.tets, weights=result.melting_weights(), melting=result.phase_nodes(), unit=("volume", "m^3"),
        say=say, solve_seconds=result.timings["solve"])
    return notes


def bound_warnings(caught, path) -> list:
    """The ``W-PHASE-BOUNDS`` diagnostics at ``path`` of the engine's ``PhaseChange3DBoundWarning`` among the recorded
    warnings, the engine's text verbatim; every other recorded warning is issued again as it was."""
    from galerkin.phase_change3d import PhaseChange3DBoundWarning
    from physmat.units import Diagnostic
    out = []
    for w in caught:
        if issubclass(w.category, PhaseChange3DBoundWarning):
            out.append(Diagnostic("W-PHASE-BOUNDS", path, str(w.message)))
        else:
            _warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return out


def _finite(value):
    value = float(value)
    return value if math.isfinite(value) else None


def bounds_summary(bounds, times) -> dict:
    """The summary's ``temperature_bounds``: the engine's mapping, ``causes`` as a list, a non-finite float as null,
    ``minimum_at`` and ``maximum_at`` as node, time index and time (s)."""
    out = {}
    for key, value in bounds.items():
        if key in ("minimum_at", "maximum_at"):
            node, index = (int(v) for v in value)
            out[key] = {"node": node, "time_index": index, "time": float(times[index])}
        elif key == "causes":
            out[key] = [str(c) for c in value]
        elif isinstance(value, (bool, np.bool_)):
            out[key] = bool(value)
        else:
            out[key] = _finite(value)
    return out


# ----------------------------------------------------------------------------- the result

def inexact_warning_of(inexact, times):
    """``W-PHASE-INEXACT`` at ``study.time`` when a step took an inexact Newton direction; None otherwise."""
    from physmat.units import Diagnostic
    inexact = np.asarray(inexact, dtype=np.int64)
    steps = np.flatnonzero(inexact > 0)
    if not steps.size:
        return None
    t = np.asarray(times)
    shown = ", ".join(f"{int(i) + 1} ({t[int(i) + 1]:.6g} s)" for i in steps[:10])
    return Diagnostic("W-PHASE-INEXACT", "study.time",
                      f"{int(inexact.sum())} Newton direction{'s' if inexact.sum() != 1 else ''} in {steps.size} "
                      f"step{'s' if steps.size != 1 else ''} came from an iterative solve that was not accepted "
                      "(above the engine's direct fallback size), and the line search took them as inexact "
                      f"directions; steps ending at time index {shown}{' ...' if steps.size > 10 else ''}. Each step "
                      "still met the engine's convergence and balance tests")


def lumped_weights(mesh) -> np.ndarray:
    """Each node's lumped volume (m^3): V/4 of every tetrahedron holding it, the engine's weights."""
    tets = np.asarray(mesh.tets)
    return np.bincount(tets.ravel(), weights=np.repeat(mesh.volumes() * 0.25, 4), minlength=mesh.num_nodes)


def heat_step_words(share) -> str:
    """The text of ``I-PHASE-HEAT-STEP``."""
    return (f"S = {share['share']:.3g}: the step ending at {share['time']:.6g} s (step {share['step']}) moved that share of "
            "the heat the run moved at its nodes, sum_i w_i |H_i[n] - H_i[n-1]| over the steps; it is 1.00 when one step "
            "moves it all. S is not an error estimate: few molten cells raise it, and a run driven by a flux or a ramp "
            "can be wrong with a small S. To judge the steps, run again with twice the steps and compare the melted "
            "volume (see the page's table)")


def tetrahedron_volumes(nodes, tets) -> np.ndarray:
    pts = np.asarray(nodes, dtype=float)[np.asarray(tets)]
    return np.abs(np.einsum("ti,ti->t", pts[:, 1] - pts[:, 0],
                            np.cross(pts[:, 2] - pts[:, 0], pts[:, 3] - pts[:, 0]))) / 6.0


class PhaseChange3DRunResult:
    """The result of a ``thermal.phase_change3d`` run: the solver mesh (``galerkin.Mesh3D``, metres, each boundary
    name a face tag), galerkin's ``PhaseChange3DResult`` (``solved``), the route, the keyword arguments and the region
    materials."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solved, route, inputs, region_materials, by_key, timings):
        self.doc, self.mesh, self.solved, self.route, self.inputs = doc, mesh, solved, route, inputs
        self.region_materials, self.by_key, self.timings = region_materials, by_key, timings
        self.log = []
        self._flux = None
        self.time_step_check = None

    @property
    def time(self):
        return self.solved.time

    @property
    def temperature(self):
        return self.solved.temperature

    def heat_flux(self) -> np.ndarray:
        """(Nt, T, 3) W/m^2 at the tetrahedron centroids, the engine's ``heat_flux(i)`` at every time."""
        if self._flux is None:
            self._flux = np.stack([self.solved.heat_flux(i) for i in range(len(self.solved.time))])
        return self._flux

    def region_arrays(self) -> dict:
        s = self.solved
        return {"latent_heat": np.asarray(s.latent_heat, dtype=float),
                "sensible_heat": np.asarray(s.sensible_heat, dtype=float),
                "melted_volume": np.asarray(s.melted_volume, dtype=float)}

    def phase_nodes(self) -> np.ndarray:
        """The nodes of the regions that melt (inert regions have no phase to change)."""
        tets, reg = np.asarray(self.mesh.tets), np.asarray(self.mesh.regions)
        out = np.zeros(self.mesh.num_nodes, dtype=bool)
        for r, rname in enumerate(self.mesh.region_names):
            if "solidus_temperature" in self.inputs["regions"][rname]:
                out[np.unique(tets[reg == r])] = True
        return out

    def inexact_warning(self):
        return inexact_warning_of(self.solved.inexact_directions, self.solved.time)

    def conduction_note(self):
        """``I-PHASE-CONDUCTION-ONLY`` at the physics entry when a region is melted, wholly or partly, at some time."""
        if not np.any(np.asarray(self.solved.melted_volume) > 0):
            return None
        from physmat.units import Diagnostic
        name, _p, path = _entry(self.doc)
        return Diagnostic("I-PHASE-CONDUCTION-ONLY", path, CONDUCTION_ONLY)

    def changes_phase(self) -> bool:
        """Whether some node of a melting region changes its liquid fraction during the run."""
        f = np.asarray(self.solved.liquid_fraction)[:, self.phase_nodes()]
        return bool(f.size and np.any(f != f[:1]))

    def heat_moved(self) -> np.ndarray:
        """Per step, the heat moved at the nodes (J): dq_n = sum_i w_i |H_i[n] - H_i[n-1]|, w the lumped nodal
        volumes V/4 (``lumped_weights``) and H the nodal volumetric enthalpy."""
        H = np.asarray(self.solved.volumetric_enthalpy, dtype=float)
        return np.abs(np.diff(H, axis=0)) @ lumped_weights(self.mesh)

    def heat_step_share(self):
        """``{"share", "step", "time"}``: S = max_n dq_n / sum_n dq_n, the step that carries it (n, ending at
        time[n]) and its end time; None in a run without phase change."""
        if not self.changes_phase():
            return None
        dq = self.heat_moved()
        total = float(np.sum(dq))
        if not total > 0:
            return None
        n = int(np.argmax(dq))
        return {"share": float(dq[n] / total), "step": n + 1, "time": float(self.solved.time[n + 1])}

    def heat_step_note(self):
        """``I-PHASE-HEAT-STEP`` at ``study.time`` in a run with phase change: S, its step, and what S is (no limit)."""
        share = self.heat_step_share()
        if share is None:
            return None
        from physmat.units import Diagnostic
        return Diagnostic("I-PHASE-HEAT-STEP", "study.time", heat_step_words(share))

    def not_reached_notes(self) -> list:
        """``I-PHASE-NOT-REACHED`` at the physics entry for each melting region none of whose nodes changes its liquid
        fraction during the run, naming its highest nodal temperature against its solidus (or, starting liquid, its
        lowest against its liquidus)."""
        from physmat.units import Diagnostic
        name, _p, path = _entry(self.doc)
        tets, reg = np.asarray(self.mesh.tets), np.asarray(self.mesh.regions)
        f = np.asarray(self.solved.liquid_fraction)
        T = np.asarray(self.solved.temperature)
        out = []
        for r in self.melting_regions():
            rname = self.mesh.region_names[r]
            nodes = np.unique(tets[reg == r])
            if np.any(f[:, nodes] != f[:1, nodes]):
                continue
            law = self.inputs["regions"][rname]
            mname = self.region_materials[rname]
            if np.all(f[0, nodes] == 1.0):
                words = (f"never reaches its melting range: its lowest nodal temperature is "
                         f"{float(T[:, nodes].min()):.6g} K, above its liquidus "
                         f"{float(law['liquidus_temperature']):.6g} K: it stays liquid")
            elif np.all(f[0, nodes] == 0.0):
                words = (f"never reaches its melting range: its highest nodal temperature is "
                         f"{float(T[:, nodes].max()):.6g} K, below its solidus "
                         f"{float(law['solidus_temperature']):.6g} K: it stays solid")
            else:                                   # a start inside the melting range that does not move
                words = (f"does not change phase during the run: its liquid fraction stays between "
                         f"{float(f[0, nodes].min()):.6g} and {float(f[0, nodes].max()):.6g} at every node "
                         f"(temperatures {float(T[:, nodes].min()):.6g} to {float(T[:, nodes].max()):.6g} K, melting "
                         f"range {float(law['solidus_temperature']):.6g} to {float(law['liquidus_temperature']):.6g} K): "
                         "it stays partly molten")
            out.append(Diagnostic("I-PHASE-NOT-REACHED", path, f"region {rname!r} (material {mname!r}) {words}"))
        return out

    def melting_weights(self) -> np.ndarray:
        """Each node's lumped volume (m^3) within the melting regions: V/4 of every melting tetrahedron holding it."""
        tets, reg = np.asarray(self.mesh.tets), np.asarray(self.mesh.regions)
        sel = np.isin(reg, self.melting_regions())
        return np.bincount(tets[sel].ravel(), weights=np.repeat(self.mesh.volumes()[sel] * 0.25, 4),
                           minlength=self.mesh.num_nodes)

    def melting_regions(self) -> list:
        """The indices of the regions with a phase-change material, in ``mesh.regions`` order."""
        return [r for r, rname in enumerate(self.mesh.region_names)
                if "solidus_temperature" in self.inputs["regions"][rname]]

    def region_volumes(self) -> list:
        """Each region's volume (m^3) as the sum of its lumped nodal volumes V/4, the weights the melted volume is
        summed with (equal to the tetrahedra's volume up to rounding)."""
        tets, reg, n = np.asarray(self.mesh.tets), np.asarray(self.mesh.regions), self.mesh.num_nodes
        volumes = self.mesh.volumes()
        out = []
        for r in range(len(self.mesh.region_names)):
            sel = reg == r
            w = np.bincount(tets[sel].ravel(), weights=np.repeat(volumes[sel] * 0.25, 4), minlength=n)
            out.append(float(np.sum(w)))
        return out

    def melted_shares(self, lumped):
        """``(total share per time or None, {region: share per time})``: the melted volume over the volume of the
        melting regions (``region_volumes``), all together and each."""
        melted = np.asarray(self.solved.melted_volume, dtype=float)
        melting = self.melting_regions()
        if not melting:
            return None, {}
        total = melted[:, melting].sum(axis=1) / sum(lumped[r] for r in melting)
        return total, {self.mesh.region_names[r]: melted[:, r] / lumped[r] for r in melting}

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(s.time, dtype=float),
               "temperature": np.asarray(s.temperature, dtype=float),
               "liquid_fraction": np.asarray(s.liquid_fraction, dtype=float),
               "volumetric_enthalpy": np.asarray(s.volumetric_enthalpy, dtype=float),
               "heat_flux": self.heat_flux()}
        out.update({k: np.asarray(getattr(s, k), dtype=float) for k in RATES})
        out["heat_rate_imbalance"] = np.asarray(s.heat_imbalance, dtype=float)
        out["heat_rate_magnitude"] = np.asarray(s.heat_rate_magnitude, dtype=float)
        for key in ("iteration_count", "linear_iterations", "inexact_directions"):
            out[key] = np.asarray(getattr(s, key), dtype=np.int64)
        out["stored_heat"] = np.asarray(s.stored_heat, dtype=float)
        out.update(self.region_arrays())
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p, path = _entry(doc)
        s = self.solved
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": FIELDS[k][2], "components": FIELDS[k][3]} for k, a in arrays.items()}
        lumped = self.region_volumes()
        regional = self.region_arrays()
        regions = {}
        for r, rname in enumerate(self.mesh.region_names):
            mname = self.region_materials[rname]
            record = doc.si["materials"][mname]
            entry = {"material": mname, "kind": "phase_change" if "phase_change" in record else "inert",
                     "tetrahedra": int(np.sum(self.mesh.regions == r)),
                     "volume": vo(lumped[r], "volume"),
                     "latent_heat": vo(float(regional["latent_heat"][-1, r]), "latent_heat"),
                     "sensible_heat": vo(float(regional["sensible_heat"][-1, r]), "sensible_heat"),
                     "melted_volume": vo(float(regional["melted_volume"][-1, r]), "melted_volume")}
            if "phase_change" in record:
                pc = record["phase_change"]
                solidus, liquidus = melting_range(pc)
                entry["phase_change"] = {
                    "solid": {k: vo(float(pc["solid"][k]), k) for k in PHASE_KEYS},
                    "liquid": {k: vo(float(pc["liquid"][k]), k) for k in PHASE_KEYS},
                    "volumetric_latent_heat": vo(float(pc["volumetric_latent_heat"]), "volumetric_latent_heat"),
                    "solidus_temperature": vo(solidus, "solidus_temperature"),
                    "liquidus_temperature": vo(liquidus, "liquidus_temperature"), "isothermal": solidus == liquidus}
            regions[rname] = entry
        share, share_by_region = self.melted_shares(lumped)
        for rname, values in share_by_region.items():
            regions[rname]["melted_share"] = ta(values.tolist(), "liquid_fraction")
        stored = np.asarray(s.stored_heat, dtype=float)
        gained = stored - stored[0]
        totals = {"heat_storage_rate": s.total_heat_storage_rate, "generated_heat_rate": s.total_generated_heat_rate,
                  "reaction_heat_rate": s.total_reaction_heat_rate,
                  "outward_prescribed_heat_rate": s.total_outward_prescribed_heat_rate,
                  "outward_convective_heat_rate": s.total_outward_convective_heat_rate,
                  "outward_radiative_heat_rate": s.total_outward_radiative_heat_rate}
        imbalance, magnitude = arrays["heat_rate_imbalance"], arrays["heat_rate_magnitude"]
        relative = np.abs(imbalance) / np.where(magnitude > 0, magnitude, 1.0)
        T = np.asarray(s.temperature)
        default = f"{path}.prescribed_temperature."
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "engine": ENGINE, "mesh_route": self.route,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "regions": list(self.mesh.region_names),
                           "prescribed_nodes": int(len(s.prescribed_node_ids))},
                  "mass": "lumped" if self.inputs["lumped_mass"] else "consistent",
                  "regions": regions,
                  "study": {"type": "transient", "steps": int(len(s.time) - 1), "time": ta(s.time.tolist(), "time")},
                  "insulated": sorted({d.path[len(default):] for d in doc.diagnostics
                                       if d.code == "I-DEFAULT-BOUNDARY" and str(d.path).startswith(default)}),
                  "totals": {k: ta(np.asarray(v).tolist(), k) for k, v in totals.items()},
                  "heat_rate_imbalance": ta(imbalance.tolist(), "heat_rate_imbalance"),
                  "heat_rate_magnitude": ta(magnitude.tolist(), "heat_rate_magnitude"),
                  "stored_heat": ta(stored.tolist(), "stored_heat"),
                  "heat_gained": ta(gained.tolist(), "stored_heat"),
                  **({"melted_share": ta(share.tolist(), "liquid_fraction")} if share is not None else {}),
                  "final": {"stored_heat": vo(float(stored[-1]), "stored_heat"),
                            "heat_gained": vo(float(gained[-1]), "stored_heat"),
                            "latent_heat": vo(float(regional["latent_heat"][-1].sum()), "latent_heat"),
                            "melted_volume": vo(float(regional["melted_volume"][-1].sum()), "melted_volume"),
                            "minimum_temperature": vo(float(T[-1].min()), "temperature"),
                            "maximum_temperature": vo(float(T[-1].max()), "temperature")},
                  "energy": {"balance_equation": BALANCE_EQUATION,
                             "largest_relative_step_imbalance": float(relative.max()) if relative.size else 0.0,
                             "latent_definition": LATENT_DEFINITION, "enthalpy_datum": ENTHALPY_DATUM,
                             "heat_gained_definition": HEAT_GAINED_DEFINITION},
                  "melted_definition": MELTED_DEFINITION,
                  "iterations": [int(v) for v in np.asarray(s.iteration_count)],
                  "inexact_directions": int(np.sum(s.inexact_directions)),
                  "heat_step_share": self.heat_step_share(),
                  **({"time_step_check": self.time_step_check} if self.time_step_check is not None else {}),
                  **({"temperature_bounds": bounds_summary(s.temperature_bounds, s.time)}
                     if getattr(s, "temperature_bounds", None) is not None else {}),
                  "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as thermal.transient3d writes them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete phase-change result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all():
                        raise ValueError(f"phase-change raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_phase_change3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = _entry(doc)
    comp = doc.component
    plan = thermal3d._plan(doc, PHYSICS)
    route = "meshine.extrude" if thermal3d.is_extrude_route(comp) else "build_mesh3d"
    times = doc.si["study"]["time"]
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {PHYSICS}, melting and freezing by the enthalpy method on a 3d component; "
           f"{p.get('mass', 'lumped')} mass",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}"]
    for region, mname in plan.regions.items():
        record = doc.si["materials"][mname]
        if "phase_change" in record:
            solidus, liquidus = melting_range(record["phase_change"])
            melt = (f"melting at {solidus:.6g} K" if solidus == liquidus else
                    f"mushy from {solidus:.6g} K to {liquidus:.6g} K")
            out.append(f"  region {region}: material {mname}, phase change ({melt})")
        else:
            out.append(f"  region {region}: material {mname}, inert")
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        out.append("  initial_temperature by region: " + ", ".join(
            f"{r} {_authored(doc, f'{path}.initial_temperature.{r}')}" for r in initial))
    else:
        out.append(f"  initial_temperature {_authored(doc, f'{path}.initial_temperature')}")
    out.append(f"  {len(times)} study times from {times[0]:.6g} s to {times[-1]:.6g} s")
    for group in ("prescribed_temperature", "inward_heat_flux", "convection", "radiation"):
        if p.get(group):
            out.append(f"  {group} on " + ", ".join(p[group]))
    out.append("  heat_source_density given" if "heat_source_density" in p else "  no heat_source_density")
    out.append("  other exterior faces insulated")
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=112,
    validate=validate_phase_change3d, run=run_phase_change3d, summary=summary_phase_change3d,
    result_types=(PhaseChange3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.phase_change3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=refuse_03, geometry_3d=True))
