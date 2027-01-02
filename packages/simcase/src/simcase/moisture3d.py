# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``moisture.transient3d`` and ``mechanics.hygrothermal3d``: moisture taken up by a 3D solid, and its stresses.

The geometry, mesh routes and boundary names are those of ``thermal.steady3d`` (``thermal3d``). Fick's law is
solved for the relative humidity by ``galerkin.moisture3d.solve_transient_moisture_3d``; a material gives
``diffusion_coefficient`` and ``saturated_moisture_concentration``, or ``impermeable: true``. The physics entry
gives a uniform ``initial_relative_humidity`` and ``prescribed_relative_humidity`` per boundary, held from the
first study time on; every other outer face is sealed. ``study.time.values`` are the times that are stored and
``study.time.maximum_step`` bounds the solver's time step between them.

``mechanics.hygrothermal3d`` then solves ``galerkin.moisture3d.solve_hygrothermal_elasticity_3d`` at every stored
time on the same mesh, with ``hygroscopic_expansion_coefficient`` and the elastic constants (isotropic or an
``orthotropic`` record), ``supports`` and, optionally, a uniform ``temperature`` with its
``stress_free_temperature``. The coupling is one way. See docs/packages/simcase/moisture3d.md.
"""

from __future__ import annotations

import math
import time

import numpy as np

from . import (anisotropic3d, mechanics3d as m3, mesh3d_locking, stress_maxima, thermal3d as t3, thermal3d_natural,
               thermal_transient3d as tt3)
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

DIFFUSION = "moisture.transient3d"
STRESS = "mechanics.hygrothermal3d"
TYPES = (DIFFUSION, STRESS)
RESULT_FORMATS = {DIFFUSION: "moisture.transient3d-result-v1", STRESS: "mechanics.hygrothermal3d-result-v1"}
FIELD_LAYOUTS = {DIFFUSION: "moisture3d-transient-p1-node-tet-regions-v1",
                 STRESS: "hygrothermal3d-p1-node-tet-regions-v1"}
FIELD_LAYOUT_P2 = "hygrothermal3d-p2-node-tet-regions-v1"
DIFFUSION_KEYS = ("diffusion_coefficient", "saturated_moisture_concentration")
SWELLING = "hygroscopic_expansion_coefficient"
MOISTURE_KEYS = (*DIFFUSION_KEYS, SWELLING)
ELASTIC_KEYS = ("youngs_modulus", "poisson_ratio")
#: the most steps a run takes, and the most humidity values (steps x nodes) the solve holds
MAXIMUM_STEPS = 100_000
MAXIMUM_VALUES = tt3.MAXIMUM_VALUES
#: the most values the stored solid history holds, ``mechanics.transient_thermoelastic3d``'s
MAXIMUM_SOLID_VALUES = 50_000_000
#: the step a document without ``maximum_step`` is advised to give: the shortest diffusion time over this
STEPS_PER_DIFFUSION_TIME = 200
SEALED = "no humidity: it is sealed"
MASS_BALANCE = ("moisture_mass[k] - moisture_mass[0] = exposure_mass + sum over intervals of (time[i+1] - time[i]) x "
                "sum(inward_moisture_mass_rate[i])")
RATE_SIGN = "inward_moisture_mass_rate: positive into the body, the mean over each stored interval"
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
#: array name -> (registry quantity or None, location, time axis or None, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "time": ("time", "requested_times", "time", None),
    "relative_humidity": ("relative_humidity", "vertices", "time", None),
    "moisture_mass": ("moisture_mass", "domain", "time", None),
    "inward_moisture_mass_rate": ("inward_moisture_mass_rate", "vertices", "time[1:]", None),
    "humidity_node_ids": (None, "prescribed_humidity_nodes", None, None),
    "prescribed_relative_humidity": ("prescribed_relative_humidity", "prescribed_humidity_nodes", None, None),
    "displacement": ("displacement", "nodes", "time", ["x", "y", "z"]),
    "strain": ("strain", "tetrahedra", "time", [f"strain_{c}" for c in _T]),
    "stress": ("stress", "tetrahedra", "time", [f"stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", "time", None),
    "reaction_force": ("reaction_force", "nodes", "time", ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None, None),
    "prescribed_components": (None, "prescribed_dofs", None, None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    out = []
    for kind in TYPES:
        p = "physics.*{" + kind + "}"

        def q(key, quantity, forms, **extra):
            return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

        def obj(key, **extra):
            return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

        def refused(key, message, code="E-CONTRACT"):
            return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

        humidity = ("QS", "BD", "AV")
        out += [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
                q("initial_relative_humidity", "initial_relative_humidity", humidity, required=True),
                obj("prescribed_relative_humidity", required=True),
                q("prescribed_relative_humidity.*", "prescribed_relative_humidity", humidity)]
        out += [refused(key, f"{kind} takes it from materials.<m>") for key in (*MOISTURE_KEYS, *ELASTIC_KEYS)]
        out += [refused(key, f"{kind} solves no heat; " + ("give a uniform temperature" if kind == STRESS else
                                                           "the moisture has its own keys (prescribed_relative_humidity)"))
                for key in ("prescribed_temperature", "initial_temperature", "inward_heat_flux", "convection",
                            "heat_source_density")]
        if kind == DIFFUSION:
            out += [refused(key, f"{kind} solves the moisture alone; use {STRESS} for the stresses")
                    for key in ("supports", "temperature", "stress_free_temperature")]
            out += anisotropic3d.physics_slots(p)
            out.append(refused("element_order", f"{kind} solves on linear tetrahedra; element_order is not taken"))
            continue
        not_yet = f"{kind} does not take loads yet; the supports, the swelling and the temperature are its only data"
        out += [obj("supports", required=True),
                {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
                q("stress_free_relative_humidity", "stress_free_relative_humidity", humidity, default=0,
                  default_reason="the dry state is free of swelling strain"),
                q("temperature", "temperature", ("QS", "AV")),
                q("stress_free_temperature", "stress_free_temperature", ("QS", "AV")),
                {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)},
                *anisotropic3d.physics_slots(p),
                refused("linear_expansion_coefficient", f"{kind} takes it from materials.<m>"),
                refused("prescribed_displacement", m3.component_support_refusal(kind))]
        out += [refused(key, not_yet) for key in ("traction", "gauge_pressure", "body_force_density",
                                                  "gravitational_acceleration", "force")]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {DIFFUSION: list(DIFFUSION_KEYS),
                       STRESS: [*MOISTURE_KEYS, *ELASTIC_KEYS, "linear_expansion_coefficient"]}},
            {"pattern": "study.time", "kind": "override", "array_keys": {"maximum_step": "time_step"}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of moisture documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of moisture documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of moisture documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    physics = tree.get("physics") if isinstance(tree, dict) else None
    entry = next(iter(physics.values()), None) if isinstance(physics, dict) and physics else None
    kind = entry.get("type") if isinstance(entry, dict) and entry.get("type") in TYPES else DIFFUSION
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, p["type"]


def impermeable_regions(doc, table) -> list:
    """The regions of ``table`` ({region: material}) whose material is ``impermeable``, in its order."""
    materials = doc.si["materials"]
    return [r for r, m in table.items() if materials[m].get("impermeable")]


def directional_regions(doc, table) -> list:
    """The regions of ``table`` whose material gives D along its three material axes, in its order."""
    return anisotropic3d.directional_regions(doc, table, "diffusion_coefficient")


def _check_materials(doc, plan, kind, thermal):
    materials = doc.si["materials"]
    if kind == STRESS:
        m3.check_materials(doc, plan, ELASTIC_KEYS + (("linear_expansion_coefficient",) if thermal else ()), kind)
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        material = materials[mname]
        if material.get("impermeable"):
            given = [k for k in MOISTURE_KEYS if k in material]
            if given:
                _refuse(f"{where}.{given[0]}: {mname} is impermeable and takes up no moisture; remove {given[0]} or "
                        "impermeable", f"{where}.{given[0]}")
            continue
        for key in MOISTURE_KEYS if kind == STRESS else DIFFUSION_KEYS:
            if key not in material:
                _refuse(f"{where}.{key}: {mname} gives no {key.replace('_', ' ')}; {kind} needs {key} for every "
                        "material that takes up moisture (a metal or a die gives impermeable: true)",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
        anisotropic3d.check_count(mname, material, "diffusion_coefficient", "D1, D2, D3")
        if not float(material["saturated_moisture_concentration"]) > 0:
            _refuse(f"{where}.saturated_moisture_concentration: must be > 0 kg/m^3; a material that takes up no "
                    "moisture gives impermeable: true", f"{where}.saturated_moisture_concentration", "E-DOMAIN")
    if len(impermeable_regions(doc, plan.regions)) == len(plan.regions):
        _refuse("every meshed region is impermeable; no material takes up moisture", "materials")


def region_thickness(plan, comp) -> dict:
    """{region: m}: the smallest extent of the region's bounding box, before a mesh exists. On the builder route,
    whose shapes have no faces to read, every region gets the domain's smallest extent."""
    spans = {}
    if plan.route == "extrude":
        levels = plan.stack.levels
        for region, a, b in zip(plan.stack.table_for(["plate"])["plate"], levels, levels[1:]):
            lo, hi = spans.get(region, (a, b))
            spans[region] = (min(lo, a), max(hi, b))
        flat = min(comp.domain["xmax"] - comp.domain["xmin"], comp.domain["ymax"] - comp.domain["ymin"])
        return {r: min(flat, hi - lo) * 1e-12 for r, (lo, hi) in spans.items() if r in plan.regions}
    whole = min(comp.domain[f"{a}max"] - comp.domain[f"{a}min"] for a in "xyz") * 1e-12
    faces = getattr(plan.complex, "faces", None) or ()
    for f in faces:
        for region in {plan.complex.cells[i].region for i in f.minus | f.plus if not plan.complex.cells[i].void}:
            lo, hi = spans.setdefault(region, ([math.inf] * 3, [-math.inf] * 3))
            for loop in f.loops:
                for point in loop:
                    for k in range(3):
                        lo[k], hi[k] = min(lo[k], point[k]), max(hi[k], point[k])
    return {r: min(h - l for l, h in zip(*spans[r])) * 1e-12 if r in spans else whole for r in plan.regions}


def step_count(times, maximum_step) -> int:
    """The solver's steps between the stored ``times``, each at most ``maximum_step`` (s; None: one step each)."""
    return sum(_steps(b - a, maximum_step) for a, b in zip(times, times[1:]))


def _steps(length, maximum_step) -> int:
    """Equal steps of at most ``maximum_step`` over ``length``; an excess of rounding size adds no step."""
    return 1 if maximum_step is None else max(1, math.ceil(length / maximum_step * (1 - 1e-12)))


def solver_times(times, maximum_step):
    """``(every time the solver visits, the index of each stored time)``: every stored interval is divided into
    equal steps of at most ``maximum_step``; the stored times are kept as given."""
    out, index = [float(times[0])], [0]
    for a, b in zip(times, times[1:]):
        out += np.linspace(a, b, _steps(b - a, maximum_step) + 1)[1:-1].tolist() + [float(b)]
        index.append(len(out) - 1)
    return np.array(out), np.array(index)


def _warn_steps(doc, plan, comp, times):
    """W-STEP-UNBOUNDED: the stored times are the time steps, beside the step the diffusion calls for."""
    from physmat.units import Diagnostic
    materials = doc.si["materials"]
    thickness = region_thickness(plan, comp)
    diffusion = {r: thickness[r] ** 2 / float(np.max(materials[m]["diffusion_coefficient"]))
                 for r, m in plan.regions.items() if not materials[m].get("impermeable")}
    region = min(diffusion, key=diffusion.get)
    longest = max(b - a for a, b in zip(times, times[1:]))
    advised = diffusion[region] / STEPS_PER_DIFFUSION_TIME
    found = Diagnostic("W-STEP-UNBOUNDED", "study.time.maximum_step",
                       f"no maximum_step: the stored times are the time steps, the longest {longest:.3g} s. The "
                       f"shortest diffusion time (thickness^2 / D) is {diffusion[region]:.3g} s, in region {region}; "
                       f"give a maximum_step of about {advised:.2g} s or less (1/{STEPS_PER_DIFFUSION_TIME} of it), and "
                       "shorter for accuracy at times much earlier than that")
    if not any(d.code == found.code for d in doc.diagnostics):
        doc.diagnostics.append(found)


def validate_moisture3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f'{DIFFUSION} and {STRESS} read format 0.3 documents only ("openphysics": "0.3")', "openphysics",
                "E-FORMAT")
    doc.sole_physics()
    name, p, kind = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    thermal = [k for k in ("temperature", "stress_free_temperature") if k in p]
    if len(thermal) == 1:
        missing = {"temperature": "stress_free_temperature", "stress_free_temperature": "temperature"}[thermal[0]]
        _refuse(f"{path}.{missing}: temperature and stress_free_temperature are given together", f"{path}.{missing}",
                "E-KEY-MISSING")
    times = tt3.study_times(doc)
    step = doc.si["study"].get("maximum_step")
    steps = step_count(times, step)
    if steps > MAXIMUM_STEPS:
        _refuse(f"study.time.maximum_step: {steps:,} time steps; {kind} takes at most {MAXIMUM_STEPS:,}. Give a longer "
                "maximum_step or shorter study times.", "study.time.maximum_step")
    plan = t3._plan(doc, kind)
    comp = doc.component
    _check_materials(doc, plan, kind, bool(thermal))
    anisotropic3d.check_axes(doc, plan, path, expansion=kind == DIFFUSION or bool(thermal),
                             directional=directional_regions(doc, plan.regions), records=kind == STRESS,
                             turns="a diffusion_coefficient of three values" + (
                                 " and orthotropic materials" if kind == STRESS else ""))
    prescribed = p.get("prescribed_relative_humidity") or {}
    if not prescribed:
        _refuse(f"{path}.prescribed_relative_humidity: give the humidity of at least one outer face, such as "
                "{\"z1\": \"85 %\"}; a sealed body stays as it is", f"{path}.prescribed_relative_humidity",
                "E-KEY-MISSING")
    for key in prescribed:
        tt3._check_name(plan, comp, key, f"{path}.prescribed_relative_humidity.{key}", "A prescribed humidity")
    for tag, (free, total) in sorted(t3.default_boundaries(plan, comp, list(prescribed), path).items()):
        if free:
            where = f"{path}.prescribed_relative_humidity.{tag}"
            words = (f"boundary {tag!r} has {SEALED}" if free == total else
                     f"boundary {tag!r} is partly sealed: {free} of {total} faces have no humidity")
            if not any(d.path == where for d in doc.diagnostics):
                doc.diagnostics.append(Diagnostic("I-DEFAULT-BOUNDARY", where, words))
    if kind == STRESS:
        if not p.get("supports"):
            _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                    "E-KEY-MISSING")
        for boundary in p["supports"]:
            m3._check_name(plan, comp, boundary, f"{path}.supports.{boundary}", "A support")
        m3.support_notes(doc, plan, comp, list(p["supports"]), path)
    if step is None:
        _warn_steps(doc, plan, comp, times)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solver inputs

def _permeable_faces(mesh, sealed):
    """The outer faces of the permeable tetrahedra, as sorted node triples."""
    keep = ~np.isin(np.asarray(mesh.regions), [list(mesh.region_names).index(r) for r in sealed])
    tets = np.asarray(mesh.tets)[keep]
    faces = np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3), axis=1)
    return {tuple(f) for f in faces.tolist()}


def humidity_faces(doc, mesh, built, sealed) -> dict:
    """``{name: its mesh faces on permeable regions}`` of ``prescribed_relative_humidity``; a name without one is
    refused."""
    name, p, _kind = _entry(doc)
    base = f"physics.{name}.prescribed_relative_humidity"
    open_faces = _permeable_faces(mesh, sealed) if sealed else None
    out = {}
    for key in p["prescribed_relative_humidity"]:
        where = f"{base}.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        if open_faces is not None:
            keep = np.array([tuple(f) in open_faces for f in np.sort(faces, axis=1).tolist()])
            if not keep.any():
                _refuse(f"{where}: every face of {key} belongs to an impermeable region, which takes up no moisture; "
                        "give the humidity on a face of a permeable one", where)
            faces = faces[keep]
        out[key] = faces
    return out


def humidity_nodes(doc, mesh, built, sealed, selected=None) -> dict:
    """``{node: relative humidity}`` of ``prescribed_relative_humidity``. A name acts on its faces of permeable
    regions (``selected``, ``humidity_faces`` when already read); two names that give a shared node different humidities
    are refused."""
    name, p, _kind = _entry(doc)
    base = f"physics.{name}.prescribed_relative_humidity"
    out, holder = {}, {}
    for key, faces in (selected or humidity_faces(doc, mesh, built, sealed)).items():
        value = p["prescribed_relative_humidity"][key]
        for node in np.unique(faces).tolist():
            if node in out and out[node] != float(value):
                _refuse(f"{base}.{key}: {holder[node]} and {key} share nodes and give them different humidities; choose "
                        "faces that do not touch, or give both the same humidity.", f"{base}.{key}")
            out[node] = float(value)
            holder.setdefault(node, key)
    return dict(sorted(out.items()))


def diffusion_inputs(doc, mesh, built) -> dict:
    """The keyword arguments of ``galerkin.moisture3d.solve_transient_moisture_3d`` besides the times."""
    _name, p, _kind = _entry(doc)
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    sealed = impermeable_regions(doc, table)
    axes = anisotropic3d.region_axes(doc, table, directional_regions(doc, table))

    def value(region, key):
        given = materials[table[region]][key]
        if key != "diffusion_coefficient" or region not in axes:
            return float(given)
        return anisotropic3d.along_axes(given, axes[region])
    out = {key: {r: value(r, key) for r in table if r not in sealed} for key in DIFFUSION_KEYS}
    out["initial_relative_humidity"] = float(p["initial_relative_humidity"])
    out["prescribed_relative_humidity"] = humidity_nodes(doc, mesh, built, sealed)
    out["impermeable_regions"] = sealed or None
    return out


def stress_inputs(doc, mesh, fixed) -> dict:
    """The keyword arguments of ``galerkin.moisture3d.solve_hygrothermal_elasticity_3d`` besides the humidity and
    the solver options."""
    _name, p, _kind = _entry(doc)
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    sealed = impermeable_regions(doc, table)
    out = {key: {r: float(materials[m][key]) for r, m in table.items() if r not in sealed}
           for key in ("saturated_moisture_concentration", SWELLING)}
    out.update(impermeable_regions=sealed or None,
               stress_free_relative_humidity=float(p.get("stress_free_relative_humidity", 0.0)),
               prescribed_displacement=fixed, **anisotropic3d.elastic_kwargs(doc, table))
    if "temperature" in p:
        out.update(stress_free_temperature=float(p["stress_free_temperature"]),
                   linear_expansion_coefficient=anisotropic3d.expansion(doc, table))
    return out


def free_strain_scale(mesh, humidity, kwargs, temperature=None) -> float:
    """The size of the nodal forces the swelling and the temperature set up: max over tetrahedra of
    |C eps| V^(2/3), the largest stress component of the free strain eps of the tetrahedron's mean state."""
    from galerkin.anisotropic_material import isotropic_elasticity_tensor
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    sealed = kwargs["impermeable_regions"] or ()
    change = np.asarray(humidity)[np.asarray(mesh.tets)].mean(axis=1) - kwargs["stress_free_relative_humidity"]
    volume = np.abs(np.asarray(mesh.volumes(), dtype=float)) ** (2 / 3)
    diagonal = np.array([1.0, 1, 1, 0, 0, 0])
    largest = 0.0
    for i, r in enumerate(names):
        mine = regions == i
        if not mine.any():
            continue
        tensor = (kwargs["elasticity_tensor"][r] if "elasticity_tensor" in kwargs else isotropic_elasticity_tensor(
            youngs_modulus=kwargs["youngs_modulus"][r], poisson_ratio=kwargs["poisson_ratio"][r]))
        swelling = 0.0 if r in sealed else (kwargs[SWELLING][r] * kwargs["saturated_moisture_concentration"][r])
        strain = np.outer(change[mine] * swelling, diagonal)
        if temperature is not None:
            strain = strain + ((temperature - kwargs["stress_free_temperature"])
                               * (kwargs["linear_expansion_coefficient"][r] * (1 if "elasticity_tensor" in kwargs
                                                                               else diagonal)))
        largest = max(largest, float(np.max(np.abs(strain @ tensor).max(axis=1) * volume[mine])))
    return largest


# ----------------------------------------------------------------------------- running

def check_size(doc, mesh, quadratic=None):
    """Refuse, before any solve, a run over the bounds on the humidity history (time steps x nodes), the elastic
    system and the stored solid history."""
    _name, _p, kind = _entry(doc)
    times = doc.si["study"]["time"]
    steps, n = step_count(times, doc.si["study"].get("maximum_step")) + 1, int(mesh.num_nodes)
    if steps * n > MAXIMUM_VALUES:
        _refuse(f"{steps:,} time steps × {n:,} nodes = {steps * n:,} humidity values; the limit is {MAXIMUM_VALUES:,}. "
                "Use a longer study.time.maximum_step or a larger mesh.element_size.", "study.time.maximum_step",
                "E-MESH-COUNT")
    if kind != STRESS:
        return
    m3.check_size(mesh, quadratic=quadratic)
    s, t = len(times), int(mesh.num_tets)
    dofs = n if quadratic is None else int(quadratic.num_nodes)
    values = s * (6 * dofs + 19 * t)
    if values > MAXIMUM_SOLID_VALUES:
        _refuse(f"mesh.element_size: {s} times × ({dofs:,} nodes × 6 + {t:,} tetrahedra × 19) = {values:,} stored "
                f"displacement, reaction, strain and stress values; the limit is {MAXIMUM_SOLID_VALUES:,}. Use fewer "
                "study times or a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")


def run_moisture3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def _accepted(doc, mesh, name):
    doc.validate()
    if doc.sole_physics()[1].get("type") not in TYPES:
        raise DocumentError(f"{name} takes a {DIFFUSION} or {STRESS} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    return (doc, *t3._accept(doc, mesh, builder="build_thermal3d_mesh"))


def solve_moisture3d(doc, mesh, verbose=True):
    """Solve a ``moisture.transient3d`` or ``mechanics.hygrothermal3d`` document on an existing mesh:
    ``build_thermal3d_mesh``'s result for the document, or that mesh read back by ``mesh3d_from_arrays``. The
    result is ``simcase.run``'s, bit for bit, with no mesh time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_moisture3d")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_moisture3d(doc, mesh) -> None:
    """Refuse a ``moisture.transient3d`` or ``mechanics.hygrothermal3d`` document on a mesh as ``run`` refuses it
    before the solve: the size bounds, the humidity's faces, and for the stresses the supports and the
    rigid-motion rule. Nothing is solved."""
    _prepare(*_accepted(doc, mesh, "check_moisture3d"))


def _prepare(doc, mesh, route, built):
    """Everything ``run`` checks and builds on the mesh before a solve: ``(diffusion keywords, stress keywords or
    None, supports, axes, ten-node mesh or None)``."""
    kind = _entry(doc)[2]
    quadratic = supports = axes = stress_kwargs = None
    if kind == STRESS and m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
    check_size(doc, mesh, quadratic)
    if kind == STRESS:
        fixed, supports, axes = m3.support_inputs(doc, mesh, built)
        m3.check_rigid_motions(doc, mesh, fixed, route)
        if quadratic is not None:
            fixed, supports, axes = m3.support_inputs(doc, mesh, built, quadratic)
        stress_kwargs = stress_inputs(doc, mesh, fixed)
    return diffusion_inputs(doc, mesh, built), stress_kwargs, supports, axes, quadratic


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.moisture3d import solve_transient_moisture_3d
    name, p, kind = _entry(doc)
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    kwargs, stress_kwargs, supports, axes, quadratic = _prepare(doc, mesh, route, built)
    if kind == STRESS:
        mesh3d_locking.warn(doc, mesh if quadratic is None else quadratic, stress_kwargs["prescribed_displacement"],
                            "use element_order 2" if quadratic is None else m3.THIN_PLATE)
    times, stored = solver_times(doc.si["study"]["time"], doc.si["study"].get("maximum_step"))
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        history = solve_transient_moisture_3d(mesh, time=times, **kwargs)
    except ValueError as exc:
        raise DocumentError(f"{path}: the moisture solve failed: {exc}", path=path, code="E-CONTRACT") from exc
    if not (np.isfinite(history.relative_humidity).all() and np.isfinite(history.moisture_mass).all()):
        _refuse(f"{path}: the relative humidity is not finite; check diffusion_coefficient, "
                "saturated_moisture_concentration and the times", path, "E-DOMAIN")
    coarse = _warn_resolution(doc, mesh, built, history, stored, kwargs)
    diffusion = _Stored(history, stored, kwargs["prescribed_relative_humidity"], len(times) - 1)
    solids = None
    if kind == STRESS:
        solids = _solve_stress(name, mesh if quadratic is None else quadratic, mesh, diffusion.relative_humidity,
                               stress_kwargs, None if "temperature" not in p else float(p["temperature"]))
        if quadratic is None:
            resolved = [k for k, t in enumerate(diffusion.time) if float(t - diffusion.time[0]) not in coarse]
            _note_stiff_cells(doc, mesh, solids, resolved, diffusion.relative_humidity, stress_kwargs, p.get("temperature"))
    timings = {"mesh": t_mesh, "solve": time.perf_counter() - t0}
    if solids is None:
        result = Moisture3DRunResult(doc, mesh, route, built, diffusion, timings)
    else:
        result = Hygrothermal3DRunResult(doc, mesh, route, built, diffusion, timings, solids, supports, axes, quadratic)
    w = result.permeable_humidity()
    printed = [doc.summary(),
               f"moisture: {len(stored)} stored times, {len(times) - 1} time steps, {mesh.num_nodes} nodes; relative "
               f"humidity {w.min():.6g} to {w.max():.6g}; moisture mass {diffusion.moisture_mass[0]:.6g} kg to "
               f"{diffusion.moisture_mass[-1]:.6g} kg"]
    if solids is not None:
        vm = result.von_mises_stress
        k, t = np.unravel_index(int(np.argmax(vm)), vm.shape)
        swelling = {r: 0.0 if r in (stress_kwargs["impermeable_regions"] or ()) else
                    stress_kwargs[SWELLING][r] * stress_kwargs["saturated_moisture_concentration"][r] for r in mesh.region_names}
        stress_maxima.note(doc, mesh, {"linear_expansion_coefficient": swelling, **{
            key: stress_kwargs[key] for key in ("youngs_modulus", "poisson_ratio", "elasticity_tensor", "prescribed_displacement")
            if key in stress_kwargs}}, vm[k])
        printed.append(f"largest von Mises stress {float(vm[k, t]):.6g} Pa at t = {float(diffusion.time[k]):.6g} s, "
                       f"tetrahedron {int(t)}")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _warn_resolution(doc, mesh, built, history, stored, kwargs):
    """W-EXPOSURE-MESH, and W-STEP-UNBOUNDED for a given maximum_step: the uptake the run does not resolve. Returns the
    times (s from the first) at which the mesh is too coarse for it."""
    from . import _moisture_resolution
    faces = humidity_faces(doc, mesh, built, kwargs["impermeable_regions"] or [])
    faces = np.unique(np.sort(np.concatenate(list(faces.values())), axis=1), axis=0)
    found = _moisture_resolution.resolutions(mesh, history, stored, faces, kwargs)
    _moisture_resolution.warn(doc, found, maximum_step=doc.si["study"].get("maximum_step"), stress=_entry(doc)[2] == STRESS,
                              linear=m3.element_order(doc) == 1)
    return {r.time for r in found if r.coarse_mesh}


def _note_stiff_cells(doc, mesh, solids, resolved, histories, kwargs, temperature):
    """W-P1-LOCKING at the study time with the largest stress among the ``resolved`` ones: where the uptake is not resolved
    the stress jumps for that reason, which W-EXPOSURE-MESH has told."""
    from . import _stiff_cells
    k = max(resolved, key=lambda i: float(np.max(np.abs(solids[i].stress))), default=None)
    if k is None:
        return
    names, sealed = list(mesh.region_names), kwargs["impermeable_regions"] or ()
    regions, tets, free = np.asarray(mesh.regions), np.asarray(mesh.tets), {}
    for i, r in enumerate(names):
        if not (regions == i).any():
            continue
        change = np.abs(histories[k][tets[regions == i]] - kwargs["stress_free_relative_humidity"]).max()
        swelling = 0.0 if r in sealed else kwargs[SWELLING][r] * kwargs["saturated_moisture_concentration"][r] * change
        strain = swelling * np.array([1.0, 1, 1, 0, 0, 0])
        if temperature is not None:
            value = np.asarray(kwargs["linear_expansion_coefficient"][r], dtype=float)
            heating = float(temperature) - kwargs["stress_free_temperature"]
            strain = np.abs(strain) + np.abs(heating * (value if value.ndim else value * np.array([1.0, 1, 1, 0, 0, 0])))
        free[r] = strain
    if any(np.any(v) for v in free.values()):
        _stiff_cells.note(doc, mesh, solids[k], kwargs, "mesh.element_size", "element_order 2",
                          scale=_stiff_cells.held_stress(kwargs, free))


def _solve_stress(name, space, mesh, histories, kwargs, temperature) -> list:
    """One galerkin ``Elasticity3DResult`` per stored humidity."""
    from galerkin.moisture3d import solve_hygrothermal_elasticity_3d
    path = f"physics.{name}"
    quadratic = space is not mesh
    nonfinite = (f"{path}: the free strain or the elastic solve is not finite; check {SWELLING}, "
                 "saturated_moisture_concentration, youngs_modulus and the temperatures")
    heat = {} if temperature is None else {"temperature": np.full(space.num_nodes, temperature)}
    fallback = 3 * space.num_nodes <= (m3.MAXIMUM_FACTORED_UNKNOWNS_P2 if quadratic else m3.MAXIMUM_FACTORED_UNKNOWNS)
    solids = []
    for humidity in histories:
        with np.errstate(over="ignore", invalid="ignore"):
            scale = free_strain_scale(mesh, humidity, kwargs, temperature)
        if not np.isfinite(scale):
            _refuse(nonfinite, path, "E-DOMAIN")
        try:
            solid = solve_hygrothermal_elasticity_3d(space, relative_humidity=humidity, direct_fallback=fallback, **heat,
                                                     **kwargs)
        except ValueError as exc:
            if "direct_fallback is off" in str(exc):
                (m3._refuse_unsolved_p2 if quadratic else m3._refuse_unsolved)(space, exc)
            if "nonfinite" in str(exc) or "floating-point range" in str(exc):
                _refuse(nonfinite, path, "E-DOMAIN")
            raise DocumentError(f"{path}: the elastic solve failed: {exc}", path=path, code="E-CONTRACT") from exc
        with np.errstate(over="ignore", invalid="ignore"):
            finite = all(np.isfinite(np.asarray(a)).all() for a in
                         (solid.displacement, solid.stress, solid.strain, solid.reaction_force))
        if not finite:
            _refuse(nonfinite, path, "E-DOMAIN")
        m3._check_solved(name, solid, kwargs["prescribed_displacement"], scale)
        solids.append(solid)
    return solids


# ----------------------------------------------------------------------------- the results

class _Stored:
    """The stored times of galerkin's moisture history; the inward rates are means over the stored intervals, so
    the mass balance holds between stored times."""

    def __init__(self, history, stored, prescribed, steps):
        self.time = np.asarray(history.time)[stored]
        self.relative_humidity = np.asarray(history.relative_humidity)[stored]
        self.moisture_mass = np.asarray(history.moisture_mass)[stored]
        self.exposure_mass = float(history.exposure_mass)
        self.prescribed = prescribed
        self.steps = steps
        rate, dt = np.asarray(history.inward_moisture_mass_rate), np.diff(np.asarray(history.time))
        self.inward_moisture_mass_rate = np.stack(
            [rate[a] if b == a + 1 else dt[a:b] @ rate[a:b] / dt[a:b].sum() for a, b in zip(stored, stored[1:])])

    def mass_imbalance(self):
        """kg per stored time: the change of the absorbed mass less the exposure and the inflow (``MASS_BALANCE``)."""
        inflow = np.diff(self.time) * self.inward_moisture_mass_rate.sum(axis=1)
        change = self.moisture_mass - self.moisture_mass[0]
        return change - np.concatenate([[0.0], self.exposure_mass + np.cumsum(inflow)])


class Moisture3DRunResult:
    """The result of a ``moisture.transient3d`` run: the mesh (``galerkin.Mesh3D``, metres) and, at the study times,
    ``relative_humidity`` (S, N), ``moisture_mass`` (S,) kg and ``inward_moisture_mass_rate`` (S-1, N) kg/s."""

    kind = DIFFUSION

    def __init__(self, doc, mesh, route, built, diffusion, timings):
        self.doc = doc
        self.mesh = mesh
        self.route = route
        self.built = built
        self.diffusion = diffusion
        self.timings = timings
        self.log = []

    @property
    def result_format(self):
        return RESULT_FORMATS[self.kind]

    @property
    def field_layout(self):
        return FIELD_LAYOUTS[self.kind]

    @property
    def time(self):
        return self.diffusion.time

    @property
    def relative_humidity(self):
        return self.diffusion.relative_humidity

    @property
    def moisture_mass(self):
        return self.diffusion.moisture_mass

    @property
    def exposure_mass(self) -> float:
        return self.diffusion.exposure_mass

    @property
    def inward_moisture_mass_rate(self):
        return self.diffusion.inward_moisture_mass_rate

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def saturated_moisture_concentration(self) -> dict:
        """kg/m^3 per region; 0 for an impermeable one."""
        materials, table = self.doc.si["materials"], t3._region_materials(self.doc, self.mesh)
        sealed = impermeable_regions(self.doc, table)
        return {r: 0.0 if r in sealed else float(materials[m]["saturated_moisture_concentration"])
                for r, m in table.items()}

    def permeable_humidity(self):
        """(S, n) relative humidity at the nodes of the permeable regions; it is 0 at every other node."""
        sealed = impermeable_regions(self.doc, t3._region_materials(self.doc, self.mesh))
        ids = [i for i, r in enumerate(self.mesh.region_names) if r not in sealed]
        return self.relative_humidity[:, np.unique(np.asarray(self.mesh.tets)[np.isin(self.mesh.regions, ids)])]

    def concentration_by_region(self):
        """``({region: (S,) largest}, {region: (S,) volume mean})`` in kg/m^3."""
        tets, regions = np.asarray(self.mesh.tets), np.asarray(self.mesh.regions)
        volume = np.abs(np.asarray(self.mesh.volumes(), dtype=float))
        largest, mean = {}, {}
        saturated = self.saturated_moisture_concentration()
        for i, r in enumerate(self.mesh.region_names):
            w = self.relative_humidity[:, tets[regions == i]]
            v = volume[regions == i]
            largest[r] = saturated[r] * w.max(axis=(1, 2))
            mean[r] = saturated[r] * (w.mean(axis=2) @ v) / v.sum()
        return largest, mean

    def arrays(self) -> dict:
        d = self.diffusion
        return {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
                "tetrahedra": np.asarray(self.tetrahedra, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "time": d.time, "relative_humidity": d.relative_humidity, "moisture_mass": d.moisture_mass,
                "inward_moisture_mass_rate": d.inward_moisture_mass_rate,
                "humidity_node_ids": np.array(list(d.prescribed), dtype=np.int64),
                "prescribed_relative_humidity": np.array(list(d.prescribed.values()), dtype=float)}

    def _axes_summary(self, table):
        """The material axes used, when a diffusion coefficient is given along them (else the stress part's own)."""
        turned = directional_regions(self.doc, table)
        if not turned:
            return {}
        if _entry(self.doc)[2] == STRESS:
            turned = list(dict.fromkeys(turned + anisotropic3d.orthotropic_regions(self.doc, table)))
        return {"material_axes": anisotropic3d.axes_entry(anisotropic3d.region_axes(self.doc, table, turned))}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, d = self.doc, self.diffusion
        name, p, kind = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": FIELDS[k][2], "components": FIELDS[k][3]} for k, a in arrays.items()}
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        volume, regions = self.mesh.volumes(), np.asarray(self.mesh.regions)
        largest, mean = self.concentration_by_region()
        w = self.permeable_humidity()
        step = doc.si["study"].get("maximum_step")
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(regions == i)),
                                  "volume": vo(float(volume[regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "transient", "time": ta(d.time.tolist(), "time")},
                  "time": ta(d.time.tolist(), "time"),
                  "maximum_step": None if step is None else vo(step, "time_step"), "time_steps": d.steps,
                  "initial_relative_humidity": vo(p["initial_relative_humidity"], "initial_relative_humidity"),
                  "prescribed_relative_humidity": {t: vo(v, "prescribed_relative_humidity")
                                                   for t, v in p["prescribed_relative_humidity"].items()},
                  "impermeable_regions": impermeable_regions(doc, table),
                  **self._axes_summary(table),
                  "minimum_relative_humidity": ta(w.min(axis=1).tolist(), "relative_humidity"),
                  "maximum_relative_humidity": ta(w.max(axis=1).tolist(), "relative_humidity"),
                  "maximum_moisture_concentration_by_region": {r: ta(v.tolist(), "moisture_concentration")
                                                               for r, v in largest.items()},
                  "mean_moisture_concentration_by_region": {r: ta(v.tolist(), "moisture_concentration")
                                                            for r, v in mean.items()},
                  "moisture_mass": ta(d.moisture_mass.tolist(), "moisture_mass"),
                  "exposure_mass": vo(d.exposure_mass, "exposure_mass"),
                  "inward_moisture_mass_rate": ta(d.inward_moisture_mass_rate.sum(axis=1).tolist(),
                                                  "inward_moisture_mass_rate"),
                  "moisture_mass_imbalance": ta(d.mass_imbalance().tolist(), "moisture_mass"),
                  "rate_sign": RATE_SIGN, "balance_equation": MASS_BALANCE,
                  "save_fields": doc.si["results"]["save_fields"]}
        self._stress_summary(result, arrays, table)
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def _stress_summary(self, result, arrays, table):
        """Nothing: a diffusion run has no stresses."""

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as ``thermal.transient3d`` writes them."""
        return tt3.Transient3DRunResult.save(self, outdir)


class Hygrothermal3DRunResult(Moisture3DRunResult):
    """The result of a ``mechanics.hygrothermal3d`` run: the moisture result and one galerkin ``Elasticity3DResult``
    per study time (``solids``). ``displacement`` and ``reaction_force`` are (S, N, 3), ``strain`` and ``stress``
    (S, T, 3, 3), ``von_mises_stress`` (S, T). At ``element_order`` 2 the node arrays of the solid and
    ``node_coordinates`` hold every ten-node dof, the mesh vertices first; the moisture arrays hold the vertices."""

    kind = STRESS

    def __init__(self, doc, mesh, route, built, diffusion, timings, solids, supports, axes, quadratic):
        super().__init__(doc, mesh, route, built, diffusion, timings)
        self.solids = solids
        self.supports = supports
        self.axes = axes
        self.quadratic = quadratic
        for key in ("displacement", "strain", "stress", "reaction_force"):
            setattr(self, key, np.stack([np.asarray(getattr(s, key), dtype=float) for s in solids]))
        self.von_mises_stress = np.stack([m3.von_mises(s) for s in self.stress])

    @property
    def field_layout(self):
        return FIELD_LAYOUTS[STRESS] if self.quadratic is None else FIELD_LAYOUT_P2

    @property
    def node_coordinates(self):
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets if self.quadratic is None else self.quadratic.tets

    def reaction_force_by_support(self) -> dict:
        """N per support and time, (S, 3) each, in document order: ``mechanics.thermoelastic3d``'s rule at every
        time."""
        if getattr(self, "_support_forces", None) is None:
            faces = {key: thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, key) for key in self.axes}
            split = m3.support_forces
            if self.quadratic is not None:
                faces = {key: m3.lift_faces(self.quadratic, f) for key, f in faces.items()}
                split = m3.support_forces_p2
            per_time = [split(self.node_coordinates, faces, self.axes, r) for r in self.reaction_force]
            self._support_forces = {key: np.stack([f[key] for f in per_time]) for key in self.axes}
        return {key: force.copy() for key, force in self._support_forces.items()}

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {**super().arrays(), "displacement": self.displacement, "strain": self.strain, "stress": self.stress,
                "von_mises_stress": self.von_mises_stress, "reaction_force": self.reaction_force,
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def _stress_summary(self, result, arrays, table):
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array

        def rows(values, quantity):
            return {"unit": ta([0.0], quantity)["unit"], "values": [ta(v, quantity)["values"] for v in values]}
        _name, p, _kind = _entry(self.doc)
        result["stress_free_relative_humidity"] = vo(p.get("stress_free_relative_humidity", 0.0),
                                                     "stress_free_relative_humidity")
        for key in ("temperature", "stress_free_temperature"):
            if key in p:
                result[key] = vo(p[key], key)
        result["element_order"] = m3.element_order(self.doc)
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["supports"] = dict(p["supports"])
        result.update({k: v for k, v in anisotropic3d.summary_entries(self.doc, table).items() if k not in result})
        result["prescribed_dofs"] = len(arrays["prescribed_components"])
        result["maximum_displacement"] = ta(np.linalg.norm(self.displacement, axis=2).max(axis=1).tolist(),
                                            "maximum_displacement")
        vm, regions = self.von_mises_stress, np.asarray(self.mesh.regions)
        result["maximum_von_mises_stress"] = ta(vm.max(axis=1).tolist(), "maximum_von_mises_stress")
        result["maximum_von_mises_stress_by_region"] = {
            r: ta(vm[:, regions == j].max(axis=1, initial=0.0).tolist(), "maximum_von_mises_stress")
            for j, r in enumerate(self.mesh.region_names)}
        k, t = np.unravel_index(int(np.argmax(vm)), vm.shape)
        centroid = np.asarray(self.mesh.nodes)[self.mesh.tets[t]].mean(axis=0)
        result["peak_von_mises_stress"] = {"value": vo(float(vm[k, t]), "maximum_von_mises_stress"),
                                           "time": vo(float(self.time[k]), "time"), "tetrahedron": int(t),
                                           "region": self.mesh.region_names[int(regions[t])],
                                           "centroid": ta(centroid.tolist(), "position")}
        result["reaction_force_by_support"] = {key: rows(v.tolist(), "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        result["reaction_force"] = rows(self.reaction_force.sum(axis=1).tolist(), "reaction_force")
        free = np.ones(self.reaction_force.shape[1:], dtype=bool)
        free[arrays["prescribed_node_ids"], arrays["prescribed_components"]] = False
        result["maximum_residual_force"] = ta(
            [float(np.abs(np.asarray(s.residual_force))[free].max(initial=0.0)) for s in self.solids],
            "maximum_residual_force")
        result["mechanical_reaction_sign"] = m3.REACTION_SIGN


def summary_moisture3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, kind = _entry(doc)
    comp = doc.component
    where = f"physics.{name}"
    times, step = doc.si["study"]["time"], doc.si["study"].get("maximum_step")
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    humidity = t3.plain(f"{t} {_authored(doc, f'{where}.prescribed_relative_humidity.{t}')}"
                        for t in p["prescribed_relative_humidity"])
    sealed = [m for m, v in doc.si["materials"].items() if v.get("impermeable")]
    what = "moisture diffusion" + (", then swelling stress at every study time," if kind == STRESS else "")
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: {what} on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  initial_relative_humidity {_authored(doc, f'{where}.initial_relative_humidity')}; "
           f"prescribed_relative_humidity {humidity}; other exterior faces sealed",
           "  impermeable materials: " + (t3.plain(sealed) if sealed else "none"),
           f"  {len(times)} study times from {times[0]:.6g} s to {times[-1]:.6g} s, "
           + (f"{step_count(times, step)} time steps of at most {step:.6g} s" if step is not None else
              "which are also the time steps (no maximum_step)")]
    turned = directional_regions(doc, t3._plan(doc).regions)
    if turned:
        out.append("  regions with a diffusion coefficient along the material axes: "
                   f"{anisotropic3d.shown_axes(doc, turned)}")
    if kind == STRESS:
        if "temperature" in p:
            out.append(f"  temperature {_authored(doc, f'{where}.temperature')}; stress_free_temperature "
                       f"{_authored(doc, f'{where}.stress_free_temperature')}")
        out.append(f"  supports {t3.plain(f'{k} {v}' for k, v in p['supports'].items())}; other exterior faces "
                   "traction free")
        out += anisotropic3d.text_lines(doc)
    layout = FIELD_LAYOUT_P2 if kind == STRESS and m3.element_order(doc) == 2 else FIELD_LAYOUTS[kind]
    out.append(f"  result: {RESULT_FORMATS[kind]}; layout: {layout}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="moisture3d", types=frozenset(TYPES), precedence=78, validate=validate_moisture3d, run=run_moisture3d,
    summary=summary_moisture3d, result_types=(Moisture3DRunResult, Hygrothermal3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for the moisture kinds",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
