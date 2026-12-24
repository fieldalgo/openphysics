# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.darcy2d``, ``flow.darcy_transient2d`` and ``mechanics.poroelasticity2d``: 2D porous media (headless).

Format 0.3 documents for ``galerkin.porous_flow.solve_darcy`` (steady), ``solve_transient_darcy`` and
``galerkin.poroelasticity.solve_poroelasticity`` (quasi-static Biot, plane strain, Taylor–Hood), per metre of
depth. Two geometry forms:

- a rectangle (``geometry.domain`` with ``mesh.subdivision_count [nx, ny]``; the structured grid of
  ``galerkin.rectangle_mesh``, sides ``left``, ``right``, ``bottom``, ``top``), whose material properties are on the
  physics entry, as every rectangle document gives them;
- one version 1 ``2d`` component (regions, holes, ``boundary_tags``; ``mesh.element_size`` on the region route),
  whose regions take their properties from ``materials.<m>``.

Boundary values are ``{tag: value}``. In the transient kinds a value is a constant or a time table
``{"waveform": "table", "time": {..}, "values": {..}}``: linear between its points and held at both ends, as
``em.transient_eddy2d``'s drives. A permeability is one value (isotropic) or a tagged array ``[k_xx, k_yy, k_xy]``
(a symmetric tensor). The engines' own refusals come after meshing as ``E-CONTRACT`` at the physics entry.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

DARCY = "flow.darcy2d"
TRANSIENT = "flow.darcy_transient2d"
BIOT = "mechanics.poroelasticity2d"
TYPES = (DARCY, TRANSIENT, BIOT)
RESULT_FORMATS = {t: f"{t}-result-v1" for t in TYPES}
SCHEMES = ("bdf2", "backward_euler")
SIDES = ("left", "right", "bottom", "top")
COMPONENTS = ("x", "y")
MAXIMUM_TIMES = 20001
#: BDF2's uniform time grid: the steps may spread by this share of the largest (galerkin's own tolerance)
BDF2_UNIFORM_GRID = 1e-12
MAX_TRIANGLES = 400_000
#: material properties each type reads (a rectangle gives them on the physics entry, regions in materials.<m>)
MATERIAL_KEYS = {DARCY: ("permeability", "dynamic_viscosity"),
                 TRANSIENT: ("permeability", "dynamic_viscosity", "storage_coefficient"),
                 BIOT: ("permeability", "dynamic_viscosity", "storage_coefficient", "youngs_modulus", "poisson_ratio",
                        "biot_coefficient")}
OPTIONAL_MATERIAL_KEYS = ("fluid_mass_density",)
BOUNDARY_KEYS = {DARCY: ("prescribed_pore_pressure", "inward_volumetric_flux"),
                 TRANSIENT: ("prescribed_pore_pressure", "inward_volumetric_flux"),
                 BIOT: ("prescribed_pore_pressure", "inward_volumetric_flux", "prescribed_displacement", "traction")}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _value_slots(pattern, quantity, timed):
    """A boundary value: a constant, or in a transient kind a time table."""
    if not timed:
        return [{"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"]}]
    return [{"pattern": pattern, "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV", "OBJECT"]},
            {"pattern": f"{pattern}.waveform", "kind": "enum", "values": ["table"], "required": True},
            {"pattern": f"{pattern}.time", "kind": "quantity", "quantity": "time", "forms": ["TA"], "required": True},
            {"pattern": f"{pattern}.values", "kind": "quantity", "quantity": quantity, "forms": ["TA"],
             "required": True}]


def _type_slots(kind):
    p = "physics.*{" + kind + "}"
    timed = kind != DARCY

    def q(key, quantity, forms=("QS", "AV"), slot_kind="quantity", **extra):
        return {"pattern": f"{p}.{key}", "kind": slot_kind, "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           # a rectangle gives its material on the physics entry; regions take it from materials.<m>
           q("permeability", "permeability", ("QS", "AV", "TA"), slot_kind="material_property"),
           q("dynamic_viscosity", "dynamic_viscosity", slot_kind="material_property"),
           q("fluid_mass_density", "fluid_mass_density", slot_kind="material_property"),
           obj("prescribed_pore_pressure"), *_value_slots(f"{p}.prescribed_pore_pressure.*", "prescribed_pore_pressure",
                                                          timed),
           obj("inward_volumetric_flux"), *_value_slots(f"{p}.inward_volumetric_flux.*", "inward_volumetric_flux",
                                                        timed),
           q("fluid_source_density", "fluid_source_density", ("QS", "AV", "OBJECT"), default=None,
             default_reason="absent: no fluid source (no value is assumed)"),
           q("fluid_source_density.*", "fluid_source_density"),
           q("gravitational_acceleration", "gravitational_acceleration", ("SL", "TA"), default=None,
             default_reason="absent: no gravity in the Darcy flux"),
           refused("outward_volumetric_flux", "inputs are inward_: write inward_volumetric_flux (positive into the "
                                              "body)", "E-KEY-UNKNOWN"),
           refused("prescribed_pressure", "the pressure of a porous medium is its pore_pressure: write "
                                          "prescribed_pore_pressure", "E-KEY-UNKNOWN")]
    if kind == DARCY:
        out += [{"pattern": f"{p}.element_order", "kind": "enum", "values": [1, 2], "default": 1,
                 "default_reason": "linear (P1) pressure"},
                refused("storage_coefficient", f"{DARCY} is steady; a storage term is {TRANSIENT}"),
                refused("initial_pore_pressure", f"{DARCY} is steady; an initial state is {TRANSIENT}"),
                refused("time_integration", f"{DARCY} is steady; a time integration is {TRANSIENT}")]
    else:
        out += [q("storage_coefficient", "storage_coefficient", slot_kind="material_property"),
                q("initial_pore_pressure", "initial_pore_pressure", default=None,
                  default_reason="absent: 0 Pa at the first time"),
                {"pattern": f"{p}.time_integration", "kind": "enum", "values": list(SCHEMES), "default": "bdf2",
                 "default_reason": "second-order backward differences (one backward Euler step first)"}]
    if kind == TRANSIENT:
        out += [{"pattern": f"{p}.element_order", "kind": "enum", "values": [1, 2], "default": 1,
                 "default_reason": "linear (P1) pressure"}]
    if kind == BIOT:
        out += [q("youngs_modulus", "youngs_modulus", slot_kind="material_property"),
                q("poisson_ratio", "poisson_ratio", ("BD", "AV"), slot_kind="material_property"),
                q("biot_coefficient", "biot_coefficient", ("BD", "AV"), slot_kind="material_property"),
                {"pattern": f"{p}.plane", "kind": "enum", "values": ["strain"], "default": "strain",
                 "default_reason": "plane strain (the only plane form of the engine)"},
                obj("prescribed_displacement", required=True), obj("prescribed_displacement.*"),
                obj("traction"), obj("traction.*"),
                q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
                  default_reason="absent: no body force (no value is assumed)"),
                refused("element_order", f"{BIOT} is Taylor–Hood (P2 displacement, P1 pressure); it takes no "
                                         "element_order"),
                refused("gauge_pressure", "a pore-pressure document loads its skeleton by traction; give the "
                                          "traction")]
        for c in COMPONENTS:
            out += _value_slots(f"{p}.prescribed_displacement.*.{c}", "prescribed_displacement", True)
            out += _value_slots(f"{p}.traction.*.{c}", "traction", True)
    return out


def porous_slots():
    """The physics slots of the three kinds (``simcase.slots``), data only."""
    out = []
    for kind in TYPES:
        out += _type_slots(kind)
    reads = {kind: [*MATERIAL_KEYS[kind], *OPTIONAL_MATERIAL_KEYS] for kind in TYPES}
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": reads},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of porous-media documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of porous-media documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of porous-media documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    if isinstance(g, dict) and "components" in g:
        comps = g.get("components")
        if not isinstance(comps, dict) or len(comps) != 1:
            return ("geometry", "a porous-media document takes one version 1 component of dimension 2d, or a "
                                "rectangle")
        (cname, comp), = comps.items()
        if not isinstance(comp, dict) or comp.get("dimension") != "2d":
            return (f"geometry.components.{cname}.dimension", "a porous-media document takes a 2d component "
                    "(plane strain and planar flow per metre of depth; axisymmetric forms are not part of this "
                    "release)")
    return None


# ----------------------------------------------------------------------------- tables

def value_of(spec):
    """A boundary value as the engine takes it: a number (a constant) or a callable t -> value (SI)."""
    if not isinstance(spec, dict):
        return float(spec)
    times = np.asarray(spec["time"], dtype=float)
    values = np.asarray(spec["values"], dtype=float)

    def table(t):
        return float(np.interp(float(t), times, values))           # held at both ends
    return table


def _check_value(spec, where):
    if not isinstance(spec, dict):
        if not np.isfinite(float(spec)):
            _refuse(f"{where}: the value is finite", where, "E-DOMAIN")
        return
    extra = sorted(set(spec) - {"waveform", "time", "values"})
    if extra:
        _refuse(f"{where}.{extra[0]}: a table takes waveform, time and values", f"{where}.{extra[0]}",
                "E-KEY-UNKNOWN")
    t, v = list(spec["time"]), list(spec["values"])
    if len(t) < 2 or len(t) != len(v):
        _refuse(f"{where}.values: a table gives at least two points and one value per time ({len(t)} times, "
                f"{len(v)} values)", f"{where}.values", "E-VALUE-FORM")
    if any(isinstance(x, (list, tuple)) for x in v):
        _refuse(f"{where}.values: one number per time", f"{where}.values", "E-VALUE-FORM")
    if any(not (b > a) for a, b in zip(t, t[1:])):
        _refuse(f"{where}.time: the table's times increase strictly", f"{where}.time", "E-DOMAIN")


# ----------------------------------------------------------------------------- the document

def _entry(doc):
    name, p, path = common.entry(doc)
    return name, p, path, p["type"]


def is_rectangle(doc) -> bool:
    """A rectangle document: the flat block, or a homogeneous version 1 2d component compiled to it."""
    return doc.geometry_flat is not None or not doc.is_version_1


def _rectangle(doc, kind):
    from .steady_boundary_contract import rect_geometry_03
    base, flat, _depth = rect_geometry_03(doc)
    dom = flat["domain"]
    extra = sorted(set(dom) - {"xmin", "xmax", "ymin", "ymax"})
    if extra:
        _refuse(f"{base}.domain: unsupported keys {extra}; a {kind} rectangle is 2D", f"{base}.domain")
    for axis in "xy":
        if not doc.pm(f"{base}.domain.{axis}min") < doc.pm(f"{base}.domain.{axis}max"):
            _refuse(f"{base}.domain.{axis} extent: expected a positive extent (xmin < xmax, ymin < ymax)",
                    f"{base}.domain.{axis}max")
    mesh = doc.si.get("mesh") or {}
    if "subdivision_count" not in mesh:
        _refuse(f"mesh.subdivision_count: a {kind} rectangle needs [nx, ny] (regions take a version 1 component "
                "with mesh.element_size)", "mesh.subdivision_count", "E-KEY-MISSING")
    extra = sorted(set(doc.data.get("mesh") or {}) - {"subdivision_count"})
    if extra:
        _refuse(f"mesh: a {kind} rectangle takes subdivision_count only, got {extra}", f"mesh.{extra[0]}",
                "E-KEY-UNKNOWN")
    counts = mesh["subdivision_count"]
    if len(counts) != 2 or min(int(c) for c in counts) < 1:
        _refuse("mesh.subdivision_count: expected [nx, ny], each at least 1", "mesh.subdivision_count", "E-DOMAIN")
    if 2 * int(counts[0]) * int(counts[1]) > MAX_TRIANGLES:
        _refuse(f"mesh.subdivision_count: at most {MAX_TRIANGLES} triangles supported", "mesh.subdivision_count",
                "E-DOMAIN")
    if doc.data.get("materials"):
        _refuse(f"materials: a {kind} rectangle gives its material on the physics entry (regions take a version 1 "
                "component)", "materials")


def _material_record(values, where, kind):
    """Checks of one material's properties (SI)."""
    for key in MATERIAL_KEYS[kind]:
        if key not in values:
            _refuse(f"{where}.{key}: {kind} needs {key}", f"{where}.{key}", "E-KEY-MISSING")
    k = values["permeability"]
    if isinstance(k, (list, tuple)):
        if len(k) != 3:
            _refuse(f"{where}.permeability: a tensor is [k_xx, k_yy, k_xy]", f"{where}.permeability", "E-VALUE-FORM")
        kxx, kyy, kxy = (float(v) for v in k)
        if not (kxx > 0 and kyy > 0 and kxx * kyy - kxy * kxy > 0):
            _refuse(f"{where}.permeability: a tensor [k_xx, k_yy, k_xy] must be positive definite",
                    f"{where}.permeability", "E-DOMAIN")
    elif not float(k) > 0:
        _refuse(f"{where}.permeability: must be > 0", f"{where}.permeability", "E-DOMAIN")
    if not float(values["dynamic_viscosity"]) > 0:
        _refuse(f"{where}.dynamic_viscosity: must be > 0", f"{where}.dynamic_viscosity", "E-DOMAIN")
    if "storage_coefficient" in MATERIAL_KEYS[kind] and not float(values["storage_coefficient"]) >= 0:
        _refuse(f"{where}.storage_coefficient: must not be negative", f"{where}.storage_coefficient", "E-DOMAIN")
    if kind == BIOT:
        if not float(values["youngs_modulus"]) > 0:
            _refuse(f"{where}.youngs_modulus: must be > 0", f"{where}.youngs_modulus", "E-DOMAIN")
        if not -1 < float(values["poisson_ratio"]) < 0.5:
            _refuse(f"{where}.poisson_ratio: must lie in (-1, 0.5)", f"{where}.poisson_ratio", "E-DOMAIN")
        if not 0 <= float(values["biot_coefficient"]) <= 1:
            _refuse(f"{where}.biot_coefficient: must lie in [0, 1]", f"{where}.biot_coefficient", "E-DOMAIN")
    if "fluid_mass_density" in values and not float(values["fluid_mass_density"]) >= 0:
        _refuse(f"{where}.fluid_mass_density: must not be negative", f"{where}.fluid_mass_density", "E-DOMAIN")


def _boundaries(doc, kind, p, path, allowed, interior=frozenset()):
    """The boundary keys' names and values, checked."""
    timed = kind != DARCY
    for key in ("prescribed_pore_pressure", "inward_volumetric_flux"):
        for tag, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{tag}"
            common.check_boundary_name(tag, at, allowed, None, what=key, interior=interior)
            if isinstance(value, dict) and not timed:
                _refuse(f"{at}: {DARCY} is steady; a time table belongs to {TRANSIENT}", at, "E-VALUE-FORM")
            _check_value(value, at)
    both = sorted(set(p.get("prescribed_pore_pressure") or {}) & set(p.get("inward_volumetric_flux") or {}))
    if both:
        _refuse(f"{path}.inward_volumetric_flux.{both[0]}: {both[0]!r} also has a prescribed_pore_pressure; give "
                "each boundary one flow condition", f"{path}.inward_volumetric_flux.{both[0]}")
    if kind != BIOT:
        return
    held = p.get("prescribed_displacement") or {}
    if not held:
        _refuse(f"{path}.prescribed_displacement: name at least one support", f"{path}.prescribed_displacement",
                "E-KEY-MISSING")
    for key in ("prescribed_displacement", "traction"):
        for tag, spec in (p.get(key) or {}).items():
            at = f"{path}.{key}.{tag}"
            common.check_boundary_name(tag, at, allowed, None, what=key, interior=interior)
            extra = sorted(set(spec) - set(COMPONENTS))
            if extra:
                _refuse(f"{at}.{extra[0]}: the components are x and y", f"{at}.{extra[0]}", "E-KEY-UNKNOWN")
            if not spec:
                _refuse(f"{at}: give at least one component (x, y)", at, "E-KEY-MISSING")
            for c, value in spec.items():
                _check_value(value, f"{at}.{c}")
    for tag, spec in (p.get("traction") or {}).items():
        for c, value in spec.items():
            if c in (held.get(tag) or {}) and not (not isinstance(value, dict) and float(value) == 0.0):
                at = f"{path}.traction.{tag}.{c}"
                _refuse(f"{at}: {tag!r} also prescribes displacement component {c}; a traction on it may only be "
                        "a constant 0", at)


def _source_regions(doc, p, path, names):
    q = p.get("fluid_source_density")
    if isinstance(q, dict):
        if names is None:
            _refuse(f"{path}.fluid_source_density: a rectangle gives one value", f"{path}.fluid_source_density",
                    "E-VALUE-FORM")
        for region in q:
            if region not in names:
                _refuse(f"{path}.fluid_source_density.{region}: {region!r} is not a material region (its regions: "
                        f"{sorted(names)})", f"{path}.fluid_source_density.{region}", "E-SELECTION-UNKNOWN")


def _gravity(p, path):
    g = p.get("gravitational_acceleration")
    if g is not None and len(g) != 2:
        _refuse(f"{path}.gravitational_acceleration: give [g_x, g_y]", f"{path}.gravitational_acceleration",
                "E-VALUE-FORM")
    return g


def validate(doc) -> None:
    if doc.si is None:
        _refuse('a porous-media document reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path, kind = _entry(doc)
    if is_rectangle(doc):
        _rectangle(doc, kind)
        values = {k: p[k] for k in (*MATERIAL_KEYS[kind], *OPTIONAL_MATERIAL_KEYS) if k in p}
        _material_record(values, path, kind)
        _source_regions(doc, p, path, None)
        _boundaries(doc, kind, p, path, set(SIDES))
        rho = values.get("fluid_mass_density")
    else:
        rho = _validate_regions(doc, kind, p, path)
    g = _gravity(p, path)
    if (g is None) != (rho is None):
        missing = "fluid_mass_density" if rho is None else "gravitational_acceleration"
        _refuse(f"{path}.{missing}: gravity in the Darcy flux takes fluid_mass_density and gravitational_acceleration "
                "together", f"{path}.{missing}", "E-KEY-MISSING")
    if kind == DARCY:
        if doc.si["study"] != {"type": "single"}:
            _refuse(f'study: {DARCY} is steady; it takes {{"type": "single"}} ({TRANSIENT} takes a transient study)',
                    "study.type")
    else:
        from .transient_thermal_contract import study_times_03
        if doc.si["study"].get("type") != "transient":
            _refuse(f'study: {kind} takes {{"type": "transient", "time": ...}}', "study.type")
        times = study_times_03(doc)
        if len(times) > MAXIMUM_TIMES:
            _refuse(f"study.time: {len(times)} times; {kind} takes at most {MAXIMUM_TIMES}", "study.time", "E-DOMAIN")
        # BDF2 takes a uniform grid: said here, at the scheme, before meshing (galerkin says it after meshing, at the
        # physics entry)
        steps = np.diff(np.asarray(times, dtype=float))
        if (p.get("time_integration", "bdf2") == "bdf2" and steps.size and np.all(steps > 0)
                and np.ptp(steps) > BDF2_UNIFORM_GRID * np.max(steps)):
            _refuse(f"{path}.time_integration: 'bdf2' needs a uniform time grid (relative spread <= "
                    f"{BDF2_UNIFORM_GRID:g}); the study times step from {float(np.min(steps)):g} s to "
                    f"{float(np.max(steps)):g} s. Use 'backward_euler' for a graded grid, or even study times",
                    f"{path}.time_integration")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")


def _validate_regions(doc, kind, p, path):
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    for key in (*MATERIAL_KEYS[kind], *OPTIONAL_MATERIAL_KEYS):
        if key in p:
            _refuse(f"{path}.{key}: a region document gives {key} in materials.<m>", f"{path}.{key}")
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {kind} needs a background material (the porous medium); an "
                "impermeable body is a void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {kind} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    rho = set()
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname not in materials:
            _refuse(f"{where}: material {mname!r} is not a name of materials", "materials", "E-MATERIAL-UNKNOWN")
        _material_record(materials[mname], f"materials.{mname}", kind)
        rho.add("fluid_mass_density" in materials[mname])
    if len(rho) > 1:
        _refuse("materials: give fluid_mass_density in every material or in none", "materials", "E-KEY-MISSING")
    names = {r["name"] for r in h.regions() if r["material"] is not None} | {"background"}
    _source_regions(doc, p, path, names)
    allowed, axis = common.boundary_choices(h)
    _boundaries(doc, kind, p, path, allowed - ({axis} if axis else set()), common.interior_selections(h))
    return 1.0 if rho == {True} else None


# ----------------------------------------------------------------------------- solving

def build_mesh(doc):
    """``(mesh in metres, {region: material} or None, seconds)``: the rectangle grid or the region mesh."""
    if is_rectangle(doc):
        from .mechanics import build_rectangle
        start = time.perf_counter()
        return build_rectangle(doc), None, time.perf_counter() - start
    return common.mesh(doc)


def _permeability(value):
    if isinstance(value, (list, tuple)):
        kxx, kyy, kxy = (float(v) for v in value)
        return np.array([[kxx, kxy], [kxy, kyy]])
    return float(value)


def _property(doc, p, region_materials, key, convert=float):
    """One value (a rectangle) or ``{region: value}`` (regions) of a material property."""
    if region_materials is None:
        return convert(p[key])
    materials = doc.si.get("materials") or {}
    return {region: convert(materials[m][key]) for region, m in region_materials.items()}


def solver_arguments(doc, mesh, region_materials) -> dict:
    """The keyword arguments of the engine call (SI; boundary values as numbers or callables of t)."""
    _name, p, _path, kind = _entry(doc)
    out = {"permeability": _property(doc, p, region_materials, "permeability", _permeability),
           "dynamic_viscosity": _property(doc, p, region_materials, "dynamic_viscosity")}
    rho_given = ("fluid_mass_density" in p if region_materials is None else
                 all("fluid_mass_density" in (doc.si.get("materials") or {})[m] for m in region_materials.values()))
    if p.get("gravitational_acceleration") is not None and rho_given:
        out["fluid_mass_density"] = _property(doc, p, region_materials, "fluid_mass_density")
        out["gravitational_acceleration"] = tuple(float(v) for v in p["gravitational_acceleration"])
    timed = kind != DARCY
    convert = value_of if timed else float
    out["prescribed_pore_pressure"] = {t: convert(v) for t, v in (p.get("prescribed_pore_pressure") or {}).items()}
    flux = {t: convert(v) for t, v in (p.get("inward_volumetric_flux") or {}).items()}
    if flux:
        out["inward_volumetric_flux"] = flux
    q = p.get("fluid_source_density")
    if q is not None:
        if isinstance(q, dict):
            out["fluid_source_density"] = {r: float(q.get(r, 0.0)) for r in mesh.region_names}
        else:
            out["fluid_source_density"] = float(q)
    if kind != DARCY:
        out["storage_coefficient"] = _property(doc, p, region_materials, "storage_coefficient")
        out["time"] = np.asarray(doc.si["study"]["time"], dtype=float)
        out["time_integration"] = p.get("time_integration", "bdf2")
        initial = p.get("initial_pore_pressure")
        if kind == TRANSIENT:
            out["initial_pore_pressure"] = 0.0 if initial is None else float(initial)
        elif initial is not None:
            out["initial_pore_pressure"] = float(initial)
    if kind != BIOT:
        out["element_order"] = int(p.get("element_order", 1))
        return out
    out["youngs_modulus"] = _property(doc, p, region_materials, "youngs_modulus")
    out["poisson_ratio"] = _property(doc, p, region_materials, "poisson_ratio")
    out["biot_coefficient"] = _property(doc, p, region_materials, "biot_coefficient")
    out["prescribed_displacement"] = {(t, COMPONENTS.index(c)): value_of(v)
                                      for t, spec in (p.get("prescribed_displacement") or {}).items()
                                      for c, v in spec.items()}
    traction = {}
    for t, spec in (p.get("traction") or {}).items():
        parts = [value_of(spec.get(c, 0.0)) for c in COMPONENTS]
        traction[t] = _vector_value(parts)
    if traction:
        out["traction"] = traction
    b = p.get("body_force_density")
    if b is not None:
        out["body_force_density"] = tuple(float(v) for v in b)
    out["plane"] = "strain"
    return out


def _vector_value(parts):
    """A (2,) traction, or a callback (t) -> (2,) when a component is a table."""
    if all(not callable(c) for c in parts):
        return tuple(float(c) for c in parts)
    fx, fy = (c if callable(c) else (lambda t, v=float(c): v) for c in parts)

    def traction(t):
        return np.array([fx(t), fy(t)])
    return traction


def _refuse_after_meshing(doc, mesh):
    _name, p, path, kind = _entry(doc)
    for key in BOUNDARY_KEYS[kind]:
        for tag in p.get(key) or {}:
            if tag not in mesh.boundary_edges:
                at = f"{path}.{key}.{tag}"
                _refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection "
                        "without mesh edges)", at, "E-SELECTION-UNKNOWN")


def engine(kind):
    if kind == BIOT:
        from galerkin.poroelasticity import solve_poroelasticity
        return solve_poroelasticity
    from galerkin.porous_flow import solve_darcy, solve_transient_darcy
    return solve_darcy if kind == DARCY else solve_transient_darcy


def solve(doc, mesh, region_materials):
    """``(engine result, keyword arguments)`` for a validated document on its mesh."""
    _name, _p, path, kind = _entry(doc)
    _refuse_after_meshing(doc, mesh)
    kwargs = solver_arguments(doc, mesh, region_materials)
    try:
        return engine(kind)(mesh, **kwargs), kwargs
    except ValueError as exc:
        common.solver_refusal(exc, path)


def porous2d_mesh(doc):
    """``(mesh, {region: material} or None)`` of a porous-media document: the mesh ``run`` solves on."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials, _seconds = build_mesh(doc)
    return mesh, region_materials


def solve_porous2d(doc, meshed, verbose=False):
    """Solve a porous-media document on ``meshed`` = ``porous2d_mesh(doc)``: the engine's solve and the result, as
    ``run`` does on the same mesh (equal arrays)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, region_materials = meshed
    return _finish(doc, mesh, region_materials, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    mesh, region_materials, mesh_seconds = build_mesh(doc)
    return _finish(doc, mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    start = time.perf_counter()
    solved, kwargs = solve(doc, mesh, region_materials)
    result = PorousRunResult(doc, mesh, region_materials, kwargs, solved,
                             {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    if _entry(doc)[3] != DARCY:
        from .porous_steps import add_step_notes
        add_step_notes(doc, result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

def mean_displacement(mesh, edges, displacement, tag):
    """(…, 2) length-weighted mean of a P2 displacement over a tag's edges (Simpson on each straight edge)."""
    index = {(min(a, b), max(a, b)): i for i, (a, b) in enumerate(np.asarray(edges).tolist())}
    rows = np.asarray(mesh.boundary_edges[tag])
    n = len(mesh.nodes)
    mids = np.array([n + index[(min(a, b), max(a, b))] for a, b in rows.tolist()])
    length = np.linalg.norm(mesh.nodes[rows[:, 1]] - mesh.nodes[rows[:, 0]], axis=1)
    u = np.asarray(displacement)
    edge_mean = (u[..., rows[:, 0], :] + 4.0 * u[..., mids, :] + u[..., rows[:, 1], :]) / 6.0
    return np.einsum("...ec,e->...c", edge_mean, length) / length.sum()


@dataclass
class PorousRunResult:
    """A porous-media result in SI, per metre of depth: ``solved`` is galerkin's ``DarcyResult``,
    ``TransientDarcyResult`` or ``PoroelasticityResult``; index 0 of every per-instant array is the first time."""
    doc: Document
    mesh: object
    region_materials: dict | None
    solver_arguments: dict
    solved: object
    timings: dict
    log: list

    @property
    def physics_type(self) -> str:
        return _entry(self.doc)[3]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        kind = self.physics_type
        order = 2 if kind == BIOT else self.solver_arguments.get("element_order", 1)
        return f"{kind}-p{order}-v1" if kind != BIOT else f"{kind}-p2p1-v1"

    def __getattr__(self, name):
        if name.startswith("_") or name in ("doc", "mesh", "solved", "solver_arguments"):
            raise AttributeError(name)
        arrays = self.arrays()
        if name in arrays:
            return arrays[name]
        raise AttributeError(name)

    def _pressure_location(self):
        return "nodes" if self.physics_type == BIOT or self.solver_arguments.get("element_order", 1) == 1 \
            else "p2_nodes_then_edge_midpoints"

    def arrays(self) -> dict:
        s, kind = self.solved, self.physics_type
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64)}
        if self.mesh.regions is not None:
            out["triangle_regions"] = np.asarray(self.mesh.regions, dtype=np.int64)
        if getattr(s, "edges", None) is not None:
            out["edges"] = np.asarray(s.edges, dtype=np.int64)
        if kind != DARCY:
            out["time"] = np.asarray(s.time, dtype=float)
        out["pore_pressure"] = np.asarray(s.pore_pressure, dtype=float)
        out["darcy_velocity"] = np.asarray(s.darcy_velocity, dtype=float)
        if kind == BIOT:
            for key in ("displacement", "effective_stress", "total_stress", "volumetric_strain", "fluid_content"):
                out[key] = np.asarray(getattr(s, key), dtype=float)
        return out

    def field_specs(self) -> dict:
        kind = self.physics_type
        a = self.arrays()
        t = "times_" if kind != DARCY else ""
        loc = self._pressure_location()
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes",
                                    "shape": list(a["node_coordinates"].shape), "components": ["x", "y"]},
               "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": list(a["triangles"].shape)}}
        if "triangle_regions" in a:
            out["triangle_regions"] = {"quantity": None, "location": "triangles",
                                       "shape": list(a["triangle_regions"].shape)}
        if "edges" in a:
            out["edges"] = {"quantity": None, "location": "edge_connectivity", "shape": list(a["edges"].shape)}
        if kind != DARCY:
            out["time"] = {"quantity": "time", "location": "times", "shape": list(a["time"].shape)}
        timed = {"time_axis": "time"} if kind != DARCY else {}
        out["pore_pressure"] = {"quantity": "pore_pressure", "location": t + loc,
                                "shape": list(a["pore_pressure"].shape), **timed}
        out["darcy_velocity"] = {"quantity": "darcy_velocity", "location": t + "triangles",
                                 "shape": list(a["darcy_velocity"].shape), "components": ["x", "y"], **timed}
        if kind == BIOT:
            out["displacement"] = {"quantity": "displacement", "location": "times_p2_nodes_then_edge_midpoints",
                                   "shape": list(a["displacement"].shape), "components": ["x", "y"], **timed}
            for key in ("effective_stress", "total_stress"):
                out[key] = {"quantity": key, "location": "times_triangles", "shape": list(a[key].shape),
                            "components": ["xx", "yy", "xy"], **timed}
            for key in ("volumetric_strain", "fluid_content"):
                out[key] = {"quantity": key, "location": "times_triangles", "shape": list(a[key].shape), **timed}
        return out

    def outward_flow(self) -> dict:
        return {t: np.asarray(v, dtype=float) for t, v in self.solved.outward_volumetric_flow_rate_per_depth.items()}

    def mean_displacement(self) -> dict:
        """``{tag: (S+1, 2)}`` the length-weighted mean displacement over every boundary tag (Biot)."""
        s = self.solved
        return {tag: mean_displacement(self.mesh, s.edges, s.displacement, tag) for tag in sorted(self.mesh.boundary_edges)}

    def result_lines(self) -> list:
        kind, s = self.physics_type, self.solved
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles"]
        if kind == DARCY:
            for tag, q in self.outward_flow().items():
                lines.append(f"{tag}: outward flow {float(q):.8g} m^2/s per m")
            lines.append(f"balance residual {float(s.balance_residual):.3g}")
            return lines
        lines[0] += (f"; {len(s.time) - 1} steps to {float(s.time[-1]):.8g} s "
                     f"({self.solver_arguments['time_integration']})")
        for tag, q in self.outward_flow().items():
            lines.append(f"{tag}: outward flow {float(q[-1]):.8g} m^2/s per m at the last time")
        lines.append(f"largest fluid balance residual {float(np.max(np.abs(s.fluid_balance_residual))):.3g}")
        if kind == BIOT:
            lines.append(f"largest force balance residual {float(np.max(np.abs(s.force_balance_residual))):.3g}")
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s, kind = self.doc, self.solved, self.physics_type
        name, _p, _path, _kind = _entry(doc)
        names = list(self.mesh.region_names or [])
        regions = np.asarray(self.mesh.regions) if self.mesh.regions is not None else None
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "region_names": names,
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(names)} if self.region_materials is not None else {},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "other_boundaries": "impermeable" + ("; traction-free" if kind == BIOT else "")}
        flows = self.outward_flow()
        if kind == DARCY:
            out["element_order"] = int(self.solver_arguments["element_order"])
            out["outward_volumetric_flow_rate_per_depth"] = {t: vo(float(q), "outward_volumetric_flow_rate_per_depth")
                                                             for t, q in flows.items()}
            out["fluid_source_rate_per_depth"] = vo(float(s.fluid_source_rate_per_depth), "fluid_source_rate_per_depth")
            out["balance_residual"] = vo(float(s.balance_residual), "balance_residual")
        else:
            if kind == TRANSIENT:
                out["element_order"] = int(self.solver_arguments["element_order"])
            out["time_integration"] = self.solver_arguments["time_integration"]
            out["steps"] = len(s.time) - 1
            out["time"] = ta(s.time, "time")
            out["outward_volumetric_flow_rate_per_depth"] = {t: ta(q, "outward_volumetric_flow_rate_per_depth")
                                                             for t, q in flows.items()}
            out["fluid_source_rate_per_depth"] = ta(s.fluid_source_rate_per_depth, "fluid_source_rate_per_depth")
            out["fluid_volume_per_depth"] = ta(s.fluid_volume_per_depth, "fluid_volume_per_depth")
            out["fluid_balance_residual"] = ta(s.fluid_balance_residual, "fluid_balance_residual")
        if kind == BIOT:
            def pairs(series, quantity):
                return {"unit": results_common.tagged_array([], quantity)["unit"],
                        "values": [[float(a), float(b)] for a, b in np.asarray(series)]}
            out["reaction_force_per_depth"] = {t: pairs(v, "reaction_force_per_depth")
                                               for t, v in s.reaction_force_per_depth.items()}
            out["applied_force_per_depth"] = {t: pairs(v, "applied_force_per_depth")
                                              for t, v in s.applied_force_per_depth.items()}
            out["mean_displacement"] = {t: pairs(v, "mean_displacement") for t, v in self.mean_displacement().items()}
            out["maximum_displacement"] = ta(np.linalg.norm(np.asarray(s.displacement), axis=2).max(axis=1),
                                             "maximum_displacement")
            out["force_balance_residual"] = ta(s.force_balance_residual, "force_balance_residual")
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{self.physics_type} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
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
    shown = common.shown
    doc.validate()
    name, p, path, kind = _entry(doc)
    what = {DARCY: "steady Darcy flow", TRANSIENT: "transient Darcy flow",
            BIOT: "quasi-static Biot consolidation, plane strain (Taylor–Hood)"}[kind]
    parts = []
    for key in BOUNDARY_KEYS[kind]:
        if p.get(key):
            parts.append(f"{key} on " + ", ".join(p[key]))
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {kind}, {what}, per metre of depth",
             f"  {'; '.join(parts) or 'no boundary condition'}; other boundaries impermeable"
             + ("; traction-free" if kind == BIOT else "")]
    if kind != DARCY:
        times = doc.si["study"]["time"]
        lines.append(f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s "
                     f"({p.get('time_integration', 'bdf2')})")
    lines.append("  mesh: " + (f"subdivision_count {doc.si['mesh']['subdivision_count']}" if is_rectangle(doc)
                               else f"element_size {shown(doc, 'mesh.element_size')}"))
    return "\n".join(lines)


#: the kind this module registers (its three types); the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="porous2d", types=frozenset(TYPES), precedence=63,
    validate=validate, run=run, summary=summary_text, result_types=(PorousRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of the porous-media kinds; use run(document)",
    slots=porous_slots(), forms_03=frozenset({"rect", "v1"}), refuse_03=_refuse_03))
