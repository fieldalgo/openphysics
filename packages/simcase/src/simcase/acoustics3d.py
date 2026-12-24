# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""3D linear acoustics of a fluid on a ``3d`` component (format 0.3): the kind ``acoustics3d``.

Two types connect a document to ``galerkin.acoustics3d`` on P1 tetrahedra:

- ``acoustics.pressure3d``: the complex pressure amplitude (time dependence exp(-i omega t)) at each listed
  frequency, ``solve_acoustic_pressure_3d`` once per frequency;
- ``acoustics.modes3d``: the ``mode_count`` lowest eigenfrequencies of the cavity and their shapes,
  ``solve_acoustic_modes_3d``.

Every meshed region is a fluid: its material gives ``mass_density`` and ``speed_of_sound``. The geometry, mesh
routes and boundary names are those of the other 3d kinds. Boundary conditions are constant per boundary name:
``prescribed_acoustic_pressure`` (Pa), ``outward_normal_velocity`` (m/s, positive out of the fluid) and
``specific_acoustic_impedance`` (Pa s/m, Z = p / v_n; Z = rho c absorbs a plane wave leaving along the normal).
Every other exterior face is rigid (v_n = 0). The modes type takes only a zero prescribed pressure (a
pressure-release face). The engine's perfectly matched layer and ten-node tetrahedra are not exposed.

Narrow tubes and slits (``acoustics.pressure3d`` only): ``narrow_ducts`` maps a region to the cross-section of the
ducts it stands for (``{"cross_section": "circle", "radius": ...}`` or ``{"cross_section": "slit", "gap": ...}``,
the full width, and the gas's ``ambient_temperature``). The region's fluid is then the engine's
low-reduced-frequency equivalent fluid (``galerkin.acoustics3d.NarrowDuct``): a complex effective density and
bulk modulus carrying the viscous and thermal boundary-layer losses of the duct's walls. The gas properties come
from the region's material: ``dynamic_viscosity``, ``thermal_conductivity`` and ``specific_heat_capacity``, with
its ``mass_density`` and ``speed_of_sound``. A document without ``narrow_ducts`` calls the engine as before.

A porous region with ``"frame": "moving"`` (``_moving_frames``) is solved on ten-node tetrahedra with the frame's three displacements;
``frame_mounting`` says how each wall it touches holds it. The pressures and displacements saved are those at the vertices.

The engine returns mode shapes at unit modal mass, int p^2 / (rho c^2) dV = 1, with the sign its eigensolver
happens to return. The modes type saves each shape scaled to a largest nodal |p| of 1 Pa, signed so that the
first node (lowest index) with |p| >= 0.1 Pa is positive: the saved shapes do not depend on the solver's start
vector.
"""

from __future__ import annotations

import copy
import math
import time
import warnings

import numpy as np

from . import _acoustic_bands as bands
from . import _acoustic_screens as screens
from . import _moving_frames as frames
from . import _perforated_plates as plates
from . import _porous_absorbers as porous
from . import mechanics3d as m3
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PRESSURE = "acoustics.pressure3d"
MODES = "acoustics.modes3d"
TYPES = (PRESSURE, MODES)
KIND_NAME = "acoustics3d"
RESULT_FORMAT_PRESSURE = "acoustics.pressure3d-result-v1"
RESULT_FORMAT_MODES = "acoustics.modes3d-result-v1"
FIELD_LAYOUT_PRESSURE = "acoustics-pressure3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_MODES = "acoustics-modes3d-p1-node-tet-regions-v1"
MATERIAL_KEYS = ("mass_density", "speed_of_sound")
#: the gas properties a narrow duct's region reads from its material
NARROW_MATERIAL_KEYS = ("dynamic_viscosity", "thermal_conductivity", "specific_heat_capacity")
NARROW_SECTIONS = ("circle", "slit")
ACOUSTIC_KEYS = ("prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance")
#: the elastic keys that make a material a solid, which neither type reads
SOLID_KEYS = ("youngs_modulus", "poisson_ratio")
#: the most frequencies and modes one document asks (as the 3d mechanics types)
MAXIMUM_FREQUENCIES = m3.MAXIMUM_FREQUENCIES
MAXIMUM_MODES = m3.MAXIMUM_MODES
#: the most pressure unknowns (one per node) the factored solve takes
MAXIMUM_UNKNOWNS = m3.MAXIMUM_FACTORED_UNKNOWNS
#: the complex values the per-frequency pressure array may hold
MAXIMUM_PRESSURE_VALUES = m3.MAXIMUM_HARMONIC_VALUES
_WORDS = {"mass_density": "mass density", "speed_of_sound": "speed of sound", "dynamic_viscosity": "dynamic viscosity",
          "thermal_conductivity": "thermal conductivity", "specific_heat_capacity": "specific heat capacity"}
_MESH = {"node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
         "tetrahedra": (None, "tetrahedron_connectivity", None),
         "tetrahedron_regions": (None, "tetrahedra", None)}
PRESSURE_FIELDS = {**_MESH,
                   "frequency": ("frequency", "frequencies", None),
                   "acoustic_pressure": ("acoustic_pressure", "frequencies_nodes", None),
                   "frame_displacement": ("frame_displacement", "frequencies_nodes", ["x", "y", "z"])}
MODES_FIELDS = {**_MESH,
                "frequency": ("frequency", "modes", None),
                "acoustic_pressure": ("acoustic_pressure", "modes_nodes", None)}
#: the share of the largest |p| from which the sign rule reads a mode's first node
SIGN_THRESHOLD = 0.1


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots(kind):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_solid = f"{kind} is the fluid alone; a vibrating solid is mechanics.vibroacoustic3d"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("prescribed_acoustic_pressure"), q("prescribed_acoustic_pressure.*", "prescribed_acoustic_pressure")]
    if kind == PRESSURE:
        out += [*bands.frequency_slots(p, q("frequency", "frequency", ("QS", "AV", "TA"), required=True)),
                {"pattern": f"{p}.absorption.bands", "kind": "bool"},
                obj("outward_normal_velocity"), q("outward_normal_velocity.*", "outward_normal_velocity"),
                obj("specific_acoustic_impedance"), q("specific_acoustic_impedance.*", "specific_acoustic_impedance"),
                refused("mode_count", f"{PRESSURE} answers at the given frequencies; mode_count belongs to {MODES}"),
                obj("narrow_ducts"), obj("narrow_ducts.*"),
                {"pattern": f"{p}.narrow_ducts.*.cross_section", "kind": "enum", "values": list(NARROW_SECTIONS),
                 "required": True},
                q("narrow_ducts.*.radius", "length"), q("narrow_ducts.*.gap", "length"),
                q("narrow_ducts.*.ambient_temperature", "ambient_temperature", required=True),
                *porous.slots(p, own_temperature=True), *plates.slots(p, between=True)]
    else:
        out += [{"pattern": f"{p}.mode_count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"],
                 "required": True},
                refused("frequency", f"{MODES} finds the frequencies; a driven response at given frequencies is "
                        f"{PRESSURE}"),
                refused("outward_normal_velocity", f"{MODES} has no drive; faces are rigid unless "
                        "prescribed_acoustic_pressure gives them 0 Pa"),
                refused("specific_acoustic_impedance", f"{MODES} solves the lossless cavity; an absorbing face "
                        f"belongs to {PRESSURE}"),
                refused("narrow_ducts", f"{MODES} solves the lossless cavity; the losses of narrow ducts belong to "
                        f"{PRESSURE}"),
                *(refused(key, f"{MODES} solves the lossless cavity; a moving frame belongs to {PRESSURE}") for key in frames.KEYS),
                refused("porous_regions", f"{MODES} solves the lossless cavity; porous absorbers belong to {PRESSURE}"),
                refused("perforated_plates", f"{MODES} solves the lossless cavity; perforated plates belong to {PRESSURE}"),
                refused("acoustic_screens", f"{MODES} solves the lossless cavity; screens belong to {PRESSURE}"),
                refused("absorption", f"{MODES} has no drive; the absorption coefficient belongs to {PRESSURE}")]
    out += [refused("plane", f"{kind} solves the 3d fluid; plane is a 2D key"),
            refused("pml", f"{kind} does not expose the engine's perfectly matched layer; close the domain with "
                    "specific_acoustic_impedance (rho c absorbs a wave leaving along the normal)"),
            refused("element_order", f"{kind} solves on four-node (P1) tetrahedra only")]
    out += [refused(key, f"{kind} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, no_solid) for key in ("supports", "traction", "gauge_pressure", "body_force_density",
                                                "prescribed_displacement", "force", "gravitational_acceleration")]
    return out


def all_slots():
    """The physics slots of both types and the document entries they share (``simcase.slots``), data only."""
    out = _slots(PRESSURE) + _slots(MODES)
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PRESSURE: list(MATERIAL_KEYS + NARROW_MATERIAL_KEYS + porous.PROPERTIES + porous.FRAME_PROPERTIES), MODES: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of 3d documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of 3d documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one solve"}]
    return tuple(out)


def _refuse_03(tree):
    """An acoustics document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    physics = tree.get("physics") if isinstance(tree, dict) else None
    kind = next((e.get("type") for e in (physics or {}).values() if isinstance(e, dict)), PRESSURE) \
        if isinstance(physics, dict) else PRESSURE
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _check_materials(doc, plan, kind):
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        spec = materials[mname]
        solid = [k for k in SOLID_KEYS if k in spec]
        if solid and not (kind == PRESSURE and porous.is_porous(spec)):          # an absorber's frame: not read, and noted so
            _refuse(f"{where}: {mname} gives {solid[0]}, a solid; {kind} meshes fluids only (mass_density, "
                    "speed_of_sound). A solid beside a fluid is mechanics.vibroacoustic3d", where)
        if kind == PRESSURE and porous.is_porous(spec):                      # its gas is checked with its porous_regions entry
            continue
        for key in MATERIAL_KEYS:
            if key not in spec:
                _refuse(f"{where}.{key}: {mname} gives no {_WORDS[key]}; {kind} needs {key} for every material",
                        f"{where}.{key}", "E-PROPERTY-MISSING")


def _check_narrow(doc, plan, path, p):
    """Refuse a ``narrow_ducts`` entry on an unknown region, with the wrong size key, a size or temperature that is
    not positive, or a region whose material lacks a gas property."""
    materials = doc.si["materials"]
    for region, spec in (p.get("narrow_ducts") or {}).items():
        where = f"{path}.narrow_ducts.{region}"
        if region not in plan.regions:
            _refuse(f"{where}: {region!r} is not a region of the component (its regions: "
                    f"{', '.join(sorted(plan.regions))})", where, "E-SELECTION-UNKNOWN")
        section = spec["cross_section"]
        size, other = ("radius", "gap") if section == "circle" else ("gap", "radius")
        if other in spec:
            _refuse(f"{where}.{other}: a {section} takes {size}" + (" (the full width)" if size == "gap" else "")
                    + f", not {other}", f"{where}.{other}")
        if size not in spec:
            _refuse(f"{where}.{size}: a {section} needs its {size}" + (" (the full width)" if size == "gap" else ""),
                    f"{where}.{size}", "E-KEY-MISSING")
        for key in (size, "ambient_temperature"):
            v = float(spec[key])
            if not (v > 0 and math.isfinite(v)):
                _refuse(f"{where}.{key}: finite and above 0", f"{where}.{key}", "E-DOMAIN")
        mname = plan.regions[region]
        for key in NARROW_MATERIAL_KEYS:
            if key not in (materials.get(mname) or {}):
                at = f"materials.{mname}.{key}"
                _refuse(f"{at}: {mname} gives no {_WORDS[key]}; the narrow duct of region {region!r} needs "
                        f"{', '.join(NARROW_MATERIAL_KEYS)}", at, "E-PROPERTY-MISSING")


def narrow_regions(doc) -> dict:
    """``{region: galerkin.acoustics3d.NarrowDuct}`` of an ``acoustics.pressure3d`` document (empty without
    ``narrow_ducts``)."""
    from galerkin.acoustics3d import NarrowDuct
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    plan = t3._plan(doc)
    out = {}
    for region, spec in (p.get("narrow_ducts") or {}).items():
        m = materials[plan.regions[region]]
        size = {"radius": float(spec["radius"])} if spec["cross_section"] == "circle" else {"gap": float(spec["gap"])}
        out[region] = NarrowDuct(cross_section=spec["cross_section"], **size,
                                 dynamic_viscosity=float(m["dynamic_viscosity"]),
                                 thermal_conductivity=float(m["thermal_conductivity"]),
                                 specific_heat_capacity=float(m["specific_heat_capacity"]),
                                 ambient_temperature=float(spec["ambient_temperature"]))
    return out


def frequencies(p) -> list:
    """The ``acoustics.pressure3d`` entry's frequencies in Hz, in document order."""
    return bands.frequencies(p) if bands.spec(p) is not None else m3.harmonic_frequencies(p)


def _validate(doc, kind):
    if doc.si is None:
        _refuse(f"{kind} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {kind} (for example "25 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    _check_materials(doc, plan, kind)
    seen = {}
    for key in ACOUSTIC_KEYS:
        for boundary, value in (p.get(key) or {}).items():
            where = f"{path}.{key}.{boundary}"
            m3._check_name(plan, comp, boundary, where, "An acoustic condition")
            if boundary in seen:
                _refuse(f"{where}: {boundary!r} also has {seen[boundary]}; give a boundary one acoustic condition",
                        where)
            seen[boundary] = key
            if isinstance(value, complex) and value.imag != 0:
                _refuse(f"{where}: {kind} takes a real {key.replace('_', ' ')}", where, "E-DOMAIN")
            v = float(np.real(value))
            if not math.isfinite(v):
                _refuse(f"{where}: the value is finite", where, "E-DOMAIN")
            if key == "specific_acoustic_impedance" and not v > 0:
                _refuse(f"{where}: a specific acoustic impedance is finite and above 0 (0 is a pressure-release "
                        "face: give prescribed_acoustic_pressure 0 Pa)", where, "E-DOMAIN")
            if kind == MODES and v != 0:
                _refuse(f"{where}: {MODES} takes a zero prescribed pressure only (a pressure-release face); a "
                        f"driven pressure belongs to {PRESSURE}", where, "E-DOMAIN")
    if kind == PRESSURE:
        _check_narrow(doc, plan, path, p)
        porous.validate_absorption(p, path, ("outward_normal_velocity",))
        drive = (any(float(np.real(v)) != 0 for v in (p.get("outward_normal_velocity") or {}).values())
                 or any(float(np.real(v)) != 0 for v in (p.get("prescribed_acoustic_pressure") or {}).values()))
        if not drive:
            _refuse(f"{path}: an acoustic response needs a drive: a nonzero outward_normal_velocity or "
                    "prescribed_acoustic_pressure on a boundary", path, "E-KEY-MISSING")
        where = f"{path}.frequency"
        bands.validate(p, path, MAXIMUM_FREQUENCIES, ("absorption",))
        f = frequencies(p)
        if not 1 <= len(f) <= MAXIMUM_FREQUENCIES:
            _refuse(f"{where}: give 1 to {MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", where, "E-DOMAIN")
        if any(not (v > 0 and math.isfinite(v)) for v in f):
            _refuse(f"{where}: every frequency is finite and above 0 Hz (a fluid has no static response)", where,
                    "E-DOMAIN")
        if len(set(f)) != len(f):
            _refuse(f"{where}: each frequency once (a value is repeated)", where, "E-DOMAIN")
        porous.validate(doc, p, path, plan.regions, f, own_temperature=True)
        plates.validate3d(doc, plan.regions, p, path, f)
        frames.validate3d(p, path, lambda name, where: m3._check_name(plan, comp, name, where, "The mounting of a frame"))
    else:
        count = p["mode_count"]
        if count < 1:
            _refuse(f"{path}.mode_count: a search returns at least one mode", f"{path}.mode_count", "E-DOMAIN")
        if count > MAXIMUM_MODES:
            _refuse(f"{path}.mode_count: at most {MAXIMUM_MODES} modes", f"{path}.mode_count", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        hint = " (list the frequencies in physics.<name>.frequency)" if kind == PRESSURE else ""
        _refuse(f'study: {kind} supports only {{"type": "single"}}{hint}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


def validate_acoustics3d(doc) -> None:
    kind = doc.sole_physics()[1].get("type")
    _validate(doc, kind)


# ----------------------------------------------------------------------------- solver inputs

def _gas_name(p, region, material):
    """The material whose density and speed of sound a region's fluid has: a porous region's gas."""
    return (p.get("porous_regions") or {}).get(region, {}).get("gas", material)


def solver_inputs(doc, mesh, built):
    """``(the mesh the tags are on, keyword arguments of the engine call without the frequency)``. Each boundary
    name with a condition becomes a tag ``acoustic:<name>`` of a shallow copy of the mesh (taken out of the tags
    it overlaps); two names that share a face are refused."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    extra, used, conditions = {}, {}, {k: {} for k in ACOUSTIC_KEYS}
    for key in ACOUSTIC_KEYS:
        for boundary, value in (p.get(key) or {}).items():
            where = f"{path}.{key}.{boundary}"
            faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
            if not len(faces):
                _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
            tag = f"acoustic:{boundary}"
            extra[tag] = np.asarray(faces, dtype=int).reshape(-1, 3)
            conditions[key][tag] = float(np.real(value))
            used[(key, boundary)] = faces
    sets = {k: thermal3d_natural.face_keys(f) for k, f in used.items()}
    keys = list(used)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if sets[a] & sets[b]:
                _refuse(f"{path}: {a[1]!r} and {b[1]!r} share mesh faces and both carry an acoustic condition; give "
                        "that face one entry", path)
    held = {}
    if porous.moving(p):
        extra, source, held = frames.tagged3d(mesh, p, path, extra, lambda name: thermal3d_natural.selection_faces(doc, mesh, built, name))
        conditions = {key: {tag: values[own] for tag, own in source.items() if own in values} for key, values in conditions.items()}
    load_mesh = copy.copy(mesh)
    load_mesh.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
    load_mesh.boundary = {tag: np.unique(faces) for tag, faces in load_mesh.tagged_faces.items()}
    table = {r: _gas_name(p, r, m) for r, m in table.items()}
    kwargs = {"mass_density": {r: float(materials[m]["mass_density"]) for r, m in table.items()},
              "speed_of_sound": {r: float(materials[m]["speed_of_sound"]) for r, m in table.items()},
              "prescribed_acoustic_pressure": dict(sorted(conditions["prescribed_acoustic_pressure"].items())) or None}
    if p.get("type") == PRESSURE:
        kwargs["outward_normal_velocity"] = dict(sorted(conditions["outward_normal_velocity"].items())) or None
        kwargs["specific_acoustic_impedance"] = (dict(sorted(conditions["specific_acoustic_impedance"].items()))
                                                 or None)
        narrow = narrow_regions(doc)
        if narrow:                     # without narrow ducts the engine is called exactly as before
            kwargs["narrow_regions"] = narrow
        if p.get("porous_regions"):
            kwargs["porous_regions"] = porous.materials(doc, p, t3._region_materials(doc, mesh))
        if plates.cuts(p):
            load_mesh = plates.tagged3d(load_mesh, p, path)
        if plates.layers(p):
            kwargs["interior_impedances"] = plates.plates3d(doc, p, t3._region_materials(doc, mesh))
        if porous.moving(p):
            kwargs.update({f"{how}_walls": tuple(tag for tag, own in held.items() if own == how) for how in porous.MOUNTINGS})
            kwargs.update(frames.covers(p, plates.TAGS))
    else:
        kwargs["mode_count"] = int(p["mode_count"])
    return load_mesh, kwargs


def check_size(doc, mesh):
    """Refuse a mesh over the factored size bound, a pressure array over its bound, or more modes than free
    nodes, before any solve. A mesh cut along perforated plates counts with its doubled nodes."""
    n = int(mesh.num_nodes)
    if n > MAXIMUM_UNKNOWNS:
        _refuse(f"mesh.element_size: {n:,} nodes = {n:,} pressure unknowns; the limit is {MAXIMUM_UNKNOWNS:,}. Use a "
                "larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    name, p = next(iter(doc.si["physics"].items()))
    if p.get("type") == PRESSURE:
        if porous.moving(p):
            frames.check_size3d(mesh, p)
        values = len(frequencies(p)) * n
        if values > MAXIMUM_PRESSURE_VALUES:
            where = f"physics.{name}.frequency"
            _refuse(f"{where}: {len(frequencies(p))} frequencies on this mesh hold {values:,} complex pressures, above "
                    f"{MAXIMUM_PRESSURE_VALUES:,}; give fewer frequencies or a coarser mesh", where, "E-DOMAIN")


def _check_free_nodes(doc, load_mesh, kwargs):
    name, _p = next(iter(doc.si["physics"].items()))
    held = set()
    for tag in kwargs.get("prescribed_acoustic_pressure") or {}:
        held.update(np.unique(load_mesh.tagged_faces[tag]).tolist())
    free = int(load_mesh.num_nodes) - len(held)
    if kwargs["mode_count"] >= free:
        where = f"physics.{name}.mode_count"
        _refuse(f"{where}: {kwargs['mode_count']} modes need more than {free} free nodes; give fewer modes or a "
                "smaller mesh.element_size", where, "E-DOMAIN")


# ----------------------------------------------------------------------------- run

def run_acoustics3d(doc, verbose=True):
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


def _accepted(document, mesh, name):
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    kind = doc.sole_physics()[1].get("type")
    if kind not in TYPES:
        raise DocumentError(f"{name} takes an {PRESSURE} or {MODES} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh)
    return doc, mesh, route, built


def solve_acoustics3d(doc, mesh, verbose=True):
    """Solve an ``acoustics.pressure3d`` or ``acoustics.modes3d`` document on an existing mesh
    (``build_thermal3d_mesh``'s result for the document, or its ``mesh3d_from_arrays`` read-back):
    ``simcase.run``'s result with no mesh time."""
    doc, mesh, route, built = _accepted(doc, mesh, "solve_acoustics3d")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_acoustics3d(document, mesh) -> None:
    """Refuse an ``acoustics.pressure3d`` or ``acoustics.modes3d`` document on a mesh as ``run`` refuses it before
    the solve: the size bounds, every boundary condition's faces and, for modes, the mode count against the free
    nodes. Nothing is solved."""
    doc, mesh, _route, built = _accepted(document, mesh, "check_acoustics3d")
    check_size(doc, mesh)
    load_mesh, kwargs = solver_inputs(doc, mesh, built)
    if "mode_count" in kwargs:
        _check_free_nodes(doc, load_mesh, kwargs)
    name, p = next(iter(doc.si["physics"].items()))
    if plates.cuts(p):
        check_size(doc, plates.opened3d(load_mesh, p, f"physics.{name}").linear)


def _absorption_face(doc, mesh, p, path):
    """(faces, first cut-on in Hz, rho c) of the boundary of ``absorption``, or None without the key."""
    if not p.get("absorption"):
        return None
    at = p["absorption"]["at"]
    where, faces = f"{path}.absorption.at", mesh.tagged_faces.get(f"acoustic:{at}", np.zeros((0, 3), dtype=int))
    if not len(faces) or any(tag.startswith(f"acoustic:{at}+") for tag in mesh.tagged_faces):          # on a wall of a moving frame
        _refuse(f"{where}: {at!r} lies on a porous or narrow region; the coefficient is of the wave in the gas", where)
    on = np.zeros(int(mesh.num_nodes), dtype=bool)
    on[faces] = True
    member = {tuple(sorted(f)) for f in faces.tolist()}
    cells = np.flatnonzero(on[mesh.tets].sum(axis=1) >= 3)
    regions = {int(mesh.regions[t]) for t in cells for skip in range(4)
               if tuple(sorted(np.delete(mesh.tets[t], skip).tolist())) in member}
    table = t3._region_materials(doc, mesh)
    names = {mesh.region_names[r] for r in regions}
    if names & set(p.get("porous_regions") or {}) or names & set(p.get("narrow_ducts") or {}):
        _refuse(f"{where}: {at!r} lies on a porous or narrow region; the coefficient is of the wave in the gas", where)
    gases = {table[r] for r in names}
    if len(gases) != 1:
        _refuse(f"{where}: {at!r} borders the fluids {sorted(gases)}; the coefficient needs one", where)
    gas = doc.si["materials"][gases.pop()]
    speed = float(gas["speed_of_sound"])
    cut_on = porous.face_cut_on(mesh.nodes, faces, speed)
    if cut_on is None:
        _refuse(f"{where}: {at!r} is one flat face", where)
    return faces, cut_on, float(gas["mass_density"]) * speed


def _absorption_means(mesh, p, face, pressure, means=None):
    """(mean pressure, velocity into the gas), (F,) each, on the boundary of ``absorption``. ``means``: the mean pressure per face where the
    solve was finer than ``pressure``."""
    at, q = p["absorption"]["at"], mesh.nodes[face[0]]
    area = np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1)
    means = pressure[:, face[0]].mean(axis=2) if means is None else np.array(means)
    return means @ area / area.sum(), np.full(len(pressure), -float(np.real(p["outward_normal_velocity"][at])))


def _absorption(doc, mesh, p, path, face, f, pressure, means=None):
    faces, cut_on, impedance = face
    at, (mean, into) = p["absorption"]["at"], _absorption_means(mesh, p, face, pressure, means)
    return porous.absorption(doc, path, at, f, pressure[:, np.unique(faces)], mean, into, impedance, cut_on)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.acoustics3d import AcousticCellsWarning, AcousticEndWarning, solve_acoustic_modes_3d, solve_acoustic_pressure_3d
    from galerkin.perforated_plates import PerforatedPlateWarning
    from galerkin.porous_acoustics import PorousMaterialWarning

    from ._late_notes import GUIDE, WAVES, noted
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    check_size(doc, mesh)
    load_mesh, kwargs = solver_inputs(doc, mesh, built)
    if kind == MODES:
        _check_free_nodes(doc, load_mesh, kwargs)
    holes, cloths = p.get("perforated_plates") or {}, p.get("acoustic_screens") or {}
    opened = load_mesh                                                       # the mesh of the pressures: cut open along plates and screens
    moves, sheets = kind == PRESSURE and porous.moving(p), p.get("bonded_sheets") or {}
    if holes or cloths:
        plates.check_shape3d(doc, load_mesh, p, path)
    if holes or cloths or sheets:
        cut = plates.opened3d(load_mesh, p, path)
        opened = cut.linear
        check_size(doc, opened)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = f"{path}: the acoustic solve is not finite; check the materials and the boundary values"
    if kind == PRESSURE:
        f = np.array(frequencies(p), dtype=float)
        pressure = np.zeros((len(f), int(opened.num_nodes)), dtype=complex)
        extra = {}
        if p.get("porous_regions"):
            held = t3._region_materials(doc, mesh)
            porous.check_mesh(doc, p, held, mesh.nodes, mesh.tets, mesh.regions, mesh.region_names, f.tolist(), 2 if moves else 1)
            porous.check_walls(doc, p, path, {b: thermal3d_natural.selection_faces(doc, mesh, built, b) for b in p.get("outward_normal_velocity") or {}}, mesh.tets, mesh.regions, mesh.region_names)
            extra["porous_dissipation"] = np.zeros(len(f))
        if holes:
            extra["interior_transfer_impedance"] = {name: np.zeros(len(f), dtype=complex) for name in holes}
            extra["interior_impedance_dissipation"] = {name: np.zeros(len(f)) for name in holes}
        if cloths:
            extra["screens"] = []
        solve_mesh, means = load_mesh, None
        if moves:
            from galerkin import QuadraticMesh3D
            solve_mesh, means = QuadraticMesh3D(load_mesh), []
            extra["frame_dissipation"] = np.zeros(len(f))
            extra["frame_displacement"] = np.empty((len(f), int(opened.num_nodes), 3), dtype=complex)
        face = _absorption_face(doc, opened, p, path)
        errors = []
        ends = {tag.split("+")[0].removeprefix("acoustic:"): tag for tag in kwargs["specific_acoustic_impedance"] or ()}
        with noted(doc, AcousticCellsWarning, WAVES), noted(doc, AcousticEndWarning, GUIDE, f"{path}.specific_acoustic_impedance", ends):
            for j, fj in enumerate(f):
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", PorousMaterialWarning)   # noted as W-POROUS-RANGE, -MESH and -FRAME
                        warnings.simplefilter("ignore", PerforatedPlateWarning)  # noted as W-PERFORATED-PLATE-RANGE and -RIM
                        layers = {} if not cloths else {"interior_impedances": {**kwargs["interior_impedances"], **{
                            plates.SCREEN_TAG + name: screens.impedance(entry, float(fj)) for name, entry in cloths.items()}}}
                        solved = solve_acoustic_pressure_3d(solve_mesh, frequency=float(fj), **{**kwargs, **layers})
                    errors.append((solved.wave_speed_error, solved.largest_fluid_wave_speed_error))
                    if moves:
                        extra["frame_dissipation"][j] = solved.frame_dissipation
                        corners = frames.AtVertices(solved, opened, solve_mesh.tets if solved.cells is None else solved.cells)
                        extra["frame_displacement"][j] = corners.frame_displacement
                        if face is not None:
                            means.append(corners.face_means(face[0]))
                    pressure[j] = corners.acoustic_pressure if moves else solved.acoustic_pressure
                    if "porous_dissipation" in extra:
                        extra["porous_dissipation"][j] = solved.porous_dissipation
                    if cloths:
                        extra["screens"].append(screens.rows(p, solved, tag=plates.SCREEN_TAG))
                    for name in holes:
                        for key in ("interior_transfer_impedance", "interior_impedance_dissipation"):
                            extra[key][name][j] = getattr(solved, key)[plates.TAG + name]
                except MemoryError as exc:
                    raise DocumentError(f"mesh.element_size: at {fj:.6g} Hz {exc or 'the solve did not fit in memory'}", path="mesh.element_size",
                                        code="E-MESH-COUNT") from exc
                except ValueError as exc:
                    text = str(exc)
                    if moves:
                        frames.refusal(exc, path)
                    if "singular" in text:
                        _refuse(f"{path}.frequency: {text} ({fj:.12g} Hz is a natural frequency of the lossless cavity; "
                                "move the frequency or give an absorbing specific_acoustic_impedance)", f"{path}.frequency",
                                "E-DOMAIN")
                    raise DocumentError(f"{path}: the acoustic solve failed: {text}", path=path,
                                        code="E-CONTRACT") from exc
        if not np.isfinite(pressure).all():
            _refuse(nonfinite, path, "E-DOMAIN")
        pressure.flags.writeable = False
        f.flags.writeable = False
        if face is not None:
            extra["absorption"] = (_absorption(doc, opened, p, path, face, f, pressure, means), face[1])
            if bands.wanted(p, "absorption"):
                mean, into = _absorption_means(opened, p, face, pressure, means)
                extra["bands"] = {"absorption": bands.rows(doc, p, path, "absorption", f, extra["absorption"][0],
                                                           (mean - face[2] * into) / (mean + face[2] * into))}
        if holes:
            held = t3._region_materials(doc, mesh)
            extra["hole_velocity"] = {name: plates.level(entry, plates.gas3d(doc, p, held, entry), f, *cut.faces[plates.TAG + name], pressure,
                                                         extra["interior_transfer_impedance"][name]) for name, entry in holes.items()}
            for name, entry in holes.items():
                plates.check_levels(doc, {"perforated_plates": {name: entry}}, path, plates.gas3d(doc, p, held, entry), f,
                                    {name: extra["hole_velocity"][name]})
        if holes or cloths or sheets:                                        # both sides are saved, under the mesh's own tags
            mesh = plates.opened3d(plates.tagged3d(mesh, p, path), p, path).linear
        response = {"frequency": f, "acoustic_pressure": pressure, "wave_speed_error": errors, **extra}
    else:
        try:
            with noted(doc, AcousticCellsWarning, WAVES):
                modes = solve_acoustic_modes_3d(load_mesh, **kwargs)
        except ValueError as exc:
            raise DocumentError(f"{path}: the acoustic mode search failed: {exc}", path=path,
                                code="E-CONTRACT") from exc
        if not (np.isfinite(modes.frequency).all() and np.isfinite(modes.acoustic_pressure).all()):
            _refuse(nonfinite, path, "E-DOMAIN")
        response = {"frequency": np.asarray(modes.frequency), "shapes": scaled_shapes(modes.acoustic_pressure)}
    t_solve = time.perf_counter() - t0
    cls = AcousticPressure3DRunResult if kind == PRESSURE else AcousticModes3DRunResult
    result = cls(doc, mesh, response, route, {"mesh": t_mesh, "solve": t_solve}, built)
    if kind == PRESSURE:
        lost, taken = response.get("porous_dissipation"), response.get("absorption")

        def line(j, fj, a):
            out = f"{fj:.12g} Hz: max |p| {a:.6g} Pa"
            if lost is not None:
                out += f"; porous dissipation {lost[j]:.6g} W"
            if moves:
                out += f" (frame {response['frame_dissipation'][j]:.6g} W)"
            if holes:
                out += f"; loss in the plates {sum(w[j] for w in response['interior_impedance_dissipation'].values()):.6g} W"
            if cloths:
                out += f"; loss in the screens {sum(r['interior_impedance_dissipation']['value'] for r in response['screens'][j].values()):.6g} W"
            if taken is not None:
                out += ("; absorption coefficient not given (see W-ABSORPTION-PLANE-WAVE)" if taken[0][j] is None
                        else f"; absorption coefficient {taken[0][j]:.6g}")
            return out
        printed = [doc.summary()] + [line(j, fj, a) for j, (fj, a) in
                                     enumerate(zip(result.frequency, result.maximum_pressure_amplitude))]
        printed += bands.lines(response.get("bands") or {})
    else:
        printed = [doc.summary()] + [f"mode {j + 1}: {fj:.12g} Hz" for j, fj in enumerate(result.frequency)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def scaled_shapes(shapes):
    """(M, N) from the engine's (N, M) shapes: each scaled to a largest |p| of 1 Pa and signed so that its first
    node with |p| >= ``SIGN_THRESHOLD`` Pa is positive."""
    out = np.array(np.asarray(shapes, dtype=float).T)
    for row in out:
        peak = np.abs(row).max()
        if peak > 0:
            row /= peak
            first = int(np.flatnonzero(np.abs(row) >= SIGN_THRESHOLD)[0])
            if row[first] < 0:
                row *= -1.0
    out.flags.writeable = False
    return out


class _AcousticResult:
    result_format = None
    field_layout = None
    save = m3._SolidResult.save
    #: the mesh's own entries; the subclasses add theirs
    FIELDS = _MESH

    def __init__(self, doc, mesh, response, route, timings, built=None):
        self.doc, self.mesh, self.response, self.route = doc, mesh, response, route
        self.timings, self.built = timings, built
        self.supports = {}
        self.log = []

    @property
    def frequency(self):
        return self.response["frequency"]

    def _mesh_arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}

    def _summary(self, extra) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": self.FIELDS[k][0], "location": self.FIELDS[k][1], "shape": list(a.shape),
                      "components": self.FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": p["type"],
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        for key in ACOUSTIC_KEYS:
            if p.get(key) is not None:
                result[key] = {b: vo(float(np.real(v)), key) for b, v in p[key].items()}
        result.update(extra)
        results_common.dumps_summary(result)
        return result


class AcousticPressure3DRunResult(_AcousticResult):
    """The result of an ``acoustics.pressure3d`` run: the mesh (``galerkin.Mesh3D``, metres; without the condition
    tags), the complex pressure amplitude at each frequency (F, N) and the route."""

    result_format = RESULT_FORMAT_PRESSURE
    field_layout = FIELD_LAYOUT_PRESSURE
    FIELDS = PRESSURE_FIELDS

    @property
    def acoustic_pressure(self):
        """Pa, (F, N) complex, time dependence exp(-i omega t)."""
        return self.response["acoustic_pressure"]

    @property
    def maximum_pressure_amplitude(self) -> np.ndarray:
        """Pa, per frequency: the largest |p| over the nodes."""
        return np.abs(np.asarray(self.acoustic_pressure)).max(axis=1)

    def arrays(self) -> dict:
        out = {**self._mesh_arrays(), "frequency": np.asarray(self.frequency, dtype=float),
               "acoustic_pressure": np.asarray(self.acoustic_pressure, dtype=complex)}
        if "frame_displacement" in self.response:
            out["frame_displacement"] = self.response["frame_displacement"]
        return out

    def effective_fluids(self) -> dict:
        """Per narrow region: its duct and, per frequency, the effective density (kg/m^3) and bulk modulus (Pa),
        complex, exp(-i omega t), from ``NarrowDuct.effective_fluid`` with the region's mass density and speed of
        sound. Empty without ``narrow_ducts``."""
        materials = self.doc.si["materials"]
        plan = t3._plan(self.doc)
        out = {}
        for region, duct in narrow_regions(self.doc).items():
            m = materials[plan.regions[region]]
            rows = []
            for j, fj in enumerate(self.frequency):
                rho, k = duct.effective_fluid(frequency=float(fj), mass_density=float(m["mass_density"]),
                                              speed_of_sound=float(m["speed_of_sound"]))
                rows.append({"index": j + 1, "frequency": {"value": float(fj), "unit": "Hz"},
                             "mass_density": {"re": float(rho.real), "im": float(rho.imag), "unit": "kg/m^3"},
                             "bulk_modulus": {"re": float(k.real), "im": float(k.imag), "unit": "Pa"}})
            size = ({"radius": {"value": float(duct.radius), "unit": "m"}} if duct.cross_section == "circle"
                    else {"gap": {"value": float(duct.gap), "unit": "m"}})
            out[region] = {"cross_section": duct.cross_section, **size,
                           "ambient_temperature": {"value": float(duct.ambient_temperature), "unit": "K"},
                           "effective_fluid": rows}
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        amp = self.maximum_pressure_amplitude
        node = np.abs(np.asarray(self.acoustic_pressure)).argmax(axis=1)
        extra = {}
        narrow = narrow_regions(self.doc)
        if narrow:
            extra["narrow_ducts"] = self.effective_fluids()
        p = next(iter(self.doc.si["physics"].values()))
        if p.get("porous_regions"):
            extra["porous_regions"] = porous.summary(self.doc, p, t3._region_materials(self.doc, self.mesh), self.frequency)
        if porous.moving(p):
            extra.update(frames.summary(p), saved_fields=frames.SAVED)
        taken, lost = self.response.get("absorption"), self.response.get("porous_dissipation")
        if taken is not None:
            extra["absorption"] = {"at": p["absorption"]["at"], "cut_on_frequency": vo(taken[1], "frequency")}
        if self.response.get("bands"):
            extra["bands"] = bands.summary(p, self.response["bands"])
        holes = self.response.get("hole_velocity") or {}
        if holes:
            extra["perforated_plates"] = {name: {"between": list(p["perforated_plates"][name]["between"]), **row}
                                          for name, row in plates.summary(p).items()}
        cloths = self.response.get("screens")
        if cloths:
            extra["acoustic_screens"] = screens.summary(p)

        def added(j):
            out = {} if lost is None else {"porous_dissipation": vo(float(lost[j]), "porous_dissipation")}
            if "frame_dissipation" in self.response:
                out["frame_dissipation"] = vo(float(self.response["frame_dissipation"][j]), "frame_dissipation")
            if cloths:
                out["acoustic_screens"] = cloths[j]
            if holes:
                out["perforated_plates"] = {name: {
                    "interior_transfer_impedance": results_common.complex_value(self.response["interior_transfer_impedance"][name][j],
                                                                                "interior_transfer_impedance"),
                    "interior_impedance_dissipation": vo(float(self.response["interior_impedance_dissipation"][name][j]), "interior_impedance_dissipation"),
                    "hole_particle_velocity": vo(float(velocity[j]), "hole_particle_velocity"),
                    "hole_particle_velocity_limit": vo(float(limit[j]), "hole_particle_velocity_limit")} for name, (velocity, limit) in holes.items()}
            if taken is not None:
                a = taken[0][j]
                out["sound_absorption_coefficient"] = None if a is None else vo(a, "sound_absorption_coefficient")
            return out
        return self._summary({**extra,
            "time_convention": results_common.TIME_CONVENTION,
            "frequencies": [{"index": j + 1, "frequency": vo(float(fj), "frequency"),
                             "maximum_acoustic_pressure_amplitude": vo(float(amp[j]), "acoustic_pressure"),
                             "maximum_acoustic_pressure_node": int(node[j]),
                             "maximum_acoustic_pressure_position": results_common.tagged_array(
                                 self.mesh.nodes[int(node[j])], "position"),
                             "wave_speed_error": self.response["wave_speed_error"][j][0],
                             "largest_fluid_wave_speed_error": self.response["wave_speed_error"][j][1], **added(j)}
                            for j, fj in enumerate(self.frequency)]})


class AcousticModes3DRunResult(_AcousticResult):
    """The result of an ``acoustics.modes3d`` run: the mesh, the ``mode_count`` lowest eigenfrequencies (Hz,
    ascending) and their real shapes (M, N), Pa, each scaled to a largest |p| of 1 Pa and signed so that its first
    node with |p| >= 0.1 Pa is positive."""

    result_format = RESULT_FORMAT_MODES
    field_layout = FIELD_LAYOUT_MODES
    FIELDS = MODES_FIELDS

    @property
    def acoustic_pressure(self):
        """Pa, (M, N): mode j's nodal shape in row j."""
        return self.response["shapes"]

    def arrays(self) -> dict:
        return {**self._mesh_arrays(), "frequency": np.asarray(self.frequency, dtype=float),
                "acoustic_pressure": np.ascontiguousarray(self.acoustic_pressure, dtype=float)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        return self._summary({
            "mode_count": len(self.frequency),
            "mode_shape_scaling": "largest nodal |p| = 1 Pa; the first node with |p| >= 0.1 Pa is positive",
            "modes": [{"index": j + 1, "frequency": vo(float(fj), "frequency")}
                      for j, fj in enumerate(self.frequency)]})


def summary_acoustics3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    conditions = {key: {b: _authored(doc, f"{where}.{key}.{b}") for b in (p.get(key) or {})}
                  for key in ACOUSTIC_KEYS if p.get(key)}
    narrow = sorted((p.get("narrow_ducts") or {}))
    absorbers = sorted((p.get("porous_regions") or {}))
    what = (f"acoustic pressure at {len(frequencies(p))} frequency(ies)" if kind == PRESSURE
            else f"{p['mode_count']} acoustic mode(s)")
    held = p.get("frame_mounting") or {}
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {what} of a fluid on a 3d component ({'P2, saved at the vertices' if porous.moving(p) else 'P1'})",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  boundary conditions {conditions}; every other exterior face is rigid",
           *([f"  narrow ducts (viscous and thermal losses) in region(s) {', '.join(narrow)}"] if narrow else []),
           *([f"  porous absorbers in region(s) {', '.join(absorbers)}"] if absorbers else []),
           *([f"  moving frame in {', '.join(sorted(porous.moving(p)))}; walls {', '.join(f'{b} {how}' for b, how in held.items()) or 'none'}"]
             if porous.moving(p) else []),
           *([f"  airtight sheets bonded to it: {', '.join(sorted(p['bonded_sheets']))}"] if p.get("bonded_sheets") else []),
           *([f"  perforated plates {', '.join(sorted(p['perforated_plates']))}"] if p.get("perforated_plates") else []),
           *([f"  screens {', '.join(sorted(p['acoustic_screens']))}"] if p.get("acoustic_screens") else []),
           f"  result: {RESULT_FORMAT_PRESSURE if kind == PRESSURE else RESULT_FORMAT_MODES}"]
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=49,
    validate=validate_acoustics3d, run=run_acoustics3d, summary=summary_acoustics3d,
    result_types=(AcousticPressure3DRunResult, AcousticModes3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for acoustics.pressure3d and acoustics.modes3d",
    slots=all_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03,
    geometry_3d=True))
