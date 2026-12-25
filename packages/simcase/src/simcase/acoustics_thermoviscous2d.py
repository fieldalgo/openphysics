# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``acoustics.thermoviscous2d``: time-harmonic sound in a gas with viscous and thermal wall losses (format 0.3).

One version 1 component, ``2d`` (per metre of depth) or ``axisymmetric`` ((r, z), totals over the revolution), one gas,
time dependence exp(-i omega t), solved once per frequency by ``galerkin.thermoviscous_acoustics``:

- ``wall_model`` ``"resolved"`` (the default): the linearised Navier-Stokes, continuity and energy equations; the mesh
  has to resolve the boundary layers at the walls;
- ``"boundary_layer"``: the Helmholtz equation with the layers as a wall condition, for wide and gently curved ducts.

The drives and ends keep the names of ``acoustics.pressure3d``: ``prescribed_acoustic_pressure``,
``outward_normal_velocity`` (positive leaving the gas; straight, parallel faces for the resolved model) and
``specific_acoustic_impedance``. ``slip_walls`` and ``adiabatic_walls`` name walls; every other exterior boundary is a
rigid, no-slip, isothermal wall (``I-DEFAULT-BOUNDARY``).

After meshing and before solving, the resolved model is checked at the highest frequency, where the layers are
thinnest (``W-BOUNDARY-LAYER-MESH``), and the wall condition at the lowest, where they are thickest: refused under
``LEAST_CLEARANCE`` layers. Every engine warning is kept in the summary. Headless. See
docs/packages/simcase/acoustics_thermoviscous2d.md.
"""

from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import _acoustic_bands as bands
from . import _acoustic_screens as screens
from . import _moving_frames as frames
from . import _perforated_plates as plates
from . import _porous_absorbers as porous
from . import em_axisymmetric as common
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

PHYSICS = "acoustics.thermoviscous2d"
KIND_NAME = "acoustics_thermoviscous2d"
RESULT_FORMAT = "acoustics.thermoviscous2d-result-v1"
FIELD_LAYOUTS = {"resolved": "acoustics-thermoviscous2d-p2p2p1-v1", "boundary_layer": "acoustics-boundary-layer2d-p2-v1"}
WALL_MODELS = ("resolved", "boundary_layer")
CONDITIONS = ("prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance")
WALL_LISTS = ("slip_walls", "adiabatic_walls")
GAS_KEYS = ("mass_density", "speed_of_sound", "dynamic_viscosity", "thermal_conductivity", "specific_heat_capacity")
OPTIONAL_GAS_KEYS = ("bulk_viscosity", "isobaric_expansion_coefficient")
MAXIMUM_FREQUENCIES = 100
MAXIMUM_UNKNOWNS = 300_000
MAXIMUM_SAVED_VALUES = 40_000_000
#: smallest distance between walls, or radius of curvature, over the thicker layer the wall condition takes
LEAST_CLEARANCE = 3.0
#: K; below it an ambient temperature may be one in degrees Celsius (the engine's limit)
COLDEST_GAS = 60.0
#: 1 + alpha^2 c^2 T0/cp above this with alpha = 1/T0 is no gas (the engine's limit)
LARGEST_GAS_RATIO = 1.70
#: relative difference from rho c of the impedance at ``transmission.to`` above which the loss is not the usual one
ANECHOIC_TOLERANCE = 1e-2
#: relative difference between a drive's or end's given and computed mean value above which it is reported
END_TOLERANCE = 1e-2
#: uneven part of the sound at an end of ``transmission``, over the arriving wave, above which it is reported: from about 0.08 the coefficient was off by 1 % or more
LARGEST_UNEVENNESS = 0.05
#: so many viscous layers from the corners of an end with a prescribed pressure its velocity is not judged: the friction at the walls bends it there
WALL_LAYERS = 10
#: excess over 1 of a power transmission coefficient above which it is reported
LARGEST_TRANSMISSION_EXCESS = 1e-3
_WALL = "simcase:no-slip walls"             # a scratch tag of the corner split; never saved


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def _note(doc, code, where, message):
    from physmat.units import Diagnostic
    found = Diagnostic(code, where, message)
    if not any((d.code, d.path, str(d.message)) == (code, where, message) for d in doc.diagnostics):
        doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- slots

def thermoviscous_slots():
    """The physics slots of ``acoustics.thermoviscous2d`` (``simcase.slots``), data only."""
    p = "physics.*{" + PHYSICS + "}"
    obj = lambda key, **extra: {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}
    q = lambda key, quantity, forms=("QS", "AV"), **extra: {"pattern": f"{p}.{key}", "kind": "quantity",
                                                            "quantity": quantity, "forms": list(forms), **extra}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           *bands.frequency_slots(p, q("frequency", "frequency", ("QS", "AV", "TA"), required=True)),
           q("ambient_temperature", "ambient_temperature", required=True),
           {"pattern": f"{p}.wall_model", "kind": "enum", "values": list(WALL_MODELS), "default": WALL_MODELS[0],
            "default_reason": "the model that holds in ducts of any width; the wall condition is for wide ducts"}]
    for key in CONDITIONS:
        out += [obj(key), q(f"{key}.*", key)]
    for key in WALL_LISTS:
        out += [{"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"]},
                {"pattern": f"{p}.{key}[]", "kind": "string"}]
    out += porous.slots(p, own_temperature=False) + plates.slots(p)
    out += [obj("transmission"), {"pattern": f"{p}.transmission.from", "kind": "string", "required": True},
            {"pattern": f"{p}.transmission.to", "kind": "string", "required": True},
            *({"pattern": f"{p}.{key}.bands", "kind": "bool"} for key in bands.NAMES)]
    refused = {
        "prescribed_velocity": f"{PHYSICS} is driven by outward_normal_velocity (m/s, positive leaving the gas); the "
                               "Python engine takes velocity vectors",
        "pml": f"{PHYSICS} has no perfectly matched layer; end the domain with specific_acoustic_impedance",
        "mode_count": f"{PHYSICS} answers at the given frequencies; it finds no modes",
        "narrow_ducts": f"{PHYSICS} solves the boundary layers themselves; narrow_ducts belongs to acoustics.pressure3d",
        "element_order": f"{PHYSICS} has fixed elements (quadratic, the resolved model's pressure linear)"}
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in refused.items()]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT",
             "message": f"{PHYSICS} takes it from materials.<m>"} for key in GAS_KEYS + OPTIONAL_GAS_KEYS]
    return tuple(out + common.common_slots("thermoviscous acoustics documents", True))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    message = f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 2d or axisymmetric"
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", message)
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", message)
    return None


# ----------------------------------------------------------------------------- validation

def _real(value):
    return float(np.real(value))


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"{PHYSICS} takes a version 1 geometry block with one 2d or axisymmetric component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {PHYSICS} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        _refuse(f"{where}.background.material: {PHYSICS} needs a background material (the gas); a rigid body is a void "
                "feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {PHYSICS} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    _check_gas(doc, h, p, where)
    _check_frequencies(p, path)
    porous.validate(doc, p, path, _region_materials(h), common.frequencies(p), own_temperature=False)
    porous.validate_absorption(p, path, CONDITIONS[:2])
    _check_boundaries(doc, h, p, path, name)
    if plates.layers(p):
        plates.validate(doc, h, p, path, _gas(doc), common.frequencies(p))
        plates.check_pores(doc, p, path, h)
    frames.validate(h, p, path, plates.layers(p))
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} supports only {{"type": "single"}} (list the frequencies in '
                "physics.<name>.frequency)", "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; set results.plots to false", "results.plots")


def _region_materials(h):
    """{region: material} of the hand-off, the background included."""
    return {"background": h.background["material"],
            **{r["name"]: r["material"] for r in h.regions() if r["material"] is not None}}


def _check_gas(doc, h, p, where):
    held, name = _region_materials(h), common.entry(doc)[0]
    records = doc.si.get("materials") or {}
    if porous.is_porous(records.get(h.background["material"]) or {}):
        _refuse(f"{where}.background.material: the background is the gas; give the porous absorber to a feature",
                f"{where}.background.material")
    if p.get("porous_regions") and p["wall_model"] == "resolved":
        _refuse(f'physics.{name}.porous_regions: the resolved model has no porous material; use "wall_model": "boundary_layer"',
                f"physics.{name}.porous_regions")
    for region, entry in (p.get("porous_regions") or {}).items():
        if entry["gas"] != h.background["material"]:
            _refuse(f"physics.{name}.porous_regions.{region}.gas: {PHYSICS} solves one gas, {h.background['material']!r}; the pores hold "
                    "it too", f"physics.{name}.porous_regions.{region}.gas")
    absorbers = p.get("porous_regions") or {}
    used = list(dict.fromkeys([h.background["material"]] + [m for r, m in held.items() if r not in absorbers
                                                            and not porous.is_porous(records.get(m) or {})]))
    if len(used) > 1:
        _refuse(f"{where}: the regions hold {used}; {PHYSICS} solves one gas", f"{where}.features")
    material = used[0]
    if material not in records:
        _refuse(f"{where}: material {material!r} is not a name of materials", "materials", "E-MATERIAL-UNKNOWN")
    record, at = records[material], f"materials.{material}"
    for key in GAS_KEYS + OPTIONAL_GAS_KEYS:
        value = record.get(key)
        if value is None:
            if key in GAS_KEYS:
                _refuse(f"{at}.{key}: {PHYSICS} needs the gas's {key}", f"{at}.{key}", "E-PROPERTY-MISSING")
            continue
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            _refuse(f"{at}.{key}: {PHYSICS} takes one constant value", f"{at}.{key}")
        if not math.isfinite(value) or (value <= 0 and key in GAS_KEYS) or (value < 0 and key == "bulk_viscosity"):
            _refuse(f"{at}.{key}: must be above 0" if key in GAS_KEYS else f"{at}.{key}: must not be negative",
                    f"{at}.{key}", "E-DOMAIN")
    t0 = float(p["ambient_temperature"])
    ratio = 1 + record["speed_of_sound"] ** 2 / (record["specific_heat_capacity"] * t0)
    impossible = record.get("isobaric_expansion_coefficient") is None and ratio > LARGEST_GAS_RATIO
    if t0 < COLDEST_GAS:
        there = f"{common.entry(doc)[2]}.ambient_temperature"
        if impossible:
            _refuse(f"ambient_temperature is an absolute temperature; at {t0:g} K the gas's other properties give a ratio of specific "
                    f"heats of {ratio:.3g}, which no gas has (was it meant in degC?)", there, "E-DOMAIN")
        _note(doc, "W-CELSIUS-AS-KELVIN", there, f"ambient_temperature is {t0:g} K: check that it was not meant in degC, and that the "
              "properties are those of a gas that cold")
    if impossible:
        _refuse(f"{at}.isobaric_expansion_coefficient: with ambient_temperature {t0:g} K the ideal gas's 1/T0 gives a ratio of "
                f"specific heats of {ratio:.3g}, which no gas has; check the temperature, or give the fluid's own coefficient", f"{at}.isobaric_expansion_coefficient",
                "E-PROPERTY-MISSING")


def _check_frequencies(p, path):
    bands.validate(p, path, MAXIMUM_FREQUENCIES)
    at, f = f"{path}.frequency", common.frequencies(p)
    if not 1 <= len(f) <= MAXIMUM_FREQUENCIES:
        _refuse(f"{at}: give 1 to {MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", at, "E-DOMAIN")
    if any(not (v > 0 and math.isfinite(v)) for v in f):
        _refuse(f"{at}: every frequency is finite and above 0 Hz", at, "E-DOMAIN")
    if len(set(f)) != len(f):
        _refuse(f"{at}: each frequency once (a value is repeated)", at, "E-DOMAIN")


def _named(p, path):
    """[(boundary, key, path)] of every boundary a condition or wall list names, in the document's order."""
    out = [(tag, key, f"{path}.{key}.{tag}") for key in CONDITIONS for tag in p.get(key) or {}]
    return out + [(tag, key, f"{path}.{key}[{i}]") for key in WALL_LISTS for i, tag in enumerate(p.get(key) or [])]


def _check_boundaries(doc, h, p, path, name):
    from .thermal_regions import boundary_names, exterior_sides
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    owner = {}
    for tag, key, at in _named(p, path):
        common.check_boundary_name(tag, at, allowed, axis, what=key, interior=interior)
        if tag in owner:
            _refuse(f"{at}: {tag!r} is also in {owner[tag]}; a boundary takes one condition", at)
        owner[tag] = key
    for tag, z in (p.get("specific_acoustic_impedance") or {}).items():
        at = f"{path}.specific_acoustic_impedance.{tag}"
        if not (_real(z) > 0 and math.isfinite(_real(z))):
            _refuse(f"{at}: a specific acoustic impedance is finite and above 0", at, "E-DOMAIN")
    if not any(_real(v) != 0 for key in CONDITIONS[:2] for v in (p.get(key) or {}).values()):
        _refuse(f"{path}: give a drive: a nonzero prescribed_acoustic_pressure or outward_normal_velocity on a boundary",
                path, "E-KEY-MISSING")
    ends = p.get("transmission")
    if ends:
        for end, keys, what in (("from", CONDITIONS[:2], "a drive"), ("to", CONDITIONS[2:], "an impedance")):
            if owner.get(ends[end]) not in keys:
                at = f"{path}.transmission.{end}"
                _refuse(f"{at}: {ends[end]!r} has to carry {what} ({' or '.join(keys)})", at)
        gas = _gas(doc)
        zc, z = gas["mass_density"] * gas["speed_of_sound"], _real(p["specific_acoustic_impedance"][ends["to"]])
        if abs(z / zc - 1) > ANECHOIC_TOLERANCE:
            told = told_apart(z, zc)
            _note(doc, "W-TRANSMISSION-END", f"{path}.transmission.to",
                  f"the impedance at {ends['to']!r}, {told[0]} Pa s/m, is not the gas's rho c, {told[1]} Pa s/m: that end reflects, so "
                  "transmission_loss is not the usual quantity, which has an anechoic end")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    rc = h.complex()
    curves = {side: {i for i in rc.exterior_curves() if rc.curves[i].tag == side}
              for side in {*(s for s in exterior_sides(h)[1] if s != axis), *tags, *owner} - set(rc.selections)}
    named = set().union(*(set(rc.selections[t][1]) if t in rc.selections else curves[t] for t in owner), set())
    for side in [*(s for s in exterior_sides(h)[1] if s != axis), *tags]:
        if side in owner or curves[side] and curves[side] <= named:          # by its own name, or through selections
            continue
        what = f"the part of boundary {side!r} outside the named selections" if curves[side] & named else f"boundary {side!r}"
        _note(doc, "I-DEFAULT-BOUNDARY", f"physics.{name}.{side}",
              f"{what} has no condition: it is a rigid, no-slip wall at the ambient temperature")


# ----------------------------------------------------------------------------- mesh and its checks

def _kernel(mesh, p, axisymmetric, sides=None):
    """The boundary of ``mesh``; ``sides`` {plate: its two sides} of a mesh cut along perforated plates."""
    from galerkin.kernels import ThermoviscousBoundary
    return ThermoviscousBoundary(mesh, axisymmetric, {key: p.get(key) or {} for key in CONDITIONS},
                                 tuple(p.get("slip_walls") or ()), tuple(p.get("adiabatic_walls") or ()),
                                 sides)


def _held(doc):
    from .thermal_regions import handoff_03
    return _region_materials(handoff_03(doc))


def _layers(doc, frequency):
    """(viscous, thermal) boundary-layer thickness in m at a frequency."""
    g, w = _gas(doc), 2 * math.pi * frequency
    return (math.sqrt(2 * g["dynamic_viscosity"] / (g["mass_density"] * w)),
            math.sqrt(2 * g["thermal_conductivity"] / (g["mass_density"] * g["specific_heat_capacity"] * w)))


def _gas(doc):
    from .thermal_regions import handoff_03
    record = doc.si["materials"][handoff_03(doc).background["material"]]
    return {key: float(record[key]) for key in GAS_KEYS + OPTIONAL_GAS_KEYS if record.get(key) is not None}


def _check_mesh_boundaries(mesh, p, path):
    """Names without mesh edges, two names on one edge, slanted slip walls and curved velocity boundaries."""
    nodes, seen = np.asarray(mesh.nodes, dtype=float), {}
    for tag, key, at in _named(p, path):
        if tag not in (mesh.boundary_edges or {}):
            _refuse(f"{at}: no mesh edge lies on {tag!r}", at, "E-SELECTION-UNKNOWN")
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        for edge in edges.tolist():
            other = seen.setdefault(tuple(sorted(edge)), (tag, key))
            if other[0] != tag:
                _refuse(f"{at}: {tag!r} and {other[0]!r} ({other[1]}) share a part of the boundary; it takes one "
                        "condition", at)
        d = nodes[edges[:, 1]] - nodes[edges[:, 0]]
        d = d / np.linalg.norm(d, axis=1)[:, None]
        if key == "slip_walls" and np.any(np.min(np.abs(d), axis=1) > 1e-9):
            _refuse(f"{at}: a slip wall is straight and parallel to a coordinate axis; {tag!r} is not", at)
        if key == "outward_normal_velocity" and np.any(np.abs(d[:, 0] * d[0, 1] - d[:, 1] * d[0, 0]) > 1e-9):
            _refuse(f"{at}: outward_normal_velocity takes a straight boundary, or parallel straight faces; {tag!r} is not", at)


def _split_corners(mesh, p, axisymmetric):
    """The mesh with every triangle whose three vertices are on no-slip or driven edges split at its centroid
    (``flow2d.split_corner_triangles``), and the count: the resolved model's pressure is unstable on such a triangle."""
    from . import flow2d
    from galerkin.mesh import Mesh
    b = _kernel(mesh, p, axisymmetric)
    held = b.edges[(b.kind == "wall") | (b.kind == "outward_normal_velocity")]
    marked = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, _WALL: held}, mesh.regions,
                  mesh.region_names)
    out, count = flow2d.split_corner_triangles(marked, [_WALL])
    if count:
        out.boundary_edges.pop(_WALL)
    return (out, count) if count else (mesh, 0)


def _check_layers(doc, mesh, p, path, axisymmetric, sides=None):
    """The checks between meshing and solving: the size, and the walls against the boundary layers."""
    f = common.frequencies(p)
    b = _kernel(mesh, p, axisymmetric, sides)
    if p.get("porous_regions"):
        names, held = list(mesh.region_names), _held(doc)
        b.back_with(np.flatnonzero(porous.named(mesh.regions, names, p["porous_regions"])))
        porous.check_mesh(doc, p, held, mesh.nodes, mesh.triangles, mesh.regions, names, f, 2)
        porous.check_walls(doc, p, path, mesh.boundary_edges, mesh.triangles, mesh.regions, names)
    resolved = p["wall_model"] == "resolved"
    unknowns = 3 * b.n2 + b.n1 if resolved else b.n2 + frames.more_unknowns(b, mesh, p)
    if unknowns > MAXIMUM_UNKNOWNS:
        _refuse(f"mesh.element_size: the mesh gives {unknowns} complex unknowns, above {MAXIMUM_UNKNOWNS}; use a larger "
                'size away from the walls, or wall_model "boundary_layer" in wide ducts', "mesh.element_size",
                "E-MESH-COUNT")
    if len(f) * unknowns > MAXIMUM_SAVED_VALUES:
        _refuse(f"{path}.frequency: {len(f)} frequencies of {unknowns} values are above {MAXIMUM_SAVED_VALUES}",
                f"{path}.frequency", "E-DOMAIN")
    if resolved:
        thin = min(_layers(doc, max(f)))
        walls = np.flatnonzero((b.kind == "wall") | (b.kind == "outward_normal_velocity"))
        high = float(np.max(b.heights(walls), initial=0.0)) / thin
        end = float(np.max(b.end_lengths()[1], initial=0.0)) / thin
        for ratio, what in ((high, "high"), (end, "long where a no-slip wall meets a driven or open end")):
            if ratio > 1 + 1e-9:
                _note(doc, "W-BOUNDARY-LAYER-MESH", "mesh.element_size",
                      f"at {max(f):.6g} Hz the wall elements are up to {ratio:.3g} boundary layers {what}: the losses there "
                      f"are not resolved; use elements of about {thin / 2 * 1e6:.3g} um at the walls (half the thinner "
                      "layer; mesh.controls with near, far and refinement_distance)")
        return b.n2, unknowns
    thick = max(_layers(doc, min(f)))
    for size, what in ((b.least_wall_distance(), "distance between walls"),
                       (b.least_curvature_radius(), "radius of curvature of a wall")):
        if size < LEAST_CLEARANCE * thick * (1 - 1e-9):
            _refuse(f'{path}.wall_model: the smallest {what} is {size * 1e6:.3g} um, {size / thick:.3g} boundary layers at '
                    f'{min(f):.6g} Hz; "boundary_layer" needs at least {LEAST_CLEARANCE:g} (use "resolved")',
                    f"{path}.wall_model", "E-DOMAIN")
    return b.n2, unknowns


def thermoviscous2d_mesh(doc):
    """``(mesh, corner triangles split, {region: material}, seconds)``: the mesh ``run`` solves on, checked (refused
    after meshing as ``run`` refuses). ``doc`` is a Document or its dict; with ``solve_thermoviscous2d`` it is the split
    route of ``run``, so that a caller (Studio's 2D page) can bound the mesh before solving."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    mesh, region_materials, seconds = common.mesh(doc)
    _check_mesh_boundaries(mesh, p, path)
    axisymmetric = doc.component.dimension == "axisymmetric"
    split = 0
    if p["wall_model"] == "resolved":
        mesh, split = _split_corners(mesh, p, axisymmetric)
    mesh, cut, sides = plates.with_layer_edges(mesh, p, path)
    plates.check_width(doc, mesh, p, path, axisymmetric)
    _check_layers(doc, cut, p, path, axisymmetric, sides)
    return mesh, split, region_materials, seconds


# ----------------------------------------------------------------------------- solving

def _outward(b, index, v):
    """The velocity vector ``v`` n of the straight faces ``index``: a tuple when they face one way; a callback (x, y) of
    each point's own normal when one name holds opposite faces."""
    normals = b.normal[index]
    if np.ptp(normals, axis=0).max() <= 1e-9:
        return tuple(float(v * c) + 0.0 for c in normals[0])
    from scipy.spatial import cKDTree
    dofs = b.dofs[index]
    at, own = cKDTree(b.coords[dofs.ravel()]), np.repeat(normals, dofs.shape[1], axis=0)
    return lambda x, y: v * own[at.query(np.column_stack([x, y]))[1]] + 0.0


def solver_arguments(doc, mesh):
    """The keyword arguments of the engine call, without the frequency."""
    _name, p, _path = common.entry(doc)
    axisymmetric = doc.component.dimension == "axisymmetric"
    real = lambda key: {tag: _real(v) for tag, v in (p.get(key) or {}).items()} or None
    out = {**_gas(doc), "ambient_temperature": float(p["ambient_temperature"]),
           "prescribed_acoustic_pressure": real("prescribed_acoustic_pressure"),
           "specific_acoustic_impedance": real("specific_acoustic_impedance"),
           "slip_walls": tuple(p.get("slip_walls") or ()), "adiabatic_walls": tuple(p.get("adiabatic_walls") or ()),
           "coordinate_system": "axisymmetric" if axisymmetric else "cartesian"}
    velocity = real("outward_normal_velocity")
    if p["wall_model"] == "boundary_layer":
        out.pop("bulk_viscosity", None)
        if p.get("porous_regions"):
            out["porous_regions"] = porous.materials(doc, p, _held(doc))
        if p.get("perforated_plates"):
            out["interior_impedances"] = plates.plates(p, _gas(doc))
        return {**out, **frames.arguments(p), "outward_normal_velocity": velocity}
    if velocity:
        b = _kernel(mesh, p, axisymmetric)
        velocity = {tag: _outward(b, b.groups["outward_normal_velocity", tag], v) for tag, v in velocity.items()}
    return {**out, "prescribed_velocity": velocity}


def interior_impedances(p, arguments, frequency):
    """The ``interior_impedances`` of the engine call at ``frequency``, with the screens, or {} where ``arguments`` has them all."""
    held = p.get("acoustic_screens") or {}
    if not held:
        return {}
    return {"interior_impedances": {**arguments.get("interior_impedances", {}), **{name: screens.impedance(entry, frequency) for name, entry in held.items()}}}


def _check_ends(doc, result, path):
    """``W-BOUNDARY-LAYER-MESH`` where the velocity a resolved boundary delivers, or the impedance it ends the gas
    with, is not the document's: the corner elements beside no-slip walls carry too large a share of it."""
    if not result.resolved:
        return
    means = result.boundary_means()
    for key, what in (("outward_normal_velocity", "delivers a mean velocity"),
                      ("specific_acoustic_impedance", "ends the gas with mean p over mean v_n")):
        for tag, given in (result.entry.get(key) or {}).items():
            given, (p, v) = _real(given), means[tag]
            if given == 0:
                continue
            with np.errstate(divide="ignore", invalid="ignore"):
                off = np.abs((v if key == "outward_normal_velocity" else p / v) / given - 1)
            j = int(np.argmax(np.nan_to_num(off, nan=0.0)))
            if off[j] > END_TOLERANCE:
                _note(doc, "W-BOUNDARY-LAYER-MESH", "mesh.element_size",
                      f"at {result.frequency[j]:.6g} Hz {tag!r} {what} {off[j] * 100:.3g} % away from {path}.{key}.{tag}: use smaller "
                      "elements there, beside the no-slip walls first")


def _check_plane_ends(doc, result, path):
    """``W-TRANSMISSION-END`` where the sound at ``from`` or ``to`` need not be, or is not, the plane wave that the transmission loss stands on."""
    also = "; the band averages made of it are no better" if bands.wanted(result.entry, "transmission") else ""
    for end, (cut_on, uneven) in result.plane_ends().items():
        name, f = result.entry["transmission"][end], result.frequency
        above = np.flatnonzero(f > cut_on) if cut_on is not None else np.zeros(0, dtype=int)
        if len(above):
            j = above[0]
            _note(doc, "W-TRANSMISSION-END", f"{path}.transmission.{end}",
                  f"at {f[j]:.6g} Hz{'' if len(above) == 1 else f' and {len(above) - 1} more of the frequencies'}, above the first cut-on of {name!r}, {cut_on:.6g} Hz, "
                  "sound of another shape travels there too, and neither a driven nor a rho c end takes all of it in: transmission_loss assumes a plane wave and changes with the "
                  f"length of the duct and the kind of drive{also}. Stay below the cut-on")
        near = np.flatnonzero((uneven > LARGEST_UNEVENNESS) & ((f <= cut_on) if cut_on is not None else True))
        if len(near):
            j = near[int(np.argmax(uneven[near]))]
            _note(doc, "W-TRANSMISSION-END", f"{path}.transmission.{end}",
                  f"at {f[j]:.6g} Hz{'' if len(near) == 1 else f' and {len(near) - 1} more of the frequencies'} the sound at {name!r} is not a plane wave: its uneven part is "
                  f"{100 * uneven[j]:.0f} % of the arriving wave, sound of another shape, from the duct's cut-on or from an obstacle close by, that has not died out on its way. transmission_loss may be off by some per cent of the "
                  f"power or more{also}. Lengthen the duct on that side, by a width of it or more, or stay further below its cut-on")


def _check_transmission(doc, result, path):
    """``W-TRANSMISSION-END`` where more power leaves at ``to`` than the plane wave taken at ``from`` brings, or the sound at an end is not plane."""
    sent = result.transmission()
    if sent is None:
        return
    _check_plane_ends(doc, result, path)
    j = int(np.argmax(sent[1]))
    if sent[1][j] > 1 + LARGEST_TRANSMISSION_EXCESS:
        ends = result.entry["transmission"]
        _note(doc, "W-TRANSMISSION-END", f"{path}.transmission",
              f"at {result.frequency[j]:.6g} Hz the power transmission coefficient is {sent[1][j]:.4g}, above 1: more power is absorbed at "
              f"{ends['to']!r} than a plane wave brings to {ends['from']!r}. Another drive feeds the end, or the sound at "
              f"{ends['from']!r} is not a plane wave; transmission_loss is then not a loss")


def solve_thermoviscous2d(doc, meshed, verbose=False):
    """Solve a document on ``meshed`` = ``thermoviscous2d_mesh(doc)``: what ``run`` returns on the same mesh (equal
    arrays and summary but for the timing)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, split, region_materials, _seconds = meshed
    return _finish(doc, mesh, split, region_materials, 0.0, verbose)


def run(doc, verbose=True):
    mesh, split, region_materials, mesh_seconds = thermoviscous2d_mesh(doc)
    return _finish(doc, mesh, split, region_materials, mesh_seconds, verbose)


def _finish(doc, mesh, split, region_materials, mesh_seconds, verbose):
    from galerkin import thermoviscous_acoustics as engine
    from galerkin.perforated_plates import PerforatedPlateWarning
    from galerkin.porous_acoustics import PorousMaterialWarning
    _name, p, path = common.entry(doc)
    kwargs = solver_arguments(doc, mesh)
    resolved = p["wall_model"] == "resolved"
    solve = engine.solve_thermoviscous_acoustics if resolved else engine.solve_boundary_layer_acoustics
    code, at = (("W-BOUNDARY-LAYER-MESH", "mesh.element_size") if resolved else
                ("W-BOUNDARY-LAYER-RANGE", f"{path}.wall_model"))
    start, solved, engine_warnings = time.perf_counter(), [], []
    for f in common.frequencies(p):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                solved.append(solve(mesh, frequency=f, **{**kwargs, **interior_impedances(p, kwargs, f)}))
            except ValueError as exc:
                frames.refusal(exc, path)
                common.solver_refusal(exc, path)
        for w in caught:
            engine_warnings.append((f, str(w.message)))
            if issubclass(w.category, engine.ThermoviscousResolutionWarning):   # validate has noted a cold gas itself
                _note(doc, code, at, f"at {f:.6g} Hz: {w.message}")
            elif issubclass(w.category, (PorousMaterialWarning, PerforatedPlateWarning)):
                pass                                                        # noted as W-POROUS-... and W-PERFORATED-PLATE-...
            elif "degrees Celsius" not in str(w.message):
                _note(doc, "W-ENGINE", path, f"{w.category.__name__}: {w.message}")
    if plates.layers(p) or p.get("bonded_sheets"):
        mesh = solved[0].mesh                                               # cut open along plates and screens: both sides are saved
    result = ThermoviscousRunResult(doc, mesh, region_materials, kwargs, solved, engine_warnings, split,
                                    {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    _check_ends(doc, result, path)
    result.absorption()
    result.bands()
    plates.check_levels(doc, p, path, _gas(doc), result.frequency, result.hole_velocities())
    _check_transmission(doc, result, path)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class ThermoviscousRunResult:
    """An ``acoustics.thermoviscous2d`` result in SI: ``solved`` holds the engine's result per frequency."""
    doc: object
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: list
    #: [(Hz, message)] of every engine warning, in order
    engine_warnings: list
    split_corner_triangles: int
    timings: dict
    log: list
    _absorption: object = None
    _bands: object = None

    result_format = RESULT_FORMAT

    @property
    def entry(self):
        return common.entry(self.doc)[1]

    @property
    def resolved(self) -> bool:
        return self.entry["wall_model"] == "resolved"

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.entry["wall_model"]]

    @property
    def axisymmetric(self) -> bool:
        return self.doc.component.dimension == "axisymmetric"

    @property
    def frequency(self) -> np.ndarray:
        return np.array(common.frequencies(self.entry))

    @property
    def acoustic_pressure(self) -> np.ndarray:
        """Pa, (F, N) at the nodes, or (F, N + E) with the edge midpoints for the wall condition."""
        return np.array([s.acoustic_pressure for s in self.solved])

    def power(self, name) -> np.ndarray:
        """(F,) of a power: W per metre of depth, or W over the revolution."""
        end = "" if self.axisymmetric else "_per_depth"
        return np.array([getattr(s, name + end) for s in self.solved])

    def kernel(self):
        """``galerkin.kernels.ThermoviscousBoundary`` of the mesh of the results."""
        return _kernel(self.mesh, self.entry, self.axisymmetric, plates.sides_of(self.mesh, self.entry))

    def hole_velocities(self) -> dict:
        """{perforated plate: (largest peak velocity in a hole, the limit of the linear model)}, (F,) each in m/s."""
        return plates.levels(self.kernel(), self.entry, _gas(self.doc), self.frequency, self.solved) if self.entry.get("perforated_plates") else {}

    def boundary_means(self) -> dict:
        """{boundary: (mean p, mean outward v_n, (F,) complex each)} of the driven and impedance boundaries."""
        b = self.kernel()
        flow = "acoustic_volume_velocity" + ("" if self.axisymmetric else "_per_depth")
        p = self.acoustic_pressure
        if self.resolved:                                                    # the linear pressure at the midpoints too
            p = np.concatenate([p, p[:, b.space.edges].mean(axis=2)], axis=1)
        out = {}
        for tag, _key, _at in _named({k: self.entry.get(k) for k in CONDITIONS}, ""):
            index = next(v for (key, name), v in b.groups.items() if name == tag)
            weight = b.edge_load(index, np.ones(len(index)))
            out[tag] = (p @ weight / weight.sum(),
                        np.array([getattr(s, flow)[tag] for s in self.solved]) / weight.sum())
        return out

    def transmission(self):
        """(pressure ratio, power coefficient, loss in dB), (F,) each, or None without ``transmission``.

        The incident wave at ``from`` is the plane-wave part p+ = (p - rho c v_n) / 2 of the means there."""
        ends = self.entry.get("transmission")
        if not ends:
            return None
        means, g = self.boundary_means(), _gas(self.doc)
        (p1, v1), (p2, v2) = means[ends["from"]], means[ends["to"]]
        zc = g["mass_density"] * g["speed_of_sound"]
        b = self.kernel()
        area = {end: float(b.measure[next(v for (_k, n), v in b.groups.items() if n == ends[end])].sum()) for end in ends}
        incident = area["from"] * np.abs((p1 - zc * v1) / 2) ** 2 / (2 * zc)
        coefficient = self._absorbed(b, ends["to"]) / incident
        with np.errstate(divide="ignore"):
            return p2 / p1, coefficient, -10 * np.log10(coefficient)

    def plane_ends(self) -> dict:
        """{"from" and "to": (the first cut-on in Hz, or None for a boundary that is not one straight line across the duct; (F,) the uneven part of the sound there)}:
        root mean square over the amplitude of the arriving wave, of the pressure, or, where the pressure is prescribed and so uniform, of rho c times
        the velocity that its slope along the normal drives; there 0 for a bent boundary, and for one that lies in the friction layers of its walls."""
        b, g, means = self.kernel(), _gas(self.doc), self.boundary_means()
        zc, k = g["mass_density"] * g["speed_of_sound"], 2 * np.pi * self.frequency / g["speed_of_sound"]
        nodes, tri, p = np.asarray(self.mesh.nodes), np.asarray(self.mesh.triangles), self.acoustic_pressure
        out = {}
        for end, tag in self.entry["transmission"].items():
            if end not in ("from", "to"):
                continue
            index = next(v for (_key, name), v in b.groups.items() if name == tag)
            weight = b.measure[index].reshape(len(index), -1).sum(axis=1)
            weight = weight / weight.sum()
            q = b.p[np.unique(b.edges[index])]
            line = q[[np.lexsort(q.T)[0], np.lexsort(q.T)[-1]]]
            straight = (np.ptp(b.normal[index], axis=0).max() <= 1e-9 and len(q) == len(index) + 1 and b.length[index].sum() <= np.linalg.norm(line[1] - line[0]) * (1 + 1e-9)
                        and not (self.axisymmetric and abs(b.normal[index[0], 0]) > 1e-9))
            mean, v = means[tag]
            wave = np.maximum(np.abs(mean - zc * v) / 2 if end == "from" else np.abs(mean), np.finfo(float).tiny)
            if tag in (self.entry.get("prescribed_acoustic_pressure") or {}):
                cells = tri[b.owner[index]]
                x = nodes[cells]
                d1, d2 = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]
                det = (d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])[:, None]
                xi, eta = np.stack([d2[:, 1], -d2[:, 0]], axis=1) / det, np.stack([-d1[:, 1], d1[:, 0]], axis=1) / det
                slope = np.einsum("fek,ekd,ed->fe", p[:, cells], np.stack([-xi - eta, xi, eta], axis=1), b.normal[index]) / k[:, None]
                # friction at a wall makes the slope uneven over a few of its layers: those are left out; an end that has nothing else is not judged
                part = np.zeros_like(slope, dtype=float)
                if straight:
                    middle = b.p[b.edges[index]].mean(axis=1)
                    corner = np.min([np.linalg.norm(middle - q, axis=1) for q in line], axis=0)
                    for j, f in enumerate(self.frequency):
                        free = weight * (corner > WALL_LAYERS * np.sqrt(g["dynamic_viscosity"] / (np.pi * f * g["mass_density"])))
                        if free.any():
                            part[j] = np.where(free > 0, np.abs(slope[j] - slope[j] @ free / free.sum()) ** 2, 0.0)
            else:
                value = p[:, b.edges[index]]
                part = (np.abs(value - mean[:, None, None]) ** 2).mean(axis=2)
            out[end] = (porous.planar_cut_on(line, self.axisymmetric, g["speed_of_sound"]) if straight else None, np.sqrt(part @ weight) / wave)
        return out

    def normal_velocity_into(self, b, index):
        """(F, len(index) * Q) complex normal velocity into the gas at the quadrature points of the boundary edges
        ``index`` with the wall condition: grad p / (i omega rho) of the P2 pressure in each edge's triangle
        (exp(-i omega t))."""
        from galerkin.kernels import p2_local_edges
        nodes, tri = np.asarray(self.mesh.nodes), np.asarray(self.mesh.triangles)
        cells = tri[b.owner[index]]                                                       # (E, 3)
        x = nodes[cells]
        d1, d2 = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]
        det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        gx = np.stack([d2[:, 1], -d2[:, 0]], axis=1) / det[:, None]                      # grad xi
        ge = np.stack([-d1[:, 1], d1[:, 0]], axis=1) / det[:, None]                      # grad eta
        grad = np.stack([-gx - ge, gx, ge], axis=1)                                       # (E, 3, 2)
        r = b.points[index] - x[:, None, 0]                                               # (E, Q, 2)
        xi, eta = np.einsum("eqd,ed->eq", r, gx), np.einsum("eqd,ed->eq", r, ge)
        lam = np.stack([1 - xi - eta, xi, eta], axis=2)[..., None]                        # (E, Q, 3, 1)
        g = grad[:, None]                                                                 # (E, 1, 3, 2)
        shape = [(4 * lam - 1) * g] + [4 * (lam[:, :, j:j + 1] * g[:, :, i:i + 1] + lam[:, :, i:i + 1] * g[:, :, j:j + 1])
                                       for i, j in p2_local_edges]
        shape = np.concatenate([np.broadcast_to(shape[0], (*lam.shape[:3], 2)), *shape[1:]], axis=2)  # (E, Q, 6, 2)
        dofs = b.space.cells[b.owner[index]]                                              # (E, 6)
        gas = _gas(self.doc)
        out = []
        for f, s in zip(self.frequency, self.solved):
            gradient = np.einsum("eqkd,ek->eqd", shape, np.asarray(s.acoustic_pressure)[dofs])
            outward = np.einsum("eqd,ed->eq", gradient, b.normal[index]) / (1j * 2 * np.pi * f * gas["mass_density"])
            out.append(-outward.ravel())
        return np.array(out)

    def absorption(self):
        """([coefficient or None] per frequency, the first cut-on in Hz) at the boundary of ``absorption``, or None
        without the key."""
        if not self.entry.get("absorption"):
            return None
        if self._absorption is None:
            at, g = self.entry["absorption"]["at"], _gas(self.doc)
            b, path = self.kernel(), common.entry(self.doc)[2]
            index = next(v for (_key, name), v in b.groups.items() if name == at)
            q = b.p[np.unique(b.edges[index])]
            ends = q[[np.lexsort(q.T)[0], np.lexsort(q.T)[-1]]]
            if (np.ptp(b.normal[index], axis=0).max() > 1e-9 or self.axisymmetric and abs(b.normal[index[0], 0]) > 1e-9
                    or b.length[index].sum() > np.linalg.norm(ends[1] - ends[0]) * (1 + 1e-9)
                    or len(q) != len(index) + 1):
                _refuse(f"{path}.absorption.at: {at!r} is one straight boundary" + (" at right angles to the axis" if self.axisymmetric
                                                                                   else ""), f"{path}.absorption.at")
            inside = {list(self.mesh.region_names)[r] for r in np.unique(np.asarray(self.mesh.regions)[b.owner[index]])}
            if inside & set(self.entry.get("porous_regions") or {}):
                _refuse(f"{path}.absorption.at: {at!r} lies on a porous region; the coefficient is of the wave in the gas",
                        f"{path}.absorption.at")
            p, (mean, v) = self.acoustic_pressure, self.boundary_means()[at]
            nodes = np.unique(b.dofs[index]) if p.shape[1] == b.n2 else np.unique(b.edges[index])
            cut_on = porous.planar_cut_on(ends, self.axisymmetric, g["speed_of_sound"])
            held = at in (self.entry.get("prescribed_acoustic_pressure") or {})
            if held and self.resolved:
                porous.note(self.doc, "W-ABSORPTION-PLANE-WAVE", f"{path}.absorption",
                            accept=porous.accepted(self.doc, path, "absorption"), message=
                            f"{at!r} carries a prescribed pressure, which is uniform there by definition, and with wall_model "
                            "\"resolved\" the velocity there has the no-slip profile of the walls: whether the sound there is a "
                            "plane wave is not checked. Drive it with outward_normal_velocity to have it checked")
            self._absorption = (porous.absorption(self.doc, path, at, self.frequency, p[:, nodes], mean, -v,
                                                  g["mass_density"] * g["speed_of_sound"], cut_on,
                                                  velocities=self.normal_velocity_into(b, index)
                                                  if held and not self.resolved else None), cut_on)
        return self._absorption

    def bands(self):
        """{"transmission" and "absorption" where asked for: the one-third octave band rows of ``simcase.band_average``}."""
        if self._bands is None:
            p, path, self._bands = self.entry, common.entry(self.doc)[2], {}
            g, means = _gas(self.doc), self.boundary_means()
            zc = g["mass_density"] * g["speed_of_sound"]
            if bands.wanted(p, "transmission"):
                (p1, v1), (p2, _v2) = (means[p["transmission"][end]] for end in ("from", "to"))
                coefficient = self.transmission()[1]
                through = p2 / ((p1 - zc * v1) / 2)
                j = int(np.argmax(np.abs(through)))                          # to the power's size by one constant
                self._bands["transmission"] = bands.rows(self.doc, p, path, "transmission", self.frequency, coefficient.tolist(),
                                                         through * np.sqrt(coefficient[j]) / np.abs(through[j]))
            if bands.wanted(p, "absorption"):
                mean, out = means[p["absorption"]["at"]]
                self._bands["absorption"] = bands.rows(self.doc, p, path, "absorption", self.frequency, self.absorption()[0],
                                                       (mean + zc * out) / (mean - zc * out))
        return self._bands

    def _absorbed(self, b, tag):
        """(F,) the time-averaged power absorbed by one impedance boundary, int Re(Z) |v_n|^2 / 2."""
        index = b.groups["specific_acoustic_impedance", tag]
        z = self.solver_arguments["specific_acoustic_impedance"][tag]
        share = b.end_coverage(index) if self.resolved else np.ones(len(index))      # as the resolved model has it
        mass, dofs = b.edge_mass(index, share), np.unique(b.dofs[index])
        normal = b.normal[index[0]]
        out = []
        for s in self.solved:
            v = np.zeros(b.n2, dtype=complex)
            if self.resolved and np.ptp(b.normal[index], axis=0).max() > 1e-9:
                nn = [[b.edge_mass(index, share * b.normal[index, i] * b.normal[index, j]) for j in (0, 1)] for i in (0, 1)]
                u = s.particle_velocity
                out.append(0.5 * z * sum(float((u[:, i].real @ (nn[i][j] @ u[:, j].real)
                                                + u[:, i].imag @ (nn[i][j] @ u[:, j].imag))) for i in (0, 1) for j in (0, 1)))
                continue
            v[dofs] = (s.particle_velocity[dofs] @ normal) if self.resolved else s.acoustic_pressure[dofs] / z
            out.append(0.5 * z * float(v.real @ (mass @ v.real) + v.imag @ (mass @ v.imag)))
        return np.array(out)

    def result_lines(self) -> list:
        unit = "W" if self.axisymmetric else "W/m"
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles; "
                 f"{self.split_corner_triangles} corner triangle(s) split; wall_model {self.entry['wall_model']}"]
        rows = [self.power(n) for n in ("acoustic_input_power", "viscous_dissipation", "thermal_dissipation",
                                        "impedance_absorbed_power")]
        sent, taken = self.transmission(), self.absorption()
        lost = self.power("porous_dissipation") if self.entry.get("porous_regions") else None
        holes = self.hole_velocities()
        name, cloths = "interior_impedance_dissipation" + ("" if self.axisymmetric else "_per_depth"), self.entry.get("acoustic_screens") or {}
        for j, f in enumerate(self.frequency):
            lines.append(f"{f:.12g} Hz: input {rows[0][j]:.6g} {unit} = viscous {rows[1][j]:.6g} + thermal {rows[2][j]:.6g} "
                         f"+ absorbed {rows[3][j]:.6g}" + ("" if lost is None else f" + porous {lost[j]:.6g}" + (f" (frame {self.power('frame_dissipation')[j]:.6g})" if porous.moving(self.entry) else ""))
                         + (f" + plates {sum(getattr(self.solved[j], name)[tag] for tag in holes):.6g}" if holes else "")
                         + (f" + screens {sum(getattr(self.solved[j], name)[tag] for tag in cloths):.6g}" if cloths else "")
                         + ("" if taken is None or taken[0][j] is None else f"; absorption coefficient {taken[0][j]:.6g}")
                         + ("" if sent is None else f"; transmission loss {sent[2][j]:.6g} dB"))
            lines += [f"  holes of {tag}: up to {v[j]:.3g} m/s (peak), linear up to {limit[j]:.3g} m/s" for tag, (v, limit) in holes.items()]
        lines += bands.lines(self.bands())
        lines += [f"warning at {f:.6g} Hz: {message}" for f, message in self.engine_warnings]
        return lines

    def arrays(self) -> dict:
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "edges": np.asarray(self.solved[0].edges, dtype=np.int64), "frequency": self.frequency,
               "acoustic_pressure": self.acoustic_pressure}
        if self.resolved:
            out["particle_velocity"] = np.array([s.particle_velocity for s in self.solved])
            out["temperature_change"] = np.array([s.temperature_change for s in self.solved])
        if porous.moving(self.entry):
            out["frame_displacement"] = np.array([s.frame_displacement for s in self.solved])
        return out

    def field_specs(self) -> dict:
        a, c = self.arrays(), ["r", "z"] if self.axisymmetric else ["x", "y"]
        p2 = "p2_nodes_then_edge_midpoints"
        rows = {"node_coordinates": ("node_coordinates", "nodes", c), "triangles": (None, "triangle_connectivity", None),
                "triangle_regions": (None, "triangles", None), "edges": (None, "edge_connectivity", None),
                "frequency": ("frequency", "requested_frequencies", None),
                "acoustic_pressure": ("acoustic_pressure", "nodes" if self.resolved else p2, None),
                "particle_velocity": ("particle_velocity", p2, c), "temperature_change": ("temperature_change", p2, None),
                "frame_displacement": ("frame_displacement", p2, c)}
        out = {}
        for key, value in a.items():
            quantity, location, components = rows[key]
            out[key] = {"quantity": quantity, "location": location, "shape": list(value.shape)}
            if components:
                out[key]["components"] = components
        return out

    def _plate_row(self, j, solved, holes, depth) -> dict:
        vo, power, out = results_common.value_object, "interior_impedance_dissipation", {}
        for tag, (velocity, limit) in holes.items():
            row = out[tag] = {"interior_transfer_impedance": results_common.complex_value(
                solved.interior_transfer_impedance[tag], "interior_transfer_impedance")}
            if self.axisymmetric:
                row[power] = vo(float(getattr(solved, power)[tag]), power)
            else:
                value = float(getattr(solved, power + "_per_depth")[tag])
                row[power + "_per_depth"] = vo(value, power + "_per_depth")
                if depth is not None:
                    row[power] = vo(value * depth, power)
            row["hole_particle_velocity"] = vo(float(velocity[j]), "hole_particle_velocity")
            row["hole_particle_velocity_limit"] = vo(float(limit[j]), "hole_particle_velocity_limit")
        return out

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo, cv = results_common.value_object, results_common.complex_value
        doc, p = self.doc, self.entry
        depth = None if self.axisymmetric else depth_03(doc)
        means, sent, taken, holes = self.boundary_means(), self.transmission(), self.absorption(), self.hole_velocities()
        powers = ("viscous_dissipation", "thermal_dissipation", "acoustic_input_power", "impedance_absorbed_power")
        powers += ("porous_dissipation",) if p.get("porous_regions") else ()
        powers += ("frame_dissipation",) if porous.moving(p) else ()
        rows = []
        for j, (f, s) in enumerate(zip(self.frequency, self.solved)):
            row = {"index": j + 1, "frequency": vo(f, "frequency")}
            for power in powers:
                value = float(self.power(power)[j])
                if self.axisymmetric:
                    row[power] = vo(value, power)
                else:
                    row[power + "_per_depth"] = vo(value, power + "_per_depth")
                    if depth is not None:
                        row[power] = vo(value * depth, power)
            if holes:
                row["perforated_plates"] = self._plate_row(j, s, holes, depth)
            if p.get("acoustic_screens"):
                row["acoustic_screens"] = screens.rows(p, s, depth, not self.axisymmetric)
            row.update({key: vo(getattr(s, key), key) for key in ("viscous_boundary_layer_thickness",
                                                                  "thermal_boundary_layer_thickness")})
            if self.resolved:
                row.update({key: {t: float(v) for t, v in getattr(s, key).items()}
                            for key in ("boundary_layer_resolution", "boundary_layer_end_resolution")})
            row["boundaries"] = {tag: {
                "mean_acoustic_pressure": cv(mp[j], "acoustic_pressure"),
                "mean_outward_normal_velocity": cv(mv[j], "outward_normal_velocity"),
                "specific_acoustic_impedance": (cv(mp[j] / mv[j], "specific_acoustic_impedance") if mv[j] != 0 else None),
                "specific_acoustic_impedance_into_gas": (cv(-mp[j] / mv[j], "specific_acoustic_impedance") if mv[j] != 0
                                                         else None)}
                for tag, (mp, mv) in means.items()}
            if sent is not None:
                row["pressure_transfer_ratio"] = cv(sent[0][j], "pressure_transfer_ratio")
                row["power_transmission_coefficient"] = vo(sent[1][j], "power_transmission_coefficient")
                row["transmission_loss"] = vo(sent[2][j], "transmission_loss")
            if taken is not None:
                a = taken[0][j]
                row["sound_absorption_coefficient"] = None if a is None else vo(a, "sound_absorption_coefficient")
            rows.append(row)
        name = common.entry(doc)[0]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "engine": "galerkin.thermoviscous_acoustics." + ("solve_thermoviscous_acoustics" if self.resolved else
                                                                "solve_boundary_layer_acoustics"),
               "wall_model": p["wall_model"], "time_convention": results_common.TIME_CONVENTION,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "gas": {**{k: vo(v, k) for k, v in _gas(doc).items()},
                       "ambient_temperature": vo(p["ambient_temperature"], "ambient_temperature")},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "split_corner_triangles": int(self.split_corner_triangles),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "conditions": {**{key: {t: vo(_real(v), key) for t, v in p[key].items()} for key in CONDITIONS
                                 if p.get(key)}, **{key: list(p[key]) for key in WALL_LISTS if p.get(key)}},
               "impedance_sign": ("specific_acoustic_impedance is mean p over mean v_n with v_n out of the gas, as in the input; "
                                  "specific_acoustic_impedance_into_gas, its negative, is the one seen looking into the gas "
                                  "from a drive"),
               "engine_warnings": [{"frequency": vo(f, "frequency"), "message": m} for f, m in self.engine_warnings],
               "frequencies": rows, "save_fields": doc.si["results"]["save_fields"]}
        if p.get("transmission"):
            out["transmission"] = dict(p["transmission"])
        if taken is not None:
            out["absorption"] = {"at": p["absorption"]["at"], "cut_on_frequency": vo(taken[1], "frequency")}
        if self.bands():
            out["bands"] = bands.summary(p, self.bands())
        if p.get("porous_regions"):
            out["porous_regions"] = porous.summary(doc, p, _held(doc), self.frequency)
        if porous.moving(p):
            out.update(frames.summary(p))
        if holes:
            out["perforated_plates"] = plates.summary(p)
        if p.get("acoustic_screens"):
            out["acoustic_screens"] = screens.summary(p)
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        existing = [n for n in ("summary.json", "model.json", "log.txt", "fields.npz")
                    if (outdir / n).exists() or (outdir / n).is_symlink()]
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
    doc.validate()
    name, p, path = common.entry(doc)
    f = common.frequencies(p)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {PHYSICS}, {'axisymmetric (r, z)' if doc.component.dimension == 'axisymmetric' else 'planar, per depth'}, "
             f"wall_model {p['wall_model']}, {len(f)} frequency(ies) {min(f):.6g} to {max(f):.6g} Hz"]
    lines += [f"  {key} on {', '.join(p[key])}" for key in CONDITIONS + WALL_LISTS if p.get(key)]
    if p.get("transmission"):
        lines.append(f"  transmission from {p['transmission']['from']} to {p['transmission']['to']}")
    if p.get("porous_regions"):
        lines.append("  porous absorbers in region(s) " + ", ".join(sorted(p["porous_regions"])))
    if p.get("perforated_plates"):
        lines.append("  perforated plates on " + ", ".join(sorted(p["perforated_plates"])))
    if p.get("acoustic_screens"):
        lines.append("  screens on " + ", ".join(sorted(p["acoustic_screens"])))
    lines += ["  other boundaries: rigid, no-slip, isothermal walls",
              f"  element_size {common.shown(doc, 'mesh.element_size')}",
              f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUTS[p['wall_model']]}"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=90,
    validate=validate, run=run, summary=summary_text, result_types=(ThermoviscousRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a thermoviscous acoustics stage; use run(document) for acoustics.thermoviscous2d",
    slots=thermoviscous_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
