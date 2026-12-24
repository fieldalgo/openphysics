# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``fsi.steady2d`` and ``fsi.transient2d``: fluid–structure interaction in 2D, per metre of depth.

A format 0.3 document with one version 1 component of dimension ``2d`` is meshed on the region route of the steady
flow kinds (``thermal_regions.build_region_mesh_03``). The physics entry names the solid regions
(``solid_regions``); every other material region is fluid. The kind relabels the mesh to the engine's two regions,
``fluid`` and ``solid``, splits each fluid triangle whose three vertices lie on prescribed-velocity edges or on the
interface (Taylor–Hood needs a velocity node off the fluid's Dirichlet boundary), and calls
galerkin's ``fsi.solve_fsi_steady_2d`` or ``fsi.solve_transient_fsi_2d``: a St. Venant–Kirchhoff solid in plane
strain coupled with incompressible Navier–Stokes flow on a moving fluid mesh.

- Materials: one fluid material (``mass_density``, ``dynamic_viscosity``, numbers) and one solid material
  (``youngs_modulus``, ``poisson_ratio`` and, transient, ``mass_density``; numbers or a ``physmat:`` thermal and
  mechanical record).
- Fluid: ``prescribed_velocity {name: vector}``; in the transient type a component may be a time table. Every other
  fluid boundary is stress free; the interface is a moving no-slip wall. Solid: ``prescribed_displacement {name:
  vector}`` (constants) and, transient, ``body_force_density``. A name acts on its own side's edges only.
- Outputs: ``displacement_probes`` (points of the solid's reference configuration), ``force_boundaries`` (the
  fluid's force on unions of tags; ``interface`` is the solid's wetted boundary), the coupling counts, the engine's
  energies and interface powers (transient) and, from them, the interface-power check of ``W-FSI-INTERFACE-POWER``.
- Documents start at rest. The engine's start options (``consistent_start``) and time integration
  (``spectral_radius``) are passed on only when the document gives them; absent, the engine's defaults apply and the
  summary records the values used.

A failed run is refused (``E-DOMAIN`` at the physics entry, with the step and time reached) and writes nothing. See
docs/packages/simcase/fsi2d.md.
"""

from __future__ import annotations

import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import flow2d, results_common, transient_flow as tf
from ._shared_boundaries import refuse_contradictions
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

STEADY = "fsi.steady2d"
TRANSIENT = "fsi.transient2d"
TYPES = (STEADY, TRANSIENT)
RESULT_FORMATS = {STEADY: "fsi.steady2d-result-v1", TRANSIENT: "fsi.transient2d-result-v1"}
FIELD_LAYOUTS = {STEADY: "fsi2d-taylor-hood-p2p1-svk-p2-v1", TRANSIENT: "fsi2d-transient-taylor-hood-p2p1-svk-p2-v1"}
FLUID_KEYS = ("mass_density", "dynamic_viscosity")
SOLID_KEYS = {STEADY: ("youngs_modulus", "poisson_ratio"), TRANSIENT: ("youngs_modulus", "poisson_ratio", "mass_density")}
MAXIMUM_TIMES = tf.MAXIMUM_TIMES
MAXIMUM_FIELD_BYTES = tf.MAXIMUM_FIELD_BYTES
#: A1 of the registration amendment: the interface-power check's thresholds (fixed before any run)
INTERFACE_WORK_MISMATCH = 5e-2
ENGINE_DEFAULTS = {STEADY: {"relative_tolerance": 1e-8, "iteration_limit": 50, "mesh_stiffness": "area"},
                   TRANSIENT: {"relative_tolerance": 1e-6, "iteration_limit": 100, "mesh_stiffness": "area",
                               "coupling": "iqn-ils", "reuse_steps": 8, "restarts": 2}}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _entry_slots(kind):
    p = "physics.*{" + kind + "}"

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           {"pattern": f"{p}.solid_regions", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.solid_regions[]", "kind": "string"},
           {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.prescribed_displacement", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.prescribed_displacement.*", "kind": "quantity", "quantity": "prescribed_displacement",
            "forms": ["SL", "TA"]},
           {"pattern": f"{p}.displacement_probes", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.displacement_probes.*", "kind": "quantity", "quantity": "position", "forms": ["SL", "TA"]},
           {"pattern": f"{p}.force_boundaries", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.force_boundaries.*", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.force_boundaries.*[]", "kind": "string"},
           {"pattern": f"{p}.relative_tolerance", "kind": "quantity", "quantity": "relative_tolerance",
            "forms": ["BD", "AV"]},
           {"pattern": f"{p}.iteration_limit", "kind": "index"},
           {"pattern": f"{p}.mesh_stiffness", "kind": "enum", "values": ["area", "uniform"]},
           refused("traction", f"{kind} takes no fluid traction: a fluid boundary without data is stress free"),
           refused("initial_velocity", f"{kind} documents start at rest (the engine's start is being decided)"),
           refused("initial_displacement", f"{kind} documents start at rest (the engine's start is being decided)"),
           refused("initial_solid_velocity", f"{kind} documents start at rest (the engine's start is being decided)"),
           refused("fluid_region", f"{kind} names the solid regions in solid_regions; every other region is fluid"),
           refused("solid_region", f"{kind} names the solid regions in solid_regions"),
           refused("element_order", f"{kind} is Taylor–Hood P2–P1 (fluid) and P2 (solid) only"),
           refused("coordinate_system", f"{kind} is planar (per metre of depth) only")]
    out += [refused(key, f"{kind} takes it from materials.<m>")
            for key in ("mass_density", "dynamic_viscosity", "youngs_modulus", "poisson_ratio", "solid_mass_density")]
    if kind == STEADY:
        out += [{"pattern": f"{p}.prescribed_velocity.*", "kind": "quantity", "quantity": "prescribed_velocity",
                 "forms": ["SL", "TA"]},
                refused("body_force_density", f"{STEADY}'s engine takes no body force; {TRANSIENT} takes the solid's"),
                refused("coupling", f"{STEADY} couples by Aitken relaxation, its engine's only scheme"),
                refused("spectral_radius", f"{STEADY} has no time integration"),
                refused("consistent_start", f"{STEADY} has no start"),
                refused("save_every", f"{STEADY} saves one state")]
    else:
        out += tf._value_slots(f"{p}.prescribed_velocity.*", "prescribed_velocity", 2)
        out += [{"pattern": f"{p}.body_force_density", "kind": "quantity", "quantity": "body_force_density",
                 "forms": ["SL", "TA"], "default": None,
                 "default_reason": "absent: no body force on the solid (no value is assumed)"},
                {"pattern": f"{p}.coupling", "kind": "enum", "values": ["iqn-ils", "aitken"]},
                {"pattern": f"{p}.reuse_steps", "kind": "index"},
                {"pattern": f"{p}.restarts", "kind": "index"},
                {"pattern": f"{p}.spectral_radius", "kind": "quantity", "quantity": "spectral_radius",
                 "forms": ["BD", "AV"]},
                {"pattern": f"{p}.consistent_start", "kind": "bool"},
                {"pattern": f"{p}.save_every", "kind": "index"}]
    return out


def fsi2d_slots():
    """The physics slots of the two FSI types (``simcase.slots``), data only."""
    out = _entry_slots(STEADY) + _entry_slots(TRANSIENT)
    reads = {t: [*FLUID_KEYS, *SOLID_KEYS[t]] for t in TYPES}
    out += [{"pattern": "materials.*", "kind": "override", "library": "any",
             "library_properties": ["youngs_modulus", "poisson_ratio", "mass_density"], "reads": reads},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of fluid–structure documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of fluid–structure documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of fluid–structure documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "a fluid–structure document takes one version 1 component of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", "a fluid–structure document takes a 2d component (planar, "
                "per metre of depth)")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p, path = common.entry(doc)
    return name, p, path, p["type"]


def _material_value(doc, mname, key):
    return (doc.si.get("materials") or {}).get(mname, {}).get(key)


def _check_materials(doc, kind, fluid_material, solid_material):
    for role, mname, keys in (("fluid", fluid_material, FLUID_KEYS), ("solid", solid_material, SOLID_KEYS[kind])):
        where = f"materials.{mname}"
        if role == "fluid" and mname.startswith("physmat:"):
            _refuse(f"{where}: the fluid is given by numbers; physmat's fluid records are temperature tables and the "
                    "engine takes constants (write mass_density and dynamic_viscosity)", where)
        if mname not in (doc.si.get("materials") or {}):
            _refuse(f"{where}: region material {mname!r} is not in materials", where, "E-MATERIAL-UNKNOWN")
        for key in keys:
            value = _material_value(doc, mname, key)
            if value is None:
                _refuse(f"{where}.{key}: the {role} material {mname} gives no {key}; {kind} needs it",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
            v = float(value)
            ok = (-1.0 < v < 0.5) if key == "poisson_ratio" else (np.isfinite(v) and v > 0)
            if not ok:
                _refuse(f"{where}.{key}: {key} must be " + ("in (-1, 0.5)" if key == "poisson_ratio" else
                                                             "a finite number > 0"), f"{where}.{key}", "E-DOMAIN")


def _roles(doc, h, p, path):
    """``(solid region names, fluid region names, fluid material, solid material)``; refuses what §2 refuses."""
    regions = [r for r in h.regions() if r["material"] is not None]
    by_name = {r["name"]: r["material"] for r in regions}
    if h.background.get("material") is not None:
        by_name.setdefault("background", h.background["material"])
    solids = p.get("solid_regions") or []
    if not solids:
        _refuse(f"{path}.solid_regions: name at least one solid region", f"{path}.solid_regions", "E-KEY-MISSING")
    for k, sname in enumerate(solids):
        if sname not in by_name:
            _refuse(f"{path}.solid_regions[{k}]: {sname!r} is not a material region (the regions are "
                    f"{sorted(by_name)})", f"{path}.solid_regions[{k}]", "E-SELECTION-UNKNOWN")
    if len(set(solids)) != len(solids):
        _refuse(f"{path}.solid_regions: a region is named twice", f"{path}.solid_regions")
    fluids = [n for n in by_name if n not in solids]
    if not fluids:
        _refuse(f"{path}.solid_regions: every material region is solid; a fluid–structure document needs a fluid",
                f"{path}.solid_regions")
    fluid_m, solid_m = {by_name[n] for n in fluids}, {by_name[n] for n in solids}
    if len(fluid_m) > 1 or len(solid_m) > 1:
        _refuse("materials: the fluid regions use " + ", ".join(sorted(fluid_m)) + " and the solid regions "
                + ", ".join(sorted(solid_m)) + "; the engine takes one material per role", "materials")
    return solids, fluids, fluid_m.pop(), solid_m.pop()


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import (boundary_names, exterior_sides, handoff_03, mesh_controls_03,
                                  region_mesh_settings_03)
    if doc.si is None:
        _refuse('a fluid–structure document reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path, kind = _entry(doc)
    if not doc.is_version_1 or doc.component.dimension != "2d":
        _refuse(f"{kind} takes a version 1 geometry block with one 2d component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    reserved = "the boundary name 'interface' is the fluid–solid interface, which the kind tags itself; rename it"
    if "interface" in (comp.selections or {}):
        _refuse(f"{where}.selections.interface: {reserved}", f"{where}.selections.interface")
    for k, entry in enumerate(comp.boundary_tags or []):
        if entry.get("tag") == "interface":
            _refuse(f"{where}.boundary_tags[{k}].tag: {reserved}", f"{where}.boundary_tags[{k}].tag")
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {kind} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    _solids, _fluids, fluid_m, solid_m = _roles(doc, h, p, path)
    _check_materials(doc, kind, fluid_m, solid_m)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for key in ("prescribed_velocity", "prescribed_displacement"):
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, axis, what=key, interior=interior)
            if isinstance(value, dict) and not (key == "prescribed_velocity" and kind == TRANSIENT):
                _refuse(f"{at}: {key} is a vector of constants here" + (
                    f" (time tables are for {TRANSIENT}'s prescribed_velocity)" if key == "prescribed_velocity"
                    else ""), at, "E-VALUE-FORM")
            tf.check_vector(value, at, key, 2)
    if not p.get("prescribed_displacement"):
        _refuse(f"{path}.prescribed_displacement: hold the solid by at least one boundary (a clamp is [0, 0] m)",
                f"{path}.prescribed_displacement", "E-KEY-MISSING")
    if kind == TRANSIENT and p.get("body_force_density") is not None:
        tf.check_vector(p["body_force_density"], f"{path}.body_force_density", "body_force_density", 2)
    for pname, point in (p.get("displacement_probes") or {}).items():
        if isinstance(point, dict) or len(point) != 2:
            _refuse(f"{path}.displacement_probes.{pname}: a probe is a point [x, y] of the solid's reference "
                    "configuration", f"{path}.displacement_probes.{pname}", "E-VALUE-FORM")
    for fname, tags in (p.get("force_boundaries") or {}).items():
        at = f"{path}.force_boundaries.{fname}"
        if not tags:
            _refuse(f"{at}: name at least one boundary (the interface is \"interface\")", at, "E-KEY-MISSING")
        for k, tag in enumerate(tags):
            if tag != "interface":
                common.check_boundary_name(tag, f"{at}[{k}]", allowed, axis, what="force_boundaries",
                                           interior=interior)
    if p.get("relative_tolerance") is not None and not (0 < float(p["relative_tolerance"]) < 1):
        _refuse(f"{path}.relative_tolerance: in (0, 1)", f"{path}.relative_tolerance", "E-DOMAIN")
    for key in ("iteration_limit",):
        if p.get(key) is not None and int(p[key]) < 1:
            _refuse(f"{path}.{key}: an integer >= 1", f"{path}.{key}", "E-DOMAIN")
    if kind == TRANSIENT:
        if p.get("spectral_radius") is not None and not (0.0 <= float(p["spectral_radius"]) <= 1.0):
            _refuse(f"{path}.spectral_radius: in [0, 1] (absent: the engine's default)", f"{path}.spectral_radius",
                    "E-DOMAIN")
        if p.get("save_every") is not None and int(p["save_every"]) < 1:
            _refuse(f"{path}.save_every: an integer >= 1", f"{path}.save_every", "E-DOMAIN")
        from .transient_thermal_contract import study_times_03
        if doc.si["study"].get("type") != "transient":
            _refuse(f'study: {kind} takes {{"type": "transient", "time": [...]}}', "study.type")
        if len(study_times_03(doc)) > MAXIMUM_TIMES:
            _refuse(f"study.time: {kind} takes at most {MAXIMUM_TIMES:,} instants", "study.time", "E-DOMAIN")
    elif doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} is steady; it takes {{"type": "single"}} ({TRANSIENT} takes a transient study)',
                "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")
    # the stress-free notes are decided after meshing, from the fluid edges no prescribed velocity covers
    # (open_fluid_notes): a name in prescribed_displacement holds only its solid edges


# ----------------------------------------------------------------------------- the mesh

def _edges_of(tri):
    return np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)


@dataclass
class Meshed:
    """The engine's mesh and what the kind learned while building it."""
    mesh: object                         # galerkin Mesh with regions "fluid" (0) and "solid" (1)
    region_mesh: object                  # simcase's region mesh, before relabelling and splitting
    region_materials: dict
    solid_regions: list
    split: int
    interface_edges: int
    edges_used: dict                     # {key: {name: edge count}}
    thin: list = field(default_factory=list)
    seconds: float = 0.0


def relabel(mesh, solid_regions):
    from galerkin.mesh import Mesh
    names = list(mesh.region_names)
    ids = [names.index(n) for n in solid_regions]
    regions = np.where(np.isin(np.asarray(mesh.regions), ids), 1, 0)
    return Mesh(np.asarray(mesh.nodes, float), np.asarray(mesh.triangles, int),
                {k: np.asarray(v).copy() for k, v in mesh.boundary.items()},
                {k: np.asarray(v).copy() for k, v in mesh.boundary_edges.items()},
                regions=regions, region_names=["fluid", "solid"])


def split_fluid_corners(mesh, tags):
    """``(mesh, count)``: each fluid triangle whose three vertices lie on edges of ``tags`` (the prescribed-velocity
    names) or on the interface split at its centroid into three; the solid is not touched. flow2d's
    ``split_corner_triangles`` with the interface added: Taylor–Hood needs a velocity node off the fluid's Dirichlet
    boundary in every triangle."""
    from galerkin.mesh import Mesh
    nodes, tri, regions = (np.asarray(mesh.nodes, float), np.asarray(mesh.triangles, int),
                           np.asarray(mesh.regions))
    edges = _edges_of(tri)
    owner = np.tile(regions, 3)
    on = np.zeros(len(nodes), dtype=bool)
    for tag in tags:
        on[np.asarray(mesh.boundary_edges[tag], dtype=int).ravel()] = True
    fluid_edges = {tuple(e) for e in edges[owner == 0].tolist()}
    solid_edges = {tuple(e) for e in edges[owner == 1].tolist()}
    for a, b in fluid_edges & solid_edges:
        on[a] = on[b] = True
    bad = np.flatnonzero((regions == 0) & on[tri].all(axis=1))
    if not len(bad):
        return mesh, 0
    centroid = nodes[tri[bad]].mean(axis=1)
    c = len(nodes) + np.arange(len(bad))
    a, b, cc = tri[bad, 0], tri[bad, 1], tri[bad, 2]
    keep = np.setdiff1d(np.arange(len(tri)), bad)
    # flow2d's order: the triangles in index order, each one's three pieces together
    pieces = np.stack([np.stack([a, b, c], 1), np.stack([b, cc, c], 1), np.stack([cc, a, c], 1)], 1).reshape(-1, 3)
    tri = np.concatenate([tri[keep], pieces])
    regions = np.concatenate([regions[keep], np.zeros(3 * len(bad), dtype=regions.dtype)])
    out = Mesh(np.vstack([nodes, centroid]), tri, {k: np.asarray(v).copy() for k, v in mesh.boundary.items()},
               {k: np.asarray(v).copy() for k, v in mesh.boundary_edges.items()}, regions=regions,
               region_names=list(mesh.region_names))
    return out, int(len(bad))


def _side_edges(mesh, tag, side):
    """The edges of ``tag`` that border a triangle of ``side`` (0 fluid, 1 solid) and no triangle of the other."""
    tri, regions = np.asarray(mesh.triangles, int), np.asarray(mesh.regions)
    edges = _edges_of(tri)
    owner = np.tile(regions, 3)
    mine = {tuple(e) for e in edges[owner == side].tolist()}
    other = {tuple(e) for e in edges[owner != side].tolist()}
    e = np.sort(np.asarray(mesh.boundary_edges.get(tag, np.zeros((0, 2))), dtype=int).reshape(-1, 2), axis=1)
    return [tuple(x) for x in e.tolist() if tuple(x) in mine and tuple(x) not in other]


def _solid_parts(mesh):
    """Connected solid parts: lists of solid triangle indices."""
    tri, regions = np.asarray(mesh.triangles, int), np.asarray(mesh.regions)
    solid = np.flatnonzero(regions == 1)
    parent = {int(i): int(i) for i in solid}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    by_edge = {}
    for i in solid.tolist():
        for e in ((tri[i, 0], tri[i, 1]), (tri[i, 1], tri[i, 2]), (tri[i, 2], tri[i, 0])):
            by_edge.setdefault(tuple(sorted(int(v) for v in e)), []).append(i)
    for owners in by_edge.values():
        for j in owners[1:]:
            parent[find(j)] = find(owners[0])
    parts = {}
    for i in solid.tolist():
        parts.setdefault(find(i), []).append(i)
    return list(parts.values())


def build(doc):
    """The engine's mesh for a validated document; refuses what needs the mesh (§2, A4)."""
    name, p, path, kind = _entry(doc)
    region_mesh, region_materials, seconds = common.mesh(doc)
    solids = list(p["solid_regions"])
    for k, sname in enumerate(solids):
        if sname not in list(region_mesh.region_names):
            _refuse(f"{path}.solid_regions[{k}]: region {sname!r} has no triangles in the mesh",
                    f"{path}.solid_regions[{k}]", "E-SELECTION-UNKNOWN")
    mesh = relabel(region_mesh, solids)
    tri, regions = np.asarray(mesh.triangles, int), np.asarray(mesh.regions)
    edges = _edges_of(tri)
    owner = np.tile(regions, 3)
    interface = {tuple(e) for e in edges[owner == 0].tolist()} & {tuple(e) for e in edges[owner == 1].tolist()}
    if not interface:
        _refuse(f"{path}.solid_regions: the solid regions share no edge with the fluid; there is no interface",
                f"{path}.solid_regions")
    used = {}
    for key, side in (("prescribed_velocity", 0), ("prescribed_displacement", 1)):
        used[key] = {}
        for bname in p.get(key) or {}:
            found = _side_edges(mesh, bname, side)
            if not found:
                at = f"{path}.{key}.{bname}"
                _refuse(f"{at}: {bname!r} has no edge on the {'fluid' if side == 0 else 'solid'} side (a "
                        f"{key} acts on the {'fluid' if side == 0 else 'solid'} edges of a name only)", at,
                        "E-SELECTION-UNKNOWN")
            used[key][bname] = len(found)
    for key, side in (("prescribed_velocity", 0), ("prescribed_displacement", 1)):
        refuse_contradictions(lambda name, side=side: _side_edges(mesh, name, side), p.get(key) or {}, f"{path}.{key}")
    open_fluid_notes(doc, mesh, interface)
    held = set()
    for bname in p["prescribed_displacement"]:
        for a, b in _side_edges(mesh, bname, 1):
            held.update((a, b))
    for part in _solid_parts(mesh):
        if not held & set(tri[part].ravel().tolist()):
            centre = np.asarray(mesh.nodes)[tri[part]].reshape(-1, 2).mean(axis=0)
            _refuse(f"{path}.prescribed_displacement: a solid part near ({centre[0]:.6g}, {centre[1]:.6g}) is held by "
                    "no prescribed displacement; it would float", f"{path}.prescribed_displacement")
    prescribed = set()                      # both kinds: an enclosed fluid has no pressure level
    for bname in p["prescribed_velocity"]:
        prescribed.update(_side_edges(mesh, bname, 0))
    exterior_fluid = [e for e, c in zip(*np.unique(edges[owner == 0], axis=0, return_counts=True)) if c == 1]
    open_ = [tuple(e) for e in np.asarray(exterior_fluid).tolist() if tuple(e) not in interface
             and tuple(e) not in prescribed]
    if not open_:
        _refuse(f"{path}.prescribed_velocity: every exterior fluid edge carries a prescribed velocity, so the "
                "fluid's pressure level is fixed by no condition and the solid's load is arbitrary (and, in "
                f"{TRANSIENT}, an incompressible fluid enclosed by a moving solid has no solution); leave one "
                "boundary without data (stress free)", f"{path}.prescribed_velocity")
    thin = []
    names = list(region_mesh.region_names)
    for sname in solids:
        sid = names.index(sname)
        stri = tri[np.asarray(region_mesh.regions) == sid]
        sedges = _edges_of(stri)
        _u, counts = np.unique(sedges, axis=0, return_counts=True)
        boundary_nodes = set(_u[counts == 1].ravel().tolist())
        if set(stri.ravel().tolist()) <= boundary_nodes:
            thin.append(sname)
    mesh, split = split_fluid_corners(mesh, list(p["prescribed_velocity"]))
    return Meshed(mesh, region_mesh, region_materials, solids, split, len(interface), used, thin, seconds)


def candidate_names(doc):
    """The boundary names a stress-free note may name: the domain sides (not an axis) and the exterior tags (``outer``
    only where a void feature makes it), as the steady flow kinds list them."""
    from .thermal_regions import boundary_names, exterior_sides, handoff_03
    h = handoff_03(doc)
    _allowed, axis = common.boundary_choices(h)
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    return [s for s in exterior_sides(h)[1] if s != axis] + tags


def open_fluid_notes(doc, mesh, interface):
    """``I-DEFAULT-BOUNDARY`` for each candidate name with exterior fluid edges that no prescribed velocity covers:
    those edges are stress-free. Decided on the relabelled mesh, so a name in prescribed_displacement (which holds
    solid edges only) or a selection that covers a side are counted by their edges, not by their names."""
    from physmat.units import Diagnostic
    name, p, _path, _kind = _entry(doc)
    covered = set()
    for bname in p.get("prescribed_velocity") or {}:
        covered.update(_side_edges(mesh, bname, 0))
    for tag in candidate_names(doc):
        if tag not in mesh.boundary_edges:
            continue
        fluid = [e for e in _side_edges(mesh, tag, 0) if e not in interface]
        free = [e for e in fluid if e not in covered]
        if not free:
            continue
        where = f"physics.{name}.traction.{tag}"
        text = (f"boundary {tag!r} has no condition on its fluid edges: they are stress-free (traction 0 Pa), so "
                "fluid may cross them; give a wall prescribed_velocity [0, 0] m/s") if len(free) == len(fluid) else (
                f"boundary {tag!r} is partly stress-free: {len(free)} of its {len(fluid)} fluid edges have no "
                "prescribed velocity")
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, text)
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


def _coarse_mesh(doc, warning):
    """The engine's ``FsiMeshWarning`` as W-FSI-SOLID-CELLS or W-FSI-FLUID-CELLS at the mesh's element size."""
    from physmat.units import Diagnostic
    solids = " and ".join(repr(s) for s in _entry(doc)[1]["solid_regions"])
    code, change = (("W-FSI-SOLID-CELLS", f"halve the element_size of the solid region {solids} in mesh.controls, to at least two "
                     "cells through the thickness") if warning.part == "solid" else
                    ("W-FSI-FLUID-CELLS", "halve the cells of the fluid, first in the gaps and beside the solid, where it is "
                     "fastest"))
    found = Diagnostic(code, "mesh.element_size", f"{warning}. To see how far off this run is, {change}, and compare")
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


#: |sum F.u| / sum |F.u| of the interface below which the two sides' loads are told to cancel (0.39 at most in 78 plates behind a
#: cylinder, 0.49 at least in 87 blocks, walls and hanging plates)
BALANCED = 0.4


def _balanced_load(doc, ratio):
    """``I-FSI-BALANCED-LOAD`` where the displacement is a small difference of the loads on the sides of the solid."""
    from physmat.units import Diagnostic
    if not ratio < BALANCED:
        return
    found = Diagnostic("I-FSI-BALANCED-LOAD", _entry(doc)[2], (
        f"the fluid's forces on the sides of the solid almost cancel: their work on its displacement is {ratio:.2g} of the sum of its "
        "parts. The displacement is a small difference of large loads, and a mesh that gives the drag well can miss it by 10 to 30 %, "
        "which the mesh check does not see. Halve the cells of the solid and of the fluid beside it, and compare the displacement"))
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)


def _thin_diagnostics(doc, meshed):
    from physmat.units import Diagnostic
    comp = doc.component
    for sname in meshed.thin:
        idx = next((i for i, f in enumerate(comp.features) if getattr(f, "name", None) == sname), None)
        where = (f"geometry.components.{comp.name}.features[{idx}]" if idx is not None
                 else f"geometry.components.{comp.name}.background")
        found = Diagnostic("I-FSI-THIN-SOLID", where,
                           f"solid region {sname!r} is 1 triangle across at its thinnest: no mesh vertex is interior to it. A P2 "
                           "triangle carries a quadratic displacement across the thickness, so bending is represented, "
                           "too stiffly in a nearly incompressible or long and thin cell, and stresses across it are "
                           "coarse; refine the region to resolve them")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- the solve

def _solver_options(p, kind):
    """The engine's optional arguments the document gives (absent ones keep the engine's defaults)."""
    keys = ["relative_tolerance", "iteration_limit", "mesh_stiffness"]
    if kind == TRANSIENT:
        keys += ["coupling", "reuse_steps", "restarts", "spectral_radius", "consistent_start"]
    out = {}
    for key in keys:
        if p.get(key) is not None:
            value = p[key]
            if key in ("iteration_limit", "reuse_steps", "restarts"):
                value = int(value)
            elif key in ("relative_tolerance", "spectral_radius"):
                value = float(value)
            elif key == "consistent_start":
                value = bool(value)
            out[key] = value
    return out


def solver_arguments(doc, meshed):
    """The keyword arguments of the engine call (``mesh`` excluded) and the shared points taken."""
    name, p, path, kind = _entry(doc)
    materials = doc.si.get("materials") or {}
    fmat = meshed.region_materials[next(n for n in meshed.region_materials if n not in meshed.solid_regions)]
    smat = meshed.region_materials[meshed.solid_regions[0]]
    mesh = meshed.mesh
    if kind == STEADY:
        prescribed = {b: tuple(float(c) for c in v) for b, v in p["prescribed_velocity"].items()}
        velocity, taken, _flow = flow2d.boundary_values(mesh, prescribed)
    else:
        parts = {b: tf.parts_of(v, 2) for b, v in p["prescribed_velocity"].items()}
        velocity, taken = tf.BoundaryVelocities(lambda values: flow2d.boundary_values(mesh, values),
                                                parts).arguments(tf.study_times(doc)[0])
    velocity = _interface_wins(doc, mesh, velocity, taken)
    kwargs = {"mass_density": float(materials[fmat]["mass_density"]),
              "dynamic_viscosity": float(materials[fmat]["dynamic_viscosity"]),
              "prescribed_velocity": velocity,
              "youngs_modulus": float(materials[smat]["youngs_modulus"]),
              "poisson_ratio": float(materials[smat]["poisson_ratio"]),
              "prescribed_displacement": {b: tuple(float(c) for c in v)
                                          for b, v in p["prescribed_displacement"].items()},
              **_solver_options(p, kind)}
    if kind == TRANSIENT:
        kwargs["solid_mass_density"] = float(materials[smat]["mass_density"])
        kwargs["time"] = tf.study_times(doc)
        body = p.get("body_force_density")
        if body is not None:
            kwargs["body_force_density"] = tuple(float(c) for c in body)
    return kwargs, taken


def _edge_points(mesh, edges):
    """The points galerkin prescribes on ``edges`` (vertices and midpoints), as flow2d.boundary_points makes them."""
    edges = np.asarray(list(edges), dtype=int).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    if not len(edges):
        return set()
    pts = np.concatenate([nodes[np.unique(edges)], 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    return {tuple(pt) for pt in pts.tolist()}


def _interface_edges(mesh):
    tri, regions = np.asarray(mesh.triangles, int), np.asarray(mesh.regions)
    edges = _edges_of(tri)
    owner = np.tile(regions, 3)
    return {tuple(e) for e in edges[owner == 0].tolist()} & {tuple(e) for e in edges[owner == 1].tolist()}


def _no_slip_at(value, points, transient):
    """``value`` (a constant or a callback) with zero velocity at ``points``: the interface's no-slip value."""
    def at(x, y, *t):
        x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        out = np.empty(x.shape + (2,))
        out[...] = value(x, y, *t) if callable(value) else value
        for index in np.ndindex(x.shape):
            if (float(x[index]), float(y[index])) in points:
                out[index] = 0.0
        return out
    if transient:
        return lambda x, y, t: at(x, y, t)
    return lambda x, y: at(x, y)


def _interface_wins(doc, mesh, velocity, taken):
    """Where a prescribed-velocity name meets the interface, the interface's no-slip value wins: zero, at every
    shared point when steady (the steady interface does not move) and, when transient, at the points a prescribed
    displacement holds (a clamped corner does not move). A transient shared point the solid can move is refused:
    a fixed velocity there contradicts the moving wall. The overridden points are counted in ``taken`` under
    ``interface``."""
    _name, p, path, kind = _entry(doc)
    interface = _edge_points(mesh, _interface_edges(mesh))
    held = set()
    for bname in p["prescribed_displacement"]:
        held |= _edge_points(mesh, _side_edges(mesh, bname, 1))
    out = dict(velocity)
    for tag, value in velocity.items():
        shared = _edge_points(mesh, _side_edges(mesh, tag, 0)) & interface
        if not shared:
            continue
        if kind == TRANSIENT and shared - held:
            x, y = sorted(shared - held)[0]
            at = f"{path}.prescribed_velocity.{tag}"
            _refuse(f"{at}: {tag!r} meets the solid at ({x:.6g}, {y:.6g}) m, where the solid can move; a fixed "
                    "velocity there contradicts the moving wall. End the name before the solid, or hold the solid "
                    "there by a prescribed displacement", at)
        out[tag] = _no_slip_at(value, shared, kind == TRANSIENT)
        taken.setdefault(tag, {})["interface"] = len(shared)
    return out


def _probe_points(doc):
    _name, p, _path, _kind = _entry(doc)
    probes = p.get("displacement_probes") or {}
    return list(probes), np.array([[float(c) for c in v] for v in probes.values()]).reshape(-1, 2)


def _check_probes(doc, meshed):
    """A probe outside the solid's reference triangles is refused before the solve."""
    _name, _p, path, _kind = _entry(doc)
    names, points = _probe_points(doc)
    mesh = meshed.mesh
    tri = np.asarray(mesh.triangles, int)[np.asarray(mesh.regions) == 1]
    nodes = np.asarray(mesh.nodes, float)
    p0, p1, p2 = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
    for pname, q in zip(names, points):
        d = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
        l1 = ((q[0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1])) / d
        l2 = ((p1[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1]) - (q[0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])) / d
        if not np.any((l1 >= -1e-9) & (l2 >= -1e-9) & (l1 + l2 <= 1 + 1e-9)):
            at = f"{path}.displacement_probes.{pname}"
            _refuse(f"{at}: the point ({q[0]:.6g}, {q[1]:.6g}) m is not in the solid's reference configuration", at,
                    "E-SELECTION-UNKNOWN")


def kept_indices(count, every):
    """The instants whose fields are kept: time[0], every ``every``-th instant and the last."""
    keep = list(range(0, count, every))
    if keep[-1] != count - 1:
        keep.append(count - 1)
    return keep


def _check_size(doc, meshed):
    _name, p, path, kind = _entry(doc)
    if kind != TRANSIENT:
        return
    n = len(tf.study_times(doc))
    kept = len(kept_indices(n, int(p.get("save_every") or 1)))
    tri, regions = np.asarray(meshed.mesh.triangles), np.asarray(meshed.mesh.regions)
    nf = len(np.unique(tri[regions == 0])); ef = len(np.unique(_edges_of(tri[regions == 0]), axis=0))
    ns = len(np.unique(tri[regions == 1])); es = len(np.unique(_edges_of(tri[regions == 1]), axis=0))
    size = 8 * kept * (2 * (nf + ef) + nf + 2 * nf + 2 * (ns + es))
    if size > MAXIMUM_FIELD_BYTES:
        _refuse(f"{path}: the kept fields would take about {size / 1024 ** 3:.3g} GiB ({kept:,} of {n:,} instants keep "
                f"fields); the limit is {MAXIMUM_FIELD_BYTES / 1024 ** 3:g} GiB. Raise save_every, take fewer study "
                "times or a coarser mesh.", path, "E-DOMAIN")


def unknowns(meshed):
    """``(fluid, solid)`` unknowns: P2 velocity and P1 pressure on the fluid, P2 displacement on the solid."""
    tri, regions = np.asarray(meshed.mesh.triangles), np.asarray(meshed.mesh.regions)
    out = []
    for side in (0, 1):
        t = tri[regions == side]
        n, e = len(np.unique(t)), len(np.unique(_edges_of(t), axis=0))
        out.append(2 * (n + e) + (n if side == 0 else 0))
    return tuple(out)


def cost_line(meshed, kind, steps):
    """The line printed before the solve (registration section 8): the unknowns and the order of the work."""
    fluid, solid = unknowns(meshed)
    head = f"unknowns: {fluid:,} fluid (P2 velocity, P1 pressure) and {solid:,} solid (P2 displacement)"
    if kind == STEADY:
        return head + "; a steady coupling of a few to a few dozen fluid and solid solves"
    return (head + f"; {steps:,} steps, about {4 * steps:,} coupling iterations (about 4 per step with IQN-ILS in "
            "the engine's runs), each one fluid and one solid factorization")


def _failure(exc, path):
    """An engine failure as ``E-DOMAIN`` at the physics entry (amendment A2), with the engine's words and, for a fluid
    iteration that failed, what a document can change."""
    from galerkin.navier_stokes import NavierStokesConvergenceError
    advice = ""
    if isinstance(exc.__cause__, NavierStokesConvergenceError):
        advice = (". The flow may be too fast for a steady solution started from rest, or not steady at all: lower the "
                  "prescribed velocity, or follow the start in time with fsi.transient2d; a finer mesh rarely helps")
    raise DocumentError(f"{path}: the fluid–structure solve did not converge: {exc}{advice}", path=path,
                        code="E-DOMAIN") from exc


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path, kind = _entry(doc)
    meshed = build(doc)
    _thin_diagnostics(doc, meshed)
    _check_probes(doc, meshed)
    _check_size(doc, meshed)
    kwargs, taken = solver_arguments(doc, meshed)
    if verbose:
        print(cost_line(meshed, kind, len(kwargs["time"]) - 1 if kind == TRANSIENT else 0))
    from galerkin.fsi import (FsiConvergenceError, FsiMeshWarning, SolidConvergenceError, solve_fsi_steady_2d,
                              solve_transient_fsi_2d)
    start = time.perf_counter()
    try:
        if kind == STEADY:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                solved = solve_fsi_steady_2d(meshed.mesh, **kwargs)
            for item in caught:
                if isinstance(item.message, FsiMeshWarning):
                    _coarse_mesh(doc, item.message)
                else:
                    warnings.warn_explicit(item.message, item.category, item.filename, item.lineno)
            _balanced_load(doc, solved.interface_work_ratio)
        else:
            solved = solve_transient_fsi_2d(meshed.mesh, **kwargs)
    except (FsiConvergenceError, SolidConvergenceError) as exc:
        _failure(exc, path)
    except ValueError as exc:
        if "invert" in str(exc) or "collapse" in str(exc):
            _failure(exc, path)
        if "overlapping interiors" in str(exc):          # the steady engine's moved fluid mesh, built as a Mesh
            _failure(ValueError(f"the moved fluid mesh inverts a triangle ({exc})"), path)
        common.solver_refusal(exc, path)
    result = Fsi2DRunResult(doc, meshed, kwargs, taken, solved,
                            {"mesh": meshed.seconds, "solve": time.perf_counter() - start}, [])
    result.check_interface_power()
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

def _cumulative(time, f):
    """The trapezoid integral of f from time[0] to every instant."""
    t, f = np.asarray(time, float), np.asarray(f, float)
    return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))])


def interface_power_check(time, solid_power, fluid_power) -> float:
    """The interface work mismatch: the largest |int_0^t (W_s - W_f) dt| over the run, relative to the larger of
    int |W_s| dt and int |W_f| dt over the run (trapezoid rule on the instants; 0 when both powers vanish). A
    step-to-step alternation that cancels does not count; a drift of the work exchanged does."""
    gap = float(np.max(np.abs(_cumulative(time, np.asarray(solid_power, float) - np.asarray(fluid_power, float)))))
    scale = float(max(_cumulative(time, np.abs(solid_power))[-1], _cumulative(time, np.abs(fluid_power))[-1]))
    return gap / scale if scale > 0 else 0.0


def interface_power_warns(mismatch) -> bool:
    return mismatch > INTERFACE_WORK_MISMATCH


@dataclass
class Fsi2DRunResult:
    """A fluid–structure result in SI, per metre of depth: ``solved`` is galerkin's ``SteadyFsi2DResult`` or
    ``TransientFsi2DResult``; ``meshed`` the engine's mesh and what the kind learned building it."""
    doc: Document
    meshed: Meshed
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list

    @property
    def physics_type(self) -> str:
        return _entry(self.doc)[3]

    @property
    def transient(self) -> bool:
        return self.physics_type == TRANSIENT

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.physics_type]

    @property
    def fluid_properties(self):
        kw = self.solver_arguments
        return {"mass_density": kw["mass_density"], "dynamic_viscosity": kw["dynamic_viscosity"]}

    @property
    def probes(self) -> dict:
        """{name: (2,) steady, or (S+1, 2) transient} m, at the probe's reference point."""
        names, points = _probe_points(self.doc)
        if not names:
            return {}
        values = np.asarray(self.solved.solid.evaluate(points))
        if self.transient:
            return {n: values[:, k] for k, n in enumerate(names)}
        return {n: values[k] for k, n in enumerate(names)}

    @property
    def forces(self) -> dict:
        """{name: (2,) steady, or (S, 2) transient at time[1:]} N/m: the fluid's force on the union of tags, by the
        engine's definition of its interface force: at the nodes the tags share with a face of prescribed velocity
        (the interface's included), that face's discrete traction is taken out."""
        from galerkin.fsi import fluid_boundary_force, fluid_boundary_force_history
        _name, p, _path, _kind = _entry(self.doc)
        out = {}
        flow = self.solved.flow
        velocity = {t: v for t, v in self.solver_arguments["prescribed_velocity"].items()
                    if t in flow.mesh.boundary_edges}
        velocity["interface"] = (0.0, 0.0)
        for fname, tags in (p.get("force_boundaries") or {}).items():
            present = [t for t in tags if t in flow.mesh.boundary_edges]
            if not present:
                out[fname] = None
                continue
            fn = fluid_boundary_force_history if self.transient else fluid_boundary_force
            out[fname] = np.asarray(fn(flow, present, **self.fluid_properties, prescribed_velocity=velocity))
        return out

    def check_interface_power(self):
        """``W-FSI-INTERFACE-POWER`` when the work the two sides exchange across the interface parts (transient
        only); returns the interface work mismatch."""
        if not self.transient:
            return None
        from physmat.units import Diagnostic
        _name, _p, path, _kind = _entry(self.doc)
        s = self.solved
        e = interface_power_check(s.time, s.interface_power_solid, s.interface_power_fluid)
        if interface_power_warns(e):
            found = Diagnostic("W-FSI-INTERFACE-POWER", path,
                               f"The work the fluid and the solid exchange across the interface parts by up to {e:.1%} "
                               "of the larger of the two works over the run. The coupled energy may not be conserved. "
                               "The engine's interface transfer has a recorded defect, and until it is fixed a smaller "
                               "time step can make a run worse. Compare the probes with a tighter relative_tolerance, "
                               "another time step and spectral_radius 0.8 (generalized-α) before relying on them")
            if not any(x.code == found.code and x.path == found.path for x in self.doc.diagnostics):
                self.doc.diagnostics.append(found)
        return e

    def arrays(self) -> dict:
        """The saved arrays, named as the registry names them: the fluid's ``velocity`` and ``pressure``, the
        solid's ``displacement`` and ``solid_velocity``. ``node_coordinates`` are the vertices of the whole reference
        mesh; each side's connectivity is local to its own vertices, which ``fluid_node_map`` and ``solid_node_map``
        give in the whole mesh."""
        s = self.solved
        flow, solid = s.flow, s.solid
        out = {"node_coordinates": np.asarray(self.solved_mesh.nodes, float),
               "fluid_triangles": np.asarray(flow.mesh.triangles, np.int64),
               "fluid_edges": np.asarray(flow.edges, np.int64),
               "solid_triangles": np.asarray(solid.mesh.triangles, np.int64),
               "solid_edges": np.asarray(solid.edges, np.int64),
               "fluid_node_map": np.asarray(s.fluid_node_map, np.int64),
               "solid_node_map": np.asarray(s.solid_node_map, np.int64)}
        if not self.transient:
            # the steady flow is solved on the moved fluid mesh: position gives its vertices
            out.update({"position": np.asarray(flow.mesh.nodes, float),
                        "velocity": np.asarray(flow.velocity, float), "pressure": np.asarray(flow.pressure, float),
                        "displacement": np.asarray(solid.displacement, float)})
            return out
        _name, p, _path, _kind = _entry(self.doc)
        keep = kept_indices(len(s.time), int(p.get("save_every") or 1))
        kept_pressure = [k - 1 for k in keep if k >= 1]
        out.update({"time": np.asarray(s.time, float), "kept_time_index": np.asarray(keep, np.int64),
                    "position": np.asarray(flow.node_coordinates, float)[keep],
                    "velocity": np.asarray(flow.velocity, float)[keep],
                    "pressure": np.asarray(flow.pressure, float)[kept_pressure],
                    "displacement": np.asarray(solid.displacement, float)[keep],
                    "solid_velocity": np.asarray(solid.velocity, float)[keep]})
        return out

    @property
    def solved_mesh(self):
        return self.meshed.mesh

    def field_specs(self) -> dict:
        a = self.arrays()

        def spec(name, quantity, location, components=False, axis=None):
            out = {"quantity": quantity, "location": location, "shape": list(a[name].shape)}
            if components:
                out["components"] = ["x", "y"]
            if axis is not None:
                out["time_axis"] = axis
            return out
        timed = "kept_time_index" if self.transient else None
        out = {"node_coordinates": spec("node_coordinates", "node_coordinates", "reference_vertices", True),
               "fluid_triangles": spec("fluid_triangles", None, "fluid_triangle_connectivity"),
               "fluid_edges": spec("fluid_edges", None, "fluid_edge_connectivity"),
               "solid_triangles": spec("solid_triangles", None, "solid_triangle_connectivity"),
               "solid_edges": spec("solid_edges", None, "solid_edge_connectivity"),
               "fluid_node_map": spec("fluid_node_map", None, "fluid_vertices"),
               "solid_node_map": spec("solid_node_map", None, "solid_vertices"),
               "velocity": spec("velocity", "velocity", "fluid_p2_nodes_then_edge_midpoints", True, timed),
               "pressure": spec("pressure", "pressure", "fluid_vertices", False,
                                "kept_time_index[1:]" if self.transient else None),
               "displacement": spec("displacement", "displacement", "solid_p2_nodes_then_edge_midpoints", True, timed)}
        out["position"] = spec("position", "position", "fluid_vertices", True, timed)
        if self.transient:
            out["time"] = spec("time", "time", "requested_times", False, "time")
            out["kept_time_index"] = spec("kept_time_index", None, "kept_instants")
            out["solid_velocity"] = spec("solid_velocity", "solid_velocity", "solid_p2_nodes_then_edge_midpoints", True,
                                         timed)
        return out

    def kept_note(self) -> str:
        _name, p, _path, _kind = _entry(self.doc)
        every = int(p.get("save_every") or 1)
        n = len(self.solved.time)
        return f"{len(kept_indices(n, every))} of {n} instants keep fields (every {every})"

    def engine_options(self) -> dict:
        """The engine's options as used: the document's, else the engine's defaults (start and time integration as
        passed: absent means the engine's own default)."""
        _name, p, _path, kind = _entry(self.doc)
        out = dict(ENGINE_DEFAULTS[kind])
        out.update({k: v for k, v in self.solver_arguments.items() if k in out})
        if kind == TRANSIENT:
            out["spectral_radius"] = self.solver_arguments.get("spectral_radius", "engine default (absent)")
            out["consistent_start"] = self.solver_arguments.get("consistent_start", "engine default (absent)")
        return out

    def result_lines(self) -> list:
        mesh = self.meshed.mesh
        regions = np.asarray(mesh.regions)
        lines = [f"mesh: {int(np.sum(regions == 0))} fluid and {int(np.sum(regions == 1))} solid triangles, "
                 f"{self.meshed.interface_edges} interface edges; {self.meshed.split} fluid corner triangle(s) split"]
        s = self.solved
        if self.transient:
            its = np.asarray(s.coupling_iterations)
            lines.append(f"{len(s.time) - 1} steps; coupling iterations per step {float(its.mean()):.3g} on average, "
                         f"{int(its.max())} at most; restarts {int(np.sum(s.coupling_restarts))}; {self.kept_note()}")
        else:
            lines.append(f"coupling: {len(s.coupling_history)} iterations, last change {s.coupling_history[-1]:.3g}")
        for pname, v in self.probes.items():
            last = np.asarray(v)[-1] if self.transient else np.asarray(v)
            lines.append(f"probe {pname}: displacement [{last[0]:.8g}, {last[1]:.8g}] m"
                         + (" at the last time" if self.transient else ""))
        for fname, v in self.forces.items():
            if v is not None:
                last = np.asarray(v)[-1] if self.transient else np.asarray(v)
                lines.append(f"force {fname}: [{last[0]:.8g}, {last[1]:.8g}] N/m" + (" at the last time" if self.transient else ""))
        if self.transient:
            e = interface_power_check(s.time, s.interface_power_solid, s.interface_power_fluid)
            lines.append(f"interface work: mismatch {e:.3g} of the larger work exchanged")
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solved
        name, p, _path, kind = _entry(doc)
        regions = np.asarray(self.meshed.mesh.regions)

        def pairs(rows, quantity):
            return {"unit": ta([], quantity)["unit"], "values": [[float(a), float(b)] for a, b in np.asarray(rows).reshape(-1, 2)]}
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "solid_regions": list(self.meshed.solid_regions),
               "region_materials": dict(self.meshed.region_materials),
               "mesh": {"fluid_triangles": int(np.sum(regions == 0)), "solid_triangles": int(np.sum(regions == 1)),
                        "interface_edges": int(self.meshed.interface_edges),
                        "split_fluid_corner_triangles": int(self.meshed.split),
                        "thin_solid_regions": list(self.meshed.thin)},
               "boundary_edges_used": self.meshed.edges_used,
               "corner_points_taken_from": self.corner_points_taken_from,
               "other_fluid_boundaries": "stress free",
               "engine_options": self.engine_options()}
        if self.transient:
            out["time"] = ta(s.time, "time")
            out["steps"] = int(len(s.time) - 1)
            out["fields_kept"] = self.kept_note()
            out["displacement_probes"] = {n: pairs(v, "displacement") for n, v in self.probes.items()}
            out["force_boundaries"] = {n: (pairs(v, "force_per_depth") if v is not None else None)
                                       for n, v in self.forces.items()}
            out["force_time_axis"] = "force_boundaries[k] belongs to time[k + 1]"
            out["coupling_iterations"] = [int(k) for k in s.coupling_iterations]
            out["coupling_restarts"] = [int(k) for k in s.coupling_restarts]
            out["coupling_last_change"] = [float(h[-1]) if len(h) else None for h in s.coupling_histories]
            out["fluid_kinetic_energy_per_depth"] = ta(s.fluid_kinetic_energy, "kinetic_energy_per_depth")
            out["viscous_dissipation_per_depth"] = ta(s.viscous_dissipation, "viscous_dissipation_per_depth")
            out["outflow_kinetic_energy_flux_per_depth"] = ta(s.outflow_kinetic_flux, "kinetic_energy_flux_per_depth")
            out["interface_power_per_depth"] = {"solid": ta(s.interface_power_solid, "interface_power_per_depth"),
                                                "fluid": ta(s.interface_power_fluid, "interface_power_per_depth")}
            out["interface_work_mismatch"] = vo(
                interface_power_check(s.time, s.interface_power_solid, s.interface_power_fluid),
                "relative_conservation_residual")
        else:
            out["displacement_probes"] = {n: {"unit": "m", "values": [float(c) for c in v]}
                                          for n, v in self.probes.items()}
            out["force_boundaries"] = {n: ({"unit": "N/m", "values": [float(c) for c in v]} if v is not None else None)
                                       for n, v in self.forces.items()}
            out["coupling_iterations"] = int(len(s.coupling_history))
            out["coupling_history"] = [float(h) for h in s.coupling_history]
            out["mesh_check"] = {"solid_recovery_share": float(s.solid_recovery_share),
                                 "fluid_recovery_share": float(s.fluid_recovery_share),
                                 "fluid_inertia_ratio": float(s.fluid_inertia_ratio),
                                 "interface_work_ratio": float(s.interface_work_ratio)}
            force = np.asarray(s.interface_force).sum(axis=0)
            out["interface_force_per_depth"] = {"unit": "N/m", "values": [float(force[0]), float(force[1])]}
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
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
    doc.validate()
    name, p, path, kind = _entry(doc)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {kind}, {'steady' if kind == STEADY else 'transient'} fluid–structure interaction "
             "(St. Venant–Kirchhoff solid, plane strain; Navier–Stokes on a moving fluid mesh), per metre of depth",
             f"  solid regions {', '.join(p['solid_regions'])}; every other region is fluid",
             "  prescribed velocity on " + ", ".join(p["prescribed_velocity"]) + "; prescribed displacement on "
             + ", ".join(p["prescribed_displacement"]) + "; other fluid boundaries stress free"]
    if kind == TRANSIENT:
        times = doc.si["study"]["time"]
        lines.append(f"  {len(times) - 1} steps from {times[0]:g} s to {times[-1]:g} s, started at rest")
    lines.append(f"  element_size {common.shown(doc, 'mesh.element_size')}")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="fsi2d", types=frozenset(TYPES), precedence=88,
    validate=validate, run=run, summary=summary_text, result_types=(Fsi2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of the fluid–structure kinds; use run(document)", slots=fsi2d_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
