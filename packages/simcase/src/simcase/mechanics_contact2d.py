# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Contact of planar elastic bodies on a ``2d`` region component (format 0.3): the kind ``mechanics_contact2d``.

``mechanics.contact2d`` solves small-strain contact between the separate bodies of a 2D region mesh (nonmatching
meshes), or between a body and a rigid line or cylinder, by galerkin.contact2d:

======================  ===================  ===========================================
``sliding``             friction             solver
======================  ===================  ===========================================
``"small"`` (default)   none                 ``solve_frictionless_contact_2d`` (one solve)
``"small"``             friction_coefficient ``solve_frictional_contact_2d``
``"large"``             none                 ``solve_large_sliding_contact_2d``
``"large"``             friction_coefficient ``solve_large_sliding_frictional_contact_2d``
======================  ===================  ===========================================

The steps are a table, ``load_path``: ``load_factor`` scales every traction, body force and prescribed displacement
of a row, and ``translation.<pair>`` gives a rigid surface's absolute translation (x, y) in each row (not scaled).
``load_factors`` is the shorthand of a table with only ``load_factor``. The bodies are the node-connected parts of
the mesh; each must be held against rigid motion by its own ``prescribed_displacement``. Geometry, boundary names and
materials are those of the 2D region mechanics documents (``simcase.mechanics_regions``). See
docs/packages/simcase/mechanics_contact2d.md.
"""

from __future__ import annotations

import math
import re
import time

import numpy as np

from physmat.kernels import told_apart

from . import results_common
from .diagnostics import DocumentError
from .mechanics import (COMPONENTS, MechanicsRunResult, PLANES, displacement_components_03, entry_03, single_study_03,
                        vector_03)
from .registry import PhysicsKind, register
from .thermal_regions import (SIDES, boundary_names, build_region_mesh, component_03, depth_03, handoff_03,
                              mesh_controls_03, mesh_diagnostics_03, region_geometry_03, region_materials_table_03,
                              region_mesh_settings_03)

KIND_NAME = "mechanics_contact2d"
CONTACT = "mechanics.contact2d"
RESULT_FORMAT = "mechanics.contact2d-result-v1"
FIELD_LAYOUT = "contact2d-p1-regions-v1"
RESULT_FORMAT_PATH = "mechanics.contact2d-path-result-v1"
FIELD_LAYOUT_PATH = "contact2d-path-p1-regions-v1"

MAXIMUM_CONTACT_PAIRS = 16
MAXIMUM_STEPS = 200
#: displacement unknowns (two per node), as the 3D contact kind
MAXIMUM_CONTACT_UNKNOWNS = 50_000
#: the polyline of a rigid cylinder: spacing as a fraction of mesh.element_size, and its half angle about the slave's
#: normal
CYLINDER_SPACING = 0.25
CYLINDER_HALF_ANGLE = math.radians(60.0)
#: a rigid line reaches this many element sizes past the slave's extent (and the path's motions) on each side
LINE_MARGIN = 2.0
#: a rigid surface may start this fraction of the mesh extent inside the slave (round-off)
PENETRATION_TOLERANCE = 1e-9
SLIDINGS = ("small", "large")
MULTIPLIERS = ("standard", "dual")
MASTERS = ("master", "rigid_line", "rigid_cylinder")
ELASTIC_KEYS = ("youngs_modulus", "poisson_ratio")
#: the small-sliding warning: the relative tangential motion of a slave node over the length of its master edge
LARGE_SLIDING_WARNING = "W-CONTACT-LARGE-SLIDING"
#: a pair with no paired slave node at any step: the master never faces the slave, so the pair carries nothing
NO_PAIRED_WARNING = "W-CONTACT-NO-PAIRED"
#: a curved slave drawn with straight facets longer than FACET_FRACTION of the contact width: the pressure follows the
#: facets (a round body meshed from a 128-sided circle gave 2.24 times the peak pressure)
FACET_WARNING = "W-CONTACT-CIRCLE-SIDES"
FACET_FRACTION = 0.25
_HEAT_KEYS = ("stress_free_temperature", "linear_expansion_coefficient", "thermal_conductivity",
              "prescribed_temperature", "inward_heat_flux", "convection", "heat_source_density")
REACTION_SIGN = ("reaction_force_per_depth: force per metre of depth a prescribed displacement exerts on the body, "
                 "positive along +x and +y")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + CONTACT + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    c = "contact.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [CONTACT], "required": True},
           {"pattern": f"{p}.plane", "kind": "enum", "values": list(PLANES), "required": True},
           {"pattern": f"{p}.sliding", "kind": "enum", "values": list(SLIDINGS), "default": "small",
            "default_reason": "absent: small sliding (the surfaces are paired once, in the reference configuration)"},
           {"pattern": f"{p}.multipliers", "kind": "enum", "values": list(MULTIPLIERS)},
           obj("prescribed_displacement", required=True),
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("friction_coefficient", "friction_coefficient", ("BD", "AV")),
           q("load_factors", "load_path_factor", ("SL", "TA")),
           obj("load_path"), q("load_path.load_factor", "load_path_factor", ("SL", "TA")),
           obj("load_path.translation"),
           {"pattern": f"{p}.load_path.translation.*", "kind": "structural", "forms": ["LIST"]},
           q("load_path.translation.*[]", "displacement", ("SL",)),
           obj("contact", required=True), obj(c),
           {"pattern": f"{p}.{c}.slave", "kind": "string", "required": True},
           {"pattern": f"{p}.{c}.master", "kind": "string"},
           q(f"{c}.friction_coefficient", "friction_coefficient", ("BD", "AV")),
           obj(f"{c}.rigid_line"),
           q(f"{c}.rigid_line.point", "position", ("SL",), required=True),
           q(f"{c}.rigid_line.normal", "normal_direction", ("SL",), required=True),
           q(f"{c}.rigid_line.displacement", "displacement", ("SL",), default=None,
             default_reason="absent: the rigid surface does not move"),
           obj(f"{c}.rigid_cylinder"),
           q(f"{c}.rigid_cylinder.center", "position", ("SL",), required=True),
           q(f"{c}.rigid_cylinder.radius", "length", required=True),
           q(f"{c}.rigid_cylinder.displacement", "displacement", ("SL",), default=None,
             default_reason="absent: the rigid surface does not move"),
           refused(f"{c}.rigid_plane", f"{CONTACT} is planar; a rigid plane is a 3D surface (give rigid_line)"),
           refused(f"{c}.rigid_sphere", f"{CONTACT} is planar; a rigid sphere is a 3D surface (give rigid_cylinder)"),
           refused("load_steps", f"{CONTACT} takes its steps as the table load_path (or load_factors)"),
           refused("element_order", f"{CONTACT} solves on linear triangles; element_order 2 is not taken"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("force_per_depth", "point loads are not supported; give a traction on a boundary"),
           refused("supports", f"{CONTACT} holds bodies by prescribed_displacement (a 2D document has no supports)"),
           refused("gravitational_acceleration", "gravity needs mass_density, which this kind does not read; give "
                                                 "the weight as body_force_density (such as [\"0 N/m^3\", "
                                                 "\"-77000 N/m^3\"])"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                                        "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("yield_stress", f"{CONTACT} is linear elastic; plasticity is mechanics.plasticity3d")]
    out += [refused(key, f"{CONTACT} takes it from materials.<m>") for key in ELASTIC_KEYS]
    out += [refused(key, f"{CONTACT} has no heat; it is isothermal") for key in _HEAT_KEYS]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {CONTACT: list(ELASTIC_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]
    return tuple(out)


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{CONTACT} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{CONTACT} takes a 2d component")
    return None


# ----------------------------------------------------------------------------- the entry

def frictional(p) -> bool:
    """True when the entry gives a friction coefficient, on itself or on a pair."""
    return p.get("friction_coefficient") is not None or any(
        e.get("friction_coefficient") is not None for e in (p.get("contact") or {}).values())


def friction_coefficients(p) -> list:
    """The coefficient of each pair in document order: the pair's, else the entry's, else 0."""
    default = float(p["friction_coefficient"]) if p.get("friction_coefficient") is not None else 0.0
    return [float(e["friction_coefficient"]) if e.get("friction_coefficient") is not None else default
            for e in p["contact"].values()]


def sliding(p) -> str:
    return p.get("sliding") or "small"


def _list(value):
    if value is None:
        return []
    return [float(v) for v in value] if isinstance(value, list) else [float(value)]


def steps_table(p) -> tuple:
    """``(load factors, {pair: [(x, y) per row]})``: the rows of the load path (one row of factor 1 when none)."""
    path = p.get("load_path") or {}
    translation = {pair: [tuple(float(v) for v in row) for row in rows]
                   for pair, rows in (path.get("translation") or {}).items()}
    factors = _list(path.get("load_factor")) if path.get("load_factor") is not None else _list(p.get("load_factors"))
    rows = len(factors) if factors else (len(next(iter(translation.values()))) if translation else 1)
    return (factors or [1.0] * rows), translation


def route(p) -> str:
    """The engine route: ``frictionless``, ``frictional``, ``large`` or ``large_frictional``."""
    large = sliding(p) == "large"
    if frictional(p):
        return "large_frictional" if large else "frictional"
    return "large" if large else "frictionless"


def validate_contact2d(doc) -> None:
    if doc.si is None:
        _refuse(f"{CONTACT} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path, _kind = entry_03(doc)
    region_mesh_settings_03(doc, CONTACT)
    h = handoff_03(doc)
    region_geometry_03(doc, h, "mechanics")
    mesh_controls_03(doc, h)
    region_materials_table_03(doc, h, ELASTIC_KEYS, CONTACT, "mechanical properties")
    for mname, spec in (doc.si.get("materials") or {}).items():
        if "youngs_modulus" in spec and not spec["youngs_modulus"] > 0:
            _refuse("youngs_modulus: expected a positive modulus", f"materials.{mname}.youngs_modulus", "E-DOMAIN")
    if p.get("body_force_density") is not None:
        vector_03(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    tags, outside, inside = boundary_names(h)
    allowed = set(SIDES) | tags | outside

    def named(key, where):
        if key in inside:
            _refuse(f"{where}: selection {key!r} lies on an interface between two regions; contact, displacement and "
                    "traction apply to exterior boundaries only", where)
        if key not in allowed:
            _refuse(f"{where}: no side, boundary tag or exterior selection of that name; expected one of "
                    f"{sorted(allowed)}", where, "E-SELECTION-UNKNOWN")

    displacement_components_03(p, path)
    for key in ("prescribed_displacement", "traction"):
        for tag in p.get(key) or {}:
            named(tag, f"{path}.{key}.{tag}")
    for tag, vector in (p.get("traction") or {}).items():
        vector_03(vector, f"{path}.traction.{tag}", "traction")
    pairs = p.get("contact") or {}
    if not pairs:
        _refuse(f"{path}.contact: give at least one contact pair", f"{path}.contact", "E-KEY-MISSING")
    if len(pairs) > MAXIMUM_CONTACT_PAIRS:
        _refuse(f"{path}.contact: at most {MAXIMUM_CONTACT_PAIRS} contact pairs", f"{path}.contact", "E-DOMAIN")
    for pair, entry in pairs.items():
        where = f"{path}.contact.{pair}"
        masters = [k for k in MASTERS if entry.get(k) is not None]
        if len(masters) != 1:
            _refuse(f"{where}: give exactly one of master (a boundary of another body), rigid_line and rigid_cylinder",
                    where, "E-KEY-MISSING" if not masters else "E-CONTRACT")
        named(entry["slave"], f"{where}.slave")
        if entry["slave"] in (p.get("traction") or {}):
            _refuse(f"{where}.slave: {entry['slave']!r} also carries a traction; a contact surface carries no other "
                    "load", f"{where}.slave")
        if masters == ["master"]:
            named(entry["master"], f"{where}.master")
            if entry["master"] == entry["slave"]:
                _refuse(f"{where}.master: the master is the slave; self contact is not supported", f"{where}.master")
        elif masters == ["rigid_line"]:
            vector_03(entry["rigid_line"]["point"], f"{where}.rigid_line.point", "point")
            normal = vector_03(entry["rigid_line"]["normal"], f"{where}.rigid_line.normal", "normal")
            if not np.hypot(*normal) > 0:
                _refuse(f"{where}.rigid_line.normal: the normal must not be zero", f"{where}.rigid_line.normal",
                        "E-DOMAIN")
        else:
            vector_03(entry["rigid_cylinder"]["center"], f"{where}.rigid_cylinder.center", "center")
            if not float(entry["rigid_cylinder"]["radius"]) > 0:
                _refuse(f"{where}.rigid_cylinder.radius: the radius must be positive",
                        f"{where}.rigid_cylinder.radius", "E-DOMAIN")
        shape = masters[0]
        if shape != "master" and entry[shape].get("displacement") is not None:
            vector_03(entry[shape]["displacement"], f"{where}.{shape}.displacement", "displacement")
    where = f"{path}.load_path"
    table = p.get("load_path")
    if table is not None and p.get("load_factors") is not None:
        _refuse(f"{path}.load_factors: give the load factors once, in load_path.load_factor or as load_factors",
                f"{path}.load_factors")
    if table is not None and not table:
        _refuse(f"{where}: give load_factor or translation", where, "E-KEY-MISSING")
    if route(p) == "frictionless" and (table is not None or p.get("load_factors") is not None):
        key = "load_path" if table is not None else "load_factors"
        _refuse(f"{path}.{key}: a frictionless small-sliding {CONTACT} is one solve at the given loads; it takes no "
                "load path (give friction_coefficient, or sliding \"large\", for a load path)", f"{path}.{key}")
    if p.get("multipliers") is not None and not frictional(p):
        _refuse(f"{path}.multipliers: the multiplier space is chosen for frictional contact; give friction_coefficient "
                "or leave multipliers out", f"{path}.multipliers")
    lengths = {}
    if table is not None and table.get("load_factor") is not None:
        lengths["load_factor"] = len(_list(table["load_factor"]))
    elif p.get("load_factors") is not None:
        lengths["load_factors"] = len(_list(p["load_factors"]))
    for pair, rows in ((table or {}).get("translation") or {}).items():
        at = f"{where}.translation.{pair}"
        if pair not in pairs:
            _refuse(f"{at}: no contact pair {pair!r}; expected one of {sorted(pairs)}", at, "E-SELECTION-UNKNOWN")
        shape = next(k for k in MASTERS if pairs[pair].get(k) is not None)
        if shape == "master":
            _refuse(f"{at}: pair {pair!r} has an elastic master, which moves by its own prescribed displacement; a "
                    "translation moves a rigid surface", at)
        if pairs[pair][shape].get("displacement") is not None:
            _refuse(f"{at}: pair {pair!r} also gives {shape}.displacement; give the rigid surface's motion once",
                    at)
        for i, row in enumerate(rows):
            vector_03(row, f"{at}[{i}]", "translation")
        lengths[f"translation.{pair}"] = len(rows)
    if len(set(lengths.values())) > 1:
        _refuse(f"{where}: every column of the load path has one entry per step; the lengths are {lengths}", where)
    count = next(iter(lengths.values()), 1)
    if not 1 <= count <= MAXIMUM_STEPS:
        at = f"{path}.load_factors" if table is None else where
        _refuse(f"{at}: give 1 to {MAXIMUM_STEPS} steps", at, "E-DOMAIN")
    factors, _translation = steps_table(p)
    if not all(np.isfinite(factors)):
        _refuse(f"{where}: every load factor must be finite", where, "E-DOMAIN")
    single_study_03(doc, CONTACT)


# ----------------------------------------------------------------------------- solver inputs

def _edge_set(edges):
    return {tuple(sorted(map(int, e))) for e in edges}


def contact_bodies(mesh):
    """The node-connected parts of the mesh, ordered by their smallest node: ``[(triangles, nodes)]``."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    t = np.asarray(mesh.triangles)
    rows, cols = t.ravel(), np.roll(t, -1, axis=1).ravel()
    n = mesh.num_nodes
    _count, labels = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)),
                                          directed=False)
    used = np.unique(t)
    parts = {}
    for node in used.tolist():
        parts.setdefault(int(labels[node]), []).append(node)
    order = sorted(parts.values(), key=lambda nodes: nodes[0])
    out = []
    for nodes in order:
        nodes = np.array(nodes, dtype=int)
        tris = np.flatnonzero(np.isin(t[:, 0], nodes))
        out.append((tris, nodes))
    return out


def outward_normals(mesh, edges):
    """Outward unit normals (E, 2) of exterior edges (E, 2)."""
    p, t = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    third = {}
    for tri in t.tolist():
        for a, b, c in ((tri[0], tri[1], tri[2]), (tri[1], tri[2], tri[0]), (tri[2], tri[0], tri[1])):
            third[(min(a, b), max(a, b))] = c
    out = np.zeros((len(edges), 2))
    for k, (a, b) in enumerate(np.asarray(edges, dtype=int).tolist()):
        d = p[b] - p[a]
        n = np.array([d[1], -d[0]]) / np.hypot(*d)
        c = third[(min(a, b), max(a, b))]
        if (p[c] - p[a]) @ n > 0:
            n = -n
        out[k] = n
    return out


def _steps_motion(p, factors, translation, pair, shape):
    """The rigid surface's translation in each row."""
    if pair in translation:
        return [np.array(v, dtype=float) for v in translation[pair]]
    move = p["contact"][pair][shape].get("displacement")
    base = np.zeros(2) if move is None else np.array([float(v) for v in move])
    return [s * base for s in factors]


def rigid_cylinder(entry, normal, spacing):
    """The polyline of a rigid cylinder over +-60 degrees about the slave's outward ``normal``."""
    centre = np.array([float(v) for v in entry["center"]])
    radius = float(entry["radius"])
    tangent = np.array([normal[1], -normal[0]])
    count = int(np.ceil(2 * CYLINDER_HALF_ANGLE * radius / spacing)) + 1
    theta = np.linspace(-CYLINDER_HALF_ANGLE, CYLINDER_HALF_ANGLE, count)
    return (centre[None, :] - radius * np.cos(theta)[:, None] * normal[None, :]
            + radius * np.sin(theta)[:, None] * tangent[None, :])


def rigid_line(entry, slave_points, extra, margin):
    """The polyline of a rigid line: over the slave's extent along the line widened by the path's motions (``extra``,
    a (lo, hi) range along the line) and ``margin`` on each side, with short end segments."""
    point = np.array([float(v) for v in entry["point"]])
    normal = np.array([float(v) for v in entry["normal"]])
    normal = normal / np.hypot(*normal)
    tangent = np.array([-normal[1], normal[0]])
    s = (slave_points - point) @ tangent
    lo, hi = float(s.min()) + extra[0], float(s.max()) + extra[1]
    return np.array([point + tangent * v for v in (lo - margin, lo, hi, hi + margin)]), normal


def contact_inputs(doc, mesh, region_materials):
    """Everything a run passes to the engine: a dict with ``bodies`` ([(triangles, nodes)]), ``steps`` (one
    ``ContactLoadStep2D`` per row), ``slave`` {pair: global slave nodes}, ``rigid`` {pair: (polyline, shape,
    translations)}, ``masters`` {pair: master edges (global) or None}, ``fixed`` and the load factors."""
    from galerkin.contact2d import ContactLoadStep2D, ContactPair2D, ElasticBody2D, RigidSurface2D
    from galerkin.mesh import Mesh
    from .mechanics_regions import rigid_free_regions
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    if 2 * mesh.num_nodes > MAXIMUM_CONTACT_UNKNOWNS:
        _refuse(f"mesh.element_size: {mesh.num_nodes:,} nodes × 2 = {2 * mesh.num_nodes:,} displacement unknowns; the "
                f"limit is {MAXIMUM_CONTACT_UNKNOWNS:,}. Use a larger mesh.element_size; the contact solve's memory "
                "and time grow quickly with size.", "mesh.element_size", "E-MESH-COUNT")
    nodes_xy = np.asarray(mesh.nodes, dtype=float)
    fixed, fixed_by = {}, {}
    for tag, components in p["prescribed_displacement"].items():
        if tag not in mesh.boundary:
            raise DocumentError(f"{path}.prescribed_displacement.{tag}: no mesh node lies on {tag!r}",
                                path=f"{path}.prescribed_displacement.{tag}", code="E-SELECTION-UNKNOWN")
        for component, value in components.items():
            for node in mesh.boundary[tag]:
                key = (int(node), COMPONENTS.index(component))
                if key in fixed and fixed[key] != float(value):
                    raise DocumentError(f"{path}.prescribed_displacement: {fixed_by[key]!r} and {tag!r} share node "
                                        f"{key[0]} with different {component} displacements",
                                        path=f"{path}.prescribed_displacement")
                fixed[key], fixed_by[key] = float(value), tag
    fixed = dict(sorted(fixed.items()))
    free = rigid_free_regions(mesh, fixed)
    if free:
        raise DocumentError(f"{path}.prescribed_displacement: constraints leave a rigid-body motion free in the body "
                            f"made of regions {free[0]}; each body is held by its own prescribed_displacement (x and "
                            "y fixed and rotation blocked); a body held only through contact is not supported",
                            path=f"{path}.prescribed_displacement")
    traction = {tag: [float(v) for v in vector] for tag, vector in (p.get("traction") or {}).items()}
    for tag in traction:
        if tag not in mesh.boundary_edges:
            raise DocumentError(f"{path}.traction.{tag}: no mesh edge lies on {tag!r}", path=f"{path}.traction.{tag}",
                                code="E-SELECTION-UNKNOWN")
    bodies = contact_bodies(mesh)
    body_of = -np.ones(mesh.num_nodes, dtype=int)
    for k, (_tris, nodes) in enumerate(bodies):
        body_of[nodes] = k
    factors, translation = steps_table(p)
    h = float(doc.si["mesh"]["element_size"])
    extent = max(float(np.ptp(nodes_xy, axis=0).max()), np.finfo(float).tiny)
    surfaces, slave, rigid, masters, sides = {}, {}, {}, {}, {}
    loaded = {tuple(sorted(map(int, e))) for tag in traction for e in np.asarray(mesh.boundary_edges[tag])}
    for pair, entry in p["contact"].items():
        where = f"{path}.contact.{pair}"
        shape = next(k for k in MASTERS if entry.get(k) is not None)
        owners = {}
        for role in ("slave",) + (("master",) if shape == "master" else ()):
            key = entry[role]
            edges = np.asarray(mesh.boundary_edges.get(key, np.zeros((0, 2), int)), dtype=int).reshape(-1, 2)
            if not len(edges):
                _refuse(f"{where}.{role}: {key!r} selects no mesh edge", f"{where}.{role}", "E-SELECTION-UNKNOWN")
            if {tuple(sorted(map(int, e))) for e in edges} & loaded:
                _refuse(f"{where}.{role}: {key!r} shares edges with a traction; a contact surface carries no other load",
                        f"{where}.{role}")
            owner = set(body_of[np.unique(edges)].tolist())
            if len(owner) != 1:
                _refuse(f"{where}.{role}: {key!r} lies on {len(owner)} separate bodies; a contact surface lies on one "
                        "body", f"{where}.{role}")
            owners[role] = owner.pop()
            surfaces[(pair, role)] = edges
        if "master" in owners and owners["master"] == owners["slave"]:
            _refuse(f"{where}.master: {entry['master']!r} and {entry['slave']!r} are on one body; self contact is not "
                    "supported", f"{where}.master")
        # a second entry on the same side with the same partner would change the pairing of the first
        partner = ("body", owners["master"]) if "master" in owners else ("rigid",)
        for other, (o_slave, o_body, o_partner, o_master) in sides.items():
            same_slave = bool(_edge_set(surfaces[(pair, "slave")]) & o_slave) and partner == o_partner
            same_master = ("master" in owners and o_master is not None and o_body == owners["slave"]
                           and bool(_edge_set(surfaces[(pair, "master")]) & o_master))
            if same_slave or same_master:
                role = "slave" if same_slave else "master"
                hint = ("; for two rigid surfaces on one face (two rollers), tag one named piece of the face for each "
                        "(geometry boundary_tags) and give each pair its own piece" if partner == ("rigid",) else "")
                _refuse(f"{where}.{role}: {entry[role]!r} shares edges with the {role} of contact pair {other!r}, "
                        f"with the same partner; give each contact surface once{hint}", f"{where}.{role}")
        sides[pair] = (_edge_set(surfaces[(pair, "slave")]), owners["slave"], partner,
                       _edge_set(surfaces[(pair, "master")]) if "master" in owners else None)
        slave_nodes = np.unique(surfaces[(pair, "slave")])
        slave[pair] = slave_nodes
        points = nodes_xy[slave_nodes]
        if shape == "master":
            masters[pair] = surfaces[(pair, "master")]
            continue
        masters[pair] = None
        motions = _steps_motion(p, factors, translation, pair, shape)
        if shape == "rigid_cylinder":
            normals = outward_normals(mesh, surfaces[(pair, "slave")])
            if np.abs(normals - normals[0]).max() > 1e-9:
                _refuse(f"{where}.slave: a rigid cylinder needs a slave that is one straight boundary; {entry['slave']} "
                        "is not straight", f"{where}.slave")
            n = normals[0]
            centre = np.array([float(v) for v in entry[shape]["center"]])
            radius = float(entry[shape]["radius"])
            if (centre - points[0]) @ n <= 0:
                _refuse(f"{where}.rigid_cylinder.center: the centre lies behind the slave; it must be on the side the "
                        "slave looks to", f"{where}.rigid_cylinder.center", "E-DOMAIN")
            tangent = np.array([-n[1], n[0]])
            rho = (points - centre) @ tangent
            under = np.abs(rho) < radius
            surface = centre @ n - np.sqrt(np.maximum(radius ** 2 - rho ** 2, 0.0))
            depth = float(np.max(np.where(under, points @ n - surface, -np.inf), initial=-np.inf))
            polyline = rigid_cylinder(entry[shape], n, CYLINDER_SPACING * h)
        else:
            point = np.array([float(v) for v in entry[shape]["point"]])
            normal = np.array([float(v) for v in entry[shape]["normal"]])
            normal = normal / np.hypot(*normal)
            tangent = np.array([-normal[1], normal[0]])
            moves = [m @ tangent for m in motions]
            body_moves = [s * value * tangent[COMPONENTS.index(c)]
                          for (node, comp), value in fixed.items() if body_of[node] == owners["slave"]
                          for c in [COMPONENTS[comp]] for s in factors]
            extra = (min(moves + [0.0]) - max([abs(v) for v in body_moves] + [0.0]),
                     max(moves + [0.0]) + max([abs(v) for v in body_moves] + [0.0]))
            along = (points - point) @ tangent
            if float(np.ptp(along)) <= 1e-9 * extent:
                _refuse(f"{where}.rigid_line: the line is perpendicular to the slave ({entry['slave']!r} has no extent "
                        "along it); a rigid line must face the slave, its normal against the slave's outward normal",
                        f"{where}.rigid_line.normal", "E-DOMAIN")
            polyline, _n = rigid_line(entry[shape], points, extra, LINE_MARGIN * h)
            depth = float(np.max(-(points - point) @ normal))
        if depth > PENETRATION_TOLERANCE * extent:
            _refuse(f"{where}.{shape}: the rigid surface starts {depth:.6g} m inside the slave; place it on or outside "
                    "the slave's surface and move it by its translation", f"{where}.{shape}", "E-DOMAIN")
        rigid[pair] = (polyline, shape, motions)
    # one galerkin mesh per body, with the contact tags
    m = {"youngs_modulus": {}, "poisson_ratio": {}}
    materials = doc.si["materials"]
    for region, mname in region_materials.items():
        m["youngs_modulus"][region] = float(materials[mname]["youngs_modulus"])
        m["poisson_ratio"][region] = float(materials[mname]["poisson_ratio"])
    tagged = {tag: np.asarray(e, dtype=int).reshape(-1, 2) for tag, e in mesh.boundary_edges.items()}
    tagged.update({f"contact:{pair}:{role}": e for (pair, role), e in surfaces.items()})
    sub_meshes, local_maps = [], []
    for tris, nodes in bodies:
        local = -np.ones(mesh.num_nodes, dtype=int)
        local[nodes] = np.arange(len(nodes))
        edges = {tag: local[e[np.all(local[e] >= 0, axis=1)]] for tag, e in tagged.items()}
        edges = {tag: e for tag, e in edges.items() if len(e)}
        boundary = {tag: np.unique(e) for tag, e in edges.items()}
        for tag, ids in mesh.boundary.items():
            mine = local[np.asarray(ids, dtype=int)]
            if np.any(mine >= 0):
                boundary.setdefault(tag, np.unique(mine[mine >= 0]))
        sub_meshes.append(Mesh(nodes_xy[nodes], local[np.asarray(mesh.triangles)[tris]], boundary, edges,
                               regions=np.asarray(mesh.regions)[tris], region_names=list(mesh.region_names)))
        local_maps.append(local)
    held = [{} for _ in bodies]
    for (node, comp), value in fixed.items():
        k = body_of[node]
        held[k][(int(local_maps[k][node]), comp)] = value
    body = p.get("body_force_density")
    body = None if body is None else [float(v) for v in body]

    def at(row):
        s = factors[row]
        elastic = []
        for k, sub in enumerate(sub_meshes):
            mine = {tag: [s * v for v in t] for tag, t in sorted(traction.items()) if tag in sub.boundary_edges}
            elastic.append(ElasticBody2D(sub, youngs_modulus=m["youngs_modulus"], poisson_ratio=m["poisson_ratio"],
                                         prescribed_displacement={key: s * v for key, v in sorted(held[k].items())},
                                         body_force_density=None if body is None else [s * v for v in body],
                                         traction=mine or None))
        pairs = []
        for pair in p["contact"]:
            slave_body = int(body_of[slave[pair][0]])
            if pair in rigid:
                polyline, _shape, motions = rigid[pair]
                pairs.append(ContactPair2D((slave_body, f"contact:{pair}:slave"), RigidSurface2D(
                    polyline, prescribed_displacement=tuple(float(v) for v in motions[row]))))
            else:
                master_body = int(body_of[masters[pair][0, 0]])
                pairs.append(ContactPair2D((slave_body, f"contact:{pair}:slave"),
                                           (master_body, f"contact:{pair}:master")))
        return ContactLoadStep2D(bodies=elastic, contact_pairs=pairs)

    steps = [at(row) for row in range(len(factors))]
    return dict(bodies=bodies, steps=steps, slave=slave, rigid=rigid, masters=masters, fixed=fixed, factors=factors,
                body_of=body_of, local=local_maps, plane=p["plane"],
                slave_edges={pair: surfaces[(pair, "slave")] for pair in p["contact"]})


def solve_inputs(p, inputs):
    """The engine call of a run: ``(function, args, kwargs)``."""
    from galerkin import contact2d as c2
    which = route(p)
    plane = p["plane"]
    if which == "frictionless":
        step = inputs["steps"][0]
        return c2.solve_frictionless_contact_2d, (step.bodies, step.contact_pairs), {"plane": plane}
    if which == "large":
        return c2.solve_large_sliding_contact_2d, (inputs["steps"],), {"plane": plane}
    kwargs = {"plane": plane, "friction_coefficient": friction_coefficients(p),
              "multipliers": p.get("multipliers") or "standard"}
    function = (c2.solve_large_sliding_frictional_contact_2d if which == "large_frictional"
                else c2.solve_frictional_contact_2d)
    return function, (inputs["steps"],), kwargs


# ----------------------------------------------------------------------------- after the solve

def _nearest_segment(points, polyline):
    """For each point, the index of the nearest polyline segment and the parameter on it."""
    a, b = polyline[:-1], polyline[1:]
    d = b - a
    t = np.clip(np.einsum("psk,sk->ps", points[:, None, :] - a[None, :, :], d) / np.einsum("sk,sk->s", d, d), 0, 1)
    closest = a[None, :, :] + t[:, :, None] * d[None, :, :]
    dist = np.linalg.norm(points[:, None, :] - closest, axis=2)
    k = np.argmin(dist, axis=1)
    return k, t[np.arange(len(points)), k]


def _longest_facet_in_contact(xy, edges, active):
    """The longest straight run of slave edges (between corners, turns above 1e-6 rad) that overlaps the active zone,
    when the active zone holds a corner (a curved slave); 0 for a straight active zone or no active node."""
    edges = np.asarray(edges, dtype=int)
    adjacent = {}
    for k, (a, b) in enumerate(edges):
        adjacent.setdefault(int(a), []).append((int(b), k))
        adjacent.setdefault(int(b), []).append((int(a), k))
    ends = [v for v, nb in adjacent.items() if len(nb) == 1]
    longest, used = 0.0, set()
    for start in ends + list(adjacent):
        if all(k in used for _w, k in adjacent[start]):
            continue
        chain, node, prev = [start], start, None
        while True:
            nxt = [(w, k) for w, k in adjacent[node] if k not in used]
            if not nxt:
                break
            w, k = nxt[0]
            used.add(k)
            chain.append(w)
            node = w
            if w == start:
                break
        pts = xy[chain]
        on = np.isin(chain, list(active))
        if not on.any():
            continue
        d = np.diff(pts, axis=0)
        length = np.linalg.norm(d, axis=1)
        turn = np.abs(np.arctan2(d[:-1, 0] * d[1:, 1] - d[:-1, 1] * d[1:, 0], np.einsum("ij,ij->i", d[:-1], d[1:])))
        corner = np.concatenate([[False], turn > 1e-6, [False]])            # per chain node
        first, last = np.flatnonzero(on)[[0, -1]]
        if not corner[first + 1:last].any():
            continue
        run, run_start = 0.0, 0
        for i in range(len(length)):
            run += length[i]
            if corner[i + 1] or i == len(length) - 1:
                if run_start <= last and i + 1 >= first:                    # the run overlaps the active zone
                    longest = max(longest, run)
                run, run_start = 0.0, i + 1
    return longest


def _beyond_ends(points, polyline, tolerance=1e-9):
    """Whether each point projects beyond the polyline's actual ends: its nearest segment is the first (last) and
    its unclipped parameter there is below 0 (above 1). A point on the joint of two segments is not beyond."""
    k, _t = _nearest_segment(points, polyline)
    a, b = polyline[k], polyline[k + 1]
    d = b - a
    raw = np.einsum("pk,pk->p", points - a, d) / np.einsum("pk,pk->p", d, d)
    return ((k == 0) & (raw < -tolerance)) | ((k == len(polyline) - 2) & (raw > 1 + tolerance))


def _steps_of(engine, which):
    return [engine] if which == "frictionless" else list(engine.steps)


def _per_body(mesh, bodies, values, width):
    out = np.zeros((mesh.num_nodes, width))
    for k, (_t, nodes) in enumerate(bodies):
        out[nodes] = np.asarray(values[k]).reshape(len(nodes), width)
    return out


def _per_triangle(mesh, bodies, values, width):
    out = np.zeros((len(mesh.triangles), width))
    for k, (tris, _n) in enumerate(bodies):
        out[tris] = np.asarray(values[k]).reshape(len(tris), width)
    return out


def _von_mises(stress, nu, plane):
    sxx, syy, sxy = stress[:, 0], stress[:, 1], stress[:, 2]
    szz = nu * (sxx + syy) if plane == "strain" else np.zeros_like(sxx)
    return np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * sxy ** 2)


def contact_rows(doc, mesh, inputs, step, row):
    """Per pair at one step: the slave nodes (global), paired mask, state, pressure, gap, tangential traction, slip
    increment, slip; and the D check of rigid ends (refused) and the unpaired count."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    out = {}
    u = _per_body(mesh, inputs["bodies"], step.displacement, 2)
    xy = np.asarray(mesh.nodes, dtype=float)
    for pair, c in zip(p["contact"], step.contact):
        nodes = inputs["slave"][pair]
        k = int(inputs["body_of"][nodes[0]])
        local = inputs["local"][k]
        index = {int(v): i for i, v in enumerate(local[nodes])}
        n = len(nodes)
        rows = {"nodes": nodes, "paired": np.zeros(n, np.int8), "state": np.zeros(n, np.int8),
                "pressure": np.zeros(n), "gap": np.zeros(n), "tangential": np.zeros(n), "slip_increment": np.zeros(n),
                "slip": np.zeros(n)}
        where = np.array([index[int(v)] for v in np.asarray(c.nodes)], dtype=int)
        rows["paired"][where] = 1
        rows["pressure"][where] = np.asarray(c.contact_pressure, dtype=float)
        rows["gap"][where] = np.asarray(c.gap, dtype=float)
        if hasattr(c, "state"):
            rows["state"][where] = np.asarray(c.state)
            rows["tangential"][where] = np.asarray(c.tangential_traction, dtype=float)
            rows["slip_increment"][where] = np.asarray(c.slip_increment, dtype=float)
            rows["slip"][where] = np.asarray(c.slip, dtype=float)
        else:
            active = set(np.asarray(c.active).tolist())
            rows["state"][where] = [1 if int(v) in active else 0 for v in np.asarray(c.nodes)]
        rows["force_per_depth"] = np.asarray(c.contact_force_per_depth, dtype=float)
        rows["width"] = float(c.contact_width)
        rows["unpaired"] = int(n - len(where))
        if pair in inputs["rigid"]:
            polyline, shape, motions = inputs["rigid"][pair]
            act = rows["state"] > 0
            if act.any():
                # small sliding pairs the reference slave with the reference polyline; large sliding the current
                # slave with the translated one
                points = xy[nodes[act]] + u[nodes[act]] if sliding(p) == "large" else xy[nodes[act]]
                line = polyline + motions[row] if sliding(p) == "large" else polyline
                if shape == "rigid_line":
                    # a rigid line's end segments are its margin, part of the line: only a node beyond the
                    # polyline's actual ends (a flat slave's end node lies on the joint, where either is nearest)
                    ends = _beyond_ends(points, line)
                else:
                    # a rigid cylinder's polyline is its arc: contact on its first or last facet reaches its end
                    seg, _t = _nearest_segment(points, line)
                    ends = (seg == 0) | (seg == len(line) - 2)
                if ends.any():
                    node = int(nodes[act][np.flatnonzero(ends)[0]])
                    extent = ("covers +-60 degrees about the slave's normal" if shape == "rigid_cylinder"
                              else "covers the slave's extent and the path's motions plus two element sizes")
                    _refuse(f"{path}.contact.{pair}: the contact reaches the end of the rigid surface at step {row} "
                            f"(slave node {node}); the {shape.replace('_', ' ')} {extent}", f"{path}.contact.{pair}",
                            "E-DOMAIN")
        out[pair] = rows
    return out


def tangential_motion(doc, mesh, inputs, step, row, rows):
    """The C ratio of a small-sliding step per pair: max over active slave nodes of the relative tangential motion
    between the node and its paired master point (reference projection) over that master edge's length."""
    name, p = next(iter(doc.si["physics"].items()))
    xy = np.asarray(mesh.nodes, dtype=float)
    u = _per_body(mesh, inputs["bodies"], step.displacement, 2)
    out = {}
    for pair in p["contact"]:
        r = rows[pair]
        act = r["state"] > 0
        if not act.any():
            out[pair] = (0.0, None, 0.0, 0.0)
            continue
        nodes = r["nodes"][act]
        edges = inputs["masters"][pair]
        slave_edges = np.asarray(mesh.boundary_edges[p["contact"][pair]["slave"]], dtype=int)
        normals = outward_normals(mesh, slave_edges)
        tangent = {}
        for (a, b), nrm in zip(slave_edges.tolist(), normals):
            for v in (a, b):
                tangent[v] = tangent.get(v, np.zeros(2)) + np.array([-nrm[1], nrm[0]])
        if edges is None:
            polyline, _shape, motions = inputs["rigid"][pair]
            seg, _t = _nearest_segment(xy[nodes], polyline)
            length = np.linalg.norm(polyline[seg + 1] - polyline[seg], axis=1)
            um = np.repeat(motions[row][None, :], len(nodes), axis=0)
        else:
            segments = xy[edges]
            a, b = segments[:, 0], segments[:, 1]
            d = b - a
            tt = np.clip(np.einsum("psk,sk->ps", xy[nodes][:, None, :] - a[None], d) / np.einsum("sk,sk->s", d, d), 0, 1)
            dist = np.linalg.norm(xy[nodes][:, None, :] - (a[None] + tt[:, :, None] * d[None]), axis=2)
            seg = np.argmin(dist, axis=1)
            t = tt[np.arange(len(nodes)), seg]
            length = np.linalg.norm(d[seg], axis=1)
            um = (1 - t)[:, None] * u[edges[seg, 0]] + t[:, None] * u[edges[seg, 1]]
        tau = np.array([tangent[int(v)] / np.hypot(*tangent[int(v)]) for v in nodes])
        motion = np.abs(np.einsum("pk,pk->p", u[nodes] - um, tau))
        ratio = motion / length
        j = int(np.argmax(ratio))
        out[pair] = (float(ratio[j]), int(nodes[j]), float(motion[j]), float(length[j]))
    return out


# ----------------------------------------------------------------------------- the run

def _fields_spec(path_format):
    t = "load_factor" if path_format else None
    spec = {
        "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y"]),
        "triangles": (None, "triangle_connectivity", None, None),
        "triangle_regions": (None, "triangles", None, None),
        "displacement": ("displacement", "nodes", t, ["x", "y"]),
        "strain": ("strain", "triangle_centroids", None, ["strain_xx", "strain_yy", "engineering_shear_strain_xy"]),
        "stress": ("stress", "triangle_centroids", None, ["stress_xx", "stress_yy", "stress_xy"]),
        "von_mises_stress": ("von_mises_stress", "triangle_centroids", None, None),
        "applied_force_per_depth": ("applied_force_per_depth", "nodes", None, ["x", "y"]),
        "reaction_force_per_depth": ("reaction_force_per_depth", "nodes", t, ["x", "y"]),
        "contact_force_per_depth": ("contact_force_per_depth", "nodes", t, ["x", "y"]),
        "contact_node_ids": (None, "contact_nodes", None, None),
        "contact_pair_index": (None, "contact_nodes", None, None),
        "contact_paired": (None, "contact_nodes", t, None),
        "contact_state": (None, "contact_nodes", t, None),
        "contact_pressure": ("contact_pressure", "contact_nodes", t, None),
        "gap": ("gap", "contact_nodes", t, None),
        "tangential_traction": ("tangential_traction", "contact_nodes", t, None),
        "slip_increment": ("slip_increment", "contact_nodes", t, None),
        "slip": ("slip", "contact_nodes", t, None),
        "prescribed_node_ids": (None, "prescribed_dofs", None, None),
        "prescribed_components": (None, "prescribed_dofs", None, None),
    }
    if path_format:
        spec = {"load_factor": ("load_factor", "load_steps", None, None), **spec}
    return spec


class Contact2DRunResult(MechanicsRunResult):
    """The result of a ``mechanics.contact2d`` run: the saved arrays and summary (``MechanicsRunResult``), plus the
    engine's own result (``engine``), its inputs (``inputs``) and the mesh."""


def _nonfinite(path):
    return f"{path}: the contact solve is not finite; check youngs_modulus, the loads and the displacements"


def run_contact2d(doc, verbose=True, *, mesh_limits=None):
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    h = handoff_03(doc)
    mesh, region_materials, tri = build_region_mesh(h, mesh_limits)
    for target in (given, doc):
        mesh_diagnostics_03(target, component_03(doc)[0], h.notes)
    return _solve(doc, mesh, region_materials, verbose, mesh_time=time.perf_counter() - t0,
                  minimum_angle=math.radians(float(tri.min_angle())))


def contact2d_mesh(document, *, mesh_limits=None):
    """The mesh step ``run`` takes for a ``mechanics.contact2d`` document: ``meshed`` = (region mesh, region materials,
    minimum triangle angle in rad, mesh seconds, the handoff's notes) for ``solve_contact2d_meshed``."""
    from .schema import Document
    doc = document.copy() if isinstance(document, Document) else Document.from_dict(document)
    doc.validate()
    if next(iter(doc.si["physics"].values())).get("type") != CONTACT:
        _refuse(f"contact2d_mesh takes a {CONTACT} document")
    t0 = time.perf_counter()
    h = handoff_03(doc)
    mesh, region_materials, tri = build_region_mesh(h, mesh_limits)
    return (mesh, region_materials, math.radians(float(tri.min_angle())), time.perf_counter() - t0, h.notes)


def solve_contact2d_meshed(document, meshed, verbose=False):
    """Solve a ``mechanics.contact2d`` document on ``meshed`` = ``contact2d_mesh(document)``: what ``run`` returns on the
    same mesh (equal fields, diagnostics and summary but for the timing)."""
    from .schema import Document
    doc = document.copy() if isinstance(document, Document) else Document.from_dict(document)
    doc.validate()
    if next(iter(doc.si["physics"].values())).get("type") != CONTACT:
        _refuse(f"solve_contact2d_meshed takes a {CONTACT} document")
    mesh, region_materials, minimum_angle, mesh_seconds, notes = meshed
    mesh_diagnostics_03(doc, component_03(doc)[0], notes)
    return _solve(doc, mesh, region_materials, verbose, mesh_time=mesh_seconds, minimum_angle=minimum_angle)


def solve_contact2d(document, mesh, region_materials, verbose=True):
    """Solve a ``mechanics.contact2d`` document (a ``Document`` or its dict) on its region mesh and region materials
    (``thermal_regions.build_region_mesh``'s first two results); the fields are ``simcase.run``'s, bit for bit, with no
    mesh time and no minimum triangle angle in the summary."""
    from .schema import Document
    doc = document.copy() if isinstance(document, Document) else Document.from_dict(document)
    doc.validate()
    if next(iter(doc.si["physics"].values())).get("type") != CONTACT:
        _refuse(f"solve_contact2d takes a {CONTACT} document")
    return _solve(doc, mesh, region_materials, verbose)


def _solve(doc, mesh, region_materials, verbose=True, *, mesh_time=0.0, minimum_angle=None):
    from galerkin.contact2d import ContactConvergenceError
    from ._contact_checks import solve_contact
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    t0 = time.perf_counter()
    inputs = contact_inputs(doc, mesh, region_materials)
    mesh_time += time.perf_counter() - t0
    which = route(p)
    function, args, kwargs = solve_inputs(p, inputs)
    t0 = time.perf_counter()
    try:
        with np.errstate(over="ignore", invalid="ignore"):
            engine, patch_notes = solve_contact(lambda: function(*args, **kwargs), path, list(p["contact"]))
    except ContactConvergenceError as exc:
        found = re.match(r"step (\d+)", str(exc))
        at = f" at step {found.group(1)}" if found else ""
        what = ("the contact geometry" if "geometry" in str(exc) else "the active set")
        _refuse(f"{path}.contact: {what} of the contact solve does not settle{at} ({exc}); a surface much coarser "
                "than the other or a large step of the load path causes this: refine the mesh or add steps",
                f"{path}.contact", "E-DOMAIN")
    except DocumentError:
        raise
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(_nonfinite(path), path, "E-DOMAIN")
        names = list(p["contact"])
        where = f"{path}.contact"
        numbered = re.search(r"contact pair (\d+)", text)
        if numbered and int(numbered.group(1)) < len(names):         # the engine numbers the pairs in this order
            name = names[int(numbered.group(1))]
            where, text = f"{where}.{name}", text.replace(numbered.group(0), f"contact pair {name!r}")
        elif "redundant contact constraints" in text:
            if len(names) == 1:
                where = f"{where}.{names[0]}"
            else:
                text += f" (among the pairs {', '.join(repr(n) for n in names)})"
        raise DocumentError(f"{where}: the contact solve failed: {text}", path=where, code="E-CONTRACT") from exc
    solve_time = time.perf_counter() - t0
    steps = _steps_of(engine, which)
    path_format = which != "frictionless"
    bodies = inputs["bodies"]
    rows = [contact_rows(doc, mesh, inputs, step, k) for k, step in enumerate(steps)]
    warnings, motion = [], {}
    if sliding(p) == "small":
        for k, step in enumerate(steps):
            for pair, (ratio, node, moved, length) in tangential_motion(doc, mesh, inputs, step, k, rows[k]).items():
                if ratio >= motion.get(pair, (-1.0,))[0]:
                    motion[pair] = (ratio, node, moved, length, k)
        for pair, (ratio, node, moved, length, k) in motion.items():
            if ratio > 1.0:
                told = told_apart(moved, length)
                warnings.append({"code": LARGE_SLIDING_WARNING, "path": f"{path}.contact.{pair}",
                                 "message": f"contact.{pair}: slave node {node} moved tangentially by {told[0]} m "
                                            f"(more than the master edge length {told[1]} m) at step {k}; small "
                                            "sliding pairs the surfaces once, in the reference configuration; use "
                                            "sliding: \"large\""})
    for pair in p["contact"]:
        last_rows = rows[-1][pair]
        active = set(int(v) for v in np.asarray(last_rows["nodes"])[last_rows["state"] > 0])
        width = float(last_rows["width"])
        facet = _longest_facet_in_contact(np.asarray(mesh.nodes, dtype=float), inputs["slave_edges"][pair], active)
        if width > 0 and facet > FACET_FRACTION * width:
            warnings.append({"code": FACET_WARNING, "path": f"{path}.contact.{pair}",
                             "message": f"contact.{pair}: the curved slave is drawn with straight facets up to "
                                        f"{facet:.6g} m long, {facet / width:.3g} of the contact width {width:.6g} m; "
                                        "the pressure follows the facets and its peak can be several times too high; "
                                        "give the circle more sides (mesh.controls circle_segment_count)"})
        if all(not np.any(r[pair]["paired"]) for r in rows):
            warnings.append({"code": NO_PAIRED_WARNING, "path": f"{path}.contact.{pair}",
                             "message": f"contact.{pair}: no slave node is paired with the master at any step, so the "
                                        "pair carries no force; check that the master faces the slave and overlaps it"})
    never = {(w["code"], w["path"]) for w in warnings}               # such a pair is not also reported as missed
    warnings += [{"code": code, "path": where, "message": f"contact.{where.rpartition('.')[2]}: {text}"}
                 for code, where, text in patch_notes if (NO_PAIRED_WARNING, where) not in never]
    from physmat.units import Diagnostic
    doc.diagnostics.extend(Diagnostic(w["code"], w["path"], w["message"]) for w in warnings)
    last = steps[-1]
    nu_t = np.zeros(len(mesh.triangles))
    materials = doc.si["materials"]
    for i, region in enumerate(mesh.region_names):
        if region in region_materials:
            nu_t[np.asarray(mesh.regions) == i] = float(materials[region_materials[region]]["poisson_ratio"])
    stress = _per_triangle(mesh, bodies, last.stress, 3)
    _note_stiff_cells(doc, mesh, region_materials, bodies, steps)
    arrays = {"node_coordinates": np.asarray(mesh.nodes, dtype=float),
              "triangles": np.asarray(mesh.triangles, dtype=np.int64),
              "triangle_regions": np.asarray(mesh.regions, dtype=np.int64)}
    stack = (lambda items: np.array(items)) if path_format else (lambda items: items[-1])
    arrays["displacement"] = stack([_per_body(mesh, bodies, s.displacement, 2) for s in steps])
    arrays["strain"] = _per_triangle(mesh, bodies, last.strain, 3)
    arrays["stress"] = stress
    arrays["von_mises_stress"] = _von_mises(stress, nu_t, p["plane"])
    arrays["applied_force_per_depth"] = _per_body(mesh, bodies, last.applied_force_per_depth, 2)
    arrays["reaction_force_per_depth"] = stack([_per_body(mesh, bodies, s.reaction_force_per_depth, 2)
                                                for s in steps])
    arrays["contact_force_per_depth"] = stack([_per_body(mesh, bodies, s.contact_force_per_depth, 2) for s in steps])
    pairs = list(p["contact"])
    arrays["contact_node_ids"] = np.concatenate([inputs["slave"][q] for q in pairs]).astype(np.int64)
    arrays["contact_pair_index"] = np.concatenate([np.full(len(inputs["slave"][q]), i)
                                                   for i, q in enumerate(pairs)]).astype(np.int64)
    for key, src, dtype in (("contact_paired", "paired", np.int8), ("contact_state", "state", np.int8),
                            ("contact_pressure", "pressure", float), ("gap", "gap", float),
                            ("tangential_traction", "tangential", float), ("slip_increment", "slip_increment", float),
                            ("slip", "slip", float)):
        if key in ("tangential_traction", "slip_increment", "slip") and not frictional(p):
            continue
        arrays[key] = stack([np.concatenate([r[q][src] for q in pairs]).astype(dtype) for r in rows])
    ids = np.array([node for node, _ in inputs["fixed"]], dtype=np.int64)
    comps = np.array([c for _, c in inputs["fixed"]], dtype=np.int64)
    arrays["prescribed_node_ids"], arrays["prescribed_components"] = ids, comps
    if path_format:
        arrays = {"load_factor": np.asarray(inputs["factors"], dtype=float), **arrays}
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in arrays.values()):
            _refuse(_nonfinite(path), path, "E-DOMAIN")
    metadata = _summary(doc, mesh, region_materials, inputs, engine, steps, rows, arrays, path_format, warnings,
                        motion, {"mesh": mesh_time, "solve": solve_time}, minimum_angle)
    forces = ", ".join(f"{q} {np.hypot(*rows[-1][q]['force_per_depth']):.12g} N/m" for q in pairs)
    printed = [doc.summary(), f"steps {len(steps)}; contact force per depth at the end {forces}; maximum_displacement "
                              f"{metadata['maximum_displacement']['value']:.12g} m"]
    printed += [w["message"] for w in warnings]
    if verbose:
        print("\n".join(printed))
    from .thermal import log_lines_03
    result = Contact2DRunResult(doc, arrays, metadata, log_lines_03(doc, printed))
    result.engine, result.inputs, result.mesh, result.region_materials = engine, inputs, mesh, region_materials
    return result


def _note_stiff_cells(doc, mesh, region_materials, bodies, steps):
    """``W-P1-LOCKING`` when the bodies' linear triangles are too stiff for the contact load, at the step with the largest stress."""
    from types import SimpleNamespace

    from . import _stiff_cells
    step = max(steps, key=lambda s: sum(float(np.sum(np.asarray(one)**2)) for one in s.stress))
    materials = doc.si["materials"]
    inputs = {key: {region: float(materials[name][key]) for region, name in region_materials.items()}
              for key in ("youngs_modulus", "poisson_ratio")}
    _name, p = next(iter(doc.si["physics"].items()))
    solved = SimpleNamespace(stress=_per_triangle(mesh, bodies, step.stress, 3),
                             displacement=_per_body(mesh, bodies, step.displacement, 2))
    _stiff_cells.note(doc, mesh, solved, inputs, "mesh.element_size", None, plane=p["plane"],
                      loaded=_stiff_cells.LEAST_RATIO)       # a stricter one told more pressed beams whose force is right, and missed no fewer


def _summary(doc, mesh, region_materials, inputs, engine, steps, rows, arrays, path_format, warnings, motion,
             timings, minimum_angle):
    import galerkin
    import scipy
    from ._contact_checks import elements_to_edge
    from . import __version__
    vo, ta = results_common.value_object, results_common.tagged_array
    name, p = next(iter(doc.si["physics"].items()))
    spec = _fields_spec(path_format)
    fields = {k: {"quantity": spec[k][0], "location": spec[k][1], "time_axis": spec[k][2], "shape": list(a.shape),
                  "components": spec[k][3]} for k, a in arrays.items()}
    maps = results_common.field_maps(fields)
    if not path_format:
        del maps["field_time_axes"]
    depth = depth_03(doc)
    result_format, layout = ((RESULT_FORMAT_PATH, FIELD_LAYOUT_PATH) if path_format else (RESULT_FORMAT, FIELD_LAYOUT))
    out = {"name": doc.si["name"], "physics_name": name, "physics_type": CONTACT, "status": "solved",
           **results_common.envelope(doc, result_format=result_format, field_layout=layout,
                                     timing_=results_common.timing(timings["mesh"], timings["solve"])),
           **maps, "plane": p["plane"], "sliding": sliding(p), "route": route(p)}
    if frictional(p):
        out["multipliers"] = p.get("multipliers") or "standard"
    areas = mesh.areas()
    regions = np.asarray(mesh.regions)
    out["region_names"] = list(mesh.region_names)
    out["regions"] = {r: {"material": region_materials[r], "triangles": int(np.sum(regions == i)),
                          "area": vo(float(areas[regions == i].sum()), "area")}
                      for i, r in enumerate(mesh.region_names) if r in region_materials}
    out["materials"] = results_common.material_summary(doc.si["materials"])
    out["reaction_sign"] = REACTION_SIGN
    out["bodies"] = [sorted({mesh.region_names[int(r)] for r in regions[tris].tolist()})
                     for tris, _nodes in inputs["bodies"]]
    out["prescribed_displacement"] = {k: {c: vo(float(v), "prescribed_displacement") for c, v in comps.items()}
                                      for k, comps in p["prescribed_displacement"].items()}
    out["traction"] = {t: ta(v, "traction") for t, v in (p.get("traction") or {}).items()}
    if p.get("body_force_density") is not None:
        out["body_force_density"] = ta(p["body_force_density"], "body_force_density")
    mu = friction_coefficients(p)
    pairs = {}
    for (pair, entry), coefficient in zip(p["contact"].items(), mu):
        shape = next(k for k in MASTERS if entry.get(k) is not None)
        item = {"slave": entry["slave"], "slave_body": int(inputs["body_of"][inputs["slave"][pair][0]]),
                "master": entry["master"] if shape == "master" else shape, "slave_nodes": int(len(inputs["slave"][pair]))}
        if shape == "master":
            item["master_body"] = int(inputs["body_of"][inputs["masters"][pair][0, 0]])
        else:
            item["rigid_polyline_nodes"] = int(len(inputs["rigid"][pair][0]))
        if frictional(p):
            item["friction_coefficient"] = vo(coefficient, "friction_coefficient")
        if pair in motion:
            item["maximum_tangential_motion_over_master_edge"] = float(motion[pair][0])
        pairs[pair] = item
    out["contact"] = pairs
    factors = inputs["factors"]
    step_list = []
    for k, (step, r) in enumerate(zip(steps, rows)):
        entry = {"load_factor": vo(factors[k], "load_path_factor"),
                 "translation": {q: ta(inputs["rigid"][q][2][k], "displacement") for q in p["contact"]
                                 if q in inputs["rigid"]}, "contact": {}}
        if hasattr(step, "geometry_iterations"):
            entry["geometry_iterations"] = int(step.geometry_iterations)
            entry["geometry_change"] = float(step.geometry_change)
        for q, pair, c in zip(p["contact"], inputs["steps"][k].contact_pairs, step.contact):
            state = r[q]["state"]
            block = {"force_per_depth": ta(r[q]["force_per_depth"], "force_per_depth"),
                     "contact_width": vo(r[q]["width"], "length"),
                     "maximum_contact_pressure": vo(float(r[q]["pressure"].max(initial=0.0)), "contact_pressure"),
                     "active_nodes": int(np.count_nonzero(state > 0)),
                     "elements_to_edge": elements_to_edge(inputs["steps"][k].bodies, pair, c, step.displacement),
                     "unpaired_slave_nodes": int(r[q]["unpaired"])}
            if frictional(p):
                block["stick_nodes"] = int(np.count_nonzero(state == 1))
                block["slip_nodes"] = int(np.count_nonzero(state == 2))
            results_common.add_depth_totals(block, depth)
            entry["contact"][q] = block
        step_list.append(entry)
    out["steps"] = step_list
    last = steps[-1]
    applied = arrays["applied_force_per_depth"]
    reaction = np.asarray(arrays["reaction_force_per_depth"])[-1] if path_format else arrays["reaction_force_per_depth"]
    contact = np.asarray(arrays["contact_force_per_depth"])[-1] if path_format else arrays["contact_force_per_depth"]
    u = np.asarray(arrays["displacement"])[-1] if path_format else arrays["displacement"]
    balance = {"applied_force_per_depth": ta(applied.sum(axis=0), "applied_force_per_depth"),
               "reaction_force_per_depth": ta(reaction.sum(axis=0), "reaction_force_per_depth"),
               "force_imbalance_per_depth": ta((applied + reaction + contact).sum(axis=0), "force_imbalance_per_depth")}
    results_common.add_depth_totals(balance, depth)
    out["balance"] = balance
    norm = np.hypot(u[:, 0], u[:, 1])
    out["maximum_displacement"] = vo(float(norm.max(initial=0.0)), "maximum_displacement")
    out["maximum_displacement_node"] = int(np.argmax(norm))
    out["complementarity_residual"] = float(last.complementarity_residual)
    out["warnings"] = warnings
    mesh_block = {"nodes": int(mesh.num_nodes), "triangles": int(len(mesh.triangles))}
    if minimum_angle is not None:
        mesh_block["minimum_triangle_angle"] = vo(minimum_angle, "minimum_triangle_angle")
    out["mesh"] = mesh_block
    out["study"] = {"type": "single"}
    out["software_versions"] = dict(simcase=__version__, galerkin=galerkin.__version__, numpy=np.__version__,
                                    scipy=scipy.__version__)
    results_common.dumps_summary(out)
    return out


def summary_contact2d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    pairs = "; ".join(f"{pair}: {e['slave']} against " + (e["master"] if e.get("master") else
                                                           "rigid line" if e.get("rigid_line") else "rigid cylinder")
                      for pair, e in p["contact"].items())
    factors, translation = steps_table(p)
    which = route(p)
    words = {"frictionless": "frictionless small-sliding contact (one solve)",
             "frictional": f"Coulomb frictional small-sliding contact along {len(factors)} step(s)",
             "large": f"frictionless large-sliding contact along {len(factors)} step(s)",
             "large_frictional": f"Coulomb frictional large-sliding contact along {len(factors)} step(s)"}[which]
    lines = [f'{doc.si["name"]} (openphysics 0.3)',
             f"  physics {name}: {words}, plane {p['plane']}, on a 2d region component",
             f"  element_size {_authored(doc, 'mesh.element_size')}; prescribed_displacement "
             f"{ {k: dict(v) for k, v in p['prescribed_displacement'].items()} }",
             f"  contact {pairs}"]
    if frictional(p):
        lines.append("  friction_coefficient " + ", ".join(f"{q} {v:.12g}" for q, v in
                                                           zip(p["contact"], friction_coefficients(p))))
    if which != "frictionless":
        lines.append(f"  load path: load_factor {factors}" + (f"; translation of {sorted(translation)}"
                                                              if translation else ""))
    lines.append(f"  result: {RESULT_FORMAT if which == 'frictionless' else RESULT_FORMAT_PATH}; layout: "
                 f"{FIELD_LAYOUT if which == 'frictionless' else FIELD_LAYOUT_PATH}")
    return "\n".join(lines)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({CONTACT}), precedence=87,
    validate=validate_contact2d, run=run_contact2d, summary=summary_contact2d,
    result_types=(Contact2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of mechanics.contact2d; use run(document)",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
KINDS = (KIND,)
