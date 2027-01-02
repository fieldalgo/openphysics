# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.stokes2d`` and ``flow.navier_stokes2d``: steady flow of an incompressible viscous fluid on 2D
material regions, creeping (Stokes) or with inertia (Navier–Stokes).

A format 0.3 document with one version 1 component of dimension ``2d`` (per metre of depth, or for its
``depth``) or ``axisymmetric`` ((r, z), no swirl, totals over the full revolution), meshed by
``mesh.element_size`` on the region route of ``thermal.steady2d`` (``thermal_regions.build_region_mesh_03``),
is solved with ``galerkin.stokes.solve_stokes`` or ``galerkin.navier_stokes.solve_navier_stokes`` on Taylor–Hood
triangles (P2 velocity, P1 pressure). ``flow.navier_stokes2d`` also reads ``mass_density`` (kg/m^3, > 0) and
starts its Picard/Newton iteration from the Stokes flow; a non-converging iteration is refused, ``E-DOMAIN`` at
the physics entry, with galerkin's steps.

The fluid fills the material regions; a void feature (``material: null``) is an obstacle, its border a
boundary. Materials give ``dynamic_viscosity`` (Pa s), per region. The physics entry gives
``prescribed_velocity`` (at least one boundary; a constant [x, y] vector or a ``velocity_profile``, (r, z) on an axisymmetric
component), ``traction`` (sigma n with n outward, a constant vector; a pressure outlet is -p n written out)
and ``body_force_density`` (a constant vector). A boundary named by neither is stress-free (traction 0),
reported as ``I-DEFAULT-BOUNDARY``. A boundary name is a side of the domain, a ``boundary_tags`` tag,
``outer`` or an exterior boundary selection; the symmetry axis is not a boundary (galerkin sets u_r = 0 on
it) and is refused by name.

Shared points: a point that two ``prescribed_velocity`` names both hold (a corner where an inlet meets a
wall, the corners of a driven lid) takes the value of the name written first in the document. The later
name is handed to galerkin as a callback that returns the earlier value at those points; the summary lists
how many points each name took from another (``corner_points_taken_from``). An inlet edge at such a corner
carries the prescribed flow all the same: the velocity at its midpoint is changed along the normal
(``boundary_values``). The summary gives the prescribed and the solved flow rate (``prescribed_flow``), and a
difference above ``FLOW_RATE_LIMIT`` adds the warning ``W-PRESCRIBED-FLOW``.

galerkin's own refusals (a triangle whose three vertices all carry a prescribed velocity, a nonzero net
flux through a fully prescribed boundary, a disconnected mesh) are refused after meshing, ``E-CONTRACT`` at
the physics entry, in its words.

Laminar limit: both types solve for laminar flow only. For ``flow.navier_stokes2d`` in a pipe, an annulus or a
plane channel (``duct_of``) the summary gives the Reynolds number of the solved mean speed on the hydraulic
diameter (``duct_flow``), and one above ``LAMINAR_LIMIT`` adds the warning ``W-LAMINAR-LIMIT``; the result is
returned. See docs/packages/simcase/flow2d.md.
"""

from __future__ import annotations

import functools
import time
import warnings
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import creeping_inertia, results_common, velocity_profile
from ._shared_boundaries import refuse_contradictions
from .registry import PhysicsKind, register
from .schema import Document

STOKES = "flow.stokes2d"
NAVIER_STOKES = "flow.navier_stokes2d"
TYPES = (STOKES, NAVIER_STOKES)
RESULT_FORMATS = {STOKES: "flow.stokes2d-result-v1", NAVIER_STOKES: "flow.navier_stokes2d-result-v1"}
#: (planar, axisymmetric) field layouts
FIELD_LAYOUTS = {"2d": "flow2d-taylor-hood-p2p1-v1", "axisymmetric": "flow-axisymmetric-taylor-hood-p2p1-v1"}
#: the boundary data of a flow entry, in the order they are read
BOUNDARY_KEYS = ("prescribed_velocity", "traction")
#: the material properties each type reads
MATERIAL_KEYS = {STOKES: ("dynamic_viscosity",), NAVIER_STOKES: ("dynamic_viscosity", "mass_density")}

#: The Reynolds number on the hydraulic diameter above which a flow in a pipe, an annulus or a plane channel is no
#: longer taken as laminar: the usual engineering value for the onset of transition, the upper end of the pipe values
#: that Dou (2005, arXiv:nlin/0501049) collects (1760 to 2300). Patel and Head (1969, J. Fluid Mech. 38, 181-201) found
#: 2000 in a pipe and 1350 in a plane channel on its full width 2h, 2700 on its hydraulic diameter 4h.
LAMINAR_LIMIT = 2300.0
#: W-SHALLOW-DEPTH: a floor and a ceiling would raise the pressure loss by more than this factor (registered before measuring)
SHALLOW_FACTOR = 1.1
#: The largest change of an inlet edge's midpoint velocity (``boundary_values``), relative to the prescribed one.
MIDPOINT_CHANGE_LIMIT = 0.5
#: The relative difference between the solved and the prescribed flow rate of a boundary that adds
#: ``W-PRESCRIBED-FLOW``. Uncorrected, an inlet beside a wall is below it from about 30 elements across a pipe's radius.
FLOW_RATE_LIMIT = 0.01


# ----------------------------------------------------------------------------- reading

def _entry_slots(type_name):
    p = "physics.*{" + type_name + "}"
    return [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
            {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
            *velocity_profile.slots(f"{p}.prescribed_velocity.*"),
            {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.traction.*", "kind": "quantity", "quantity": "traction", "forms": ["SL", "TA"]},
            {"pattern": f"{p}.body_force_density", "kind": "quantity", "quantity": "body_force_density",
             "forms": ["SL", "TA"], "default": None,
             "default_reason": "absent: no body force (no value is assumed)"}]


def flow_slots():
    """The physics slots of the 2D flow types (``simcase.slots``), data only."""
    out = []
    for type_name in TYPES:
        out += _entry_slots(type_name)
    out.append({"pattern": "materials.*", "kind": "override", "library": "none",
                "reads": {t: list(MATERIAL_KEYS[t]) for t in TYPES}})
    return tuple(out + common.common_slots("flow", True))


def _refuse_03(tree):
    """A 2D flow document has a version 1 block with one ``2d`` or ``axisymmetric`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "2D flow takes a version 1 geometry block with exactly one component, of dimension "
                            "2d or axisymmetric")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", "2D flow takes a 2d or axisymmetric component")
    return None


def _vector(value, at, key):
    if len(value) != 2:
        common.refuse(f"{at}: {key} is a global vector of two entries ([x, y], or [r, z] on an axisymmetric "
                      "component)", at, "E-VALUE-FORM")
    return (float(value[0]), float(value[1]))


def check_velocity(value, at, key="prescribed_velocity"):
    """Refuse a value of ``prescribed_velocity`` that is neither a constant vector nor a profile."""
    if velocity_profile.is_profile(value):
        velocity_profile.check(value, at, _vector)
    else:
        _vector(value, at, key)


def velocities_on(mesh, given, path, axisymmetric=False) -> dict:
    """``{name: (u, v) or velocity_profile.Velocity}`` in m/s of a steady document's ``prescribed_velocity`` (``given``, at
    ``path``) on the fluid's mesh, in its order."""
    return {tag: v.at() if isinstance(v, velocity_profile.Profile) else tuple(float(c) for c in v)
            for tag, v in velocity_profile.on_mesh(mesh, given, path, axisymmetric).items()}


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import (exterior_sides, handoff_03, mesh_controls_03, region_materials_table_03,
                                  region_mesh_settings_03)
    if doc.si is None:
        common.refuse('2D flow reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    kind = p["type"]
    if not doc.is_version_1:
        common.refuse(f"{kind} takes a version 1 geometry block with one 2d or axisymmetric component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {kind} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        common.refuse(f"{where}.background.material: {kind} needs a background material (the fluid); an obstacle "
                      "is a void feature", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        common.refuse(" ".join(dropped) + f" A {kind} document refuses a feature that contributes nothing.",
                      f"{where}.features")
    mesh_controls_03(doc, h)
    region_materials_table_03(doc, h, MATERIAL_KEYS[kind], kind, "flow properties")
    if p.get("body_force_density") is not None:
        _vector(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    owner = {}
    for key in BOUNDARY_KEYS:
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, axis, what=f"{key}", interior=interior,
                                       features=doc.component.features)
            if bname in owner:
                common.refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            (check_velocity if key == "prescribed_velocity" else _vector)(value, at, key)
    if not p.get("prescribed_velocity"):
        common.refuse(f"{path}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall "
                      "is [0, 0] m/s); without one the flow's rigid motion is not fixed",
                      f"{path}.prescribed_velocity", "E-KEY-MISSING")
    from .thermal_regions import boundary_names
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)     # outer borders a void feature
    _default_stress_free(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags, h)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {kind} supports only {{\"type\": \"single\"}}", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")
    _flag_laminar_limit(doc, expected_duct_flow(doc, h))


def _default_stress_free(doc, name, p, sides, h=None):
    """``I-DEFAULT-BOUNDARY`` for each domain side and boundary tag (the border of a void feature is
    ``outer``) that no flow key names: it is stress-free, so fluid may cross it."""
    from physmat.units import Diagnostic
    from ._unheld_boundaries import open_boundaries
    named = set(p.get("prescribed_velocity") or {}) | set(p.get("traction") or {})
    for side, what in open_boundaries(h, sides, named):
        where = f"physics.{name}.traction.{side}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                           f"{what} has no condition: it is stress-free (traction 0 Pa), so fluid "
                           "may cross it; give a wall prescribed_velocity [0, 0] m/s")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- solving

def split_corner_triangles(mesh, tags):
    """``(mesh, count)``: a copy of ``mesh`` in which each triangle whose three vertices all lie on edges of
    ``tags`` (the prescribed-velocity names) is split at its centroid into three, or ``mesh`` itself and 0.

    Taylor–Hood loses its inf-sup stability on such a triangle and galerkin refuses it; the mesher makes one
    where two prescribed boundaries meet at a corner. The new node is interior (no tag holds it), the
    triangles keep their region and the boundary tables are unchanged. Deterministic: triangles in index
    order, each new node appended after the mesh's nodes, the three new triangles appended in that order.
    Only this kind's solve uses the split mesh; the region mesh of the document is not changed."""
    from galerkin.mesh import Mesh
    held = set()
    for tag in tags:
        held.update(np.asarray(mesh.boundary_edges[tag], dtype=int).ravel().tolist())
    triangles = np.asarray(mesh.triangles, dtype=int)
    corner = [i for i, t in enumerate(triangles.tolist()) if all(v in held for v in t)]
    if not corner:
        return mesh, 0
    nodes = np.asarray(mesh.nodes, dtype=float)
    regions = np.asarray(mesh.regions)
    keep = np.ones(len(triangles), dtype=bool)
    keep[corner] = False
    added_nodes, added_triangles, added_regions = [], [], []
    for k, i in enumerate(corner):
        a, b, c = (int(v) for v in triangles[i])
        centre = len(nodes) + k
        added_nodes.append((nodes[a] + nodes[b] + nodes[c]) / 3.0)
        added_triangles += [[a, b, centre], [b, c, centre], [c, a, centre]]
        added_regions += [regions[i]] * 3
    split = Mesh(np.concatenate([nodes, np.array(added_nodes)]),
                 np.concatenate([triangles[keep], np.array(added_triangles, dtype=int)]),
                 {k: np.array(v, copy=True) for k, v in mesh.boundary.items()},
                 {k: np.array(v, copy=True) for k, v in mesh.boundary_edges.items()},
                 np.concatenate([regions[keep], np.array(added_regions, dtype=regions.dtype)]), mesh.region_names)
    return split, len(corner)


def boundary_points(mesh, tag) -> np.ndarray:
    """The (K, 2) points galerkin prescribes a velocity on for an edge tag: the edges' nodes and midpoints."""
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    return np.concatenate([nodes[np.unique(edges)], 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])


def _values(value, points) -> np.ndarray:
    """(K, 2) velocities at ``points``: of a constant vector, or of a function ``(x, y) -> (..., 2)``."""
    points = np.asarray(points, dtype=float).reshape(-1, 2)
    if callable(value):
        return np.asarray(value(points[:, 0], points[:, 1]), dtype=float).reshape(-1, 2)
    return np.tile(np.asarray(value, dtype=float), (len(points), 1))


def _outward_normals(mesh, edges) -> np.ndarray:
    """(K, 2) unit normals of exterior ``edges``, away from the triangle each one belongs to."""
    third = {}
    for a, b, c in np.asarray(mesh.triangles, dtype=int).tolist():
        third[(min(a, b), max(a, b))] = c
        third[(min(b, c), max(b, c))] = a
        third[(min(c, a), max(c, a))] = b
    nodes = np.asarray(mesh.nodes, dtype=float)
    a, b = nodes[edges[:, 0]], nodes[edges[:, 1]]
    inside = nodes[[third[(min(e), max(e))] for e in edges.tolist()]]
    normal = np.stack([b[:, 1] - a[:, 1], a[:, 0] - b[:, 0]], axis=1) / np.hypot(*(b - a).T)[:, None]
    normal[np.einsum("ij,ij->i", inside - a, normal) > 0] *= -1.0
    return normal


def _normal_part(velocity, normal) -> np.ndarray:
    """``velocity . normal`` per row, zero where it is round-off of a velocity along the edge."""
    part = np.einsum("ij,ij->i", velocity, normal)
    return np.where(np.abs(part) <= 1e-12 * np.hypot(*velocity.T), 0.0, part)


def boundary_values(mesh, prescribed, axisymmetric=False):
    """``(velocities, taken, flow)``: the boundary velocities the solve is given, from the document's
    ``{name: (u, v)}`` in its order (a function ``(x, y) -> (..., 2)``, such as a ``velocity_profile.Velocity``, is read
    alike).

    ``velocities`` is ``{name: velocity or callback}`` and ``taken`` ``{name: {earlier name: points}}``: a point two
    names hold keeps the value of the name written first. A name sharing no point is handed on as it is.

    An edge that meets such a corner would carry less (or more) than the prescribed flow, because the P2 velocity
    falls to the corner's value across it: h/(3 R) of a pipe's flow is lost in the inlet edge of length h at the wall.
    The velocity at that edge's midpoint is therefore changed, along the normal only, so that the edge carries the
    flow of the prescribed velocity: 5/4 of it beside a wall on a planar component. Nothing changes where the normal
    velocity at the corner is the prescribed one (a driven lid, a profile that is zero at the wall). The change is not
    made on an edge that is the whole inlet (one element) or where it would exceed ``MIDPOINT_CHANGE_LIMIT`` of the
    prescribed normal velocity.

    ``flow`` is ``{name: {"requested", "corrected_points", "uncorrected_points"}}`` of each name whose prescribed
    velocity has a net flow: the outward flow in m^2/s (m^3/s over the revolution when ``axisymmetric``)."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    held = {}                     # (x, y) -> (name, velocity) of the first name holding the point
    taken, override = {}, {}
    for tag, value in prescribed.items():
        points = boundary_points(mesh, tag)
        values = _values(value, points)
        earlier = {}
        for point, velocity in zip(map(tuple, points.tolist()), values, strict=True):
            if point in held:
                earlier[point] = held[point]
            else:
                held[point] = (tag, velocity)
        if earlier:
            taken[tag] = dict(Counter(owner for owner, _v in earlier.values()))
        override[tag] = {point: v for point, (_owner, v) in earlier.items()}

    flow = {}
    for tag, value in prescribed.items():
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        ends = nodes[edges[:, 0]], nodes[edges[:, 1]]
        middle = 0.5 * (ends[0] + ends[1])                                    # as boundary_points gives it
        owners = [held[tuple(m)][0] for m in middle.tolist()]                 # an edge two names hold is the first's
        normal = _outward_normals(mesh, edges)
        # Simpson's rule on each edge: exact for the P2 velocity, and for its product with r
        weight = np.stack([np.ones(len(edges)), np.full(len(edges), 4.0), np.ones(len(edges))])
        if axisymmetric:
            weight = weight * 2.0 * np.pi * np.stack([ends[0][:, 0], middle[:, 0], ends[1][:, 0]])
        asked = np.empty((3, len(edges)))
        for owner in dict.fromkeys(owners):
            rows = np.array([o == owner for o in owners])
            for k, points in enumerate((ends[0], middle, ends[1])):
                asked[k, rows] = _normal_part(_values(prescribed[owner], points[rows]), normal[rows])
        length = np.hypot(*(ends[1] - ends[0]).T)
        parts = length * np.sum(weight * asked, axis=0) / 6.0
        requested = float(np.sum(parts))
        given = [_normal_part(np.array([held[tuple(p)][1] for p in points.tolist()]), normal) for points in ends]
        short = weight[0] * (asked[0] - given[0]) + weight[2] * (asked[2] - given[1])
        uses = Counter(edges.ravel().tolist())
        corrected = uncorrected = 0
        for i in np.flatnonzero(short).tolist():
            if owners[i] != tag:
                continue
            change = float(short[i] / weight[1, i])
            whole = uses[int(edges[i, 0])] == uses[int(edges[i, 1])] == 1     # no other edge of the name beside it
            if whole or abs(change) > MIDPOINT_CHANGE_LIMIT * abs(float(asked[1, i])):
                uncorrected += 1
                continue
            point = tuple(middle[i].tolist())
            override[tag][point] = _values(value, middle[i])[0] + change * normal[i]
            for later in prescribed:                              # a name that holds the same edge gives the same value
                if later != tag and point in override[later]:
                    override[later][point] = override[tag][point]
            corrected += 1
        if isinstance(value, velocity_profile.Velocity) and all(o == tag for o in owners):
            requested = value.flux()                                    # of the profile itself, not of its P2 interpolant
        if abs(requested) > 1e-12 * float(np.sum(np.abs(parts))):       # not the round-off of a body that moves whole
            flow[tag] = {"requested": requested, "corrected_points": corrected, "uncorrected_points": uncorrected}
    velocities = {tag: _callback(value, override[tag]) if override[tag] else value for tag, value in prescribed.items()}
    return velocities, taken, flow


def _callback(value, override):
    """The velocity ``value``, or ``override[point]`` at the points that have one. ``reads``: what it returns depends on."""
    def velocity(x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        shape = np.broadcast(x, y).shape
        x, y = np.broadcast_to(x, shape), np.broadcast_to(y, shape)
        out = _values(value, np.stack([x.ravel(), y.ravel()], axis=1)).reshape(shape + (2,))
        for index in np.ndindex(out.shape[:-1]):
            hit = override.get((float(x[index]), float(y[index])))
            if hit is not None:
                out[index] = hit
        return out
    velocity.reads = (value, override)
    return velocity


def document_velocities(doc, mesh) -> dict:
    """``velocities_on`` of the document's ``prescribed_velocity``."""
    _name, p, path = common.entry(doc)
    return velocities_on(mesh, p["prescribed_velocity"], f"{path}.prescribed_velocity",
                         doc.component.dimension == "axisymmetric")


def _jumps(mesh, a, b, velocities) -> bool:
    """Whether the velocities of two names differ at a point both hold. A ``velocity_profile`` is read at those points of
    ``mesh``: a developed flow is zero at its ends and does not jump beside a wall at rest."""
    here, there = velocities[a], velocities[b]
    if not callable(here) and not callable(there):
        return tuple(here) != tuple(there)
    shared = set(map(tuple, boundary_points(mesh, a).tolist())) & set(map(tuple, boundary_points(mesh, b).tolist()))
    points = np.array(sorted(shared), dtype=float).reshape(-1, 2)
    one, other = _values(here, points), _values(there, points)
    size = max((float(np.abs(_values(velocities[n], boundary_points(mesh, n))).max()) for n in (a, b)), default=0.0)
    return bool(np.any(np.abs(one - other) > 1e-12 * size))


def velocity_jump_note(taken, velocities, where, mesh=None):
    """``I-CORNER-MAXIMA``, or None: two names of ``prescribed_velocity`` hold different velocities at a point they share (an
    inlet or a moving lid beside a wall). ``taken`` is ``corner_points_taken_from`` and ``velocities`` ``{name: velocity}``;
    a velocity that is a ``velocity_profile.Velocity`` needs the 2D ``mesh`` it is on.

    The Stokes flow at a corner where the wall velocity jumps has a stress that grows as one over the distance to the corner
    (G. I. Taylor's scraper), and inertia changes nothing close to it. So the largest pressure and wall shear have no limit
    under refinement; the wall forces and the dissipation, integrals of 1/r, grow with the logarithm of the element size."""
    return corner_note(jump_pairs(taken, velocities, mesh), where)


def jump_pairs(taken, velocities, mesh=None) -> list:
    """The pairs of names of ``velocity_jump_note``."""
    return [(a, b) for a, others in (taken or {}).items() for b in others
            if a in velocities and b in velocities and _jumps(mesh, a, b, velocities)]


def corner_note(pairs, where):
    """``I-CORNER-MAXIMA`` of the ``jump_pairs``, None without one."""
    if not pairs:
        return None
    from physmat.units import Diagnostic
    text = ", ".join(f"{a!r} and {b!r}" for a, b in pairs)
    return Diagnostic("I-CORNER-MAXIMA", where, f"the prescribed velocity jumps where {text} meet. The exact stress has no "
                      "limit there: the largest and smallest pressure and wall shear of the summary grow with every "
                      "refinement (in a long channel, whose own pressure loss is most of the largest pressure, by less). The forces on those walls and the dissipation grow slowly too. Read flow "
                      "rates, or the pressure and the shear away from these corners")


def solver_arguments(doc, mesh, region_materials):
    """``(keyword arguments of the galerkin solve, corner points taken)`` of a validated document on its mesh."""
    _name, p, path = common.entry(doc)
    materials = doc.si.get("materials") or {}
    axisymmetric = doc.component.dimension == "axisymmetric"
    velocities = document_velocities(doc, mesh)
    refuse_contradictions(mesh.boundary_edges.__getitem__, velocities, f"{path}.prescribed_velocity")
    prescribed, taken, _flow = boundary_values(mesh, velocities, axisymmetric)
    traction = {tag: tuple(float(c) for c in v) for tag, v in (p.get("traction") or {}).items()}
    body = p.get("body_force_density")
    kwargs = {"dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              **({"mass_density": {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()}}
                 if p["type"] == NAVIER_STOKES else {}),
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body),
              "coordinate_system": "axisymmetric" if axisymmetric else "cartesian"}
    return kwargs, taken


def duct_of(mesh, prescribed, axisymmetric):
    """``(shape, hydraulic diameter in m, flow area, inflow edges)`` of a straight duct, or None for another domain.

    The shape is ``"pipe"`` (axisymmetric from r = 0, the outer side a wall; D_h = 2 R), ``"annulus"`` (axisymmetric,
    both radial sides walls; D_h = 2 (R_o - R_i)) or ``"plane channel"`` (planar, two opposite sides walls;
    D_h = 2 H). A wall is a side held at zero velocity over its whole length. The domain must be a full rectangle (a
    void feature makes it another shape) and fluid must be able to cross both ends (not a side whose normal velocity
    is prescribed as zero, such as the lid of a driven cavity). The area is in m^2 (m^2 per metre of depth for a
    plane channel). ``prescribed`` is the document's ``{name: (u, v)}``, in its order."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    triangles = np.asarray(mesh.triangles, dtype=int)
    pairs = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    pairs, count = np.unique(pairs, axis=0, return_counts=True)
    exterior = pairs[count == 1]
    low, high = nodes.min(axis=0), nodes.max(axis=0)
    tolerance = 1e-9 * float(np.max(high - low))
    sides, found = {}, 0
    for name, axis, at in (("left", 0, low[0]), ("right", 0, high[0]), ("bottom", 1, low[1]), ("top", 1, high[1])):
        on = np.all(np.abs(nodes[exterior][:, :, axis] - at) <= tolerance, axis=1)
        sides[name] = exterior[on]
        found += int(on.sum())
    if found != len(exterior):
        return None                                      # a border inside the rectangle: a void feature
    velocity = {}                                        # edge -> value of the first name that holds it
    for tag, value in prescribed.items():
        for edge in np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist():
            velocity.setdefault(tuple(edge), value)

    def held_at_zero(side, components):
        return all((v := velocity.get(tuple(e))) is not None and all(v[k] == 0.0 for k in components)
                   for e in sides[side].tolist())

    duct = _straight_duct(low, high, tolerance, held_at_zero, axisymmetric)
    return None if duct is None else (*duct[:3], sides[duct[3]])


def _straight_duct(low, high, tolerance, held_at_zero, axisymmetric):
    """``(shape, hydraulic diameter, flow area, name of an end)`` of a full rectangle from ``low`` to ``high`` (m), or
    None: the rule of ``duct_of``. ``held_at_zero(side, components)`` says whether a side is held at zero."""
    def duct(walls, ends, normal):
        return all(held_at_zero(s, (0, 1)) for s in walls) and not any(held_at_zero(s, (normal,)) for s in ends)

    width, height = (float(v) for v in high - low)
    if axisymmetric:
        if low[0] <= tolerance:
            if duct(("right",), ("bottom", "top"), 1):
                return "pipe", 2.0 * width, float(np.pi * high[0] ** 2), "bottom"
        elif duct(("left", "right"), ("bottom", "top"), 1):
            return "annulus", 2.0 * width, float(np.pi * (high[0] ** 2 - low[0] ** 2)), "bottom"
        return None
    if duct(("bottom", "top"), ("left", "right"), 0):
        return "plane channel", 2.0 * height, height, "left"
    if duct(("left", "right"), ("bottom", "top"), 1):
        return "plane channel", 2.0 * width, width, "bottom"
    return None


def expected_duct_flow(doc, handoff=None, velocities=None):
    """``duct_flow`` of a document before any mesh or solve, or None (also of a ``flow.stokes2d`` one that gives the density,
    which its solve does not read): one fluid that fills the
    rectangle, every ``prescribed_velocity`` on a whole side, and a uniform velocity through one end, whose normal
    part is the mean speed. A flow that a traction drives has no speed before the solve. ``velocities`` takes the place of
    the document's own (a transient kind's, each its largest over the times)."""
    from .thermal_regions import handoff_03
    _name, p, _path = common.entry(doc)
    materials = doc.si.get("materials") or {}
    handoff = handoff or handoff_03(doc)
    used = {handoff.background.get("material"), *(r["material"] for r in handoff.regions())}
    fluids = {(materials[m]["mass_density"], materials[m]["dynamic_viscosity"])
              if isinstance(materials.get(m), dict) and materials[m].get("mass_density") is not None else None
              for m in used}
    velocities = p["prescribed_velocity"] if velocities is None else velocities
    if (len(fluids) != 1 or None in fluids or not set(velocities) <= {"left", "right", "bottom", "top"}
            or not all(isinstance(v, (list, tuple)) and len(v) == 2 and all(isinstance(c, (int, float)) for c in v)
                       for v in velocities.values())):
        return None
    domain = doc.si["geometry"]["components"][doc.component.name]["domain"]
    low, high = (np.array([float(domain[a + end]) for a in "xy"]) for end in ("min", "max"))
    duct = _straight_duct(low, high, 1e-9 * float(np.max(high - low)),
                          lambda side, parts: side in velocities and all(velocities[side][k] == 0.0 for k in parts),
                          doc.component.dimension == "axisymmetric")
    if duct is None:
        return None
    shape, diameter, _area, end = duct
    ends, normal = (("left", "right"), 0) if end == "left" else (("bottom", "top"), 1)
    speed = max((abs(float(velocities[e][normal])) for e in ends if e in velocities), default=None)
    if speed is None:
        return None
    (density, viscosity), = fluids
    return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
            "reynolds_number": float(density) * speed * diameter / float(viscosity)}


def end_pressures(mesh, pressure, axisymmetric, along) -> tuple:
    """The mean pressure over the two ends of a straight duct that runs along axis ``along``, the lower coordinate first."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tolerance = 1e-9 * float(np.ptp(nodes, axis=0).max())
    out = []
    for at in (nodes[:, along].min(), nodes[:, along].max()):
        on = np.flatnonzero(np.abs(nodes[:, along] - at) <= tolerance)
        on = on[np.argsort(nodes[on, 1 - along])]
        x, p = nodes[on, 1 - along], np.asarray(pressure)[on]
        a, b, h = x[:-1], x[1:], np.diff(x)
        if axisymmetric:                                     # the integrals of p r and r, p linear between the nodes
            top = h / 6 * (p[:-1] * (2 * a + b) + p[1:] * (a + 2 * b))
            out.append(float(top.sum() / (h * (a + b) / 2).sum()))
        else:
            out.append(float((h * (p[:-1] + p[1:]) / 2).sum() / h.sum()))
    return tuple(out)


def end_speeds(nodes, edges, velocity, end, area):
    """The mean speed (m/s) through the edges ``end`` (E, 2) of a planar duct at each time of ``velocity`` (K, N + E, 2): Simpson's
    rule, exact for the P2 velocity."""
    nodes = np.asarray(nodes, dtype=float)
    a, b = nodes[end[:, 0]], nodes[end[:, 1]]
    along = int(np.argmax(np.abs(a - b).max(axis=0)))
    middle = {tuple(sorted(e)): len(nodes) + i for i, e in enumerate(np.asarray(edges).tolist())}
    points = np.stack([end[:, 0], [middle[tuple(sorted(e))] for e in end.tolist()], end[:, 1]])
    u = np.asarray(velocity)[:, points, 1 - along]
    return np.abs((np.abs(a - b)[:, along] * (u[:, 0] + 4.0 * u[:, 1] + u[:, 2]) / 6.0).sum(axis=1)) / area


def laminar_check_failed(doc, path, exc) -> None:
    """``W-CHECK-FAILED`` at ``path``: the laminar limit of a flow another kind solved could not be judged (``exc``);
    the result stands without it."""
    from .diagnostics import Diagnostic, report_late
    words = " ".join(str(exc).split())
    report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
        f"The laminar limit of this flow was not checked: the check failed ({type(exc).__name__}"
        f"{': ' if words else ''}{words}). The result stands, but its Reynolds number is not known; compare "
        f"rho v D_h / mu of the channel or duct with {LAMINAR_LIMIT:g} by hand")))


def _turbulent(duct) -> bool:
    return duct is not None and duct["reynolds_number"] > LAMINAR_LIMIT


def _flag_laminar_limit(doc, duct) -> None:
    """``W-LAMINAR-LIMIT`` at the physics entry for a duct flow above ``LAMINAR_LIMIT``, once: a run finds the warning that
    reading the document gave. Nothing is refused."""
    from physmat.units import Diagnostic
    path = common.entry(doc)[2]
    if not _turbulent(duct) or any(d.code == "W-LAMINAR-LIMIT" and d.path == path for d in doc.diagnostics):
        return
    stops = "" if common.entry(doc)[1]["type"] not in (NAVIER_STOKES, "flow.navier_stokes3d") else ", and the solve may not converge"
    doc.diagnostics.append(Diagnostic("W-LAMINAR-LIMIT", path, (
        f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean speed "
        f"{duct['mean_speed']:.4g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.4g} m), above "
        f"{LAMINAR_LIMIT:g}, where the real flow is usually turbulent, and there is no turbulence model here: a laminar "
        f"solution may not be the real pressure loss, which is then higher{stops}; use a "
        "friction-factor formula (Darcy-Weisbach with Blasius or Colebrook)")))


def turbulent_words(duct) -> str:
    """What a refused solve of a ``_turbulent`` duct says of its Reynolds number."""
    return (f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g}, above "
            f"{LAMINAR_LIMIT:g}, where the real flow is usually turbulent, and there is no turbulence "
            "model here: use a friction-factor formula (Darcy-Weisbach with Blasius or Colebrook) for the "
            "pressure loss")


def added_words(duct) -> str:
    """``turbulent_words`` as a sentence to put after a refusal's own text, or "". ``duct()`` gives the duct flow the document prescribes, or
    None; whatever goes wrong in it leaves the refusal as it is."""
    try:
        found = duct()
        return f". T{turbulent_words(found)[1:]}" if _turbulent(found) else ""
    except Exception:                                # noqa: BLE001 - a refusal is being reported, and this only adds to it
        return ""


def largest(flows, time):
    """The entry of ``flows`` (one duct flow per instant of ``time[1:]``) with the largest mean speed, with the first instant that
    reaches it but for rounding (``time``)
    and the share of the solved time above ``LAMINAR_LIMIT``; None for None."""
    if not flows:
        return None
    steps = np.diff(np.asarray(time, dtype=float))
    speeds = np.array([f["mean_speed"] for f in flows])
    k = int(np.argmax(speeds >= (1 - 1e-9) * speeds.max()))
    return {**flows[k], "time": float(time[k + 1]),
            "share_above_limit": float(steps[[_turbulent(f) for f in flows]].sum() / steps.sum())}


def flag_laminar_limit_in_time(doc, duct) -> None:
    """``_flag_laminar_limit`` of a transient run, for ``largest``'s duct flow."""
    from physmat.units import Diagnostic
    path = common.entry(doc)[2]
    if not _turbulent(duct) or any(d.code == "W-LAMINAR-LIMIT" and d.path == path for d in doc.diagnostics):
        return
    doc.diagnostics.append(Diagnostic("W-LAMINAR-LIMIT", path, (
        f"the Reynolds number of this {duct['shape']} reaches {duct['reynolds_number']:.4g} at {duct['time']:.4g} s (mean speed "
        f"{duct['mean_speed']:.4g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.4g} m) and is above {LAMINAR_LIMIT:g} for "
        f"{100 * duct['share_above_limit']:.3g} % of the solved time. A flow held there is usually turbulent, and there is no "
        "turbulence model here: this laminar solution may then not be the real pressure loss, which is higher (Darcy-Weisbach with "
        "Blasius or Colebrook). A start from rest, a short peak or a pulsating flow can stay laminar above it")))


def duct_summary(duct):
    """The summary's ``duct_flow`` of a 3D or a transient kind: ``{"duct_flow": ...}``, or ``{}`` for None."""
    if duct is None:
        return {}
    vo = results_common.value_object
    out = {"shape": duct["shape"], "hydraulic_diameter": vo(duct["hydraulic_diameter"], "hydraulic_diameter"),
           "mean_speed": vo(duct["mean_speed"], "velocity"), "reynolds_number": vo(duct["reynolds_number"], "reynolds_number"),
           "laminar_limit": vo(LAMINAR_LIMIT, "reynolds_number")}
    if "time" in duct:
        out.update(time=vo(duct["time"], "time"), share_of_time_above_laminar_limit=duct["share_above_limit"])
    return {"duct_flow": out}


def duct_kept(compute):
    """``compute(result)``, the duct flow of a finished run: whatever goes wrong in it must not cost the result. It is then
    None, ``duct_line`` says so in the log, and ``W-CHECK-FAILED`` at the physics entry (``laminar_check_failed``)."""
    @functools.wraps(compute)
    def found(self):
        try:
            return compute(self)
        except Exception as exc:                     # noqa: BLE001 - the solve is done; only this check is lost, and it says so
            self.duct_check_failed = f"{type(exc).__name__}: {exc}"
            laminar_check_failed(self.doc, f"physics.{next(iter(self.doc.si['physics']))}", exc)
            return None
    return found


def duct_line(duct, result=None) -> list:
    """The log line of ``duct_summary``, as the steady 2D kind writes its own, or that the check failed (``duct_kept``)."""
    failed = getattr(result, "duct_check_failed", None)
    if failed is not None:
        return [f"the check for a straight duct failed ({failed}): no Reynolds number is given, and a flow above {LAMINAR_LIMIT:g} is not "
                "warned about; the solved fields are not affected"]
    if duct is None:
        return []
    when = f" at {duct['time']:.6g} s, its largest" if "time" in duct else ""
    return [f"{duct['shape']}: Reynolds number {duct['reynolds_number']:.6g}{when} (mean speed {duct['mean_speed']:.6g} m/s, hydraulic "
            f"diameter {duct['hydraulic_diameter']:.6g} m); laminar up to about {LAMINAR_LIMIT:g}"]


def side_wall_factor(width, depth) -> float:
    """How many times the pressure loss of a long straight channel between two walls ``width`` apart grows with a floor and
    a ceiling ``depth`` apart, at the same flow rate: the exact series of laminar flow in a rectangular duct."""
    n = np.arange(1, 200, 2)
    ratio = width / depth
    if ratio < 1.0:                                             # the series in the shorter side, which converges fast
        return 1.0 / (1.0 - 192.0 * ratio / np.pi ** 5 * float(np.sum(np.tanh(n * np.pi / (2.0 * ratio)) / n ** 5.0)))
    return ratio ** 2 / (1.0 - 192.0 / (ratio * np.pi ** 5) * float(np.sum(np.tanh(n * np.pi * ratio / 2.0) / n ** 5.0)))


def between_walls(mesh, prescribed) -> bool:
    """Whether the flow runs between walls: the outer border of the fluid has two walls or more that other parts of it
    separate, or nothing but prescribed velocities without a net flow (a closed cavity). A body in an open flow has its walls
    inside that border, a plate has one."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    held = {}
    for tag, value in prescribed.items():
        still = isinstance(value, (list, tuple)) and all(isinstance(v, (int, float)) and v == 0.0 for v in value)
        for edge in np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist():
            held.setdefault(tuple(edge), "wall" if still else "moving")
    triangles = np.asarray(mesh.triangles, dtype=int)
    pairs = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    pairs, count = np.unique(pairs, axis=0, return_counts=True)
    after = {}
    for a, b in pairs[count == 1].tolist():
        after.setdefault(a, []).append(b)
        after.setdefault(b, []).append(a)
    node = int(np.lexsort((nodes[:, 1], nodes[:, 0]))[0])              # the leftmost point is on the outer border
    border, before = [], None
    while True:
        ahead = next(n for n in after[node] if n != before)
        border.append(held.get((min(node, ahead), max(node, ahead)), "open"))
        node, before = ahead, node
        if len(border) > 1 and node == int(np.lexsort((nodes[:, 1], nodes[:, 0]))[0]):
            break
    walls = sum(a == "wall" and b != "wall" for a, b in zip(border, border[1:] + border[:1]))
    return walls >= 2 or ("open" not in border and "wall" in border)


def floor_factor(solved, mesh, viscosity, depth) -> float:
    """How many times the pressure loss of a solved 2D flow would grow with a floor and a ceiling ``depth`` apart. The
    friction on them is that of the same flow in a gap, 12 mu |u|^2 / depth^2, and its share of the flow's own dissipation
    gives the width of the straight channel that has the same share (6 mu U^2 / 5 against 12 mu U^2 / width^2), whose
    factor is exact."""
    a, b = 0.445948490915965, 0.091576213509771                        # Dunavant, degree 4: exact for the square of P2
    points = np.array([(a, a), (1 - 2*a, a), (a, 1 - 2*a), (b, b), (1 - 2*b, b), (b, 1 - 2*b)])
    weights = np.repeat([0.223381589678011, 0.109951743655322], 3)
    x, y = points.T
    z = 1 - x - y
    shape = np.stack([z*(2*z - 1), x*(2*x - 1), y*(2*y - 1), 4*z*x, 4*x*y, 4*y*z])
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    middle = {tuple(e): len(nodes) + i for i, e in enumerate(np.sort(np.asarray(solved.edges, dtype=int), axis=1).tolist())}
    ends = np.stack([np.sort(triangles[:, pair], axis=1) for pair in ((0, 1), (1, 2), (2, 0))], axis=1)
    dofs = np.concatenate([triangles, [[middle[tuple(e)] for e in row] for row in ends.tolist()]], axis=1)
    u = np.einsum("tdc,dq->tqc", np.asarray(solved.velocity, dtype=float)[dofs], shape)
    p, q, r = (nodes[triangles[:, k]] for k in range(3))
    area = 0.5 * np.abs((q - p)[:, 0] * (r - p)[:, 1] - (q - p)[:, 1] * (r - p)[:, 0])
    mu = np.array([viscosity[name] for name in mesh.region_names])[np.asarray(mesh.regions, dtype=int)]
    gap = 12.0 * float(np.sum(mu * area * ((u ** 2).sum(axis=2) @ weights))) / depth ** 2
    own = float(solved.viscous_dissipation_per_depth)
    return 1.0 if not (gap > 0 and own > 0) else side_wall_factor(depth * np.sqrt(gap / own / 1.2), depth)


def note_shallow_depth(result) -> None:
    """``W-SHALLOW-DEPTH``: a planar flow whose component has a ``depth`` that is not many times the channel's width. The
    depth only multiplies the totals; the friction of the floor and the ceiling is not in a 2D flow."""
    from physmat.units import Diagnostic
    from .thermal_regions import depth_03
    doc, mesh = result.doc, result.mesh
    if doc.component.dimension != "2d" or (depth := depth_03(doc)) is None:
        return
    if not between_walls(mesh, common.entry(doc)[1].get("prescribed_velocity") or {}):
        return
    factor = floor_factor(result.solved, mesh, result.solver_arguments["dynamic_viscosity"], float(depth))
    if factor <= SHALLOW_FACTOR:
        return
    doc.diagnostics.append(Diagnostic("W-SHALLOW-DEPTH", f"geometry.components.{doc.component.name}.depth", (
        f"the depth, {float(depth):.3g} m, only multiplies the totals: a 2D flow has no friction on a floor and a ceiling. If the "
        f"channel is closed below and above, its real pressure loss is about {factor:.2g} times the one computed. Then solve it with "
        "flow.stokes3d or flow.navier_stokes3d, or draw the cross-section whose shorter side is the gap. If it is open there, or "
        'only a slice of a long one, write "depth": null')))


def wall_leaks(rates, flows) -> list:
    """``[(name, flow rate, share)]`` of the names whose prescribed velocity has no net flow (absent from ``flows``, the
    ``prescribed_flow`` of a result) but whose solved flow rate is more than ``FLOW_RATE_LIMIT`` of the largest
    prescribed one: a wall whose corner points move with an inlet written before it. ``rates`` holds the names of
    ``prescribed_velocity`` only."""
    largest = max((abs(f["requested"]) for f in flows.values()), default=0.0)
    return [(name, rate, abs(rate) / largest) for name, rate in rates.items()
            if name not in flows and largest > 0.0 and abs(rate) > FLOW_RATE_LIMIT * largest]


def leak_text(name, rate, share) -> str:
    """The words of ``W-PRESCRIBED-FLOW`` for a leak of ``wall_leaks``."""
    return (f"{rate} flow out through {name!r} ({100 * share:.3g} % of the largest prescribed flow rate; negative: in), "
            "although its prescribed velocity has no net flow: the points it shares with a boundary written before it "
            f"move with that boundary. Write {name!r} first in prescribed_velocity")


def _refuse_missing_edges(doc, mesh):
    _name, p, path = common.entry(doc)
    for key in BOUNDARY_KEYS:
        for tag in p.get(key) or {}:
            if tag not in mesh.boundary_edges:
                at = f"{path}.{key}.{tag}"
                common.refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection "
                              "without mesh edges)", at, "E-SELECTION-UNKNOWN")


def solve(doc, mesh, kwargs):
    """galerkin's solve of the document's type with ``kwargs`` (``solver_arguments``)."""
    if common.entry(doc)[1]["type"] == NAVIER_STOKES:
        from galerkin.navier_stokes import solve_navier_stokes
        return solve_navier_stokes(mesh, **kwargs)
    from galerkin.stokes import solve_stokes
    return solve_stokes(mesh, **kwargs)


def solve_noting_pressure(doc, path, function, *args):
    """``function(*args)``, a galerkin flow solve, with its warning that the computed pressure or a force is uncertain
    as one ``W-PRESSURE-UNCERTAIN`` diagnostic at the physics entry; any other warning is given on."""
    from physmat.units import Diagnostic
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solved = function(*args)
    for w in caught:
        if issubclass(w.category, RuntimeWarning) and " uncertain" in str(w.message):
            found = Diagnostic("W-PRESSURE-UNCERTAIN", path, str(w.message).split(": ", 1)[1])
            if found not in list(doc.diagnostics):                               # the same document run again
                doc.diagnostics.append(found)
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return solved


def pressure_uncertain(doc) -> bool:
    """Whether the run's solve found its pressure or a force uncertain; the estimate is then saved with the fields."""
    return any(d.code == "W-PRESSURE-UNCERTAIN" for d in doc.diagnostics)


def print_run(doc, printed) -> None:
    """The lines of a verbose run whose kind prints no diagnostics of the solve, and its ``W-PRESSURE-UNCERTAIN``.
    ``doc.told`` keeps the warning from the command line's own list of what the run raised."""
    from .diagnostics import render_text
    told = [d for d in doc.diagnostics if d.code == "W-PRESSURE-UNCERTAIN"]
    print("\n".join([*printed, *([render_text(told)] if told else [])]))
    doc.told = told


def engine_words(exc) -> str:
    """galerkin's words of a Navier–Stokes failure without its advice to pass ``initial_velocity``, which no document takes."""
    return str(exc).replace("; a Reynolds-number continuation through initial_velocity may help", "")


def convergence_refusal(exc, path, duct=None, added=""):
    """galerkin's ``NavierStokesConvergenceError``: E-DOMAIN at the physics entry, with its steps. ``duct`` is the
    ``expected_duct_flow`` of the document: above ``LAMINAR_LIMIT`` a slower flow is not the way on.
    ``added``: ``added_words`` after the text."""
    from .diagnostics import DocumentError
    history = getattr(exc, "history", ())
    last = f"; last normalized residual {history[-1]:.3g}" if history else ""
    if _turbulent(duct):
        raise DocumentError(f"{path}: the Navier–Stokes iteration does not converge ({engine_words(exc)}; {len(history)} steps{last}); "
                            f"{turbulent_words(duct)}", path=path, code="E-DOMAIN") from exc
    raise DocumentError(f"{path}: the Navier–Stokes iteration does not converge ({engine_words(exc)}; {len(history)} steps{last}); "
                        "the Reynolds number may be too high for a start from the Stokes flow: lower the velocity or "
                        f"the density, or raise the viscosity{added}", path=path, code="E-DOMAIN") from exc


def flow2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``flow.stokes2d`` or ``flow.navier_stokes2d`` document: the region mesh
    ``run`` meshes (before its corner split) and the region materials; a name without mesh edges is refused."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    region_mesh, region_materials, _seconds = common.mesh(doc)
    _refuse_missing_edges(doc, region_mesh)
    return region_mesh, region_materials


def solve_flow2d(doc, meshed, verbose=False):
    """Solve a 2D flow document on ``meshed`` = ``flow2d_mesh(doc)``: the corner split, galerkin's solve and the
    result, as ``run`` does on the same mesh (equal arrays)."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    region_mesh, region_materials = meshed
    _refuse_missing_edges(doc, region_mesh)
    return _finish(doc, region_mesh, region_materials, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    region_mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_missing_edges(doc, region_mesh)
    return _finish(doc, region_mesh, region_materials, mesh_seconds, verbose)


def _finish(doc, region_mesh, region_materials, mesh_seconds, verbose):
    _name, p, path = common.entry(doc)
    # this kind's solve only: the document's region mesh, which other kinds read, is not changed
    mesh, split = split_corner_triangles(region_mesh, list(p["prescribed_velocity"]))
    kwargs, taken = solver_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    from galerkin.navier_stokes import NavierStokesConvergenceError
    try:
        solved = solve_noting_pressure(doc, path, solve, doc, mesh, kwargs)
    except NavierStokesConvergenceError as exc:
        convergence_refusal(exc, path, expected_duct_flow(doc))
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = FlowRunResult(doc, mesh, region_materials, kwargs, taken, solved,
                           {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [], split)
    result.flag_prescribed_flow()
    note = velocity_jump_note(taken, document_velocities(doc, mesh), f"{path}.prescribed_velocity", mesh)
    if note is not None and note not in list(doc.diagnostics):
        doc.diagnostics.append(note)
    result.flag_laminar_limit()
    if result.inertia_check is not None:
        creeping_inertia.flag(doc, result.inertia_check, NAVIER_STOKES)
    note_shallow_depth(result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

def flow_rate_messages(prescribed_flow, unit="m^2/s"):
    """``{name: message}`` of ``W-PRESCRIBED-FLOW``: the names whose solved flow rate is off the prescribed one by more
    than ``FLOW_RATE_LIMIT``, from ``{name: {"requested", "actual", ...}}``."""
    out = {}
    for tag, flow in prescribed_flow.items():
        off = flow["actual"] / flow["requested"] - 1.0
        if abs(off) > FLOW_RATE_LIMIT:
            told = told_apart(flow['actual'], flow['requested'])
            out[tag] = (f"the solved flow rate through {tag!r} is {told[0]} {unit}, {100 * abs(off):.3g} % "
                        f"{'below' if off < 0 else 'above'} the {told[1]} {unit} of its prescribed "
                        "velocity: a corner point keeps another name's velocity and the boundary has too few elements "
                        "to make up for it; use a smaller element_size")
    return out


def flow_rate_notes(prescribed_flow, path, unit="m^2/s"):
    """``W-PRESCRIBED-FLOW`` of a kind that solves this flow in its ``flow`` block, at ``path``."""
    from physmat.units import Diagnostic
    return [Diagnostic("W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{tag}", message)
            for tag, message in flow_rate_messages(prescribed_flow, unit).items()]


def flow_rate_values(prescribed_flow, quantity="volumetric_flow_rate_per_depth"):
    """``prescribed_flow`` as a summary gives it, with units."""
    vo = results_common.value_object
    return {tag: {**f, "requested": vo(f["requested"], quantity), "actual": vo(f["actual"], quantity)}
            for tag, f in prescribed_flow.items()}



@dataclass
class FlowRunResult:
    """A 2D flow result in SI: ``solved`` is galerkin's Stokes (or Navier–Stokes) result. Planar values are
    per metre of depth (the summary adds totals for the component's ``depth``); axisymmetric values are
    over the full revolution."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list
    #: triangles split at their centroid before the solve (``split_corner_triangles``)
    split_corner_triangles: int = 0

    @property
    def axisymmetric(self) -> bool:
        return self.solver_arguments["coordinate_system"] == "axisymmetric"

    @property
    def physics_type(self) -> str:
        return common.entry(self.doc)[1]["type"]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS["axisymmetric" if self.axisymmetric else "2d"]

    @property
    def velocity(self) -> np.ndarray:
        """(N + E, 2) m/s at the P2 degrees of freedom: the nodes, then the midpoints of ``edges``."""
        return np.asarray(self.solved.velocity)

    @property
    def edges(self) -> np.ndarray:
        return np.asarray(self.solved.edges)

    @property
    def pressure(self) -> np.ndarray:
        """(N,) Pa at the nodes."""
        return np.asarray(self.solved.pressure)

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    @property
    def pressure_gauge(self) -> str:
        """"zero mean" when every exterior edge but the axis carries a prescribed velocity (galerkin then fixes
        the mean pressure), else "set by the traction boundaries" (a stress-free boundary is one)."""
        named = set(self.solver_arguments["prescribed_velocity"])
        return "set by the traction boundaries" if _stress_free(self.mesh, named) else "zero mean"

    def prescribed_flow(self) -> dict:
        """``{name: {"requested", "actual", "corrected_points", "uncorrected_points"}}`` of each name whose prescribed
        velocity has a net flow (``boundary_values``): the outward flow rates in m^2/s, or m^3/s over the revolution."""
        rates = self.solved.volumetric_flow_rate if self.axisymmetric else self.solved.volumetric_flow_rate_per_depth
        flow = boundary_values(self.mesh, document_velocities(self.doc, self.mesh), self.axisymmetric)[2]
        return {tag: {**entry, "actual": float(rates[tag])} for tag, entry in flow.items()}

    def flag_prescribed_flow(self):
        """``W-PRESCRIBED-FLOW`` at a name whose solved flow rate is off the prescribed one by more than
        ``FLOW_RATE_LIMIT``, and at a name without a prescribed flow that leaks (``wall_leaks``); nothing is refused."""
        path = common.entry(self.doc)[2]
        unit = "m^3/s" if self.axisymmetric else "m^2/s"
        flows = self.prescribed_flow()
        rates = self.solved.volumetric_flow_rate if self.axisymmetric else self.solved.volumetric_flow_rate_per_depth
        prescribed = {tag: float(rates[tag]) for tag in common.entry(self.doc)[1]["prescribed_velocity"]}
        for tag, rate, share in wall_leaks(prescribed, flows):
            self._warn("W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{tag}",
                       leak_text(tag, f"{rate:.6g} {unit}", share))
        for tag, message in flow_rate_messages(flows, unit).items():
            self._warn("W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{tag}", message)

    def _warn(self, code, path, message):
        from physmat.units import Diagnostic
        found = Diagnostic(code, path, message)
        if found not in list(self.doc.diagnostics):                          # the same document run again
            self.doc.diagnostics.append(found)

    @duct_kept
    def duct_flow(self):
        """``{"shape", "hydraulic_diameter", "mean_speed", "pressure_loss", "reynolds_number"}`` in SI of a Navier–Stokes flow of one
        fluid in a straight duct (``duct_of``), or None. The mean speed is that of the solved flow, the flow rate
        through an end over the area; Re = rho v D_h / mu."""
        if self.physics_type != NAVIER_STOKES:
            return None                                      # a creeping flow reads no density
        used = [self.mesh.region_names[i] for i in np.unique(np.asarray(self.mesh.regions)).tolist()]
        fluids = {(self.solver_arguments["mass_density"][r], self.solver_arguments["dynamic_viscosity"][r])
                  for r in used}
        duct = duct_of(self.mesh, document_velocities(self.doc, self.mesh), self.axisymmetric) if len(fluids) == 1 else None
        if duct is None:
            return None
        shape, diameter, area, inflow = duct
        nodes = self.node_coordinates
        a, b = nodes[inflow[:, 0]], nodes[inflow[:, 1]]
        along = int(np.argmax(np.abs(a - b).max(axis=0)))
        middle = {tuple(sorted(e)): len(nodes) + i for i, e in enumerate(self.edges.tolist())}
        points = np.stack([inflow[:, 0], [middle[tuple(e)] for e in inflow.tolist()], inflow[:, 1]])
        u = self.velocity[points, 1 - along]
        if self.axisymmetric:
            u = u * 2.0 * np.pi * np.stack([a[:, 0], 0.5 * (a[:, 0] + b[:, 0]), b[:, 0]])
        # Simpson's rule: exact for the P2 velocity, and for its product with r
        flow = float(np.sum(np.abs(a - b)[:, along] * (u[0] + 4.0 * u[1] + u[2]) / 6.0))
        (density, viscosity), = fluids
        speed = abs(flow) / area
        first, last = end_pressures(self.mesh, self.pressure, self.axisymmetric, 1 - along)
        return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
                "pressure_loss": first - last if flow >= 0 else last - first,
                "reynolds_number": density * speed * diameter / viscosity}

    @functools.cached_property
    def inertia_check(self):
        """``creeping_inertia.judge`` of a creeping flow, or ``{"reason": ...}``; None with inertia."""
        return None if self.physics_type != STOKES else self._left_out()

    @creeping_inertia.kept
    def _left_out(self):
        _name, p, _path = common.entry(self.doc)
        used = {self.region_materials[self.mesh.region_names[i]] for i in np.unique(np.asarray(self.mesh.regions)).tolist()}
        density = creeping_inertia.conditions(p, used, self.doc.si.get("materials") or {})
        faces, opposite = creeping_inertia.outer_faces(self.mesh.triangles)
        row = {tuple(e): k for k, e in enumerate(np.sort(faces, axis=1).tolist())}
        still, given = np.zeros(len(faces), dtype=bool), np.zeros(len(faces), dtype=bool)
        for tag, value in document_velocities(self.doc, self.mesh).items():
            for edge in np.sort(np.asarray(self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1).tolist():
                k = row.get(tuple(edge))
                if k is None:
                    raise creeping_inertia.NotJudged("a velocity is prescribed inside the fluid")
                if not given[k]:                                             # the name written first holds the edge
                    given[k], still[k] = True, all(value[c] == 0.0 for c in (0, 1))
        s = self.solved
        return creeping_inertia.judge(self.node_coordinates, self.mesh.triangles, self.edges, self.velocity, faces, opposite, still, given, density,
                                      float(s.viscous_dissipation if self.axisymmetric else s.viscous_dissipation_per_depth), self.mesh,
                                      self.axisymmetric)

    def flag_laminar_limit(self):
        """``W-LAMINAR-LIMIT`` at the physics entry for a duct flow above ``LAMINAR_LIMIT``; nothing is refused."""
        _flag_laminar_limit(self.doc, self.duct_flow())

    def result_lines(self) -> list:
        s = self.solved
        rate = s.volumetric_flow_rate if self.axisymmetric else s.volumetric_flow_rate_per_depth
        unit = "m^3/s" if self.axisymmetric else "m^2/s"
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles, {len(self.edges)} "
                 f"edges (P2 velocity, P1 pressure); {self.split_corner_triangles} corner triangle(s) split",
                 f"velocity magnitude up to {float(np.max(np.hypot(*self.velocity.T))):.8g} m/s; pressure "
                 f"{float(self.pressure.min()):.8g} to {float(self.pressure.max()):.8g} Pa ({self.pressure_gauge})"]
        lines.append("outward volumetric flow rate: " + ", ".join(
            f"{tag} {float(v):.8g} {unit}" for tag, v in rate.items()))
        for tag, flow in self.prescribed_flow().items():
            if flow["corrected_points"] or flow["uncorrected_points"]:
                lines.append(f"prescribed flow rate: {tag} {flow['requested']:.8g} {unit}, solved {flow['actual']:.8g} "
                             f"({flow['corrected_points']} point(s) beside a corner changed, "
                             f"{flow['uncorrected_points']} left)")
        duct = self.duct_flow()
        if duct is not None:
            lines.append(f"{duct['shape']}: Reynolds number {duct['reynolds_number']:.6g} (mean speed "
                         f"{duct['mean_speed']:.6g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.6g} m); "
                         f"laminar up to about {LAMINAR_LIMIT:g}")
            lines.append(f"pressure loss between the ends of the {duct['shape']}: {duct['pressure_loss']:.6g} Pa (mean "
                         "pressures; the entrance included)")
        if self.inertia_check is not None:
            lines.append(creeping_inertia.line(self.inertia_check))
        return lines

    def arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates,
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "edges": np.asarray(self.edges, dtype=np.int64),
                "velocity": self.velocity, "pressure": self.pressure,
                **({"pressure_error_estimate": np.asarray(self.solved.pressure_error_estimate)}
                   if pressure_uncertain(self.doc) else {})}

    def field_specs(self) -> dict:
        comps = ["r", "z"] if self.axisymmetric else ["x", "y"]
        n, m, e = len(self.mesh.nodes), len(self.mesh.triangles), len(self.edges)
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                     "components": comps},
                "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                "edges": {"quantity": None, "location": "edge_connectivity", "shape": [e, 2]},
                "velocity": {"quantity": "velocity", "location": "p2_nodes_then_edge_midpoints", "shape": [n + e, 2],
                             "components": comps},
                "pressure": {"quantity": "pressure", "location": "nodes", "shape": [n]},
                **({"pressure_error_estimate": {"quantity": "pressure_error_estimate", "location": "nodes", "shape": [n]}}
                   if pressure_uncertain(self.doc) else {})}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        s = self.solved
        rate = "volumetric_flow_rate" if self.axisymmetric else "volumetric_flow_rate_per_depth"
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "axisymmetric" if self.axisymmetric else "cartesian",
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "edges": int(len(self.edges)), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "pressure_gauge": self.pressure_gauge,
               "corner_points_taken_from": self.corner_points_taken_from,
               "prescribed_flow": {
                   tag: {"requested": vo(f["requested"], rate), "actual": vo(f["actual"], rate),
                         "corrected_points": f["corrected_points"], "uncorrected_points": f["uncorrected_points"]}
                   for tag, f in self.prescribed_flow().items()},
               "split_corner_triangles": self.split_corner_triangles,
               "other_boundaries": "stress-free (traction 0)",
               "minimum_pressure": vo(float(self.pressure.min()), "pressure"),
               "maximum_pressure": vo(float(self.pressure.max()), "pressure"),
               "maximum_pressure_error_estimate": vo(float(np.max(np.abs(self.solved.pressure_error_estimate))),
                                                     "pressure_error_estimate")}
        walls = {tag: {"minimum": vo(float(np.min(v)), "wall_shear_stress"),
                       "maximum": vo(float(np.max(v)), "wall_shear_stress")}
                 for tag, v in s.wall_shear_stress.items() if tag in p["prescribed_velocity"] and len(v)}
        if self.axisymmetric:
            out["volumetric_flow_rate"] = {t: vo(float(v), "volumetric_flow_rate")
                                           for t, v in s.volumetric_flow_rate.items()}
            out["viscous_dissipation"] = vo(float(s.viscous_dissipation), "viscous_dissipation")
            out["reaction_force"] = {t: vo(float(v), "reaction_force") for t, v in s.reaction_force.items()}
        else:
            depth = depth_03(doc)
            out["volumetric_flow_rate_per_depth"] = {t: vo(float(v), "volumetric_flow_rate_per_depth")
                                                     for t, v in s.volumetric_flow_rate_per_depth.items()}
            if depth is not None:
                out["volumetric_flow_rate"] = {t: vo(float(v) * depth, "volumetric_flow_rate")
                                               for t, v in s.volumetric_flow_rate_per_depth.items()}
            out["viscous_dissipation_per_depth"] = vo(float(s.viscous_dissipation_per_depth),
                                                      "viscous_dissipation_per_depth")
            if depth is not None:
                out["viscous_dissipation"] = vo(float(s.viscous_dissipation_per_depth) * depth, "viscous_dissipation")
        out["wall_shear_stress_range"] = walls
        if self.physics_type == NAVIER_STOKES:
            out["newton_residuals"] = [float(r) for r in s.newton_residuals]
            out["iteration_count"] = int(s.iteration_count)
            duct = self.duct_flow()
            if duct is not None:
                out["duct_flow"] = {"shape": duct["shape"],
                                    "hydraulic_diameter": vo(duct["hydraulic_diameter"], "hydraulic_diameter"),
                                    "mean_speed": vo(duct["mean_speed"], "velocity"),
                                    "reynolds_number": vo(duct["reynolds_number"], "reynolds_number"),
                                    "pressure_loss": vo(duct["pressure_loss"], "pressure"),
                                    "laminar_limit": vo(LAMINAR_LIMIT, "reynolds_number")}
        if self.inertia_check is not None:
            out["inertia_check"] = creeping_inertia.summary_entry(self.inertia_check)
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


def _stress_free(mesh, named) -> bool:
    """Whether an exterior edge carries no prescribed velocity (a stress-free boundary sets the pressure)."""
    held = set()
    for tag in named:
        held.update(tuple(sorted(e)) for e in np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2).tolist())
    t = np.asarray(mesh.triangles, dtype=int)
    count = Counter(tuple(sorted(e)) for tri in t.tolist() for e in ((tri[0], tri[1]), (tri[1], tri[2]),
                                                                       (tri[2], tri[0])))
    nodes = np.asarray(mesh.nodes, dtype=float)
    for edge, c in count.items():
        if c == 1 and edge not in held:
            a, b = edge
            if not (nodes[a, 0] == 0.0 and nodes[b, 0] == 0.0):          # the axis r = 0 is not a boundary
                return True
    return False


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    kind = p["type"]
    axisym = doc.component.dimension == "axisymmetric"
    loads = ["prescribed velocity " + ", ".join(f"{t} {shown(doc, f'{path}.prescribed_velocity.{t}')}"
                                                for t in p["prescribed_velocity"])]
    if p.get("traction"):
        loads.append("traction " + ", ".join(f"{t} {shown(doc, f'{path}.traction.{t}')}" for t in p["traction"]))
    if p.get("body_force_density") is not None:
        loads.append(f"body_force_density {shown(doc, f'{path}.body_force_density')}")
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {kind}, steady {'Navier–Stokes' if kind == NAVIER_STOKES else 'creeping'} flow on "
            "material regions "
            f"({'axisymmetric (r, z), full revolution' if axisym else 'planar, per depth'}), Taylor–Hood P2–P1\n"
            f"  {'; '.join(loads)}; other boundaries stress-free; a point two prescribed_velocity names hold takes "
            "the first name's value\n"
            + ("" if kind == NAVIER_STOKES else "  creeping flow leaves out inertia: right for slow or very viscous flow, "
               "a Reynolds number below about 1; for water or air in a pipe take flow.navier_stokes2d with a mass_density\n")
            + f"  element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: velocity (m/s, P2), pressure (Pa, P1), flow rate per boundary, wall shear, dissipation")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="flow2d", types=frozenset(TYPES), precedence=44,
    validate=validate, run=run, summary=summary_text, result_types=(FlowRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a flow stage; use run(document) for 2D flow", slots=flow_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
