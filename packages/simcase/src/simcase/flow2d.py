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
``prescribed_velocity`` (at least one boundary; a constant [x, y] vector, (r, z) on an axisymmetric
component), ``traction`` (sigma n with n outward, a constant vector; a pressure outlet is -p n written out)
and ``body_force_density`` (a constant vector). A boundary named by neither is stress-free (traction 0),
reported as ``I-DEFAULT-BOUNDARY``. A boundary name is a side of the domain, a ``boundary_tags`` tag,
``outer`` or an exterior boundary selection; the symmetry axis is not a boundary (galerkin sets u_r = 0 on
it) and is refused by name.

Shared points: a point that two ``prescribed_velocity`` names both hold (a corner where an inlet meets a
wall, the corners of a driven lid) takes the value of the name written first in the document. The later
name is handed to galerkin as a callback that returns the earlier value at those points; the summary lists
how many points each name took from another (``corner_points_taken_from``).

galerkin's own refusals (a triangle whose three vertices all carry a prescribed velocity, a nonzero net
flux through a fully prescribed boundary, a disconnected mesh) are refused after meshing, ``E-CONTRACT`` at
the physics entry, in its words.

Laminar limit: both types solve for laminar flow only. For ``flow.navier_stokes2d`` in a pipe, an annulus or a
plane channel (``duct_of``) the summary gives the Reynolds number of the solved mean speed on the hydraulic
diameter (``duct_flow``), and one above ``LAMINAR_LIMIT`` adds the warning ``W-LAMINAR-LIMIT``; the result is
returned. See docs/packages/simcase/flow2d.md.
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
#: longer taken as laminar: the usual engineering value for the onset of transition.
LAMINAR_LIMIT = 2300.0


# ----------------------------------------------------------------------------- reading

def _entry_slots(type_name):
    p = "physics.*{" + type_name + "}"
    return [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
            {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
            {"pattern": f"{p}.prescribed_velocity.*", "kind": "quantity", "quantity": "velocity",
             "forms": ["SL", "TA"]},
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
            common.check_boundary_name(bname, at, allowed, axis, what=f"{key}", interior=interior)
            if bname in owner:
                common.refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            _vector(value, at, key)
    if not p.get("prescribed_velocity"):
        common.refuse(f"{path}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall "
                      "is [0, 0] m/s); without one the flow's rigid motion is not fixed",
                      f"{path}.prescribed_velocity", "E-KEY-MISSING")
    from .thermal_regions import boundary_names
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)     # outer borders a void feature
    _default_stress_free(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {kind} supports only {{\"type\": \"single\"}}", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")


def _default_stress_free(doc, name, p, sides):
    """``I-DEFAULT-BOUNDARY`` for each domain side and boundary tag (the border of a void feature is
    ``outer``) that no flow key names: it is stress-free, so fluid may cross it."""
    from physmat.units import Diagnostic
    named = set(p.get("prescribed_velocity") or {}) | set(p.get("traction") or {})
    for side in sides:
        if side not in named:
            where = f"physics.{name}.traction.{side}"
            found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                               f"boundary {side!r} has no condition: it is stress-free (traction 0 Pa), so fluid "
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


def corner_rule(mesh, prescribed):
    """``({tag: velocity or callback}, {tag: {earlier tag: points}})``: a point two names hold keeps the value
    of the name written first. A name sharing no point is handed on as its constant."""
    claimed = {}                  # (x, y) -> (tag, value) of the first name holding the point
    out, taken = {}, {}
    for tag, value in prescribed.items():
        points = [tuple(pt) for pt in boundary_points(mesh, tag).tolist()]
        earlier = {pt: claimed[pt] for pt in points if pt in claimed}
        if earlier:
            counts = {}
            for owner, _v in earlier.values():
                counts[owner] = counts.get(owner, 0) + 1
            taken[tag] = counts
            out[tag] = _callback(value, {pt: v for pt, (_o, v) in earlier.items()})
        else:
            out[tag] = value
        for pt in points:
            claimed.setdefault(pt, (tag, value))
    return out, taken


def _callback(value, override):
    def velocity(x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        out = np.empty(np.broadcast(x, y).shape + (2,))
        out[...] = value
        for index in np.ndindex(out.shape[:-1]):
            hit = override.get((float(x[index]), float(y[index])))
            if hit is not None:
                out[index] = hit
        return out
    return velocity


def solver_arguments(doc, mesh, region_materials):
    """``(keyword arguments of the galerkin solve, corner points taken)`` of a validated document on its mesh."""
    _name, p, _path = common.entry(doc)
    materials = doc.si.get("materials") or {}
    prescribed, taken = corner_rule(mesh, {tag: tuple(float(c) for c in v)
                                           for tag, v in p["prescribed_velocity"].items()})
    traction = {tag: tuple(float(c) for c in v) for tag, v in (p.get("traction") or {}).items()}
    body = p.get("body_force_density")
    kwargs = {"dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              **({"mass_density": {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()}}
                 if p["type"] == NAVIER_STOKES else {}),
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body),
              "coordinate_system": "axisymmetric" if doc.component.dimension == "axisymmetric" else "cartesian"}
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

    def duct(walls, ends, normal):
        return all(held_at_zero(s, (0, 1)) for s in walls) and not any(held_at_zero(s, (normal,)) for s in ends)

    width, height = (float(v) for v in high - low)
    if axisymmetric:
        if low[0] <= tolerance:
            if duct(("right",), ("bottom", "top"), 1):
                return "pipe", 2.0 * width, float(np.pi * high[0] ** 2), sides["bottom"]
        elif duct(("left", "right"), ("bottom", "top"), 1):
            return "annulus", 2.0 * width, float(np.pi * (high[0] ** 2 - low[0] ** 2)), sides["bottom"]
        return None
    if duct(("bottom", "top"), ("left", "right"), 0):
        return "plane channel", 2.0 * height, height, sides["left"]
    if duct(("left", "right"), ("bottom", "top"), 1):
        return "plane channel", 2.0 * width, width, sides["bottom"]
    return None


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


def convergence_refusal(exc, path):
    """galerkin's ``NavierStokesConvergenceError``: E-DOMAIN at the physics entry, with its steps."""
    from .diagnostics import DocumentError
    history = getattr(exc, "history", ())
    last = f"; last normalized residual {history[-1]:.3g}" if history else ""
    raise DocumentError(f"{path}: the Navier–Stokes iteration does not converge ({exc}; {len(history)} steps{last}); "
                        "the Reynolds number may be too high for a start from the Stokes flow: lower the velocity or "
                        "the density, or raise the viscosity", path=path, code="E-DOMAIN") from exc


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
        solved = solve(doc, mesh, kwargs)
    except NavierStokesConvergenceError as exc:
        convergence_refusal(exc, path)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = FlowRunResult(doc, mesh, region_materials, kwargs, taken, solved,
                           {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [], split)
    result.flag_laminar_limit()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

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

    def duct_flow(self):
        """``{"shape", "hydraulic_diameter", "mean_speed", "reynolds_number"}`` in SI of a Navier–Stokes flow of one
        fluid in a straight duct (``duct_of``), or None. The mean speed is that of the solved flow, the flow rate
        through an end over the area; Re = rho v D_h / mu."""
        if self.physics_type != NAVIER_STOKES:
            return None                                      # a creeping flow reads no density
        used = [self.mesh.region_names[i] for i in np.unique(np.asarray(self.mesh.regions)).tolist()]
        fluids = {(self.solver_arguments["mass_density"][r], self.solver_arguments["dynamic_viscosity"][r])
                  for r in used}
        prescribed = {t: tuple(float(c) for c in v)
                      for t, v in common.entry(self.doc)[1]["prescribed_velocity"].items()}
        duct = duct_of(self.mesh, prescribed, self.axisymmetric) if len(fluids) == 1 else None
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
        return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
                "reynolds_number": density * speed * diameter / viscosity}

    def flag_laminar_limit(self):
        """``W-LAMINAR-LIMIT`` at the physics entry for a duct flow above ``LAMINAR_LIMIT``; nothing is refused."""
        from physmat.units import Diagnostic
        path = common.entry(self.doc)[2]
        duct = self.duct_flow()
        if duct is not None and duct["reynolds_number"] > LAMINAR_LIMIT:
            found = Diagnostic(
                "W-LAMINAR-LIMIT", path,
                f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean speed "
                f"{duct['mean_speed']:.4g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.4g} m), above "
                f"{LAMINAR_LIMIT:g}, where the real flow is usually turbulent: this laminar solution may not be the "
                "real pressure loss, which is then higher; use a friction-factor formula")
            if found not in list(self.doc.diagnostics):                      # the same document run again
                self.doc.diagnostics.append(found)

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
        duct = self.duct_flow()
        if duct is not None:
            lines.append(f"{duct['shape']}: Reynolds number {duct['reynolds_number']:.6g} (mean speed "
                         f"{duct['mean_speed']:.6g} m/s, hydraulic diameter {duct['hydraulic_diameter']:.6g} m); "
                         f"laminar up to about {LAMINAR_LIMIT:g}")
        return lines

    def arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates,
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "edges": np.asarray(self.edges, dtype=np.int64),
                "velocity": self.velocity, "pressure": self.pressure}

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
                "pressure": {"quantity": "pressure", "location": "nodes", "shape": [n]}}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        s = self.solved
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
               "split_corner_triangles": self.split_corner_triangles,
               "other_boundaries": "stress-free (traction 0)",
               "minimum_pressure": vo(float(self.pressure.min()), "pressure"),
               "maximum_pressure": vo(float(self.pressure.max()), "pressure")}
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
                                    "laminar_limit": vo(LAMINAR_LIMIT, "reynolds_number")}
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
    from collections import Counter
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
            f"  element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: velocity (m/s, P2), pressure (Pa, P1), flow rate per boundary, wall shear, dissipation")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="flow2d", types=frozenset(TYPES), precedence=44,
    validate=validate, run=run, summary=summary_text, result_types=(FlowRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a flow stage; use run(document) for 2D flow", slots=flow_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
