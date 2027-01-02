# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.conjugate3d``: steady heat in solids cooled by a fluid whose flow the same document solves, in 3D.

The 3D form of ``thermal.conjugate2d`` (see that module): one ``3d`` component meshed by ``mesh.element_size`` on
the route of ``thermal.steady3d`` (``thermal3d.build``); first the flow on the fluid regions with
``galerkin.stokes3d.solve_stokes_3d`` or ``galerkin.navier_stokes3d.solve_navier_stokes_3d`` (Taylor–Hood, sparse LU,
up to 300,000 unknowns, as the flow3d kinds), then the temperature on every region with
``galerkin.conjugate_heat3d.solve_conjugate_heat_3d`` (P1 or P2, refused above 300,000 temperature unknowns before
the solve). Boundary names are those the 3D heat and flow kinds take (an extrude side, a tag, a selection, a builder
part); one name may carry flow and heat data, and two different names may not share a mesh face. Heat rates are
totals in W. See docs/packages/simcase/conjugate_heat.md.
"""

from __future__ import annotations

import copy
import dataclasses
import inspect
import time
from dataclasses import dataclass

import numpy as np

from . import _solve_store
from . import conjugate_heat2d as c2
from . import flow3d
from . import fluid_load3d
from . import mechanics3d as m3
from . import results_common
from . import shared_nodes
from . import straight_duct3d
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.conjugate3d"
RESULT_FORMAT = "thermal.conjugate3d-result-v1"
FIELD_LAYOUT = "conjugate3d-p1-or-p2-temperature-taylor-hood-flow-v1"
FLOW_MODELS = ("flow.navier_stokes3d", "flow.stokes3d")
INTERFACE = c2.INTERFACE
#: the entry's heat source, which a coupling may bring in place of an authored one
SOURCE = "heat_source_density"
MAXIMUM_TEMPERATURE_UNKNOWNS = 300_000
HEAT_BOUNDARY_KEYS = ("prescribed_temperature", "inward_heat_flux", "convection")
#: the outward normal of each extrude-route side (amendment A1: a declared inlet there needs a temperature)
SIDE_NORMALS = {"left": (-1.0, 0.0, 0.0), "right": (1.0, 0.0, 0.0), "bottom": (0.0, -1.0, 0.0),
                "top": (0.0, 1.0, 0.0), "z0": (0.0, 0.0, -1.0), "z1": (0.0, 0.0, 1.0)}
# degree-4 six-point rule on the reference triangle (weights sum to 1)
_A, _B = 0.445948490915965, 0.091576213509771
_FACE_BARY = np.array([[1 - 2 * _A, _A, _A], [_A, 1 - 2 * _A, _A], [_A, _A, 1 - 2 * _A],
                       [1 - 2 * _B, _B, _B], [_B, 1 - 2 * _B, _B], [_B, _B, 1 - 2 * _B]])
_FACE_WEIGHTS = np.array([0.223381589678011] * 3 + [0.109951743655322] * 3)


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component"
    return None


# ----------------------------------------------------------------------------- reading

#: the sides of a layers stack as the geometry names them, and the tags of the extrude route
LAYER_SIDES = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top"}


def layer_sides(doc) -> dict:
    """``{"<feature>.<layer>.domain.<x0|x1|y0|y1>": (tag, z0, z1)}``, z in m: the side of one layer of a lone layers
    feature (the extrude route, whose tags hold the whole side), as the meshloom route names it."""
    from .geometry_document import clipped_layers
    if not t3.is_extrude_route(doc.component):
        return {}
    return {f"{doc.component.features[0].name}.{layer['name']}.domain.{side}": (tag, z0 * 1e-12, z1 * 1e-12)
            for z0, z1, layer in clipped_layers(doc.component)[0] for side, tag in LAYER_SIDES.items()}


def _boundary_faces(doc, mesh, built, boundary):
    """The faces of a boundary name: ``thermal3d_natural.selection_faces``, or a layer's side."""
    found = layer_sides(doc).get(boundary)
    if found is None:
        return thermal3d_natural.selection_faces(doc, mesh, built, boundary)
    tag, z0, z1 = found
    faces = np.asarray(mesh.tagged_faces.get(tag, np.zeros((0, 3))), dtype=int).reshape(-1, 3)
    z = np.asarray(mesh.nodes, dtype=float)[faces, 2]
    low, high, slack = z.min(axis=1), z.max(axis=1), t3.MESH_FIT * float(np.ptp(mesh.nodes, axis=0).max())
    for level in (z0, z1):                                       # a mesh made elsewhere may have none between touching layers
        across = int(((low < level - slack) & (high > level + slack)).sum())
        if across:
            where = f"geometry.components.{doc.component.name}"
            _refuse(f"{where}: {boundary!r} is the side of one layer, and {across} faces of the mesh cross that layer's end at z = {level:.9g} m. "
                    "Solve on the mesh build_thermal3d_mesh makes for this document, or on one with nodes at that height.", where)
    middle = z.mean(axis=1)
    return faces[(middle > z0) & (middle < z1)]


def _names(p):
    """``[(group, key, name)]`` of every boundary name of the entry, flow first."""
    out = [("flow", key, b) for key in flow3d.BOUNDARY_KEYS for b in (p["flow"].get(key) or {})]
    return out + [("heat", key, b) for key in HEAT_BOUNDARY_KEYS for b in (p.get(key) or {})]


def validate(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = flow3d._entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, TYPE)
    comp = doc.component
    materials = doc.si.get("materials") or {}
    flow = p["flow"]
    model = flow.get("model", FLOW_MODELS[0])
    fluids = c2.fluid_materials(doc)
    fluid_keys = ("volumetric_heat_capacity", "mass_density") if model == FLOW_MODELS[0] else ("volumetric_heat_capacity",)
    any_fluid = False
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        if "thermal_conductivity" not in materials[mname]:
            _refuse(f"{where}.thermal_conductivity: required by {TYPE} for every material", f"{where}.thermal_conductivity",
                    "E-PROPERTY-MISSING")
        c2._constant(doc, mname, "thermal_conductivity", TYPE)
        if mname in fluids:
            any_fluid = True
            for key in fluid_keys:
                if key not in materials[mname]:
                    _refuse(f"{where}.{key}: the fluid {mname!r} (it gives dynamic_viscosity) needs {key} for {TYPE} "
                            f"with flow model {model}", f"{where}.{key}", "E-PROPERTY-MISSING")
                c2._constant(doc, mname, key, TYPE)
            if "linear_expansion_coefficient" in materials[mname]:
                _refuse(f"{where}.linear_expansion_coefficient: buoyancy (Boussinesq) is not modelled; {c2.LIMITS}",
                        f"{where}.linear_expansion_coefficient")
    if not any_fluid:
        _refuse(f"materials: {TYPE} needs a fluid region (a material with dynamic_viscosity)", "materials",
                "E-PROPERTY-MISSING")
    if not flow.get("prescribed_velocity"):
        _refuse(f"{path}.flow.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is "
                "[0, 0, 0] m/s)", f"{path}.flow.prescribed_velocity", "E-KEY-MISSING")
    owner, sides = {}, layer_sides(doc)
    for group, key, boundary in _names(p):
        at = f"{path}.flow.{key}.{boundary}" if group == "flow" else f"{path}.{key}.{boundary}"
        if boundary == INTERFACE:
            _refuse(f"{at}: {INTERFACE!r} is the fluid–solid wall {TYPE} adds; it takes no data", at)
        if boundary not in sides:
            m3._check_name(plan, comp, boundary, at, "A boundary of this kind")
        mine = (group, boundary)
        if mine in owner:
            _refuse(f"{at}: {boundary!r} is also in {owner[mine]}; give each boundary one {group} condition", at)
        owner[mine] = key
        if group == "flow":
            flow3d._vector3(flow[key][boundary], at, key)
    if flow.get("body_force_density") is not None:
        flow3d._vector3(flow["body_force_density"], f"{path}.flow.body_force_density", "body_force_density")
    prescribed = p.get("prescribed_temperature") or {}
    convection = p.get("convection") or {}
    if not prescribed and not any(c["heat_transfer_coefficient"] > 0 for c in convection.values()):
        _refuse(f"{path}.prescribed_temperature: {TYPE} needs a prescribed temperature or a convection with a positive "
                "heat_transfer_coefficient (the inlet temperature, usually)", f"{path}.prescribed_temperature",
                "E-KEY-MISSING")
    for key in ("inward_heat_flux", "convection"):
        for boundary in p.get(key) or {}:
            if boundary in prescribed:
                _refuse(f"{path}.{key}.{boundary}: {boundary!r} has a prescribed temperature; a natural condition "
                        "cannot act on it", f"{path}.{key}.{boundary}")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        t3.source_keys(comp, plan.route, set(plan.regions), plan.complex, source, path)
    if plan.route == "extrude":
        c2._refuse_inlet_without_temperature(p, path, SIDE_NORMALS | {n: SIDE_NORMALS[t] for n, (t, _a, _b) in sides.items()})
    for tag in sorted(plan.tags - set(prescribed) - set(convection) - set(p.get("inward_heat_flux") or {})):
        where = f"{path}.prescribed_temperature.{tag}"
        part = [b for _group, _key, b in _names(p) if _group == "heat" and sides.get(b, ("",))[0] == tag]
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"boundary {tag} has no heat condition"
                           + (f" beside {', '.join(part)}: the rest of it is insulated" if part else ": it is insulated"))
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}} (it is steady)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- mesh and inputs

def tagged_mesh(doc, mesh, built):
    """``(mesh, {name: tag})``: ``mesh`` with each boundary name of the entry (flow and heat) as a face tag, as
    ``flow3d.tagged_mesh`` adds them. One name may carry flow and heat data; two names may not share a face."""
    name, p, path = flow3d._entry(doc)
    faces_of, tag_of, extra = {}, {}, {}
    for group, key, boundary in _names(p):
        if boundary in faces_of:
            continue
        at = f"{path}.flow.{key}.{boundary}" if group == "flow" else f"{path}.{key}.{boundary}"
        faces = _boundary_faces(doc, mesh, built, boundary)
        if not len(faces):
            _refuse("selects no mesh face", at, "E-SELECTION-UNKNOWN")
        faces_of[boundary] = (faces, at)
    seen = {}
    for boundary, (faces, at) in faces_of.items():
        for face in thermal3d_natural.face_keys(faces):
            if face in seen and seen[face] != boundary:
                _refuse(f"{at}: {boundary!r} shares mesh faces with {seen[face]!r}; give each face one name", at)
            seen[face] = boundary
    for boundary, (faces, _at) in faces_of.items():
        tagged = mesh.tagged_faces.get(boundary)
        if tagged is not None and thermal3d_natural.face_keys(tagged) == thermal3d_natural.face_keys(faces):
            tag_of[boundary] = boundary
        else:
            tag_of[boundary] = f"selection:{boundary}"
            extra[tag_of[boundary]] = faces
    if extra:
        mesh = copy.copy(mesh)
        mesh.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
        mesh.boundary = {tag: np.unique(f) for tag, f in mesh.tagged_faces.items()}
    return mesh, tag_of


def split_fluid_corners(mesh, fluid_regions, prescribed_tags):
    """``(mesh, count)``: each fluid tetrahedron whose four vertices all carry a prescribed velocity (a node of a
    ``prescribed_tags`` face or of the fluid–solid interface) split at its centroid into four, on the parent mesh,
    as ``flow3d.split_corner_tetrahedra`` splits it on the flow's own mesh."""
    from galerkin.mesh3d import Mesh3D
    regions = np.asarray(mesh.regions)
    fluid = np.isin(regions, [mesh.region_names.index(r) for r in fluid_regions])
    tets = np.asarray(mesh.tets, dtype=int)
    held = np.zeros(len(mesh.nodes), dtype=bool)
    for tag in prescribed_tags:
        held[np.asarray(mesh.tagged_faces[tag], dtype=int).ravel()] = True
    in_fluid = np.zeros(len(mesh.nodes), dtype=bool)
    in_fluid[tets[fluid].ravel()] = True
    in_solid = np.zeros(len(mesh.nodes), dtype=bool)
    in_solid[tets[~fluid].ravel()] = True
    held |= in_fluid & in_solid
    corner = np.flatnonzero(fluid & held[tets].all(axis=1))
    if not len(corner):
        return mesh, 0
    nodes = np.asarray(mesh.nodes, dtype=float)
    keep = np.ones(len(tets), dtype=bool)
    keep[corner] = False
    added_nodes, added_tets, added_regions = [], [], []
    for k, i in enumerate(corner.tolist()):
        t = tets[i]
        centre = len(nodes) + k
        added_nodes.append(nodes[t].sum(axis=0) / 4.0)
        for j in range(4):
            new = t.copy()
            new[j] = centre
            added_tets.append(new)
        added_regions += [regions[i]] * 4
    split = Mesh3D(np.concatenate([nodes, np.array(added_nodes)]),
                   np.concatenate([tets[keep], np.array(added_tets, dtype=int)]),
                   regions=np.concatenate([regions[keep], np.array(added_regions, dtype=regions.dtype)]),
                   region_names=list(mesh.region_names),
                   tagged_faces={k: np.array(v, copy=True) for k, v in mesh.tagged_faces.items()},
                   interior_faces={k: np.array(v, copy=True) for k, v in mesh.interior_faces.items()})
    return split, int(len(corner))


@dataclass
class Prepared:
    mesh: object
    route: str
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    quadratic: object
    flow_model: str
    flow_kwargs: dict
    corner_points_taken_from: dict
    heat_kwargs: dict
    tag_of: dict
    split: int
    mesh_seconds: float
    #: the engine's ``prescribed_temperature`` (``conjugate_common.entering_temperatures``)
    held_temperatures: dict
    #: ``flow3d.requested_flow`` of the prescribed velocities, by face tag
    requested_flow: dict
    #: the velocities of the fluid's borders as written, by face tag
    velocities: dict


def prepare(doc, kept=None) -> Prepared:
    """Everything the two solves read, from a validated document: its mesh is built here, or ``kept`` is the
    ``(mesh, route, built)`` of a mesh built before (``thermal3d._accept``)."""
    from galerkin import QuadraticMesh3D
    from galerkin.conjugate_heat3d import region_submesh_3d
    from .conjugate_common import entering_temperatures
    from .geometry_document import GeometryError
    name, p, path = flow3d._entry(doc)
    t0 = time.perf_counter()
    if kept is None:
        try:
            mesh, route, built = t3.build(doc)
        except GeometryError as exc:
            raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    else:
        mesh, route, built = kept
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    tagged, tag_of = tagged_mesh(doc, mesh, built)
    region_materials = t3._region_materials(doc, mesh)
    fluids = c2.fluid_materials(doc)
    fluid_regions = [r for r in tagged.region_names if region_materials[r] in fluids]
    flow = p["flow"]
    # every exterior face has one tag, so a tag no flow key names is a wall at rest
    outlets = {tag_of[b] for b in flow.get("traction") or {}}
    named = outlets | {tag_of[b] for b in flow["prescribed_velocity"]}
    solve_mesh, split = split_fluid_corners(tagged, fluid_regions, [t for t in tagged.tagged_faces if t not in outlets])
    fluid_mesh = region_submesh_3d(solve_mesh, fluid_regions, INTERFACE)
    for key in flow3d.BOUNDARY_KEYS:
        for b in flow.get(key) or {}:
            if tag_of[b] not in fluid_mesh.tagged_faces:
                at = f"{path}.flow.{key}.{b}"
                _refuse(f"{at}: {b!r} has no face on the fluid's border (it borders solids only); flow data go on "
                        "boundaries of the fluid", at, "E-SELECTION-UNKNOWN")
    walls = sorted(set(fluid_mesh.tagged_faces) - named - {INTERFACE})
    c2.note_default_walls(doc, path, [t.removeprefix("selection:") for t in walls], "[0, 0, 0]")
    velocities = c2.slowest_first({tag_of[b]: tuple(float(c) for c in v) for b, v in flow["prescribed_velocity"].items()})
    requested = flow3d.requested_flow(fluid_mesh, velocities)
    c2.refuse_no_outlet(path, flow.get("traction"), list(requested.values()))
    quadratic = QuadraticMesh3D(fluid_mesh)
    flow3d.check_size(fluid_mesh, quadratic)
    order = int(p.get("element_order", 2))
    unknowns = len(solve_mesh.nodes) if order == 1 else int(QuadraticMesh3D(solve_mesh).num_nodes)
    if unknowns > MAXIMUM_TEMPERATURE_UNKNOWNS:
        _refuse(f"mesh.element_size: {unknowns:,} temperature unknowns (element_order {order}); the direct solve's "
                f"limit is {MAXIMUM_TEMPERATURE_UNKNOWNS:,}. Use a larger mesh.element_size or element_order 1.",
                "mesh.element_size", "E-MESH-COUNT")
    materials = doc.si["materials"]
    still = {tag: (0.0, 0.0, 0.0) for tag in (INTERFACE, *walls)}
    prescribed, taken, _corrected = flow3d.boundary_values(quadratic, still | velocities)
    traction = {tag_of[b]: tuple(float(c) for c in v) for b, v in (flow.get("traction") or {}).items()}
    body = flow.get("body_force_density")
    flow_kwargs = {"dynamic_viscosity": {r: float(materials[region_materials[r]]["dynamic_viscosity"])
                                         for r in fluid_mesh.region_names},
                   "prescribed_velocity": prescribed, "traction": traction or None,
                   "body_force_density": None if body is None else tuple(float(c) for c in body)}
    model = flow.get("model", FLOW_MODELS[0])
    if model == FLOW_MODELS[0]:
        flow_kwargs["mass_density"] = {r: float(materials[region_materials[r]]["mass_density"])
                                       for r in fluid_mesh.region_names}
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = t3.source_density(doc, solve_mesh, built, source, path)
    elif source is not None:
        source = float(source)
    heat_kwargs = {
        "thermal_conductivity": {r: float(materials[m]["thermal_conductivity"]) for r, m in region_materials.items()},
        "volumetric_heat_capacity": {r: (float(materials[m]["volumetric_heat_capacity"]) if r in fluid_regions else 0.0)
                                     for r, m in region_materials.items()},
        "prescribed_temperature": {tag_of[b]: float(v) for b, v in (p.get("prescribed_temperature") or {}).items()},
        "heat_source_density": source,
        "inward_heat_flux": {tag_of[b]: float(v) for b, v in (p.get("inward_heat_flux") or {}).items()} or None,
        "convection": {tag_of[b]: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                       for b, c in (p.get("convection") or {}).items()} or None,
        "element_order": order, "stabilization": p.get("stabilization", "supg")}
    held = entering_temperatures(solve_mesh, heat_kwargs["prescribed_temperature"], {*requested, *outlets}, order,
                                 fluid_regions, 3)
    return Prepared(solve_mesh, route, region_materials, fluid_regions, fluid_mesh, quadratic, model, flow_kwargs,
                    taken, heat_kwargs, tag_of, split, time.perf_counter() - t0, held, requested, still | velocities)


def _prepared(doc) -> Prepared:
    """``prepare(doc)``; in a sweep the last one again for a document of the same text, with the same notes."""
    from . import mesh_file
    if mesh_file.is_file(doc.component):               # the text does not hold the file's bytes
        return prepare(doc)
    at = len(doc.diagnostics)

    def build():
        made = prepare(doc)
        return made, tuple(doc.diagnostics[at:])
    resolution = doc._resolution
    reads = (TYPE, doc.canonical_json(), sorted(resolution.coupled_inputs), sorted(resolution.left_out_materials))
    made, told = _solve_store.once("conjugate heat mesh", reads, build)
    if len(doc.diagnostics) == at:                     # a kept one: its notes belong to this document too
        doc.diagnostics.extend(told)
    # its solve writes the coupled source into ``heat_kwargs``: a copy for each user
    return dataclasses.replace(made, flow_kwargs=dict(made.flow_kwargs), heat_kwargs=dict(made.heat_kwargs))


def _flow_solver(model):
    if model == FLOW_MODELS[0]:
        from galerkin.navier_stokes3d import solve_navier_stokes_3d
        return solve_navier_stokes_3d
    from galerkin.stokes3d import solve_stokes_3d
    return solve_stokes_3d


def solve_flow(model, quadratic, kwargs):
    """The flow of ``model`` on the fluid's mesh; in a sweep the last one again when all that the solver is given is the
    same, with the settings it fills in itself."""
    solver = _flow_solver(model)
    filled = {p.name: p.default for p in inspect.signature(solver).parameters.values() if p.default is not p.empty}

    def solve():
        _solve_store.release()                        # the matrix of the heat holds the velocity
        return solver(quadratic, **kwargs)
    return _solve_store.once("flow", (model, quadratic, kwargs, filled), solve)


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    return _solve(doc, _prepared(doc), verbose)


def _accepted(document, mesh, name):
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    if doc.sole_physics()[1].get("type") != TYPE:
        raise DocumentError(f"{name} takes a {TYPE} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    return doc, t3._accept(doc, mesh)


def solve_conjugate_heat3d(document, mesh, verbose=True):
    """Solve a ``thermal.conjugate3d`` document on an existing mesh (``build_thermal3d_mesh``'s result for the
    document, or its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result on that mesh."""
    doc, kept = _accepted(document, mesh, "solve_conjugate_heat3d")
    prep = prepare(doc, kept)
    prep.mesh_seconds = 0.0
    return _solve(doc, prep, verbose)


def check_conjugate_heat3d(document, mesh) -> None:
    """Refuse a ``thermal.conjugate3d`` document on a mesh as ``run`` refuses it before the solves (the boundary
    names, the flow's corner and size bounds, the temperature unknowns). Nothing is solved."""
    doc, kept = _accepted(document, mesh, "check_conjugate_heat3d")
    prepare(doc, kept)


def _solve(doc, prep, verbose):
    result = _solve_heat(doc, prep, *_solve_flow(doc, prep))
    _tell(result, verbose)
    return result


def _solve_flow(doc, prep):
    """``(flow, seconds)``: it does not depend on the temperature."""
    _name, _p, path = flow3d._entry(doc)
    from galerkin.navier_stokes import NavierStokesConvergenceError
    start = time.perf_counter()
    try:
        authored = {b: tuple(float(c) for c in v) for b, v in _p["flow"]["prescribed_velocity"].items()}
        with flow3d.cells_across_noted(doc, flow3d.dry_inlets(prep.quadratic, authored,
                                                              prep.flow_kwargs["prescribed_velocity"], prep.tag_of)):
            flow = flow3d.solve_noting_pressure(doc, path, solve_flow, prep.flow_model, prep.quadratic, prep.flow_kwargs)
    except NavierStokesConvergenceError as exc:
        fluid = flow3d.fluid_of(doc, {r: prep.region_materials[r] for r in prep.fluid_regions})
        c2.flow2d.convergence_refusal(exc, path, added=c2.flow2d.added_words(
            lambda: flow3d.prescribed_duct_flow(prep.fluid_mesh, prep.velocities, fluid)))
    except ValueError as exc:
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    return flow, time.perf_counter() - start


def _solve_heat(doc, prep, flow, flow_seconds):
    """The result of the heat solve in ``flow``, without its warnings and its log (``_tell``)."""
    _name, _p, path = flow3d._entry(doc)
    from galerkin.conjugate_heat3d import ConjugateHeat3DResolutionWarning, solve_conjugate_heat_3d
    from .conjugate_common import solve_heat
    start = time.perf_counter()
    try:
        heat, outside = solve_heat(solve_conjugate_heat_3d, ConjugateHeat3DResolutionWarning, prep.mesh,
                                   prescribed_velocity=flow,
                                   **{**prep.heat_kwargs, "prescribed_temperature": prep.held_temperatures})
    except ValueError as exc:
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    return Conjugate3DRunResult(doc, prep, flow, heat, {"mesh": prep.mesh_seconds, "flow": flow_seconds,
                                                        "solve": flow_seconds + time.perf_counter() - start}, [],
                                temperature_outside_data=outside)


def _tell(result, verbose):
    """The warnings and the log of a finished run."""
    doc = result.doc
    from . import heat_contact
    heat_contact.among_solids(doc, result.prepared.mesh, result.prepared.heat_kwargs, result.heat, result.prepared.fluid_regions)
    result.add_warnings()
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.result_lines()]
    result.log = log_lines_03(doc, printed)
    if verbose:
        flow3d.print_run(doc, printed)


# ----------------------------------------------------------------------------- post-processing

def _p2_triangle(bary):
    l1, l2, l3 = bary.T
    return np.stack([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1), 4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1],
                    axis=1)                                          # (Q, 6): vertices, then edges 01, 12, 20


def _face_owner(tets):
    """``{sorted face: tetrahedron}`` of the faces that only one tetrahedron holds."""
    from collections import Counter
    local = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
    count, owner = Counter(), {}
    for k, t in enumerate(np.asarray(tets, dtype=int).tolist()):
        for f in local:
            key = tuple(sorted(t[i] for i in f))
            count[key] += 1
            owner[key] = k
    return {key: owner[key] for key, c in count.items() if c == 1}


def _face_values(values_at_vertices, values_at_mid, faces, mid_index, order):
    """(F, Q[, c]) a P1 or P2 field at the face quadrature points; ``mid_index(a, b)`` the midpoint dof row."""
    a, b, c = faces[:, 0], faces[:, 1], faces[:, 2]
    if order == 1:
        stacked = np.stack([values_at_vertices[a], values_at_vertices[b], values_at_vertices[c]], axis=1)
        return np.einsum("qi,fi...->fq...", _FACE_BARY, stacked)
    mids = [values_at_mid[[mid_index(x, y) for x, y in zip(u.tolist(), v.tolist())]] for u, v in ((a, b), (b, c), (c, a))]
    stacked = np.stack([values_at_vertices[a], values_at_vertices[b], values_at_vertices[c], *mids], axis=1)
    return np.einsum("qi,fi...->fq...", _p2_triangle(_FACE_BARY), stacked)


def _oriented(nodes, faces, owner_tets, tets):
    """The faces wound so that the right-hand normal points out of their tetrahedron; and the (F, 3) normals with
    |n| = 2 area."""
    faces = faces.copy()
    for i, (f, k) in enumerate(zip(faces.tolist(), owner_tets.tolist())):
        other = [v for v in tets[k].tolist() if v not in f][0]
        n = np.cross(nodes[f[1]] - nodes[f[0]], nodes[f[2]] - nodes[f[0]])
        if np.dot(n, nodes[other] - nodes[f[0]]) > 0:
            faces[i, 1], faces[i, 2] = f[2], f[1]
    normals = np.cross(nodes[faces[:, 1]] - nodes[faces[:, 0]], nodes[faces[:, 2]] - nodes[faces[:, 0]])
    return faces, normals


def flow_boundary_values(flow, rho_c_by_region):
    """Per face tag of the fluid mesh: outward flow, inflow part int max(0, -u.n), outflow part, area, mean
    pressure and int rho_c u.n (W/K)."""
    linear = flow.mesh.linear_mesh if hasattr(flow.mesh, "linear_mesh") else flow.mesh
    nodes = np.asarray(linear.nodes, dtype=float)
    n = len(nodes)
    tets = np.asarray(linear.tets, dtype=int)
    owner = _face_owner(tets)
    velocity = np.asarray(flow.velocity, dtype=float)
    edge_index = {(min(a, b), max(a, b)): k for k, (a, b) in enumerate(np.asarray(flow.edges, dtype=int).tolist())}
    pressure = np.asarray(flow.pressure, dtype=float)
    regions = np.asarray(linear.regions)
    out = {}
    for tag, faces in linear.tagged_faces.items():
        faces = np.asarray(faces, dtype=int).reshape(-1, 3)
        keys = [tuple(sorted(f)) for f in faces.tolist()]
        if not faces.size or any(k not in owner for k in keys):
            continue
        k_tet = np.array([owner[k] for k in keys])
        faces, normals = _oriented(nodes, faces, k_tet, tets)
        u = _face_values(velocity[:n], velocity[n:], faces, lambda a, b: edge_index[(min(a, b), max(a, b))], 2)
        un = 0.5 * np.einsum("fqc,fc->fq", u, normals)                             # times the face area
        area = 0.5 * np.linalg.norm(normals, axis=1)
        p_face = pressure[faces].mean(axis=1)
        rho_c = np.array([rho_c_by_region[linear.region_names[int(r)]] for r in regions[k_tet]])
        out[tag] = {"flow": float(np.einsum("q,fq->", _FACE_WEIGHTS, un)),
                    "inflow": float(np.einsum("q,fq->", _FACE_WEIGHTS, np.maximum(0, -un))),
                    "outflow": float(np.einsum("q,fq->", _FACE_WEIGHTS, np.maximum(0, un))),
                    "area": float(area.sum()), "mean_pressure": float(np.sum(area * p_face) / area.sum()),
                    "rho_c_flow": float(np.einsum("f,q,fq->", rho_c, _FACE_WEIGHTS, un))}
    return out


# ----------------------------------------------------------------------------- results

@dataclass
class Conjugate3DRunResult(c2.ConjugateRunResult):
    """A thermal.conjugate3d result in SI; heat rates in W. ``flow`` is galerkin's 3D flow result on the fluid
    sub-mesh, ``heat`` its ConjugateHeat3DResult on the (split, tagged) mesh."""

    physics_type = TYPE
    flow_rate_unit = "m^3/s"
    heat_rate_unit = "W"
    dimension = 3
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def _rate(self, name):
        return getattr(self.heat, name.replace("_per_depth", ""))

    @c2.flow2d.duct_kept
    def duct_flow(self):
        """As in 2D, of one fluid in one straight round or rectangular duct (``straight_duct3d.find``; its walls the interface and
        the borders at rest), at the mean speed of the solved flow; else None."""
        prep = self.prepared
        fluid = flow3d.fluid_of(self.doc, {r: prep.region_materials[r] for r in prep.fluid_regions})
        duct = fluid and straight_duct3d.find(prep.fluid_mesh, prep.velocities)
        return None if not duct else straight_duct3d.flow_values(
            duct, duct.mean_speed(len(prep.fluid_mesh.nodes), self.flow.edges, np.asarray(self.flow.velocity, dtype=float)), *fluid)

    def boundary_flows(self) -> dict:
        flows = flow_boundary_values(self.flow, self.rho_c)
        for tag, v in flows.items():
            v["enthalpy_flow"] = float(self.heat.outward_enthalpy_flow.get(tag, 0.0))
        for tag, written in self.freed_inlets().items():
            if tag in flows:
                flows[tag]["entering_deviation"] = self._entering_deviation(tag, written)
        return flows

    def _entering_deviation(self, tag, written) -> float:
        """The sum over the faces of ``tag`` of |int rho_c (T - written) u.n|, W."""
        linear, flow, order = self.prepared.fluid_mesh, self.flow, self.heat.element_order
        nodes, tets = np.asarray(linear.nodes, dtype=float), np.asarray(linear.tets, dtype=int)
        n, owner = len(nodes), _face_owner(tets)
        faces = np.asarray(linear.tagged_faces[tag], dtype=int)
        k_tet = np.array([owner[f] for f in map(tuple, np.sort(faces, axis=1).tolist())])
        faces, normals = _oriented(nodes, faces, k_tet, tets)

        def midpoints(edges):
            index = {tuple(sorted(e)): k for k, e in enumerate(np.asarray(edges, dtype=int).tolist())}
            return lambda a, b: index[(min(a, b), max(a, b))]
        velocity, T = np.asarray(flow.velocity, dtype=float), np.asarray(self.heat.temperature, dtype=float)
        un = 0.5 * np.einsum("fqc,fc->fq", _face_values(velocity[:n], velocity[n:], faces, midpoints(flow.edges), 2), normals)
        m = len(self.mesh.nodes)
        Tq = _face_values(T[:m], T[m:], self.flow_node_map()[faces], midpoints(self.heat.edges) if order == 2 else None, order)
        rho_c = np.array([self.rho_c[linear.region_names[int(r)]] for r in np.asarray(linear.regions)[k_tet]])
        return float(np.abs(np.einsum("f,q,fq,fq->f", rho_c, _FACE_WEIGHTS, un, Tq - written)).sum())

    def mixing_cups(self) -> tuple:
        """(inlet, outlet) mixing-cup temperatures over every exterior face of the fluid mesh, point by point, as
        ``conjugate_heat2d.exterior_mixing_cups``."""
        from galerkin import QuadraticMesh3D
        from scipy.spatial import cKDTree
        linear = self.flow.mesh.linear_mesh if hasattr(self.flow.mesh, "linear_mesh") else self.flow.mesh
        nodes = np.asarray(linear.nodes, dtype=float)
        n = len(nodes)
        tets = np.asarray(linear.tets, dtype=int)
        owner = _face_owner(tets)
        if not owner:
            return None, None, None
        faces = np.array(list(owner.keys()), dtype=int)
        faces, normals = _oriented(nodes, faces, np.array(list(owner.values())), tets)
        velocity = np.asarray(self.flow.velocity, dtype=float)
        edge_index = {(min(a, b), max(a, b)): k for k, (a, b) in enumerate(np.asarray(self.flow.edges, dtype=int).tolist())}
        u = _face_values(velocity[:n], velocity[n:], faces, lambda a, b: edge_index[(min(a, b), max(a, b))], 2)
        un = 0.5 * np.einsum("fqc,fc->fq", u, normals)
        regions = np.asarray(linear.regions)
        rho_c = np.array([self.rho_c[linear.region_names[int(r)]] for r in regions[np.array(list(owner.values()))]])
        # owner order and the oriented faces keep the same rows
        parent = cKDTree(np.asarray(self.mesh.nodes, dtype=float)).query(nodes)[1]
        T = np.asarray(self.heat.temperature, dtype=float)
        pf = parent[faces]
        if self.heat.element_order == 1:
            at = T[pf] @ _FACE_BARY.T
        else:
            at = T[np.asarray(QuadraticMesh3D(self.mesh).lift_faces(pf), dtype=int)] @ _p2_triangle(_FACE_BARY).T
        keys = list(owner.keys())                      # the written value on faces of a held boundary (2D's rule)
        for tag, value in self.prepared.heat_kwargs["prescribed_temperature"].items():
            held = {tuple(sorted(f)) for f in np.asarray(linear.tagged_faces.get(tag, ()), dtype=int).reshape(-1, 3).tolist()}
            rows = [k for k, key in enumerate(keys) if key in held]
            if rows:
                at[rows] = float(value)
        out = []
        for part in (np.maximum(0, -un), np.maximum(0, un)):
            c = float(np.einsum("f,q,fq->", rho_c, _FACE_WEIGHTS, part))
            out.append(float(np.einsum("f,q,fq,fq->", rho_c, _FACE_WEIGHTS, part, at)) / c if c > 0 else None)
        return (*out, c2._entering_range(-un, at))

    def corner_pressures(self) -> dict:
        from .corner_pressure import corners_3d
        prep = self.prepared
        return corners_3d(prep.fluid_mesh, prep.velocities, prep.flow_kwargs["dynamic_viscosity"],
                          prep.flow_kwargs.get("mass_density"))

    def named_flows(self, flows) -> dict:
        """The names with a flow condition and no prescribed temperature, each as a whole (by its faces)."""
        prescribed = set(self.prepared.heat_kwargs["prescribed_temperature"])
        return {t: flows[t] for t in self.flow_tags() if t in flows and t not in prescribed}

    def prescribed_flow(self, flows=None) -> dict:
        """``{boundary name: {"requested", "actual"}}``, outward m^3/s, of each name whose prescribed velocity has a net
        flow."""
        flows, names = flows or self.boundary_flows(), {t: b for b, t in self.prepared.tag_of.items()}
        return {names[t]: {"requested": v, "actual": float(flows[t]["flow"])}
                for t, v in self.prepared.requested_flow.items()}

    def flow_node_map(self) -> np.ndarray:
        from scipy.spatial import cKDTree
        return cKDTree(np.asarray(self.mesh.nodes, dtype=float)).query(np.asarray(self.flow.mesh.nodes)[
            :len(self.prepared.fluid_mesh.nodes)])[1]

    def region_temperatures(self) -> dict:
        from galerkin import QuadraticMesh3D
        order = self.heat.element_order
        T = np.asarray(self.heat.temperature, dtype=float)
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        tets = np.asarray(self.mesh.tets, dtype=int)
        a, b, c, d = (nodes[tets[:, k]] for k in range(4))
        volume = np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))) / 6.0
        cells = tets if order == 1 else np.asarray(QuadraticMesh3D(self.mesh).tets, dtype=int)
        cell_mean = (T[cells].mean(axis=1) if order == 1
                     else -T[cells[:, :4]].sum(axis=1) / 20.0 + T[cells[:, 4:]].sum(axis=1) / 5.0)
        out = {}
        regions = np.asarray(self.mesh.regions)
        for i, r in enumerate(self.mesh.region_names):
            mask = regions == i
            dofs = np.unique(cells[mask])
            out[r] = {"minimum": float(T[dofs].min()), "maximum": float(T[dofs].max()),
                      "mean": float(np.sum(volume[mask] * cell_mean[mask]) / volume[mask].sum())}
        return out

    def heat_by_tag(self, reaction=None) -> dict:
        """Per heat boundary name: the heat entering the body through it (W)."""
        from galerkin import QuadraticMesh3D
        from .conjugate_common import held_only
        hk = self.prepared.heat_kwargs
        names = {t: b for b, t in self.prepared.tag_of.items()}
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        order = self.heat.element_order
        T = np.asarray(self.heat.temperature, dtype=float)
        n = len(nodes)
        mid = None
        if order == 2:
            edges = np.asarray(self.heat.edges, dtype=int)
            index = {(min(a, b), max(a, b)): n + k for k, (a, b) in enumerate(edges.tolist())}
            mid = lambda a, b: index[(min(a, b), max(a, b))] - n            # noqa: E731
        out = {}
        for tag, q_in in (hk["inward_heat_flux"] or {}).items():
            f = np.asarray(self.mesh.tagged_faces[tag], dtype=int)
            area = 0.5 * np.linalg.norm(np.cross(nodes[f[:, 1]] - nodes[f[:, 0]], nodes[f[:, 2]] - nodes[f[:, 0]]), axis=1)
            out[names.get(tag, tag)] = float(q_in * area.sum())
        for tag, (h, ambient) in (hk["convection"] or {}).items():
            f = np.asarray(self.mesh.tagged_faces[tag], dtype=int)
            area = 0.5 * np.linalg.norm(np.cross(nodes[f[:, 1]] - nodes[f[:, 0]], nodes[f[:, 2]] - nodes[f[:, 0]]), axis=1)
            Tq = _face_values(T[:n], T[n:], f, mid, order)
            out[names.get(tag, tag)] = float(h * np.einsum("f,q,fq->", area, _FACE_WEIGHTS, ambient - Tq))
        reaction = np.asarray(self.heat.reaction_heat_rate if reaction is None else reaction, dtype=float)
        quad = QuadraticMesh3D(self.mesh) if order == 2 else None
        faces, sizes = {}, {}
        for tag in hk["prescribed_temperature"]:
            f = np.asarray(self.mesh.tagged_faces[tag], dtype=int)
            name = names.get(tag, tag)
            faces[name] = np.asarray(quad.lift_faces(f) if order == 2 else f)
            faces[name], sizes[name] = held_only(faces[name], shared_nodes.measures(nodes, f), tag,
                                                 self.prepared.held_temperatures)
            out[name] = float(reaction[np.unique(faces[name])].sum())
        out.update(shared_nodes.divided(faces, sizes, reaction))        # a dof of two names is divided between them
        return out

    def energy_balance(self, flows=None) -> dict:
        h = self.heat
        flows = self.boundary_flows() if flows is None else flows
        source = float(np.sum(h.generated_heat_rate))
        conductive = float(np.sum(h.reaction_heat_rate))
        if h.outward_prescribed_heat_rate is not None:
            conductive -= float(np.sum(h.outward_prescribed_heat_rate))
        if h.outward_convective_heat_rate is not None:
            conductive -= float(np.sum(h.outward_convective_heat_rate))
        enthalpy = float(h.exterior_enthalpy_outflow)
        from .conjugate_common import energy_rounding_floor
        floor = energy_rounding_floor(flows, self.rho_c, self.prepared.fluid_regions, h.temperature, INTERFACE)
        scale = max(abs(source), abs(conductive), abs(enthalpy), floor, np.finfo(float).tiny)
        advective = float(np.sum(h.advective_heat_rate))
        identity = abs(source + conductive - advective) / max(abs(source) + abs(conductive) + abs(advective),
                                                              np.finfo(float).tiny)
        split = abs(advective - enthalpy - h.velocity_divergence_heat_rate - h.interior_jump_heat_rate) / max(
            abs(advective) + abs(enthalpy), np.finfo(float).tiny)
        return {"source": source, "conductive_in": conductive, "enthalpy_outflow": enthalpy,
                "relative_energy_balance": abs(source + conductive - enthalpy) / scale, "rounding_floor": floor,
                "velocity_divergence": float(h.velocity_divergence_heat_rate),
                "interior_jump": float(h.interior_jump_heat_rate),
                "heat_rate_identity": identity, "advective_identity": split}

    def result_lines(self) -> list:
        flows = self.boundary_flows()
        balance = self.energy_balance(flows)
        temps = self.region_temperatures()
        return [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.tets)} tetrahedra ({self.prepared.split} corner "
                f"tetrahedra split); flow on {', '.join(self.prepared.fluid_regions)} ({self.prepared.flow_model}); "
                f"temperature P{self.heat.element_order}, {self.heat.stabilization}",
                "temperature: " + "; ".join(f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K (mean {v['mean']:.6g})"
                                            for r, v in temps.items()),
                f"energy: source {balance['source']:.6g} W, conductive in {balance['conductive_in']:.6g} W, enthalpy "
                f"out {balance['enthalpy_outflow']:.6g} W (relative balance {balance['relative_energy_balance']:.3g})",
                f"pressure drop {self.pressure_drop(flows):.6g} Pa; largest cell Peclet number "
                f"{float(np.max(self.heat.peclet_number)):.4g}",
                *c2.flow2d.duct_line(self.duct_flow(), self)]

    def arrays(self) -> dict:
        h = self.heat
        fl = self.prepared.fluid_mesh
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "temperature": np.asarray(h.temperature, dtype=float),
               "heat_flux": np.asarray(h.heat_flux, dtype=float),
               "cell_peclet_number": np.asarray(h.peclet_number, dtype=float),
               "flow_tetrahedra": np.asarray(fl.tets, dtype=np.int64),
               "flow_node_to_node": np.asarray(self.flow_node_map(), dtype=np.int64),
               "flow_edges": np.asarray(self.flow.edges, dtype=np.int64),
               "velocity": np.asarray(self.flow.velocity, dtype=float),
               "pressure": np.asarray(self.flow.pressure, dtype=float)}
        if h.element_order == 2:
            out["edges"] = np.asarray(h.edges, dtype=np.int64)
        return out

    def field_specs(self) -> dict:
        h = self.heat
        n, m = len(self.mesh.nodes), len(self.mesh.tets)
        fl = self.prepared.fluid_mesh
        fn, fm, fe = len(fl.nodes), len(fl.tets), len(self.flow.edges)
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 3],
                                      "components": ["x", "y", "z"]},
                 "tetrahedra": {"quantity": None, "location": "tetrahedron_connectivity", "shape": [m, 4]},
                 "tetrahedron_regions": {"quantity": None, "location": "tetrahedra", "shape": [m]},
                 "temperature": {"quantity": "temperature",
                                 "location": "nodes" if h.element_order == 1 else "p2_nodes_then_edge_midpoints",
                                 "shape": [len(h.temperature)]},
                 "heat_flux": {"quantity": "heat_flux", "location": "tetrahedron_centroids", "shape": [m, 3],
                               "components": ["x", "y", "z"]},
                 "cell_peclet_number": {"quantity": "cell_peclet_number", "location": "tetrahedron_centroids", "shape": [m]},
                 "flow_tetrahedra": {"quantity": None, "location": "flow_tetrahedron_connectivity", "shape": [fm, 4]},
                 "flow_node_to_node": {"quantity": None, "location": "flow_nodes", "shape": [fn]},
                 "flow_edges": {"quantity": None, "location": "flow_edge_connectivity", "shape": [fe, 2]},
                 "velocity": {"quantity": "velocity", "location": "flow_p2_nodes_then_edge_midpoints",
                              "shape": [fn + fe, 3], "components": ["x", "y", "z"]},
                 "pressure": {"quantity": "pressure", "location": "flow_nodes", "shape": [fn]}}
        if h.element_order == 2:
            specs["edges"] = {"quantity": None, "location": "edge_connectivity", "shape": [len(h.edges), 2]}
        return specs

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = flow3d._entry(doc)
        prep = self.prepared
        flows = self.boundary_flows()
        balance = self.energy_balance(flows)
        backflow = self.backflow(flows)
        names = {t: b for b, t in prep.tag_of.items()}
        shown = lambda t: names.get(t, t)                                    # noqa: E731
        pe = np.asarray(self.heat.peclet_number)
        regions = np.asarray(self.mesh.regions)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "route": prep.route, "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r],
                               "role": "fluid" if r in prep.fluid_regions else "solid",
                               "tetrahedra": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "tetrahedra": int(len(self.mesh.tets)),
                        "flow_nodes": int(len(prep.fluid_mesh.nodes)), "face_tags": sorted(self.mesh.tagged_faces)},
               "flow_model": prep.flow_model, "element_order": int(self.heat.element_order),
               "stabilization": self.heat.stabilization,
               "split_corner_tetrahedra": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "temperature_by_region": {r: {k: vo(v, "temperature") for k, v in t.items()}
                                         for r, t in self.region_temperatures().items()},
               "inward_heat_rate": {t: vo(v, "heat_rate") for t, v in self.heat_by_tag().items()},
               "outward_enthalpy_flow": {shown(t): vo(v["enthalpy_flow"], "heat_rate")
                                         for t, v in flows.items() if t != INTERFACE},
               "energy_balance": {"source": vo(balance["source"], "heat_rate"),
                                  "conductive_in": vo(balance["conductive_in"], "heat_rate"),
                                  "enthalpy_outflow": vo(balance["enthalpy_outflow"], "heat_rate"),
                                  "velocity_divergence": vo(balance["velocity_divergence"], "heat_rate"),
                                  "interior_jump": vo(balance["interior_jump"], "heat_rate"),
                                  "relative_energy_balance": balance["relative_energy_balance"],
                                  "rounding_floor": vo(balance["rounding_floor"], "heat_rate"),
                                  "heat_rate_identity": balance["heat_rate_identity"],
                                  "advective_identity": balance["advective_identity"]},
               "solid_to_fluid_heat_rate": {}, "solid_balance": {},
               "volumetric_flow_rate": {shown(t): vo(v["flow"], "volumetric_flow_rate")
                                        for t, v in flows.items() if t != INTERFACE},
               "prescribed_flow": c2.flow2d.flow_rate_values(self.prescribed_flow(flows), "volumetric_flow_rate"),
               "mean_pressure": {shown(t): vo(v["mean_pressure"], "pressure") for t, v in flows.items() if t != INTERFACE},
               "pressure_drop": vo(self.pressure_drop(flows), "pressure"),
               "mesh_dependent_mean_pressure": self.pressure_corner_values(flows),
               "mixing_cup_temperature": {},
               "backflow": {shown(t): {"inflow": vo(v["inflow"], "volumetric_flow_rate"), "share": v["share"]}
                            for t, v in backflow.items()},
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0,
               "maximum_cell_peclet_number_by_region": {r: float(pe[regions == i].max())
                                                        for i, r in enumerate(self.mesh.region_names)
                                                        if np.any(regions == i)},
               "duct_flow": self.duct_flow_summary()}
        for tag, v in flows.items():
            if tag != INTERFACE and v["flow"] > self.floor(flows) and v["rho_c_flow"] != 0:
                out["mixing_cup_temperature"][shown(tag)] = vo(v["enthalpy_flow"] / v["rho_c_flow"], "temperature")
        notes = {shown(t): "defined with the net flow (int rho_c T u.n / int rho_c u.n); fluid also enters here"
                 for t in backflow if shown(t) in out["mixing_cup_temperature"]}
        if notes:
            out["mixing_cup_temperature_note"] = notes
        from .conjugate_common import solid_balances
        for r, b in solid_balances(self.mesh, self.heat.temperature, self.heat.element_order, prep.heat_kwargs,
                                   prep.fluid_regions, 3).items():
            out["solid_to_fluid_heat_rate"][r] = vo(b["to_fluid"], "heat_rate")
            out["solid_balance"][r] = {"source": vo(b["source"], "heat_rate"),
                                       "exterior_intake": vo(b["exterior_intake"], "heat_rate"),
                                       "to_fluid": vo(b["to_fluid"], "heat_rate"),
                                       "to_other_solids": {o: vo(v, "heat_rate") for o, v in b["to_other_solids"].items()},
                                       "relative_balance": b["relative_balance"]}
        from .conjugate_common import (
            HEAT_TRANSFER_COEFFICIENT_DEFINITION,
            interface_readouts,
            interface_summary,
            interface_walls,
        )
        walls = interface_walls(self.mesh, self.heat.temperature, self.heat.element_order, prep.fluid_regions, 3)
        inlet, outlet, entering = self.mixing_cups()
        to_fluid = {r: v["value"] for r, v in out["solid_to_fluid_heat_rate"].items()}
        out["interface_by_solid"] = interface_summary(interface_readouts(walls, to_fluid, inlet, outlet, entering), 3, vo)
        out["heat_transfer_coefficient_definition"] = HEAT_TRANSFER_COEFFICIENT_DEFINITION
        out["temperature_beyond_given"] = {
            side: ({"judged": True, "given": vo(b["given"], "temperature"), "extreme": vo(b["extreme"], "temperature"),
                    "amount": vo(b["amount"], "temperature_difference"), "share_of_range": b["share"],
                    "warned": b["warned"],
                    "region": b["region"], "at": results_common.tagged_array(b["at"], "length")}
                   if b["judged"] else b) for side, b in self.beyond_given().items()}
        out["warnings"] = [d.code for d in self.warnings]
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def in_document_names(self, note):
        for b, tag in self.prepared.tag_of.items():
            if tag != b:
                path = note.path.removesuffix(tag) + b if note.path.endswith(f".{tag}") else note.path
                note = dataclasses.replace(note, path=path, message=note.message.replace(repr(tag), repr(b)))
        return note


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = flow3d._entry(doc)
    flow = p["flow"]
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, steady conjugate heat in 3D; flow first ({flow.get('model', FLOW_MODELS[0])} on "
            "the fluid regions, interface no-slip), then the temperature on every region (one way)\n"
            f"  prescribed velocity on {', '.join(flow['prescribed_velocity'])}; temperature "
            f"P{p.get('element_order', 2)}, stabilization {p.get('stabilization', 'supg')}; element_size "
            f"{c2.common.shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa), heat rates per boundary (W), energy balance, "
            "pressure drop, cell Peclet number")


class _Heated:
    """The entry with a heat source that comes in: its own mesh and solver inputs, made before the solve, and the part of
    the mesh that conducts the current, on which the source is given per tetrahedron."""

    triangle_regions = None

    def __init__(self, doc, conductors):
        from galerkin.conjugate_heat3d import region_submesh_3d
        self.doc = doc
        self.looped = False                 # whether an accepted loop solves the entry (``_coupling_start``)
        self.flow = None                    # and the flow of its first iteration, which every other one takes
        self.sends_force, self.force = False, None          # whether that flow's force on the solids goes out, and the force
        self.prepared = _prepared(doc)
        whole, table = self.prepared.mesh, self.prepared.region_materials
        kept = [r for r in whole.region_names if table[r] in conductors]
        self.mesh = region_submesh_3d(whole, kept, INTERFACE)
        #: the tetrahedra of the whole mesh that ``mesh`` holds, in its order
        self.chosen = np.flatnonzero(np.isin(np.asarray(whole.regions), [list(whole.region_names).index(r) for r in kept]))
        self.solid_regions = tuple(self.mesh.region_names)
        self.element_regions = np.asarray(self.mesh.region_names, dtype=object)[np.asarray(self.mesh.regions)]


def _coupling_prepare(doc, name):
    from types import SimpleNamespace
    view = doc.views[name]
    sends_force = fluid_load3d.sends(doc, name)
    if SOURCE not in view._resolution.coupled_inputs:
        return SimpleNamespace(view=view, mesh=None, triangle_regions=None, sends_force=sends_force, force=None)      # nothing comes in
    (source,) = {c["from"].partition(".")[0] for c in doc.data["couplings"].values() if c["to"] == f"{name}.{SOURCE}"}
    left = doc.views[source]._resolution.left_out_materials
    copied = view.copy()
    copied.validate()
    state = _Heated(copied, set(view.si["materials"]) - left)
    state.sends_force = sends_force
    return state


def _coupling_solve(state, inputs, verbose):
    """The view's solve, as a single run does it, with the source of each conducting tetrahedron when one comes in and none
    elsewhere. The ``temperature`` output is the node temperature (K) on the solid part of the mesh: the vertices, and
    beside them the edge midpoints of a P2 temperature, which a structure of ten-node cells takes."""
    from galerkin.coupling import Field
    if SOURCE in inputs:
        density = np.zeros(len(state.prepared.mesh.tets))
        density[state.chosen] = np.asarray(inputs[SOURCE].values, dtype=float)
        state.prepared.heat_kwargs[SOURCE] = density
        if state.looped:                    # told once, when the loop has converged (``_coupling_settled``)
            if state.flow is None:
                state.flow = _solve_flow(state.doc, state.prepared)
            result = _solve_heat(state.doc, state.prepared, *state.flow)
        else:
            result = _solve(state.doc, state.prepared, verbose)
    else:
        result = run(state.view, verbose)
    part, chosen, kept = _solids(result)
    if SOURCE in inputs and result.heat.element_order == 1 and not state.looped:
        _flag_source(result, part, chosen, kept)
    if result.heat.element_order == 2:
        from .coupled_structure_p2 import quadratic_temperature
        outputs = {"temperature": quadratic_temperature(result, part, kept)}
    else:
        outputs = {"temperature": Field(part, np.asarray(result.heat.temperature, dtype=float)[kept], location="node",
                                        unit="K", name="temperature")}
    if state.sends_force:
        if state.force is None:             # that of the flow, which a loop solves once
            state.force = fluid_load3d.field(result, part, kept, INTERFACE)
        outputs[fluid_load3d.PORT] = state.force
    return result, outputs


def _solids(result):
    """``(part, chosen, kept)`` of a result: the solid part of its mesh, its tetrahedra (a mask) and its nodes there."""
    from galerkin.conjugate_heat3d import region_submesh_3d
    mesh, fluids = result.mesh, result.prepared.fluid_regions
    solids = [r for r in mesh.region_names if r not in fluids]
    part = region_submesh_3d(mesh, solids, INTERFACE)
    chosen = np.isin(np.asarray(mesh.regions), [list(mesh.region_names).index(r) for r in solids])
    return part, chosen, np.unique(np.asarray(mesh.tets)[chosen])       # the part keeps the nodes in this order


def _coupling_start(state):
    """No start of its own: in a loop the heat takes the source of the current solved before it."""
    state.looped = True
    return {}


def _coupling_settled(result, _feeding, _history, _tolerance, _relaxation):
    """What a run of its own tells, of the last heat solve of a converged loop."""
    _tell(result, False)
    if result.heat.element_order == 1:
        _flag_source(result, *_solids(result))


def _flag_source(result, part, chosen, kept) -> None:
    """``W-SOURCE-RESOLUTION`` of linear elements in the solids, as ``thermal.steady3d`` checks a coupled source. The fluid is
    left out, and the edges on the faces between the two with it; quadratic elements bend by themselves."""
    from . import edge_curvature
    hk = result.prepared.heat_kwargs
    arguments = {"thermal_conductivity": {r: hk["thermal_conductivity"][r] for r in part.region_names},
                 **{key: {t: v for t, v in (hk[key] or {}).items() if t in part.tagged_faces}
                    for key in ("inward_heat_flux", "convection")}}
    held = [part.tagged_faces[t] for t in (*hk["prescribed_temperature"], INTERFACE) if t in part.tagged_faces]
    temperature = np.asarray(result.heat.temperature, dtype=float)
    edge_curvature.flag(result.doc, part, arguments, temperature[kept], hk[SOURCE][chosen], held, coupled=True,
                        beyond=(float(temperature.min()), float(temperature.max())))


def _coupling_check(view, name, coupled, materials):
    """A single-physics document refuses a fluid's expansion coefficient; here another entry may read it, which takes it
    out of this view, so it is looked for in the whole document's materials."""
    from physmat.units import Diagnostic
    for material in sorted(c2.fluid_materials(view)):
        if "linear_expansion_coefficient" in (materials.get(material) or {}):
            where = f"materials.{material}.linear_expansion_coefficient"
            yield Diagnostic("E-CONTRACT", where, f"{where}: buoyancy (Boussinesq) is not modelled; {c2.LIMITS}")
    if SOURCE in coupled and view.si["physics"][name].get(SOURCE) is not None:
        yield Diagnostic("E-CONTRACT", f"physics.{name}.{SOURCE}", "choose one heat source: the coupling into "
                         "heat_source_density or an authored heat_source_density")


def _coupling():
    """``thermal.conjugate3d`` in a multiphysics document: it gives the temperature of its solids and the
    force of its fluid on them, and takes the heat of a current in them. With that heat and the temperature back in the
    conductivity, a loop (``cooled_conductor``): the flow is solved once in it."""
    from .cooled_conductor import on_regions
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, check=_coupling_check,
                        outputs=frozenset({"temperature", fluid_load3d.PORT}), solid_part=True, as_sent=frozenset({SOURCE}),
                        start=_coupling_start, settled=_coupling_settled, on_regions=on_regions,
                        before=lambda _state: None)        # ``prepare`` refuses it: the heat source is given on its mesh


KIND = register(PhysicsKind(
    name="thermal.conjugate3d", types=frozenset({TYPE}), precedence=66,
    validate=validate, run=run, summary=summary_text, result_types=(Conjugate3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a conjugate heat stage; use run(document)",
    slots=c2.conjugate_heat_slots(TYPE), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True,
    coupling=_coupling()))
