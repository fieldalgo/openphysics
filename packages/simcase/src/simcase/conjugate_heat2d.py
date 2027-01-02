# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.conjugate2d``: steady heat in solids cooled by a fluid whose flow the same document solves.

A format 0.3 document with one version 1 component of dimension ``2d`` (per metre of depth), meshed by
``mesh.element_size`` on the region route of ``thermal.steady2d``. One physics entry holds two solves, coupled
one way: first the flow, on the fluid regions only, with galerkin's ``solve_navier_stokes`` (or ``solve_stokes``)
on Taylor–Hood triangles; then the heat, ``rho_c u . grad T - div(k grad T) = Q``, on every region with
``galerkin.conjugate_heat.solve_conjugate_heat``. The flow does not depend on the temperature (constant properties,
no buoyancy).

A material that gives ``dynamic_viscosity`` is a fluid; it also needs ``thermal_conductivity``,
``volumetric_heat_capacity`` (rho c_p) and, for Navier–Stokes, ``mass_density``. Every other material is a solid
and needs ``thermal_conductivity``. The fluid–solid border is a no-slip wall the kind adds by itself, named
``interface`` (as ``galerkin.conjugate_heat.region_submesh`` names it); a document cannot use that name. An outer
border of the fluid that no flow key names is a no-slip wall too (``I-DEFAULT-BOUNDARY``): only ``traction`` opens one.

The entry's ``flow`` block takes the keys and meanings of ``flow.stokes2d`` / ``flow.navier_stokes2d``
(``prescribed_velocity``, ``traction``, ``body_force_density``; at a shared point the slower name wins, whatever the order of the keys) and
``model``, the flow type that solves it. The heat keys are those of a ``thermal.steady2d`` region document
(``prescribed_temperature``, ``inward_heat_flux``, ``convection``, ``heat_source_density``), with the engine's
``element_order`` and ``stabilization``. Radiation, natural convection, temperature tables, buoyancy, turbulence,
studies other than single and axisymmetric components are refused by name. See
docs/packages/simcase/conjugate_heat.md.
"""

from __future__ import annotations

import inspect
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import _solve_store
from . import flow2d
from . import results_common, velocity_profile
from . import shared_nodes
from ._shared_boundaries import edge_keys, refuse_contradictions
from .diagnostics import DocumentError, forget
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.conjugate2d"
RESULT_FORMAT = "thermal.conjugate2d-result-v1"
FIELD_LAYOUT = "conjugate2d-p1-or-p2-temperature-taylor-hood-flow-v1"
FLOW_MODELS = ("flow.navier_stokes2d", "flow.stokes2d")
INTERFACE = "interface"
#: the outer border of the fluid that no flow key names (no document name holds a space): at rest
DEFAULT_WALLS = "unnamed walls"
HEAT_KEYS = ("prescribed_temperature", "inward_heat_flux", "convection", "heat_source_density")
ENTRY_KEYS = frozenset({"type", "flow", "element_order", "stabilization", *HEAT_KEYS})
FLOW_KEYS = frozenset({"model", "prescribed_velocity", "traction", "body_force_density"})
#: the engine's own Limits (docs/packages/galerkin/conjugate_heat.md): above a cell Peclet number of 1
PECLET_LIMIT = 1.0
#: above this relative_energy_balance the run warns W-ENERGY-BALANCE (fixed before measuring; the examples' P2
#: balances on their own meshes are a few 1e-3, a 3D mesh too coarse for its duct gives 1e-1)
ENERGY_BALANCE_LIMIT = 1e-2
#: what ``W-INLET-TEMPERATURE`` advises. Where a heated solid and the entering fluid meet, the temperature goes as r^lambda with
#: tan(lambda pi/2) = sqrt(k_fluid/k_solid): in a good conductor lambda is small, and no mesh reaches the limit
INLET_ADVICE = ("Start the duct before the solid, so that the fluid enters where nothing is heated. Smaller elements lower this share, "
                "but they do not replace that: beside the inlet a heated solid that conducts much better than the fluid gets colder "
                "with every finer mesh and does not settle")
#: W-INLET-CONDUCTION: the heat an inlet's prescribed temperature conducts, as a share of the largest heat rate of the
#: run, from which it is reported: in a solid it also holds, and in the fluid alone
HELD_SOLID_SHARE = 0.01
INLET_FLUID_SHARE = 0.05
#: W-PRESSURE-DROP-MESH: the change of the pressure drop by one halving of the mesh, from the corners where a prescribed
#: velocity jumps (``corner_pressure``), as a share of the pressure drop
PRESSURE_DROP_MESH_SHARE = 0.02
#: inflow below this share of the largest boundary throughput is round-off on a wall (amendment A1)
BACKFLOW_FLOOR = 1e-9
#: temperatures that differ by no more than this part of the largest are one, and the heat they carry is rounding
ONE_TEMPERATURE = 1e-9


def inlet_words(share, largest, against, unit, temperature) -> str:
    """The end of ``W-INLET-TEMPERATURE``: how much heat the inlet is off by and what to do. ``share`` of the rate ``largest``, which ``against``
    names; in ``unit`` where hardly any other heat flows to compare it with. ``temperature``: all those of the run."""
    amount = (f"{float(f'{100 * share:.2g}'):g} % of {against}" if share <= 1 else
              f"{share * largest:.3g} {unit}, more than any other heat rate of the run")
    if np.ptp(temperature) <= ONE_TEMPERATURE * np.max(np.abs(temperature)):
        return f"{amount}. The temperature is the same everywhere in this run, so that is rounding, and nothing has to change"
    return f"{amount}. {INLET_ADVICE}"


_EDGE_POINTS, _EDGE_WEIGHTS = np.polynomial.legendre.leggauss(5)
_EDGE_POINTS, _EDGE_WEIGHTS = (_EDGE_POINTS + 1) / 2, _EDGE_WEIGHTS / 2

LIMITS = ("constant properties, laminar flow, no buoyancy, steady, planar 2d (thermal.conjugate2d solves the flow "
          "first and then the heat, one way)")
REFUSED = {
    "radiation": "surface radiation is not in this kind (thermal.steady2d takes it without a flow)",
    "natural_convection": "natural convection is not in this kind: the flow is solved, not modelled by a coefficient",
    "enclosure_radiation": "radiation exchange is not in this kind (thermal.steady2d takes it without a flow)",
    "buoyancy": "buoyancy (Boussinesq) is not modelled: the flow does not depend on the temperature",
    "turbulence": "the flow is laminar: no turbulence model is solved here",
    "initial_temperature": "the kind is steady: there is no initial temperature",
    "thermal_conductivity": "a region document takes thermal_conductivity from materials.<m>",
    "volumetric_heat_capacity": "a region document takes volumetric_heat_capacity from materials.<m>",
}


# ----------------------------------------------------------------------------- slots

def conjugate_heat_slots(type_name=TYPE, dimension_quantities=("velocity", "traction", "body_force_density"),
                         refused=None, limits=LIMITS):
    """The physics slots of the conjugate heat entry (``simcase.slots``), data only; ``refused`` and ``limits`` are
    the kind's own (the transient kind's)."""
    p = "physics.*{" + type_name + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    velocity, traction, body = dimension_quantities
    models = list(FLOW_MODELS) if type_name != "thermal.conjugate3d" else ["flow.navier_stokes3d", "flow.stokes3d"]
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           obj("flow", required=True),
           {"pattern": f"{p}.flow.model", "kind": "enum", "values": models, "default": models[0],
            "default_reason": "the flow has inertia unless the document asks for creeping flow"},
           obj("flow.prescribed_velocity", required=True),
           *(velocity_profile.slots(f"{p}.flow.prescribed_velocity.*", velocity) if type_name == TYPE else
             [q("flow.prescribed_velocity.*", velocity, ("SL", "TA"))]),
           obj("flow.traction"), q("flow.traction.*", traction, ("SL", "TA")),
           q("flow.body_force_density", body, ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           q("heat_source_density", "heat_source_density", ("QS", "AV", "OBJECT"), default=None,
             default_reason="absent: no heat source (no value is assumed)"),
           q("heat_source_density.*", "heat_source_density"),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": [1, 2], "default": 2,
            "default_reason": "quadratic temperature: the engine's P1 SUPG loses an order where the temperature "
                              "has curvature"},
           {"pattern": f"{p}.stabilization", "kind": "enum", "values": ["supg", "none"], "default": "supg",
            "default_reason": "the engine's default: streamline upwind Petrov–Galerkin, zero where u = 0"}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT",
             "message": f"{key}: {why}; {limits.replace('2d', '2d' if type_name != 'thermal.conjugate3d' else '3d')}"}
            for key, why in (REFUSED if refused is None else refused).items()]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none",
                "reads": {type_name: ["thermal_conductivity", "volumetric_heat_capacity", "dynamic_viscosity",
                                      "mass_density"]}})
    return tuple(out + common.common_slots(type_name, True))


def _refuse_03(tree):
    """A thermal.conjugate2d document has a version 1 block with one ``2d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension",
                f"{TYPE} takes a 2d component: the engine is planar (an axisymmetric component is refused)")
    return None


# ----------------------------------------------------------------------------- reading

def fluid_materials(doc) -> set:
    """The materials that give ``dynamic_viscosity``: the fluids."""
    return {m for m, rec in (doc.si.get("materials") or {}).items()
            if isinstance(rec, dict) and "dynamic_viscosity" in rec}


def _constant(doc, material, key, label, limits=LIMITS):
    value = (doc.si.get("materials") or {}).get(material, {}).get(key)
    if value is not None and not isinstance(value, (int, float)):
        common.refuse(f"materials.{material}.{key}: {label} takes one constant value (a temperature table or a model "
                      f"is not in this kind: {limits})", f"materials.{material}.{key}", "E-CONTRACT")


def validate(doc) -> None:
    validate_entry(doc)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}} (it is steady)", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def validate_entry(doc, type_name=TYPE, every_material=("thermal_conductivity",), limits=LIMITS) -> list:
    """The document of ``type_name`` without its study: ``every_material`` lists what every material must give.
    Returns the materials its regions use."""
    from .thermal_regions import (boundary_names, default_boundaries_03, exterior_sides, handoff_03,
                                  mesh_controls_03, region_geometry_03, region_materials_table_03,
                                  region_mesh_settings_03, region_source_03, sides_03)
    if doc.si is None:
        common.refuse(f'{type_name} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        common.refuse(f"{type_name} takes a version 1 geometry block with one 2d component", "geometry")
    region_mesh_settings_03(doc, f"a {type_name} document")
    h = handoff_03(doc)
    names = region_geometry_03(doc, h)
    mesh_controls_03(doc, h)
    used = region_materials_table_03(doc, h, tuple(every_material), type_name)
    fluids = [m for m in used if m in fluid_materials(doc)]
    if not fluids:
        common.refuse(f"materials: {type_name} needs a fluid region (a material with dynamic_viscosity)", "materials",
                      "E-PROPERTY-MISSING")
    flow = p["flow"]
    model = flow.get("model", FLOW_MODELS[0])
    fluid_keys = ("volumetric_heat_capacity", "mass_density") if model == FLOW_MODELS[0] else ("volumetric_heat_capacity",)
    for m in used:
        for key in every_material:
            _constant(doc, m, key, type_name, limits)
        if m in fluids:
            for key in fluid_keys:
                if key not in doc.si["materials"][m]:
                    common.refuse(f"materials.{m}.{key}: the fluid {m!r} (it gives dynamic_viscosity) needs {key} "
                                  f"for {type_name} with flow model {model}", f"materials.{m}.{key}",
                                  "E-PROPERTY-MISSING")
                _constant(doc, m, key, type_name, limits)
            if "linear_expansion_coefficient" in doc.si["materials"][m]:
                common.refuse(f"materials.{m}.linear_expansion_coefficient: buoyancy (Boussinesq) is not modelled; "
                              f"{limits}", f"materials.{m}.linear_expansion_coefficient", "E-CONTRACT")
    region_source_03(p, names, path)
    allowed, _axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    if INTERFACE in allowed:
        common.refuse(f"geometry: a boundary named {INTERFACE!r} is the fluid–solid wall {type_name} adds; rename it",
                      "geometry", "E-CONTRACT")
    fpath = f"{path}.flow"
    owner = {}
    for key in flow2d.BOUNDARY_KEYS:
        for bname, value in (flow.get(key) or {}).items():
            at = f"{fpath}.{key}.{bname}"
            common.check_boundary_name(bname, at, allowed, None, what=key, interior=interior)
            if bname in owner:
                common.refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each boundary one condition", at)
            owner[bname] = key
            (flow2d.check_velocity if key == "prescribed_velocity" else flow2d._vector)(value, at, key)
    if flow.get("body_force_density") is not None:
        flow2d._vector(flow["body_force_density"], f"{fpath}.body_force_density", "body_force_density")
    if not flow.get("prescribed_velocity"):
        common.refuse(f"{fpath}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is "
                      "[0, 0] m/s)", f"{fpath}.prescribed_velocity", "E-KEY-MISSING")
    sides = exterior_sides(h)[1]
    sides_03(p, name, sides, boundary_names(h))
    default_boundaries_03(doc, name, p, sides, h)
    _refuse_inlet_without_temperature(p, path, h=h)
    return used


#: the outward normal of each domain side
SIDE_NORMALS = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}


def _refuse_inlet_without_temperature(p, path, normals=SIDE_NORMALS, h=None):
    """Amendment A1: a domain side whose prescribed velocity points into the domain declares an inlet; the
    temperature of the entering fluid must be given there, under any name that holds the side (``h``, the hand-off)."""
    from ._unheld_boundaries import open_boundaries
    prescribed = p.get("prescribed_temperature") or {}
    for bname, value in (p["flow"].get("prescribed_velocity") or {}).items():
        normal = normals.get(bname)
        if normal is None:
            continue
        inward = max(-sum(c * n for c, n in zip(v, normal, strict=False)) for v in velocity_profile.vectors(value)) \
            if velocity_profile.is_profile(value) else -sum(float(v) * n for v, n in zip(value, normal))
        if inward > 0 and open_boundaries(h, [bname], prescribed):
            at = f"{path}.prescribed_temperature"
            common.refuse(f"{at}: fluid enters through {bname!r} (its prescribed velocity points into the domain) and "
                          f"{bname!r} has no prescribed_temperature, so the temperature of the entering fluid is not "
                          "defined; give it one", at, "E-CONTRACT")


# ----------------------------------------------------------------------------- meshing and solving

def split_fluid_corners(mesh, fluid_regions, prescribed_tags, walls=()):
    """``(mesh, count)``: the parent mesh with each fluid triangle whose three vertices all carry a prescribed
    velocity (a node of a ``prescribed_tags`` edge, of ``walls`` or of the fluid–solid interface) split at its centroid, as
    ``flow2d.split_corner_triangles`` splits it on the flow's own mesh. Splitting the parent keeps every flow
    node a node of the heat mesh."""
    from galerkin.mesh import Mesh
    regions = np.asarray(mesh.regions)
    fluid = np.isin(regions, [mesh.region_names.index(r) for r in fluid_regions])
    triangles = np.asarray(mesh.triangles, dtype=int)
    held = set(np.asarray(walls, dtype=int).ravel().tolist())
    for tag in prescribed_tags:
        held.update(np.asarray(mesh.boundary_edges[tag], dtype=int).ravel().tolist())
    fluid_nodes = set(np.unique(triangles[fluid]).tolist())
    solid_nodes = set(np.unique(triangles[~fluid]).tolist())
    held |= fluid_nodes & solid_nodes                                   # the interface
    corner = [i for i in np.flatnonzero(fluid).tolist() if all(v in held for v in triangles[i].tolist())]
    if not corner:
        return mesh, 0
    nodes = np.asarray(mesh.nodes, dtype=float)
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


def unnamed_fluid_edges(mesh, fluid_regions, names) -> np.ndarray:
    """(E, 2) the exterior edges of ``mesh`` on its fluid that no boundary of ``names`` holds."""
    fluid = [mesh.region_names.index(r) for r in fluid_regions]
    named = {tuple(sorted(e)) for tag in names for e in np.asarray(mesh.boundary_edges[tag], dtype=int).tolist()}
    return np.array([key for key, (_a, _b, k) in _exterior_edges(mesh.triangles).items()
                     if key not in named and int(mesh.regions[k]) in fluid], dtype=int).reshape(-1, 2)


def note_default_walls(doc, path, tags, vector):
    """``I-DEFAULT-BOUNDARY``: the boundaries ``tags`` of the fluid with a part that no flow key names, a wall at rest."""
    from physmat.units import Diagnostic
    where = f"{path}.flow.prescribed_velocity"
    if tags and not any(d.code == "I-DEFAULT-BOUNDARY" and d.path == where for d in doc.diagnostics):
        doc.diagnostics.append(Diagnostic(
            "I-DEFAULT-BOUNDARY", where, f"the fluid's border on {', '.join(map(repr, tags))} has no flow condition, or a "
            f"part of it has none: it is a no-slip wall ({vector} m/s); name an open boundary in flow.traction "
            f"({vector} Pa is open)"))


def refuse_no_outlet(path, traction, requested):
    """Without a ``flow.traction`` every border of the fluid has a velocity, so what enters must leave through them."""
    net, largest = sum(requested), max(map(abs, requested), default=0.0)
    if not traction and abs(net) > 1e-9 * largest:
        at = f"{path}.flow.traction"
        common.refuse(f"{at}: the prescribed velocities bring more fluid {'in' if net < 0 else 'out'} than "
                      f"{'out' if net < 0 else 'in'}, and no boundary is open (a border of the fluid without a flow "
                      "condition is a no-slip wall); name the open boundary here (0 Pa is open)", at, "E-CONTRACT")


def fluid_velocities(doc, fluid_mesh) -> dict:
    """The velocities of the fluid's borders in the order that settles a shared point: the interface and the borders
    without a flow condition at rest first, then the document's (``slowest_first``)."""
    prescribed = {tag: (0.0, 0.0) for tag in (INTERFACE, DEFAULT_WALLS) if tag in fluid_mesh.boundary_edges}
    _name, p, path = common.entry(doc)
    given = prescribed | slowest_first(p["flow"]["prescribed_velocity"])
    return flow2d.velocities_on(fluid_mesh, given, f"{path}.flow.prescribed_velocity")


def slowest_first(velocities) -> dict:
    """``{name: velocity or profile}`` by speed (the largest one of a profile's vectors), then by components and name: a
    point two names hold keeps the first one's value, a wall's before an inlet's, and the order of the document's keys
    decides nothing."""
    def rank(item):
        name, value = item
        rows = velocity_profile.vectors(value)
        return max(sum(c * c for c in row) for row in rows), rows, name
    return dict(sorted(velocities.items(), key=rank))


def flow_arguments(doc, fluid_mesh, region_materials, canonical=False):
    """``(keyword arguments of the flow solve on the fluid sub-mesh, corner points taken)``: the interface is a
    no-slip wall written first, so it wins at the points it shares."""
    _name, p, path = common.entry(doc)
    flow = p["flow"]
    materials = doc.si["materials"]
    regions = list(fluid_mesh.region_names)
    prescribed = fluid_velocities(doc, fluid_mesh)
    refuse_contradictions(fluid_mesh.boundary_edges.__getitem__, prescribed, f"{path}.flow.prescribed_velocity")
    prescribed, taken, _flow = flow2d.boundary_values(fluid_mesh, prescribed)
    traction = {tag: tuple(float(c) for c in v) for tag, v in _ordered(flow.get("traction") or {}, canonical).items()}
    body = flow.get("body_force_density")
    kwargs = {"dynamic_viscosity": {r: float(materials[region_materials[r]]["dynamic_viscosity"]) for r in regions},
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body)}
    if flow.get("model", FLOW_MODELS[0]) == FLOW_MODELS[0]:
        kwargs["mass_density"] = {r: float(materials[region_materials[r]]["mass_density"]) for r in regions}
    return kwargs, taken


def _flow_solver(model):
    if model == FLOW_MODELS[0]:
        from galerkin.navier_stokes import solve_navier_stokes
        return solve_navier_stokes
    from galerkin.stokes import solve_stokes
    return solve_stokes


def solve_flow(model, fluid_mesh, kwargs):
    """The flow of ``model`` on the fluid's mesh; in a sweep the last one again when all that the solver is given is the same, with
    the settings it fills in itself."""
    solver = _flow_solver(model)
    filled = {p.name: p.default for p in inspect.signature(solver).parameters.values() if p.default is not p.empty}
    mesh = {name: item for name, item in vars(fluid_mesh).items() if not name.startswith("_")}
    return _solve_store.once("flow", (model, mesh, kwargs, filled), lambda: solver(fluid_mesh, **kwargs))


def _ordered(mapping, canonical):
    """``mapping`` in name order when ``canonical``, else as written."""
    return dict(sorted(mapping.items())) if canonical else mapping


def heat_arguments(doc, mesh, region_materials, fluid_regions, canonical=False):
    """The keyword arguments of ``solve_conjugate_heat`` for the document on the (split) parent mesh, but the
    velocity; ``canonical``: every map in name order."""
    _name, p, path = common.entry(doc)
    materials = doc.si["materials"]
    for key in ("prescribed_temperature", "inward_heat_flux", "convection"):
        for tag in p.get(key) or {}:
            if tag not in mesh.boundary_edges:
                at = f"{path}.{key}.{tag}"
                common.refuse(f"{at}: no exterior mesh edge lies on {tag!r} (a side that borders a void only, or a "
                              "selection without mesh edges)", at, "E-SELECTION-UNKNOWN")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        missing = set(source) - set(mesh.region_names)
        if missing:
            raise DocumentError(f"{path}.heat_source_density: regions {sorted(missing)} are not in the meshed geometry",
                                path=f"{path}.heat_source_density", code="E-SELECTION-UNKNOWN")
        source = {r: float(source.get(r, 0.0)) for r in mesh.region_names}
    elif source is not None:
        source = float(source)
    region_materials = _ordered(region_materials, canonical)
    if isinstance(source, dict):
        source = _ordered(source, canonical)
    return {"thermal_conductivity": {r: float(materials[m]["thermal_conductivity"]) for r, m in region_materials.items()},
            "volumetric_heat_capacity": {r: (float(materials[m]["volumetric_heat_capacity"]) if r in fluid_regions
                                             else 0.0) for r, m in region_materials.items()},
            "prescribed_temperature": {t: float(v) for t, v in _ordered(p.get("prescribed_temperature") or {},
                                                                        canonical).items()},
            "heat_source_density": source,
            "inward_heat_flux": {t: float(v) for t, v in _ordered(p.get("inward_heat_flux") or {},
                                                                  canonical).items()} or None,
            "convection": {t: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                           for t, c in _ordered(p.get("convection") or {}, canonical).items()} or None,
            "element_order": int(p.get("element_order", 2)), "stabilization": p.get("stabilization", "supg")}


@dataclass
class Prepared:
    """What the two solves of one document read: the split parent mesh, the fluid sub-mesh and their arguments."""
    mesh: object
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    flow_model: str
    flow_kwargs: dict
    corner_points_taken_from: dict
    heat_kwargs: dict
    split: int
    mesh_seconds: float
    #: the engine's ``prescribed_temperature`` (``conjugate_common.entering_temperatures``)
    held_temperatures: dict = field(default_factory=dict)
    #: ``flow2d.boundary_values``'s flow of each name whose prescribed velocity has a net flow
    requested_flow: dict = field(default_factory=dict)


def prepare(doc, meshed=None, canonical=False) -> Prepared:
    """The split meshes and both solves' arguments; ``meshed`` = ``conjugate_heat2d_mesh(doc)`` reuses a region mesh
    (as ``run`` would mesh it), otherwise the document is meshed here. ``canonical``: no key order of the document
    decides anything (``flow_arguments``' tractions, ``heat_arguments``)."""
    from galerkin.conjugate_heat import region_submesh
    from .conjugate_common import entering_temperatures
    _name, p, path = common.entry(doc)
    if meshed is None:
        region_mesh, region_materials, mesh_seconds = common.mesh(doc)
    else:
        (region_mesh, region_materials), mesh_seconds = meshed, 0.0
    fluids = fluid_materials(doc)
    fluid_regions = [r for r in region_mesh.region_names if region_materials[r] in fluids]
    flow = p["flow"]
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            if tag not in region_mesh.boundary_edges:
                at = f"{path}.flow.{key}.{tag}"
                common.refuse(f"{at}: no exterior mesh edge lies on {tag!r}", at, "E-SELECTION-UNKNOWN")
    named = [tag for key in flow2d.BOUNDARY_KEYS for tag in flow.get(key) or {}]
    mesh, split = split_fluid_corners(region_mesh, fluid_regions, list(flow["prescribed_velocity"]),
                                      unnamed_fluid_edges(region_mesh, fluid_regions, named))
    fluid_mesh = region_submesh(mesh, fluid_regions, INTERFACE)
    for key in flow2d.BOUNDARY_KEYS:
        for tag in flow.get(key) or {}:
            if tag not in fluid_mesh.boundary_edges:
                at = f"{path}.flow.{key}.{tag}"
                common.refuse(f"{at}: {tag!r} has no edge on the fluid's border (it borders solids only); flow data "
                              "go on boundaries of the fluid", at, "E-SELECTION-UNKNOWN")
    walls = unnamed_fluid_edges(fluid_mesh, fluid_mesh.region_names,
                                [*named, *([INTERFACE] if INTERFACE in fluid_mesh.boundary_edges else [])])
    if len(walls):
        loose = edge_keys(walls)
        note_default_walls(doc, path, sorted(t for t, e in fluid_mesh.boundary_edges.items() if edge_keys(e) & loose),
                           "[0, 0]")
        fluid_mesh.boundary_edges[DEFAULT_WALLS] = walls
        fluid_mesh.boundary[DEFAULT_WALLS] = np.unique(walls)
    requested = flow2d.boundary_values(fluid_mesh, fluid_velocities(doc, fluid_mesh))[2]
    refuse_no_outlet(path, flow.get("traction"), [v["requested"] for v in requested.values()])
    extra = {"canonical": True} if canonical else {}            # the steady kind's call is unchanged
    flow_kwargs, taken = flow_arguments(doc, fluid_mesh, region_materials, **extra)
    heat_kwargs = heat_arguments(doc, mesh, region_materials, fluid_regions, **extra)
    held = entering_temperatures(mesh, heat_kwargs["prescribed_temperature"], {*requested, *(flow.get("traction") or {})},
                                 heat_kwargs["element_order"], fluid_regions, 2)
    for tag in set(heat_kwargs["prescribed_temperature"]) - set(held):      # the engine no longer sees these names
        for key in ("inward_heat_flux", "convection"):
            for other in heat_kwargs[key] or {}:
                if edge_keys(mesh.boundary_edges[tag]) & edge_keys(mesh.boundary_edges[other]):
                    at = f"{path}.{key}.{other}"
                    common.refuse(f"{at}: {other!r} shares edges with {tag!r}, which has a prescribed_temperature; the "
                                  f"{key} would have no effect there. Give each edge one condition", at, "E-CONTRACT")
    return Prepared(mesh, region_materials, fluid_regions, fluid_mesh, flow.get("model", FLOW_MODELS[0]), flow_kwargs,
                    taken, heat_kwargs, split, mesh_seconds, held, requested)


def conjugate_heat2d_mesh(doc):
    """``(mesh, {region: material})`` of a ``thermal.conjugate2d`` document: the region mesh ``run`` meshes, before
    its corner split, and the region materials."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    region_mesh, region_materials, _seconds = common.mesh(doc)
    return region_mesh, region_materials


def solve_conjugate_heat2d(doc, meshed, verbose=False):
    """Solve a ``thermal.conjugate2d`` document on ``meshed`` = ``conjugate_heat2d_mesh(doc)``: the corner split, both
    solves and the result, as ``run`` does on the same mesh (equal arrays)."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    return _finish(doc, prepare(doc, meshed), verbose)


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


def _finish(doc, prep, verbose):
    _name, _p, path = common.entry(doc)
    from galerkin.conjugate_heat import ConjugateHeatResolutionWarning, solve_conjugate_heat
    from .conjugate_common import solve_heat
    from galerkin.navier_stokes import NavierStokesConvergenceError
    start = time.perf_counter()
    try:
        flow = flow2d.solve_noting_pressure(doc, path, solve_flow, prep.flow_model, prep.fluid_mesh, prep.flow_kwargs)
    except NavierStokesConvergenceError as exc:
        flow2d.convergence_refusal(exc, path)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    flow_seconds = time.perf_counter() - start
    try:
        heat, outside = solve_heat(solve_conjugate_heat, ConjugateHeatResolutionWarning, prep.mesh,
                                   prescribed_velocity=flow,
                                   **{**prep.heat_kwargs, "prescribed_temperature": prep.held_temperatures})
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = ConjugateRunResult(doc, prep, flow, heat,
                                {"mesh": prep.mesh_seconds, "flow": flow_seconds,
                                 "solve": time.perf_counter() - start}, [], temperature_outside_data=outside)
    result.add_warnings()
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- post-processing

def _edge_shape(order, s):
    if order == 1:
        return np.stack([1 - s, s], axis=1)
    return np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)


def _exterior_edges(triangles):
    """``{(low, high): (a, b, triangle)}`` of the exterior edges, (a, b) counterclockwise in the triangle."""
    from collections import Counter
    t = np.asarray(triangles, dtype=int)
    count = Counter()
    owner = {}
    for k, (a, b, c) in enumerate(t.tolist()):
        for u, v in ((a, b), (b, c), (c, a)):
            key = (min(u, v), max(u, v))
            count[key] += 1
            owner[key] = (u, v, k)
    return {key: owner[key] for key, c in count.items() if c == 1}


def tag_edge_rows(mesh, tag, exterior=None):
    """(E, 3) rows (a, b, triangle) of the exterior edges of ``tag``, counterclockwise (outward normal on the right)."""
    exterior = _exterior_edges(mesh.triangles) if exterior is None else exterior
    rows = [exterior[(min(a, b), max(a, b))] for a, b in np.asarray(mesh.boundary_edges[tag], dtype=int).tolist()
            if (min(a, b), max(a, b)) in exterior]
    return np.array(rows, dtype=int).reshape(-1, 3)


def _p2_edge_values(nodes_values, mid_values, a, b, s):
    """Values of a P2 field along edges (a, b) at the parameters s, from node and midpoint values."""
    shape = _edge_shape(2, s)                                   # (Q, 3)
    return np.einsum("qi,eic->eqc", shape, np.stack([nodes_values[a], nodes_values[b], mid_values], axis=1))


def flow_boundary_values(flow, rho_c_by_region, temperature=None, heat_mesh=None, order=None, edge_dof=None, written=None):
    """Per exterior tag of the fluid mesh: outward volumetric flow, inflow part int max(0, -u.n), mean pressure, and
    with a temperature, int rho_c u.n and int rho_c T u.n (the enthalpy flow), all per metre of depth. ``edge_inflow`` is
    the inflow part of each edge. For the tags of ``written``, {tag: K}, ``entering_deviation`` is the sum over the edges of
    |int rho_c (T - written) u.n|."""
    fm = flow.mesh
    nodes = np.asarray(fm.nodes, dtype=float)
    n = len(nodes)
    velocity = np.asarray(flow.velocity, dtype=float)
    edge_index = {(min(a, b), max(a, b)): k for k, (a, b) in enumerate(np.asarray(flow.edges, dtype=int).tolist())}
    pressure = np.asarray(flow.pressure, dtype=float)
    regions = np.asarray(fm.regions)
    exterior = _exterior_edges(fm.triangles)
    s, w = _EDGE_POINTS, _EDGE_WEIGHTS
    out = {}
    parent = None
    if temperature is not None:
        from scipy.spatial import cKDTree
        _d, parent = cKDTree(np.asarray(heat_mesh.nodes, dtype=float)).query(nodes)
    for tag in fm.boundary_edges:
        rows = tag_edge_rows(fm, tag, exterior)
        if not len(rows) or tag == DEFAULT_WALLS:
            continue
        a, b, tri = rows[:, 0], rows[:, 1], rows[:, 2]
        mids = velocity[n + np.array([edge_index[(min(x, y), max(x, y))] for x, y in zip(a.tolist(), b.tolist())])]
        u = _p2_edge_values(velocity[:n], mids, a, b, s)                       # (E, Q, 2)
        tangent = nodes[b] - nodes[a]
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)             # outward, |n| = length
        un = np.einsum("eqc,ec->eq", u, normal)
        length = np.linalg.norm(tangent, axis=1)
        rho_c = np.array([rho_c_by_region[fm.region_names[int(r)]] for r in regions[tri]])
        entry = {"flow": float(np.einsum("q,eq->", w, un)), "inflow": float(np.einsum("q,eq->", w, np.maximum(0, -un))),
                 "outflow": float(np.einsum("q,eq->", w, np.maximum(0, un))),
                 "length": float(length.sum()),
                 "mean_pressure": float(np.sum(length * 0.5 * (pressure[a] + pressure[b])) / length.sum()),
                 "rho_c_flow": float(np.einsum("e,q,eq->", rho_c, w, un)),
                 "edge_inflow": dict(zip(map(tuple, np.sort(rows[:, :2], axis=1).tolist()),
                                         np.einsum("q,eq->e", w, np.maximum(0, -un)).tolist()))}
        if temperature is not None:
            pa, pb = parent[a], parent[b]
            if order == 1:
                T = np.einsum("qi,ei->eq", _edge_shape(1, s), np.stack([temperature[pa], temperature[pb]], axis=1))
            else:
                tm = temperature[[edge_dof[(min(x, y), max(x, y))] for x, y in zip(pa.tolist(), pb.tolist())]]
                T = np.einsum("qi,ei->eq", _edge_shape(2, s), np.stack([temperature[pa], temperature[pb], tm], axis=1))
            entry["enthalpy_flow"] = float(np.einsum("e,q,eq,eq->", rho_c, w, un, T))
            if tag in (written or {}):
                entry["entering_deviation"] = float(np.abs(np.einsum("e,q,eq,eq->e", rho_c, w, un, T - written[tag])).sum())
        out[tag] = entry
    return out


def exterior_mixing_cups(flow, rho_c_by_region, temperature, heat_mesh, order, edge_dof, written=None) -> tuple:
    """(inlet, outlet, entering range) over every exterior edge of the fluid mesh, point by point: the mixing-cup
    temperatures int rho_c T max(0, -u.n) / int rho_c max(0, -u.n) and the same with max(0, u.n) (``None`` without
    such flow), and the least and largest temperature where the flow enters. On the edges of a boundary with a
    prescribed temperature (``written``, {tag: K}) the written value is taken: an inlet's points beside a solid are
    free (``conjugate_common.entering_temperatures``), so the solution there is not the inlet's temperature.
    Walls and the interface carry no velocity, so they add nothing."""
    from scipy.spatial import cKDTree
    fm = flow.mesh
    nodes = np.asarray(fm.nodes, dtype=float)
    n = len(nodes)
    velocity = np.asarray(flow.velocity, dtype=float)
    edge_index = {(min(a, b), max(a, b)): k for k, (a, b) in enumerate(np.asarray(flow.edges, dtype=int).tolist())}
    rows = np.array(list(_exterior_edges(fm.triangles).values()), dtype=int).reshape(-1, 3)
    if not len(rows):
        return None, None, None
    a, b, tri = rows[:, 0], rows[:, 1], rows[:, 2]
    s, w = _EDGE_POINTS, _EDGE_WEIGHTS
    mids = velocity[n + np.array([edge_index[(min(x, y), max(x, y))] for x, y in zip(a.tolist(), b.tolist())])]
    u = _p2_edge_values(velocity[:n], mids, a, b, s)
    tangent = nodes[b] - nodes[a]
    un = np.einsum("eqc,ec->eq", u, np.stack([tangent[:, 1], -tangent[:, 0]], axis=1))
    rho_c = np.array([rho_c_by_region[fm.region_names[int(r)]] for r in np.asarray(fm.regions)[tri]])
    _d, parent = cKDTree(np.asarray(heat_mesh.nodes, dtype=float)).query(nodes)
    temperature = np.asarray(temperature, dtype=float)
    pa, pb = parent[a], parent[b]
    if order == 1:
        T = np.einsum("qi,ei->eq", _edge_shape(1, s), np.stack([temperature[pa], temperature[pb]], axis=1))
    else:
        tm = temperature[[edge_dof[(min(x, y), max(x, y))] for x, y in zip(pa.tolist(), pb.tolist())]]
        T = np.einsum("qi,ei->eq", _edge_shape(2, s), np.stack([temperature[pa], temperature[pb], tm], axis=1))
    if written:
        keys = [(min(x, y), max(x, y)) for x, y in zip(a.tolist(), b.tolist())]
        for tag, value in written.items():
            held = {(min(x, y), max(x, y)) for x, y in np.asarray(fm.boundary_edges.get(tag, ()), dtype=int).reshape(-1, 2).tolist()}
            rows = [k for k, key in enumerate(keys) if key in held]
            if rows:
                T[rows] = float(value)
    out = []
    for part in (np.maximum(0, -un), np.maximum(0, un)):
        c = float(np.einsum("e,q,eq->", rho_c, w, part))
        out.append(float(np.einsum("e,q,eq,eq->", rho_c, w, part, T)) / c if c > 0 else None)
    return (*out, _entering_range(-un, T))


def _entering_range(inward, T):
    """(least, largest) temperature at the points where the flow enters (inward > 1e-9 of the largest inflow), or None."""
    inward = np.asarray(inward, dtype=float)
    if not inward.size or inward.max() <= 0:
        return None
    at = np.asarray(T)[inward > 1e-9 * inward.max()]
    return float(at.min()), float(at.max())


def named_edge_flows(flow, flow_tags, prescribed) -> dict:
    """``{tag: {"inflow", "outflow"}}`` (per metre of depth) over the edges of each name in ``flow_tags`` (the names
    the document gives a traction or a velocity) that no name in ``prescribed`` (the prescribed temperatures) also
    covers. A geometry side around selections (``left`` around a fan's inlet, ``top`` around two openings) is
    judged through those selections, not as a name of its own."""
    from types import SimpleNamespace
    fm = flow.mesh

    def pairs(tag):
        return {tuple(sorted(map(int, e))) for e in np.asarray(fm.boundary_edges[tag], dtype=int).reshape(-1, 2)}
    covered = set().union(*(pairs(t) for t in prescribed if t in fm.boundary_edges))
    kept = {}
    for tag in flow_tags:
        if tag not in fm.boundary_edges:
            continue
        edges = [e for e in np.asarray(fm.boundary_edges[tag], dtype=int).reshape(-1, 2).tolist()
                 if tuple(sorted(e)) not in covered]
        if edges:
            kept[tag] = np.asarray(edges, dtype=int)
    if not kept:
        return {}
    view = SimpleNamespace(nodes=fm.nodes, triangles=fm.triangles, regions=fm.regions, region_names=fm.region_names,
                           boundary_edges=kept)
    values = flow_boundary_values(SimpleNamespace(mesh=view, velocity=flow.velocity, edges=flow.edges,
                                                  pressure=flow.pressure), {r: 1.0 for r in fm.region_names})
    return {tag: {"inflow": v["inflow"], "outflow": v["outflow"]} for tag, v in values.items()}


# ----------------------------------------------------------------------------- results

@dataclass
class ConjugateRunResult:
    """A thermal.conjugate2d result in SI, per metre of depth (its rate keys end in ``_per_depth``): ``flow`` is galerkin's flow result on the fluid sub-mesh, ``heat`` its ConjugateHeatResult on the
    (split) region mesh."""
    doc: Document
    prepared: Prepared
    flow: object
    heat: object
    timings: dict
    log: list
    warnings: list = field(default_factory=list)
    temperature_outside_data: str | None = None          # the engine's words, W-TEMPERATURE-OUTSIDE-DATA

    physics_type = TYPE
    flow_rate_unit = "m^2/s"
    heat_rate_unit = "W/m"
    dimension = 2
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def mesh(self):
        return self.prepared.mesh

    @property
    def temperature(self) -> np.ndarray:
        """The temperature at the region mesh's vertices (K), in the mesh's vertex order."""
        return np.asarray(self.heat.temperature, dtype=np.float64)[:len(self.mesh.nodes)]

    @property
    def rho_c(self) -> dict:
        return self.prepared.heat_kwargs["volumetric_heat_capacity"]

    def boundary_flows(self) -> dict:
        from galerkin.kernels import p2_space
        edge_dof = p2_space(self.mesh).edge_dof if self.heat.element_order == 2 else None
        return flow_boundary_values(self.flow, self.rho_c, np.asarray(self.heat.temperature), self.mesh,
                                    self.heat.element_order, edge_dof, self.freed_inlets())

    def freed_inlets(self) -> dict:
        """``{tag: K}`` of the inlets whose points on a solid are free (``conjugate_common.entering_temperatures``)."""
        written = self.prepared.heat_kwargs["prescribed_temperature"]
        return {t: v for t, v in written.items() if t not in self.prepared.held_temperatures}

    def largest_heat_rate(self) -> float:
        """The largest of the source and the boundaries' heat rates, the scale of the inlets' warnings."""
        source = float(np.sum(np.abs(self._rate("generated_heat_rate_per_depth"))))
        return max(source, *map(abs, self.heat_by_tag().values()), np.finfo(float).tiny)

    def beyond_given(self) -> dict:
        """``conjugate_common.temperature_beyond_given`` of this run."""
        from .conjugate_common import temperature_beyond_given
        return temperature_beyond_given(self.mesh, self.heat.temperature, self.heat.element_order,
                                        self.prepared.heat_kwargs, self.dimension, self.temperature_outside_data)

    def mixing_cups(self) -> tuple:
        """(inlet, outlet, entering range) of all entering and all leaving flow (``exterior_mixing_cups``)."""
        from galerkin.kernels import p2_space
        edge_dof = p2_space(self.mesh).edge_dof if self.heat.element_order == 2 else None
        return exterior_mixing_cups(self.flow, self.rho_c, self.heat.temperature, self.mesh, self.heat.element_order,
                                    edge_dof, self.prepared.heat_kwargs["prescribed_temperature"])

    def prescribed_flow(self, flows=None) -> dict:
        """``{name: {"requested", "actual", "corrected_points", "uncorrected_points"}}`` of each name whose prescribed
        velocity has a net flow, as ``flow2d``: the outward flow rates in m^2/s."""
        requested = self.prepared.requested_flow
        flows = (self.boundary_flows() if flows is None else flows) if requested else {}
        return {tag: {**entry, "actual": float(flows[tag]["flow"])} for tag, entry in requested.items()}

    def flow_node_map(self) -> np.ndarray:
        """(n_flow,) the parent-mesh node of each flow node."""
        from scipy.spatial import cKDTree
        return cKDTree(np.asarray(self.mesh.nodes, dtype=float)).query(np.asarray(self.flow.mesh.nodes))[1]

    def region_temperatures(self) -> dict:
        """Per region: minimum and maximum over its temperature dofs, and the area-weighted mean."""
        from galerkin.kernels import p2_space
        order = self.heat.element_order
        T = np.asarray(self.heat.temperature, dtype=float)
        t = np.asarray(self.mesh.triangles, dtype=int)
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        e1, e2 = nodes[t[:, 1]] - nodes[t[:, 0]], nodes[t[:, 2]] - nodes[t[:, 0]]
        area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        cells = t if order == 1 else p2_space(self.mesh).cells
        # exact cell means: P1 the vertex mean; P2 the mean of the three edge midpoints
        cell_mean = T[cells].mean(axis=1) if order == 1 else T[cells[:, 3:]].mean(axis=1)
        out = {}
        regions = np.asarray(self.mesh.regions)
        for i, r in enumerate(self.mesh.region_names):
            mask = regions == i
            dofs = np.unique(cells[mask])
            out[r] = {"minimum": float(T[dofs].min()), "maximum": float(T[dofs].max()),
                      "mean": float(np.sum(area[mask] * cell_mean[mask]) / area[mask].sum())}
        return out

    def heat_by_tag(self, reaction=None) -> dict:
        """Per heat boundary name: the heat entering the body through it (W/m of depth)."""
        from .conjugate_common import held_only
        prep = self.prepared
        hk = prep.heat_kwargs
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        exterior = _exterior_edges(self.mesh.triangles)
        out = {}
        for tag, q_in in (hk["inward_heat_flux"] or {}).items():
            rows = tag_edge_rows(self.mesh, tag, exterior)
            out[tag] = float(q_in * np.linalg.norm(nodes[rows[:, 1]] - nodes[rows[:, 0]], axis=1).sum())
        from galerkin.kernels import p2_space
        order = self.heat.element_order
        edge_dof = p2_space(self.mesh).edge_dof if order == 2 else None
        T = np.asarray(self.heat.temperature, dtype=float)
        shape = _edge_shape(order, _EDGE_POINTS)
        for tag, (h, ambient) in (hk["convection"] or {}).items():
            total = 0.0
            for a, b, _k in tag_edge_rows(self.mesh, tag, exterior).tolist():
                dofs = [a, b] + ([edge_dof[(min(a, b), max(a, b))]] if order == 2 else [])
                total += float(h * np.linalg.norm(nodes[b] - nodes[a]) * (_EDGE_WEIGHTS @ (ambient - shape @ T[dofs])))
            out[tag] = total
        reaction = np.asarray(self.heat.reaction_heat_rate_per_depth if reaction is None else reaction, dtype=float)
        rows, sizes = {}, {}
        for tag in hk["prescribed_temperature"]:
            rows[tag] = np.array([[a, b] + ([edge_dof[(min(a, b), max(a, b))]] if order == 2 else [])
                                  for a, b, _k in tag_edge_rows(self.mesh, tag, exterior).tolist()], dtype=int)
            sizes[tag] = shared_nodes.measures(nodes, rows[tag][:, :2])
            rows[tag], sizes[tag] = held_only(rows[tag], sizes[tag], tag, prep.held_temperatures)
            out[tag] = float(reaction[np.unique(rows[tag])].sum())
        out.update(shared_nodes.divided(rows, sizes, reaction))         # a dof of two names is divided between them
        return out

    def energy_balance(self, flows=None) -> dict:
        """source + heat entering by conduction - net enthalpy outflow, and the engine's two identities."""
        h = self.heat
        flows = self.boundary_flows() if flows is None else flows
        source = float(np.sum(h.generated_heat_rate_per_depth))
        conductive = float(np.sum(h.reaction_heat_rate_per_depth))
        if h.outward_prescribed_heat_rate_per_depth is not None:
            conductive -= float(np.sum(h.outward_prescribed_heat_rate_per_depth))
        if h.outward_convective_heat_rate_per_depth is not None:
            conductive -= float(np.sum(h.outward_convective_heat_rate_per_depth))
        enthalpy = float(h.exterior_enthalpy_outflow_per_depth)
        from .conjugate_common import energy_rounding_floor
        floor = energy_rounding_floor(flows, self.rho_c, self.prepared.fluid_regions, h.temperature, INTERFACE)
        scale = max(abs(source), abs(conductive), abs(enthalpy), floor, np.finfo(float).tiny)
        advective = float(np.sum(h.advective_heat_rate_per_depth))
        identity_terms = (abs(source) + abs(conductive) + abs(advective))
        identity = abs(source + conductive - advective) / max(identity_terms, np.finfo(float).tiny)
        split = abs(advective - enthalpy - h.velocity_divergence_heat_rate_per_depth
                    - h.interior_jump_heat_rate_per_depth) / max(abs(advective) + abs(enthalpy), np.finfo(float).tiny)
        return {"source": source, "conductive_in": conductive, "enthalpy_outflow": enthalpy,
                "relative_energy_balance": abs(source + conductive - enthalpy) / scale, "rounding_floor": floor,
                "velocity_divergence": float(h.velocity_divergence_heat_rate_per_depth),
                "interior_jump": float(h.interior_jump_heat_rate_per_depth),
                "heat_rate_identity": identity, "advective_identity": split}

    def entering_deviation(self, flows) -> dict:
        """``{tag: share}``: how far the heat that enters through the elements of each inlet of ``freed_inlets`` is from
        that of its prescribed temperature, summed without sign over the elements, as a share of the run's largest heat
        rate."""
        largest = self.largest_heat_rate()
        return {t: flows[t]["entering_deviation"] / largest for t in self.freed_inlets() if t in flows}

    def inlet_heat(self, tags) -> dict:
        """``{tag: {"solid": heat, "fluid": heat}}``: what the prescribed temperature of each tag puts into the solid that it
        also holds (the residual of the solids' own elements), and the rest, into the fluid."""
        from .conjugate_common import heat_into_solids, sides_held
        prep, h = self.prepared, self.heat
        by_name, names = self.heat_by_tag(), {t: b for b, t in getattr(prep, "tag_of", {}).items()}
        holding, into = [t for t in tags if all(sides_held(self.mesh, t, prep.fluid_regions, self.dimension))], {}
        if holding:
            into = self.heat_by_tag(heat_into_solids(self.mesh, h.temperature, h.element_order, prep.heat_kwargs,
                                                     prep.fluid_regions, self.dimension))
        solid = {t: into[names.get(t, t)] if t in holding else 0.0 for t in tags}
        return {t: {"solid": solid[t], "fluid": by_name[names.get(t, t)] - solid[t]} for t in tags}

    def inlet_conduction(self, flows) -> dict:
        """``{tag: {"solid": (heat put in, share), "fluid": (heat put in, share)}}``: the boundaries where fluid enters whose
        prescribed temperature conducts more than ``HELD_SOLID_SHARE`` of the run's largest heat rate through a solid it
        also holds, or ``INLET_FLUID_SHARE`` through the fluid. Each part is there when it passes its own limit."""
        parts = self.inlet_heat([t for t in self.prepared.heat_kwargs["prescribed_temperature"]
                                 if t in flows and flows[t]["flow"] < -self.floor(flows)])
        largest = max(self.largest_heat_rate(), *(abs(v) for p in parts.values() for v in p.values()), 0.0)
        limits = {"solid": HELD_SOLID_SHARE, "fluid": INLET_FLUID_SHARE}
        out = {t: {k: (v, abs(v) / largest) for k, v in p.items() if abs(v) >= limits[k] * largest} for t, p in parts.items()}
        return {t: p for t, p in out.items() if p}

    def inlet_notes(self, flows, path) -> list:
        """``W-INLET-TEMPERATURE`` and ``W-INLET-CONDUCTION`` of the entry at ``path``."""
        from physmat.units import Diagnostic
        notes = []
        for tag, share in self.entering_deviation(flows).items():
            if share > ENERGY_BALANCE_LIMIT:
                words = inlet_words(share, self.largest_heat_rate(), "the run's largest heat rate", self.heat_rate_unit,
                                    self.heat.temperature)
                notes.append(Diagnostic("W-INLET-TEMPERATURE", f"{path}.prescribed_temperature.{tag}",
                                        f"the fluid enters through {tag!r} partly at the temperature of the solid beside it: "
                                        f"the heat it brings is off that of its prescribed_temperature by {words}"))
        def told(rate, share):
            return ("takes", "out of") if rate < 0 else ("gives", "into"), (
                f"{abs(rate):.3g} {self.heat_rate_unit}, {100 * share:.2g} % of the largest heat rate")
        for tag, parts in self.inlet_conduction(flows).items():
            text = ""
            if "solid" in parts:
                (verb, way), heat = told(*parts["solid"])
                text = (f"fluid enters through {tag!r}, whose prescribed_temperature also holds the solid that ends there: it "
                        f"{verb} {heat}, {way} the solid. If only the entering fluid has this temperature, name the fluid's part "
                        "of the boundary")
            if "fluid" in parts:
                (verb, _way), heat = told(*parts["fluid"])
                text += (f". It also {verb} " if text else f"the prescribed_temperature of the inlet {tag!r} {verb} ") + (
                    f"{heat}, by conduction through the entering fluid: the heated part is too close to the inlet. Start the duct "
                    "before the solid, so that the fluid enters where nothing is heated")
            notes.append(Diagnostic("W-INLET-CONDUCTION", f"{path}.prescribed_temperature.{tag}", text))
        return notes

    def _rate(self, name):
        return getattr(self.heat, name)

    def flow_tags(self) -> set:
        """The names the document gives a flow condition (a traction or a prescribed velocity), the interface left out."""
        kwargs = getattr(self.prepared, "flow_kwargs", None) or self.prepared.kwargs
        return (set(kwargs.get("traction") or {}) | set(kwargs.get("prescribed_velocity") or {})) - {INTERFACE}

    def named_flows(self, flows) -> dict:
        """``named_edge_flows`` of this result."""
        return named_edge_flows(self.flow, self.flow_tags(), set(self.prepared.heat_kwargs["prescribed_temperature"]))

    def backflow(self, flows) -> dict:
        """Amendment A1: the boundaries through which fluid enters where no prescribed temperature is given, judged on
        the edges of the names with a flow condition (a geometry side around selections is judged through them)."""
        floor = self.floor(flows)
        out = {}
        for tag, v in self.named_flows(flows).items():
            if v["inflow"] > floor:
                out[tag] = {"inflow": v["inflow"], "share": v["inflow"] / (v["inflow"] + v["outflow"])}
        return out

    @flow2d.duct_kept
    def duct_flow(self):
        """``{"shape", "hydraulic_diameter", "mean_speed", "reynolds_number"}`` in SI when the fluid sub-mesh is a
        straight duct of one fluid with a mass density (flow2d.duct_of, its walls the interface and the borders at
        rest), else None. The mean speed is that of the solved flow through the inflow end (Simpson's rule, exact for
        the P2 velocity) over the area; Re = rho v D_h / mu. Shared with thermal.transient_conjugate2d; None in 3D
        (duct_of reads a rectangle)."""
        if self.dimension != 2:
            return None
        prep = self.prepared
        materials = self.doc.si["materials"]
        fluids = {prep.region_materials[r] for r in prep.fluid_regions}
        if len(fluids) != 1 or "mass_density" not in materials[next(iter(fluids))]:
            return None
        fluid = materials[next(iter(fluids))]
        mesh = prep.fluid_mesh
        duct = flow2d.duct_of(mesh, fluid_velocities(self.doc, mesh), False)
        if duct is None:
            return None
        shape, diameter, area, inflow = duct
        nodes = np.asarray(self.flow.mesh.nodes, dtype=float)
        velocity = np.asarray(self.flow.velocity, dtype=float)
        a, b = nodes[inflow[:, 0]], nodes[inflow[:, 1]]
        along = int(np.argmax(np.abs(a - b).max(axis=0)))
        middle = {tuple(sorted(e)): len(nodes) + i for i, e in enumerate(np.asarray(self.flow.edges).tolist())}
        points = np.stack([inflow[:, 0], [middle[tuple(sorted(e))] for e in inflow.tolist()], inflow[:, 1]])
        u = velocity[points, 1 - along]
        flow = float(np.sum(np.abs(a - b)[:, along] * (u[0] + 4.0 * u[1] + u[2]) / 6.0))
        speed = abs(flow) / area
        return {"shape": shape, "hydraulic_diameter": diameter, "mean_speed": speed,
                "reynolds_number": float(fluid["mass_density"]) * speed * diameter / float(fluid["dynamic_viscosity"])}

    def laminar_notes(self, path) -> list:
        """``W-LAMINAR-LIMIT`` at ``path`` when ``duct_flow``'s Reynolds number is above flow2d.LAMINAR_LIMIT."""
        from physmat.units import Diagnostic
        duct = self.duct_flow()
        if duct is None or not duct["reynolds_number"] > flow2d.LAMINAR_LIMIT:
            return []
        return [Diagnostic("W-LAMINAR-LIMIT", path,
                           f"the Reynolds number of this {duct['shape']} is {duct['reynolds_number']:.4g} (mean "
                           f"speed {duct['mean_speed']:.4g} m/s, hydraulic diameter "
                           f"{duct['hydraulic_diameter']:.4g} m), above {flow2d.LAMINAR_LIMIT:g}, where the real "
                           "flow is usually turbulent: the laminar flow solved here and the heat it carries may "
                           "not be the real ones (a turbulent flow mixes faster and cools the walls more)")]

    def duct_flow_summary(self):
        """The summary's ``duct_flow``: ``duct_flow`` with units and the laminar limit, or None."""
        vo = results_common.value_object
        duct = self.duct_flow()
        return None if duct is None else {
            "shape": duct["shape"], "hydraulic_diameter": vo(duct["hydraulic_diameter"], "hydraulic_diameter"),
            "mean_speed": vo(duct["mean_speed"], "velocity"),
            "reynolds_number": vo(duct["reynolds_number"], "reynolds_number"),
            "laminar_limit": vo(flow2d.LAMINAR_LIMIT, "reynolds_number")}

    def flag_convection_corner(self):
        """``W-CONVECTION-CORNER`` of the heat solve."""
        from . import convection_corner
        T = np.asarray(self.heat.temperature, dtype=float)
        midpoint = (convection_corner.midpoints(self.heat.edges, len(self.mesh.nodes), T)
                    if self.heat.element_order == 2 else None)
        convection_corner.flag(self.doc, self.mesh, self.prepared.heat_kwargs, T, midpoint=midpoint)

    def add_warnings(self):
        from physmat.units import Diagnostic
        self.flag_convection_corner()
        name, p, path = common.entry(self.doc)
        h = self.heat
        pe = np.asarray(h.peclet_number)
        regions = np.asarray(self.mesh.regions)
        top = int(np.argmax(pe)) if len(pe) else 0
        largest = float(pe[top]) if len(pe) else 0.0
        where = self.mesh.region_names[int(regions[top])] if len(pe) else None
        notes = []
        if largest > PECLET_LIMIT and h.stabilization == "none":
            notes.append(Diagnostic("W-CELL-PECLET-UNSTABILIZED", f"{path}.stabilization",
                                    f"the largest cell Peclet number is {largest:.3g} (region {where!r}) without "
                                    "stabilization; the engine's temperature oscillates once it exceeds about 1 near a "
                                    "layer: use stabilization \"supg\" or a smaller element_size"))
        if largest > PECLET_LIMIT and h.element_order == 1 and h.stabilization == "supg":
            notes.append(Diagnostic("W-CELL-PECLET-P1-SUPG", f"{path}.element_order",
                                    f"the largest cell Peclet number is {largest:.3g} (region {where!r}); P1 with SUPG "
                                    "loses accuracy where the temperature has curvature at cell Peclet numbers above "
                                    "1: use element_order 2 or a smaller element_size"))
        flows = self.boundary_flows()
        imbalance = float(self.energy_balance(flows)["relative_energy_balance"])
        if imbalance > ENERGY_BALANCE_LIMIT:
            notes.append(Diagnostic("W-ENERGY-BALANCE", "mesh.element_size",
                                    f"the relative energy balance is {imbalance:.3g}, above {ENERGY_BALANCE_LIMIT:g}: "
                                    "the heat entering and leaving disagree by that share, so the mesh is too coarse "
                                    "for this flow; solve again on a finer mesh (a smaller element_size) and compare "
                                    "the temperatures"))
        notes += self.inlet_notes(flows, path)
        notes += self.laminar_notes(path)
        notes += flow2d.flow_rate_notes(self.prescribed_flow(flows), f"{path}.flow", self.flow_rate_unit)
        corners = self.flow_corners(flows)
        share = self.pressure_drop_mesh_share(flows, corners)
        if not share <= PRESSURE_DROP_MESH_SHARE:                       # also a share that is not a number
            fast = max(c["cell_reynolds_number"] for c in corners.values())
            notes.append(Diagnostic("W-PRESSURE-DROP-MESH", f"{path}.flow.prescribed_velocity",
                                    f"the mean pressure on {', '.join(map(repr, corners))}, and so the pressure drop, has no "
                                    "limit as the mesh is refined: the prescribed velocity jumps where it meets a wall. A mesh "
                                    f"of half the element size changes the pressure drop by about {100 * share:.2g} %, and each "
                                    "further one again" + (f" (inertia included: U h/nu is {fast:.2g} there, and the slow-flow "
                                    "value of the summary is a lower estimate)" if fast > 1 else "")
                                    + ". Take the pressure gradient from the pressure in the duct, away from the inlet"))
        if self.temperature_outside_data:
            notes.append(Diagnostic("W-TEMPERATURE-OUTSIDE-DATA", "mesh.element_size", self.temperature_outside_data))
        for tag, v in self.backflow(flows).items():
            notes.append(Diagnostic("W-BACKFLOW-TEMPERATURE", f"{path}.flow",
                                    f"fluid enters through {tag!r} ({v['share']:.3g} of its flow) and {tag!r} has no "
                                    "prescribed_temperature: the temperature of the entering fluid there is what the "
                                    "outflow condition (zero conductive flux) gives, not a value you chose"))
        self.warnings = notes = [self.in_document_names(d) for d in notes]
        forget(self.doc, "W-TEMPERATURE-OUTSIDE-DATA")                         # of an earlier run of this document
        self.doc.diagnostics.extend(notes)

    def in_document_names(self, note):
        """The diagnostic with the document's boundary names; in 2D they are the mesh's."""
        return note

    def result_lines(self) -> list:
        flows = self.boundary_flows()
        balance = self.energy_balance(flows)
        temps = self.region_temperatures()
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles "
                 f"({self.prepared.split} corner triangle(s) split); flow on {', '.join(self.prepared.fluid_regions)} "
                 f"({self.prepared.flow_model}); temperature P{self.heat.element_order}, {self.heat.stabilization}",
                 "temperature: " + "; ".join(f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K (mean {v['mean']:.6g})"
                                             for r, v in temps.items()),
                 f"energy: source {balance['source']:.6g} W/m, conductive in {balance['conductive_in']:.6g} W/m, "
                 f"enthalpy out {balance['enthalpy_outflow']:.6g} W/m (relative balance "
                 f"{balance['relative_energy_balance']:.3g})",
                 f"pressure drop {self.pressure_drop(flows):.6g} Pa; largest cell Peclet number "
                 f"{float(np.max(self.heat.peclet_number)):.4g}"]
        return lines

    @staticmethod
    def floor(flows) -> float:
        """A net flow below this is round-off on a wall (BACKFLOW_FLOOR of the largest boundary throughput)."""
        return BACKFLOW_FLOOR * max([abs(v["inflow"]) + abs(v["outflow"]) for v in flows.values()]
                                    + [np.finfo(float).tiny])

    def pressure_drop(self, flows) -> float:
        """Flow-rate weighted mean pressure of the inflow boundaries minus that of the outflow boundaries."""
        floor = self.floor(flows)
        inlets = {t: v for t, v in flows.items() if v["flow"] < -floor and t != INTERFACE}
        outlets = {t: v for t, v in flows.items() if v["flow"] > floor and t != INTERFACE}
        if not inlets or not outlets:
            return 0.0

        def mean(group):
            weight = sum(abs(v["flow"]) for v in group.values())
            return sum(abs(v["flow"]) * v["mean_pressure"] for v in group.values()) / weight
        return mean(inlets) - mean(outlets)

    def corner_pressures(self) -> dict:
        """``{tag: {"per_halving", "estimate" (Pa), "cell_reynolds_number"}}`` of the boundaries whose prescribed velocity
        jumps at a corner of the fluid (``corner_pressure``)."""
        from .corner_pressure import corners_2d
        prep = self.prepared
        return corners_2d(prep.fluid_mesh, _exterior_edges(prep.fluid_mesh.triangles),
                          fluid_velocities(self.doc, prep.fluid_mesh), lambda value, point: flow2d._values(value, point)[0],
                          prep.flow_kwargs["dynamic_viscosity"], prep.flow_kwargs.get("mass_density"))

    def flow_corners(self, flows) -> dict:
        """``corner_pressures`` of the named boundaries that carry a net flow."""
        return {t: c for t, c in self.corner_pressures().items() if t in flows and abs(flows[t]["flow"]) > self.floor(flows)}

    def pressure_drop_mesh_share(self, flows, corners) -> float:
        """The estimated change of the pressure drop by one halving of the mesh, over the pressure drop."""
        floor, change = self.floor(flows), 0.0
        for sign in (-1.0, 1.0):
            group = {t: abs(v["flow"]) for t, v in flows.items() if sign * v["flow"] > floor and t != INTERFACE}
            change += sum(q * abs(corners[t]["estimate"]) for t, q in group.items() if t in corners) / (sum(group.values())
                                                                                                       or 1.0)
        return change / max(abs(self.pressure_drop(flows)), np.finfo(float).tiny)

    def pressure_corner_values(self, flows) -> dict:
        """The summary's ``mesh_dependent_mean_pressure``, of the boundaries that carry a net flow."""
        names = {t: b for b, t in getattr(self.prepared, "tag_of", {}).items()}
        return {names.get(t, t): {"slow_flow_change_per_halving": results_common.value_object(c["per_halving"], "pressure"),
                                  "cell_reynolds_number": c["cell_reynolds_number"]}
                for t, c in self.flow_corners(flows).items()}

    def arrays(self) -> dict:
        h = self.heat
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "temperature": np.asarray(h.temperature, dtype=float),
               "heat_flux": np.asarray(h.heat_flux, dtype=float),
               "cell_peclet_number": np.asarray(h.peclet_number, dtype=float),
               "flow_triangles": np.asarray(self.flow.mesh.triangles, dtype=np.int64),
               "flow_node_to_node": np.asarray(self.flow_node_map(), dtype=np.int64),
               "flow_edges": np.asarray(self.flow.edges, dtype=np.int64),
               "velocity": np.asarray(self.flow.velocity, dtype=float),
               "pressure": np.asarray(self.flow.pressure, dtype=float)}
        if h.element_order == 2:
            out["edges"] = np.asarray(h.edges, dtype=np.int64)
        return out

    def field_specs(self) -> dict:
        h = self.heat
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        nt = len(h.temperature)
        fn, fm, fe = len(self.flow.mesh.nodes), len(self.flow.mesh.triangles), len(self.flow.edges)
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                      "components": ["x", "y"]},
                 "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                 "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                 "temperature": {"quantity": "temperature",
                                 "location": "nodes" if h.element_order == 1 else "p2_nodes_then_edge_midpoints",
                                 "shape": [nt]},
                 "heat_flux": {"quantity": "heat_flux", "location": "triangle_centroids", "shape": [m, 2],
                               "components": ["x", "y"]},
                 "cell_peclet_number": {"quantity": "cell_peclet_number", "location": "triangle_centroids", "shape": [m]},
                 "flow_triangles": {"quantity": None, "location": "flow_triangle_connectivity", "shape": [fm, 3]},
                 "flow_node_to_node": {"quantity": None, "location": "flow_nodes", "shape": [fn]},
                 "flow_edges": {"quantity": None, "location": "flow_edge_connectivity", "shape": [fe, 2]},
                 "velocity": {"quantity": "velocity", "location": "flow_p2_nodes_then_edge_midpoints",
                              "shape": [fn + fe, 2], "components": ["x", "y"]},
                 "pressure": {"quantity": "pressure", "location": "flow_nodes", "shape": [fn]}}
        if h.element_order == 2:
            specs["edges"] = {"quantity": None, "location": "edge_connectivity", "shape": [len(h.edges), 2]}
        return specs

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        prep = self.prepared
        flows = self.boundary_flows()
        balance = self.energy_balance(flows)
        backflow = self.backflow(flows)
        pe = np.asarray(self.heat.peclet_number)
        regions = np.asarray(self.mesh.regions)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": prep.region_materials[r],
                               "role": "fluid" if r in prep.fluid_regions else "solid",
                               "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "flow_nodes": int(len(self.flow.mesh.nodes)), "boundary_tags": sorted(self.mesh.boundary_edges)},
               "flow_model": prep.flow_model, "element_order": int(self.heat.element_order),
               "stabilization": self.heat.stabilization,
               "split_corner_triangles": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "temperature_by_region": {r: {k: vo(v, "temperature") for k, v in t.items()}
                                         for r, t in self.region_temperatures().items()},
               "inward_heat_rate_per_depth": {t: vo(v, "heat_rate_per_depth") for t, v in self.heat_by_tag().items()},
               "outward_enthalpy_flow_per_depth": {t: vo(v["enthalpy_flow"], "heat_rate_per_depth")
                                                   for t, v in flows.items() if t != INTERFACE},
               "energy_balance": {"source_per_depth": vo(balance["source"], "heat_rate_per_depth"),
                                  "conductive_in_per_depth": vo(balance["conductive_in"], "heat_rate_per_depth"),
                                  "enthalpy_outflow_per_depth": vo(balance["enthalpy_outflow"], "heat_rate_per_depth"),
                                  "velocity_divergence_per_depth": vo(balance["velocity_divergence"],
                                                                      "heat_rate_per_depth"),
                                  "interior_jump_per_depth": vo(balance["interior_jump"], "heat_rate_per_depth"),
                                  "relative_energy_balance": balance["relative_energy_balance"],
                                  "rounding_floor_per_depth": vo(balance["rounding_floor"], "heat_rate_per_depth"),
                                  "heat_rate_identity": balance["heat_rate_identity"],
                                  "advective_identity": balance["advective_identity"]},
               "solid_to_fluid_heat_rate_per_depth": {}, "solid_balance": {},
               "volumetric_flow_rate_per_depth": {t: vo(v["flow"], "volumetric_flow_rate_per_depth")
                                                  for t, v in flows.items() if t != INTERFACE},
               "prescribed_flow": flow2d.flow_rate_values(self.prescribed_flow(flows)),
               "mean_pressure": {t: vo(v["mean_pressure"], "pressure") for t, v in flows.items() if t != INTERFACE},
               "pressure_drop": vo(self.pressure_drop(flows), "pressure"),
               "mesh_dependent_mean_pressure": self.pressure_corner_values(flows),
               "mixing_cup_temperature": {}, "backflow": {t: {"inflow_per_depth": vo(v["inflow"],
                                                                                    "volumetric_flow_rate_per_depth"),
                                                             "share": v["share"]} for t, v in backflow.items()},
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0,
               "maximum_cell_peclet_number_by_region": {r: float(pe[regions == i].max())
                                                        for i, r in enumerate(self.mesh.region_names)
                                                        if np.any(regions == i)},
               "duct_flow": self.duct_flow_summary()}
        for tag, v in flows.items():
            if tag != INTERFACE and v["flow"] > self.floor(flows) and v["rho_c_flow"] != 0:
                out["mixing_cup_temperature"][tag] = vo(v["enthalpy_flow"] / v["rho_c_flow"], "temperature")
        notes = {t: "defined with the net flow (int rho_c T u.n / int rho_c u.n); fluid also enters here"
                 for t in backflow if t in out["mixing_cup_temperature"]}
        if notes:
            out["mixing_cup_temperature_note"] = notes
        from .conjugate_common import solid_balances
        for r, b in solid_balances(self.mesh, self.heat.temperature, self.heat.element_order, prep.heat_kwargs,
                                   prep.fluid_regions, 2).items():
            out["solid_to_fluid_heat_rate_per_depth"][r] = vo(b["to_fluid"], "heat_rate_per_depth")
            out["solid_balance"][r] = {"source_per_depth": vo(b["source"], "heat_rate_per_depth"),
                                       "exterior_intake_per_depth": vo(b["exterior_intake"], "heat_rate_per_depth"),
                                       "to_fluid_per_depth": vo(b["to_fluid"], "heat_rate_per_depth"),
                                       "to_other_solids_per_depth": {o: vo(v, "heat_rate_per_depth")
                                                                     for o, v in b["to_other_solids"].items()},
                                       "relative_balance": b["relative_balance"]}
        from .conjugate_common import (
            HEAT_TRANSFER_COEFFICIENT_DEFINITION,
            interface_readouts,
            interface_summary,
            interface_walls,
        )
        walls = interface_walls(self.mesh, self.heat.temperature, self.heat.element_order, prep.fluid_regions, 2)
        inlet, outlet, entering = self.mixing_cups()
        to_fluid = {r: v["value"] for r, v in out["solid_to_fluid_heat_rate_per_depth"].items()}
        out["interface_by_solid"] = interface_summary(interface_readouts(walls, to_fluid, inlet, outlet, entering), 2, vo)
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

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT), metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    flow = p["flow"]
    shown = common.shown
    flows = "; ".join(f"{t} {shown(doc, f'{path}.flow.prescribed_velocity.{t}')}" for t in flow["prescribed_velocity"])
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, steady conjugate heat; flow first ({flow.get('model', FLOW_MODELS[0])} on the "
            "fluid regions, interface no-slip), then the temperature on every region (one way)\n"
            f"  prescribed velocity {flows}\n"
            f"  temperature P{p.get('element_order', 2)}, stabilization {p.get('stabilization', 'supg')}; "
            f"element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa), heat rates per boundary, energy balance, "
            "pressure drop, cell Peclet number")


def _coupling_prepare(doc, name):
    from types import SimpleNamespace
    return SimpleNamespace(view=doc.views[name], mesh=None, triangle_regions=None)               # nothing comes in


def _coupling_solve(state, _inputs, verbose):
    """The view's solve, as a single run does it. The ``temperature`` output is the node temperature (K) on the solid part of the
    mesh: the vertices only, also of a P2 temperature."""
    from galerkin.conjugate_heat import region_submesh
    from galerkin.coupling import Field
    result = run(state.view, verbose)
    mesh, fluids = result.mesh, result.prepared.fluid_regions
    solids = [r for r in mesh.region_names if r not in fluids]
    chosen = np.isin(np.asarray(mesh.regions), [mesh.region_names.index(r) for r in solids])
    kept = np.unique(np.asarray(mesh.triangles)[chosen])                 # the part keeps the nodes in this order
    return result, {"temperature": Field(region_submesh(mesh, solids, INTERFACE), result.temperature[kept], location="node",
                                         unit="K", name="temperature")}


def _coupling_check(view, _name, _coupled, materials):
    """A single-physics document refuses a fluid's expansion coefficient; here the structure reads it, which takes it out of this
    view, so it is looked for in the whole document's materials."""
    from physmat.units import Diagnostic
    for material in sorted(fluid_materials(view)):
        if "linear_expansion_coefficient" in (materials.get(material) or {}):
            where = f"materials.{material}.linear_expansion_coefficient"
            yield Diagnostic("E-CONTRACT", where, f"{where}: buoyancy (Boussinesq) is not modelled; {LIMITS}")


def _coupling():
    """``thermal.conjugate2d`` in a multiphysics document: it gives the temperature of its solids and takes nothing."""
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=_coupling_prepare, solve=_coupling_solve, check=_coupling_check,
                        ignored_mesh_keys=frozenset({"grading"}), outputs=frozenset({"temperature"}), solid_part=True)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="thermal.conjugate2d", types=frozenset({TYPE}), precedence=69,
    validate=validate, run=run, summary=summary_text, result_types=(ConjugateRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a conjugate heat stage; use run(document)", slots=conjugate_heat_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03, coupling=_coupling()))
