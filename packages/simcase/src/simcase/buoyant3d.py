# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.buoyant3d``: steady laminar natural convection (Boussinesq) in fluid regions, with heat conduction in
solid regions, solved together, in 3D.

The 3D form of ``thermal.buoyant2d`` (see that module: its keys, meanings, defaults, refusals, warnings and
summary), on the geometry, mesh and boundary route of ``thermal.conjugate3d``: one ``3d`` component meshed by the
required ``mesh.element_size`` (``thermal3d.build``: the ``layers`` extrude route, meshloom or the builder shapes),
boundary names as the 3D heat and flow kinds take them (an extrude side, a tag, a selection, a builder part),
fluid corner tetrahedra split at their centroid, and the reserved fluid–solid wall ``interface``. One physics
entry, solved by ``galerkin.buoyant_flow3d.solve_buoyant_flow_3d``: Taylor–Hood flow on the fluid regions (each
part that shares no face with another has its own pressure level), P2 temperature on every region, one Newton
system with gravity continuation. Heat rates are totals in W.

The linear solver is chosen by size, with no document key: sparse LU (``"direct"``) up to ``DIRECT_LIMIT``
unknowns, flexible GMRES (``"gmres"``, which needs PyAMG, ``galerkin[amg]``) above it up to the engine's iterative
limit. Both limits are the engine's own (``galerkin.buoyant_flow3d.MAX_DIRECT_UNKNOWNS`` and
``MAX_ITERATIVE_UNKNOWNS``, set by its G10 size rows). See docs/packages/simcase/buoyant_flow3d.md.
"""

from __future__ import annotations

import importlib.util
import time
from dataclasses import dataclass

import numpy as np
from galerkin import buoyant_flow3d as _engine

from . import buoyant2d as b2
from . import conjugate_heat2d as c2
from . import conjugate_heat3d as c3
from . import em_axisymmetric as common
from . import flow3d
from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "thermal.buoyant3d"
RESULT_FORMAT = "thermal.buoyant3d-result-v1"
FIELD_LAYOUT = "buoyant3d-p2-temperature-taylor-hood-flow-v1"
INTERFACE = c3.INTERFACE
BETA_KEY = b2.BETA_KEY
HEAT_BOUNDARY_KEYS = c3.HEAT_BOUNDARY_KEYS
#: the engine's defaults (galerkin.buoyant_flow3d)
LOAD_STEPS, ITERATIONS = b2.LOAD_STEPS, b2.ITERATIONS
ENERGY_BALANCE_LIMIT = b2.ENERGY_BALANCE_LIMIT
LIBRARY_TEMPERATURE_NOTE = b2.LIBRARY_TEMPERATURE_NOTE
SOLID_NOTE_KEYS = b2.SOLID_NOTE_KEYS
#: up to this many coupled unknowns the kind solves with "direct", above it with "gmres": the engine's direct limit
#: (galerkin.buoyant_flow3d.MAX_DIRECT_UNKNOWNS), the largest "direct" size its G10 rows measured within 13 GiB and
#: 60 minutes. G10 did not measure where "gmres" becomes the faster one: at this size it already was
DIRECT_LIMIT = _engine.MAX_DIRECT_UNKNOWNS
#: the peak memory of the "direct" solve at DIRECT_LIMIT unknowns (GiB, the engine's G10 row: the side-heated cube at
#: n = 12)
DIRECT_MEMORY_GIB = 6.06
#: the Nusselt number is reported only when the hot plane takes in and the cold plane gives off at least this share
#: of all the heat entering and leaving
NUSSELT_SHARE = 0.999
#: two face sets are one plane, and two planes parallel, within this share of the domain's extent
PLANE_TOLERANCE = 1e-9

LIMITS = ("constant properties at the reference temperature, laminar, steady, Boussinesq buoyancy, 3d "
          "(thermal.buoyant3d solves the flow and the heat together)")
REFUSED = dict(b2.REFUSED)


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def buoyant3d_slots():
    """The physics slots of the 3D buoyant flow entry (``simcase.slots``), data only: those of
    ``thermal.buoyant2d`` under this type (``buoyant2d.buoyant_slots``), the vectors with three entries."""
    return b2.buoyant_slots(type_name=TYPE, limits=LIMITS)


def _refuse_03(tree):
    """A thermal.buoyant3d document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return "geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d"
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{TYPE} takes a 3d component (a 2d component is thermal.buoyant2d's)")
    return None


# ----------------------------------------------------------------------------- validation

def fluid_materials(doc) -> set:
    return c2.fluid_materials(doc)


def _names(p):
    """``[(group, key, name)]`` of every boundary name of the entry, flow first."""
    return c3._names(p)


def validate(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = flow3d._entry(doc)
    if not doc.is_version_1:
        _refuse(f"{TYPE} takes a version 1 geometry block with one 3d component", "geometry")
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE} (for example "2 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, TYPE)
    comp = doc.component
    if INTERFACE in plan.tags or INTERFACE in (comp.selections or {}) or INTERFACE in (comp.boundary_tags or {}):
        _refuse(f"geometry: a boundary named {INTERFACE!r} is the fluid–solid wall {TYPE} adds; rename it",
                "geometry", "E-CONTRACT")
    materials = doc.si.get("materials") or {}
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        if "thermal_conductivity" not in materials[mname]:
            _refuse(f"{where}.thermal_conductivity: required by {TYPE} for every material",
                    f"{where}.thermal_conductivity", "E-PROPERTY-MISSING")
    used = list(dict.fromkeys(plan.regions.values()))
    fluids = [m for m in used if m in fluid_materials(doc)]
    if not fluids:
        _refuse(f"materials: {TYPE} needs a fluid region (a material with dynamic_viscosity)", "materials",
                "E-PROPERTY-MISSING")
    t_ref = float(p["reference_temperature"])
    for m in fluids:
        rec = materials[m]
        for key in ("mass_density", BETA_KEY):
            if key not in rec:
                hint = f"; {b2._ideal_gas_hint(t_ref)}" if key == BETA_KEY else ""
                _refuse(f"materials.{m}.{key}: the fluid {m!r} (it gives dynamic_viscosity) needs {key} for "
                        f"{TYPE}{hint}", f"materials.{m}.{key}", "E-PROPERTY-MISSING")
        if "volumetric_heat_capacity" not in rec and "specific_heat_capacity" not in rec:
            _refuse(f"materials.{m}.volumetric_heat_capacity: the fluid {m!r} needs volumetric_heat_capacity, or "
                    f"specific_heat_capacity (with its mass_density), for {TYPE}",
                    f"materials.{m}.volumetric_heat_capacity", "E-PROPERTY-MISSING")
        if "volumetric_heat_capacity" in rec and "specific_heat_capacity" in rec:
            _refuse(f"materials.{m}: give volumetric_heat_capacity or specific_heat_capacity, not both (they "
                    "would define rho c_p twice)", f"materials.{m}.specific_heat_capacity", "E-CONTRACT")
        for key in ("linear_expansion_coefficient", "volumetric_expansion_coefficient"):
            if key in rec:
                _refuse(f"materials.{m}.{key}: the buoyancy of a fluid takes {BETA_KEY} (beta = -(1/rho) "
                        f"drho/dT at constant pressure); {b2._ideal_gas_hint(t_ref)}", f"materials.{m}.{key}")
        if isinstance(rec.get(BETA_KEY), dict):
            _refuse(f"materials.{m}.{BETA_KEY}: one number (physmat gives no expansion coefficient of a fluid); "
                    f"{b2._ideal_gas_hint(t_ref)}", f"materials.{m}.{BETA_KEY}")
    for m in used:
        if m not in fluids:
            rec = materials.get(m) or {}
            if BETA_KEY in rec:     # a gas whose viscosity was left out would be solved as a solid
                at = f"materials.{m}.dynamic_viscosity"
                _refuse(f"{at}: {m!r} gives {BETA_KEY} but no dynamic_viscosity; without it {m!r} is a solid "
                        f"here (conduction only, no flow). Give dynamic_viscosity to make it a fluid, or drop "
                        f"{BETA_KEY} from a solid", at, "E-PROPERTY-MISSING")
            c2._constant(doc, m, "thermal_conductivity", TYPE)
    b2.material_values(doc, used, set(fluids), t_ref, TYPE)      # refuses a table outside its range
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        t3.source_keys(comp, plan.route, set(plan.regions), plan.complex, source, path)
    flow = p["flow"]
    owner = {}
    for group, key, boundary in _names(p):
        at = f"{path}.flow.{key}.{boundary}" if group == "flow" else f"{path}.{key}.{boundary}"
        if boundary == INTERFACE:
            _refuse(f"{at}: {INTERFACE!r} is the fluid–solid wall {TYPE} adds; it takes no data", at)
        m3._check_name(plan, comp, boundary, at, "A boundary of this kind")
        mine = (group, boundary)
        if group == "flow":
            if mine in owner:
                _refuse(f"{at}: {boundary!r} is also in {owner[mine]}; give each boundary one condition", at)
            owner[mine] = key
            flow3d._vector3(flow[key][boundary], at, key)
    if flow.get("body_force_density") is not None:
        flow3d._vector3(flow["body_force_density"], f"{path}.flow.body_force_density", "body_force_density")
    flow3d._vector3(p["gravitational_acceleration"], f"{path}.gravitational_acceleration",
                    "gravitational_acceleration")
    for key, low in (("load_step_count", 1), ("iteration_limit", 1)):
        value = p.get(key)
        if value is not None and (isinstance(value, bool) or int(value) != value or value < low):
            _refuse(f"{path}.{key}: a whole number >= {low}", f"{path}.{key}", "E-DOMAIN")
    prescribed = p.get("prescribed_temperature") or {}
    convection = p.get("convection") or {}
    flux = p.get("inward_heat_flux") or {}
    if not prescribed and not any(c["heat_transfer_coefficient"] > 0 for c in convection.values()):
        _refuse("a steady region document requires a prescribed-temperature or positive-convection anchor; pure "
                "Neumann is unsupported", f"{path}.prescribed_temperature", "E-KEY-MISSING")
    overlap = sorted(set(prescribed) & (set(flux) | set(convection)))
    if overlap:
        key = "inward_heat_flux" if overlap[0] in flux else "convection"
        _refuse(f"{path}: natural condition overlaps a fully prescribed-temperature face",
                f"{path}.{key}.{overlap[0]}")
    if plan.route == "extrude":
        c2._refuse_inlet_without_temperature(p, path, c3.SIDE_NORMALS)
    for tag in sorted(plan.tags - set(prescribed) - set(convection) - set(flux)):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"boundary {tag} has no heat condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}} (it is steady)', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- preparing and solving

@dataclass
class Prepared:
    """What the solve of one document reads: the split, tagged mesh and the engine's keyword arguments."""
    mesh: object
    route: str
    region_materials: dict
    fluid_regions: list
    fluid_mesh: object
    kwargs: dict
    material_values: dict
    corner_points_taken_from: dict
    tag_of: dict
    split: int
    unknowns: int
    solver: str
    solver_reason: str
    mesh_seconds: float
    notes: list
    #: ``flow3d.requested_flow`` of the document's prescribed velocities, by face tag (``W-PRESCRIBED-FLOW``)
    requested_flow: dict

    @property
    def held_temperatures(self):
        """The engine's ``prescribed_temperature``: the coupled solve holds every point of a held boundary, so the
        post-processing of ``thermal.conjugate3d`` divides its heat as written."""
        return self.kwargs["prescribed_temperature"] or {}

    @property
    def heat_kwargs(self):
        """The heat data in the form ``thermal.conjugate3d``'s post-processing reads."""
        k = self.kwargs
        return {"thermal_conductivity": k["thermal_conductivity"], "volumetric_heat_capacity":
                k["volumetric_heat_capacity"], "prescribed_temperature": k["prescribed_temperature"] or {},
                "heat_source_density": k["heat_source_density"], "inward_heat_flux": k["inward_heat_flux"],
                "convection": k["convection"], "element_order": 2, "stabilization": k["stabilization"]}


def pyamg_available() -> bool:
    """Whether PyAMG is installed (``galerkin[amg]``), which ``solver="gmres"`` needs."""
    return importlib.util.find_spec("pyamg") is not None


def coupled_unknowns(solve_mesh, fluid_mesh) -> int:
    """The coupled system's unknowns as the engine counts them for one connected fluid: three per P2 node of the
    fluid, one pressure per fluid vertex, one temperature per P2 node of the whole mesh."""
    from galerkin import QuadraticMesh3D
    return (3 * int(QuadraticMesh3D(fluid_mesh).num_nodes) + int(fluid_mesh.num_nodes)
            + int(QuadraticMesh3D(solve_mesh).num_nodes))


def choose_solver(unknowns):
    """``(solver, reason)`` for ``unknowns``; above the iterative limit, or above the direct limit without PyAMG,
    ``E-MESH-COUNT`` at ``mesh.element_size``."""
    from galerkin import buoyant_flow3d as bf
    if unknowns <= DIRECT_LIMIT:
        return "direct", f"{unknowns:,} unknowns, at most the direct limit {DIRECT_LIMIT:,}"
    if unknowns > bf.MAX_ITERATIVE_UNKNOWNS:
        _refuse(f"mesh.element_size: {unknowns:,} coupled unknowns; the iterative solve's limit is "
                f"{bf.MAX_ITERATIVE_UNKNOWNS:,}. Use a larger mesh.element_size.", "mesh.element_size",
                "E-MESH-COUNT")
    if not pyamg_available():
        _refuse(f"mesh.element_size: {unknowns:,} coupled unknowns, above the direct limit {DIRECT_LIMIT:,}; the "
                'iterative solve above it needs PyAMG: install galerkin[amg] (pip install "galerkin[amg]"), or use '
                "a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    return "gmres", f"unknowns above the direct limit ({unknowns:,} > {DIRECT_LIMIT:,})"


def prepare(doc, kept=None) -> Prepared:
    """The split, tagged mesh and the engine's arguments of a validated document; ``kept`` is the ``(mesh, route,
    built)`` of a mesh built before (``thermal3d._accept``)."""
    from galerkin import QuadraticMesh3D
    from galerkin.conjugate_heat3d import region_submesh_3d
    from .geometry_document import GeometryError
    _name, p, path = flow3d._entry(doc)
    t0 = time.perf_counter()
    if kept is None:
        try:
            mesh, route, built = t3.build(doc)
        except GeometryError as exc:
            raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    else:
        mesh, route, built = kept
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    tagged, tag_of = c3.tagged_mesh(doc, mesh, built)
    region_materials = t3._region_materials(doc, mesh)
    fluids = fluid_materials(doc)
    fluid_regions = [r for r in tagged.region_names if region_materials[r] in fluids]
    flow = p["flow"]
    solve_mesh, split = c3.split_fluid_corners(tagged, fluid_regions, [tag_of[b] for b in flow["prescribed_velocity"]])
    fluid_mesh = region_submesh_3d(solve_mesh, fluid_regions, INTERFACE)
    for key in flow3d.BOUNDARY_KEYS:
        for b in flow.get(key) or {}:
            if tag_of[b] not in fluid_mesh.tagged_faces:
                at = f"{path}.flow.{key}.{b}"
                _refuse(f"{at}: {b!r} has no face on the fluid's border (it borders solids only); flow data go on "
                        "boundaries of the fluid", at, "E-SELECTION-UNKNOWN")
    _refuse_unnamed_fluid_borders(fluid_mesh, flow, tag_of, path)
    _refuse_corner_temperatures(solve_mesh, p, tag_of, path)
    t_ref = float(p["reference_temperature"])
    used = list(dict.fromkeys(region_materials[r] for r in solve_mesh.region_names))
    values = b2.material_values(doc, used, fluids, t_ref, TYPE)
    quadratic = QuadraticMesh3D(fluid_mesh)
    # the interface first, so it keeps the points it shares; the engine adds the interface wall itself
    prescribed = {INTERFACE: (0.0, 0.0, 0.0)} if INTERFACE in fluid_mesh.tagged_faces else {}
    prescribed.update({tag_of[b]: tuple(float(c) for c in v) for b, v in flow["prescribed_velocity"].items()})
    requested = flow3d.requested_flow(fluid_mesh, {tag_of[b]: tuple(float(c) for c in v)
                                                   for b, v in flow["prescribed_velocity"].items()})
    prescribed, taken, _corrected = flow3d.boundary_values(quadratic, prescribed)
    prescribed.pop(INTERFACE, None)
    names = {t: b for b, t in tag_of.items()}
    taken = {names.get(t, t): {names.get(o, o): n for o, n in v.items()} for t, v in taken.items() if t != INTERFACE}
    traction = {tag_of[b]: tuple(float(c) for c in v) for b, v in (flow.get("traction") or {}).items()}
    body = flow.get("body_force_density")
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = t3.source_density(doc, solve_mesh, built, source, path)
    elif source is not None:
        source = float(source)

    def per_region(key, regions):
        return {r: values[region_materials[r]][key]["value"] for r in regions}
    kwargs = {"fluid_regions": tuple(fluid_regions),
              "mass_density": per_region("mass_density", fluid_regions),
              "dynamic_viscosity": per_region("dynamic_viscosity", fluid_regions),
              BETA_KEY: per_region(BETA_KEY, fluid_regions),
              "thermal_conductivity": per_region("thermal_conductivity", solve_mesh.region_names),
              "volumetric_heat_capacity": {r: (values[region_materials[r]]["volumetric_heat_capacity"]["value"]
                                               if r in fluid_regions else 0.0) for r in solve_mesh.region_names},
              "reference_temperature": t_ref,
              "gravitational_acceleration": tuple(float(c) for c in p["gravitational_acceleration"]),
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body),
              "prescribed_temperature": {tag_of[b]: float(v) for b, v in (p.get("prescribed_temperature")
                                                                           or {}).items()},
              "heat_source_density": source,
              "inward_heat_flux": {tag_of[b]: float(v) for b, v in (p.get("inward_heat_flux") or {}).items()} or None,
              "convection": {tag_of[b]: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                             for b, c in (p.get("convection") or {}).items()} or None,
              "stabilization": p.get("stabilization", "supg"),
              "continuation_steps": int(p.get("load_step_count", LOAD_STEPS)),
              "newton_iterations": int(p.get("iteration_limit", ITERATIONS))}
    unknowns = coupled_unknowns(solve_mesh, fluid_mesh)
    solver, reason = choose_solver(unknowns)
    kwargs["solver"] = solver
    notes = []
    if solver == "gmres":
        from physmat.units import Diagnostic
        notes.append(Diagnostic("I-ITERATIVE-SOLVE", "mesh.element_size",
                                f"the coupled system has {unknowns:,} unknowns, above the direct limit "
                                f"{DIRECT_LIMIT:,} (the engine's direct limit): it is solved with flexible GMRES "
                                "(solver \"gmres\") rather than sparse LU"))
        doc.diagnostics.extend(notes)
    return Prepared(solve_mesh, route, region_materials, fluid_regions, fluid_mesh, kwargs, values, taken, tag_of,
                    split, unknowns, solver, reason, time.perf_counter() - t0, notes, requested)


def _face_set(faces):
    return {tuple(sorted(map(int, f))) for f in np.asarray(faces, dtype=int).reshape(-1, 3).tolist()}


def _exterior_faces(tets):
    """The faces that only one tetrahedron holds, as sorted node triples."""
    from collections import Counter
    count = Counter()
    for t in np.asarray(tets, dtype=int).tolist():
        for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            count[tuple(sorted(t[i] for i in f))] += 1
    return {f for f, c in count.items() if c == 1}


def _refuse_unnamed_fluid_borders(fluid_mesh, flow, tag_of, path):
    """Every border of the fluid that is not the fluid–solid interface needs a flow condition: a wall (a
    prescribed_velocity, [0, 0, 0] m/s) or an open boundary named by a traction ([0, 0, 0] Pa is open). A border
    left out would be open with no word, so it is refused by name (as thermal.buoyant2d)."""
    exterior = _exterior_faces(fluid_mesh.tets)
    interface = _face_set(fluid_mesh.tagged_faces.get(INTERFACE, np.zeros((0, 3))))
    named = set()
    for key in flow3d.BOUNDARY_KEYS:
        for b in flow.get(key) or {}:
            named |= _face_set(fluid_mesh.tagged_faces[tag_of[b]])
    loose = exterior - interface - named
    if not loose:
        return
    names = {t: b for b, t in tag_of.items()}
    tags = sorted(names.get(t, t) for t, faces in fluid_mesh.tagged_faces.items()
                  if t != INTERFACE and _face_set(faces) & loose)
    at = f"{path}.flow.prescribed_velocity"
    _refuse(f"{at}: the fluid border {', '.join(map(repr, tags)) or '(unnamed faces)'} has no flow condition. Give "
            "a wall a prescribed_velocity of [0, 0, 0] m/s, or name an open boundary in flow.traction ([0, 0, 0] Pa "
            "is open); a border is never open by default here", at, "E-KEY-MISSING")


def _refuse_corner_temperatures(mesh, p, tag_of, path):
    """Two prescribed-temperature names at different temperatures whose faces share a node are refused, as
    thermal.buoyant2d refuses adjacent sides at different temperatures: the shared edge would hold two."""
    prescribed = list((p.get("prescribed_temperature") or {}).items())
    nodes = {b: set(np.unique(np.asarray(mesh.tagged_faces[tag_of[b]], dtype=int)).tolist()) for b, _v in prescribed}
    for i, (a, va) in enumerate(prescribed):
        for b, vb in prescribed[i + 1:]:
            if va != vb and nodes[a] & nodes[b]:
                _refuse(f"{path}.prescribed_temperature: conflicting corner temperatures on {a}/{b} (their faces "
                        f"share {len(nodes[a] & nodes[b])} mesh nodes, which would hold two temperatures)",
                        f"{path}.prescribed_temperature.{b}")


def check_buoyant3d(document) -> dict:
    """Refuse a ``thermal.buoyant3d`` document as ``run`` refuses it before the solve (the boundary names, the
    corner and fluid-border rules, the size), and return what the solve would be: ``{"unknowns", "solver",
    "reason", "direct_limit"}``. Nothing is solved."""
    doc = document if isinstance(document, Document) else Document.from_dict(document)
    doc.validate()
    prep = prepare(doc)
    return {"unknowns": prep.unknowns, "solver": prep.solver, "reason": prep.solver_reason,
            "direct_limit": DIRECT_LIMIT}


def run(doc, verbose=True):
    doc.validate()
    return _finish(doc, prepare(doc), verbose)


class ContinuationStoppedError(DocumentError):
    """``E-CONTINUATION-STOPPED``: Newton with gravity continuation did not converge; no result. ``fraction`` is the
    largest fraction of g reached, ``residual`` the last normalized residual, ``steps`` the steps tried (fraction,
    iterations, residual, converged, stalled linear solves) and ``stalls`` the stalled linear solves."""
    fraction = None
    residual = None
    steps = ()
    stalls = 0


def continuation_refusal(exc, path, prep):
    from galerkin import buoyant_flow3d as bf
    at = f"{path}.load_step_count"
    stalls = int(sum(step[4] for step in exc.path))
    extra = ""
    if prep.solver == "gmres":
        extra = f"; {stalls} stalled linear solve(s)"
        if stalls and prep.unknowns <= bf.MAX_DIRECT_UNKNOWNS:
            extra += (f"; the direct solve would fit this size ({prep.unknowns:,} unknowns, at most about "
                      f"{DIRECT_MEMORY_GIB:.1f} GiB: the engine measured {DIRECT_MEMORY_GIB:g} GiB at "
                      f"{bf.MAX_DIRECT_UNKNOWNS:,}): solve with a larger mesh.element_size, or below the direct size "
                      f"limit ({DIRECT_LIMIT:,} unknowns)")
        if ENGINE_DIRECT_ADVICE in str(exc):
            extra += (f"; a document has no solver key: \"direct\" is chosen at or below {DIRECT_LIMIT:,} unknowns, "
                      "so a larger mesh.element_size reaches it")
    error = ContinuationStoppedError(
        f"{at}: the buoyant flow did not converge at full gravity (no result is returned). {exc}{extra}. In the "
        "document: raise load_step_count or iteration_limit, or the flow may have no steady laminar solution here",
        path=at, code="E-CONTINUATION-STOPPED")
    error.fraction, error.residual, error.steps, error.stalls = exc.fraction, exc.residual, exc.path, stalls
    raise error from exc


def _finish(doc, prep, verbose):
    _name, _p, path = flow3d._entry(doc)
    from galerkin import buoyant_flow3d as bf
    start = time.perf_counter()
    try:
        flow = bf.solve_buoyant_flow_3d(prep.mesh, **prep.kwargs)
    except bf.BuoyantFlow3DCheckError as exc:
        at = "mesh.element_size"
        error = ContinuationStoppedError(
            f"{at}: {exc}; a document has no solver key: \"direct\" is chosen at or below {DIRECT_LIMIT:,} unknowns, "
            f"so a larger mesh.element_size reaches it (this mesh has {prep.unknowns:,})", path=at,
            code="E-CONTINUATION-STOPPED")
        error.fraction, error.residual, error.steps, error.stalls = exc.fraction, exc.residual, exc.path, 0
        raise error from exc
    except bf.BuoyantFlow3DConvergenceError as exc:
        continuation_refusal(exc, path, prep)
    except ValueError as exc:
        if "above the direct-solve limit" in str(exc) or "above the iterative-solve limit" in str(exc):
            _refuse(f"mesh.element_size: {exc}. Use a larger mesh.element_size.", "mesh.element_size",
                    "E-MESH-COUNT")
        if str(exc).startswith(ROUNDING_REFUSAL):
            at = f"{path}.prescribed_temperature"
            raise DocumentError(f"{at}: {exc}", path=at, code="E-CONTRACT") from exc
        common.solver_refusal(exc, path)
    gmres = None
    if prep.solver == "gmres":
        its = list(bf.LAST.get("gmres_iterations", []))
        gmres = {"mean_iterations": float(np.mean(its)) if its else 0.0, "maximum_iterations": int(max(its, default=0)),
                 "linear_solves": len(its), "stalled_linear_solves": int(bf.LAST.get("linear_stalls", 0))}
    result = Buoyant3DRunResult(doc, prep, _FlowView(flow), flow.heat,
                                {"mesh": prep.mesh_seconds, "solve": time.perf_counter() - start}, [], engine=flow,
                                gmres=gmres)
    result.add_warnings()
    result.mesh_check = _mesh_check(doc, prep, result)
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.result_lines()]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    return result


#: results.mesh_check (on unless false): the flow solved again with the temperature held, on the document's mesh split
#: into eight and on its own (buoyant3d_mesh_check). Chosen on 16 meshes of a side-heated cube, a shallow box and a
#: heated plate before the cases that judged it: the split into eight, which separated them (a remesh at 2/3 of the
#: size did not); MESH_CHECK_LIMIT the geometric mean of the largest change of a run within 1 % of its reference
#: (0.99 %) and the smallest of a run more than 5 % off (5.37 %); MESH_CHECK_UNKNOWNS the largest finer flow measured
#: in about 60 s and 2 GB with one thread (108,676: 48.8 s, 1.15 GB; 99,128 took 61.4 s, 2.01 GB)
MESH_CHECK_REFINEMENT = "octasect"
MESH_CHECK_LIMIT = 0.023
MESH_CHECK_UNKNOWNS = 108_676


#: a temperature whose range is at most this many eps of its largest |T| is uniform to its rounding (the engine's own
#: test before its plain-balance warning): its heat rates are round-off, and no balance or mesh change is judged
UNIFORM_ROUNDING = 1e3


def uniform_temperature(result) -> bool:
    """Whether the solved temperature is uniform to its rounding: its heat rates and range are round-off, so the
    energy balance and the mesh check have nothing to judge (a range of 1 mK at 300 K is 1.5e10 eps, judged)."""
    T = np.asarray(result.heat.temperature, dtype=float)
    return float(np.ptp(T)) <= UNIFORM_ROUNDING * np.finfo(float).eps * float(np.max(np.abs(T)))


def _mesh_check(doc, prep, result):
    """The check's summary entry, with W-MESH-CHANGE when the change is above MESH_CHECK_LIMIT, or I-MESH-CHECK-OFF
    when it was not made (turned off, the finer flow above its size, or its own solve refused)."""
    from physmat.units import Diagnostic

    from . import buoyant3d_mesh_check as mc
    from .diagnostics import forget
    forget(doc, mc.CODE, mc.UNCHECKED)
    es = float(doc.si["mesh"]["element_size"])
    how = (f"to measure the mesh error, solve again with mesh.element_size {es / 2:.3g} m (half) and compare the heat "
           "rates")
    if uniform_temperature(result):
        span = float(np.ptp(np.asarray(result.heat.temperature, dtype=float)))
        return {"checked": False, "reason": f"the temperature is uniform to its rounding (range {span:.3g} K): no heat "
                                           "and no range to compare"}
    if doc.si["results"].get("mesh_check") is False:
        reason = "results.mesh_check is false"
    else:
        try:
            found = mc.check(doc, prep, np.asarray(result.heat.temperature, dtype=float), MESH_CHECK_REFINEMENT,
                             MESH_CHECK_UNKNOWNS)
        except (ValueError, RuntimeError, MemoryError) as exc:
            found = f"its own solve was refused ({exc})"
        if isinstance(found, mc.Change):
            if found.largest > MESH_CHECK_LIMIT:
                doc.diagnostics.append(Diagnostic(mc.CODE, "mesh.element_size", (
                    f"solving the flow again with the temperature held (Stokes with the solved buoyancy as its body "
                    f"force, not the coupled solve), on this mesh and on it split into eight, changed the gross wall "
                    f"heat by {100 * found.heat:+.3g} % and the temperature range by {100 * found.span:+.3g} %, above "
                    f"{100 * MESH_CHECK_LIMIT:g} %: the mesh is not shown to be right, and the heat can be off by more. "
                    f"Solve again with mesh.element_size {es / 2:.3g} m (half) and compare")))
            return found.summary()
        reason = found
    doc.diagnostics.append(Diagnostic(mc.UNCHECKED, "results.mesh_check",
                                      f"the mesh error was not measured: {reason}; {how}"))
    return {"checked": False, "reason": reason}


#: W-OPEN-REFERENCE, the 2D kind's rule (buoyant2d.OPEN_REFERENCE_SHARE and the rest)
OPEN_HEIGHT_FLOOR, OPEN_REFERENCE_SHARE, OPEN_REFERENCE_ROUNDING = (b2.OPEN_HEIGHT_FLOOR, b2.OPEN_REFERENCE_SHARE,
                                                                    b2.OPEN_REFERENCE_ROUNDING)
#: a three-point rule on a triangle (exact for degree 2): barycentric points, weights of the area
_FACE_RULE = (np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]]), np.full(3, 1 / 3))


def open_reference(result) -> list:
    """The rule of W-OPEN-REFERENCE on the solved flow, as in thermal.buoyant2d: one entry per fluid part whose open
    boundaries (``flow.traction``) span a height dh along g and through which fluid enters. A traction holds the
    reduced pressure, so it says that the fluid outside is at T_ref; fluid entering at T_in leaves the column
    rho beta (T_ref - T_in) |g| dh out. T_in is the inflow-weighted mean temperature of the fluid entering through the
    part's boundaries that have a prescribed temperature; where none takes fluid in, the prescribed temperature of
    its open boundaries; where none has one, all the entering fluid. ``warned`` when the column exceeds
    OPEN_REFERENCE_SHARE of rho beta (T_max - T_min) |g| dh of the part's temperature range (T_in included) and
    OPEN_REFERENCE_ROUNDING of rho beta T_ref |g| dh. Unlike 2D, a traction difference the document puts between
    the openings is not counted against the column."""
    from . import buoyant3d_mesh_check as mc
    prep, engine = result.prepared, result.engine
    k = prep.kwargs
    traction = k["traction"] or {}
    g = np.asarray(k["gravitational_acceleration"], dtype=float)
    g_size = float(np.linalg.norm(g))
    if not traction or g_size == 0.0:
        return []
    up = -g / g_size
    fm = engine.fluid_mesh
    nodes, tets = np.asarray(fm.nodes, dtype=float), np.asarray(fm.tets, dtype=np.int64)
    velocity = mc.Field(fm, np.asarray(engine.velocity, dtype=float))
    temperature = mc.Field(prep.mesh, np.asarray(result.heat.temperature, dtype=float))
    part_of = np.full(len(nodes), -1)
    for index, part in enumerate(engine.fluid_parts):
        part_of[np.asarray(part["nodes"])] = index
    owner = {}
    for t, cell in enumerate(tets):
        for f in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)):
            owner.setdefault(tuple(sorted(cell[list(f)].tolist())), t)
    stated = {tag: float(v) for tag, v in (k["prescribed_temperature"] or {}).items() if not callable(v)}
    bary, weights = _FACE_RULE
    sums = {}                                                        # part -> tag -> (inflow, inflow * T)
    for tag in dict.fromkeys([*k["prescribed_velocity"], *traction]):
        if tag == INTERFACE or tag not in fm.tagged_faces:
            continue
        faces = np.asarray(fm.tagged_faces[tag], dtype=np.int64)
        x = nodes[faces]
        normal = 0.5 * np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])          # |n| = area
        inner = np.array([nodes[tets[owner[tuple(sorted(f.tolist()))]]].mean(axis=0) for f in faces])
        normal *= np.where(np.einsum("fi,fi->f", normal, inner - x.mean(axis=1)) > 0, -1.0, 1.0)[:, None]
        points = np.einsum("qa,fai->fqi", bary, x).reshape(-1, 3)
        u = velocity(points).reshape(len(faces), 3, 3)
        T = temperature(points).reshape(len(faces), 3)
        inflow = np.maximum(0.0, -np.einsum("fqi,fi->fq", u, normal)) * weights[None, :]
        for index in np.unique(part_of[faces[:, 0]]):
            mine = part_of[faces[:, 0]] == index
            sums.setdefault(int(index), {})[tag] = (float(inflow[mine].sum()), float((inflow * T)[mine].sum()),
                                                    np.unique(faces[mine]))
    t_ref = float(k["reference_temperature"])
    out = []
    for index, tags in sums.items():
        part = engine.fluid_parts[index]
        openings = [t for t in tags if t in traction]
        if not openings:
            continue
        height = nodes @ up
        ends = height[np.concatenate([tags[t][2] for t in openings])]
        dh = float(ends.max() - ends.min())
        if dh <= OPEN_HEIGHT_FLOOR * float(np.ptp(height[np.asarray(part["nodes"])])):
            continue
        entering = [t for t in tags if t in stated and tags[t][0] > 0]
        if entering:
            source, t_in = "inflow", sum(tags[t][1] for t in entering) / sum(tags[t][0] for t in entering)
        elif any(t in stated for t in openings):
            entering = [t for t in openings if t in stated]
            source, t_in = "opening", float(np.mean([stated[t] for t in entering]))
        else:
            entering = [t for t in tags if tags[t][0] > 0]
            if not entering:
                continue
            source, t_in = "solution", sum(tags[t][1] for t in entering) / sum(tags[t][0] for t in entering)
        region = part["regions"][0]
        rho_beta = float(k["mass_density"][region]) * float(k[BETA_KEY][region])
        part_T = temperature(nodes[np.asarray(part["nodes"])])
        span = float(max(part_T.max(), t_in) - min(part_T.min(), t_in))
        column = rho_beta * (t_ref - t_in) * g_size * dh
        scale = rho_beta * span * g_size * dh
        warned = (abs(column) > OPEN_REFERENCE_SHARE * scale
                  and abs(column) > OPEN_REFERENCE_ROUNDING * rho_beta * abs(t_ref) * g_size * dh)
        out.append({"part": index, "regions": list(part["regions"]), "openings": openings, "entering": entering,
                    "source": source, "temperature": t_in, "reference_temperature": t_ref, "height_difference": dh,
                    "pressure_difference": column, "share": abs(column) / scale if scale > 0 else float("inf"),
                    "warned": bool(warned)})
    return out


def open_reference_message(found, names):
    shown = lambda tags: " and ".join(repr(names.get(t, t)) for t in tags)              # noqa: E731
    return (f"fluid part with regions {', '.join(map(repr, found['regions']))}: the open boundaries "
            f"{shown(found['openings'])} span {found['height_difference']:.6g} m along g, and the fluid entering "
            f"through {shown(found['entering'])} is at {found['temperature']:.6g} K, not reference_temperature "
            f"{found['reference_temperature']:.6g} K. A traction holds the outside fluid at reference_temperature, so "
            f"the hydrostatic pressure of the outside fluid across the openings, a column of "
            f"{abs(found['pressure_difference']):.6g} Pa ({found['share']:.3g} times the buoyancy rho beta "
            "(T_max - T_min) |g| dh of the solved temperature range), is missing and the flow is wrong; it is not "
            f"added here. Write reference_temperature: \"{found['temperature']:.6g} K\", with the properties as "
            "numbers at the film temperature")


# ----------------------------------------------------------------------------- results

class _FlowView:
    """The engine's flow fields under the names ``thermal.conjugate3d``'s post-processing reads."""

    def __init__(self, engine):
        self.mesh, self.velocity, self.edges, self.pressure = (engine.fluid_mesh, engine.velocity,
                                                               engine.velocity_edges, engine.pressure)


#: what W-CONVECTION-CORNER adds here: on corner boxes measured before this sentence (20 mm air, a held face beside a
#: convective one, 6 to 3.4 mm) the estimate was about half the excess measured against a fine conduction solve
CORNER_LOWER_BOUND = (". In 3D this estimate has measured about half of the actual excess: read it as a lower bound, "
                      "solve again at that element size and compare")
#: the engine's warnings, by their first words, and the codes they become
WARNING_CODES = (("plain energy balance", "W-ENERGY-BALANCE"), ("hydrostatic load", "W-HYDROSTATIC-LOAD"),
                 ("inflow without temperature", "W-BACKFLOW-TEMPERATURE"),
                 ("open boundary", "W-OPEN-BOUNDARY"), ("non-Boussinesq", "W-NON-BOUSSINESQ"),
                 ("rounding limits the resolution", "W-ROUNDING-RESOLUTION"),
                 ("turbulence likely", "W-TURBULENCE-LIKELY"), ("at rest above onset", "W-REST-ABOVE-ONSET"),
                 ("rest between onsets", "I-REST-BETWEEN-ONSETS"),
                 ("thermal layer under-resolved", "W-THERMAL-LAYER"),
                 ("temperature outside its data", "W-TEMPERATURE-OUTSIDE-DATA"), ("cells across", "W-CELLS-ACROSS"))
#: the engine's advice, in a gmres refusal, to solve with "direct" (a document reaches it by its size only)
ENGINE_DIRECT_ADVICE = 'use solver="direct"'
#: the first words of the engine's refusal of a solve whose temperature differences are below its rounding
ROUNDING_REFUSAL = "rounding refuses this solve"
#: an engine warning with none of these prefixes: the general diagnostic, carrying the engine's own words
ENGINE_WARNING = "W-BUOYANT-ENGINE"

ENGINE_REST_RECIPE = b2.ENGINE_REST_RECIPE
DOCUMENT_REST_RECIPE = (". A document has no initial state, so this result is the rest state (conduction only) and "
                        "no document key reaches the convective state. Solve it in Python with "
                        "galerkin.buoyant_flow3d.solve_buoyant_flow_3d: once with a body_force_density shaped as one "
                        "roll, of the size of rho beta dT |g|, then with initial= that result")


#: the same where the flow moves (max|u| L / alpha at least the engine's REST_PECLET) and only its conductance is that
#: of conduction: the result is not called the rest state
DOCUMENT_CONDUCTING_RECIPE = (". A document has no initial state, so no document key leads Newton to another state. "
                              "Solve it in Python with galerkin.buoyant_flow3d.solve_buoyant_flow_3d: once with a "
                              "body_force_density shaped as one roll, of the size of rho beta dT |g|, then with "
                              "initial= that result")


def document_rest_recipe(text):
    """The engine's at-rest warning with its Python recipe replaced by what a document can and cannot do."""
    head, found, _recipe = text.partition(ENGINE_REST_RECIPE)
    if not found:
        raise RuntimeError(f"{TYPE}: the engine's at-rest warning no longer ends with its recipe: {text!r}")
    return head + (DOCUMENT_CONDUCTING_RECIPE if "its conductance" in head else DOCUMENT_REST_RECIPE)


def warning_code(text):
    """The code of one engine warning; one with no code of its own becomes ``W-BUOYANT-ENGINE``, never dropped."""
    for prefix, code in WARNING_CODES:
        if text.startswith(prefix):
            return code
    return ENGINE_WARNING


@dataclass
class Buoyant3DRunResult(c3.Conjugate3DRunResult):
    """A thermal.buoyant3d result in SI; heat rates in W. ``engine`` is galerkin's BuoyantFlow3DResult, ``heat`` its
    ConjugateHeat3DResult and ``flow`` its flow fields on the fluid sub-mesh; ``gmres`` the iterations of a
    ``"gmres"`` solve (None with ``"direct"``)."""
    engine: object = None
    gmres: dict = None
    mesh_check: dict = None

    physics_type = TYPE
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def flow_node_map(self) -> np.ndarray:
        return np.asarray(self.engine.fluid_nodes, dtype=np.int64)

    def flag_convection_corner(self):
        """``W-CONVECTION-CORNER`` of the coupled solve, with the 3D measurement of its estimate."""
        from . import convection_corner
        T = np.asarray(self.heat.temperature, dtype=float)
        convection_corner.flag(self.doc, self.mesh, self.prepared.heat_kwargs, T,
                               midpoint=convection_corner.midpoints(self.heat.edges, len(self.mesh.nodes), T),
                               lower_bound=CORNER_LOWER_BOUND)

    def add_warnings(self):
        from physmat.units import Diagnostic

        from .diagnostics import forget
        forget(self.doc, "W-TEMPERATURE-OUTSIDE-DATA", "W-CONVECTION-CORNER")    # of an earlier run of this document
        self.flag_convection_corner()
        name, p, path = flow3d._entry(self.doc)
        engine = self.engine
        prep = self.prepared
        notes = []
        if len(engine.continuation) > 1 or not engine.continuation[0][3]:
            steps = "; ".join(f"{f:g} g: {n} iterations, residual {r:.2e}{'' if ok else ' (not converged)'}"
                              + (f", {s} stalled linear solve(s)" if s else "")
                              for f, n, r, ok, s in engine.continuation)
            notes.append(Diagnostic("I-CONTINUATION", f"{path}.load_step_count",
                                    f"Newton did not converge at full gravity at once; gravity was ramped: {steps}"))
        for text in engine.warnings:
            code = warning_code(text)
            if code == "W-REST-ABOVE-ONSET":
                text = document_rest_recipe(text)
            where = {"W-NON-BOUSSINESQ": f"{path}.reference_temperature",
                     "W-TURBULENCE-LIKELY": f"{path}.gravitational_acceleration",
                     "W-REST-ABOVE-ONSET": f"{path}.flow", "I-REST-BETWEEN-ONSETS": f"{path}.flow", "W-OPEN-BOUNDARY": f"{path}.flow",
                     "W-BACKFLOW-TEMPERATURE": f"{path}.flow", "W-HYDROSTATIC-LOAD": f"{path}.flow",
                     "W-ROUNDING-RESOLUTION": f"{path}.prescribed_temperature",
                     "W-ENERGY-BALANCE": "mesh.element_size",
                     "W-TEMPERATURE-OUTSIDE-DATA": "mesh.element_size", "W-CELLS-ACROSS": "mesh.element_size",
                     "W-THERMAL-LAYER": "mesh.element_size"}.get(code, path)
            notes.append(Diagnostic(code, where, text))
        notes += c2.flow2d.flow_rate_notes(self.prescribed_flow(), f"{path}.flow", "m^3/s")
        named = {t: b for b, t in prep.tag_of.items()}
        notes += [Diagnostic("W-OPEN-REFERENCE", f"{path}.reference_temperature", open_reference_message(f, named))
                  for f in open_reference(self) if f["warned"]]
        # fluid entering without a temperature is the engine's "inflow without temperature" (W-BACKFLOW-TEMPERATURE,
        # from the converged state); the kind does not warn it a second time
        imbalance = float(engine.relative_energy_balance)
        if imbalance > ENERGY_BALANCE_LIMIT and not uniform_temperature(self):
            notes.append(Diagnostic("W-ENERGY-BALANCE", "mesh.element_size",
                                    f"the relative energy balance is {imbalance:.3g}, above {ENERGY_BALANCE_LIMIT:g}: "
                                    "the heat entering and leaving disagree by that share, so the mesh is too coarse "
                                    "for this flow; solve again on a finer mesh (a smaller element_size) and compare"))
        t_ref = float(p["reference_temperature"])
        for m, entry in prep.material_values.items():
            for key, v in entry.items():
                at = v["temperature"]
                if v["source"].startswith("physmat") and at is not None and abs(at - t_ref) > LIBRARY_TEMPERATURE_NOTE:
                    notes.append(Diagnostic("I-LIBRARY-TEMPERATURE", f"materials.{m}",
                                            f"{key} of {m} is physmat's constant at {at:g} K, not at "
                                            f"reference_temperature {t_ref:g} K"))
        for m in dict.fromkeys(prep.region_materials[r] for r in prep.mesh.region_names
                               if r not in prep.fluid_regions):
            given = sorted(k for k in SOLID_NOTE_KEYS if k in (self.doc.si["materials"].get(m) or {}))
            if given:
                notes.append(Diagnostic("I-UNUSED-PROPERTY", f"materials.{m}",
                                        f"{m!r} gives {', '.join(given)} but no dynamic_viscosity: it is a solid "
                                        f"here (conduction only, steady), so these are not read; give "
                                        "dynamic_viscosity to make it a fluid"))
        names = {t: b for b, t in prep.tag_of.items()}
        for d in notes:                     # a warning names the document's boundary, not a mesh tag
            for tag, b in names.items():
                if tag != b and repr(tag) in d.message:
                    object.__setattr__(d, "message", d.message.replace(repr(tag), repr(b)))
        self.warnings = list(prep.notes) + notes          # the size note is in doc.diagnostics since prepare
        self.doc.diagnostics.extend(notes)

    def heat_entering_and_leaving(self):
        """``(entering, leaving)``: all the heat entering the body (W: positive inward rates of every boundary,
        positive sources, enthalpy carried in by the fluid) and all the heat leaving it."""
        rates = list(self.heat_by_tag().values())
        generated = np.asarray(self.heat.generated_heat_rate, dtype=float)
        enthalpy = [float(v) for t, v in self.heat.outward_enthalpy_flow.items() if t != INTERFACE]
        entering = (sum(max(q, 0.0) for q in rates) + float(generated[generated > 0].sum())
                    + sum(max(-v, 0.0) for v in enthalpy))
        leaving = (sum(max(-q, 0.0) for q in rates) - float(generated[generated < 0].sum())
                   + sum(max(v, 0.0) for v in enthalpy))
        return entering, leaving

    def _plane(self, tag):
        """``(point, unit normal, area)`` of the faces of ``tag`` when they lie in one plane, else None."""
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        faces = np.asarray(self.mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
        points = nodes[np.unique(faces)]
        centre = points.mean(axis=0)
        _u, _s, vt = np.linalg.svd(points - centre)
        normal = vt[-1]
        extent = float(np.ptp(nodes, axis=0).max())
        if np.max(np.abs((points - centre) @ normal)) > PLANE_TOLERANCE * extent:
            return None
        area = 0.5 * float(np.linalg.norm(np.cross(nodes[faces[:, 1]] - nodes[faces[:, 0]],
                                                   nodes[faces[:, 2]] - nodes[faces[:, 0]]), axis=1).sum())
        return centre, normal, area

    def nusselt(self):
        """``(number or None, note or None)``. Reported only when exactly two prescribed-temperature boundaries are
        parallel planes and together carry all the heat: the hot one takes in at least NUSSELT_SHARE of the heat
        entering and the cold one gives off at least NUSSELT_SHARE of the heat leaving. Then Q L / (k_fluid A dT):
        Q the hot plane's intake, L the distance between the planes, A the hot plane's area, dT between the two
        prescribed temperatures and k_fluid the fluid's conductivity."""
        prep = self.prepared
        prescribed = dict(prep.kwargs["prescribed_temperature"])
        names = {t: b for b, t in prep.tag_of.items()}
        if len(prescribed) != 2:
            return None, (f"the Nusselt number needs exactly two prescribed-temperature boundaries (there are "
                          f"{len(prescribed)})")
        (ta, va), (tb, vb) = prescribed.items()
        if va == vb:
            return None, "the two prescribed temperatures are equal: no heat crosses between them"
        hot, cold = (ta, tb) if va > vb else (tb, ta)
        planes = {t: self._plane(t) for t in (hot, cold)}
        flat = [names.get(t, t) for t, plane in planes.items() if plane is None]
        if flat:
            return None, f"{', '.join(map(repr, flat))} is not one plane"
        (c_hot, n_hot, area), (c_cold, n_cold, _a) = planes[hot], planes[cold]
        if abs(abs(float(n_hot @ n_cold)) - 1.0) > PLANE_TOLERANCE:
            return None, f"{names.get(hot, hot)!r} and {names.get(cold, cold)!r} are not parallel planes"
        conductivity = {prep.kwargs["thermal_conductivity"][r] for r in prep.fluid_regions}
        if len(conductivity) != 1:
            return None, "the fluid regions have different thermal conductivities (k_fluid is not one number)"
        rates = self.heat_by_tag()
        intake, release = rates[names.get(hot, hot)], -rates[names.get(cold, cold)]
        entering, leaving = self.heat_entering_and_leaving()
        if not (intake >= NUSSELT_SHARE * entering and release >= NUSSELT_SHARE * leaving and intake > 0):
            return None, (f"the hot plane takes in {intake:.6g} W of the {entering:.6g} W entering and the cold "
                          f"plane gives off {release:.6g} W of the {leaving:.6g} W leaving: below "
                          f"{NUSSELT_SHARE:.1%}, heat enters or leaves elsewhere")
        distance = abs(float((c_cold - c_hot) @ n_hot))
        (k,) = conductivity
        return intake * distance / (k * area * (max(va, vb) - min(va, vb))), None

    def result_lines(self) -> list:
        e = self.engine
        prep = self.prepared
        temps = self.region_temperatures()
        return [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.tets)} tetrahedra ({prep.split} corner "
                f"tetrahedra split); flow on {', '.join(prep.fluid_regions)} ({len(e.fluid_parts)} part(s)); "
                f"temperature P2, {self.heat.stabilization}; {prep.unknowns:,} unknowns, solver {prep.solver}",
                "temperature: " + "; ".join(f"{r} {v['minimum']:.6g} to {v['maximum']:.6g} K (mean {v['mean']:.6g})"
                                            for r, v in temps.items()),
                "Rayleigh estimate: " + ", ".join(f"{r} {v:.4g}" for r, v in e.rayleigh_number.items()),
                "heat in per boundary: " + ", ".join(f"{t} {v:.6g} W" for t, v in self.heat_by_tag().items()),
                f"relative energy balance {e.relative_energy_balance:.3g} (plain {e.plain_energy_balance:.3g}); "
                f"gravity steps {len(e.continuation)}; largest |u| "
                f"{float(np.max(np.linalg.norm(np.asarray(e.velocity), axis=1))):.4g} m/s"]

    def arrays(self) -> dict:
        out = super().arrays()
        part = np.full(len(self.engine.fluid_mesh.nodes), -1, dtype=np.int64)
        for k, entry in enumerate(self.engine.fluid_parts):
            part[np.asarray(entry["nodes"])] = k
        out["flow_node_part"] = part
        return out

    def field_specs(self) -> dict:
        specs = super().field_specs()
        specs["flow_node_part"] = {"quantity": None, "location": "flow_nodes",
                                   "shape": [len(self.engine.fluid_mesh.nodes)]}
        return specs

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = flow3d._entry(doc)
        prep = self.prepared
        e = self.engine
        names = {t: b for b, t in prep.tag_of.items()}
        shown = lambda t: names.get(t, t)                                    # noqa: E731
        regions = np.asarray(self.mesh.regions)
        pe = np.asarray(self.heat.peclet_number)
        speed = np.linalg.norm(np.asarray(e.velocity), axis=1)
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
                        "flow_nodes": int(len(e.fluid_mesh.nodes)), "face_tags": sorted(self.mesh.tagged_faces)},
               "element_order": 2, "stabilization": self.heat.stabilization,
               "split_corner_tetrahedra": prep.split, "corner_points_taken_from": prep.corner_points_taken_from,
               "solver": {"name": prep.solver, "reason": prep.solver_reason, "unknowns": int(prep.unknowns),
                          "direct_limit": DIRECT_LIMIT},
               "reference_temperature": vo(float(p["reference_temperature"]), "reference_temperature"),
               "material_values": {m: {k: {"value": vo(v["value"], k), "source": v["source"],
                                           "temperature": None if v["temperature"] is None
                                           else vo(v["temperature"], "temperature")}
                                       for k, v in entry.items()} for m, entry in prep.material_values.items()},
               "fluid_parts": [{"regions": list(part["regions"]), "flow_nodes": int(len(part["nodes"])),
                                "enclosed": bool(part["enclosed"])} for part in e.fluid_parts],
               "pressure_note": ("each enclosed fluid part's pressure has zero mean over that part (its own zero: "
                                 "the levels of two enclosed parts are not comparable); a part with an open boundary "
                                 "is not shifted; the hydrostatic rho g . x at reference_temperature is not included"),
               "rayleigh_number": {r: float(v) for r, v in e.rayleigh_number.items()},
               "continuation": [{"fraction_of_gravity": float(f), "iterations": int(n), "residual": float(r),
                                 "converged": bool(ok), "stalled_linear_solves": int(s)}
                                for f, n, r, ok, s in e.continuation],
               "load_step_count": int(e.continuation_requested),
               "newton_residuals": [float(r) for r in e.newton_residuals],
               "temperature_agreement": float(e.temperature_agreement),
               "relative_energy_balance": float(e.relative_energy_balance),
               "plain_energy_balance": float(e.plain_energy_balance),
               "maximum_speed": vo(float(speed.max()) if len(speed) else 0.0, "velocity"),
               "temperature_by_region": {r: {k: vo(v, "temperature") for k, v in t.items()}
                                         for r, t in self.region_temperatures().items()},
               "inward_heat_rate": {t: vo(v, "heat_rate") for t, v in self.heat_by_tag().items()},
               "maximum_cell_peclet_number": float(pe.max()) if len(pe) else 0.0}
        if self.gmres is not None:
            out["gmres"] = dict(self.gmres)
        number, note = self.nusselt()
        if number is not None:
            out["nusselt_number"] = float(number)
        else:
            out["nusselt_number_note"] = note
        flows = {t: v for t, v in self.boundary_flows().items() if t != INTERFACE}
        out["outward_enthalpy_flow"] = {shown(t): vo(v["enthalpy_flow"], "heat_rate") for t, v in flows.items()}
        out["volumetric_flow_rate"] = {shown(t): vo(v["flow"], "volumetric_flow_rate") for t, v in flows.items()}
        out["prescribed_flow"] = c2.flow2d.flow_rate_values(self.prescribed_flow(), "volumetric_flow_rate")
        balance = self.energy_balance()
        out["energy_balance"] = {"source": vo(balance["source"], "heat_rate"),
                                 "conductive_in": vo(balance["conductive_in"], "heat_rate"),
                                 "enthalpy_outflow": vo(balance["enthalpy_outflow"], "heat_rate")}
        if self.mesh_check is not None:
            out["mesh_check"] = dict(self.mesh_check)
        out["warnings"] = [d.code for d in self.warnings]
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        return _save(self, outdir)


def _save(result, outdir):
    """Write a result without overwriting or mixing earlier result files (as thermal.buoyant2d)."""
    from pathlib import Path
    outdir = Path(outdir)
    reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
    existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
    if existing:
        raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                              "fresh output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    summary = result.summary()
    (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
    (outdir / "log.txt").write_text("\n".join(result.log) + "\n", encoding="utf-8")
    results_common.write_model_json(result.doc, outdir / "model.json")
    if result.doc.si["results"]["save_fields"]:
        np.savez_compressed(outdir / "fields.npz", **result.arrays(), result_format=np.array(RESULT_FORMAT),
                            field_layout=np.array(FIELD_LAYOUT), metadata_json=results_common.metadata_json(summary))
    return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = flow3d._entry(doc)
    shown = common.shown
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, steady laminar natural convection (Boussinesq) in 3D, flow and heat solved "
            "together\n"
            f"  reference_temperature {shown(doc, f'{path}.reference_temperature')}, gravitational_acceleration "
            f"{shown(doc, f'{path}.gravitational_acceleration')}\n"
            f"  temperature P2, stabilization {p.get('stabilization', 'supg')}; element_size "
            f"{shown(doc, 'mesh.element_size')}; solver chosen by size (direct up to {DIRECT_LIMIT:,} unknowns)\n"
            "  output: temperature (K), velocity (m/s), pressure (Pa), heat rates per boundary (W), Rayleigh "
            "estimates, continuation path, fluid parts")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=101,
    validate=validate, run=run, summary=summary_text, result_types=(Buoyant3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a buoyant flow stage; use run(document)", slots=buoyant3d_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
