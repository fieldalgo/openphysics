# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.magnetostatics3d`` and ``em.eddy_current3d``: 3D magnetic fields of a ``3d`` component (format 0.3).

On the mesh of ``thermal.steady3d`` (``simcase.thermal3d``: the same routes, boundary names and selectors) the kind
solves galerkin's lowest-order Nedelec formulations:

- ``em.magnetostatics3d``: ``galerkin.magnetostatics3d.solve_magnetostatics_3d`` (and ``inductance_matrix_3d`` for
  linear documents) at the DC port currents; materials give ``relative_permeability`` (absent: 1), a nonlinear
  ``bh_model`` (``frohlich`` or ``table``, galerkin's ``FrohlichBH`` and ``BHCurve``; one port at most) or a
  ``remanent_flux_density`` (a linear permanent magnet whose recoil permeability is ``relative_permeability``);
- ``em.eddy_current3d``: ``galerkin.eddy_current3d.solve_eddy_current_3d`` at ``frequency``; materials give
  ``electrical_conductivity`` (absent: 0 S/m) and ``relative_permeability``.

Ports: stranded solenoid ``coils`` (``simcase.coils3d``, as ``em.induction_heating3d``) and solid ``conductors``
driven between two terminal boundaries that are flux walls, each at a real current amplitude. Outer faces named in
``flux_walls`` carry n x A = 0; every other outer face is natural (n x H = 0). See
``docs/packages/simcase/em_magnetic3d.md``.
"""

from __future__ import annotations

import sys
import time

import numpy as np

from . import thermal3d as t3, thermal3d_natural
from .coils3d import MAXIMUM_PORTS, check_coil, coil_current_densities, coil_slots
from .saturation import report_solid
from .skin_depth import loss_error, warn_skin_depth
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

MAGNETOSTATICS = "em.magnetostatics3d"
EDDY = "em.eddy_current3d"
TYPES = (MAGNETOSTATICS, EDDY)
KIND_NAME = "em_magnetic3d"
RESULT_FORMATS = {MAGNETOSTATICS: "em.magnetostatics3d-result-v1", EDDY: "em.eddy_current3d-result-v1"}
FIELD_LAYOUT = "magnetic3d-p1-tet-regions-v1"
#: ``solver`` of a magnetostatic document; absent: the direct solve
SOLVERS = ("direct", "hx-pcg")
ENTRY_KEYS = {MAGNETOSTATICS: frozenset({"type", "coils", "conductors", "flux_walls", "solver"}),
              EDDY: frozenset({"type", "frequency", "coils", "conductors", "flux_walls"})}
MATERIAL_KEYS = {MAGNETOSTATICS: ["relative_permeability", "remanent_flux_density"],
                 EDDY: ["electrical_conductivity", "relative_permeability"]}
BH_KEYS = {"frohlich": ("initial_relative_permeability", "saturation_flux_density"),
           "table": ("magnetic_flux_density", "magnetic_field")}
PHASE = ("current_density and magnetic_flux_density: complex phasors at the port currents in the public "
         "exp(-i omega t) convention, X(t) = Re(X exp(-i omega t))")
#: ``direct_solve_bytes``: base in MiB, then coefficient, power of the unknowns and power of the flatness, fitted to
#: the peak resident memory of 15 runs of 21,000 to 185,000 unknowns (a cube, a slab, a bar and a conductor) on Linux
DIRECT_MEMORY = (110.0, 3.07e-5, 1.526, 0.554)
#: a direct solve expected to need more than this many times the memory available is noted, or refused: the estimate
#: was 0.64 to 1.25 times the measured peak of eight documents it was not fitted to
NOTED_RATIO, REFUSED_RATIO = 0.6, 1.5
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "relative_permeability": ("relative_permeability", "tetrahedron_centroids", None),
    "current_density": ("current_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "magnetic_flux_density": ("magnetic_flux_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "magnetic_field": ("magnetic_field", "tetrahedron_centroids", ["x", "y", "z"]),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "joule_power_density": ("joule_power_density", "tetrahedron_centroids", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots(kind):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(key):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"]}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    k = "conductors.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           *coil_slots(p, required=False),
           obj("conductors"), obj(k),
           {"pattern": f"{p}.{k}.region", "kind": "string", "required": True},
           {**lst(f"{k}.terminals"), "required": True}, {"pattern": f"{p}.{k}.terminals[]", "kind": "string"},
           q(f"{k}.current", "current", required=True),
           lst("flux_walls"), {"pattern": f"{p}.flux_walls[]", "kind": "string"}]
    if kind == EDDY:
        out.append(q("frequency", "frequency", required=True))
        out.append(refused("solver", f"{EDDY} has one solver; solver belongs to {MAGNETOSTATICS}"))
    else:
        out.append({"pattern": f"{p}.solver", "kind": "enum", "values": list(SOLVERS)})
        out.append(refused("frequency", f"{MAGNETOSTATICS} solves at DC; a frequency belongs to {EDDY}"))
    for key in ("electrical_conductivity", "relative_permeability", "bh_model", "remanent_flux_density"):
        out.append(refused(key, f"{kind} takes {key} from materials.<m>"))
    out += [refused("element_order", f"{kind} solves on linear tetrahedra (lowest-order Nedelec edges); "
                                     "element_order is not taken"),
            refused("prescribed_temperature", f"{kind} has no heat; induction heating is em.induction_heating3d")]
    return out


def all_slots():
    """The physics slots of both types and the document entries they share (``simcase.slots``), data only."""
    out = _slots(MAGNETOSTATICS) + _slots(EDDY)
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": MATERIAL_KEYS},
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
    """A 3D magnetic document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    physics = tree.get("physics") if isinstance(tree, dict) else None
    kind = next((p.get("type") for p in physics.values() if isinstance(p, dict) and p.get("type") in TYPES),
                MAGNETOSTATICS) if isinstance(physics, dict) else MAGNETOSTATICS
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


def _check_key(plan, comp, key, where, label):
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"no tag of that name on the extrude route; expected one of {t3.plain(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, label)
    else:
        t3._boundary_faces(plan, comp, key, where, label)


def _bh_model(kind, where, model):
    """Check a material's ``bh_model`` and return galerkin's curve for it."""
    from galerkin.magnetostatics import BHCurve, FrohlichBH
    mtype = model["type"]
    for key in BH_KEYS[mtype]:
        if key not in model:
            _refuse(f"a {mtype} bh_model needs {key}", f"{where}.{key}", "E-KEY-MISSING")
    other = "table" if mtype == "frohlich" else "frohlich"
    for key in BH_KEYS[other]:
        if key in model:
            _refuse(f"{key} belongs to a {other} bh_model; a {mtype} bh_model takes {t3.plain(BH_KEYS[mtype])}",
                    f"{where}.{key}", "E-KEY-UNKNOWN")
    if mtype == "frohlich":
        if not float(model["initial_relative_permeability"]) > 1:
            _refuse("must exceed 1 (the initial slope is mu0 times it)", f"{where}.initial_relative_permeability",
                    "E-DOMAIN")
        if not float(model["saturation_flux_density"]) > 0:
            _refuse("must be positive", f"{where}.saturation_flux_density", "E-DOMAIN")
        return FrohlichBH(initial_relative_permeability=float(model["initial_relative_permeability"]),
                          saturation_flux_density=float(model["saturation_flux_density"]))
    b = [float(v) for v in model["magnetic_flux_density"]]
    h = [complex(v) for v in model["magnetic_field"]]
    if any(v.imag != 0 for v in h):
        _refuse("a B-H table is real", f"{where}.magnetic_field")
    try:
        return BHCurve(magnetic_flux_density=np.array(b), magnetic_field=np.array([v.real for v in h]))
    except ValueError as exc:
        _refuse(f"{kind} cannot use this table: {exc}", where, "E-DOMAIN")


def _ports(p):
    return list((p.get("conductors") or {}).items()), list((p.get("coils") or {}).items())


def validate_magnetic3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{MAGNETOSTATICS} and {EDDY} read format 0.3 documents only (\"openphysics\": \"0.3\")",
                "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    extra = sorted(set(p) - ENTRY_KEYS[kind])
    if extra:
        _refuse(f"{kind} does not take {extra[0]}; it takes {t3.plain(sorted(ENTRY_KEYS[kind] - {'type'}))}",
                f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind)
    comp = doc.component
    materials = doc.si["materials"]
    nonlinear, magnets = [], []
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        m = materials[mname]
        mu = complex(m.get("relative_permeability", 1.0))
        if mu.imag != 0:
            _refuse(f"{kind} takes a real relative_permeability; a magnetic loss is not taken",
                    f"{where}.relative_permeability")
        if not mu.real > 0:
            _refuse("must be positive", f"{where}.relative_permeability", "E-DOMAIN")
        if kind == EDDY:
            sigma = m.get("electrical_conductivity", 0.0)
            if isinstance(sigma, dict):
                _refuse(f"{EDDY} takes a constant electrical_conductivity; a model is not taken",
                        f"{where}.electrical_conductivity")
            if float(sigma) < 0:
                _refuse("must not be negative", f"{where}.electrical_conductivity", "E-DOMAIN")
            continue
        if "bh_model" in m:
            if "relative_permeability" in m:
                _refuse("a material with a bh_model takes its permeability from the curve; remove "
                        "relative_permeability", f"{where}.relative_permeability")
            if "remanent_flux_density" in m:
                _refuse(f"{MAGNETOSTATICS} takes linear permanent magnets only; a magnet with a bh_model is not "
                        "taken", f"{where}.remanent_flux_density")
            _bh_model(kind, f"{where}.bh_model", m["bh_model"])
            nonlinear.append(region)
        if "remanent_flux_density" in m:
            if len(m["remanent_flux_density"]) != 3:
                _refuse("give the remanent flux density as three components [x, y, z]",
                        f"{where}.remanent_flux_density")
            magnets.append(region)
    conductors, coils = _ports(p)
    ports = len(conductors) + len(coils)
    if ports == 0 and not magnets:
        _refuse(f"{kind} needs a port: give coils or conductors" + (
            " (or a material with remanent_flux_density)" if kind == MAGNETOSTATICS else ""), f"{path}.coils",
            "E-KEY-MISSING")
    if ports > MAXIMUM_PORTS:
        _refuse(f"at most {MAXIMUM_PORTS} ports (coils and conductors together)", f"{path}.coils", "E-DOMAIN")
    if p.get("solver") == "hx-pcg" and (nonlinear or magnets):
        key, region = ("bh_model", nonlinear[0]) if nonlinear else ("remanent_flux_density", magnets[0])
        _refuse(f"solver hx-pcg takes linear documents without magnets; materials.{plan.regions[region]}.{key} needs "
                "the direct solver (remove solver)", f"{path}.solver")
    if nonlinear and ports != 1:
        _refuse(f"a nonlinear bh_model is solved for one excitation: give exactly one coil or conductor, not "
                f"{ports}", f"{path}.coils" if coils else f"{path}.conductors")
    if nonlinear and magnets:
        _refuse(f"{MAGNETOSTATICS} does not combine permanent magnets with a bh_model (the engine refuses it)",
                f"materials.{plan.regions[magnets[0]]}.remanent_flux_density")
    if kind == EDDY and not float(p["frequency"]) > 0:
        _refuse("must be positive", f"{path}.frequency", "E-DOMAIN")
    for coil, spec in coils:
        check_coil(f"{path}.coils.{coil}", spec)
    walls = list(p.get("flux_walls") or [])
    for key in walls:
        _check_key(plan, comp, key, f"{path}.flux_walls", "Flux wall")
    for cname, spec in conductors:
        where = f"{path}.conductors.{cname}"
        if spec["region"] not in plan.regions:
            _refuse(f"no region of that name; the regions are {t3.plain(sorted(plan.regions))}", f"{where}.region",
                    "E-SELECTION-UNKNOWN")
        terminals = spec["terminals"]
        if len(terminals) != 2 or terminals[0] == terminals[1]:
            _refuse("give two distinct boundary names [inflow, outflow]", f"{where}.terminals")
        for i, key in enumerate(terminals):
            _check_key(plan, comp, key, f"{where}.terminals[{i}]", "Terminal")
        if not walls:
            _refuse("a conductor's terminals must lie on flux walls; give flux_walls", f"{path}.flux_walls",
                    "E-KEY-MISSING")
        if not float(spec["current"]) > 0:
            _refuse("must be positive (the current amplitude)", f"{where}.current", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solver inputs

def _faces_key(faces):
    return {tuple(f) for f in np.sort(np.asarray(faces, dtype=np.int64), axis=1).tolist()}


def check_conductors_once(path, mesh, conductors, terminals):
    """Refuse (``E-CONTRACT`` at the later name) two conductors of which one has a terminal on the metal of the other.
    ``terminals`` is ``{name: (faces, faces)}``.

    Between the same two terminal faces, in either order, they are one port, whose impedance matrix does not exist. Otherwise
    the current of one passes through a terminal of the other, and the engine's port currents are not those of the terminals:
    a cross driven from arm to arm had its resistance 37 % high beside a second entry, and each of two bars side by side a
    fifth of its own. Two pieces of one region that do not touch are two conductors, and so are two that are joined only
    away from their terminals. The engines refuse the same; here the message has the document's names."""
    from scipy.sparse import coo_array
    from scipy.sparse.csgraph import connected_components
    tets, regions, names = np.asarray(mesh.tets)[:, :4], np.asarray(mesh.regions), list(mesh.region_names)
    nodes, seen = len(mesh.nodes), []
    for name, spec in conductors:
        region, where = spec["region"], f"{path}.conductors.{name}"
        metal = tets[regions == names.index(region)]
        links = (np.ones(3 * len(metal)), (np.repeat(metal[:, 0], 3), metal[:, 1:].ravel()))
        piece = connected_components(coo_array(links, shape=(nodes, nodes)), directed=False)[1]
        ends = np.unique(np.concatenate([np.ravel(f) for f in terminals[name]]))
        own = np.isin(piece, np.unique(piece[ends]))
        faces = frozenset(frozenset(_faces_key(f)) for f in terminals[name])
        for other, there, its_faces, its_ends, its_own in seen:
            if not (own[its_ends].any() or its_own[ends].any()):
                continue
            if there == region and faces == its_faces:
                _refuse(f"{where}: {name!r} and {other!r} are the same conductor (region {region!r} between the same "
                        "terminals); give it once, with its whole current", where)
            metal_of = f"region {region!r}" if there == region else f"regions {there!r} and {region!r}, which touch"
            _refuse(f"{where}: {name!r} and {other!r} share metal at a terminal ({metal_of}), and the current of one would pass "
                    "through the terminal of the other: there is no resistance of each. "
                    + ("" if there == region else "Leave a gap that does not conduct between them, or make them one region. ")
                    + "Give one piece of metal one entry with two terminals. Faces at one potential can be one terminal, "
                    "through a selection such as {\"boundary\": {\"any\": [\"bar.e1\", \"bar.e3\"]}}; a conductor with "
                    "separate currents at three or more terminals is not available", where)
        seen.append((name, region, faces, ends, own))


class Inputs:
    """What the galerkin calls of one document take: the solver mesh (flux walls tagged), the per-tetrahedron
    ``relative_permeability`` and ``electrical_conductivity``, the port currents (conductors first, then coils),
    the per-ampere current densities of the ports (magnetostatics) or the galerkin ``Conductor`` and
    ``StrandedCoil`` entries (eddy currents), the nonlinear curves and the magnets."""

    def __init__(self, **values):
        self.__dict__.update(values)


def solver_inputs(doc, mesh, built) -> Inputs:
    from galerkin.eddy_current3d import Conductor, StrandedCoil
    from galerkin.magnetostatics3d import conduction_current_density
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    path = f"physics.{name}"
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    sigma = np.zeros(mesh.num_tets)
    mur = np.ones(mesh.num_tets)
    curves, magnets = {}, {}
    for i, r in enumerate(mesh.region_names):
        m = materials[table[r]]
        mur[regions == i] = complex(m.get("relative_permeability", 1.0)).real
        if kind == EDDY:
            sigma[regions == i] = float(m.get("electrical_conductivity", 0.0))
        elif "bh_model" in m:
            curves[r] = _bh_model(kind, f"materials.{table[r]}.bh_model", m["bh_model"])
        elif "remanent_flux_density" in m:
            magnets[r] = (np.array([float(v) for v in m["remanent_flux_density"]]),
                          complex(m.get("relative_permeability", 1.0)).real)
    densities, space = coil_current_densities(doc, mesh, sigma)
    walls = {key: thermal3d_natural.selection_faces(doc, mesh, built, key) for key in p.get("flux_walls") or []}
    for key, faces in walls.items():
        if not len(faces):
            _refuse("selects no mesh face", f"{path}.flux_walls", "E-SELECTION-UNKNOWN")
    wall_faces = set().union(*(_faces_key(f) for f in walls.values())) if walls else set()
    smesh = thermal3d_natural.tagged(mesh, walls) if walls else mesh
    conductors, coils = _ports(p)
    terminals = {}
    for cname, spec in conductors:
        where = f"{path}.conductors.{cname}"
        pair = []
        for i, key in enumerate(spec["terminals"]):
            faces = thermal3d_natural.selection_faces(doc, mesh, built, key, f"{where}.terminals[{i}]")
            if not len(faces):
                _refuse("selects no mesh face", f"{where}.terminals[{i}]", "E-SELECTION-UNKNOWN")
            if not _faces_key(faces) <= wall_faces:
                _refuse(f"terminal {key} is not on a flux wall; a conductor's current enters and leaves through "
                        "flux walls (name the boundary, or the boundary it lies on, in flux_walls)",
                        f"{where}.terminals[{i}]")
            pair.append(np.asarray(faces))
        terminals[cname] = tuple(pair)
    currents = [float(spec["current"]) for _c, spec in conductors] + [float(spec["current"]) for _c, spec in coils]
    port_names = [c for c, _s in conductors] + [c for c, _s in coils]
    out = Inputs(mesh=smesh, flux_walls=list(walls), relative_permeability=mur, electrical_conductivity=sigma,
                 currents=currents, port_names=port_names, curves=curves, magnets=magnets,
                 space=space if smesh is mesh else None)
    if kind == EDDY:
        check_conductors_once(path, mesh, conductors, terminals)
        out.conductors = [Conductor(spec["region"], terminals[cname]) for cname, spec in conductors]
        out.stranded_coils = [StrandedCoil(d, 0.0) for d in densities.values()]
        return out
    per_ampere = []
    for cname, spec in conductors:
        try:
            j, _info = conduction_current_density(smesh, spec["region"], current=1.0, terminals=terminals[cname])
        except ValueError as exc:
            _refuse(f"{path}.conductors.{cname}: the conductor cannot carry its current: {exc}",
                    f"{path}.conductors.{cname}")
        per_ampere.append(j)
    per_ampere += list(densities.values())
    out.unit_current_densities = per_ampere
    return out


# ----------------------------------------------------------------------------- the solves

def direct_solve_bytes(edges, nodes, sides):
    """The expected peak memory of the process in a direct magnetostatic solve of ``edges - nodes`` unknowns, about the
    cotree edges, in a body whose bounding box has ``sides``: a flat one fills less, by its flatness, the shortest side
    over the cube root of the box's volume."""
    base, coefficient, power, flat_power = DIRECT_MEMORY
    flatness = min(sides) / float(np.prod(sides)) ** (1 / 3)
    return (base + coefficient * max(0, edges - nodes) ** power * flatness ** flat_power) * 2 ** 20


def memory_verdict(needed, available):
    """``"refuse"``, ``"warn"`` or None for an expected peak against the memory available (None: unknown)."""
    if available is None or needed <= NOTED_RATIO * available:
        return None
    return "refuse" if needed > REFUSED_RATIO * available else "warn"


def _check_memory(inputs, solver, path):
    """``(direct_fallback, note)``: refuse a direct solve far larger than the memory available, before it starts: the
    system would end the process without an error."""
    from galerkin.edge3d import EdgeSpace3D
    from .available_memory import available_bytes
    edges = (inputs.space or EdgeSpace3D(inputs.mesh)).num_edges
    needed = direct_solve_bytes(edges, inputs.mesh.num_nodes, np.ptp(inputs.mesh.nodes, axis=0))
    available = available_bytes()
    verdict = memory_verdict(needed, available)
    if solver == "hx-pcg":
        return verdict != "refuse", None
    if verdict is None:
        return True, None
    sizes = f"the direct solve of {edges:,} edges needs about {needed / 2 ** 30:.1f} GiB and " \
            f"{available / 2 ** 30:.1f} GiB are available"
    other = ("enlarge mesh.element_size" if inputs.curves or inputs.magnets else
             f'set {path}.solver to "hx-pcg" (needs galerkin[amg]) or enlarge mesh.element_size')
    if verdict == "refuse":
        _refuse(f"{sizes}; {other}", path if inputs.curves or inputs.magnets else f"{path}.solver", "E-DOMAIN")
    return True, (f"note: memory may run out (the estimate can be a third too low): {sizes}; if the run stops "
                  f"without a result, {other}")


def solve_magnetostatics(inputs, solver="direct", direct_fallback=True):
    """``(fields, inductance)`` of the galerkin calls for a magnetostatic document's inputs: fields = (B (T, 3),
    vector potential (E,), magnetic energy, coenergy or None, flux linkage per port (k,), source current density
    (T, 3), newton history or ()); inductance = (linkage form, energy form) or None for a nonlinear document."""
    from galerkin.magnetostatics3d import inductance_matrix_3d, solve_magnetostatics_3d
    mesh, I = inputs.mesh, np.asarray(inputs.currents, dtype=float)
    scaled = [j * i for j, i in zip(inputs.unit_current_densities, I)]
    source = np.sum(scaled, axis=0) if scaled else np.zeros((mesh.num_tets, 3))
    mur = inputs.relative_permeability
    kw = {"flux_walls": inputs.flux_walls}
    if solver != "direct":
        kw.update(solver=solver, direct_fallback=direct_fallback)
    if inputs.space is not None:
        kw["space"] = inputs.space
    linked = None
    if not inputs.curves and scaled:
        linked = inductance_matrix_3d(mesh, current_densities=scaled, currents=I, relative_permeability=mur,
                                      flux_walls=inputs.flux_walls, solver=solver, direct_fallback=direct_fallback)
        inputs.solver_info = linked[2].solver_info
    if inputs.curves:
        base = mur.copy()
        res = solve_magnetostatics_3d(mesh, current_density=source, relative_permeability=base,
                                      magnetic_material=inputs.curves, **kw)
        a, B = np.asarray(res.vector_potential), np.asarray(res.magnetic_flux_density)
        linkage = np.array([float(np.asarray(res.load) @ a) / I[0]])
        return (B, a, float(res.magnetic_energy), float(res.magnetic_coenergy), linkage, source,
                tuple(res.newton_history)), None
    if inputs.magnets:
        base = mur.copy()
        regions = np.asarray(mesh.regions)
        for r in inputs.magnets:
            base[regions == list(mesh.region_names).index(r)] = 1.0
        res = solve_magnetostatics_3d(mesh, current_density=source, relative_permeability=base,
                                      permanent_magnet=inputs.magnets, **kw)
        a, B = np.asarray(res.vector_potential), np.asarray(res.magnetic_flux_density)
        energy = float(res.magnetic_energy)
    else:
        res = linked[2]
        a = np.asarray(res.vector_potential).sum(axis=1)
        B = np.asarray(res.magnetic_flux_density).sum(axis=2)
        # the engine's own sum: beside iron of a large permeability it does not go through the assembled matrix
        energy = 0.5 * float(I @ np.asarray(linked[1]) @ I)
    if linked is None:
        return (B, a, energy, None, np.zeros(0), source, ()), None
    load = np.asarray(linked[2].load)
    linkage = np.array([float(load[:, k] @ a) / I[k] for k in range(len(I))])
    return (B, a, energy, None, linkage, source, ()), (np.asarray(linked[0]), np.asarray(linked[1]))


def magnetic_field(inputs, B):
    """H (T, 3) A/m at the tetrahedra: nu B in linear media, (B - B_r) / (mu0 mu_rec) in magnets and
    h(|B|) B / |B| from each curve's law (``frohlich_h``, ``table_h``) in nonlinear media."""
    from scipy.constants import mu_0
    mesh = inputs.mesh
    H = B / (mu_0 * inputs.relative_permeability)[:, None]
    regions = np.asarray(mesh.regions)
    names = list(mesh.region_names)
    for r, (br, rec) in inputs.magnets.items():
        mask = regions == names.index(r)
        H[mask] = (B[mask] - br[None, :]) / (mu_0 * rec)
    for r, curve in inputs.curves.items():
        mask = regions == names.index(r)
        size = np.linalg.norm(B[mask], axis=1)
        h = curve_h(curve, size)
        scale = np.divide(h, size, out=np.zeros_like(size), where=size > 0)
        H[mask] = B[mask] * scale[:, None]
    return H


def curve_h(curve, B):
    """H >= 0 of one curve (``FrohlichBH`` or ``BHCurve``) at the flux densities |B|, in any shape."""
    if hasattr(curve, "saturation_flux_density"):
        return frohlich_h(B, curve.initial_relative_permeability, curve.saturation_flux_density)
    return table_h(B, np.asarray(curve.magnetic_flux_density), np.asarray(curve.magnetic_field))


def frohlich_h(B, initial_relative_permeability, saturation_flux_density):
    """H >= 0 of ``B = mu0 H + H / (a + b H)``, a = 1/(mu0 (mu_i - 1)), b = 1/B_s: the positive root of
    ``mu0 b H^2 + (mu0 a + 1 - b B) H - a B = 0``, written without cancellation."""
    from scipy.constants import mu_0
    B = np.asarray(B, dtype=float)
    a, b = 1.0 / (mu_0 * (initial_relative_permeability - 1.0)), 1.0 / saturation_flux_density
    c2, c1, c0 = mu_0 * b, mu_0 * a + 1.0 - b * B, a * B
    root = np.sqrt(c1 * c1 + 4.0 * c2 * c0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(c1 > 0, 2.0 * c0 / np.where(c1 > 0, c1 + root, 1.0), (root - c1) / (2.0 * c2))


def table_h(B, table_b, table_h_values):
    """H of a B-H table: the PCHIP interpolant of H(B), continued beyond the last point with the vacuum slope."""
    from scipy.constants import mu_0
    from scipy.interpolate import PchipInterpolator
    B = np.asarray(B, dtype=float)
    top, end = float(table_b[-1]), float(table_h_values[-1])
    inside = PchipInterpolator(table_b, table_h_values, extrapolate=False)(np.minimum(B, top))
    return np.where(B > top, end + (B - top) / mu_0, inside)


def solve_eddy(inputs, frequency):
    """galerkin's ``EddyCurrent3DResult`` for an eddy-current document's inputs."""
    from galerkin.eddy_current3d import solve_eddy_current_3d
    kw = {"angular_frequency": 2 * np.pi * float(frequency), "electrical_conductivity": inputs.electrical_conductivity,
          "relative_permeability": inputs.relative_permeability, "flux_walls": inputs.flux_walls,
          "conductors": inputs.conductors, "stranded_coils": inputs.stranded_coils}
    if inputs.space is not None:
        kw["space"] = inputs.space
    return solve_eddy_current_3d(inputs.mesh, **kw)


def eddy_fields(eddy, inputs):
    """(J (T, 3), B (T, 3), loss density (T,), induced power, power per region) at the port currents: J = sigma E
    and B in the public exp(-i omega t) convention, galerkin's ``induction_current_density_3d`` and
    ``induction_flux_density_3d``; the loss is ``induction_loss_density_3d``."""
    from galerkin.induction_heating3d import (induction_current_density_3d, induction_flux_density_3d,
                                              induction_loss_density_3d)
    sigma, currents = inputs.electrical_conductivity, inputs.currents
    B = np.array(induction_flux_density_3d(eddy, current=currents))
    J = np.array(induction_current_density_3d(eddy, electrical_conductivity=sigma, current=currents))
    q = np.asarray(induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=currents))
    power = q * eddy.mesh.volumes()
    regions = np.asarray(eddy.mesh.regions)
    by_region = {r: float(np.sum(power[regions == i])) for i, r in enumerate(eddy.mesh.region_names)}
    return J, B, q, float(np.sum(power)), by_region


# ----------------------------------------------------------------------------- running

def _check_solver(doc):
    """Refuse, before any mesh, a ``solver`` whose optional dependency is not installed."""
    from importlib.util import find_spec
    name, p = next(iter(doc.si["physics"].items()))
    if p.get("solver") == "hx-pcg" and find_spec("pyamg") is None:
        _refuse('solver hx-pcg needs PyAMG, an optional dependency: pip install "galerkin[amg]"',
                f"physics.{name}.solver")


def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run_magnetic3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _check_solver(doc)
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def build_magnetic3d_mesh(document, component: str | None = None):
    """The mesh ``em.magnetostatics3d`` and ``em.eddy_current3d`` solve a document's ``3d`` component on:
    ``build_thermal3d_mesh``'s."""
    return t3.build_thermal3d_mesh(document, component)


def solve_magnetic3d(doc, mesh, verbose=True):
    """Solve an ``em.magnetostatics3d`` or ``em.eddy_current3d`` document on an existing mesh:
    ``build_thermal3d_mesh``'s result for the document, or that mesh read back by ``mesh3d_from_arrays``. The
    result is ``simcase.run``'s, bit for bit, with no mesh time."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    if doc.sole_physics()[1].get("type") not in TYPES:
        raise DocumentError(f"solve_magnetic3d takes an {MAGNETOSTATICS} or {EDDY} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    _check_solver(doc)
    mesh, route, built = t3._accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _flag_saturation(doc, mesh, inputs, magnetic_flux_density):
    """``W-SATURATION`` (``saturation``) of the regions without a B-H curve."""
    from .saturation import OWN_CONSTANT, saturation_notes
    regions, names, table = np.asarray(mesh.regions), list(mesh.region_names), t3._region_materials(doc, mesh)
    constant = {r: float(inputs.relative_permeability[np.argmax(regions == i)]) for i, r in enumerate(names)
                if r not in (inputs.curves or {}) and np.any(regions == i)}
    ports = len(inputs.port_names)
    refused = ("beside permanent magnets" if inputs.magnets else f"with {ports} coils and conductors, only with one" if ports > 1 else None)
    advice = "Give the material its B-H curve instead (bh_model)" if refused is None else (
        f"{MAGNETOSTATICS} takes no B-H curve {refused}: {OWN_CONSTANT}")
    doc.diagnostics.extend(saturation_notes(
        np.asarray(magnetic_flux_density), constant, np.asarray(mesh.volumes()),
        np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1), regions, names, table, axes=("x", "y", "z"),
        advice=advice))


#: the starts of galerkin.magnetostatics3d's words for a nonlinear Newton that stopped (it raises ValueError for them)
_NOT_CONVERGED = ("Newton did not reach", "the line search found no decrease", "nonfinite residual at Newton iteration")


def _solve(doc, mesh, route, built, t_mesh, verbose):
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    inputs = solver_inputs(doc, mesh, built)
    solver, note = p.get("solver", "direct"), None
    if kind == MAGNETOSTATICS:
        direct_fallback, note = _check_memory(inputs, solver, path)
    if note is not None:                       # now: a process the system ends has no summary to read it in
        print(note, file=sys.stderr, flush=True)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        if kind == EDDY:
            from galerkin.eddy_current3d import ConductorLossWarning, SkinDepthWarning

            from ._late_notes import LOSS, SKIN, noted
            with noted(doc, SkinDepthWarning, SKIN), noted(doc, ConductorLossWarning, LOSS):
                eddy = solve_eddy(inputs, p["frequency"])
            solved = (eddy, *eddy_fields(eddy, inputs))
        else:
            solved = solve_magnetostatics(inputs, solver, direct_fallback)
    except ValueError as exc:
        if kind == MAGNETOSTATICS and str(exc).startswith(_NOT_CONVERGED):
            raise DocumentError(
                f"{path}: the nonlinear {kind} solve did not converge; no result is returned. The engine: {exc}. "
                "Next step: run it at a smaller coil or conductor current first, where the bh_model saturates less, "
                "and raise the current over several runs", path=path, code="E-SOLVE-STOPPED") from exc
        raise DocumentError(f"{path}: the {kind} solve refused the document: {exc}", path=path,
                            code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    timings = {"mesh": t_mesh, "solve": t_solve}
    if kind == EDDY:
        result = EddyCurrent3DRunResult(doc, mesh, inputs, solved, route, timings, built)
        warn_skin_depth(doc, mesh, inputs.electrical_conductivity, inputs.relative_permeability,
                        2.0 * np.pi * float(p["frequency"]), result.loss_density,
                        loss_error(eddy, inputs.currents, inputs.electrical_conductivity, inputs.relative_permeability))
        report_solid(doc, mesh, solved[2], inputs.relative_permeability, t3._region_materials(doc, mesh))
        printed = [doc.summary(), f"induced_power {result.induced_power:.12g} W; " + ", ".join(
            f"{r} {v:.6g} W" for r, v in result.region_power.items() if v)]
    else:
        result = Magnetostatics3DRunResult(doc, mesh, inputs, solved, route, timings, built)
        _flag_saturation(doc, mesh, inputs, result.magnetic_flux_density)
        printed = [doc.summary(), f"magnetic_energy {result.magnetic_energy:.12g} J"]
        if result.newton_history:
            last = result.newton_history[-1]
            printed.append(f"Newton: {int(last[0])} iterate(s), relative residual {last[1]:.3g}")
        if result.solver_report is not None:
            report = result.solver_report
            printed.append("solver hx-pcg: not accepted; solved by the direct factorization instead"
                           if report["path"] == "direct-fallback" else
                           f"solver hx-pcg: {report['iterations']} iteration(s), last correction "
                           f"{report['last_correction']:.3g}, estimated error of B {report['estimated_error']:.2g}")
    if note is not None:
        printed.insert(1, note)
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the results

class _Magnetic3DResult:
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, inputs, solved, route, timings, built=None):
        self.doc = doc
        self.mesh = mesh
        self.inputs = inputs
        self.solved = solved
        self.route = route
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def _base_arrays(self):
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}

    def _summary(self, extra) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"},
                  "flux_walls": list(p.get("flux_walls") or [])}
        conductors, coils = _ports(p)
        ports = {}
        for cname, spec in conductors:
            ports[cname] = {"kind": "conductor", "region": spec["region"], "terminals": list(spec["terminals"]),
                            "current": vo(float(spec["current"]), "current")}
        for coil, spec in coils:
            ports[coil] = {"kind": "coil", "type": spec["type"], "turns": int(spec["turns"]),
                           "current": vo(float(spec["current"]), "current")}
        result["ports"] = ports
        result.update(extra(ports))
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as ``joule.steady3d`` writes them."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete magnetic result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self._array_items(), extra))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


class Magnetostatics3DRunResult(_Magnetic3DResult):
    """The result of an ``em.magnetostatics3d`` run: the mesh (metres), the solver inputs and the fields at the
    port currents (``magnetic_flux_density``, ``magnetic_field``, ``vector_potential``), the magnetic energy (and
    coenergy for a nonlinear document), the flux linkage of every port and, for a linear document with ports, the
    inductance matrix in its linkage and energy forms."""

    physics_type = MAGNETOSTATICS
    result_format = RESULT_FORMATS[MAGNETOSTATICS]

    @property
    def magnetic_flux_density(self):
        return self.solved[0][0]

    @property
    def vector_potential(self):
        return self.solved[0][1]

    @property
    def magnetic_energy(self) -> float:
        return self.solved[0][2]

    @property
    def magnetic_coenergy(self):
        return self.solved[0][3]

    @property
    def flux_linkage(self):
        """(ports,) Wb: the linkage of every port (conductors first, then coils) at the port currents."""
        return self.solved[0][4]

    @property
    def source_current_density(self):
        return self.solved[0][5]

    @property
    def newton_history(self) -> tuple:
        """Nonlinear documents: galerkin's (count, residual, update, fraction, energy) per Newton iterate."""
        return self.solved[0][6]

    @property
    def inductance(self):
        """(ports, ports) H, the linkage form b_i . a_j / (I_i I_j); None for a nonlinear document."""
        return None if self.solved[1] is None else self.solved[1][0]

    @property
    def inductance_energy_form(self):
        """(ports, ports) H from the energies of the port fields and their sums; None for a nonlinear document."""
        return None if self.solved[1] is None else self.solved[1][1]

    @property
    def solver_report(self) -> dict | None:
        """What a ``solver: "hx-pcg"`` document's solve did: ``path`` ("hx-pcg" or "direct-fallback"),
        ``iterations``, ``last_correction`` (relative) and ``largest_accepted_correction``, the limit it is held to, and
        ``estimated_error`` of the flux density (relative to its largest); None for a direct document."""
        if self.doc.si["physics"][next(iter(self.doc.si["physics"]))].get("solver", "direct") == "direct":
            return None
        info = self.inputs.solver_info
        accepted = info["path"] == "hx-pcg"
        return {"path": info["path"], "iterations": int(info["iterations"]) if "iterations" in info else None,
                "last_correction": float(info["last_correction"]) if accepted else None,
                "largest_accepted_correction": float(info["acceptance"]) if accepted else None,
                "estimated_error": float(info["estimated_error"]) if accepted else None}

    def magnetic_field(self):
        """(T, 3) A/m: H from B and each material's law."""
        return magnetic_field(self.inputs, self.magnetic_flux_density)

    def relative_permeability(self):
        """(T,): mu_r of every tetrahedron; the recoil permeability in magnets and the secant |B| / (mu0 |H|) in
        nonlinear media (the initial permeability where B = 0)."""
        from scipy.constants import mu_0
        mur = np.array(self.inputs.relative_permeability, dtype=float)
        if self.inputs.curves:
            B, H = self.magnetic_flux_density, self.magnetic_field()
            regions = np.asarray(self.mesh.regions)
            names = list(self.mesh.region_names)
            for r, curve in self.inputs.curves.items():
                mask = regions == names.index(r)
                b, h = np.linalg.norm(B[mask], axis=1), np.linalg.norm(H[mask], axis=1)
                if hasattr(curve, "saturation_flux_density"):
                    initial = curve.initial_relative_permeability
                else:
                    t_b, t_h = np.asarray(curve.magnetic_flux_density), np.asarray(curve.magnetic_field)
                    initial = float(t_b[1] / t_h[1]) / mu_0 if len(t_b) > 1 else 1.0
                mur[mask] = np.where(h > 0, b / (mu_0 * np.where(h > 0, h, 1.0)), initial)
        return mur

    def arrays(self) -> dict:
        return {**self._base_arrays(),
                "relative_permeability": self.relative_permeability(),
                "current_density": np.asarray(self.source_current_density, dtype=float),
                "magnetic_flux_density": np.asarray(self.magnetic_flux_density, dtype=float),
                "magnetic_field": np.asarray(self.magnetic_field(), dtype=float)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object

        def extra(ports):
            out = {"magnetic_energy": vo(self.magnetic_energy, "magnetic_energy")}
            if self.magnetic_coenergy is not None:
                out["magnetic_coenergy"] = vo(self.magnetic_coenergy, "magnetic_coenergy")
            for k, port in enumerate(ports.values()):
                port["flux_linkage"] = vo(float(self.flux_linkage[k]), "flux_linkage")
            if self.inductance is not None:
                out["inductance_matrix"] = [[float(v) for v in row] for row in self.inductance]
                out["inductance_matrix_energy_form"] = [[float(v) for v in row]
                                                        for row in self.inductance_energy_form]
            if self.newton_history:
                last = self.newton_history[-1]
                out["newton"] = {"iterations": int(last[0]), "relative_residual": float(last[1]),
                                 "relative_correction": float(last[2])}
            if self.solver_report is not None:
                out["solver"] = {"requested": "hx-pcg", **self.solver_report}
            out["nonlinear_regions"] = sorted(self.inputs.curves)
            out["magnet_regions"] = sorted(self.inputs.magnets)
            return out
        return self._summary(extra)


class EddyCurrent3DRunResult(_Magnetic3DResult):
    """The result of an ``em.eddy_current3d`` run: the mesh (metres), galerkin's ``EddyCurrent3DResult``
    (``eddy_current``), the current density sigma E and the flux density at the port currents (public
    exp(-i omega t) convention), the loss density, the loss per region and the port impedance."""

    physics_type = EDDY
    result_format = RESULT_FORMATS[EDDY]

    @property
    def eddy_current(self):
        return self.solved[0]

    @property
    def current_density(self):
        return self.solved[1]

    @property
    def magnetic_flux_density(self):
        return self.solved[2]

    @property
    def loss_density(self):
        return self.solved[3]

    @property
    def induced_power(self) -> float:
        return self.solved[4]

    @property
    def region_power(self) -> dict:
        return dict(self.solved[5])

    def impedance(self):
        """(ports, ports) complex ohm in the public exp(-i omega t) convention: R - i omega L."""
        from galerkin.induction_heating3d import induction_port_impedance_3d
        return np.array(induction_port_impedance_3d(self.eddy_current))

    def resistance_inductance(self):
        """((ports, ports) ohm, (ports, ports) H): R = Re Z and L = Im Z / omega of the solve's Z = R + j omega L."""
        z = np.asarray(self.eddy_current.impedance, dtype=complex)
        return z.real.copy(), z.imag / float(self.eddy_current.angular_frequency)

    def arrays(self) -> dict:
        J, B = self.current_density, self.magnetic_flux_density
        return {**self._base_arrays(),
                "relative_permeability": np.asarray(self.inputs.relative_permeability, dtype=float),
                "electrical_conductivity": np.asarray(self.inputs.electrical_conductivity, dtype=float),
                "current_density": np.ascontiguousarray(J, dtype=complex),
                "magnetic_flux_density": np.ascontiguousarray(B, dtype=complex),
                "joule_power_density": np.asarray(self.loss_density, dtype=float)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        p = next(iter(self.doc.si["physics"].values()))

        def extra(ports):
            z = self.impedance()
            resistance, inductance = self.resistance_inductance()
            for k, port in enumerate(ports.values()):
                port["resistance"] = vo(float(resistance[k, k]), "resistance")
                port["inductance"] = float(inductance[k, k])
            return {"frequency": vo(float(p["frequency"]), "frequency"),
                    "phase_convention": PHASE,
                    "impedance_matrix": {"re": [[float(v) for v in row] for row in z.real],
                                         "im": [[float(v) for v in row] for row in z.imag]},
                    "resistance_matrix": [[float(v) for v in row] for row in resistance],
                    "inductance_matrix": [[float(v) for v in row] for row in inductance],
                    "induced_power": vo(self.induced_power, "electric_power"),
                    "region_power": {r: vo(v, "electric_power") for r, v in self.region_power.items()},
                    "edges": int(self.eddy_current.space.num_edges)}
        return self._summary(extra)


def summary_magnetic3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    kind = p["type"]
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    what = ("3D magnetostatics (DC ports" + (", nonlinear B-H" if any(
        "bh_model" in m for m in doc.si["materials"].values()) else "") + ")" if kind == MAGNETOSTATICS
            else f"3D eddy currents at {_authored(doc, f'{where}.frequency')}")
    conductors, coils = _ports(p)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {what}, on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}"]
    ports = [f"conductor {c}: {s['region']}, {_authored(doc, f'{where}.conductors.{c}.current')}"
             for c, s in conductors]
    ports += [f"coil {c}: {int(s['turns'])} turn(s), {_authored(doc, f'{where}.coils.{c}.current')}"
              for c, s in coils]
    out.append("  ports " + ("; ".join(ports) if ports else "none (permanent magnets only)"))
    if p.get("flux_walls"):
        out.append(f"  flux_walls {t3.plain(p['flux_walls'])}; other outer faces natural (n x H = 0)")
    else:
        out.append("  outer faces natural (n x H = 0)")
    out.append(f"  result: {RESULT_FORMATS[kind]}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=56,
    validate=validate_magnetic3d, run=run_magnetic3d, summary=summary_magnetic3d,
    result_types=(Magnetostatics3DRunResult, EddyCurrent3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for em.magnetostatics3d and em.eddy_current3d",
    slots=all_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
