# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.induction_heating3d``: steady induction heating of a ``3d`` component (format 0.3).

On the mesh of ``thermal.steady3d`` (``simcase.thermal3d``: the same routes, boundary names and selectors) the kind
solves, one way:

1. time-harmonic eddy currents, ``galerkin.eddy_current3d.solve_eddy_current_3d`` (A*-V on lowest-order Nedelec
   tetrahedra) at ``frequency``, driven by stranded solenoid ``coils``: each coil is a winding of ``turns`` turns
   spread uniformly over the annulus ``inner_radius <= r <= outer_radius`` around the z-parallel axis through
   ``center``, between ``zmin`` and ``zmax``, carrying the real current amplitude ``current``. Its current density per
   ampere is ``galerkin.magnetostatics3d.curl_current_density`` of the field ``T = z_hat (turns / (zmax - zmin))
   tau(r) chi(z)`` (``tau`` 1 inside the winding, falling linearly to 0 across it, 0 beyond; ``chi`` 1 on [zmin,
   zmax]): an azimuthal current inside the annulus, divergence free on the mesh by construction;
2. steady heat, ``galerkin.induction_heating3d.solve_steady_induction_heat_3d``: the time-averaged induced loss of
   every tetrahedron as the heat source, with ``thermal.steady3d``'s ``prescribed_temperature``,
   ``inward_heat_flux`` and ``convection``.

Materials give ``electrical_conductivity`` (absent: 0 S/m, a non-conductor), ``relative_permeability`` (absent: 1)
and ``thermal_conductivity``. The winding's own resistance loss is not a heat source. Outer faces without a
``flux_walls`` entry are natural (n x H = 0). See ``docs/packages/simcase/em_induction_heating3d.md``.
"""

from __future__ import annotations

import time

import numpy as np

from . import thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "em.induction_heating3d"
KIND_NAME = "em_induction_heating3d"
RESULT_FORMAT = "em.induction_heating3d-result-v1"
FIELD_LAYOUT = "induction3d-p1-node-tet-regions-v1"
#: the most coils one document gives
MAXIMUM_COILS = 8
#: a coil's current density must vanish in conducting tetrahedra to this fraction of its largest value (galerkin's)
COIL_LEAK = 1e-9
COIL_TYPES = ("solenoid",)
ENTRY_KEYS = frozenset({"type", "frequency", "coils", "flux_walls", "prescribed_temperature", "inward_heat_flux",
                        "convection"})
COIL_KEYS = ("type", "center", "inner_radius", "outer_radius", "zmin", "zmax", "turns", "current")
LABELS = {"prescribed_temperature": "Fixed temperature", "inward_heat_flux": "Heat flux", "convection": "Convection",
          "flux_walls": "Flux wall"}
PHASE = ("magnetic_flux_density_real and _imag: the phasor at the coil currents in the public exp(-i omega t) "
         "convention, B(t) = Re(B exp(-i omega t))")
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "loss_density": ("heat_source_density", "tetrahedron_centroids", None),
    "magnetic_flux_density_real": ("magnetic_flux_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "magnetic_flux_density_imag": ("magnetic_flux_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", ["x", "y", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),
    "thermal_prescribed_node_ids": (None, "thermal_prescribed_nodes", None),
    "prescribed_temperature": ("prescribed_temperature", "thermal_prescribed_nodes", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    c = "coils.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           q("frequency", "frequency", required=True),
           obj("coils", required=True), obj(c),
           {"pattern": f"{p}.{c}.type", "kind": "enum", "values": list(COIL_TYPES), "required": True},
           q(f"{c}.center", "position", ("SL",), required=True),
           q(f"{c}.inner_radius", "length", required=True), q(f"{c}.outer_radius", "length", required=True),
           q(f"{c}.zmin", "length", required=True), q(f"{c}.zmax", "length", required=True),
           q(f"{c}.turns", "turn_count", ("BC",), required=True),
           q(f"{c}.current", "current", required=True),
           {"pattern": f"{p}.flux_walls", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.flux_walls[]", "kind": "string"},
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True)]
    for key in ("electrical_conductivity", "relative_permeability", "thermal_conductivity"):
        out.append(refused(key, f"{TYPE} takes {key} from materials.<m>"))
    out += [refused("heat_source_density", f"{TYPE} is heated by its induced loss only; an additional heat source is "
                                           "not supported"),
            refused("element_order", f"{TYPE} solves on linear tetrahedra (lowest-order Nedelec edges); "
                                     "element_order is not taken"),
            refused("initial_temperature", f"{TYPE} is one way at a constant conductivity; a temperature-dependent "
                                           "conductivity is not taken"),
            refused("iteration", f"{TYPE} is one way at a constant conductivity; it takes no iteration"),
            refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body)",
                    "E-KEY-UNKNOWN")]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability", "thermal_conductivity"]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of induction documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of induction documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of induction documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _refuse_03(tree):
    """An induction document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


def _check_key(plan, comp, group, key, where):
    label = LABELS[group]
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"no tag of that name on the extrude route; expected one of {t3.plain(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, label)
    else:
        t3._boundary_faces(plan, comp, key, where, label)


def validate_induction_heating3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    extra = sorted(set(p) - ENTRY_KEYS)
    if extra:
        _refuse(f"{TYPE} does not take {extra[0]}; it takes {t3.plain(sorted(ENTRY_KEYS - {'type'}))}",
                f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'required by {TYPE} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, TYPE)
    comp = doc.component
    materials = doc.si["materials"]
    conducting = []
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        m = materials[mname]
        if "thermal_conductivity" not in m:
            _refuse(t3.property_missing("thermal_conductivity", mname, region, TYPE),
                    f"{where}.thermal_conductivity", "E-PROPERTY-MISSING")
        if isinstance(m["thermal_conductivity"], dict):
            _refuse(f"{TYPE} takes a constant thermal_conductivity; a table or model is not taken",
                    f"{where}.thermal_conductivity")
        sigma = m.get("electrical_conductivity", 0.0)
        if isinstance(sigma, dict):
            _refuse(f"{TYPE} is one way at a constant conductivity; a temperature-dependent electrical_conductivity "
                    "is not taken", f"{where}.electrical_conductivity")
        if float(sigma) < 0:
            _refuse("must not be negative", f"{where}.electrical_conductivity", "E-DOMAIN")
        mu = complex(m.get("relative_permeability", 1.0))
        if mu.imag != 0:
            _refuse(f"{TYPE} takes a real relative_permeability; a magnetic loss is not taken",
                    f"{where}.relative_permeability")
        if not mu.real > 0:
            _refuse("must be positive", f"{where}.relative_permeability", "E-DOMAIN")
        if float(sigma) > 0:
            conducting.append(region)
    if not conducting:
        _refuse(f"{TYPE} needs a conductor: no material the mesh uses gives an electrical_conductivity above 0",
                "materials", "E-CONTRACT")
    if not float(p["frequency"]) > 0:
        _refuse("must be positive", f"{path}.frequency", "E-DOMAIN")
    coils = p.get("coils") or {}
    if not coils:
        _refuse(f"{TYPE} needs at least one coil", f"{path}.coils", "E-KEY-MISSING")
    if len(coils) > MAXIMUM_COILS:
        _refuse(f"at most {MAXIMUM_COILS} coils", f"{path}.coils", "E-DOMAIN")
    for coil, spec in coils.items():
        where = f"{path}.coils.{coil}"
        center = spec["center"]
        if len(center) != 2:
            _refuse("give the axis position [x, y] (two lengths)", f"{where}.center")
        if not 0 <= float(spec["inner_radius"]) < float(spec["outer_radius"]):
            _refuse("inner_radius must be at least 0 and below outer_radius", f"{where}.inner_radius", "E-DOMAIN")
        if not float(spec["zmin"]) < float(spec["zmax"]):
            _refuse("zmax must be above zmin", f"{where}.zmax", "E-DOMAIN")
        if not int(spec["turns"]) >= 1:
            _refuse("give at least one turn", f"{where}.turns", "E-DOMAIN")
        if not float(spec["current"]) > 0:
            _refuse("must be positive (the current amplitude)", f"{where}.current", "E-DOMAIN")
    for group in LABELS:
        keys = p.get(group) or ([] if group != "flux_walls" else [])
        for key in keys:
            _check_key(plan, comp, group, key, f"{path}.{group}.{key}" if group != "flux_walls"
                       else f"{path}.flux_walls")
    convection = p.get("convection") or {}
    if not p.get("prescribed_temperature") and not any(float(c["heat_transfer_coefficient"]) > 0
                                                     for c in convection.values()):
        _refuse("an induction document needs a prescribed temperature or a positive convection coefficient on an "
                "outer face; a fully insulated body has no steady state", f"{path}.prescribed_temperature",
                "E-KEY-MISSING")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solver inputs

def winding_field(spec):
    """The field T of one solenoid (per ampere, A/m): ``z_hat n tau(r) chi(z)``; its curl is the winding."""
    cx, cy = (float(v) for v in spec["center"])
    b, c = float(spec["inner_radius"]), float(spec["outer_radius"])
    z0, z1 = float(spec["zmin"]), float(spec["zmax"])
    n = int(spec["turns"]) / (z1 - z0)

    def field(points):
        points = np.asarray(points, dtype=float)
        r = np.hypot(points[:, 0] - cx, points[:, 1] - cy)
        tau = np.clip((c - r) / (c - b), 0.0, 1.0)
        chi = ((points[:, 2] >= z0) & (points[:, 2] <= z1)).astype(float)
        out = np.zeros_like(points)
        out[:, 2] = n * tau * chi
        return out
    return field


def count(mask) -> int:
    return int(np.count_nonzero(mask))


def coil_current_densities(doc, mesh, sigma):
    """``{coil: (T, 3) A/m^2 per ampere}`` in document order; refused (``E-CONTRACT`` at the coil) when a winding
    carries no current on the mesh or passes through a conducting tetrahedron."""
    from galerkin.eddy_current3d import EdgeSpace3D
    from galerkin.magnetostatics3d import curl_current_density
    name, p = next(iter(doc.si["physics"].items()))
    space = EdgeSpace3D(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets)
    edges = np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)
    za, zb = nodes[edges[:, 0], 2], nodes[edges[:, 1], 2]
    middle = nodes[edges].mean(axis=1)
    tolerance = 1e-9 * max(float(np.ptp(nodes, axis=0).max()), np.finfo(float).tiny)
    out = {}
    for coil, spec in p["coils"].items():
        where = f"physics.{name}.coils.{coil}"
        cx, cy = (float(v) for v in spec["center"])
        inside = np.hypot(middle[:, 0] - cx, middle[:, 1] - cy) < float(spec["outer_radius"])
        for key in ("zmin", "zmax"):
            z = float(spec[key])
            crossing = inside & (np.minimum(za, zb) < z - tolerance) & (np.maximum(za, zb) > z + tolerance)
            if crossing.any():
                _refuse(f"{where}.{key}: {count(crossing)} mesh edge(s) inside the winding's outer radius cross "
                        f"z = {z:.6g} m; the winding's current would be wrong there. Put the coil's zmin and zmax on "
                        "mesh faces (give the coil region its own z range in the geometry) or extend the coil over "
                        "the whole height", f"{where}.{key}")
        density = curl_current_density(mesh, winding_field(spec), space)
        size = np.linalg.norm(density, axis=1)
        top = float(size.max(initial=0.0))
        if not top > 0:
            _refuse(f"{where}: the winding carries no current on the mesh; place the annulus and z range over "
                    "meshed tetrahedra", where)
        leak = (sigma > 0) & (size > COIL_LEAK * top)
        if leak.any():
            names = sorted({mesh.region_names[r] for r in np.asarray(mesh.regions)[leak].tolist()})
            _refuse(f"{where}: the winding passes through the conducting region(s) {t3.plain(names)}; a stranded "
                    "coil lies in non-conducting material", where)
        out[coil] = density
    return out, space


def solver_inputs(doc, mesh, built):
    """``(eddy mesh, eddy kwargs, coil currents (A), heat mesh, heat kwargs, sigma (T,), by_key)`` of the two
    galerkin solves."""
    from galerkin.eddy_current3d import StrandedCoil
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    regions = np.asarray(mesh.regions)
    sigma = np.zeros(mesh.num_tets)
    mur = np.ones(mesh.num_tets)
    for i, r in enumerate(mesh.region_names):
        m = materials[table[r]]
        sigma[regions == i] = float(m.get("electrical_conductivity", 0.0))
        mur[regions == i] = complex(m.get("relative_permeability", 1.0)).real
    densities, space = coil_current_densities(doc, mesh, sigma)
    walls = {key: thermal3d_natural.selection_faces(doc, mesh, built, key) for key in p.get("flux_walls") or []}
    for key, faces in walls.items():
        if not len(faces):
            _refuse("selects no mesh face", f"physics.{name}.flux_walls", "E-SELECTION-UNKNOWN")
    emesh = thermal3d_natural.tagged(mesh, walls) if walls else mesh
    eddy = {"angular_frequency": 2 * np.pi * float(p["frequency"]), "electrical_conductivity": sigma,
            "relative_permeability": mur, "flux_walls": list(walls),
            "stranded_coils": [StrandedCoil(d, 0.0) for d in densities.values()]}
    if emesh is mesh:
        eddy["space"] = space
    currents = [float(spec["current"]) for spec in p["coils"].values()]
    hmesh, _claims = thermal3d_natural.natural(doc, mesh, built)
    fixed, by_key = t3.prescribed_nodes(doc, mesh, built)
    heat = {"thermal_conductivity": {r: float(materials[m]["thermal_conductivity"]) for r, m in table.items()},
            "prescribed_temperature": fixed}
    flux = {k: float(v) for k, v in (p.get("inward_heat_flux") or {}).items()}
    if flux:
        heat["inward_heat_flux"] = flux
    convection = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                  for k, c in (p.get("convection") or {}).items()}
    if convection:
        heat["convection"] = convection
    return emesh, eddy, currents, hmesh, heat, sigma, by_key


# ----------------------------------------------------------------------------- running

def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run_induction_heating3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def build_induction_heating3d_mesh(document, component: str | None = None):
    """The mesh ``em.induction_heating3d`` solves a document's ``3d`` component on: ``build_thermal3d_mesh``'s."""
    return t3.build_thermal3d_mesh(document, component)


def solve_induction_heating3d(doc, mesh, verbose=True):
    """Solve an ``em.induction_heating3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for the
    document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for bit, with
    no mesh time."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    if doc.sole_physics()[1].get("type") != TYPE:
        raise DocumentError(f"solve_induction_heating3d takes an {TYPE} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.eddy_current3d import solve_eddy_current_3d
    from galerkin.induction_heating3d import solve_steady_induction_heat_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    emesh, ekw, currents, hmesh, hkw, sigma, by_key = solver_inputs(doc, mesh, built)
    t3.check_anchors(doc, hmesh, route, hkw)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        eddy = solve_eddy_current_3d(emesh, **ekw)
    except ValueError as exc:
        raise DocumentError(f"{path}: the eddy-current solve refused the document: {exc}", path=path,
                            code="E-CONTRACT") from exc
    try:
        solved = solve_steady_induction_heat_3d(hmesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                                current=currents, **hkw)
    except ValueError as exc:
        raise DocumentError(f"{path}: the heat solve refused the document: {exc}", path=path,
                            code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    result = InductionHeating3DRunResult(doc, mesh, solved, currents, sigma, route, hkw, by_key,
                                         {"mesh": t_mesh, "solve": t_solve}, built)
    temperature = np.asarray(solved.thermal.temperature)
    printed = [doc.summary(),
               f"induced_power {solved.induced_power:.12g} W; " + ", ".join(
                   f"{r} {v:.6g} W" for r, v in solved.region_power.items() if v),
               f"temperature: {temperature.min():.6g} K to {temperature.max():.6g} K"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class InductionHeating3DRunResult:
    """The result of an ``em.induction_heating3d`` run: the mesh (metres), galerkin's
    ``SteadyInductionHeat3DResult`` (``solved``: ``eddy_current``, ``thermal``, ``loss_density``, ...), the coil
    currents and the route."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    heat_rate_rule = t3.HEAT_RATE_RULE

    def __init__(self, doc, mesh, solved, currents, sigma, route, heat_inputs, by_key, timings, built=None):
        self.doc = doc
        self.mesh = mesh
        self.solved = solved
        self.currents = list(currents)
        self.sigma = sigma
        self.route = route
        self.heat_inputs = heat_inputs
        self.by_key = by_key
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def eddy_current(self):
        return self.solved.eddy_current

    @property
    def thermal(self):
        return self.solved.thermal

    @property
    def temperature(self):
        return self.solved.thermal.temperature

    @property
    def loss_density(self):
        return self.solved.loss_density

    @property
    def induced_power(self) -> float:
        return float(self.solved.induced_power)

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def magnetic_flux_density(self):
        """(T, 3) complex: the flux density phasor at the coil currents, in the public exp(-i omega t) convention."""
        from galerkin._conventions import to_kernel, to_public
        from galerkin.eddy_current3d import port_coefficients
        eddy = self.eddy_current
        weights = port_coefficients(eddy, currents=to_kernel(np.asarray(self.currents, dtype=complex)))
        ports = len(self.currents)
        return to_public(np.asarray(eddy.magnetic_flux_density)[:, :, :ports] @ weights)

    def impedance(self):
        """(coils, coils) complex ohm in the public exp(-i omega t) convention: R - i omega L."""
        from galerkin._conventions import to_public
        return to_public(np.asarray(self.eddy_current.impedance, dtype=complex))

    def coil_resistance_inductance(self):
        """((coils, coils) ohm, (coils, coils) H): R = Re Z and L = Im Z / omega of the solve's Z = R + j omega L."""
        z = np.asarray(self.eddy_current.impedance, dtype=complex)
        omega = 2 * np.pi * float(next(iter(self.doc.si["physics"].values()))["frequency"])
        return z.real.copy(), z.imag / omega

    def arrays(self) -> dict:
        h = self.thermal
        b = self.magnetic_flux_density()
        fixed = self.heat_inputs["prescribed_temperature"]
        convective = h.outward_convective_heat_rate
        convective = np.zeros(self.mesh.num_nodes) if convective is None else convective
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "electrical_conductivity": np.asarray(self.sigma, dtype=float),
                "loss_density": np.asarray(self.loss_density, dtype=float),
                "magnetic_flux_density_real": np.ascontiguousarray(b.real, dtype=float),
                "magnetic_flux_density_imag": np.ascontiguousarray(b.imag, dtype=float),
                "temperature": np.asarray(h.temperature, dtype=float),
                "heat_flux": np.asarray(h.heat_flux, dtype=float),
                "generated_heat_rate": np.asarray(h.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(h.reaction_heat_rate, dtype=float),
                "outward_convective_heat_rate": np.asarray(convective, dtype=float),
                "thermal_prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float)}

    def heat_rates_by_boundary(self) -> dict:
        """W per ``prescribed_temperature`` key, as ``thermal.steady3d``'s (``thermal3d.heat_rates_by_name``)."""
        if getattr(self, "_heat_rates", None) is None:
            self._heat_rates = t3.fixed_heat_rates(self.doc, self.mesh, self.built, self.by_key,
                                                   self.thermal.reaction_heat_rate)
        return dict(self._heat_rates)

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        s = self.solved
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                                  "induced_power": vo(float(s.region_power.get(r, 0.0)), "generated_heat_rate")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "reaction_sign": t3.REACTION_SIGN,
                  "phase_convention": PHASE,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "edges": int(self.eddy_current.space.num_edges),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"},
                  "frequency": vo(float(p["frequency"]), "frequency")}
        resistance, inductance = self.coil_resistance_inductance()
        coils = {}
        for k, (coil, spec) in enumerate(p["coils"].items()):
            coils[coil] = {"type": spec["type"], "turns": int(spec["turns"]),
                           "current": vo(float(spec["current"]), "current"),
                           "resistance": vo(float(resistance[k, k]), "resistance"),
                           "inductance": float(inductance[k, k])}
        result["coils"] = coils
        result["coil_resistance_matrix"] = [[float(v) for v in row] for row in resistance]
        result["coil_inductance_matrix"] = [[float(v) for v in row] for row in inductance]
        result["flux_walls"] = list(p.get("flux_walls") or [])
        result["prescribed_temperature"] = {k: vo(v, "prescribed_temperature")
                                            for k, v in (p.get("prescribed_temperature") or {}).items()}
        if p.get("inward_heat_flux"):
            result["inward_heat_flux"] = {k: vo(v, "inward_heat_flux") for k, v in p["inward_heat_flux"].items()}
        if p.get("convection"):
            result["convection"] = {k: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                        "heat_transfer_coefficient"),
                                        "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                    for k, c in p["convection"].items()}
        temperature = np.asarray(self.temperature, dtype=float)
        result["balance"] = {
            "induced_power": vo(float(s.induced_power), "generated_heat_rate"),
            "generated_heat_rate": vo(float(s.generated_heat_rate), "generated_heat_rate"),
            "outward_heat_rate": vo(float(s.outward_heat_rate), "generated_heat_rate"),
            "reaction_heat_rate_by_boundary": {k: vo(v, "reaction_heat_rate")
                                               for k, v in self.heat_rates_by_boundary().items()},
            "minimum_temperature": vo(float(temperature.min()), "minimum_temperature"),
            "maximum_temperature": vo(float(temperature.max()), "maximum_temperature")}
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
            owned.write(".incomplete", lambda f: f.write(b"incomplete induction result\n"))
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


def summary_induction_heating3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: steady induction heating (3D eddy-current loss -> steady heat, one way), on a 3d "
           "component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  frequency {_authored(doc, f'{where}.frequency')}; coils " + "; ".join(
               f"{coil}: {int(s['turns'])} turn(s), {_authored(doc, f'{where}.coils.{coil}.current')}"
               for coil, s in p["coils"].items())]
    if p.get("flux_walls"):
        out.append(f"  flux_walls {t3.plain(p['flux_walls'])}; other outer faces natural (n x H = 0)")
    else:
        out.append("  outer faces natural (n x H = 0)")
    if p.get("prescribed_temperature"):
        out.append("  prescribed_temperature " + t3.plain(
            f"{k} {t3.authored_entry(doc, f'{where}.prescribed_temperature', k)}" for k in p["prescribed_temperature"]))
    if p.get("convection"):
        out.append(f"  convection on {t3.plain(sorted(p['convection']))}")
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=54,
    validate=validate_induction_heating3d, run=run_induction_heating3d, summary=summary_induction_heating3d,
    result_types=(InductionHeating3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for em.induction_heating3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
