# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.steady3d``: steady Joule heating on a ``3d`` geometry component (format 0.3).

The geometry, mesh routes and boundary selectors are those of ``thermal.steady3d``
(``simcase.thermal3d``): a lone slab ``layers`` feature takes ``meshine.extrude``, every other ``3d``
component ``build_mesh3d`` (meshloom, or meshloom's builder shapes). On that one mesh the kind solves

1. steady DC conduction, ``galerkin.solve_steady_electric_3d``: a constant ``electrical_conductivity``
   per material (S/m), ``prescribed_electric_potential`` (V) on outer faces, every other face
   electrically insulating;
2. steady heat, ``galerkin.solve_steady_heat_3d``: ``thermal_conductivity`` per material,
   ``prescribed_temperature``, ``inward_heat_flux`` and ``convection`` on outer faces, heated by the
   Joule power density J.E of step 1, one value per tetrahedron (a one-way coupling).

A Joule document takes no heat source of its own (the ``joule.steady2d`` rule). The result is saved as
``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as ``thermal.steady3d`` saves its
result (``docs/packages/simcase/joule_steady3d.md``).
"""

from __future__ import annotations

import copy
import time

import numpy as np

from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "joule.steady3d"
TYPES = (PHYSICS,)
RESULT_FORMAT_03 = "joule.steady3d-result-v1"
FIELD_LAYOUT_03 = "joule3d-p1-node-tet-regions-v1"
ALLOWED_KEYS = frozenset({"type", "prescribed_electric_potential", "prescribed_temperature", "inward_heat_flux",
                          "convection"})
CURRENT_SIGN = "inward_current: the current into the model through each fixed-potential key, positive into the model"
#: array name -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "electric_potential": ("electric_potential", "nodes", None),
    "electric_field": ("electric_field", "tetrahedron_centroids", ["x", "y", "z"]),
    "current_density": ("current_density", "tetrahedron_centroids", ["x", "y", "z"]),
    "electrical_conductivity": ("electrical_conductivity", "tetrahedron_centroids", None),
    "joule_power_density": ("joule_power_density", "tetrahedron_centroids", None),
    "electric_prescribed_node_ids": (None, "electric_prescribed_nodes", None),
    "prescribed_electric_potential": ("prescribed_electric_potential", "electric_prescribed_nodes", None),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "tetrahedron_centroids", ["x", "y", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),
    "thermal_prescribed_node_ids": (None, "thermal_prescribed_nodes", None),
    "prescribed_temperature": ("prescribed_temperature", "thermal_prescribed_nodes", None),
}
#: the boundary keys of the entry and the words a refusal uses for each
LABELS = {"prescribed_electric_potential": "Fixed potential", "prescribed_temperature": "Fixed temperature",
          "inward_heat_flux": "Heat flux", "convection": "Convection"}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    p = "physics.*{" + PHYSICS + "}"

    def q(key, quantity, **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"], **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    insulating = "every outer face without a fixed potential is electrically insulating"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           obj("prescribed_electric_potential", required=True),
           q("prescribed_electric_potential.*", "prescribed_electric_potential"),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True),
           refused("electrical_conductivity", f"{PHYSICS} takes electrical_conductivity from materials.<m>"),
           refused("thermal_conductivity", f"{PHYSICS} takes thermal_conductivity from materials.<m>"),
           refused("heat_source_density", "a Joule document is heated by its current only; an additional heat "
                                          "source is not supported"),
           refused("outward_heat_flux", "inputs are inward_: write inward_heat_flux (positive into the body, so "
                                        "an outward value is written negated, such as \"-2 W/m^2\")", "E-KEY-UNKNOWN"),
           refused("inward_current_density", f"{PHYSICS} does not take inward_current_density yet; {insulating}",
                   "E-KEY-UNKNOWN"),
           refused("inward_current", f"a terminal total is not supported; {insulating}", "E-KEY-UNKNOWN")]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {PHYSICS: ["electrical_conductivity", "thermal_conductivity"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of Joule documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of Joule documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of Joule documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _refuse_03(tree):
    """A Joule 3D document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{PHYSICS} takes a 3d component; 2d regions take joule.steady2d")
    return None


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    extra = sorted(set(p) - ALLOWED_KEYS)
    if extra:
        _refuse(f"{path}.{extra[0]}: {PHYSICS} does not take {extra[0]}; it takes prescribed_electric_potential, "
                "prescribed_temperature, inward_heat_flux and convection", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    return name, p, path


def _check_key(plan, comp, group, key, where):
    label = LABELS[group]
    if plan.route == "extrude":
        if key not in t3.EXTRUDE_TAGS:
            _refuse(f"{where}: no tag of that name on the extrude route; expected one of {list(t3.EXTRUDE_TAGS)}",
                    where, "E-SELECTION-UNKNOWN")
    elif plan.route == "builder":
        t3._builder_names(plan, comp, key, where, label, ".")
    else:
        t3._boundary_faces(plan, comp, key, where, label, ".")


def validate_joule3d(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse(f"{PHYSICS} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, PHYSICS)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give",
                    where, "E-MATERIAL-UNKNOWN")
        if "electrical_conductivity" not in materials[mname]:
            _refuse(f"Electrical conductivity is missing for {mname}; an insulator needs a small positive value.",
                    f"{where}.electrical_conductivity", "E-PROPERTY-MISSING")
        if "thermal_conductivity" not in materials[mname]:
            _refuse(f"{where}.thermal_conductivity: required by {PHYSICS}", f"{where}.thermal_conductivity",
                    "E-PROPERTY-MISSING")
    if not p.get("prescribed_electric_potential"):
        _refuse(f"{path}.prescribed_electric_potential: a Joule document needs a fixed potential on at least one "
                "outer face", f"{path}.prescribed_electric_potential", "E-KEY-MISSING")
    for group in LABELS:
        for key in p.get(group) or {}:
            _check_key(plan, comp, group, key, f"{path}.{group}.{key}")
    convection = p.get("convection") or {}
    if not p.get("prescribed_temperature") and not any(c["heat_transfer_coefficient"] > 0
                                                       for c in convection.values()):
        _refuse(f"{path}.prescribed_temperature: a steady Joule document needs a prescribed temperature or a "
                "positive convection coefficient on an outer face; a fully insulated body has no steady state",
                f"{path}.prescribed_temperature", "E-KEY-MISSING")
    potentials = set(p.get("prescribed_electric_potential") or {})
    thermal = set().union(*(set(p.get(g) or {}) for g in ("prescribed_temperature", "inward_heat_flux",
                                                          "convection")))
    for tag in sorted(plan.tags):
        for group, given, words in (
                ("prescribed_electric_potential", potentials, "has no fixed potential: it is electrically insulating"),
                ("prescribed_temperature", thermal, "has no heat condition: it is thermally insulated")):
            if tag in given:
                continue
            found = Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.{group}.{tag}", f"boundary {tag!r} {words}")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {PHYSICS} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- meshing and solving

def build_joule3d_mesh(document, component: str | None = None):
    """The mesh ``joule.steady3d`` solves a document's ``3d`` component on: the route of
    ``build_thermal3d_mesh`` (the same mesh, bit for bit). ``solve_joule3d`` solves on the result;
    ``mesh3d_to_arrays`` writes it as arrays."""
    return t3.build_thermal3d_mesh(document, component)


def run_joule3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_joule3d(doc, mesh, verbose=True):
    """Solve a ``joule.steady3d`` document on an existing mesh: ``build_joule3d_mesh``'s result for the
    document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for
    bit, with no mesh time. A mesh of the other route, or of another component, is refused."""
    doc.validate()
    if doc.sole_physics()[1].get("type") != PHYSICS:
        raise DocumentError(f"solve_joule3d takes a {PHYSICS} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _selection_faces(doc, mesh, built, key):
    """(F, 3) mesh faces of a boundary key, by the selector rules of ``thermal.steady3d``."""
    if built is None:                                        # extrude route: the mesh tags
        return np.asarray(mesh.tagged_faces.get(key, np.zeros((0, 3), dtype=int)), dtype=int).reshape(-1, 3)
    if built.complex is None:                                # builder route: tags and part names
        if key in mesh.tagged_faces:
            return np.asarray(mesh.tagged_faces[key], dtype=int).reshape(-1, 3)
        if key in built.provenance_faces:
            return np.asarray(built.provenance_faces[key], dtype=int).reshape(-1, 3)
        faces = [np.asarray(v, dtype=int).reshape(-1, 3) for p, v in built.provenance_faces.items()
                 if p.split(".", 1)[0] == key]
        return np.concatenate(faces) if faces else np.zeros((0, 3), dtype=int)
    from .geometry_engine3d import _resolve_boundary
    chosen = _resolve_boundary(built.complex, doc.component, key, key, ())
    faces = [np.asarray(built.facet_faces[fi], dtype=int).reshape(-1, 3)
             for fi, fidx in enumerate(built.face_of_facet) if fidx in chosen]
    return np.concatenate(faces) if faces else np.zeros((0, 3), dtype=int)


def _keys(faces):
    return {tuple(f) for f in np.sort(faces, axis=1).tolist()}


def _tagged(mesh, claims):
    """``mesh`` itself when every claimed key is a tag of it; otherwise a copy (the same nodes,
    tetrahedra and regions) whose exterior faces are retagged so that each claimed key is a tag:
    a claimed face moves from its tag to the key, every other face keeps its tag."""
    from galerkin.mesh3d import Mesh3D
    if all(k in mesh.tagged_faces and _keys(f) == _keys(mesh.tagged_faces[k]) for k, f in claims.items()):
        return mesh
    owner = {}
    for key, faces in claims.items():
        for f in _keys(faces):
            owner[f] = key
    tagged = {t: [] for t in mesh.tagged_faces}
    tagged.update({k: [] for k in claims})
    for tag, faces in mesh.tagged_faces.items():
        faces = np.asarray(faces, dtype=int).reshape(-1, 3)
        for row, f in zip(faces.tolist(), np.sort(faces, axis=1).tolist()):
            tagged[owner.get(tuple(f), tag)].append(row)
    return Mesh3D(np.array(mesh.nodes, dtype=float), np.array(mesh.tets, dtype=int), regions=mesh.regions,
                  region_names=mesh.region_names,
                  tagged_faces={t: np.asarray(v, dtype=int).reshape(-1, 3) for t, v in tagged.items()})


def _region_groups(mesh):
    """(labels per node, count) of the node graph the tetrahedra join."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    count, labels = connected_components(graph, directed=False)
    return labels, count


def electric_terminals(doc, mesh, built):
    """``{key: (F, 3) faces}`` of ``prescribed_electric_potential`` in document order, after the checks
    the electric solve needs in words: no two keys share a node, and every connected group of
    tetrahedra has a fixed potential."""
    name, p = next(iter(doc.si["physics"].items()))
    where = f"physics.{name}.prescribed_electric_potential"
    out, owner = {}, {}
    for key in p["prescribed_electric_potential"]:
        faces = _selection_faces(doc, mesh, built, key)
        if not len(faces):
            _refuse(f"{where}.{key}: selects no mesh face", f"{where}.{key}", "E-SELECTION-UNKNOWN")
        for node in np.unique(faces).tolist():
            other = owner.setdefault(node, key)
            if other != key:
                _refuse(f"{other} and {key} share nodes; choose faces that do not touch.", f"{where}.{key}")
        out[key] = faces
    labels, count = _region_groups(mesh)
    anchored = np.zeros(count, dtype=bool)
    anchored[labels[np.fromiter(owner, dtype=int)]] = True
    names = mesh.region_names or []
    for group in np.flatnonzero(~anchored).tolist():
        tets = np.flatnonzero(labels[mesh.tets[:, 0]] == group)
        regions = sorted({names[r] for r in np.unique(mesh.regions[tets]).tolist()}) if mesh.regions is not None \
            else []
        listed = ", ".join(repr(r) for r in regions)
        _refuse(f"The connected group of regions {listed} has no fixed potential.", where)
    return out


def solver_inputs(doc, mesh, built):
    """``(electric mesh, electric kwargs, heat mesh, heat kwargs without the source, by_key, terminals)``
    of the two galerkin solves."""
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    sigma = {r: float(materials[m]["electrical_conductivity"]) for r, m in table.items()}
    kappa = {r: float(materials[m]["thermal_conductivity"]) for r, m in table.items()}
    terminals = electric_terminals(doc, mesh, built)
    emesh = _tagged(mesh, terminals)
    electric = {"electrical_conductivity": sigma,
                "prescribed_electric_potential": {k: float(v) for k, v in p["prescribed_electric_potential"].items()}}
    natural, owner = {}, {}
    for group in ("inward_heat_flux", "convection"):
        for key in p.get(group) or {}:
            where = f"physics.{name}.{group}.{key}"
            faces = _selection_faces(doc, mesh, built, key)
            if not len(faces):
                _refuse(f"{where}: selects no mesh face", where, "E-SELECTION-UNKNOWN")
            if key in natural and _keys(natural[key]) != _keys(faces):
                _refuse(f"{where}: {key!r} names other faces than before", where)
            for f in _keys(faces):
                other = owner.setdefault(f, key)
                if other != key:
                    _refuse(f"{other} and {key} share faces; give each outer face one heat flux or convection key.",
                            where)
            natural[key] = faces
    hmesh = _tagged(mesh, natural)
    fixed, by_key = t3.prescribed_nodes(doc, mesh, built)
    flux = {k: float(v) for k, v in (p.get("inward_heat_flux") or {}).items()} or None
    convection = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                  for k, c in (p.get("convection") or {}).items()} or None
    heat = {"thermal_conductivity": kappa, "prescribed_temperature": fixed}
    if flux is not None:
        heat["inward_heat_flux"] = flux
    if convection is not None:
        heat["convection"] = convection
    return emesh, electric, hmesh, heat, by_key, terminals


#: the galerkin balance checks a very poor conductor beside a good one, or a very small Joule heat, fails
ELECTRIC_BALANCE = "electric solve failed discrete power balance"
HEAT_BALANCE = "heat solve failed the normalized heat balance tolerance"
#: above about this conductivity ratio between regions the balance checks fail (measured; the
#: three-layer ladder of docs/packages/simcase/joule_steady3d.md#validation)
RATIO_LIMIT = 1e3


def balance_refusal(doc, mesh, exc, sigma, joule_power=None, temperature=None):
    """The named refusal of a galerkin balance-check failure (``DocumentError``), or None for any other
    error. ``sigma`` is ``{region: S/m}``; ``joule_power`` (W) and ``temperature`` (K) word the
    small-heat case."""
    text = str(exc)
    if ELECTRIC_BALANCE not in text and HEAT_BALANCE not in text:
        return None
    name, p = next(iter(doc.si["physics"].items()))
    table = t3._region_materials(doc, mesh)
    hi = max(sigma, key=lambda r: sigma[r])
    lo = min(sigma, key=lambda r: sigma[r])
    ratio = sigma[hi] / sigma[lo]
    if ratio >= RATIO_LIMIT:
        return DocumentError(
            f"The electrical conductivity ratio between regions is about 1e{round(np.log10(ratio))} "
            f"({table[hi]} {sigma[hi]:g} S/m, {table[lo]} {sigma[lo]:g} S/m); above about 1e3 the solve does not "
            "pass its balance checks. Give the insulator a larger conductivity or treat it as void.",
            path=f"materials.{table[lo]}.electrical_conductivity", code="E-CONTRACT")
    if HEAT_BALANCE in text and joule_power is not None:
        return DocumentError(
            f"The Joule heat ({joule_power:.3g} W) is too small for the heat solve's balance check at temperatures "
            f"near {temperature:.4g} K; raise the potentials or the conductivity.",
            path=f"physics.{name}.prescribed_electric_potential", code="E-CONTRACT")
    return None


def _reference_temperature(p):
    """K: the largest prescribed or ambient temperature of the entry (the level the heat solve works at)."""
    values = list((p.get("prescribed_temperature") or {}).values())
    values += [c["ambient_temperature"] for c in (p.get("convection") or {}).values()]
    if p.get("initial_temperature") is not None:
        values.append(p["initial_temperature"])
    return max(values) if values else float("nan")


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    name, _p = doc.sole_physics()
    if built is not None:
        doc.diagnostics.extend(built.diagnostics)          # I-MESH-ESTIMATE (and I-SURFACE-SAMPLED)
    t0 = time.perf_counter()
    emesh, ekw, hmesh, hkw, by_key, terminals = solver_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    sigma = ekw["electrical_conductivity"]
    try:
        electric = solve_steady_electric_3d(emesh, **ekw)
    except ValueError as exc:
        named = balance_refusal(doc, mesh, exc, sigma)
        if named is not None:
            raise named from exc
        raise ValueError(f"physics.{name} ({PHYSICS}): {exc}") from exc
    try:
        heat = solve_steady_heat_3d(hmesh, heat_source_density=np.asarray(electric.joule_power_density), **hkw)
    except ValueError as exc:
        named = balance_refusal(doc, mesh, exc, sigma, electric.joule_power,
                                _reference_temperature(next(iter(doc.si["physics"].values()))))
        if named is not None:
            raise named from exc
        raise ValueError(f"physics.{name} ({PHYSICS}): {exc}") from exc
    t_solve = time.perf_counter() - t0
    result = Joule3DRunResult(doc, mesh, electric, heat, route, ekw, hkw, by_key, terminals,
                              {"mesh": t_mesh, "solve": t_solve}, built)
    balance = result.balance()
    printed = [doc.summary(),
               f"electric_potential: {electric.electric_potential.min():.12g} V to "
               f"{electric.electric_potential.max():.12g} V",
               "inward_current " + ", ".join(f"{k} {v:.12g} A" for k, v in balance["inward_current"].items()),
               f"joule_power {electric.joule_power:.12g} W; inward_electric_power {electric.inward_electric_power:.12g} W",
               f"temperature: {heat.temperature.min():.12g} K to {heat.temperature.max():.12g} K",
               f"generated_heat_rate {balance['generated_heat_rate']:.12g} W; "
               f"outward_heat_rate {balance['outward_heat_rate']:.12g} W"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


# ----------------------------------------------------------------------------- the result

class Joule3DRunResult:
    """The result of a ``joule.steady3d`` run: the mesh (``galerkin.Mesh3D``, metres), the electric
    solution (``SteadyElectric3DResult``), the heat solution (``SteadyHeat3DResult``) and the route."""

    result_format = RESULT_FORMAT_03
    field_layout = FIELD_LAYOUT_03

    def __init__(self, doc, mesh, electric, heat, route, electric_inputs, heat_inputs, by_key, terminals, timings,
                 built=None):
        self.doc = doc
        self.mesh = mesh
        self.electric = electric
        self.heat = heat
        self.route = route
        self.electric_inputs = electric_inputs
        self.heat_inputs = heat_inputs
        self.by_key = by_key
        self.terminals = terminals          # {key: (F, 3) mesh faces} of prescribed_electric_potential
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def electric_potential(self):
        return self.electric.electric_potential

    @property
    def current_density(self):
        return self.electric.current_density

    @property
    def joule_power_density(self):
        return self.electric.joule_power_density

    @property
    def inward_current(self):
        return dict(self.electric.inward_current)

    @property
    def temperature(self):
        return self.heat.temperature

    @property
    def reaction_heat_rate(self):
        return self.heat.reaction_heat_rate

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def electric_fixed(self) -> dict:
        """``{node: V}`` of the fixed-potential nodes, sorted by node."""
        out = {}
        for key, value in self.electric_inputs["prescribed_electric_potential"].items():
            for node in np.unique(self.terminals[key]).tolist():
                out[node] = value
        return dict(sorted(out.items()))

    def arrays(self) -> dict:
        e, h = self.electric, self.heat
        efixed = self.electric_fixed()
        fixed = self.heat_inputs["prescribed_temperature"]
        convective = h.outward_convective_heat_rate
        convective = np.zeros(self.mesh.num_nodes) if convective is None else convective
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "electric_potential": np.asarray(e.electric_potential, dtype=float),
                "electric_field": np.asarray(e.electric_field, dtype=float),
                "current_density": np.asarray(e.current_density, dtype=float),
                "electrical_conductivity": np.asarray(e.electrical_conductivity, dtype=float),
                "joule_power_density": np.asarray(e.joule_power_density, dtype=float),
                "electric_prescribed_node_ids": np.array(list(efixed), dtype=np.int64),
                "prescribed_electric_potential": np.array(list(efixed.values()), dtype=float),
                "temperature": np.asarray(h.temperature, dtype=float),
                "heat_flux": np.asarray(h.heat_flux, dtype=float),
                "generated_heat_rate": np.asarray(h.generated_heat_rate, dtype=float),
                "reaction_heat_rate": np.asarray(h.reaction_heat_rate, dtype=float),
                "residual_heat_rate": np.asarray(h.residual_heat_rate, dtype=float),
                "outward_convective_heat_rate": np.asarray(convective, dtype=float),
                "thermal_prescribed_node_ids": np.array(sorted(fixed), dtype=np.int64),
                "prescribed_temperature": np.array([fixed[k] for k in sorted(fixed)], dtype=float)}

    def heat_rates_by_boundary(self) -> dict:
        """W: the reaction heat rate of each ``prescribed_temperature`` key (a node fixed by two keys counts
        under the first)."""
        reaction = np.asarray(self.heat.reaction_heat_rate)
        out, seen = {}, set()
        for key, nodes in self.by_key.items():
            mine = [n for n in nodes.tolist() if n not in seen]
            seen.update(mine)
            out[key] = float(reaction[mine].sum())
        return out

    def balance(self) -> dict:
        """The integrated values in SI (W, A, V, ohm), plain floats."""
        e, h = self.electric, self.heat
        current = {k: float(e.inward_current[k]) for k in self.electric_inputs["prescribed_electric_potential"]}
        out = {"inward_current": current, "current_imbalance": float(sum(current.values()))}
        potentials = self.electric_inputs["prescribed_electric_potential"]
        if len(potentials) == 2:
            (a, va), (_b, vb) = potentials.items()
            out["potential_difference"] = va - vb
            out["resistance"] = (va - vb) / current[a]
        generated = float(np.sum(h.generated_heat_rate))
        reaction = -float(np.sum(h.reaction_heat_rate))
        convective = 0.0 if h.outward_convective_heat_rate is None else float(np.sum(h.outward_convective_heat_rate))
        applied = 0.0 if h.outward_prescribed_heat_rate is None else -float(np.sum(h.outward_prescribed_heat_rate))
        outward = reaction + convective - applied
        out.update({"inward_electric_power": float(e.inward_electric_power), "joule_power": float(e.joule_power),
                    "electric_power_imbalance": float(e.inward_electric_power) - float(e.joule_power),
                    "generated_heat_rate": generated, "outward_reaction_heat_rate": reaction,
                    "outward_convective_heat_rate": convective, "applied_heat_rate": applied,
                    "outward_heat_rate": outward, "heat_rate_imbalance": outward - generated,
                    "relative_conservation_residual": float(h.relative_conservation_residual),
                    "reaction_heat_rate_by_boundary": self.heat_rates_by_boundary(),
                    "minimum_temperature": float(np.min(h.temperature)),
                    "maximum_temperature": float(np.max(h.temperature)),
                    "minimum_electric_potential": float(np.min(e.electric_potential)),
                    "maximum_electric_potential": float(np.max(e.electric_potential))})
        return out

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
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                                  "electrical_conductivity": vo(materials[table[r]]["electrical_conductivity"],
                                                                "electrical_conductivity"),
                                  "thermal_conductivity": vo(materials[table[r]]["thermal_conductivity"],
                                                             "thermal_conductivity")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": {m: {key: vo(v, key) if isinstance(v, (int, float)) and not isinstance(v, bool)
                                    else copy.deepcopy(v) for key, v in spec.items()}
                                for m, spec in materials.items()},
                  "current_sign": CURRENT_SIGN,
                  "reaction_sign": t3.REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        result["prescribed_electric_potential"] = {k: vo(v, "prescribed_electric_potential")
                                                   for k, v in p["prescribed_electric_potential"].items()}
        result["prescribed_temperature"] = {k: vo(v, "prescribed_temperature")
                                            for k, v in (p.get("prescribed_temperature") or {}).items()}
        if p.get("inward_heat_flux"):
            result["inward_heat_flux"] = {k: vo(v, "inward_heat_flux") for k, v in p["inward_heat_flux"].items()}
        if p.get("convection"):
            result["convection"] = {k: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                        "heat_transfer_coefficient"),
                                        "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                    for k, c in p["convection"].items()}
        result["electric_prescribed_nodes"] = len(arrays["electric_prescribed_node_ids"])
        result["thermal_prescribed_nodes"] = len(arrays["thermal_prescribed_node_ids"])
        units_of = {"potential_difference": "electric_potential", "minimum_electric_potential": "electric_potential",
                    "maximum_electric_potential": "electric_potential"}
        values = {}
        for key, value in self.balance().items():
            if key == "inward_current":
                values[key] = {k: vo(v, "inward_current") for k, v in value.items()}
            elif key == "reaction_heat_rate_by_boundary":
                values[key] = {k: vo(v, "reaction_heat_rate") for k, v in value.items()}
            else:
                values[key] = vo(value, units_of.get(key, key))
        result["balance"] = values
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as ``thermal.steady3d`` writes them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete Joule result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all():
                        raise ValueError(f"Joule raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_joule3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: steady Joule heating on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}"]
    for group in ("prescribed_electric_potential", "prescribed_temperature", "inward_heat_flux"):
        if p.get(group):
            out.append(f"  {group} " + str({k: _authored(doc, f"{where}.{group}.{k}") for k in p[group]}))
    if p.get("convection"):
        out.append(f"  convection on {sorted(p['convection'])}")
    out.append("  other exterior faces electrically and thermally insulating; heated by J.E only")
    out.append(f"  result: {RESULT_FORMAT_03}; layout: {FIELD_LAYOUT_03}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="joule3d", types=frozenset(TYPES), precedence=37,
    validate=validate_joule3d, run=run_joule3d, summary=summary_joule3d,
    result_types=(Joule3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for joule.steady3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
