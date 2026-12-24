# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.electrostatics2d``: the electrostatic potential of conductors held at fixed potentials in linear
dielectrics, on 2D material regions.

A format 0.3 document with one version 1 component of dimension ``2d`` (per metre of depth, with totals for
its ``depth``) or ``axisymmetric`` ((r, z), totals over the full revolution), meshed by ``mesh.element_size``
on the region route of ``thermal.steady2d`` (``thermal_regions.build_region_mesh_03``), is solved with
``galerkin.electrostatics.solve_electrostatics`` on linear (P1) triangles: ``-div(eps0 eps_r grad V) = 0``.

Materials are local records or ``"physmat:vacuum"`` and give a real ``relative_permittivity`` (> 0, default
1), per region. The physics entry gives ``prescribed_electric_potential``: ``{boundary: volts}``, at least
one. Each name is one conductor, the nodes of its mesh edges held at that potential; galerkin reports the
charge on it. A void feature (``material: null``) is a hole, its border the boundary ``outer`` (an
electrode, when named). A boundary no name holds is insulated (zero normal D), reported as
``I-DEFAULT-BOUNDARY``. The symmetry axis is not a boundary and is refused by name.

Shared nodes: a node that two names hold (a corner where two electrodes meet) takes the potential of the
name written first in the document; the later conductor leaves it out. The summary counts those nodes
(``corner_nodes_taken_from``), and ``W-POTENTIAL-JUMP`` warns where the two potentials differ.

Not taken here (galerkin-only, refused by name): free charge, element_order, an open boundary, a
capacitance matrix. galerkin's own refusals after meshing are ``E-CONTRACT`` at the physics entry in its
words. See docs/packages/simcase/em_electrostatics2d.md.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import results_common
from ._shared_boundaries import refuse_contradictions
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.electrostatics2d"
RESULT_FORMAT = "em.electrostatics2d-result-v1"
#: (planar, axisymmetric) field layouts
FIELD_LAYOUTS = {"2d": "em-electrostatics2d-p1-v1", "axisymmetric": "em-electrostatics-axisymmetric-p1-v1"}
KEY = "prescribed_electric_potential"
#: keys of galerkin's solve that a document does not take, with the reason
_REFUSED = {
    "free_charge_density": "free charge is not taken in documents (conductors in charge-free dielectrics only); "
                           "use galerkin.electrostatics.solve_electrostatics",
    "element_order": "em.electrostatics2d solves on linear (P1) triangles only",
    "open_boundary": "an open boundary is not taken in documents; bound the domain with conductors or insulated "
                     "sides",
    "capacitance_matrix": "the capacitance matrix is not computed from documents; the summary gives each "
                          "conductor's charge",
}


# ----------------------------------------------------------------------------- reading

def electrostatics_slots():
    """The physics slots of em.electrostatics2d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": "prescribed_electric_potential",
            "forms": ["QS", "AV"]}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permittivity"]}},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: vacuum (relative_permittivity 1)"}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    """An em.electrostatics2d document has a version 1 block with one ``2d`` or ``axisymmetric`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension "
                            "2d or axisymmetric")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") not in ("2d", "axisymmetric"):
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d or axisymmetric component")
    return None


def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import boundary_names, exterior_sides, handoff_03, mesh_controls_03, region_mesh_settings_03
    if doc.si is None:
        common.refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    if not doc.is_version_1:
        common.refuse(f"{TYPE} takes a version 1 geometry block with one 2d or axisymmetric component", "geometry")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        common.refuse(f"{where}.background.material: {TYPE} needs a background material (the dielectric around "
                      "the conductors); an electrode is a void feature", f"{where}.background.material",
                      "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        common.refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                      f"{where}.features")
    mesh_controls_03(doc, h)
    _check_materials(doc, h, where)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for bname in (p.get(KEY) or {}):
        common.check_boundary_name(bname, f"{path}.{KEY}.{bname}", allowed, axis, what=KEY, interior=interior,
                                   features=comp.features)
    if not p.get(KEY):
        common.refuse(f"{path}.{KEY}: name at least one boundary held at a potential (a grounded electrode is "
                      "0 V); without one the potential is not fixed", f"{path}.{KEY}", "E-KEY-MISSING")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    _default_insulated(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags, h)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}}", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def _check_materials(doc, h, where):
    """Every material a region uses is ``"physmat:vacuum"`` or a local record with a real, positive
    ``relative_permittivity`` (default 1)."""
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname == common.VACUUM:
            continue
        if mname not in materials:
            common.refuse(f"{where}: material {mname!r} is not \"{common.VACUUM}\" or a name of materials (the other "
                          "library materials give no constant permittivity here)", "materials", "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}.relative_permittivity"
        if common.authored_is_complex(doc, mname, "relative_permittivity"):
            common.refuse(f"{at}: {TYPE} takes a real relative_permittivity (a static, lossless dielectric); write "
                          "one number", at, "E-VALUE-FORM")
        eps = materials[mname].get("relative_permittivity", 1)
        if np.iscomplexobj(eps) and np.imag(eps) != 0:
            common.refuse(f"{at}: {TYPE} takes a real relative_permittivity (got {eps})", at, "E-VALUE-FORM")
        if not float(np.real(eps)) > 0:
            common.refuse(f"{at}: must be > 0 (got {eps})", at, "E-DOMAIN")


def _default_insulated(doc, name, p, sides, h=None):
    """``I-DEFAULT-BOUNDARY`` for each domain side and boundary tag that no conductor names: it is
    insulated (zero normal D)."""
    from physmat.units import Diagnostic
    from ._unheld_boundaries import open_boundaries
    named = set(p.get(KEY) or {})
    for side, what in open_boundaries(h, sides, named):
        where = f"physics.{name}.{KEY}.{side}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                           f"{what} has no potential: it is insulated (zero normal electric flux "
                           "density D); name it to hold it at a potential")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- solving

def conductor_nodes(mesh, potentials):
    """``({name: (node ids, volts)}, {name: {earlier name: count}})``: each name's conductor is the nodes of
    its mesh edges; a node an earlier name holds stays with that name (the first written keeps it)."""
    claimed = {}
    out, taken = {}, {}
    for tag, volts in potentials.items():
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int).ravel())
        counts, own = {}, []
        for node in nodes.tolist():
            owner = claimed.get(node)
            if owner is None:
                own.append(node)
                claimed[node] = tag
            else:
                counts[owner] = counts.get(owner, 0) + 1
        if counts:
            taken[tag] = counts
        out[tag] = (np.array(own, dtype=int), volts)
    return out, taken


def solver_arguments(doc, mesh, region_materials):
    """``(keyword arguments of solve_electrostatics, corner nodes taken)`` of a validated document on its mesh."""
    _name, p, _path = common.entry(doc)
    conductors, taken = conductor_nodes(mesh, {tag: float(v) for tag, v in p[KEY].items()})
    kwargs = {"relative_permittivity": {r: float(np.real(v)) for r, v in
                                        common.region_table(doc, region_materials, "relative_permittivity",
                                                            1.0).items()},
              "conductors": conductors,
              "coordinate_system": "axisymmetric" if doc.component.dimension == "axisymmetric" else "cartesian"}
    return kwargs, taken


def _flag_potential_jump(doc, mesh):
    """``W-POTENTIAL-JUMP`` where two names at different potentials share a node. On the symmetry axis the charge
    around a common point is finite (its area shrinks with the radius), so a node there does not count."""
    _name, p, path = common.entry(doc)
    volts = {tag: float(v) for tag, v in p[KEY].items()}
    off_axis = np.ones(len(mesh.nodes), dtype=bool)
    if doc.component.dimension == "axisymmetric":
        off_axis = np.asarray(mesh.nodes)[:, 0] > 0
    held = {}
    for tag, v in volts.items():
        nodes = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int))
        held[tag] = (nodes[off_axis[nodes]].tolist(), v)
    common.warn_potential_jump(doc, f"{path}.{KEY}", common.meeting_potentials(held), volts, "charge",
                               "their charges, the stored energy and the largest field")


def _refuse_after_meshing(doc, mesh, conductors=None):
    _name, p, path = common.entry(doc)
    for tag in p[KEY]:
        at = f"{path}.{KEY}.{tag}"
        if tag not in mesh.boundary_edges:
            common.refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection "
                          "without mesh edges)", at, "E-SELECTION-UNKNOWN")
    # the first name keeps a corner node; whole edges under two names take one potential
    refuse_contradictions(mesh.boundary_edges.__getitem__, p[KEY], f"{path}.{KEY}")
    for tag in p[KEY]:
        at = f"{path}.{KEY}.{tag}"
        if conductors is not None and not len(conductors[tag][0]):
            common.refuse(f"{at}: every node of {tag!r} is held by a name written before it; it holds no node of "
                          "its own", at)


def run(doc, verbose=True):
    from galerkin.electrostatics import solve_electrostatics
    doc.validate()
    _name, _p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_after_meshing(doc, mesh)
    kwargs, taken = solver_arguments(doc, mesh, region_materials)
    _refuse_after_meshing(doc, mesh, kwargs["conductors"])
    start = time.perf_counter()
    try:
        solved = solve_electrostatics(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    _flag_potential_jump(doc, mesh)
    result = Electrostatics2DRunResult(doc, mesh, region_materials, kwargs, taken, solved,
                                       {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    from . import static_mesh2d
    from .em_electroquasistatic2d import _flag_field
    _flag_field(doc, result, static_mesh2d.electrostatic)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class Electrostatics2DRunResult:
    """An em.electrostatics2d result in SI: ``solved`` is galerkin's ``ElectrostaticsResult`` (planar: charges
    and energy per metre of depth; the summary adds totals for the component's ``depth``) or
    ``AxisymmetricElectrostaticsResult`` (over the full revolution)."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    corner_nodes_taken_from: dict
    solved: object
    timings: dict
    log: list
    #: the largest error the mesh is estimated to leave, relative, and what it is of
    field_error: float | None = None
    field_error_of: str | None = None

    @property
    def axisymmetric(self) -> bool:
        return self.solver_arguments["coordinate_system"] == "axisymmetric"

    @property
    def result_format(self) -> str:
        return RESULT_FORMAT

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS["axisymmetric" if self.axisymmetric else "2d"]

    @property
    def electric_potential(self) -> np.ndarray:
        """(N,) V at the nodes."""
        return np.asarray(self.solved.electric_potential)

    @property
    def electric_field(self) -> np.ndarray:
        """(M, 2) V/m per triangle."""
        return np.asarray(self.solved.electric_field)

    @property
    def electric_flux_density(self) -> np.ndarray:
        """(M, 2) C/m^2 per triangle."""
        return np.asarray(self.solved.electric_flux_density)

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    @property
    def charge(self) -> dict:
        """{conductor: C} over the revolution (axisymmetric) or C/m per depth (planar)."""
        from . import shared_nodes
        s = self.solved
        out = dict(s.charge if self.axisymmetric else s.charge_per_depth)
        if self.corner_nodes_taken_from:         # names at one potential that meet divide the node between them
            volts = {t: v for t, (_nodes, v) in self.solver_arguments["conductors"].items()}
            edges = {t: np.asarray(self.mesh.boundary_edges[t], dtype=int).reshape(-1, 2) for t in volts}
            sizes = {t: shared_nodes.measures(self.mesh.nodes, e, self.axisymmetric) for t, e in edges.items()}
            out.update(shared_nodes.divided(
                edges, sizes, s.reaction_charge if self.axisymmetric else s.reaction_charge_per_depth, volts))
        return out

    @property
    def stored_energy(self) -> float:
        """J over the revolution (axisymmetric) or J/m per depth (planar)."""
        s = self.solved
        return float(s.stored_energy if self.axisymmetric else s.stored_energy_per_depth)

    def result_lines(self) -> list:
        unit, eunit = ("C", "J") if self.axisymmetric else ("C/m", "J/m")
        e = np.hypot(*self.electric_field.T)
        return [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1)",
                f"potential {float(self.electric_potential.min()):.8g} to {float(self.electric_potential.max()):.8g} V;"
                f" |E| up to {float(e.max()):.8g} V/m; stored energy {self.stored_energy:.8g} {eunit}",
                "charge: " + ", ".join(f"{t} {float(q):.8g} {unit}" for t, q in self.charge.items()),
                *(f"{t} is {n} separate borders at one potential, and its charge is their sum; to hold each by itself, name "
                  'the border of each shape: "selections": {"<name>": {"boundary": "<shape>"}}'
                  for t, n in self.separate_borders().items() if n > 1)]

    def separate_borders(self) -> dict:
        """``{conductor: number of its borders that do not touch}``."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        out = {}
        for tag in self.solver_arguments["conductors"]:
            nodes, edges = np.unique(np.asarray(self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), return_inverse=True)
            a, b = edges.reshape(-1, 2).T
            out[tag] = int(connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(nodes),) * 2), directed=False)[0])
        return out

    def arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates,
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "electric_potential": self.electric_potential, "electric_field": self.electric_field,
                "electric_flux_density": self.electric_flux_density,
                "relative_permittivity": np.asarray(self.solved.relative_permittivity, dtype=float)}

    def field_specs(self) -> dict:
        comps = ["r", "z"] if self.axisymmetric else ["x", "y"]
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                     "components": comps},
                "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                "electric_potential": {"quantity": "electric_potential", "location": "nodes", "shape": [n]},
                "electric_field": {"quantity": "electric_field", "location": "triangles", "shape": [m, 2],
                                   "components": comps},
                "electric_flux_density": {"quantity": "electric_flux_density", "location": "triangles",
                                          "shape": [m, 2], "components": comps},
                "relative_permittivity": {"quantity": "relative_permittivity", "location": "triangles",
                                          "shape": [m]}}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo = results_common.value_object
        doc = self.doc
        name, _p, _path = common.entry(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "axisymmetric" if self.axisymmetric else "cartesian",
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "triangles": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "conductors": {t: {"nodes": int(len(ids)), "electric_potential": vo(float(v), "electric_potential")}
                              for t, (ids, v) in self.solver_arguments["conductors"].items()},
               "corner_nodes_taken_from": self.corner_nodes_taken_from,
               "other_boundaries": "insulated (zero normal D)",
               "minimum_electric_potential": vo(float(self.electric_potential.min()), "electric_potential"),
               "maximum_electric_potential": vo(float(self.electric_potential.max()), "electric_potential"),
               "maximum_electric_field": vo(float(np.max(np.hypot(*self.electric_field.T))), "electric_field")}
        if self.axisymmetric:
            out["charge"] = {t: vo(float(q), "charge") for t, q in self.charge.items()}
            out["stored_energy"] = vo(self.stored_energy, "stored_energy")
        else:
            depth = depth_03(doc)
            out["charge_per_depth"] = {t: vo(float(q), "charge_per_depth") for t, q in self.charge.items()}
            out["stored_energy_per_depth"] = vo(self.stored_energy, "stored_energy_per_depth")
            if depth is not None:
                out["charge"] = {t: vo(float(q) * depth, "charge") for t, q in self.charge.items()}
                out["stored_energy"] = vo(self.stored_energy * depth, "stored_energy")
        out.update(estimated_mesh_error=self.field_error, estimated_mesh_error_of=self.field_error_of)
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
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    axisym = doc.component.dimension == "axisymmetric"
    held = ", ".join(f"{t} {shown(doc, f'{path}.{KEY}.{t}')}" for t in p[KEY])
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, electrostatics in linear dielectrics on material regions "
            f"({'axisymmetric (r, z), full revolution' if axisym else 'planar, per depth'}), P1\n"
            f"  conductors: {held}; other boundaries insulated; a node two names hold takes the first name's "
            "potential\n"
            f"  element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: potential (V), E (V/m), D (C/m^2), charge per conductor, stored energy")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=47,
    validate=validate, run=run, summary=summary_text, result_types=(Electrostatics2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not an electrostatics stage; use run(document) for em.electrostatics2d",
    slots=electrostatics_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
