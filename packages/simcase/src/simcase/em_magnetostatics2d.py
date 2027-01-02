# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.magnetostatics2d``: the magnetic field of conductors carrying steady currents in linear magnetic
media, on 2D material regions.

A format 0.3 document with one version 1 component of dimension ``2d`` (the out-of-plane potential A_z, per
metre of depth, with totals for its ``depth``) or ``axisymmetric`` (the azimuthal A_phi on (r, z), totals
over the full revolution), meshed by ``mesh.element_size`` on the region route of ``thermal.steady2d``, is
solved with ``galerkin.magnetostatics.solve_magnetostatics`` on linear (P1) triangles.

Materials are local records or ``"physmat:vacuum"`` and give a real ``relative_permeability`` (> 0, default
1), per region. The physics entry gives ``conductors`` (``{name: {"region": <material region>, "current":
<total current>}}``, the current spread uniformly over the region's cross-section, one turn; out of the plane
on a planar component, azimuthal on an axisymmetric one) and ``prescribed_magnetic_vector_potential``
(``{boundary: Wb/m}``; a constant A is a flux wall, zero normal B). A boundary no name holds is natural (zero
tangential H), reported as ``I-DEFAULT-BOUNDARY``. A planar document needs at least one prescribed boundary
(the gauge); on an axisymmetric one A_phi = 0 on the axis sets it. The symmetry axis is not a boundary and is
refused by name.

Shared nodes: a node two ``prescribed_magnetic_vector_potential`` names hold takes the value of the name
written first; the later name is handed to galerkin as a callback that returns the earlier value there. The
summary counts those nodes (``corner_nodes_taken_from``).

Not taken here (galerkin-only, refused by name): current_density, magnetic_material (B-H curves),
permanent_magnet, element_order, reference_magnetic_vector_potential, an inductance matrix. galerkin's own
refusals after meshing are ``E-CONTRACT`` at the physics entry in its words. See
docs/packages/simcase/em_magnetostatics2d.md.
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
from ._shared_boundaries import refuse_contradictions

TYPE = "em.magnetostatics2d"
RESULT_FORMAT = "em.magnetostatics2d-result-v1"
#: (planar, axisymmetric) field layouts
FIELD_LAYOUTS = {"2d": "em-magnetostatics2d-p1-v1", "axisymmetric": "em-magnetostatics-axisymmetric-p1-v1"}
KEY = "prescribed_magnetic_vector_potential"
_REFUSED = {
    "current_density": "a current density is not taken in documents; give each conductor its total current "
                       "(conductors.<name>.current)",
    "magnetic_material": "nonlinear B-H materials are not taken in documents (linear media only); use "
                         "galerkin.magnetostatics.solve_magnetostatics",
    "permanent_magnet": "permanent magnets are not taken in documents; use "
                        "galerkin.magnetostatics.solve_magnetostatics",
    "element_order": "em.magnetostatics2d solves on linear (P1) triangles only",
    "reference_magnetic_vector_potential": "a gauge node is not taken in documents; name a boundary in "
                                           "prescribed_magnetic_vector_potential",
    "inductance_matrix": "the inductance matrix is not computed from documents; the summary gives each "
                         "conductor's flux linkage",
}


ONE_TURN = ("a conductor here is one turn: give current as the turns times the current of the wire. The coil's own flux linkage is then "
            "the turns times the one of the summary, and its inductance the turns squared times")


# ----------------------------------------------------------------------------- reading

def magnetostatics_slots():
    """The physics slots of em.magnetostatics2d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.conductors", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.conductors.*", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.conductors.*.region", "kind": "string", "required": True},
           {"pattern": f"{p}.conductors.*.current", "kind": "quantity", "quantity": "current",
            "forms": ["QS", "AV"], "required": True},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": "prescribed_magnetic_vector_potential",
            "forms": ["QS", "AV"]}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": f"{p}.conductors.*.{key}", "kind": "refused", "code": "E-CONTRACT", "message": ONE_TURN}
            for key in ("turn_count", "turns")]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permeability"]}},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    """An em.magnetostatics2d document has a version 1 block with one ``2d`` or ``axisymmetric`` component."""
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
        common.refuse(f"{where}.background.material: {TYPE} needs a background material (the medium around the "
                      "conductors; air is \"physmat:vacuum\")", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        common.refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.",
                      f"{where}.features")
    mesh_controls_03(doc, h)
    _check_materials(doc, h, where)
    _conductors(h, p, path)
    allowed, axis = common.boundary_choices(h)
    interior = common.interior_selections(h)
    for bname in (p.get(KEY) or {}):
        common.check_boundary_name(bname, f"{path}.{KEY}.{bname}", allowed, axis, what=KEY, interior=interior)
    if comp.dimension == "2d" and not p.get(KEY):
        common.refuse(f"{path}.{KEY}: a planar document names at least one boundary with a prescribed magnetic "
                      "vector potential (a flux wall is 0 Wb/m); without one the potential is not fixed",
                      f"{path}.{KEY}", "E-KEY-MISSING")
    voids = any(r["material"] is None for r in h.regions())
    tags = sorted(t for t in boundary_names(h)[0] if t != "outer" or voids)
    _default_natural(doc, name, p, [s for s in exterior_sides(h)[1] if s != axis] + tags, h)
    if doc.si["study"] != {"type": "single"}:
        common.refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}}", "study.type")
    if doc.si["results"].get("plots"):
        common.refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def _check_materials(doc, h, where):
    """Every material a region uses is ``"physmat:vacuum"`` or a local record with a real, positive
    ``relative_permeability`` (default 1)."""
    materials = doc.si.get("materials") or {}
    used = [h.background.get("material")] + [r["material"] for r in h.regions()]
    for mname in dict.fromkeys(m for m in used if m is not None):
        if mname == common.VACUUM:
            continue
        if mname not in materials:
            common.refuse(f"{where}: material {mname!r} is not \"{common.VACUUM}\" or a name of materials (the other "
                          "library materials give no constant permeability here)", "materials", "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}.relative_permeability"
        if common.authored_is_complex(doc, mname, "relative_permeability"):
            common.refuse(f"{at}: {TYPE} takes a real relative_permeability (a linear, lossless magnetic "
                          "material); write one number", at, "E-VALUE-FORM")
        mu = materials[mname].get("relative_permeability", 1)
        if np.iscomplexobj(mu) and np.imag(mu) != 0:
            common.refuse(f"{at}: {TYPE} takes a real relative_permeability (got {mu})", at, "E-VALUE-FORM")
        if not float(np.real(mu)) > 0:
            common.refuse(f"{at}: must be > 0 (got {mu})", at, "E-DOMAIN")


def _conductors(h, p, path):
    """``{name: (region, amperes)}`` in document order, checked against the material regions."""
    names = {r["name"] for r in h.regions() if r["material"] is not None} | {"background"}
    owner, out = {}, {}
    for cname, spec in (p.get("conductors") or {}).items():
        at = f"{path}.conductors.{cname}"
        region = spec["region"]
        if region not in names:
            common.refuse(f"{at}.region: {region!r} is not a material region of the component (its regions: "
                          f"{sorted(names)})", f"{at}.region", "E-SELECTION-UNKNOWN")
        if region in owner:
            common.refuse(f"{at}.region: region {region!r} is also conductor {owner[region]!r}; conductors must "
                          "not share a region", f"{at}.region")
        owner[region] = cname
        out[cname] = (region, float(spec["current"]))
    return out


def _default_natural(doc, name, p, sides, h=None):
    """``I-DEFAULT-BOUNDARY`` for each domain side and boundary tag no name holds: it is natural (zero
    tangential H)."""
    from physmat.units import Diagnostic
    from ._unheld_boundaries import open_boundaries
    named = set(p.get(KEY) or {})
    for side, what in open_boundaries(h, sides, named):
        where = f"physics.{name}.{KEY}.{side}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                           f"{what} has no prescribed potential: it is natural (zero tangential "
                           "magnetic field H, a magnetic wall); name it with 0 Wb/m for a flux wall")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


# ----------------------------------------------------------------------------- solving

def corner_rule(mesh, prescribed):
    """``({tag: value or callback}, {tag: {earlier tag: count}})``: a node two names hold keeps the value of the
    name written first. A name sharing no node is handed on as its constant."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    claimed = {}                    # node -> (tag, value) of the first name holding it
    out, taken = {}, {}
    for tag, value in prescribed.items():
        ids = np.unique(np.asarray(mesh.boundary_edges[tag], dtype=int).ravel()).tolist()
        earlier = {i: claimed[i] for i in ids if i in claimed}
        if earlier:
            counts = {}
            for owner, _v in earlier.values():
                counts[owner] = counts.get(owner, 0) + 1
            taken[tag] = counts
            override = {tuple(nodes[i].tolist()): v for i, (_o, v) in earlier.items()}
            out[tag] = _callback(value, override)
        else:
            out[tag] = value
        for i in ids:
            claimed.setdefault(i, (tag, value))
    return out, taken


def _callback(value, override):
    def potential(x, y):
        x, y = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        out = np.full(x.shape, float(value))
        for index in np.ndindex(x.shape):
            hit = override.get((float(x[index]), float(y[index])))
            if hit is not None:
                out[index] = hit
        return out
    return potential


def solver_arguments(doc, mesh, region_materials):
    """``(keyword arguments of solve_magnetostatics, corner nodes taken)`` of a validated document on its mesh."""
    from .thermal_regions import handoff_03
    _name, p, path = common.entry(doc)
    refuse_contradictions(mesh.boundary_edges.__getitem__, p.get(KEY) or {}, f"{path}.{KEY}")
    prescribed, taken = corner_rule(mesh, {tag: float(v) for tag, v in (p.get(KEY) or {}).items()})
    conductors = _conductors(handoff_03(doc), p, path)
    kwargs = {"relative_permeability": {r: float(np.real(v)) for r, v in
                                        common.region_table(doc, region_materials, "relative_permeability",
                                                            1.0).items()},
              "conductors": {c: (region, amps) for c, (region, amps) in conductors.items()} or None,
              "prescribed_magnetic_vector_potential": prescribed or None,
              "coordinate_system": "axisymmetric" if doc.component.dimension == "axisymmetric" else "cartesian"}
    return kwargs, taken


def _refuse_after_meshing(doc, mesh):
    _name, p, path = common.entry(doc)
    for tag in p.get(KEY) or {}:
        at = f"{path}.{KEY}.{tag}"
        if tag not in mesh.boundary_edges:
            common.refuse(f"{at}: no mesh edge lies on {tag!r} (a side that borders a void only, or a selection "
                          "without mesh edges)", at, "E-SELECTION-UNKNOWN")
    for cname, spec in (p.get("conductors") or {}).items():
        if spec["region"] not in mesh.region_names:
            at = f"{path}.conductors.{cname}.region"
            common.refuse(f"{at}: region {spec['region']!r} has no triangle in the mesh (covered by later features)",
                          at, "E-SELECTION-UNKNOWN")


def run(doc, verbose=True):
    from galerkin.magnetostatics import solve_magnetostatics
    doc.validate()
    _name, _p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    _refuse_after_meshing(doc, mesh)
    kwargs, taken = solver_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        solved = solve_magnetostatics(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    result = Magnetostatics2DRunResult(doc, mesh, region_materials, kwargs, taken, solved,
                                       {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    _flag_saturation(result)
    from . import static_mesh2d
    from .em_electroquasistatic2d import _flag_field
    _flag_field(doc, result, static_mesh2d.magnetostatic)
    from . import magnetic_box
    result.domain_check = magnetic_box.check(doc, magnetic_box.measure_magnetostatics, mesh, kwargs,
                                             result.magnetic_energy, result.flux_linkage)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _flag_saturation(result):
    """``W-SATURATION`` (``saturation``) of the document's constant permeabilities."""
    from .saturation import report_planar
    mesh = result.mesh
    report_planar(result.doc, result.magnetic_flux_density, result.solver_arguments["relative_permeability"], result.node_coordinates,
                  mesh.triangles, mesh.regions, mesh.region_names, result.region_materials, axisymmetric=result.axisymmetric,
                  advice="This document takes no B-H curve: galerkin.magnetostatics.solve_magnetostatics does (magnetic_material), and so "
                         "does em.magnetostatics3d with one coil or conductor (bh_model)")


# ----------------------------------------------------------------------------- results

@dataclass
class Magnetostatics2DRunResult:
    """An em.magnetostatics2d result in SI: ``solved`` is galerkin's ``MagnetostaticsResult`` (planar: energy
    and flux linkage per metre of depth; the summary adds totals for the component's ``depth``) or
    ``AxisymmetricMagnetostaticsResult`` (over the full revolution)."""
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
    #: the summary's ``domain_check``: whether the domain is large enough for open space (``simcase.magnetic_box``)
    domain_check: dict | None = None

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
    def magnetic_vector_potential(self) -> np.ndarray:
        """(N,) Wb/m at the nodes: A_z (planar) or A_phi (axisymmetric)."""
        return np.asarray(self.solved.magnetic_vector_potential)

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        """(M, 2) T per triangle."""
        return np.asarray(self.solved.magnetic_flux_density)

    @property
    def magnetic_field(self) -> np.ndarray:
        """(M, 2) A/m per triangle."""
        return np.asarray(self.solved.magnetic_field)

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    @property
    def magnetic_energy(self) -> float:
        """J over the revolution (axisymmetric) or J/m per depth (planar)."""
        s = self.solved
        return float(s.magnetic_energy if self.axisymmetric else s.magnetic_energy_per_depth)

    @property
    def flux_linkage(self) -> dict:
        """{conductor: Wb} over the revolution (axisymmetric) or Wb/m per depth (planar), one turn."""
        s = self.solved
        return dict((s.flux_linkage if self.axisymmetric else s.flux_linkage_per_depth) or {})

    @property
    def secant_inductance(self) -> dict:
        """{conductor: H} (axisymmetric) or H/m (planar): flux linkage over current, conductors with current."""
        s = self.solved
        return dict((s.secant_inductance if self.axisymmetric else s.secant_inductance_per_depth) or {})

    def result_lines(self) -> list:
        unit, eunit = ("Wb", "J") if self.axisymmetric else ("Wb/m", "J/m")
        b = np.hypot(*self.magnetic_flux_density.T)
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1)",
                 f"|B| up to {float(b.max()):.8g} T; magnetic energy {self.magnetic_energy:.8g} {eunit}"]
        if self.flux_linkage:
            lines.append("flux linkage: " + ", ".join(f"{c} {float(v):.8g} {unit}"
                                                      for c, v in self.flux_linkage.items()))
        return lines

    def arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates,
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "magnetic_vector_potential": self.magnetic_vector_potential,
                "magnetic_flux_density": self.magnetic_flux_density, "magnetic_field": self.magnetic_field,
                "relative_permeability": np.asarray(self.solved.relative_permeability, dtype=float),
                "current_density": np.asarray(self.solved.current_density, dtype=float)}

    def field_specs(self) -> dict:
        comps = ["r", "z"] if self.axisymmetric else ["x", "y"]
        n, m = len(self.mesh.nodes), len(self.mesh.triangles)
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                     "components": comps},
                "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                "magnetic_vector_potential": {"quantity": "magnetic_vector_potential", "location": "nodes",
                                              "shape": [n]},
                "magnetic_flux_density": {"quantity": "magnetic_flux_density", "location": "triangles",
                                          "shape": [m, 2], "components": comps},
                "magnetic_field": {"quantity": "magnetic_field", "location": "triangles", "shape": [m, 2],
                                   "components": comps},
                "relative_permeability": {"quantity": "relative_permeability", "location": "triangles",
                                          "shape": [m]},
                "current_density": {"quantity": "current_density", "location": "triangles", "shape": [m]}}

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        vo = results_common.value_object
        doc = self.doc
        name, _p, _path = common.entry(doc)
        b = np.hypot(*self.magnetic_flux_density.T)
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
               "conductors": {c: {"region": region, "current": vo(float(amps), "current")}
                              for c, (region, amps) in (self.solver_arguments["conductors"] or {}).items()},
               "corner_nodes_taken_from": self.corner_nodes_taken_from,
               "other_boundaries": "natural (zero tangential H)",
               "maximum_magnetic_flux_density": vo(float(b.max()), "magnetic_flux_density")}
        if self.axisymmetric:
            out["magnetic_energy"] = vo(self.magnetic_energy, "magnetic_energy")
            out["flux_linkage"] = {c: vo(float(v), "flux_linkage") for c, v in self.flux_linkage.items()}
            out["secant_inductance"] = {c: vo(float(v), "secant_inductance")
                                        for c, v in self.secant_inductance.items()}
        else:
            depth = depth_03(doc)
            out["magnetic_energy_per_depth"] = vo(self.magnetic_energy, "magnetic_energy_per_depth")
            out["flux_linkage_per_depth"] = {c: vo(float(v), "flux_linkage_per_depth")
                                             for c, v in self.flux_linkage.items()}
            out["secant_inductance_per_depth"] = {c: vo(float(v), "secant_inductance_per_depth")
                                                  for c, v in self.secant_inductance.items()}
            if depth is not None:
                out["magnetic_energy"] = vo(self.magnetic_energy * depth, "magnetic_energy")
                out["flux_linkage"] = {c: vo(float(v) * depth, "flux_linkage") for c, v in self.flux_linkage.items()}
                out["secant_inductance"] = {c: vo(float(v) * depth, "secant_inductance")
                                            for c, v in self.secant_inductance.items()}
        out.update(estimated_mesh_error=self.field_error, estimated_mesh_error_of=self.field_error_of)
        out["domain_check"] = self.domain_check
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
    parts = []
    if p.get("conductors"):
        parts.append("conductors " + ", ".join(
            f"{c} (region {spec['region']}, {shown(doc, f'{path}.conductors.{c}.current')})"
            for c, spec in p["conductors"].items()))
    if p.get(KEY):
        parts.append("prescribed A " + ", ".join(f"{t} {shown(doc, f'{path}.{KEY}.{t}')}" for t in p[KEY]))
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, linear magnetostatics on material regions "
            f"({'axisymmetric A_phi (r, z), full revolution' if axisym else 'planar A_z, per depth'}), P1\n"
            f"  {'; '.join(parts)}; other boundaries natural; a node two names hold takes the first name's value\n"
            f"  element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: A (Wb/m), B (T), H (A/m), magnetic energy, flux linkage per conductor")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=48,
    validate=validate, run=run, summary=summary_text, result_types=(Magnetostatics2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a magnetostatics stage; use run(document) for em.magnetostatics2d",
    slots=magnetostatics_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
