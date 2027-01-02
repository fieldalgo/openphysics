# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.eddy_current_axisymmetric``: the impedance matrix of stranded coils over conducting bodies of revolution.

A format 0.3 document with one version 1 ``axisymmetric`` component meshed by ``mesh.element_size``
(``simcase.em_axisymmetric``) names its coils (``coils.<name>``: a material ``region`` and its
``turn_count``), its flux walls (boundary names held at A_phi = 0; every other exterior boundary is
natural, zero tangential H) and one frequency or a tagged array of them. It is solved with
``galerkin.eddy_current_axisymmetric.coil_impedance_matrix``: ``Z = R - i omega L`` in Ohm under
exp(-i omega t), with the eddy-current resistance R and the inductance L, entry (i, j) the voltage of
coil i for 1 A in coil j. The winding wire's own resistance is not modelled. Materials give
``electrical_conductivity`` (default 0 S/m) and a real ``relative_permeability`` (default 1); a coil's
material must have no conductivity (stranded windings carry no eddy currents).

Refused before meshing, by name: a coil region that is not a material region of the component or that
two coils share, a conducting coil material, a complex permeability, a flux wall on the symmetry axis or
an interface, a boundary name the component does not have, ``results.save_fields`` (there is no field
to save). The solver's own checks (a part that touches neither the axis nor a flux wall, ...) are
refused after meshing (``E-CONTRACT``) at the physics entry.
"""

from __future__ import annotations

import csv
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import em_harmonic as harmonic
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.eddy_current_axisymmetric"
RESULT_FORMAT = "simcase-em-eddy-axisymmetric-result/1"
#: impedance.json and impedance.csv (``write_impedance``)
Z_LAYOUT = "em-eddy-axisymmetric-z-v1"
_CSV_HEADER = ("frequency_hz", "coil_out", "coil_in", "impedance_re_ohm", "impedance_im_ohm", "resistance_ohm",
               "inductance_h")
_NO_FIELDS = (f"results.save_fields: {TYPE} returns the coil impedance matrix only; it has no field to save "
              "(set results.save_fields to false)")


def eddy_slots():
    """The physics slots of em.eddy_current_axisymmetric (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV", "TA"],
            "required": True},
           {"pattern": f"{p}.coils", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.coils.*", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.coils.*.region", "kind": "string", "required": True},
           {"pattern": f"{p}.coils.*.turn_count", "kind": "quantity", "quantity": "turn_count", "forms": ["BC"],
            "required": True},
           {"pattern": f"{p}.flux_walls", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.flux_walls[]", "kind": "string"}]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability"]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"}]
    return tuple(out + common.common_slots(TYPE, False))


def _coils(doc, h, p, path, names):
    """``{coil: (region, turn_count)}`` in document order, checked against the regions and materials."""
    coils = p.get("coils") or {}
    if not coils:
        common.refuse(f"{path}.coils: name at least one coil ({{\"<name>\": {{\"region\": .., \"turn_count\": ..}}}})",
                      f"{path}.coils", "E-KEY-MISSING")
    materials = {r["name"]: r["material"] for r in h.regions()}
    materials["background"] = h.background.get("material")
    owner, out = {}, {}
    from ._csv_names import check
    for coil, spec in coils.items():
        check(coil, f"{path}.coils.{coil}")
        at = f"{path}.coils.{coil}"
        region = spec["region"]
        if region not in names:
            common.refuse(f"{at}.region: {region!r} is not a material region of the component (its regions: "
                          f"{sorted(names)})", f"{at}.region", "E-SELECTION-UNKNOWN")
        if region in owner:
            common.refuse(f"{at}.region: region {region!r} is also the winding of coil {owner[region]!r}; coils "
                          "must not share a region", f"{at}.region")
        owner[region] = coil
        turns = spec["turn_count"]
        if not turns > 0:
            common.refuse(f"{at}.turn_count: a coil needs at least one turn (got {turns})", f"{at}.turn_count",
                          "E-DOMAIN")
        material = materials[region]
        if common.material_value(doc, material, "electrical_conductivity", 0.0) != 0:
            common.refuse(f"materials.{material}.electrical_conductivity: material {material!r} is the winding of "
                          f"coil {coil!r}; a stranded coil carries no eddy currents, so its material must have "
                          "electrical_conductivity 0 (give the winding its own material)",
                          f"materials.{material}.electrical_conductivity")
        out[coil] = (region, int(turns))
    return out


def validate(doc) -> None:
    h, names = common.validate_component(doc, TYPE, void_background=False)
    name, p, path = common.entry(doc)
    for mname, record in (doc.si.get("materials") or {}).items():
        if "relative_permeability" in record and common.authored_is_complex(doc, mname, "relative_permeability"):
            at = f"materials.{mname}.relative_permeability"
            common.refuse(f"{at}: {TYPE} takes a real relative_permeability (a linear, lossless magnetic "
                          "material); write one number", at, "E-VALUE-FORM")
        mu = record.get("relative_permeability", 1)
        if not float(np.real(mu)) > 0:
            at = f"materials.{mname}.relative_permeability"
            common.refuse(f"{at}: must be > 0 (got {mu})", at, "E-DOMAIN")
    _coils(doc, h, p, path, names)
    allowed, axis = common.boundary_choices(h)
    common.check_boundary_list(p, "flux_walls", path, allowed, axis, what="a flux wall",
                               interior=common.interior_selections(h))
    if doc.si["results"].get("save_fields"):
        common.refuse(_NO_FIELDS, "results.save_fields")


def solver_call(doc, mesh, region_materials):
    """The keyword arguments of ``coil_impedance_matrix`` of a validated document on its mesh (nothing is
    solved): every value in SI from the document's materials, per region of the mesh."""
    from .thermal_regions import handoff_03
    _name, p, _path = common.entry(doc)
    h = handoff_03(doc)
    names = set(mesh.region_names)
    coils = _coils(doc, h, p, _path, names | {r["name"] for r in h.regions() if r["material"] is not None})
    walls = list(p.get("flux_walls") or [])
    f = common.frequencies(p)
    return {"frequency": f[0] if not isinstance(p["frequency"], list) else np.array(f),
            "electrical_conductivity": {r: float(v) for r, v in
                                        common.region_table(doc, region_materials, "electrical_conductivity",
                                                            0.0).items()},
            "coils": {c: (region, float(n)) for c, (region, n) in coils.items()},
            "relative_permeability": {r: float(np.real(v)) for r, v in
                                      common.region_table(doc, region_materials, "relative_permeability",
                                                          1.0).items()},
            "prescribed_magnetic_vector_potential": {w: 0.0 for w in walls} or None}


def _refuse_lost_coils(doc, mesh, kwargs):
    _name, p, path = common.entry(doc)
    for coil, (region, _n) in kwargs["coils"].items():
        if region not in mesh.region_names:
            common.refuse(f"{path}.coils.{coil}.region: region {region!r} has no triangle in the mesh (covered by "
                          "later features)", f"{path}.coils.{coil}.region", "E-SELECTION-UNKNOWN")
    for i, wall in enumerate(p.get("flux_walls") or []):
        if wall not in mesh.boundary_edges:
            common.refuse(f"{path}.flux_walls[{i}]: no mesh edge lies on {wall!r} (a side that borders a void only, "
                          "or a selection without mesh edges)", f"{path}.flux_walls[{i}]", "E-SELECTION-UNKNOWN")


def run(doc, verbose=True):
    from galerkin.eddy_current_axisymmetric import coil_impedance_matrix
    doc.validate()
    _name, _p, path = common.entry(doc)
    mesh, region_materials, mesh_seconds = common.mesh(doc)
    kwargs = solver_call(doc, mesh, region_materials)
    _refuse_lost_coils(doc, mesh, kwargs)
    start = time.perf_counter()
    try:
        matrix = coil_impedance_matrix(mesh, **kwargs)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    highest = float(np.max(kwargs["frequency"]))
    doc = harmonic.with_skin_depth_warnings(doc, mesh, kwargs, highest)
    result = EddyAxisymmetricRunResult(doc, mesh, region_materials, kwargs, matrix,
                                       {"mesh": mesh_seconds, "solve": time.perf_counter() - start}, [])
    from . import magnetic_box
    result.domain_check = magnetic_box.check(doc, magnetic_box.measure_eddy, mesh, kwargs, matrix.inductance)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


@dataclass
class EddyAxisymmetricRunResult:
    """An em.eddy_current_axisymmetric result in SI under exp(-i omega t).

    ``matrix`` is galerkin's ``CoilImpedanceMatrix``: ``coils`` in the document's order, ``frequency`` (F,)
    in Hz, ``impedance`` (F, n, n) ``Z = R - i omega L`` in Ohm, ``resistance`` (F, n, n) in Ohm and
    ``inductance`` (F, n, n) in H, entry (i, j) the voltage of coil i for 1 A in coil j (the induced part;
    no winding resistance).
    """
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    matrix: object
    timings: dict
    log: list
    #: the summary's ``domain_check``: whether the domain is large enough for open space (``simcase.magnetic_box``)
    domain_check: dict | None = None

    @property
    def coils(self) -> list:
        return list(self.matrix.coils)

    @property
    def frequency(self) -> np.ndarray:
        return np.asarray(self.matrix.frequency)

    @property
    def impedance(self) -> np.ndarray:
        return np.asarray(self.matrix.impedance)

    @property
    def resistance(self) -> np.ndarray:
        return np.asarray(self.matrix.resistance)

    @property
    def inductance(self) -> np.ndarray:
        return np.asarray(self.matrix.inductance)

    def result_lines(self) -> list:
        lines = [f"coils {self.coils}; {len(self.frequency)} frequency value(s); time convention exp(-i omega t); "
                 "Z = R - i omega L, entry [i, j] the voltage of coil i for 1 A in coil j (no winding resistance)"]
        for k, f in enumerate(self.frequency):
            for i, out in enumerate(self.coils):
                for j, inc in enumerate(self.coils):
                    z = self.impedance[k, i, j]
                    lines.append(f"f {f:.12g} Hz: Z[{out}, {inc}] = {z.real:.12g}{z.imag:+.12g}i Ohm; "
                                 f"R {self.resistance[k, i, j]:.12g} Ohm, L {self.inductance[k, i, j]:.12g} H")
        return lines

    def arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "region_names": np.array(self.mesh.region_names, dtype=str), "frequency": self.frequency,
                "impedance": self.impedance, "resistance": self.resistance, "inductance": self.inductance}

    def field_specs(self) -> dict:
        """The ``field_*`` maps of the saved arrays (``results_common.field_maps``); the coil names, in matrix
        order, are ``coils`` of the summary."""
        n, f = len(self.coils), len(self.frequency)
        out = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes",
                                    "shape": [len(self.mesh.nodes), 2], "components": ["r", "z"]},
               "frequency": {"quantity": "frequency", "location": "frequencies", "shape": [f]}}
        for key in ("impedance", "resistance", "inductance"):
            out[key] = {"quantity": key, "location": "frequency_coil_coil", "shape": [f, n, n]}
        return out

    def summary(self) -> dict:
        doc = self.doc
        name, p, _path = common.entry(doc)

        def matrices(values, quantity):
            return {"unit": results_common.units.quantity(quantity).unit,
                    "values": [[[float(x) for x in row] for row in m] for m in values]}
        out = {"result_format": RESULT_FORMAT, "name": doc.si["name"], "physics_type": TYPE,
               "coordinate_system": "axisymmetric", "time_convention": results_common.TIME_CONVENTION,
               "diagnostics": [d.as_dict() for d in doc.diagnostics],
               "defaults_applied": list(doc.defaults_applied), "resolved_inputs": doc.resolved_inputs(),
               "timing": results_common.timing(self.timings["mesh"], self.timings["solve"]),
               "frequency": results_common.tagged_array(self.frequency, "frequency"),
               "coils": {c: {"region": region, "turn_count": int(n)}
                         for c, (region, n) in self.solver_arguments["coils"].items()},
               "flux_walls": list(p.get("flux_walls") or []), "other_boundaries": "natural (zero tangential H)",
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles))},
               "impedance": {"unit": "Ohm", "time_convention": results_common.TIME_CONVENTION,
                             "re": [[[float(z.real) for z in row] for row in m] for m in self.impedance],
                             "im": [[[float(z.imag) for z in row] for row in m] for m in self.impedance]},
               "resistance": matrices(self.resistance, "resistance"),
               "inductance": matrices(self.inductance, "inductance"),
               "matrix_layout": "[frequency][i][j]: the voltage of coil i of coils for 1 A in coil j",
               "winding_resistance": "not modelled", **results_common.field_maps(self.field_specs()),
               "domain_check": self.domain_check}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz", "impedance.json", "impedance.csv")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{TYPE} output already contains result paths: {', '.join(existing)}; choose a "
                                  "fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        np.savez_compressed(outdir / "fields.npz", **self.arrays(), metadata_json=results_common.metadata_json(summary))
        write_impedance(outdir, self.coils, self.frequency, self.impedance, self.resistance, self.inductance)
        return outdir


def write_impedance(outdir, coils, frequencies, impedance, resistance, inductance):
    """Write the ``em-eddy-axisymmetric-z-v1`` layout: ``impedance.json`` (coils, frequencies in Hz and per
    frequency Z[i][j] as {re, im} in Ohm, R in Ohm, L in H) and ``impedance.csv`` (one row per frequency and
    coil pair). Every number is written with ``repr`` so that reading it back gives the same float. Returns
    the two paths."""
    outdir = Path(outdir)
    coils = [str(c) for c in coils]
    frequencies = [float(f) for f in frequencies]
    record = {"layout": Z_LAYOUT, "time_convention": results_common.TIME_CONVENTION, "coils": coils,
              "frequency_unit": "Hz", "frequencies": frequencies, "impedance_unit": "Ohm", "resistance_unit": "Ohm",
              "inductance_unit": "H", "matrix_index": "[i][j]: the voltage of coil i for 1 A in coil j",
              "impedance": [[[{"re": float(z.real), "im": float(z.imag)} for z in row] for row in m]
                            for m in np.asarray(impedance)],
              "resistance": [[[float(x) for x in row] for row in m] for m in np.asarray(resistance)],
              "inductance": [[[float(x) for x in row] for row in m] for m in np.asarray(inductance)]}
    json_path, csv_path = outdir / "impedance.json", outdir / "impedance.csv"
    json_path.write_text(json.dumps(record, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(_CSV_HEADER)
        for k, f in enumerate(frequencies):
            for i, out in enumerate(coils):
                for j, inc in enumerate(coils):
                    z = complex(impedance[k][i][j])
                    writer.writerow([repr(f), out, inc, repr(z.real), repr(z.imag), repr(float(resistance[k][i][j])),
                                     repr(float(inductance[k][i][j]))])
    return json_path, csv_path


def read_impedance_json(path):
    """``(coils, frequencies, Z (F, n, n), R, L)`` of an ``impedance.json``."""
    record = json.loads(Path(path).read_text(encoding="utf-8"))
    if record.get("layout") != Z_LAYOUT:
        raise ValueError(f"{path}: not an {Z_LAYOUT} file")
    z = np.array([[[complex(v["re"], v["im"]) for v in row] for row in m] for m in record["impedance"]])
    return record["coils"], record["frequencies"], z, np.array(record["resistance"]), np.array(record["inductance"])


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    coils = ", ".join(f"{c} (region {s['region']}, {int(s['turn_count'])} turns)" for c, s in p["coils"].items())
    walls = list(p.get("flux_walls") or [])
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, coil impedance matrix on an axisymmetric component "
            f"({common.domain_text(doc)}), background {doc.component.background.get('material')}\n"
            f"  coils: {coils}\n"
            f"  flux walls (A_phi = 0): {walls or 'none'}; every other exterior boundary natural; the axis r = 0 "
            "holds A_phi = 0\n"
            f"  frequency {shown(doc, f'{path}.frequency')}; element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: Z = R - i omega L (Ohm, exp(-i omega t)), R (Ohm), L (H); no winding resistance")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=42,
    validate=validate, run=run, summary=summary_text, result_types=(EddyAxisymmetricRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for " + TYPE, slots=eddy_slots(),
    forms_03=frozenset({"v1"})))
