# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.state_space3d``: a small state-space model of heat conduction in a ``3d`` component (format 0.3).

Geometry, mesh routes, boundary names, materials and the constant data are those of ``thermal.transient3d``. The entry
adds named ``inputs`` that vary in time (``heat_rate``, ``heat_flux``, ``heat_source``, ``ambient_temperature``), named
``outputs`` (``temperature`` at a point, ``mean_temperature`` of a boundary or a region) and the ``time_range`` the model is
built for. The reduction is ``galerkin.state_space3d.reduce_heat_3d``; the result (``thermal.state_space3d-result-v1``)
holds ``summary.json`` and the model as ``state_space.npz``, and as ``.mat`` and ``.fmu`` when ``results.model_files`` asks.
See docs/packages/simcase/state_space3d.md.
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from . import mechanics3d as m3
from . import state_space_documents as ssd
from . import thermal3d, thermal3d_natural
from .diagnostics import DocumentError, acknowledge
from .registry import PhysicsKind, register

PHYSICS = "thermal.state_space3d"
RESULT_FORMAT = "thermal.state_space3d-result-v1"
#: no array is saved but the model archive (galerkin-state-space)
FIELD_LAYOUT = "state-space-model-v1"
#: the most nodes: a solid cube of 46,656 nodes takes 6 minutes and 1.7 GB on one core
MAXIMUM_NODES = 50_000
#: input and output types: (required keys, optional keys, exactly one of these keys)
INPUT_KEYS = {"heat_rate": ((), (), ("boundary", "region")), "heat_flux": (("boundary",), (), ()),
              "heat_source": ((), ("region",), ()),
              "ambient_temperature": (("boundary", "heat_transfer_coefficient", "start"), (), ())}
OUTPUT_KEYS = {"temperature": (("position",), (), ()), "mean_temperature": ((), (), ("boundary", "region"))}
_CONSTANT = f"{PHYSICS} takes constant properties and linear conditions only; "


def _slots():
    from .steady_boundary_contract import heat_slots
    p = "physics.*{" + PHYSICS + "}"
    out = []
    for e in heat_slots(PHYSICS, transient=True):
        pattern = e["pattern"]
        if ".initial_temperature." in pattern or pattern in ("results", "results.save_fields", "results.plots", "name"):
            continue                                       # uniform initial temperature; its own results
        e = dict(e)
        if pattern.endswith(".initial_temperature"):
            e["forms"] = ["QS", "AV"]
        elif pattern.endswith(".prescribed_temperature"):
            e.pop("required", None)
            e.update(default={}, default_reason="structural default: no fixed temperature")
        elif pattern.endswith(".prescribed_temperature.*"):
            e["forms"] = ["QS", "AV"]
        out.append(e)
    entry, record = f"{p}.inputs.*", f"{p}.outputs.*"
    out += [ssd.refused(p, "radiation", _CONSTANT + "use convection with an equivalent heat_transfer_coefficient"),
            ssd.refused(p, "natural_convection", _CONSTANT + "use convection with a constant heat_transfer_coefficient"),
            ssd.refused(p, "heat_source_window", "a source that varies is an input here: give inputs.<name> of type "
                                                 "heat_rate or heat_source"),
            ssd.member(p, "inputs", required=True), {"pattern": entry, "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{entry}.type", "kind": "enum", "values": list(INPUT_KEYS), "required": True,
             "refused_values": {"prescribed_temperature": "a prescribed temperature that varies is not an input; use "
                                                          "ambient_temperature with a large heat_transfer_coefficient"}},
            {"pattern": f"{entry}.boundary", "kind": "string"}, {"pattern": f"{entry}.region", "kind": "string"},
            ssd.slot(entry, "heat_transfer_coefficient", "heat_transfer_coefficient"),
            ssd.slot(entry, "start", "ambient_temperature"),
            ssd.member(p, "outputs", required=True), {"pattern": record, "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{record}.type", "kind": "enum", "values": list(OUTPUT_KEYS), "required": True,
             "refused_values": {key: "a largest or smallest temperature is not a linear output; give points, or rebuild "
                                     "the field in Python and take its maximum"
                                for key in ("maximum_temperature", "minimum_temperature")}},
            {"pattern": f"{record}.boundary", "kind": "string"}, {"pattern": f"{record}.region", "kind": "string"},
            ssd.slot(record, "position", "position", ("SL",)),
            ssd.slot(p, "time_range", "time", ("SL",), range=True, required=True),
            ssd.slot(p, "relative_tolerance", "relative_tolerance", ("BD", "AV"), default=0.01,
                     default_reason="the engine's default 0.01"),
            {"pattern": f"{p}.accept", "kind": "accept"}]
    return tuple(out + ssd.results_slots(PHYSICS))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{PHYSICS} takes a 3d component")
    return None


def validate_state_space3d(doc) -> None:
    from physmat.units import Diagnostic
    from .thermal_nonlinear import refuse_enclosure
    from .thermal_transient3d import _check_name
    name, p, path = ssd.check_document(doc, PHYSICS)
    refuse_enclosure(p, path, ssd.refuse, "the model is linear")
    for key in ("thermal_conductivity", "volumetric_heat_capacity"):
        if key in p:
            ssd.refuse(f"{PHYSICS} takes {key} from materials.<m>", f"{path}.{key}")
    if "initial_temperature" not in p:
        ssd.refuse(f'required by {PHYSICS} (for example "300 K")', f"{path}.initial_temperature", "E-KEY-MISSING")
    plan, comp, materials = thermal3d._plan(doc, PHYSICS), doc.component, doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            ssd.refuse(f"region {region} names material {mname}, which materials does not give", where,
                       "E-MATERIAL-UNKNOWN")
        for key in ("thermal_conductivity", "volumetric_heat_capacity"):
            if key not in materials[mname]:
                ssd.refuse(thermal3d.property_missing(key, mname, region, PHYSICS), f"{where}.{key}",
                           "E-PROPERTY-MISSING")
    prescribed, named = p.get("prescribed_temperature") or {}, set()
    for key in prescribed:
        _check_name(plan, comp, key, f"{path}.prescribed_temperature.{key}", "Fixed temperature")
        named.add(key)
    for kind, label in thermal3d_natural.NATURAL.items():
        for key in p.get(kind) or {}:
            where = f"{path}.{kind}.{key}"
            _check_name(plan, comp, key, where, label)
            if key in prescribed:
                ssd.refuse(f"{key} has a fixed temperature; a {label.lower()} cannot act on it", where)
            named.add(key)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        thermal3d.source_keys(comp, plan.route, set(plan.regions), plan.complex, source, path)
    inputs, outputs = p.get("inputs") or {}, p.get("outputs") or {}
    for key, found in (("inputs", inputs), ("outputs", outputs)):
        if not found:
            ssd.refuse(f"give at least one entry of {key}", f"{path}.{key}", "E-KEY-MISSING")
    ssd.check_counts(p, path)
    ssd.check_names({"inputs": inputs, "outputs": outputs}, path)
    for group, records, takes in (("inputs", inputs, INPUT_KEYS), ("outputs", outputs, OUTPUT_KEYS)):
        for key, record in records.items():
            where = f"{path}.{group}.{key}"
            ssd.check_keys(record, where, takes)
            if "region" in record:
                ssd.check_region(record["region"], plan.regions, f"{where}.region")
            if "boundary" in record:
                _check_name(plan, comp, record["boundary"], f"{where}.boundary", "A boundary name")
                if group == "inputs":
                    if record["boundary"] in prescribed:
                        ssd.refuse(f"{record['boundary']} has a fixed temperature; an input cannot act on it",
                                   f"{where}.boundary")
                    named.add(record["boundary"])
            if len(record.get("position", (0, 0, 0))) != 3:
                ssd.refuse("a position has three coordinates", f"{where}.position", "E-VALUE-FORM")
            if record["type"] == "ambient_temperature" and not record["heat_transfer_coefficient"] > 0:
                ssd.refuse("must be positive: without heat transfer the ambient temperature has no effect",
                           f"{where}.heat_transfer_coefficient", "E-DOMAIN")
    span = p["time_range"]
    if len(span) != 2 or None in span or not 0 < span[0] < span[1]:
        ssd.refuse('give the shortest and a longer positive time, for example ["1 s", "10000 s"]', f"{path}.time_range",
                   "E-DOMAIN")
    if not 0 < p["relative_tolerance"] < 1:
        ssd.refuse("relative_tolerance lies between 0 and 1", f"{path}.relative_tolerance", "E-DOMAIN")
    if not (prescribed or any(c["heat_transfer_coefficient"] > 0 for c in (p.get("convection") or {}).values())
            or any(r["type"] == "ambient_temperature" for r in inputs.values())):
        ssd.refuse("the steady temperature is not determined: give a prescribed_temperature, a convection or an input of "
                   "type ambient_temperature", path)
    for tag in sorted(plan.tags - named):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"boundary {tag} has no condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


def solver_inputs(doc, mesh, built):
    """``(solver mesh, keyword arguments of reduce_heat_3d)`` of a validated document on its mesh."""
    from galerkin.state_space3d import (AmbientTemperatureInput, HeatFluxInput, HeatRateInput, HeatSourceInput,
                                        MeanTemperatureOutput, PointTemperatureOutput)
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    materials, table = doc.si["materials"], thermal3d._region_materials(doc, mesh)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = thermal3d.source_density(doc, mesh, built, source, path)
    fixed, by_key = thermal3d.prescribed_nodes(doc, mesh, built)
    held = {f for key in by_key for f in thermal3d_natural.face_keys(
        thermal3d_natural.selection_faces(doc, mesh, built, key, f"prescribed_temperature.{key}"))}
    claims = {key: faces for (_kind, key), faces in thermal3d_natural.check(doc, mesh, built).items()}
    named = {f"{path}.{group}.{key}.boundary": record["boundary"] for group in ("inputs", "outputs")
             for key, record in p[group].items() if "boundary" in record}
    solver_mesh = ssd.tagged_mesh(doc, mesh, built, named, claims)
    ssd.check_points(mesh, {f"{path}.outputs.{key}.position": r["position"] for key, r in p["outputs"].items() if "position" in r})
    for where, boundary in named.items():
        if where.startswith(f"{path}.inputs.") and held & thermal3d_natural.face_keys(solver_mesh.tagged_faces[boundary]):
            ssd.refuse(f"{boundary} names faces of a fixed temperature; an input cannot act on them", where)

    def an_input(r):
        kind, faces, region = r["type"], r.get("boundary"), r.get("region")
        if kind == "heat_rate":
            return HeatRateInput(faces=faces, region=region)
        if kind == "heat_flux":
            return HeatFluxInput(faces)
        if kind == "heat_source":
            return HeatSourceInput(region)
        return AmbientTemperatureInput(faces, heat_transfer_coefficient=float(r["heat_transfer_coefficient"]))

    def an_output(r):
        if r["type"] == "temperature":
            return PointTemperatureOutput(position=[float(x) for x in r["position"]])
        return MeanTemperatureOutput(faces=r.get("boundary"), region=r.get("region"))

    flux = {k: float(v) for k, v in (p.get("inward_heat_flux") or {}).items()}
    convection = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                  for k, c in (p.get("convection") or {}).items()}
    return solver_mesh, {
        "thermal_conductivity": {r: float(materials[m]["thermal_conductivity"]) for r, m in table.items()},
        "volumetric_heat_capacity": {r: float(materials[m]["volumetric_heat_capacity"]) for r, m in table.items()},
        "inputs": {k: an_input(r) for k, r in p["inputs"].items()},
        "outputs": {k: an_output(r) for k, r in p["outputs"].items()},
        "time_range": tuple(float(t) for t in p["time_range"]), "initial_temperature": float(p["initial_temperature"]),
        "prescribed_temperature": fixed or None,
        "heat_source_density": source if source is None or isinstance(source, dict) else float(source),
        "inward_heat_flux": flux or None, "convection": convection or None,
        "relative_tolerance": float(p["relative_tolerance"])}


def check_size(mesh) -> None:
    if int(mesh.num_nodes) > MAXIMUM_NODES:
        ssd.refuse(f"{int(mesh.num_nodes):,} nodes; {PHYSICS} takes at most {MAXIMUM_NODES:,}, since it factors the mesh "
                   "at many frequencies. Use a larger mesh.element_size, or cut the body at its symmetry planes",
                   "mesh.element_size", "E-MESH-COUNT")


def run_state_space3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = thermal3d.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _reduce(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_on(document, mesh, verbose=True):
    """``simcase.solve_state_space3d`` for this kind."""
    doc, mesh, route, built = m3._accepted(document, mesh, "solve_state_space3d", PHYSICS)
    return _reduce(doc, mesh, route, built, 0.0, verbose)


def check_on(document, mesh) -> int:
    """``simcase.check_state_space3d`` for this kind."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_state_space3d", PHYSICS)
    check_size(mesh)
    solver_inputs(doc, mesh, built)
    return int(mesh.num_nodes)


def _reduce(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.state_space3d import reduce_heat_3d
    t0 = time.perf_counter()
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(thermal3d.mesh_diagnostics(doc, mesh, route, built))
    check_size(mesh)
    solver_mesh, kwargs = solver_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = reduce_heat_3d(solver_mesh, **kwargs)
    except MemoryError as exc:
        raise DocumentError(str(exc) or "not enough memory", path="mesh.element_size", code="E-MESH-COUNT") from exc
    except ValueError as exc:
        found = ssd.engine_refusal(exc, path)
        if found is None and "estimated relative error is still" in str(exc):
            found = DocumentError(str(exc), path=f"{path}.relative_tolerance", code="E-DOMAIN")
        raise (found or thermal3d.solver_refusal(name, PHYSICS, exc)) from exc
    reasons = ssd.reasons_of(doc, name)
    doc.diagnostics.extend(d if d.code not in reasons else acknowledge(d, reasons[d.code]) for d in ssd.no_effect(caught, path))
    start = {key: float(r["start"]) for key, r in p["inputs"].items() if "start" in r}
    result = HeatStateSpaceRunResult(doc, solver_mesh, model, route,
                                     {"mesh": t_mesh, "solve": time.perf_counter() - t0}, start)
    printed = [doc.summary(), f"state-space model: {model.order} states from {mesh.num_nodes} nodes; largest estimated "
                              f"relative error {np.max(model.estimated_relative_error):.2g}"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving
    return result


class HeatStateSpaceRunResult(ssd.StateSpaceRunResult):
    """The result of a ``thermal.state_space3d`` run; ``model`` is a ``galerkin.state_space3d.StateSpaceModel``."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        name, p = next(iter(self.doc.si["physics"].items()))
        result = self.common_summary(name, PHYSICS, thermal3d._region_materials(self.doc, self.mesh))
        model = self.model
        for row, record in zip(result["inputs"], p["inputs"].values()):
            row.update({k: record[k] for k in ("type", "boundary", "region") if k in record})
            if "heat_transfer_coefficient" in record:
                row["heat_transfer_coefficient"] = vo(record["heat_transfer_coefficient"], "heat_transfer_coefficient")
        for i, (row, record) in enumerate(zip(result["outputs"], p["outputs"].values())):
            row.update({k: record[k] for k in ("type", "boundary", "region") if k in record})
            if "position" in record:
                row["position"] = ta([float(x) for x in record["position"]], "position")
            row["estimated_relative_error_of_start"] = float(model.estimated_relative_error_of_start[i])
        result["time_range"] = ta(list(model.time_range), "time")
        result["relative_tolerance"] = float(p["relative_tolerance"])
        result["initial_temperature"] = vo(p["initial_temperature"], "initial_temperature")
        result["prescribed_temperature"] = {t: vo(v, "prescribed_temperature")
                                            for t, v in (p.get("prescribed_temperature") or {}).items()}
        source = p.get("heat_source_density")
        if isinstance(source, dict):
            result["heat_source_density"] = {r: vo(v, "heat_source_density") for r, v in source.items()}
        elif source is not None:
            result["heat_source_density"] = vo(source, "heat_source_density")
        result["inward_heat_flux"] = {t: vo(v, "inward_heat_flux") for t, v in (p.get("inward_heat_flux") or {}).items()}
        result["convection"] = {t: {k: vo(c[k], k) for k in ("heat_transfer_coefficient", "ambient_temperature")}
                                for t, c in (p.get("convection") or {}).items()}
        results_common.dumps_summary(result)            # finite JSON only
        return result


def summary_state_space3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp, where = doc.component, f"physics.{name}"
    route = "meshine.extrude" if thermal3d.is_extrude_route(comp) else "meshloom (experimental)"
    span = p["time_range"]
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: a state-space model of heat conduction in a 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  inputs {', '.join(p['inputs'])}; outputs {', '.join(p['outputs'])}",
        f"  built for responses {span[0]:.6g} s to {span[1]:.6g} s after a change of an input; initial_temperature "
        f"{_authored(doc, f'{where}.initial_temperature', 'K')}",
        f"  result: {RESULT_FORMAT}; files: {', '.join(ssd.asked_files(doc))}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=97,
    validate=validate_state_space3d, run=run_state_space3d, summary=summary_state_space3d,
    result_types=(HeatStateSpaceRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.state_space3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
