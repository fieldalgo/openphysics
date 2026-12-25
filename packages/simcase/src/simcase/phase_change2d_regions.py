# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.phase_change2d`` on material regions: the version 1 region form, format 0.3.

A document whose one ``2d`` component has a ``background.material`` and features with materials runs
``galerkin.phase_change.solve_phase_change_heat_regions`` on the region mesher's mesh. Each region's material is a
phase-change record (the ``phase_change`` object of the rectangle form) or an inert record (``thermal_conductivity``,
a constant or a temperature table, and ``volumetric_heat_capacity``). See docs/packages/simcase/thermal_phase_change2d.md.
"""
import time

import numpy as np

from .schema import DocumentError

RESULT_FORMAT = "thermal.phase_change2d-regions-result-v1"
FIELD_LAYOUT = "thermal-phase-change2d-regions-p1-nodes-v1"
ENTRY_KEYS = frozenset({"type", "initial_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
                        "heat_source_density", "mass", "time_step_check"})
INERT_KEYS = ("thermal_conductivity", "volumetric_heat_capacity")
REGION_DEFINITION = ("per region r and time: latent_heat_per_depth = sum_i w_i^r L_r f_r,i, sensible_heat_per_depth "
                     "= the region's stored heat minus that, melted_area = sum_i w_i^r f_r,i (w^r the lumped weights "
                     "from the region's triangles); at a node shared by regions all share one temperature")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def is_region_form(data) -> bool:
    """A thermal.phase_change2d document whose version 1 component declares materials (a background material or
    features): the region form."""
    geometry = data.get("geometry") if isinstance(data, dict) else None
    components = geometry.get("components") if isinstance(geometry, dict) else None
    if not isinstance(components, dict):
        return False
    for comp in components.values():
        if not isinstance(comp, dict):
            continue
        background = comp.get("background")
        if comp.get("features") or (isinstance(background, dict) and "material" in background):
            return True
    return False


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


def used_materials(h) -> list:
    """(region name, material name) of the hand-off, background first."""
    out = [("background", h.background["material"])]
    out += [(r["name"], r["material"]) for r in h.regions() if r["material"] is not None]
    return out


def material_kind(doc, mname) -> str:
    """``phase_change`` or ``inert`` for a material the document uses (checked by validate_regions)."""
    record = (doc.si.get("materials") or {}).get(mname) or {}
    return "phase_change" if "phase_change" in record else "inert"


def _validate_materials(doc, h):
    from .phase_change2d import PHYSICS, _validate_record
    materials = doc.si.get("materials") or {}
    for region, mname in used_materials(h):
        where = "geometry" if region == "background" else f"region {region!r}"
        record = materials.get(mname)
        if record is None:
            _refuse(f"{where}: material {mname!r} is not defined in materials", f"materials.{mname}" if not
                    mname.startswith("physmat:") else "materials", "E-MATERIAL-UNKNOWN")
        has_pc = "phase_change" in record
        has_inert = any(k in record for k in INERT_KEYS)
        if has_pc and has_inert:
            _refuse(f"materials.{mname}: give a phase_change object (a melting material) or thermal_conductivity and "
                    "volumetric_heat_capacity (an inert one), not both", f"materials.{mname}")
        if has_pc:
            _validate_record(doc, mname)
            for phase in ("solid", "liquid"):
                k = record["phase_change"][phase]["thermal_conductivity"]
                if isinstance(k, dict):
                    _refuse(f"materials.{mname}.phase_change.{phase}.thermal_conductivity: {PHYSICS} takes one "
                            "constant k per phase (tables of k by phase are not taken in documents)",
                            f"materials.{mname}.phase_change.{phase}.thermal_conductivity")
            continue
        for key in INERT_KEYS:
            if key not in record:
                _refuse(f"materials.{mname}.{key}: an inert region needs thermal_conductivity and "
                        "volumetric_heat_capacity (or give a phase_change object for a melting material)",
                        f"materials.{mname}.{key}", "E-PROPERTY-MISSING")


def comp_features(doc) -> list:
    from .thermal_regions import component_03
    return list(component_03(doc)[1].get("features") or [])


def region_names(h) -> list:
    return [region for region, _m in used_materials(h)]


def validate_regions(doc) -> None:
    from .phase_change2d import PHYSICS, NOT_TAKEN, _agree, _plain, melting_range
    from .thermal_regions import (boundary_names, component_03, exterior_sides, handoff_03, mesh_controls_03,
                                  region_geometry_03, region_mesh_settings_03)
    from .transient_thermal_contract import study_times_03
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p, path = _entry(doc)
    if "material" in p:
        # two diagnostics: the entry's key, and the component that makes this a region document
        from .diagnostics import Diagnostic
        from .phase_change2d import ONE_MATERIAL
        base, comp, _si = component_03(doc)
        at = f"{base}.background.material" if "material" in (comp.get("background") or {}) else f"{base}.features"
        words = (f"{path}.material belongs to the rectangle form ({ONE_MATERIAL.replace(PHYSICS + ' ', '', 1)}); a "
                 "region document takes each region's material from geometry (background.material and each "
                 f"feature's material) and gives no {path}.material")
        raise DocumentError(words, diagnostics=[Diagnostic("E-CONTRACT", f"{path}.material", words),
                                                Diagnostic("E-CONTRACT", at, words)])
    extra = sorted(set(p) - ENTRY_KEYS - set(NOT_TAKEN))
    if extra:
        _refuse(f"{PHYSICS} does not take {extra[0]}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "subdivision_count" in (doc.si.get("mesh") or {}):
        _refuse("mesh.subdivision_count belongs to the rectangle form; a region document is meshed by "
                "mesh.element_size", "mesh.subdivision_count")
    region_mesh_settings_03(doc, "a phase-change region document")
    h = handoff_03(doc)
    region_geometry_03(doc, h, "phase change")
    mesh_controls_03(doc, h)
    base = component_03(doc)[0]
    if h.background.get("material") is None:
        _refuse(f"{base}.background.material: {PHYSICS} needs a material in every region (a void background is not "
                "taken)", f"{base}.background.material")
    for k, feature in enumerate(comp_features(doc)):
        if feature.get("type") not in ("segment", "layers") and feature.get("material") is None:
            _refuse(f"{base}.features[{k}].material: {PHYSICS} needs a material in every region (feature "
                    f"{feature.get('name')!r} has none; a void feature is not taken)", f"{base}.features[{k}].material")
    _validate_materials(doc, h)
    regions = region_names(h)
    times = study_times_03(doc)
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        missing = [r for r in regions if r not in initial]
        unknown = [r for r in initial if r not in regions]
        if unknown:
            _refuse(f"{path}.initial_temperature.{unknown[0]}: no region of that name; the regions are {regions}",
                    f"{path}.initial_temperature.{unknown[0]}", "E-SELECTION-UNKNOWN")
        if missing:
            _refuse(f"{path}.initial_temperature: give a value for every region; missing {missing}",
                    f"{path}.initial_temperature", "E-KEY-MISSING")
        starts = {r: float(initial[r]) for r in regions}
    else:
        starts = {r: float(initial) for r in regions}
    by_region = dict(used_materials(h))
    for region, value in starts.items():
        mname = by_region[region]
        if material_kind(doc, mname) != "phase_change":
            continue
        solidus, liquidus = melting_range(doc.si["materials"][mname]["phase_change"])
        if solidus == liquidus and value == solidus:
            where = f"{path}.initial_temperature" + (f".{region}" if isinstance(initial, dict) else "")
            _refuse(f"{where}: {_plain(value)} K is the melting temperature of {mname!r} (region {region!r}); the "
                    "melted share is not determined. Give a temperature just below (solid) or above (liquid)",
                    where, "E-DOMAIN")
    if isinstance(p.get("heat_source_density"), dict):
        _refuse(f"{path}.heat_source_density: one value for the whole domain (galerkin's region solve takes one "
                "source)", f"{path}.heat_source_density")
    tags, outside, inside = boundary_names(doc)
    allowed = set(exterior_sides(doc)[1]) | set(tags) | set(outside)
    for group in ("prescribed_temperature", "inward_heat_flux", "convection"):
        for key in (p.get(group) or {}):
            where = f"{path}.{group}.{key}"
            if key in inside:
                _refuse(f"{where}: {key!r} lies on an interface between two regions; {PHYSICS} takes boundary data "
                        "on exterior boundaries only", where)
            if key not in allowed:
                _refuse(f"{where}: no side, boundary tag or exterior selection of that name; expected one of "
                        f"{sorted(allowed)}", where, "E-SELECTION-UNKNOWN")
    prescribed = p.get("prescribed_temperature") or {}
    for group in ("inward_heat_flux", "convection"):
        for key in (p.get(group) or {}):
            if key in prescribed:
                _refuse(f"{path}.{group}.{key}: the boundary holds a prescribed temperature", f"{path}.{group}.{key}")
    for key, value in prescribed.items():
        where = f"{path}.prescribed_temperature.{key}"
        values = [float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times)
        if isinstance(value, list) and len(values) != len(times):
            _refuse(f"{where}: give one value per study time ({len(times)})", where, "E-VALUE-FORM")
        if not isinstance(initial, dict) and not _agree(float(initial), values[0]):
            later = values[1:] if isinstance(value, list) else [values[0]] * (len(times) - 1)
            array = [_plain(float(initial))] + [_plain(v) for v in later]
            _refuse(f"{where}: initial t0 mismatch (32 eps bound); no projection. The initial temperature is "
                    f"{_plain(float(initial))} K and {key!r} {_plain(values[0])} K: at t = 0 they must agree. To step "
                    f'{key!r} at t = 0, write "{key}": {{"unit": "K", "values": [{", ".join(array)}]}} (one value per '
                    "study time)", where)
    for key, c in (p.get("convection") or {}).items():
        if not float(c["heat_transfer_coefficient"]) >= 0:
            _refuse("must not be negative", f"{path}.convection.{key}.heat_transfer_coefficient", "E-DOMAIN")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


def mesh_time_notes(doc) -> list:
    """``I-CHECKED-AT-RUN`` notes for ``simcase validate``: the refusals that need the mesh, and so happen only when the
    document runs. A wall held at the isothermal melting temperature of a region (refused if the wall touches that
    region), and two boundary names of one group, or a natural condition and a prescribed temperature, that may share
    mesh edges (refused if they do). Two domain sides never share an edge. Empty for any other document."""
    from physmat.units import Diagnostic
    from .phase_change2d import PHYSICS, _plain, melting_range
    from .thermal_regions import exterior_sides
    try:
        if doc.si is None or not is_region_form(doc.si):
            return []
        name, p, path = _entry(doc)
    except (DocumentError, KeyError, StopIteration, TypeError, AttributeError):
        return []
    if p.get("type") != PHYSICS:
        return []
    from .thermal_regions import handoff_03
    out = []
    times = doc.si["study"]["time"]
    melting = {}
    for region, mname in used_materials(handoff_03(doc)):
        if material_kind(doc, mname) == "phase_change":
            solidus, liquidus = melting_range(doc.si["materials"][mname]["phase_change"])
            if solidus == liquidus:
                melting.setdefault(solidus, []).append(region)
    for key, value in (p.get("prescribed_temperature") or {}).items():
        values = [float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times)
        for T, regions in sorted(melting.items()):
            if any(v == T for v in values):
                where = f"{path}.prescribed_temperature.{key}"
                out.append(Diagnostic("I-CHECKED-AT-RUN", where,
                                      f"{where}: {_plain(T)} K is the melting temperature of region(s) {regions}; "
                                      f"whether {key!r} touches them is checked against the mesh when the document "
                                      "runs (refused there if it does)"))
    sides = set(exterior_sides(doc)[0])
    flux, conv = list(p.get("inward_heat_flux") or {}), list(p.get("convection") or {})
    fixed = list(p.get("prescribed_temperature") or {})
    pairs = [(group, a, b) for group, names in (("inward_heat_flux", flux), ("convection", conv))
             for i, a in enumerate(names) for b in names[i + 1:]]
    pairs += [(group, a, b) for group, names in (("inward_heat_flux", flux), ("convection", conv))
              for a in names for b in fixed if a != b]
    for group, a, b in pairs:
        if a in sides and b in sides:
            continue
        where = f"{path}.{group}.{a}"
        out.append(Diagnostic("I-CHECKED-AT-RUN", where,
                              f"{where}: {a!r} and {b!r} may share mesh edges (a side and a selection on it); this is "
                              "checked against the mesh when the document runs (refused there if they do)"))
    return out


# ----------------------------------------------------------------------------- the solve

def engine_material(doc, mname) -> dict:
    """The material of ``solve_phase_change_heat_regions`` for a document material (SI)."""
    from .phase_change2d import melting_range
    from .thermal_conductivity_table import is_table, table_arrays
    record = doc.si["materials"][mname]
    if "phase_change" in record:
        pc = record["phase_change"]
        solidus, liquidus = melting_range(pc)
        return {"thermal_conductivity": {ph: float(pc[ph]["thermal_conductivity"]) for ph in ("solid", "liquid")},
                "volumetric_heat_capacity": {ph: float(pc[ph]["volumetric_heat_capacity"]) for ph in ("solid", "liquid")},
                "volumetric_latent_heat": float(pc["volumetric_latent_heat"]),
                "solidus_temperature": solidus, "liquidus_temperature": liquidus}
    k = record["thermal_conductivity"]
    if is_table(k):
        T, values = table_arrays(k)
        k = {"temperature": [float(v) for v in T], "value": [float(v) for v in values]}
    else:
        k = float(k)
    return {"thermal_conductivity": k, "volumetric_heat_capacity": float(record["volumetric_heat_capacity"])}


def solver_inputs(doc, mesh, region_materials) -> dict:
    """The keyword arguments of ``galerkin.phase_change.solve_phase_change_heat_regions`` for a validated region
    document on its region mesh."""
    name, p, path = _entry(doc)
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    # a node on two boundaries (a corner, a side and its selection) takes their value lists when they are equal, as
    # transient_regions does; the callables are made per node from the lists afterwards
    sampled = {}
    for key, value in (p.get("prescribed_temperature") or {}).items():
        values = [float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times)
        for node in np.asarray(mesh.boundary[key], dtype=int):
            node = int(node)
            if node in sampled and sampled[node] != values:
                _refuse(f"{path}.prescribed_temperature.{key}: node {node} already carries another temperature from an "
                        "overlapping boundary", f"{path}.prescribed_temperature.{key}")
            sampled[node] = values
    entries = {}
    prescribed = {}
    for node, values in sorted(sampled.items()):
        lookup = tuple(values)
        if lookup not in entries:
            if all(v == values[0] for v in values):
                entries[lookup] = values[0]
            else:
                table = dict(zip(map(float, times), values))

                def entry(t, table=table):
                    return table[float(t)]
                entries[lookup] = entry
        prescribed[node] = entries[lookup]
    initial = p["initial_temperature"]
    names = list(mesh.region_names)
    if isinstance(initial, dict):
        initial_temperature = {r: float(initial[r]) for r in names}
    else:
        initial_temperature = np.full(len(mesh.nodes), float(initial))
    return {"regions": {r: engine_material(doc, region_materials[r]) for r in names},
            "time": times, "initial_temperature": initial_temperature, "prescribed_temperature": prescribed,
            "heat_source_density": float(p["heat_source_density"]) if "heat_source_density" in p else None,
            "inward_heat_flux": ({k: float(v) for k, v in p["inward_heat_flux"].items()}
                                 if p.get("inward_heat_flux") else None),
            "convection": {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
                           for k, c in p["convection"].items()} if p.get("convection") else None,
            "lumped_mass": p.get("mass", "lumped") == "lumped"}


def _touching(mesh) -> list:
    """Per node, the set of region names of the triangles that hold it."""
    tri, reg = np.asarray(mesh.triangles), np.asarray(mesh.regions)
    names = list(mesh.region_names)
    touching = [set() for _ in range(len(mesh.nodes))]
    for corner in range(3):
        for node, r in zip(tri[:, corner], reg):
            touching[int(node)].add(names[int(r)])
    return touching


def wall_melting(doc, mesh, region_materials) -> None:
    """A wall held, at some study time, at the isothermal melting temperature of a region that touches its nodes is
    refused: a fixed node there has no single enthalpy. Regions the wall does not touch are not asked."""
    from .phase_change2d import _plain, melting_range
    name, p, path = _entry(doc)
    touching = _touching(mesh)
    names = list(mesh.region_names)
    times = doc.si["study"]["time"]
    for key, value in (p.get("prescribed_temperature") or {}).items():
        values = [float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times)
        regions = sorted(set().union(*(touching[int(i)] for i in np.asarray(mesh.boundary[key], dtype=int))),
                         key=names.index)
        for region in regions:
            mname = region_materials[region]
            if material_kind(doc, mname) != "phase_change":
                continue
            solidus, liquidus = melting_range(doc.si["materials"][mname]["phase_change"])
            if solidus == liquidus and any(v == solidus for v in values):
                where = f"{path}.prescribed_temperature.{key}"
                _refuse(f"{where}: {_plain(solidus)} K is the melting temperature of {mname!r} (region {region!r}, "
                        "which the boundary touches); a fixed node there has no single enthalpy. Hold it slightly "
                        "above or below", where, "E-DOMAIN")


def wall_starts(doc, mesh) -> None:
    """Amendment A2: with an initial temperature per region, a prescribed value at time[0] must agree (32 eps) with
    the start of every region touching the boundary's nodes; refused with the per-time array to write."""
    from .phase_change2d import _agree, _plain
    name, p, path = _entry(doc)
    initial = p["initial_temperature"]
    if not isinstance(initial, dict):
        return                                   # the uniform start is checked in validate_regions
    names = list(mesh.region_names)
    touching = _touching(mesh)
    times = doc.si["study"]["time"]
    for key, value in (p.get("prescribed_temperature") or {}).items():
        values = [float(v) for v in value] if isinstance(value, list) else [float(value)] * len(times)
        regions = sorted(set().union(*(touching[int(i)] for i in np.asarray(mesh.boundary[key], dtype=int))),
                         key=names.index)
        starts = {r: float(initial[r]) for r in regions}
        if all(_agree(v, values[0]) for v in starts.values()):
            continue
        where = f"{path}.prescribed_temperature.{key}"
        given = ", ".join(f"{r} {_plain(v)} K" for r, v in starts.items())
        common = set(starts.values())
        if len(common) == 1:
            start = common.pop()
            later = values[1:]
            array = [_plain(start)] + [_plain(v) for v in later]
            advice = (f'To step {key!r} at t = 0, write "{key}": {{"unit": "K", "values": [{", ".join(array)}]}} '
                      "(one value per study time)")
        else:
            advice = (f"The regions touching {key!r} start at different temperatures, so no wall value agrees with "
                      "all of them at t = 0: give those regions one initial temperature")
        _refuse(f"{where}: initial t0 mismatch (32 eps bound); no projection. {key!r} is {_plain(values[0])} K at "
                f"t = 0 and touches regions starting at {given}. {advice}", where)


#: the region helpers' names of the boundary groups, in this kind's words
_GROUP_NAMES = {"outward_flux_w_m2": "inward_heat_flux", "convection": "convection",
                "dirichlet_temperature_k": "prescribed_temperature"}


def names_on_mesh(doc, mesh) -> None:
    """Refuse, by name, boundary data on a name without mesh edges: ``outer`` (declared for every version 1 component)
    in a document without a void border, or an optional selection that selects nothing."""
    name, p, path = _entry(doc)
    for group, table in (("prescribed_temperature", mesh.boundary), ("inward_heat_flux", mesh.boundary_edges),
                         ("convection", mesh.boundary_edges)):
        for key in (p.get(group) or {}):
            if key not in table:
                _refuse(f"{path}.{group}.{key}: no mesh edge lies on {key!r} (a boundary tag without a void border, "
                        "or a selection without mesh edges)", f"{path}.{group}.{key}")


def doubled_edges(doc, mesh) -> None:
    """Refuse, by name and before the solve, two boundary entries of one group on the same mesh edges (a side and a
    selection of it would apply its flux or convection twice) and a flux or convection on edges that another name
    holds at a prescribed temperature (``thermal_regions._refuse_doubled_edges``, the region heat kinds' check)."""
    from .diagnostics import _LEADING_PATH
    from .thermal_regions import _refuse_doubled_edges
    name, p, path = _entry(doc)
    try:
        _refuse_doubled_edges(mesh, path, dict(p.get("inward_heat_flux") or {}), dict(p.get("convection") or {}),
                              dict(p.get("prescribed_temperature") or {}), lambda k: _GROUP_NAMES.get(k, k))
    except DocumentError as exc:
        found = _LEADING_PATH.match(str(exc))
        _refuse(str(exc), found.group(1) if found else path)


def build_mesh(doc):
    """``(mesh, {region: material})`` of a validated region document, with the mesher's diagnostics."""
    from .thermal_regions import build_region_mesh, component_03, handoff_03, mesh_diagnostics_03
    h = handoff_03(doc)
    mesh, region_materials, _tri = build_region_mesh(h, None)
    mesh_diagnostics_03(doc, component_03(doc)[0], h.notes)
    return mesh, dict(region_materials), h


def run_regions(doc, verbose=True):
    from galerkin.phase_change import PhaseChangeConvergenceError, solve_phase_change_heat_regions
    doc.validate()
    given, doc = doc, doc.copy()
    doc.validate()
    name, p, path = _entry(doc)
    t0 = time.perf_counter()
    mesh, region_materials, h = build_mesh(doc)
    for d in doc.diagnostics:
        if d not in given.diagnostics:
            given.diagnostics.append(d)
    names_on_mesh(doc, mesh)
    doubled_edges(doc, mesh)
    kw = solver_inputs(doc, mesh, region_materials)
    wall_melting(doc, mesh, region_materials)
    wall_starts(doc, mesh)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solved = solve_phase_change_heat_regions(mesh, **kw)
    except PhaseChangeConvergenceError as exc:
        _refuse(f"{path}: the phase-change step ending at {getattr(exc, 'time', float('nan')):.6g} s (time index "
                f"{getattr(exc, 'time_index', '?')}) did not converge: {getattr(exc, 'reason', exc)}", path, "E-DOMAIN")
    except ValueError as exc:
        text = str(exc)
        if "lumped_mass=False" in text:
            _refuse(f"{path}.mass: {text}", f"{path}.mass")
        if "disagrees with the prescribed temperature" in text:
            _refuse(f"{path}.prescribed_temperature: {text}", f"{path}.prescribed_temperature")
        _refuse(f"{path}: the phase-change solve refused the document: {text}", path)
    result = PhaseChangeRegionsRunResult(doc, mesh, solved, kw, region_materials,
                                         {"mesh": t_mesh, "solve": time.perf_counter() - t0})
    from functools import partial

    from . import phase_time_check
    from .phase_change2d import AREA_UNIT
    said = []

    def say(line):
        said.append(line)
        if verbose:
            print(line)
    result.time_step_check, notes = phase_time_check.check(
        solved=solved, inputs=kw, p=p, path=path, solve=partial(solve_phase_change_heat_regions, mesh),
        failures=(PhaseChangeConvergenceError, ValueError), cells=mesh.triangles, weights=result.melting_weights(),
        melting=result.phase_nodes(), unit=AREA_UNIT, say=say, solve_seconds=result.timings["solve"])
    warning = result.step_warning()
    found = [*([warning] if warning is not None else []), *notes]
    for w in found:
        for target in (given, doc):
            target.diagnostics.append(w)
    melted = result.region_arrays()["melted_area"][-1]
    from .thermal_regions import covered_shapes
    covered = covered_shapes(h, mesh)            # as the other region kinds report them
    printed = [doc.summary(), f"phase change on regions: {len(mesh.nodes)} nodes, {len(mesh.triangles)} triangles, "
               f"regions {list(mesh.region_names)}, {len(kw['time']) - 1} steps; melted area "
               + ", ".join(f"{r} {float(a):.6g} m^2" for r, a in zip(mesh.region_names, melted)),
               *([f"shapes fully covered by later shapes (no triangles): {covered}"] if covered else []),
               *said, *(w.message for w in found)]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class PhaseChangeRegionsRunResult:
    """The result of a region ``thermal.phase_change2d`` run: the mesh (metres), galerkin's
    ``PhaseChangeRegionsHeatResult`` (``solved``), its keyword arguments and the region materials."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solved, inputs, region_materials, timings):
        self.doc, self.mesh, self.solved, self.inputs = doc, mesh, solved, inputs
        self.region_materials, self.timings = region_materials, timings
        self.log = []
        self.time_step_check = None

    def region_arrays(self) -> dict:
        s = self.solved
        latent = np.asarray(s.latent_heat_per_depth, dtype=float)
        sensible = np.asarray(s.sensible_heat_per_depth, dtype=float)
        return {"latent_heat_per_depth": latent, "sensible_heat_per_depth": sensible,
                "stored_heat_per_depth": latent + sensible, "melted_area": np.asarray(s.melted_area, dtype=float)}

    def imbalance(self) -> np.ndarray:
        s = self.solved
        out = (np.sum(s.heat_storage_rate_per_depth, axis=1) - np.sum(np.asarray(s.generated_heat_rate_per_depth)[1:],
                                                                       axis=1)
               - np.sum(s.reaction_heat_rate_per_depth, axis=1))
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            value = getattr(s, key)
            if value is not None:
                out = out + np.sum(value, axis=1)
        return out

    def step_rate_scale(self) -> np.ndarray:
        """Per step, the largest of the summed rates and of the regions' storage rates (change of each region's
        stored heat over the step)."""
        s = self.solved
        terms = [np.sum(s.heat_storage_rate_per_depth, axis=1), np.sum(np.asarray(s.generated_heat_rate_per_depth)[1:],
                                                                       axis=1),
                 np.sum(s.reaction_heat_rate_per_depth, axis=1)]
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            if getattr(s, key) is not None:
                terms.append(np.sum(getattr(s, key), axis=1))
        # each region's storage rate too: heat moving between regions of an insulated document leaves every summed
        # rate at rounding level, so the summed rates alone are no scale for the step's balance
        stored = self.region_arrays()["stored_heat_per_depth"]
        dt = np.diff(np.asarray(s.time, dtype=float))
        terms.extend((np.diff(stored, axis=0) / dt[:, None]).T)
        scale = np.max(np.abs(np.vstack(terms)), axis=0)
        return np.where(scale > 0, scale, 1.0)

    def phase_nodes(self) -> np.ndarray:
        """The nodes of the regions that melt (inert regions have no phase to change)."""
        tri = np.asarray(self.mesh.triangles)
        reg = np.asarray(self.mesh.regions)
        out = np.zeros(len(self.mesh.nodes), dtype=bool)
        for r, rname in enumerate(self.mesh.region_names):
            if "solidus_temperature" in self.inputs["regions"][rname]:
                out[np.unique(tri[reg == r])] = True
        return out

    def melting_weights(self) -> np.ndarray:
        """Each node's share of the melting regions' area (m^2 per m of depth): a third of every melting triangle."""
        nodes, tri = np.asarray(self.mesh.nodes, dtype=float), np.asarray(self.mesh.triangles)
        reg = np.asarray(self.mesh.regions)
        melting = [r for r, rname in enumerate(self.mesh.region_names)
                   if "solidus_temperature" in self.inputs["regions"][rname]]
        tri = tri[np.isin(reg, melting)]
        a, b, c = nodes[tri[:, 0]], nodes[tri[:, 1]], nodes[tri[:, 2]]
        area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
        return np.bincount(tri.ravel(), weights=np.repeat(area / 3.0, 3), minlength=len(nodes))

    def phase_jumps(self) -> np.ndarray:
        """Per step, the share of the melting regions' nodes that went from fully solid to fully liquid, or back."""
        f = np.asarray(self.solved.liquid_fraction)[:, self.phase_nodes()]
        if f.shape[1] == 0:
            return np.zeros(f.shape[0] - 1)
        jumped = ((f[:-1] == 0.0) & (f[1:] == 1.0)) | ((f[:-1] == 1.0) & (f[1:] == 0.0))
        return jumped.sum(axis=1) / f.shape[1]

    def step_warning(self):
        from physmat.units import Diagnostic
        from .phase_change2d import PHASE_STEP_SHARE
        share = self.phase_jumps()
        over = np.flatnonzero(share > PHASE_STEP_SHARE)
        if not over.size:
            return None
        worst = int(over[np.argmax(share[over])])
        t = np.asarray(self.solved.time)
        return Diagnostic("W-PHASE-STEP", "study.time",
                          f"in the step ending at {t[worst + 1]:.6g} s, {100 * share[worst]:.3g} % of the melting "
                          f"regions' nodes went from solid to liquid (or back) within the step ({over.size} such step"
                          f"{'s' if over.size != 1 else ''} over {100 * PHASE_STEP_SHARE:g} %); the front position is "
                          "resolved by the steps, not inside them; take smaller steps")

    def arrays(self) -> dict:
        s = self.solved
        regional = self.region_arrays()
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(s.time, dtype=float),
               "temperature": np.asarray(s.temperature, dtype=float),
               "liquid_fraction": np.asarray(s.liquid_fraction, dtype=float),
               "volumetric_enthalpy": np.asarray(s.volumetric_enthalpy, dtype=float),
               "heat_flux": np.asarray(s.heat_flux, dtype=float),
               "stored_heat_per_depth": np.asarray(s.stored_heat_per_depth, dtype=float),
               "latent_heat_per_depth": regional["latent_heat_per_depth"],
               "sensible_heat_per_depth": regional["sensible_heat_per_depth"],
               "melted_area": regional["melted_area"],
               "generated_heat_rate_per_depth": np.asarray(s.generated_heat_rate_per_depth, dtype=float),
               "reaction_heat_rate_per_depth": np.asarray(s.reaction_heat_rate_per_depth, dtype=float),
               "residual_heat_rate_per_depth": np.asarray(s.residual_heat_rate_per_depth, dtype=float),
               "heat_storage_rate_per_depth": np.asarray(s.heat_storage_rate_per_depth, dtype=float)}
        for key in ("outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth"):
            if getattr(s, key) is not None:
                out[key] = np.asarray(getattr(s, key), dtype=float)
        out["heat_rate_imbalance_per_depth"] = self.imbalance()
        out["iteration_count"] = np.asarray(s.iteration_count, dtype=np.int64)
        return out

    def summary(self) -> dict:
        from . import results_common
        from .phase_change2d import (BALANCE_EQUATION, PHASE_KEYS, PHASE_STEP_SHARE, PHYSICS, REGION_FIELDS,
                                     melting_range)
        vo = results_common.value_object
        doc = self.doc
        name, p, path = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": REGION_FIELDS[k][0], "location": REGION_FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": REGION_FIELDS[k][2], "components": REGION_FIELDS[k][3]} for k, a in arrays.items()}
        regional = self.region_arrays()
        regions = {}
        for r, rname in enumerate(self.mesh.region_names):
            mname = self.region_materials[rname]
            record = doc.si["materials"][mname]
            entry = {"material": mname, "kind": "phase_change" if "phase_change" in record else "inert",
                     "latent_heat_per_depth": vo(float(regional["latent_heat_per_depth"][-1, r]), "latent_heat_per_depth"),
                     "sensible_heat_per_depth": vo(float(regional["sensible_heat_per_depth"][-1, r]),
                                                   "sensible_heat_per_depth"),
                     "melted_area": vo(float(regional["melted_area"][-1, r]), "melted_area")}
            if "phase_change" in record:
                pc = record["phase_change"]
                solidus, liquidus = melting_range(pc)
                entry["phase_change"] = {
                    "solid": {k: vo(float(pc["solid"][k]), k) for k in PHASE_KEYS},
                    "liquid": {k: vo(float(pc["liquid"][k]), k) for k in PHASE_KEYS},
                    "volumetric_latent_heat": vo(float(pc["volumetric_latent_heat"]), "volumetric_latent_heat"),
                    "solidus_temperature": vo(solidus, "solidus_temperature"),
                    "liquidus_temperature": vo(liquidus, "liquidus_temperature"), "isothermal": solidus == liquidus}
            regions[rname] = entry
        stored = arrays["stored_heat_per_depth"]
        imbalance = arrays["heat_rate_imbalance_per_depth"]
        rates = self.step_rate_scale()
        share = self.phase_jumps()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "engine": "galerkin.phase_change.solve_phase_change_heat_regions",
                  "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                           "regions": list(self.mesh.region_names)},
                  "mass": "lumped" if self.inputs["lumped_mass"] else "consistent",
                  "regions": regions, "region_definition": REGION_DEFINITION,
                  "study": {"type": "transient", "steps": int(len(self.solved.time) - 1)},
                  "final": {"stored_heat_per_depth": vo(float(stored[-1]), "stored_heat_per_depth"),
                            "minimum_temperature": vo(float(np.min(self.solved.temperature[-1])), "temperature"),
                            "maximum_temperature": vo(float(np.max(self.solved.temperature[-1])), "temperature")},
                  "energy": {"balance_equation": BALANCE_EQUATION,
                             "largest_relative_step_imbalance": float(np.max(np.abs(imbalance) / rates))
                             if imbalance.size else 0.0},
                  "phase_step": {"share_limit": PHASE_STEP_SHARE,
                                 "largest_share": float(share.max()) if share.size else 0.0,
                                 "steps_over_limit": int(np.sum(share > PHASE_STEP_SHARE))},
                  "iterations": [int(v) for v in np.asarray(self.solved.iteration_count)],
                  **({"time_step_check": self.time_step_check} if self.time_step_check is not None else {})}
        from .thermal_regions import component_03
        depth = component_03(doc)[2].get("depth")
        if depth is not None:
            result["depth"] = vo(float(depth), "depth")
            result["final"]["stored_heat"] = vo(float(stored[-1]) * float(depth), "stored_heat")
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as the rectangle form writes them."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete phase-change result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": RESULT_FORMAT, "field_layout": FIELD_LAYOUT,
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


def summary_regions(doc) -> str:
    from .phase_change2d import PHYSICS, melting_range
    from .thermal import _authored
    from .thermal_regions import handoff_03
    doc.validate()
    name, p, path = _entry(doc)
    h = handoff_03(doc)
    times = doc.si["study"]["time"]
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {PHYSICS}, melting and freezing by the enthalpy method on material regions; element "
           f"size {_authored(doc, 'mesh.element_size')}; {p.get('mass', 'lumped')} mass"]
    for region, mname in used_materials(h):
        record = doc.si["materials"][mname]
        if "phase_change" in record:
            solidus, liquidus = melting_range(record["phase_change"])
            melt = (f"melting at {solidus:.6g} K" if solidus == liquidus else
                    f"mushy from {solidus:.6g} K to {liquidus:.6g} K")
            out.append(f"  region {region}: material {mname}, phase change ({melt})")
        else:
            out.append(f"  region {region}: material {mname}, inert")
    initial = p["initial_temperature"]
    if isinstance(initial, dict):
        out.append("  initial_temperature by region: " + ", ".join(
            f"{r} {_authored(doc, f'{path}.initial_temperature.{r}')}" for r in initial))
    else:
        out.append(f"  initial_temperature {_authored(doc, f'{path}.initial_temperature')}")
    out.append(f"  {len(times)} study times from {times[0]:g} s to {times[-1]:g} s")
    for group in ("prescribed_temperature", "inward_heat_flux", "convection"):
        if p.get(group):
            out.append(f"  {group} on " + ", ".join(p[group]))
    out.append("  other exterior boundaries insulated")
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)
