# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structural studies of a CAD document (cad_document_v11.md sections 6, 9 and 10): static linear
elasticity, and the same loaded by the thermal strain of a heat solve of the run (thermo_structural).

``check`` answers the refusals of section 9 up to step 6 from the document and the PLC; ``solve`` (in
the study child of ``cad_study``) solves the heat part, if any, and the elastic part, and computes the
values, fields and surface of the record ``cad-structural-v2``. The elastic solve is simcase's public
``solve_linear_elastic3d``.
"""
import math

import numpy as np

from . import cad_heat, cad_mesh, cad_replay
from . import cad_study as study_runs

KINDS = ("structural", "thermo_structural")
STRUCTURAL = ("fixed", "displacement", "symmetry", "pressure", "force")
SUPPORTS = ("fixed", "displacement", "symmetry")
ELASTIC = ("young_modulus", "poisson_ratio")
#: section 6: a symmetry face's points share one coordinate within this fraction of the model's size
SYMMETRY_TOLERANCE = 1e-9
AXES = "xyz"
_refused = study_runs._refused
_conditions = study_runs._conditions


def _structural(doc):
    return [c for c in _conditions(doc) if c.get("kind") in STRUCTURAL]


def heat_study(doc, study):
    """``(heat study or None, refusal or None)``: the study a thermo_structural study's ``heat`` names
    (section 5), or None for the steady heat of the thermal conditions."""
    name = study.get("heat") if study["kind"] == "thermo_structural" else None
    if name is None:
        return None, None
    index = next(i for i, s in enumerate(doc["studies"]) if s is study)
    heat = study_runs.find_study(doc, name)
    if heat is None:
        return None, dict(ok=False, code="CAD_ID_UNKNOWN", path=f"/studies/{index}/heat",
                          refused=f"Study {study['id']} names no study {name} of the document.")
    if heat["kind"] not in ("transient_heat", "joule"):
        return None, dict(ok=False, code="CAD_SCHEMA", path=f"/studies/{index}/heat",
                          refused=f"Study {name} is a {heat['kind']} study; heat names a transient_heat or joule study.")
    return heat, None


def heat_view(study, heat):
    """The study whose solve gives a thermo_structural study's temperature: ``heat``, or the steady heat
    of the thermal conditions."""
    return heat if heat is not None else dict(id=study["id"], kind="steady_heat")


def reads(study, heat):
    if study["kind"] == "structural":
        return ("structural",)
    return (*study_runs.reads(heat_view(study, heat)["kind"]), "structural")


# ---- section 6 and 9, steps 2 to 6 ------------------------------------------------------------------------

def interface_refusal(doc, solid):
    faces = cad_mesh.faces_of_solid(solid)
    for c in _structural(doc):
        for face in c.get("faces", []):
            entry = faces.get(face)
            if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) == 0:
                return _refused("CAD_CONDITION_INTERFACE", f"Face {face} lies wholly in a contact between bodies; "
                                "a structural condition needs an exposed face.", face=face, condition=c.get("id"))
    return None


def symmetry_axes(doc, plc):
    """{face: (axis, offset_mm, deviation)} of each symmetry face from its PLC facets: the axis of the
    largest component of the area-weighted normal (Newell), the facets' mean coordinate along it and the
    largest distance of a facet point from it."""
    out = {}
    for c in _structural(doc):
        if c.get("kind") != "symmetry":
            continue
        for face in c.get("faces", []):
            normal, points = np.zeros(3), []
            for tag, facet in zip(plc.tags, plc.facets):
                if tag != face:
                    continue
                for loop in facet:
                    p = plc.points[list(loop)]
                    normal += 0.5 * np.cross(p, np.roll(p, -1, axis=0)).sum(axis=0)
                    points.append(p)
            if not points:
                continue
            p = np.concatenate(points)
            axis = int(np.argmax(np.abs(normal)))
            offset = float(p[:, axis].mean())
            out[face] = (axis, offset, float(np.abs(p[:, axis] - offset).max()))
    return out


def prescribed_components(c, face, unit_m, axes):
    """{component: metres} that support ``c`` prescribes on ``face``; a symmetry face its own axis
    (``axes``: {face: axis}), nothing while its axis is unknown."""
    if c["kind"] == "fixed":
        return {0: 0.0, 1: 0.0, 2: 0.0}
    if c["kind"] == "displacement":
        return {i: float(c[k]) * unit_m for i, k in enumerate(("dx", "dy", "dz")) if c.get(k) is not None}
    return {axes[face]: 0.0} if face in axes else {}


def support_conflict(doc, plc, bonded, unit_m, axes):
    """Section 6, meeting supports: two supports whose faces meet and prescribe different values for one
    component."""
    supports = [c for c in _structural(doc) if c["kind"] in SUPPORTS]
    meet = study_runs._meets(plc, bonded)
    for i, a in enumerate(supports):
        for b in supports[i + 1:]:
            for f in a.get("faces", []):
                pa = prescribed_components(a, f, unit_m, axes)
                for g in b.get("faces", []):
                    pb = prescribed_components(b, g, unit_m, axes)
                    if any(k in pb and pb[k] != v for k, v in pa.items()) and meet(f, g):
                        return _refused("CAD_CONDITION_CONFLICT", f"Faces {f} and {g} meet but their supports "
                                        "prescribe different displacements.", faces=[f, g])
    return None


def property_refusal(doc, solid, thermal):
    """CAD_MATERIAL_PROPERTY (section 4): the first body whose material lacks an elastic property, in the
    order young_modulus, poisson_ratio and, for thermo_structural, thermal_expansion."""
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    needed = (*ELASTIC, "thermal_expansion") if thermal else ELASTIC
    for b in solid["bodies"]:
        material = entries[b["id"]]["material"]
        for prop in needed:
            if materials[material].get(prop) is None:
                return _refused("CAD_MATERIAL_PROPERTY", f"Body {b['id']} needs the {prop.replace('_', ' ')} of "
                                f"material {material} for a structural solve.", body=b["id"], material=material,
                                property=prop)
    return None


def anchor_refusal(doc, solid, bonded):
    """CAD_STRUCTURE_ANCHOR reason none (section 9, step 5): a structural group without an exposed face of
    a support."""
    faces = cad_mesh.faces_of_solid(solid)
    held = set()
    for c in _structural(doc):
        if c["kind"] in SUPPORTS:
            for face in c.get("faces", []):
                entry = faces.get(face)
                if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) > 0:
                    held.add(cad_mesh.tag_bodies(face)[0])
    for group in cad_heat.thermal_groups(solid, bonded):
        if not held & set(group):
            return _refused("CAD_STRUCTURE_ANCHOR", "Support every group of bodies (fixed, displacement or "
                            "symmetry) before running.", reason="none", bodies=group)
    return None


def symmetry_refusal(doc, solid, axes):
    """CAD_CONDITION_SYMMETRY (section 6): a symmetry face that is not a plane, or whose points do not
    share one coordinate within SYMMETRY_TOLERANCE of the model's size."""
    faces = cad_mesh.faces_of_solid(solid)
    points = np.asarray(solid["plc"]["vertices_mm"], dtype=float)
    size = float(np.ptp(points, axis=0).max()) if len(points) else 0.0
    for c in _structural(doc):
        if c.get("kind") != "symmetry":
            continue
        for face in c.get("faces", []):
            entry = faces.get(face)
            if entry is not None and entry.get("surface", "plane") != "plane":
                return _refused("CAD_CONDITION_SYMMETRY", f"Symmetry face {face} is not planar.", face=face,
                                reason="not_planar")
            if face in axes and axes[face][2] > SYMMETRY_TOLERANCE * size:
                return _refused("CAD_CONDITION_SYMMETRY", f"Symmetry face {face} is not normal to x, y or z.",
                                face=face, reason="not_axis_aligned")
    return None


def check(doc, study, h_mm=None, curve_tolerance_mm=None):
    """Section 9 up to step 6 for a structural study: ``check``'s answer of ``cad_study`` with ``heat``
    (the named heat study or None), or a refusal."""
    thermal = study["kind"] == "thermo_structural"
    heat, refusal = heat_study(doc, study)
    if refusal:
        return dict(refusal=refusal)
    model = study_runs.model_for(doc, study, reads(study, heat))
    if thermal:
        # step 1: the heat solve's own checks (version 10 section 9, steps 1 to 6)
        checked = study_runs.check_study(doc, heat_view(study, heat), h_mm, curve_tolerance_mm)
        if "refusal" in checked:
            return checked
        prepared = checked["prepared"]
    else:
        refusal = study_runs.overlap_refusal(doc)
        if refusal:
            return dict(refusal=refusal)
        prepared, refusal = cad_mesh.prepare(doc, h_mm, curve_tolerance_mm, model=model)
        if refusal:
            return dict(refusal=refusal)
    solid = prepared["solid"]
    bonded = cad_heat.bonded_contacts(model, solid)
    plc = cad_mesh.Plc(solid)
    axes = symmetry_axes(model, plc)
    size = float(np.ptp(plc.points, axis=0).max()) if len(plc.points) else 0.0
    held = {f: a[0] for f, a in axes.items() if a[2] <= SYMMETRY_TOLERANCE * size}
    unit_m = cad_mesh.UNIT_MM[doc.get("unit", "mm")] / 1000.0
    for c in (lambda: interface_refusal(model, solid),
              lambda: support_conflict(model, plc, set(bonded), unit_m, held),
              lambda: cad_heat.material_refusal(model, solid),
              lambda: property_refusal(model, solid, thermal),
              lambda: anchor_refusal(model, solid, bonded),
              lambda: symmetry_refusal(model, solid, axes)):
        refusal = c()
        if refusal:
            return dict(refusal=refusal)
    return dict(prepared=prepared, model=model, study=study, bonded=bonded, heat=heat,
                axes={f: a[0] for f, a in axes.items()})


def solver_inputs(model, study, solid, bonded, heat, axes):
    """The study child's inputs: those of the heat solve (``cad_study.solver_inputs``) and the structure's
    materials, supports, loads and reference temperature, in SI units."""
    if study["kind"] == "thermo_structural":
        hv = heat_view(study, heat)
        inputs = study_runs.solver_inputs(model, hv, solid, bonded)
        inputs["heat_study"] = study_runs.plain(hv)
    else:
        inputs = study_runs.solver_inputs(model, study, solid, bonded)
    inputs.update(study=study_runs.plain(study), kind=study["kind"])
    materials = {m["id"]: m for m in model.get("materials", [])}
    entries = {e["body"]: e for e in model.get("bodies", [])}
    unit_m = cad_mesh.UNIT_MM[model.get("unit", "mm")] / 1000.0
    props = {}
    for b in solid["bodies"]:
        m = materials[entries[b["id"]]["material"]]
        props[b["id"]] = dict(E=float(m["young_modulus"]), nu=float(m["poisson_ratio"]),
                              alpha=float(m["thermal_expansion"]) if study["kind"] == "thermo_structural" else 0.0)
    axis_of = {f: a for f, a in axes.items()}
    supports, loads = [], []
    for c in _structural(model):
        if c["kind"] in SUPPORTS:
            supports.append(dict(id=c["id"], faces={f: {str(k): v for k, v in
                                                        prescribed_components(c, f, unit_m, axis_of).items()}
                                                    for f in c["faces"]}))
        elif c["kind"] == "pressure":
            loads.append(dict(id=c["id"], kind="pressure", pa=float(c["pa"]), faces=list(c["faces"])))
        else:
            loads.append(dict(id=c["id"], kind="force", force=[float(c[k]) for k in ("fx", "fy", "fz")],
                              faces=list(c["faces"])))
    inputs["structure"] = dict(bodies=props, supports=supports, loads=loads,
                               reference_kelvin=float(study["reference_kelvin"]) if "reference_kelvin" in study else None)
    return inputs


# ---- the solve (study child) ------------------------------------------------------------------------------

def _von_mises(stress):
    s = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3.0
    return np.sqrt(1.5 * np.einsum("tij,tij->t", s, s))


def _outward_normals(nodes, tri):
    n = np.cross(nodes[tri[:, 1]] - nodes[tri[:, 0]], nodes[tri[:, 2]] - nodes[tri[:, 0]])
    return 0.5 * n                                          # area-weighted, outward (faces are wound outward)


def _overlaps(mesh, u, contacts):
    """Section 10: each separated pair's largest overlap of coincident nodes after the solve, in mm."""
    out = {}
    for c in contacts:
        if c["state"] != "separated":
            continue
        tag, (a, b) = c["tag"], c["bodies"]
        ta, tb = mesh.sides.get(a, {}).get(tag), mesh.sides.get(b, {}).get(tag)
        if ta is None or tb is None or not len(ta) or not len(tb):
            out[tag] = dict(max_overlap_mm=0.0)
            continue
        normal = np.zeros((len(mesh.nodes), 3))
        np.add.at(normal, ta, np.repeat(_outward_normals(mesh.nodes, ta)[:, None], 3, axis=1))
        na = np.unique(ta)
        nb = np.unique(tb)
        position = {tuple(np.round(mesh.nodes[n] * 1e12).astype(np.int64)): n for n in nb}
        worst = 0.0
        for n in na:
            m = position.get(tuple(np.round(mesh.nodes[n] * 1e12).astype(np.int64)))
            if m is None:
                continue
            unit = normal[n] / np.linalg.norm(normal[n])
            worst = max(worst, float(-(u[m] - u[n]) @ unit))
        out[tag] = dict(max_overlap_mm=max(0.0, worst) * 1e3)
    return out


def _vertex_means(mesh, per_tet, used):
    weights = np.zeros(len(mesh.nodes))
    sums = np.zeros((len(mesh.nodes),) + per_tet.shape[1:])
    for k in range(4):
        np.add.at(weights, mesh.cells[:, k], mesh.vol)
        np.add.at(sums, mesh.cells[:, k], mesh.vol.reshape((-1,) + (1,) * (per_tet.ndim - 1)) * per_tet)
    return (sums / weights.reshape((-1,) + (1,) * (per_tet.ndim - 1)))[used]


def solve(volume_mesh, inputs, report):
    """``{solver_version, values, field, surface}`` of a structural study, or a refusal."""
    from simcase import solve_linear_elastic3d
    mesh = study_runs.Mesh(volume_mesh, inputs)
    s = inputs["structure"]
    values, temperature, load_time, version = {}, None, None, None
    if inputs["kind"] == "thermo_structural":
        report("heat")
        hv = inputs["heat_study"]
        heat_inputs = dict(inputs, study=hv, kind=hv["kind"])
        joule = None
        if "electric" in inputs:
            try:
                electric, _, values["electric"] = study_runs.solve_electric(mesh, heat_inputs)
            except ValueError as exc:
                return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                            params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
            joule = electric.joule_power_density
        try:
            temps, version, values["heat"], saved = study_runs.solve_heat(mesh, heat_inputs, joule,
                                                                          report=lambda k: report("heat", k))
        except ValueError as exc:
            return study_runs.heat_refusal(exc)
        temperature = np.asarray(temps[-1], dtype=float)
        if study_runs.transient(hv):
            load_time = float(study_runs.times_of(hv)[0][-1])
    report("structure")
    prescribed, owner = {}, {}
    for sup in s["supports"]:
        for face, components in sup["faces"].items():
            if face not in mesh.exposed:
                continue
            for node in np.unique(mesh.exposed[face]):
                for comp, value in components.items():
                    key = (int(node), int(comp))
                    if key not in prescribed:
                        prescribed[key], owner[key] = float(value), sup["id"]
    traction, loads_n = {}, {}
    for load in s["loads"]:
        tags = [f for f in load["faces"] if f in mesh.exposed]
        weighted = {f: _outward_normals(mesh.nodes, mesh.exposed[f]) for f in tags}
        if load["kind"] == "pressure":
            pa = load["pa"]
            for f in tags:
                traction[f] = (lambda p: lambda points, normals: -p * normals)(pa)
            total = -pa * sum((weighted[f].sum(axis=0) for f in tags), np.zeros(3))
        else:
            area = math.fsum(float(np.linalg.norm(weighted[f], axis=1).sum()) for f in tags)
            vector = np.array(load["force"]) / area
            for f in tags:
                traction[f] = vector
            total = vector * area
        loads_n[load["id"]] = [float(x) for x in total]
    bodies = mesh.bodies
    E = {b: s["bodies"][b]["E"] for b in bodies}
    nu = {b: s["bodies"][b]["nu"] for b in bodies}
    thermal = dict(temperature=temperature, stress_free_temperature=s["reference_kelvin"],
                   linear_expansion_coefficient={b: s["bodies"][b]["alpha"] for b in bodies}) \
        if temperature is not None else {}
    try:
        solution, version = solve_linear_elastic3d(mesh.galerkin, prescribed, E, nu, traction=traction, **thermal)
    except ValueError as exc:
        if getattr(exc, "bodies", None) is not None:
            return dict(ok=False, code="CAD_STRUCTURE_ANCHOR", refused="Supports leave a part free to move or turn.",
                        params=dict(reason="rigid", bodies=exc.bodies, free=exc.free))
        if hasattr(exc, "balance_error"):
            return dict(ok=False, code="CAD_STRUCTURE", refused="The elastic solve failed its balance check.",
                        params=dict(reason="balance", error_rel=exc.balance_error))
        return dict(ok=False, code="CAD_STRUCTURE", refused=f"The elastic solve failed: {exc}")
    u = np.asarray(solution.displacement, dtype=float)
    stress, strain = np.asarray(solution.stress, dtype=float), np.asarray(solution.strain, dtype=float)
    reaction = np.asarray(solution.reaction_force, dtype=float)
    reactions = {sup["id"]: np.zeros(3) for sup in s["supports"]}
    for (node, comp), sid in owner.items():
        reactions[sid][comp] += reaction[node, comp]
    applied = np.asarray(solution.applied_force, dtype=float)
    load_work = math.fsum(((applied + reaction) * u).ravel())
    stress_work = math.fsum(mesh.vol * np.einsum("tij,tij->t", stress, strain))
    vm = _von_mises(stress)
    principal = np.linalg.eigvalsh(stress)[:, ::-1]
    energy = 0.5 * mesh.vol * np.einsum("tij,tij->t", stress, strain)
    per_body = {}
    for i, b in enumerate(bodies):
        mine = mesh.regions == i
        nodes = np.unique(mesh.cells[mine])
        entry = dict(volume_mm3=float(mesh.vol[mine].sum()) * 1e9,
                     max_displacement_mm=float(np.linalg.norm(u[nodes], axis=1).max()) * 1e3,
                     max_von_mises_pa=float(vm[mine].max()), min_principal_pa=float(principal[mine, 2].min()),
                     max_principal_pa=float(principal[mine, 0].max()))
        if inputs["kind"] == "structural":
            entry["strain_energy_j"] = math.fsum(energy[mine])
        per_body[b] = entry
    structure = dict(reactions_n={k: [float(x) for x in v] for k, v in reactions.items()}, loads_n=loads_n,
                     force_balance_n=[math.fsum([*(r[i] for r in reactions.values()), *(l[i] for l in loads_n.values())])
                                      for i in range(3)])
    if inputs["kind"] == "thermo_structural":
        # section 10: the thermal strain's internal forces and work, which the scales of the checks add
        alpha = np.array([s["bodies"][bodies[r]]["alpha"] for r in mesh.regions])
        young = np.array([s["bodies"][bodies[r]]["E"] for r in mesh.regions])
        poisson = np.array([s["bodies"][bodies[r]]["nu"] for r in mesh.regions])
        sigma_th = young / (1.0 - 2.0 * poisson) * alpha * (temperature[mesh.cells].mean(axis=1) - s["reference_kelvin"])
        volume = np.abs(mesh.vol)
        structure.update(load_time_s=load_time,
                         thermal_force_n=math.fsum(volume * np.abs(sigma_th) *
                                                   np.linalg.norm(mesh.grads, axis=2).sum(axis=1)),
                         thermal_work_j=math.fsum(volume * np.abs(sigma_th * np.trace(strain, axis1=1, axis2=2))))
    structure.update(overlaps=_overlaps(mesh, u, inputs["heat"]["contacts"]), bodies=per_body,
                     load_work_j=load_work, stress_work_j=stress_work)
    # a Joule heat solve keeps its electric part, as a version 10 cad-joule-v1 record does
    values = structure if inputs["kind"] == "structural" else dict(**values, structure=structure)
    out = study_runs._field_and_surface(mesh, inputs, None, None if temperature is None else [temperature], None)
    pack = cad_replay._packed
    field, surface = out["field"], out["surface"]
    field.update(displacement_m=pack(u, "<f8"), von_mises_pa=pack(vm, "<f8"), principal_stress_pa=pack(principal, "<f8"))
    used = np.unique(np.concatenate([mesh.exposed[t] for t in mesh.exposed]))
    on_vm = _vertex_means(mesh, vm, used)
    on_p = _vertex_means(mesh, principal, used)
    surface.update(displacement=pack(u[used], "<f4"), von_mises=pack(on_vm, "<f4"),
                   principal_max=pack(on_p[:, 0], "<f4"), principal_min=pack(on_p[:, 2], "<f4"),
                   stress_ranges=dict(von_mises_min=float(on_vm.min()), von_mises_max=float(on_vm.max()),
                                      principal_min_min=float(on_p[:, 2].min()),
                                      principal_max_max=float(on_p[:, 0].max())))
    return dict(solver_version=version, values=values, field=field, surface=surface)
