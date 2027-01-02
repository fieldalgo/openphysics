# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Study runs of a CAD document (cad_document_v10.md sections 9 and 10): transient heat, steady electric
conduction and Joule heating on the tetrahedra of every body.

``check`` answers the refusals of section 9 up to step 6 from the document and the PLC alone;
``limit_refusal`` answers ``CAD_RESULT_LIMIT`` on the mesh; ``solve`` (run in a child process) solves
and computes the values, fields and surface; ``record`` assembles the run record. ``run`` does all of
it synchronously (the job route of ``cad_runs`` does it in steps, with progress and cancel).

The engines are reached through simcase's public API only: ``mesh3d_from_mesher``,
``solve_electric3d``, ``solve_steady_heat3d``, ``solve_transient_heat3d`` and ``heat_rates_by_name``.
"""
import base64
import copy
import json
import math
import os
import subprocess
import sys
import uuid

import numpy as np

from physmat.kernels import told_apart

from . import cad_contact_area, cad_heat, cad_mesh, cad_replay

ANALYSIS_ADAPTER_VERSION = 1
#: cad_document_v11.md section 10: structural records carry analysis_adapter 2
STRUCTURAL_ADAPTER_VERSION = 2
#: the same section: 3 where the surface has one vertex per body at a node of several bodies' exposed faces
SPLIT_SURFACE_ADAPTER_VERSION = 3
RESULTS = {"transient_heat": "cad-transient-heat-v2", "electric": "cad-electric-v2", "joule": "cad-joule-v2",
           "structural": "cad-structural-v2", "thermo_structural": "cad-structural-v2", "modes": "cad-modes-v1",
           "buckling": "cad-buckling-v1"}
THERMAL = cad_mesh.THERMAL
ELECTRIC = ("potential", "current")
STRUCTURAL = ("fixed", "displacement", "symmetry", "pressure", "force")
#: section 10: the temperature history the transient solver holds, and the record's temperature fields
SOLVE_VALUES = 20_000_000
RECORD_VALUES = 5_000_000
#: the synchronous run's time limit (the job route has its own, cad_runs.TIME_LIMIT_S)
TIME_LIMIT_S = 900
PROPERTIES = ("density", "specific_heat")
#: a transient solve's grid is solved in at most this many parts, with progress after each
CHUNKS = 10


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


def _conditions(doc):
    return [c for c in doc.get("conditions", []) if isinstance(c, dict)]


def reads(kind):
    """The condition categories a study kind reads (section 6)."""
    return {"transient_heat": ("thermal",), "electric": ("electric",), "joule": ("thermal", "electric"),
            "steady_heat": ("thermal",), "structural": ("structural",),
            "thermo_structural": ("thermal", "structural"), "modes": ("structural",), "buckling": ("structural",)}[kind]


def category(c):
    kind = c.get("kind", "fixed_temperature")
    return "mesh" if kind == "mesh_size" else "electric" if kind in ELECTRIC else \
        "structural" if kind in STRUCTURAL else "thermal"


def transient(study):
    return study["kind"] == "transient_heat" or (study["kind"] == "joule" and "time" in study)


def times_of(study):
    """The uniform grid t_k = k end_s / steps and the indices of the saved times (section 5)."""
    end, steps = float(study["time"]["end_s"]), int(study["time"]["steps"])
    every = int(study["time"].get("save_every", 1))
    saved = sorted({0, steps, *range(0, steps + 1, every)})
    return np.array([end * k / steps for k in range(steps + 1)]), saved


def model_for(doc, study, keep=None):
    """The document as the study reads it: the conditions of the categories it does not read removed
    (section 6), so that the version 6 checks on conditions see only its own. ``keep`` overrides the
    categories (a thermo_structural study reads those of its heat solve too). In an assembly every instance
    body has its effective body entry (cad_document_v13.md section 7: the part definition's default with the
    instance's fields over it), so the checks and the solve read one entry per ``<instance>:<body>``."""
    from . import cad_assembly
    keep = reads(study["kind"]) if keep is None else keep
    out = dict(doc)
    out["conditions"] = [c for c in _conditions(doc) if category(c) in keep or category(c) == "mesh"]
    if cad_assembly.is_assembly(doc):
        out["bodies"] = cad_assembly.effective_bodies(doc)
    return out


# ---- section 9, steps 1 to 6 ----------------------------------------------------------------------------

def find_study(doc, study_id):
    for s in doc.get("studies", []) if isinstance(doc, dict) else []:
        if isinstance(s, dict) and s.get("id") == study_id:
            return s
    return None


def current_refusal(doc):
    """A `current` electrode, which stage 6a does not solve (the coordinator's decision of 2026-12-13;
    version 10 section 9's superposition is an open item): CAD_SCHEMA at the condition."""
    for i, c in enumerate(doc.get("conditions", [])):
        if isinstance(c, dict) and c.get("kind") == "current":
            return dict(ok=False, code="CAD_SCHEMA", path=f"/conditions/{i}",
                        refused="Current electrodes are not solved in this version; use a potential.")
    return None


def overlap_refusal(doc):
    """CAD_CONDITION_OVERLAP (section 6): a face in two conditions of one category (thermal, electric,
    mesh_size); a face may carry one of each."""
    seen = {}
    for c in _conditions(doc):
        for face in c.get("faces", []) if isinstance(c.get("faces"), list) else []:
            key = (category(c), face)
            if key in seen:
                return _refused("CAD_CONDITION_OVERLAP", f"Face {face} is in conditions {seen[key]} and {c.get('id')}.",
                                face=face, condition=c.get("id"), kind=c.get("kind", "fixed_temperature"))
            seen[key] = c.get("id")
    return None


def electric_unresolved(doc):
    for c in _conditions(doc):
        if category(c) == "electric" and isinstance(c.get("unresolved"), list) and c["unresolved"]:
            item = c["unresolved"][0]
            face = item.get("face") if isinstance(item, dict) else None
            return dict(ok=False, code="CAD_UNRESOLVED", condition=c.get("id"), face=face,
                        refused=f"Condition {c.get('id')} has an unresolved face {face}; "
                                "resolve or delete it before meshing or solving.")
    return None


def electric_interface_refusal(doc, solid):
    faces = cad_mesh.faces_of_solid(solid)
    for c in _conditions(doc):
        if category(c) != "electric":
            continue
        for face in c.get("faces", []):
            entry = faces.get(face)
            if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) == 0:
                return _refused("CAD_CONDITION_INTERFACE", f"Face {face} lies wholly in a contact between bodies; "
                                "an electric condition needs an exposed face.", face=face, condition=c.get("id"))
    return None


def _meets(plc, bonded):
    """meet(f, g): whether faces f and g share a PLC vertex that stays one node after the node split."""
    vertices = {}
    for tag, facet in zip(plc.tags, plc.facets):
        vertices.setdefault(tag, set()).update(v for loop in facet for v in loop)
    joined = {}
    for tag, facet in zip(plc.tags, plc.facets):
        if tag in bonded:
            a, b = cad_mesh.tag_bodies(tag)
            for v in {v for loop in facet for v in loop}:
                groups = joined.setdefault(v, {})
                merged = groups.get(a, {a}) | groups.get(b, {b})
                for body in merged:
                    groups[body] = merged

    def meet(f, g):
        bf, bg = cad_mesh.tag_bodies(f)[0], cad_mesh.tag_bodies(g)[0]
        return any(bf == bg or bg in joined.get(v, {}).get(bf, {bf})
                   for v in vertices.get(f, set()) & vertices.get(g, set()))
    return meet


def electrode_conflict(doc, plc, bonded):
    """Section 6: two electric conditions whose exposed parts meet, whatever their values."""
    electrodes = [c for c in _conditions(doc) if category(c) == "electric"]
    meet = _meets(plc, bonded)
    for i, a in enumerate(electrodes):
        for b in electrodes[i + 1:]:
            for f in a.get("faces", []):
                for g in b.get("faces", []):
                    if meet(f, g):
                        return _refused("CAD_CONDITION_CONFLICT", f"Faces {f} and {g} meet but belong to different "
                                        "electric conditions.", faces=[f, g])
    return None


def property_refusal(doc, solid):
    """CAD_MATERIAL_PROPERTY: the first body whose material lacks density, then specific heat."""
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    for b in solid["bodies"]:
        material = entries[b["id"]]["material"]
        for prop in PROPERTIES:
            if materials[material].get(prop) is None:
                return _refused("CAD_MATERIAL_PROPERTY", f"Body {b['id']} needs the {prop.replace('_', ' ')} of "
                                f"material {material} for a transient solve.", body=b["id"], material=material,
                                property=prop)
    return None


def _number_or_table(value):
    """A material property as the solve child takes it: a float, or a temperature table
    ``{"kelvin": [...], "values": [...]}`` of floats (cad_document_v14.md section 4)."""
    if isinstance(value, dict):
        return dict(kelvin=[float(k) for k in value["kelvin"]], values=[float(v) for v in value["values"]])
    return float(value)


def is_table(value):
    return isinstance(value, dict)


def conductivity_of(doc, solid):
    """{body: sigma or None}: a body conducts when its material has an electrical conductivity, a number or
    (version 14) a temperature table."""
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", []) if e.get("material")}
    out = {}
    for b in solid["bodies"]:
        m = materials.get(entries[b["id"]]["material"]) if b["id"] in entries else None
        sigma = None if m is None else m.get("electrical_conductivity")
        out[b["id"]] = None if sigma is None else _number_or_table(sigma)
    return out


def table_refusal(doc, solid, study, properties):
    """CAD_MATERIAL_RANGE ``no_temperature`` (cad_document_v14.md section 4): the first body, in the model's
    order, whose material gives one of ``properties`` as a table in a study that solves no temperature."""
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", []) if e.get("material")}
    for b in solid["bodies"]:
        material = entries[b["id"]]["material"] if b["id"] in entries else None
        for prop in properties:
            if material is not None and is_table(materials[material].get(prop)):
                return _refused("CAD_MATERIAL_RANGE", f"Material {material} gives {prop.replace('_', ' ')} as a "
                                f"table of temperatures, but study {study['id']} solves no temperature to read it at.",
                                reason="no_temperature", material=material, property=prop, study=study["id"])
    return None


def electric_groups(solid, bonded, sigma):
    """The conducting bodies joined by bonded contact areas between conducting bodies."""
    conducting = [b["id"] for b in solid["bodies"] if sigma[b["id"]] is not None]
    group = {b: {b} for b in conducting}
    for c in solid.get("contacts", []):
        a, b = c["bodies"]
        if c["tag"] in bonded and a in group and b in group:
            merged = group[a] | group[b]
            for x in merged:
                group[x] = merged
    out, seen = [], set()
    for b in conducting:
        if b not in seen:
            seen |= group[b]
            out.append([x for x in conducting if x in group[b]])
    return out


def electric_refusal(doc, solid, bonded):
    """CAD_ELECTRIC (section 9, step 5): no_conductor, insulator, anchor; and a `current` electrode,
    which this implementation does not solve yet (stage 6a: potential electrodes only)."""
    sigma = conductivity_of(doc, solid)
    if not any(v is not None for v in sigma.values()):
        return _refused("CAD_ELECTRIC", "No body conducts electricity: give a material an electrical conductivity.",
                        reason="no_conductor")
    for c in _conditions(doc):
        if category(c) != "electric":
            continue
        for face in c.get("faces", []):
            if sigma.get(cad_mesh.tag_bodies(face)[0]) is None:
                return _refused("CAD_ELECTRIC", f"Face {face} has an electric condition but its body does not conduct.",
                                reason="insulator", face=face)
    faces = cad_mesh.faces_of_solid(solid)
    anchored = set()
    for c in _conditions(doc):
        if c.get("kind") == "potential":
            for face in c.get("faces", []):
                entry = faces.get(face)
                if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) > 0:
                    anchored.add(cad_mesh.tag_bodies(face)[0])
    for group in electric_groups(solid, bonded, sigma):
        if not anchored & set(group):
            return _refused("CAD_ELECTRIC", "Assign a potential to a face of every group of conducting bodies.",
                            reason="anchor", bodies=group)
    return None


def check(doc, study_id, h_mm=None, curve_tolerance_mm=None):
    """Section 9 up to step 6: ``(prepared, model, study, bonded, meshes)`` or a refusal (``refusal`` key); a
    structural study's answer (cad_document_v11.md section 9) also has ``heat`` and ``axes``.

    ``meshes`` (cad_document_v15.md sections 5 and 8) lists the run's meshes in the order of its parts,
    ``{"parts", "settings", "prepared"}``, one per distinct resolved settings; ``prepared`` is that of the
    study's own part (its checks are made on it), and each other mesh is prepared after them. A run whose
    parts all resolve to the run's settings has one mesh, version 14's."""
    from . import cad_parts
    study = find_study(doc, study_id)
    if study is None:
        return dict(refusal=dict(ok=False, code="CAD_ID_UNKNOWN", path="/study",
                                 refused=f"The document has no study {study_id}."))
    try:
        parts, refusal = cad_parts.resolved(doc, study, h_mm, curve_tolerance_mm)
    except (AttributeError, KeyError, TypeError, ValueError):
        reply = cad_replay.replay(doc)           # the worker's reader names what is wrong with the study
        if reply.get("ok"):
            raise
        return dict(refusal=reply)
    if refusal and refusal["code"] != "CAD_MESH_SIZE":
        return dict(refusal=refusal)
    if "bodies" in study and study["kind"] not in BODIES_BUILT:
        return dict(refusal=bodies_refusal(study))
    if parts is None:            # the run's own settings: refused where version 14 refuses them
        meshes, settings = None, dict(h_mm=h_mm, curve_tolerance_mm=curve_tolerance_mm)
    else:
        meshes = cad_parts.meshes_of(parts)
        if "bodies" in study and len(meshes) > 1:
            return dict(refusal=bodies_refusal(study, several=True))  # v16 section 18 on several meshes: not built
        own = cad_parts.own_part(study)
        primary = next(m for m in meshes if own in m["parts"])
        settings = dict(h_mm=primary["settings"]["h_mm"],
                        curve_tolerance_mm=primary["settings"].get("curve_tolerance_mm"))
    if study["kind"] in STRUCTURAL_KINDS:
        from . import cad_structure
        checked = cad_structure.check(doc, study, settings["h_mm"], settings["curve_tolerance_mm"],
                                      several_meshes=meshes is not None and len(meshes) > 1)
    else:
        checked = check_study(doc, study, settings["h_mm"], settings["curve_tolerance_mm"])
    if "refusal" in checked or meshes is None:
        return checked
    for m in meshes:
        if m is primary:
            m["prepared"] = checked["prepared"]
            continue
        m["prepared"], refusal = cad_mesh.prepare(doc, m["settings"]["h_mm"], m["settings"].get("curve_tolerance_mm"),
                                                  model=checked["model"])
        if refusal:
            return dict(refusal=refusal)
    checked["meshes"] = meshes
    return checked


#: cad_document_v17.md sections 3 and 17.3: a modes or buckling study is checked, meshed and listed as a structural one
STRUCTURAL_KINDS = ("structural", "thermo_structural", "modes", "buckling")


#: the study kinds whose solve on listed bodies is built in full (cad_document_v16.md section 18: the solve, the
#: refusals, the record, the reuse key and the estimate); a study of another kind that lists its bodies is refused
BODIES_BUILT = frozenset(STRUCTURAL_KINDS)


def bodies_refusal(study, several=False):
    """CAD_STUDY_BODIES ``not_built`` (cad_document_v16.md section 18): a study that lists its bodies and that the
    server does not solve on them, refused rather than solved on the whole model as if the key were absent: one meshed
    on several meshes (``several``, version 15 section 8), or a kind outside BODIES_BUILT. The words for several meshes
    are Studio's (workspace-cad-ko.mjs)."""
    head = f"Study {study['id']} lists the bodies of its elastic solve"
    words = (head + " and is meshed on several meshes (its heat or electric mesh differs from its own); solving on "
             "some of the bodies with several meshes is not built yet. Give the study one mesh, or remove the list "
             "to solve every body." if several else
             head + "; solving on some of the bodies is not built yet. Remove the list to solve every body.")
    return dict(ok=False, code="CAD_STUDY_BODIES", refused=words, params=dict(reason="not_built", study=study["id"]))


def check_study(doc, study, h_mm=None, curve_tolerance_mm=None, edge_points=False, contact_pairs=False):
    """``check`` for a heat or electric study, or ``{"kind": "steady_heat"}`` (the steady heat of the
    thermal conditions, which a thermo_structural study without ``heat`` solves)."""
    kind = study["kind"]
    model = model_for(doc, study)
    refusal = current_refusal(doc) if "electric" in reads(kind) else None
    refusal = refusal or overlap_refusal(doc)
    if not refusal and "electric" in reads(kind):
        refusal = electric_unresolved(doc)
    if refusal:
        return dict(refusal=refusal)
    # step 1: CAD_UNRESOLVED (thermal), CAD_MESH_UNSUPPORTED and the worker's refusals, CAD_CONDITION_INTERFACE
    thermal_view = dict(model, version=9)            # cad_heat's checks read versions 4 to 9
    blocked = cad_heat.unresolved_refusal(thermal_view) if "thermal" in reads(kind) else None
    if blocked:
        return dict(refusal=blocked)
    prepared, refusal = cad_mesh.prepare(doc, h_mm, curve_tolerance_mm, model=model, edge_points=edge_points,
                                         **(dict(contact_pairs=True) if contact_pairs else {}))
    if refusal:
        return dict(refusal=refusal)
    solid = prepared["solid"]
    if "electric" in reads(kind):
        refusal = electric_interface_refusal(doc, solid)
        if refusal:
            return dict(refusal=refusal)
    bonded = cad_heat.bonded_contacts(model, solid)
    plc = cad_mesh.Plc(solid)
    checks = []
    if "thermal" in reads(kind):
        checks.append(lambda: cad_heat.conflict_refusal(model, plc, set(bonded)))
    if "electric" in reads(kind):
        checks.append(lambda: electrode_conflict(model, plc, set(bonded)))
    if kind in ("transient_heat", "joule", "steady_heat"):
        checks.append(lambda: cad_heat.material_refusal(model, solid))
    if transient(study):
        checks.append(lambda: property_refusal(model, solid))
    if "electric" in reads(kind):
        checks.append(lambda: electric_refusal(model, solid, bonded))
    if kind == "electric":
        checks.append(lambda: table_refusal(model, solid, study, ("electrical_conductivity",)))
    if kind == "steady_heat" or (kind == "joule" and not transient(study)):
        checks.append(lambda: cad_heat.anchor_refusal(model, solid, bonded))
    for c in checks:
        refusal = c()
        if refusal:
            return dict(refusal=refusal)
    return dict(prepared=prepared, model=model, study=study, bonded=bonded)


def timed(checked):
    """The study whose time grid a run steps through: a thermo_structural study's named heat study."""
    return checked.get("heat") or checked["study"]


def listed_of_kind(checked):
    """``listed_of`` for a structural study, else None."""
    return listed_of(checked) if checked["study"]["kind"] in STRUCTURAL_KINDS else None


def listed_of(checked):
    """The bodies a checked structural study lists (cad_document_v16.md section 18), or None: without the key, or
    with a list of every body, which solves as without it."""
    listed = checked["study"].get("bodies")
    if listed is None or set(listed) >= {b["id"] for b in checked["prepared"]["solid"]["bodies"]}:
        return None
    return list(listed)


def solve_profile(checked):
    """``(kinds, steps)`` of a checked study run for the memory model (cad_limits)."""
    from . import cad_limits
    study, heat = checked["study"], checked.get("heat")
    return cad_limits.solve_kinds(study, heat), cad_limits.steps_of(study, heat)


def solves_contact(checked):
    """Whether a checked run's structure solves pairs in contact (cad_document_v17.md section 11.5): a structural
    study with a contact pair whose two bodies it solves."""
    study = checked.get("study")
    if not study or study.get("kind") != "structural":
        return False
    from .cad_structure import contact_pairs, listed_solid
    return bool(contact_pairs(checked["model"], listed_solid(checked["prepared"]["solid"], study.get("bodies"))))


def contact_line(checked):
    """The contact argument of ``cad_limits.time_s`` for a checked run (cad_document_v17.md section 11.10): False
    without a pair in contact, "held" where a group of bodies in one is held in some direction by the contact alone
    (``cad_structure.held_by_contact``), else True."""
    if not solves_contact(checked):
        return False
    from .cad_structure import contact_pairs, held_by_contact, listed_solid
    elastic = listed_solid(checked["prepared"]["solid"], checked["study"].get("bodies"))
    return "held" if held_by_contact(checked["model"], elastic, checked["bonded"],
                                     contact_pairs(checked["model"], elastic)) else True


def solves_once(checked):
    """Whether a checked study run solves each of its parts once, on one mesh: the runs whose expected time, and a first-order
    structure's memory, are taken with a factor of 1.2 (``cad_limits.TIME_FACTOR``, ``FIRST_ORDER_MEMORY_FACTOR``). A coupled
    loop repeats them, and a run on several meshes holds them at once."""
    return len(checked.get("meshes") or ()) <= 1 and coupled_iterations(checked) is None


def memory_refusal(checked, built, nodes, split=None):
    """CAD_RESULT_LIMIT ``memory`` from the mesh (cad_document_v12.md section 8), or None; at element_order 2
    ``unknowns`` first, from the edges of ``split`` (the split mesh, cad_document_v16.md section 15.6)."""
    from . import cad_limits
    kinds, steps = solve_profile(checked)
    listed = listed_of(checked)
    if listed is not None and split is not None:
        # cad_document_v16.md section 18.5, as on several meshes: the heat on the whole mesh, the elastic solve on
        # the listed bodies' tetrahedra and nodes
        heat, structure = cad_mesh.split_kinds(kinds)
        index = [split["bodies"].index(b) for b in listed]
        cells = split["tetrahedra"][np.isin(split["regions"], index)]
        mine = int(len(np.unique(cells)))
        edges = cad_mesh.edge_count(cells) if cad_limits.second_order(structure) else None
        return (cad_limits.after_meshing_refusal(heat, built["stats"]["tetrahedra"], nodes, steps) if heat else None) \
            or cad_limits.after_meshing_refusal(structure, len(cells), mine, steps, edges)
    edges = cad_mesh.edge_count(split["tetrahedra"]) if split is not None and cad_limits.second_order(kinds) else None
    return cad_limits.after_meshing_refusal(kinds, built["stats"]["tetrahedra"], nodes, steps, edges)


def estimate(doc, study=None, h_mm=None, curve_tolerance_mm=None, element_order=cad_heat.ABSENT):
    """``POST /api/model3d/cad/estimate`` (cad_document_v12.md section 8): the calibrated estimate before
    meshing, ``{ok, tetrahedra, nodes, memory_mb, memory_advice_mb, time_s, limits}``, or the refusal the run would give
    before meshing. A sweep gives one entry per point in ``points`` (an estimate or that point's
    refusal) and ``time_s`` the sum over the points that are not refused. When the typical time is over the
    limit, ``warning`` (``time_warning``) follows ``limits``; it never stops the run (v14 section 9)."""
    from . import cad_sweep
    refusal = cad_heat.element_order_refusal(element_order)
    if refusal:
        return refusal
    order = 2 if element_order == 2 else 1
    entry = find_study(doc, study) if study is not None and isinstance(doc, dict) else None
    if element_order is not cad_heat.ABSENT and study is not None and \
            (entry is None or entry.get("kind") != "sweep" or entry.get("study") is not None):
        return dict(ok=False, code="CAD_SCHEMA", path="/element_order",
                    refused="element_order is a setting of the steady heat run; a study gives its own.")
    if entry is not None and entry.get("kind") == "sweep":
        try:
            docs = [cad_sweep.sweep_point(doc, entry, k) for k in range(len(entry["values"]))]
        except (StopIteration, KeyError, TypeError, ValueError, AttributeError):
            return cad_replay.replay(doc)        # the worker's reader names what is wrong with the sweep
        own = f"/studies/{doc['studies'].index(entry)}"
        points = []
        for d in docs:
            point = _estimate_one(d, entry.get("study"), h_mm, curve_tolerance_mm, order)
            if not point["ok"] and (point.get("path") == own or str(point.get("path", "")).startswith(own + "/")):
                return point                     # the sweep itself is refused, not one of its points
            points.append(point)
        out = dict(ok=True, points=points, time_s=_tenths(sum(p["time_s"] for p in points if p["ok"])))
        if any(p["ok"] and "coupling" in p for p in points):
            # section 9: beside the sweep's time_s, the sum of each point's worst case (its time_s when it solves once)
            out["time_worst_s"] = _tenths(sum(p["coupling"]["time_worst_s"] if "coupling" in p else p["time_s"]
                                              for p in points if p["ok"]))
        # the points' own limit of tetrahedra: every point solves the same kinds
        tetrahedra = next((p["limits"]["tetrahedra"] for p in points if p["ok"]), _limits()["tetrahedra"])
        out["limits"] = dict(_limits(), tetrahedra=tetrahedra)
        return _with_time_warning(out, entry["values"])
    return _with_time_warning(_estimate_one(doc, study, h_mm, curve_tolerance_mm, order))


#: the sizes one request of ``estimate_sizes`` compares: Studio's size button asks two
SIZES_PER_REQUEST = (2, 4)


def estimate_sizes(doc, study=None, h_list=None, curve_tolerance_mm=None):
    """``POST /api/model3d/cad/estimate-sizes``: ``estimate`` at each size of ``h_list`` (2 to 4 sizes in mm),
    ``{ok, sizes: [{h_mm, ...the estimate or its refusal}]}`` in the list's order. The worker replays the document
    once for every size (``cad_replay.replay`` with ``h_list``), which fills its import cache, so each estimate
    after it reads the document again from that cache instead of replaying it: two sizes of NIST FTC-11 take
    about 6 s together, against about 11 s asked one at a time. A list of another length or holding anything but
    a positive number is refused with ``CAD_SCHEMA`` at ``/h_list``; a refusal of the whole replay (the worker
    busy, missing or stopped) stands for every size."""
    low, high = SIZES_PER_REQUEST
    if isinstance(h_list, list):
        # the request reader gives a number written with a decimal point as Decimal: taken as its float, as the
        # other CAD routes take h_mm (cad_mesh.run_settings); one beyond a float's range is not finite and refused
        from decimal import Decimal
        h_list = [float(h) if isinstance(h, Decimal) and h.is_finite() else h for h in h_list]
    if not (isinstance(h_list, list) and low <= len(h_list) <= high
            and all(isinstance(h, (int, float)) and not isinstance(h, bool) and math.isfinite(h) and h > 0
                    for h in h_list)):
        return dict(ok=False, code="CAD_SCHEMA", path="/h_list",
                    refused=f"h_list is {low} to {high} positive sizes in mm.")
    if isinstance(doc, dict):
        warmed = cad_replay.replay(doc, for_mesh=True, h_list=list(h_list), curve_tolerance_mm=curve_tolerance_mm)
        whole = {(r.get("code"), r.get("refused")) for r in warmed if not r.get("ok")}
        if len(whole) == 1 and all(not r.get("ok") for r in warmed) and next(iter(whole))[0] in (
                "CAD_WORKER", "CAD_CANCELLED", "CAD_BUSY"):
            return warmed[0]
    return dict(ok=True, sizes=[dict(h_mm=h, **estimate(doc, study, h, curve_tolerance_mm)) for h in h_list])


def time_warning(out, values=None):
    """The time warning of an estimate (cad_document_v14.md section 9, "Time warning"), or None: ``{key
    "time_over_limit", params {time_s, limit_s}}`` when the typical time is over the study time limit, a run's
    ``time_s`` or, for a sweep, any point's (the sweep's sum has no limit). ``params`` adds ``iterations``, the
    typical count, for a coupled study (a sweep: the largest of its points over the limit) and, for a sweep,
    ``points``, the sweep values of the points over the limit; ``time_s`` is then the largest of theirs.
    A worst-case time over the limit gives none; nothing is refused for its time."""
    if not out.get("ok"):
        return None
    limit = out["limits"]["time_s"]
    if "points" in out:
        over = [(k, p) for k, p in enumerate(out["points"]) if p.get("ok") and p["time_s"] > limit]
        if not over:
            return None
        params = dict(time_s=max(p["time_s"] for _, p in over), limit_s=limit)
        counts = [p["coupling"]["iterations"] for _, p in over if "coupling" in p]
        if counts:
            params["iterations"] = max(counts)
        params["points"] = [values[k] for k, _ in over]
    else:
        if not out["time_s"] > limit:
            return None
        params = dict(time_s=out["time_s"], limit_s=limit)
        if "coupling" in out:
            params["iterations"] = out["coupling"]["iterations"]
    return dict(key="time_over_limit", params=params)


def _with_time_warning(out, values=None):
    warning = time_warning(out, values)
    if warning is not None:
        out["warning"] = warning             # after limits: an estimate under the limit keeps its keys
    return out


def _tenths(x):
    return math.ceil(x * 10 - 1e-9) / 10


def _limits(kinds=None):
    """The limits an estimate is compared with; ``tetrahedra`` the mesh's for a run of the solves ``kinds``
    (cad_document_v16.md section 24)."""
    from . import cad_limits
    return dict(tetrahedra=cad_mesh.element_limits(kinds)[1], memory_mb=cad_limits.limit_mb(),
                time_s=TIME_LIMIT_S)


def _estimate_one(doc, study_id, h_mm, curve_tolerance_mm, element_order=1):
    from . import cad_limits
    if not isinstance(doc, dict):            # the worker's reader names what is wrong with it
        return cad_replay.replay(doc)
    if study_id is None:                     # the steady heat run: the heat route's checks
        checked = cad_heat.check(doc, h_mm, curve_tolerance_mm=curve_tolerance_mm)
        kinds, steps, once = cad_limits.solve_kinds(None, element_order=element_order), 0, True
    else:
        checked = check(doc, study_id, h_mm, curve_tolerance_mm)
        if "refusal" not in checked:
            (kinds, steps), once = solve_profile(checked), solves_once(checked)
    if "refusal" in checked:
        return checked["refusal"]
    if len(checked.get("meshes") or ()) > 1:
        return _estimate_meshes(checked, kinds, steps)
    if study_id is not None and checked["study"]["kind"] in STRUCTURAL_KINDS and listed_of(checked) is not None:
        return _estimate_listed(checked, kinds, steps)
    expected, refusal = cad_mesh.limits_before_meshing(dict(checked["prepared"], doc=checked["model"]),
                                                       (kinds, steps, once))
    if refusal:
        return refusal
    tetrahedra, nodes = cad_limits.before_meshing(expected)
    solve_s = cad_limits.expected_time_s(kinds, expected, steps, once, contact=contact_line(checked))
    counts, loop, kept_loop = coupled_iterations(checked) if study_id is not None else None, None, False
    # memory_advice_mb (v14 section 9): advice beside the version 12 memory_mb, which alone refuses
    # cad_document_v16.md section 21.2: the count the figures scale (rounded up) and the factor, after the figures
    memory = cad_limits.expected_memory_mb(kinds, tetrahedra, nodes, steps, once)
    if counts is not None:
        prepared = dict(checked["prepared"], doc=checked["model"])
        loop = _loop(checked, kinds, expected, expected, lambda: cad_mesh.counted_volume(prepared))
    if loop is not None:
        advice, paths = _loop_memory(checked, loop, memory)
    else:
        how = dict(coupled=counts is not None, kept=kept_profile(checked), once=once)
        advice = cad_limits.advice_mb(kinds, tetrahedra, nodes, steps, **how)
        paths = cad_limits.advice_paths_mb(kinds, tetrahedra, nodes, steps, **how)
    out = dict(ok=True, tetrahedra=math.ceil(tetrahedra), nodes=math.ceil(nodes), memory_mb=math.ceil(memory),
               memory_advice_mb=math.ceil(advice))
    # the advice on each path of a structure whose path only the mesh decides: iterated, and factored
    _put_paths(out, paths)
    if counts is None:
        if kinds[0] in cad_limits.MODES_TIME_BEYOND:
            solve_s = cad_limits.modes_time_s(kinds[0], expected, cad_mesh.counted_volume(dict(checked["prepared"], doc=checked["model"])))
        out["time_s"] = _tenths(solve_s)
    else:
        typical, worst = counts
        intervals = kept_intervals(checked)
        time_of, kept_loop = _loop_time(loop, kinds, steps, expected, expected,
                                        lambda n: _coupled_time(solve_s, n, intervals, tetrahedra, nodes))
        out["time_s"] = _tenths(time_of(typical))
        out["coupling"] = dict(iterations=typical, iterations_worst=worst, time_worst_s=_tenths(time_of(worst)))
    out.update(counted=math.ceil(expected), **_margins(kinds, once, loop=kept_loop))
    if kinds == ["heat_run_order2"]:
        # cad_document_v16.md section 28.5: the steady heat run at order 2, its edge nodes from above as section 15.6
        # counts them; the heat has no limit of unknowns of its own (section 15.6)
        unknowns = cad_limits.unknowns_before_meshing(expected)
        out.update(element_order=2, quadratic_nodes=max(0, math.ceil(unknowns / 3 - nodes)))
        out["limits"] = _limits(kinds)
        return out
    if cad_limits.second_order(kinds):
        # cad_document_v16.md section 15.6: the order 2 counts, and the unknowns' limit beside the others
        unknowns = cad_limits.unknowns_before_meshing(expected)
        out.update(element_order=2, quadratic_nodes=max(0, math.ceil(unknowns / 3 - nodes)), unknowns=math.ceil(unknowns))
        out["limits"] = dict(_limits(kinds), unknowns=cad_limits.MAXIMUM_UNKNOWNS_P2)
        return out
    out["limits"] = _limits(kinds)
    return out


def _loop(checked, kinds, heat, structure, volume):
    """A coupled run whose loop keeps both factorizations wherever the elastic one fits (cad_document_v16.md section
    21.2), else None: a thermo-elastic one at order 1 on one mesh, without a table of E or alpha and without an electric
    solve in it. ``heat`` and ``structure`` are the counts before meshing of the two solves, ``volume()`` the volume
    term of the structure's; its values are ``TIME_FACTOR`` times those counts, the volume's share of the
    structure's, the intervals and whether the elastic factorization is expected to fit."""
    from . import cad_limits
    intervals = kept_intervals(checked)
    if intervals is None or kinds != ["transient_heat", "structural"]:
        return None
    if any(is_table(b["alpha"]) for b in inputs_of(checked)["structure"]["bodies"].values()):
        return None                 # the heat's capacity follows the temperature: factored anew at every solve
    solved, share = cad_limits.TIME_FACTOR * structure, min(1.0, volume() / structure)
    return dict(heat=cad_limits.TIME_FACTOR * heat, structure=solved, volume_share=share, intervals=intervals,
                fits=cad_limits.loop_factor_fits(solved, share))


def _loop_memory(checked, loop, memory):
    """``(advice, paths)`` in MB of a ``_loop`` beside its ``memory_mb`` ``memory``: where the factorization is expected
    to fit, the larger of ``memory`` and what the loop holds with it, and no paths; else the iteration's own figure and
    the memory limit, up to which it may still factor."""
    from . import cad_limits
    iterating, kept = cad_limits.loop_mb(loop["heat"], loop["structure"], loop["volume_share"], *kept_profile(checked))
    if loop["fits"]:
        return max(memory, kept), None
    limit = cad_limits.limit_mb()
    return max(memory, iterating, limit), (iterating, limit)


def _loop_time(loop, kinds, steps, heat, structure, repeated):
    """``(time, kept)``: the time in s of a coupled run by its iterations per interval, as a function, and whether it is
    that of a ``loop`` (``_loop``) that keeps both factorizations. A run without one has ``repeated``, version 14's rule;
    one whose elastic factorization is not expected to fit has the larger of the two."""
    from . import cad_limits
    if loop is None:
        return repeated, False
    once = (cad_limits.expected_time_s(["transient_heat"], heat, steps, True)
            + cad_limits.expected_time_s(["structural"], structure, 0, True) - cad_limits.TIME_BASE_S)

    def kept(iterations):
        return once + cad_limits.loop_s(loop["heat"], loop["structure"], iterations * loop["intervals"])

    if loop["fits"]:
        return kept, True
    return (lambda iterations: max(kept(iterations), repeated(iterations))), False


def _margins(kinds, once, loop=False):
    """The factors an estimate's figures are its count times (cad_document_v16.md section 21.2): ``margin`` of the tetrahedra and
    nodes, and of the others too but for ``time_margin`` and ``memory_margin``, given where they differ."""
    from . import cad_limits
    return dict(margin=cad_limits.ESTIMATE_FACTOR, **(dict(time_margin=cad_limits.TIME_FACTOR) if once or loop else {}),
                **(dict(memory_margin=cad_limits.FIRST_ORDER_MEMORY_FACTOR) if once and "structural" in kinds else {}),
                **(dict(memory_margin=cad_limits.HEAT_RUN_ORDER2_MEMORY_FACTOR) if once and kinds == ["heat_run_order2"] else {}))


def _estimate_listed(checked, kinds, steps):
    """The estimate of a study that lists its bodies (cad_document_v16.md section 18.5), as on several meshes: the
    element limit and ``tetrahedra``, ``nodes`` on the whole model, whose mesh it is; the heat's memory and time on
    the whole model, the elastic solve's on the listed bodies' share; ``memory_mb`` the larger of the two parts',
    ``memory_advice_mb`` over both (``cad_limits.advice_meshes``). Order 2's counts are the listed bodies'."""
    from . import cad_limits
    prepared = dict(checked["prepared"], doc=checked["model"])
    listed = listed_of(checked)
    once = solves_once(checked)
    expected, refusal = cad_mesh.limits_before_meshing(prepared, (kinds, steps, once), listed)
    if refusal:
        return refusal
    share, volume = cad_mesh.listed_share(prepared, listed)
    heat, structure = cad_mesh.split_kinds(kinds)
    tetrahedra, nodes = cad_limits.before_meshing(expected)
    solved = cad_limits.before_meshing(share)
    parts = ([(heat, tetrahedra, nodes)] if heat else []) + [(structure, *solved)]
    counts, kept_loop = coupled_iterations(checked), False          # section 18.4: a coupled loop repeats both parts' solve terms
    memory = max(cad_limits.expected_memory_mb(k, t, n, steps, once) for k, t, n in parts)
    loop = _loop(checked, kinds, expected, share, lambda: volume)
    if loop is not None:
        advice, paths = _loop_memory(checked, loop, memory)
    else:
        how = dict(coupled=counts is not None, kept=kept_profile(checked), once=once)
        advice, paths = (f(parts, steps, **how) for f in (cad_limits.advice_meshes, cad_limits.advice_paths_meshes))
    # solved_tetrahedra, right after tetrahedra: the listed bodies' share, so that Studio can say why the structure's
    # figures are smaller than the mesh's
    out = dict(ok=True, tetrahedra=math.ceil(tetrahedra), solved_tetrahedra=math.ceil(solved[0]), nodes=math.ceil(nodes),
               memory_mb=math.ceil(memory), memory_advice_mb=math.ceil(advice))
    _put_paths(out, paths)
    solve_s = (sum(cad_limits.expected_time_s(k, e, steps, once) for k, e in [(heat, expected)] * bool(heat) + [(structure, share)])
               - (len(parts) - 1) * cad_limits.TIME_BASE_S)
    if counts is None:
        if structure[0] in cad_limits.MODES_TIME_BEYOND:
            solve_s = cad_limits.modes_time_s(structure[0], share, volume)
        out["time_s"] = _tenths(solve_s + cad_limits.left_out_mesh_s(kinds, expected - share, cad_mesh.counted_volume(prepared) - volume))
    else:
        # as on one mesh (one base), the structure's terms on the listed bodies' share
        typical, worst = counts
        intervals = kept_intervals(checked)
        time_of, kept_loop = _loop_time(loop, kinds, steps, expected, share,
                                        lambda n: _coupled_time(solve_s, n, intervals, *solved))
        out["time_s"] = _tenths(time_of(typical))
        out["coupling"] = dict(iterations=typical, iterations_worst=worst, time_worst_s=_tenths(time_of(worst)))
    out.update(counted=math.ceil(expected), **_margins(kinds, once, loop=kept_loop))
    if cad_limits.second_order(kinds):
        unknowns = cad_limits.unknowns_before_meshing(share)
        _, part_nodes = cad_limits.before_meshing(share)
        out.update(element_order=2, quadratic_nodes=max(0, math.ceil(unknowns / 3 - part_nodes)),
                   unknowns=math.ceil(unknowns))
        out["limits"] = dict(_limits(kinds), unknowns=cad_limits.MAXIMUM_UNKNOWNS_P2)
        return out
    out["limits"] = _limits(kinds)
    return out


def _put_paths(out, paths):
    """``memory_iterative_mb`` and ``memory_factor_mb`` after ``memory_advice_mb``, rounded up as it is, when
    ``paths`` (``cad_limits.advice_paths_mb``) is not None; the larger of the two is ``memory_advice_mb``."""
    if paths is not None:
        out["memory_iterative_mb"], out["memory_factor_mb"] = (math.ceil(v) for v in paths)


def _estimate_meshes(checked, kinds, steps):
    """The estimate of a run on several meshes (cad_document_v15.md section 8): each mesh's expected tetrahedra
    and nodes, and the element and memory limits of each mesh's own parts, in the order of the meshes; the
    largest mesh's ``tetrahedra``, ``nodes`` and ``memory_mb``; ``memory_advice_mb`` and ``time_s`` over the
    meshes; ``meshes`` one entry per mesh ``{"parts", "h_mm", "curve_tolerance_mm"?, "tetrahedra", "nodes"}``."""
    from . import cad_limits, cad_parts
    entries = []
    for m in checked["meshes"]:
        mine = cad_parts.kinds_of(m["parts"], kinds)
        expected, refusal = cad_mesh.limits_before_meshing(dict(m["prepared"], doc=checked["model"]), (mine, steps))
        if refusal:
            return refusal
        tetrahedra, nodes = cad_limits.before_meshing(expected)
        entries.append(dict(parts=list(m["parts"]), settings=m["settings"], kinds=mine, tetrahedra=tetrahedra,
                            nodes=nodes))
    largest = max(entries, key=lambda e: e["tetrahedra"])
    counts = coupled_iterations(checked)
    advice = cad_limits.advice_meshes([(e["kinds"], e["tetrahedra"], e["nodes"]) for e in entries], steps,
                                      coupled=counts is not None, kept=kept_profile(checked))
    # each mesh adds its base (one more replay and meshing) and its parts' terms; a coupled run repeats the
    # solve terms, as with one mesh
    once = sum(cad_limits.time_s(e["kinds"], e["tetrahedra"], steps) for e in entries)
    bases = len(entries) * cad_limits.TIME_BASE_S
    out = dict(ok=True, tetrahedra=math.ceil(largest["tetrahedra"]), nodes=math.ceil(largest["nodes"]),
               memory_mb=math.ceil(cad_limits.expected_memory_mb(largest["kinds"], largest["tetrahedra"], largest["nodes"],
                                                        steps)),
               memory_advice_mb=math.ceil(advice))
    _put_paths(out, cad_limits.advice_paths_meshes([(e["kinds"], e["tetrahedra"], e["nodes"]) for e in entries], steps,
                                                   coupled=counts is not None, kept=kept_profile(checked)))
    if counts is None:
        out["time_s"] = _tenths(once)
    else:
        typical, worst = counts
        intervals = kept_intervals(checked)
        structure = next((e for e in entries if "structural" in e["kinds"]), None)
        size = (structure["tetrahedra"], structure["nodes"]) if structure is not None else (0.0, 0.0)
        out["time_s"] = _tenths(_coupled_time(once, typical, intervals, *size, bases=bases))
        out["coupling"] = dict(iterations=typical, iterations_worst=worst,
                               time_worst_s=_tenths(_coupled_time(once, worst, intervals, *size, bases=bases)))
    out["meshes"] = [dict(parts=e["parts"], h_mm=e["settings"]["h_mm"],
                          **({"curve_tolerance_mm": e["settings"]["curve_tolerance_mm"]}
                             if "curve_tolerance_mm" in e["settings"] else {}),
                          tetrahedra=math.ceil(e["tetrahedra"]), nodes=math.ceil(e["nodes"])) for e in entries]
    out["limits"] = _limits(kinds)
    return out


#: cad_document_v14.md section 9 (c321bbf99, 7af9cd964, 5aa26e3e7): the typical Picard iterations of a coupled run,
#: a steady run's in all and a transient run's per interval, measured at the default settings: a coupled joule
#: loop 8 steady (CJ2's table, every h) and 9 per interval transient (CJ1's); coupled thermo-elasticity 6 per
#: interval (steel free to expand), 9 when its heat study is also a coupled joule (the larger); otherwise 5 steady
TYPICAL_ITERATIONS = dict(steady_joule=8, transient_joule=9, thermoelastic=6, steady=5)


def _iterated(once, iterations):
    """Section 9: the time model with its solve part (everything above the base) done ``iterations`` times."""
    from . import cad_limits
    return cad_limits.TIME_BASE_S + iterations * (once - cad_limits.TIME_BASE_S)


def _coupled_time(once, iterations, intervals, tetrahedra, nodes, bases=None):
    """The time of a coupled run (v14 section 9): ``bases`` (one mesh: the 2.2 s base) plus ``iterations``
    times the rest of ``once``. With ``intervals`` (a coupled thermo-elastic run whose E has no table,
    ``kept_intervals``) and a path known to be direct (``cad_limits.kept_known`` on the structure's
    ``nodes``), the structure part, version 12's structural term on ``tetrahedra`` times ``iterations``, is
    instead ``cad_limits.kept_structure_s`` for ``iterations`` times ``intervals`` structure solves (v14
    section 9, "The structure's time when its factorization is kept"; v15 section 8 on the structure's mesh)."""
    from . import cad_limits
    bases = cad_limits.TIME_BASE_S if bases is None else bases
    if intervals is None or not cad_limits.kept_known(nodes):
        return bases + iterations * (once - bases)
    structure = cad_limits.structural_s(tetrahedra)
    return (bases + iterations * (once - bases - structure)
            + cad_limits.kept_structure_s(tetrahedra, nodes, iterations * intervals))


def kept_intervals(checked):
    """The intervals of a coupled thermo-elastic run whose structure keeps its factorization (v14 section 9:
    ``coupling.thermoelastic`` over a transient heat study and no table on any body's E), or None."""
    from . import cad_structure
    study, heat = checked.get("study"), checked.get("heat")
    if study is None or not cad_structure.thermoelastic(study, heat):
        return None
    bodies = inputs_of(checked)["structure"]["bodies"]
    if any(is_table(b["E"]) for b in bodies.values()):
        return None
    return int(heat["time"]["steps"])


def kept_profile(checked):
    """``(saved intervals, steps)`` of a coupled thermo-elastic run (v14 section 9, "Results kept per saved
    interval"), or None: the saved times after the initial one and the steps of its transient heat study."""
    from . import cad_structure
    study, heat = checked.get("study"), checked.get("heat")
    if study is None or not cad_structure.thermoelastic(study, heat):
        return None
    _, saved = times_of(heat)
    return len(saved) - 1, int(heat["time"]["steps"])


def coupled_iterations(checked):
    """``(typical, worst)`` iterations of a checked study that iterates (section 9): a joule study with a
    conductivity table, or a thermo_structural study over such a joule study or with ``coupling.thermoelastic``
    over a transient heat study; None for a study that solves once (a table of E or alpha only included). The
    typical count is the loop's typical one capped at the study's ``iterations``, the worst count, so the
    typical time never exceeds the worst (section 9)."""
    from . import cad_structure
    study = checked["study"]
    if study["kind"] not in ("joule", "thermo_structural"):
        return None
    inputs = inputs_of(checked)
    if study["kind"] == "joule":
        if not coupled_joule(inputs):
            return None
        settings, heat = study, study
        loop = "transient_joule" if transient(heat) else "steady_joule"
    else:
        heat = checked.get("heat")
        joule = heat is not None and heat["kind"] == "joule" and \
            coupled_joule(dict(inputs, study=inputs["heat_study"], kind="joule"))
        if cad_structure.thermoelastic(study, heat):
            settings, loop = study, "transient_joule" if joule else "thermoelastic"
        elif joule:
            # the loop that runs is the heat study's coupled joule loop (one per interval when it is transient)
            settings, loop = heat, "transient_joule" if transient(heat) else "steady"
        else:
            return None
    worst = coupling_of(settings)["iterations"]
    return min(TYPICAL_ITERATIONS[loop], worst), worst


def limit_refusal(study, nodes):
    """CAD_RESULT_LIMIT (section 10) on the solve's node count N; ``study`` is ``timed(checked)``."""
    if not transient(study):
        return None
    times, saved = times_of(study)
    if len(times) * nodes > SOLVE_VALUES:
        return _refused("CAD_RESULT_LIMIT", f"{len(times)} times × {nodes:,} nodes is over the {SOLVE_VALUES:,} "
                        "temperature values a transient solve holds; use fewer steps or a coarser mesh.",
                        reason="solve", values=len(times) * nodes, limit=SOLVE_VALUES)
    if len(saved) * nodes > RECORD_VALUES:
        return _refused("CAD_RESULT_LIMIT", f"{len(saved)} saved times × {nodes:,} nodes is over the "
                        f"{RECORD_VALUES:,} temperature values a record keeps; save fewer times (a larger save_every).",
                        reason="record", values=len(saved) * nodes, limit=RECORD_VALUES)
    return None


def modes_record_refusal(checked, split):
    """cad_document_v17.md sections 6 and 17.10: CAD_RESULT_LIMIT ``record`` after meshing, a modes or buckling study whose
    ``count`` x 3 x (nodes of the solved bodies, at order 2 the vertices and edge nodes) shape values pass
    ``RECORD_VALUES``; ``params`` as version 10 section 10's. None for another kind."""
    study = checked["study"]
    if study["kind"] not in ("modes", "buckling"):
        return None
    cells = split["tetrahedra"]
    listed = listed_of(checked)
    if listed is not None:
        index = [split["bodies"].index(b) for b in listed]
        cells = cells[np.isin(split["regions"], index)]
    nodes = int(len(np.unique(cells)))
    if int(study.get("element_order", 1)) == 2:
        nodes += cad_mesh.edge_count(cells)
    values = int(study["count"]) * 3 * nodes
    if values <= RECORD_VALUES:
        return None
    what = "modes" if study["kind"] == "modes" else "buckling shapes"
    return _refused("CAD_RESULT_LIMIT", f"{study['count']} {what} × 3 × {nodes:,} nodes is over the {RECORD_VALUES:,} "
                    f"shape values a record keeps; find fewer {what} or use a coarser mesh.",
                    reason="record", values=values, limit=RECORD_VALUES)


def plain(tree):
    """``tree`` with the request reader's ``Decimal`` numbers as floats (the child reads plain JSON)."""
    from decimal import Decimal
    return json.loads(json.dumps(tree, default=lambda o: float(o) if isinstance(o, Decimal) else str(o)))


def solver_inputs(model, study, solid, bonded):
    """What the solve child takes, in SI units and PLC tags: the heat inputs of cad_heat and the study's."""
    inputs = dict(study=plain(study), kind=study["kind"])
    if "thermal" in reads(study["kind"]):
        inputs["heat"] = cad_heat.solver_inputs(model, solid, bonded)
        if transient(study):
            materials = {m["id"]: m for m in model.get("materials", [])}
            entries = {e["body"]: e for e in model.get("bodies", [])}
            inputs["capacity"] = {b["id"]: float(materials[entries[b["id"]]["material"]]["density"]) *
                                  float(materials[entries[b["id"]]["material"]]["specific_heat"]) for b in solid["bodies"]}
    else:
        inputs["heat"] = dict(bodies={}, fixed={}, flux={}, convection={}, references=[], conditions={},
                              contacts=[dict(tag=c["tag"], bodies=list(c["bodies"]), area_mm2=float(c["area_mm2"]),
                                             state="bonded" if c["tag"] in bonded else "separated")
                                        for c in solid.get("contacts", [])], bonded=list(bonded))
    if "electric" in reads(study["kind"]):
        faces = cad_mesh.faces_of_solid(solid)
        sigma = conductivity_of(model, solid)
        entries = {e["body"]: e for e in model.get("bodies", []) if e.get("material")}
        inputs["electric"] = dict(
            sigma=sigma, materials={b: entries[b]["material"] for b in sigma if b in entries},
            potentials={c["id"]: dict(volts=float(c["volts"]), faces=list(c["faces"]))
                        for c in _conditions(model) if c.get("kind") == "potential"},
            references=[r for r, f in faces.items() if not r.startswith("?") and sigma.get(cad_mesh.tag_bodies(r)[0])
                        is not None and f.get("exposed_area_mm2", f["area_mm2"]) > 0])
    return inputs


def inputs_of(checked):
    """The child's inputs for an answer of ``check``."""
    study = checked["study"]
    if study["kind"] in STRUCTURAL_KINDS:
        from . import cad_structure
        inputs = cad_structure.solver_inputs(checked["model"], study, checked["prepared"]["solid"], checked["bonded"],
                                             checked["heat"], checked["axes"], checked["prepared"].get("settings"))
        if checked.get("unused_conditions"):
            inputs["unused_conditions"] = list(checked["unused_conditions"])   # cad_document_v16.md section 18.5
        return inputs
    return solver_inputs(checked["model"], study, checked["prepared"]["solid"], checked["bonded"])


# ---- the solve (child process) ---------------------------------------------------------------------------

def _gradients(xyz):
    return cad_heat._gradients(xyz)


def _area(nodes, tri):
    return 0.5 * np.linalg.norm(np.cross(nodes[tri[:, 1]] - nodes[tri[:, 0]], nodes[tri[:, 2]] - nodes[tri[:, 0]]),
                                axis=1)


class Mesh:
    """The split mesh of a study: nodes, cells, regions, bodies, each body's sides, the galerkin mesh."""

    def __init__(self, volume_mesh, inputs):
        from simcase import mesh3d_from_mesher
        built = cad_mesh.unpack_mesh(volume_mesh)
        heat = inputs["heat"]
        split = cad_mesh.split_nodes(built, set(heat["bonded"]))
        self.nodes, self.cells = split["nodes_m"], split["tetrahedra"]
        self.regions, self.bodies, self.sides = split["regions"], split["bodies"], split["sides"]
        self.source = split["source"]                     # each node's number before the split
        self.contact_pairs = built.get("contact_pairs", {})  # each contact triangle's pair of faces (v16 18.2.1)
        contact_tags = {c["tag"] for c in heat["contacts"]}
        self.contact_tags = contact_tags
        self.exposed = {t: tri for b in self.bodies for t, tri in self.sides.get(b, {}).items() if t not in contact_tags}
        traces = {f"{t}@{b}": tri for b in self.bodies for t, tri in self.sides.get(b, {}).items()
                  if t in contact_tags and t not in heat["bonded"]}
        self.bonded = set(heat["bonded"])
        self.whole = None                                 # a listed mesh's node numbers in the whole mesh
        self.free = {}                                    # a listed mesh's contacts with unlisted bodies
        self._finish(traces)

    def _finish(self, traces):
        from simcase import mesh3d_from_mesher
        traces, self.glued = _apart_of(traces, self.nodes)
        glued_seen().append((self.whole is not None, self.glued))
        self.galerkin = mesh3d_from_mesher(dict(nodes=self.nodes, tetrahedra=self.cells, regions=self.regions,
                                                region_names=self.bodies, boundary_faces={**self.exposed, **traces}))
        self.grads, self.vol = _gradients(self.nodes[self.cells])

    def listed(self, bodies, contact_faces=None):
        """The mesh of a study's elastic solve on the listed ``bodies`` only (cad_document_v16.md section 18.2): their
        tetrahedra, the nodes these use numbered again in their order, and ``whole`` each node's number here. A
        contact between two listed bodies stays a contact; one with an unlisted body is a free surface: it is in
        neither ``exposed`` nor the contacts, so nothing holds or loads it. The bodies keep the model's order."""
        keep = [b for b in self.bodies if b in set(bodies)]
        index = {b: i for i, b in enumerate(self.bodies)}
        cells_kept = np.isin(self.regions, [index[b] for b in keep])
        used = np.unique(self.cells[cells_kept])
        number = np.full(len(self.nodes), -1, dtype=np.int64)
        number[used] = np.arange(len(used))
        out = object.__new__(Mesh)
        tags = [t[1:].split("|", 1) for t in self.bonded if t.startswith("~")]
        bonded = {frozenset((index[x], index[y])) for x, y in tags if x in index and y in index}
        # pairs of bodies whose shared faces are in contact or separated, which join nothing (section 18.2)
        apart = {frozenset((index[x], index[y])) for x, y in
                 (t[1:].split("|", 1) for side in self.sides.values() for t in side
                  if t.startswith("~") and t not in self.bonded) if x in index and y in index}
        cells, copies = number[self.cells[cells_kept]], parted_nodes(self.cells, self.regions, cells_kept, number,
                                                                    bonded, apart)
        whole = used
        if copies is not None:                                 # version 16 section 18.2: nodes joined only through
            cells, extra, of_body = copies                     # left-out tetrahedra, parted; copies after the others
            whole = np.concatenate([used, extra])
        out.nodes, out.cells = self.nodes[whole], cells
        renumber = np.full(len(self.bodies), -1, dtype=np.int64)
        renumber[[index[b] for b in keep]] = np.arange(len(keep))
        out.regions, out.bodies = renumber[self.regions[cells_kept]], keep
        out.source, out.whole, out.bonded = self.source[whole], whole, self.bonded
        out.contact_pairs = self.contact_pairs                 # the rows of a kept tag are all kept, in order
        out.whole_cells = np.flatnonzero(cells_kept)           # each kept tetrahedron's number in the whole mesh
        pair = lambda tag: tuple(tag[1:].split("|", 1)) if tag.startswith("~") else None
        inside = lambda tag: pair(tag) is not None and all(b in keep for b in pair(tag))

        def numbered(tri, body):
            got = number[tri]
            if copies is not None:                             # a parted node: the copy of this body's tetrahedra
                mine = of_body.get(index[body], {})
                if mine:
                    got = np.vectorize(lambda v, n: mine.get(int(v), n), otypes=[np.int64])(tri, got) if len(tri) else got
            return got
        out.sides = {b: {t: numbered(tri, b) for t, tri in self.sides.get(b, {}).items()} for b in keep}
        out.contact_tags = {t for t in self.contact_tags if inside(t)}
        out.free = {f"{t}@{b}": tri for b in keep for t, tri in out.sides[b].items()
                    if t in self.contact_tags and not inside(t)}  # galerkin names every outer face; none loads these
        for b in keep:
            out.sides[b] = {t: tri for t, tri in out.sides[b].items() if t not in self.contact_tags or inside(t)}
        out.exposed = {t: tri for b in keep for t, tri in out.sides[b].items() if t not in out.contact_tags}
        if contact_faces:
            # section 18.2.1: a contact triangle with a left-out body belongs to the listed body's face of its pair, and
            # that face is exposed there for the study (its rows follow the tag's rows, as the split keeps them)
            for name in list(out.free):
                tag, b = name.rsplit("@", 1)
                rows = self.contact_pairs.get(tag)
                pairs = contact_faces.get(tag)
                if rows is None or pairs is None:
                    continue
                side = 0 if pair(tag)[0] == b else 1
                tri = out.free.pop(name)
                for k in np.unique(rows):
                    mine = tri[rows == k]
                    if k < 0 or k >= len(pairs):
                        out.free[f"{name}#{k}"] = mine                # a facet in no pair: free, as before
                        continue
                    face = pairs[k][side]
                    out.exposed[face] = np.concatenate([out.exposed[face], mine]) if face in out.exposed else mine
        traces = {f"{t}@{b}": tri for b in keep for t, tri in out.sides[b].items()
                  if t in out.contact_tags and t not in self.bonded}
        traces.update(out.free)
        out._finish(traces)
        return out


#: cad_document_v17.md section 16: a separated pair with more than this share of its area on triangles the mesh does
#: not part gives W-SEPARATED-COARSE
SEPARATED_COARSE = 0.10
#: the glued shares of the meshes this process built in its current solve, ``(listed, {tag: share})`` in order, with
#: ``listed`` true for a mesh a run with a listed mesh solves on (the listed one, or the whole one solved too); read
#: and written through ``glued_seen``, since the solve child runs this module as ``__main__`` as well
_GLUED = []


def glued_seen():
    """The one ``_GLUED`` list of the process: this module's as ``simcase.studio.cad_study``."""
    import importlib
    return importlib.import_module("simcase.studio.cad_study")._GLUED


def _apart_of(traces, nodes):
    """``(traces, glued)``: the faces of the pairs in contact or separated (``{"<tag>@<body>": triangles}``) without
    the triangles both sides of a pair share all three nodes of, which a mesh too coarse to part the pair there gives
    (every node of the triangle joined to the other side elsewhere, through a bonded body): those are inner faces of
    the mesh, not outer ones. At order 1 the solve is the same as with the pair parted there, whose nodes would all be
    the same; at order 2 the middle node of such a triangle's inner edge is shared. ``glued``: ``{tag: the share of
    the pair's area on those triangles}`` for the tags that have any, measured on the first side named."""
    seen = {}
    for name, tri in traces.items():
        tag = name.rsplit("@", 1)[0]
        for t in np.sort(np.asarray(tri, dtype=np.int64).reshape(-1, 3), axis=1).tolist():
            seen.setdefault((tag, tuple(t)), set()).add(name)
    both = {key for key, names in seen.items() if len(names) > 1}
    if not both:
        return traces, {}
    out, glued = {}, {}
    for name, tri in traces.items():
        tag = name.rsplit("@", 1)[0]
        tri = np.asarray(tri, dtype=np.int64).reshape(-1, 3)
        keep = np.array([(tag, tuple(t)) not in both for t in np.sort(tri, axis=1).tolist()], dtype=bool)
        out[name] = tri[keep]
        if not keep.all() and tag not in glued:
            corners = np.asarray(nodes, dtype=float)[tri]
            area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)
            glued[tag] = float(area[~keep].sum() / area.sum())
    return out, glued


def separated_warnings(contact_tags=()):
    """W-SEPARATED-COARSE (cad_document_v17.md section 16) for each pair whose glued share (``_apart_of``) on the
    solved meshes exceeds ``SEPARATED_COARSE``: where the run built a listed mesh, the meshes marked solved (the
    listed one, and the whole one where a part such as a thermo_structural study's heat is solved on it), else every
    mesh's, the largest share of a tag; pairs solved in contact (``contact_tags``) are left to the contact solve."""
    seen = glued_seen()
    listed = [g for is_listed, g in seen if is_listed]
    shares = {}
    for glued in listed or [g for _, g in seen]:
        for tag, share in glued.items():
            shares[tag] = max(share, shares.get(tag, 0.0))
    return [dict(code="W-SEPARATED-COARSE", message=(
        f"separated pair {tag}: {share:.0%} of its area lies on triangles the mesh does not part (each of their nodes "
        "is held to both bodies through a bonded body), so there the two bodies are not apart; use a smaller mesh "
        "size"), params=dict(pair=tag, share=round(share, 6)))
        for tag, share in shares.items() if share > SEPARATED_COARSE and tag not in set(contact_tags)]


def with_separated_warnings(answer, contact_tags=()):
    """``answer`` with ``separated_warnings`` after any warnings of its values (only when there are any)."""
    warnings = separated_warnings(contact_tags)
    if warnings and isinstance(answer.get("values"), dict):
        answer["values"]["warnings"] = list(answer["values"].get("warnings", [])) + warnings
    return answer


def parted_nodes(cells, regions, kept, number, bonded=frozenset(), apart=frozenset()):
    """The parting of a listed mesh's nodes (cad_document_v16.md section 18.2), or None where no node is parted.
    ``cells`` (T, 4) and ``regions`` (T,) are the whole split mesh's, ``kept`` (T,) its listed tetrahedra and
    ``number`` each whole node's number in the listed mesh (-1 for one no listed tetrahedron uses).

    Around each node its tetrahedra are grouped by the faces they share: all of them (the whole model's groups) and
    the listed ones, a body's own listed tetrahedra there counted as one group. A face between two bodies that
    ``apart`` names (pairs of region indices: the pairs in contact or separated) joins nothing, though a coarse mesh
    may give both sides the same three nodes there. Listed groups that one whole group holds
    are joined there only through left-out tetrahedra: each takes a node of its own. A listed group in no such whole
    group (one that meets them there without faces, such as a body bonded elsewhere meeting them at an edge) joins
    each group to part one of whose bodies is bonded to one of its own (``bonded``, pairs of region indices, the
    document's bonded pairs), and stays alone where none is; joined so, groups share a node. Of the node's groups
    so joined, the one with the lowest tetrahedron keeps the listed number, the others take copies. Returns ``(cells, extra, of_body)``: the listed tetrahedra's corners in
    the listed numbering with the copies, the whole node of each copy in order (numbered after the listed nodes), and
    per region index ``{whole node: listed number}`` of the copies its tetrahedra take."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    cells = np.asarray(cells, dtype=np.int64)
    count = len(cells)
    local = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
    corner_of = np.arange(4 * count).reshape(count, 4)
    key = np.sort(cells[:, local], axis=2).reshape(-1, 3)
    owner = np.repeat(np.arange(count), 4)
    order = np.lexsort(key.T[::-1])
    same = np.all(key[order[1:]] == key[order[:-1]], axis=1)
    a, b = owner[order[:-1][same]], owner[order[1:][same]]           # the tetrahedra on each shared face
    shared = key[order[:-1][same]]                                  # its three nodes
    if apart:
        regions = np.asarray(regions)
        joins = np.array([frozenset((int(x), int(y))) not in apart for x, y in zip(regions[a], regions[b])], dtype=bool)
        a, b, shared = a[joins], b[joins], shared[joins]
    if not len(a):
        return None
    ca = np.concatenate([corner_of[a, np.argmax(cells[a] == shared[:, [k]], axis=1)] for k in range(3)])
    cb = np.concatenate([corner_of[b, np.argmax(cells[b] == shared[:, [k]], axis=1)] for k in range(3)])
    size = 4 * count

    def groups(u, v):
        graph = coo_matrix((np.ones(len(u)), (u, v)), shape=(size, size))
        return connected_components(graph, directed=False)[1]
    whole = groups(ca, cb)
    corner_kept = np.repeat(kept, 4)
    both = corner_kept[ca] & corner_kept[cb]
    node = cells.ravel()
    # a body's own listed tetrahedra around a node are one group: each listed corner joined to the first of its
    # node and region
    listed = np.flatnonzero(corner_kept)
    pair_key = node[listed] * (int(regions.max()) + 1) + np.repeat(regions, 4)[listed]
    by_key = np.argsort(pair_key, kind="stable")
    alike = pair_key[by_key[1:]] == pair_key[by_key[:-1]]
    bu, bv = listed[by_key[:-1][alike]], listed[by_key[1:][alike]]
    mine = groups(np.concatenate([ca[both], bu]), np.concatenate([cb[both], bv]))
    left_out = np.zeros(size, dtype=bool)
    left_out[np.unique(whole[~corner_kept])] = True                 # whole groups holding a left-out tetrahedron
    triples = np.unique(np.column_stack([node[listed], whole[listed], mine[listed]]), axis=0)
    at, start, many = np.unique(triples[:, :2], axis=0, return_index=True, return_counts=True)
    parted = at[(many > 1) & left_out[at[:, 1]], 0]
    if not len(parted):
        return None
    flagged = {(int(v), int(w)) for v, w in at[(many > 1) & left_out[at[:, 1]]]}
    new = number[cells[kept]].copy()
    kept_index = np.full(count, -1, dtype=np.int64)
    kept_index[kept] = np.arange(int(kept.sum()))
    extra, of_body, next_number = [], {}, int(number.max()) + 1
    for v in np.unique(parted).tolist():
        corners = listed[node[listed] == v]                         # in the mesh's order of tetrahedra
        order = list(dict.fromkeys(int(g) for g in mine[corners]))
        bodies = {g: {int(r) for r in regions[corners[mine[corners] == g] // 4]} for g in order}
        to_part = {g for g in order if any((v, int(whole[d])) in flagged for d in corners[mine[corners] == g].tolist())}
        joined = {g: g for g in order}

        def root(g):
            while joined[g] != g:
                g = joined[g]
            return g
        for i, g in enumerate(order):                               # a group not to part joins the groups its bodies
            for h in order[i + 1:]:                                 # are bonded to; groups to part stay apart
                if (g not in to_part or h not in to_part) and any(
                        frozenset((x, y)) in bonded for x in bodies[g] for y in bodies[h]):
                    joined[root(h)] = root(g)
        slot = {}
        for g in order:
            r = root(g)
            if r not in slot:
                if not slot:
                    slot[r] = int(number[v])
                else:
                    slot[r] = next_number
                    extra.append(v)
                    next_number += 1
        for c in corners.tolist():
            n = slot[root(int(mine[c]))]
            t = c // 4
            new[kept_index[t], c % 4] = n
            if n != number[v]:
                of_body.setdefault(int(regions[t]), {})[v] = n
    return new, np.asarray(extra, dtype=np.int64), of_body


def _electrodes(mesh, electrodes, conditions):
    """The galerkin mesh and the fixed potentials of an electric solve: one electrode per ``potential``
    condition (cad_document_v10.md section 6: "Faces of one condition may meet; they form one electrode").
    Every condition with one exposed face keeps that face's name on ``mesh.galerkin``; when a condition has
    several, its faces are named by the condition's ID on a mesh built for the solve, so that faces of one
    condition that meet at an edge are one terminal and not two that share nodes."""
    if all(len(faces) == 1 for faces in electrodes.values()):
        return mesh.galerkin, {faces[0]: conditions[cid]["volts"] for cid, faces in electrodes.items()}
    from simcase import mesh3d_from_mesher
    grouped = {f for faces in electrodes.values() if len(faces) > 1 for f in faces}
    boundary = {t: tri for t, tri in mesh.galerkin.tagged_faces.items() if t not in grouped}
    potentials = {}
    for cid, faces in electrodes.items():
        name = faces[0] if len(faces) == 1 else f"potential:{cid}"
        if len(faces) > 1:
            boundary[name] = np.concatenate([mesh.galerkin.tagged_faces[f] for f in faces])
        potentials[name] = conditions[cid]["volts"]
    galerkin = mesh3d_from_mesher(dict(nodes=mesh.nodes, tetrahedra=mesh.cells, regions=mesh.regions,
                                       region_names=mesh.bodies, boundary_faces=boundary))
    return galerkin, potentials


def _electrode_faces(mesh, e):
    """(face -> volts of every exposed face of a potential condition, condition -> its exposed faces)."""
    potentials, electrodes = {}, {}
    for cid, c in e["potentials"].items():
        faces = [face for face in c["faces"] if face in mesh.exposed]
        potentials.update((face, c["volts"]) for face in faces)
        if faces:
            electrodes[cid] = faces
    return potentials, electrodes


def solve_electric(mesh, inputs, element_sigma=None, solved=None):
    """The electric part: the solution and the values of section 10. With ``element_sigma`` (a conductivity
    per tetrahedron, from a temperature table) and ``solved`` (``(solution, version)`` of a coupled loop that
    already solved with it), the values are those of that solution (cad_document_v14.md section 9)."""
    from simcase import solve_electric3d
    e, contacts = inputs["electric"], inputs["heat"]["contacts"]
    potentials, electrodes = _electrode_faces(mesh, e)
    sigma = {b: e["sigma"][b] for b in mesh.bodies}
    if solved is None:
        solution, version = solve_electric3d(*_electrodes(mesh, electrodes, e["potentials"]), sigma)
    else:
        solution, version = solved
    V = np.where(np.isnan(solution.electric_potential), 0.0, solution.electric_potential)
    outward, interfaces, bodies, residuals = {}, {}, {}, {}
    conducting = [b for b in mesh.bodies if sigma[b] is not None]
    bonded = {t for t in inputs["heat"]["bonded"] if all(sigma.get(x) is not None for x in cad_mesh.tag_bodies(t))}
    for i, b in enumerate(mesh.bodies):
        if sigma[b] is None:
            continue
        mine = mesh.regions == i
        conductivity = element_sigma[mine] if element_sigma is not None else sigma[b]
        local = np.einsum("tad,tbd,t->tab", mesh.grads[mine], mesh.grads[mine], mesh.vol[mine] * conductivity) \
            @ V[mesh.cells[mine]][..., None]
        residual = np.zeros(len(mesh.nodes))
        np.add.at(residual, mesh.cells[mine], local[..., 0])
        residuals[b] = residual
        body_nodes = np.unique(mesh.cells[mine])
        bodies[b] = dict(joule_w=float((solution.joule_power_density[mine] * mesh.vol[mine]).sum()),
                         volume_mm3=float(mesh.vol[mine].sum()) * 1e9,
                         minimum_v=float(V[body_nodes].min()), maximum_v=float(V[body_nodes].max()))
    # electrodes from the residual K V assembled over the conductors, bonded contacts from a's (section 9 as
    # amended in version 13)
    into, contact_out = cad_heat.held_rates(mesh.nodes, mesh.sides, conducting, residuals, set(potentials), bonded)
    for b in conducting:
        for tag in mesh.sides.get(b, {}):
            if tag in mesh.contact_tags:
                if tag.startswith(f"~{b}|") and tag in contact_out:
                    interfaces[tag] = float(contact_out[tag])
                continue
            outward[tag] = outward.get(tag, 0.0) - float(into.get(tag, 0.0))
    conditions = {cid: dict(a=-math.fsum(outward.get(f, 0.0) for f in c["faces"]), v=c["volts"])
                  for cid, c in e["potentials"].items()}
    conducting = set(conducting)
    values = dict(outward_a={r: outward.get(r, 0.0) for r in e["references"]},
                  conditions=conditions,
                  interfaces={c["tag"]: dict(a=interfaces.get(c["tag"], 0.0) if c["state"] == "bonded" else 0.0,
                                             area_mm2=c["area_mm2"], state=c["state"])
                              for c in contacts if set(c["bodies"]) <= conducting},
                  bodies=bodies,
                  balance_a=math.fsum(outward.values()),
                  power_w=math.fsum(c["a"] * c["v"] for c in conditions.values()))
    return solution, version, values


def _natural(mesh, b, heat, T, residual):
    """Subtract the flux and convection loads of body b's faces at temperature T from ``residual``."""
    for tag, tri in mesh.sides.get(b, {}).items():
        if tag in heat["flux"]:
            np.add.at(residual, tri, -(heat["flux"][tag] * _area(mesh.nodes, tri) / 3)[:, None])
        elif tag in heat["convection"]:
            h, ambient = heat["convection"][tag]
            load = h * _area(mesh.nodes, tri)[:, None] * (ambient / 3 - (T[tri] + T[tri].sum(axis=1, keepdims=True)) / 12)
            np.add.at(residual, tri, -load)


def _face_rates(mesh, heat, T, residuals, outward, interfaces):
    """The bodies' outward heat rates per face and their interface rates (section 9 as amended in version 13):
    held faces from the assembled residual, a bonded contact from body a's residual less its held faces' share."""
    into, contact_out = cad_heat.held_rates(mesh.nodes, mesh.sides, mesh.bodies, residuals, set(heat["fixed"]),
                                             set(heat["bonded"]))
    for b in mesh.bodies:
        for tag, tri in mesh.sides.get(b, {}).items():
            if tag in mesh.contact_tags:
                if tag.startswith(f"~{b}|"):
                    interfaces[tag] = float(contact_out[tag]) if tag in contact_out else 0.0
                continue
            if tag in into:
                rate = -float(into[tag])
            elif tag in heat["flux"]:
                rate = -heat["flux"][tag] * float(_area(mesh.nodes, tri).sum())
            elif tag in heat["convection"]:
                h, ambient = heat["convection"][tag]
                rate = h * float((_area(mesh.nodes, tri) * (T[tri].mean(axis=1) - ambient)).sum())
            else:
                rate = 0.0
            outward[tag] = outward.get(tag, 0.0) + rate


def _sources(mesh, inputs, joule):
    """q per tetrahedron (W/m³): each body's heat source density plus the Joule heat."""
    heat = inputs["heat"]
    q = np.array([heat["bodies"][mesh.bodies[r]]["q"] for r in mesh.regions], dtype=float)
    return q + joule if joule is not None else q


def solve_heat(mesh, inputs, joule=None, report=None):
    """The heat part, steady (a steady joule study) or transient, and its values (section 10)."""
    heat, study = inputs["heat"], inputs["study"]
    k = {b: heat["bodies"][b]["k"] for b in mesh.bodies}
    q = _sources(mesh, inputs, joule)
    prescribed = {}
    for tag, kelvin in heat["fixed"].items():
        for node in np.unique(mesh.exposed[tag]):
            prescribed[int(node)] = kelvin
    flux = dict(heat["flux"]) or None
    convection = {t: tuple(v) for t, v in heat["convection"].items()} or None
    if not transient(study):
        from simcase import solve_steady_heat3d
        solution, version = solve_steady_heat3d(mesh.galerkin, prescribed, k, heat_source_density=q if q.any() else None,
                                                inward_heat_flux=flux, convection=convection)
        T = np.asarray(solution.temperature)
        return [T], version, _steady_values(mesh, inputs, T, q), None
    from simcase import solve_transient_heat3d
    times, saved = times_of(study)
    capacity = {b: inputs["capacity"][b] for b in mesh.bodies}
    initial = np.full(len(mesh.nodes), float(study["initial_kelvin"]))
    for node, kelvin in prescribed.items():
        initial[node] = kelvin
    # The grid in at most CHUNKS solves, each from the end of the one before: the same backward Euler
    # steps, with progress between them (galerkin's solve has no step callback).
    steps = len(times) - 1
    history, levels, version = [initial], [], None
    for part in np.array_split(np.arange(1, steps + 1), min(steps, CHUNKS)):
        grid = times[np.concatenate([[part[0] - 1], part])]
        try:
            solution, version, level = solve_transient_heat3d(mesh.galerkin, grid, history[-1], prescribed, k, capacity,
                                                               heat_source_density=q if q.any() else None,
                                                               inward_heat_flux=flux, convection=convection)
        except ValueError as exc:
            if getattr(exc, "interval", None) is not None:
                exc.interval += int(part[0]) - 1
            raise
        history.extend(np.asarray(solution.temperature)[1:])
        levels.extend(level)
        if report:
            report(int(part[-1]))
    T = np.array(history)
    level = np.array(levels)
    return [T[i] for i in saved], version, _transient_values(mesh, inputs, times, T, q, capacity, level), saved


def _steady_values(mesh, inputs, T, q):
    """A -v3 record's values (cad_heat._solve) with the source per tetrahedron."""
    heat = inputs["heat"]
    outward, interfaces, per_body, generated, residuals = {}, {}, {}, {}, {}
    for i, b in enumerate(mesh.bodies):
        mine = mesh.regions == i
        g, v = mesh.grads[mine], mesh.vol[mine]
        local = np.einsum("tad,tbd,t->tab", g, g, v * heat["bodies"][b]["k"]) @ T[mesh.cells[mine]][..., None]
        residual = np.zeros(len(mesh.nodes))
        np.add.at(residual, mesh.cells[mine], local[..., 0] - (q[mine] * v / 4)[:, None])
        _natural(mesh, b, heat, T, residual)
        residuals[b] = residual
        generated[b] = float((q[mine] * v).sum())
        body_nodes = np.unique(mesh.cells[mine])
        per_body[b] = dict(generated_w=generated[b], volume_mm3=float(v.sum()) * 1e9,
                           minimum_k=float(T[body_nodes].min()), maximum_k=float(T[body_nodes].max()))
    _face_rates(mesh, heat, T, residuals, outward, interfaces)
    return dict(outward_w={r: outward.get(r, 0.0) for r in heat["references"]},
                conditions_w={c: math.fsum(outward.get(f, 0.0) for f in faces) for c, faces in heat["conditions"].items()},
                interfaces={c["tag"]: dict(w=interfaces.get(c["tag"], 0.0) if c["state"] == "bonded" else 0.0,
                                           area_mm2=c["area_mm2"], state=c["state"]) for c in heat["contacts"]},
                bodies=per_body, balance_w=math.fsum(outward.values()) - math.fsum(generated.values()))


def _transient_values(mesh, inputs, times, T, q, capacity, level, joule=None, thermo=None, element_capacity=None):
    """Section 10's transient heat values: rates per interval from each body's backward Euler residual
    at the interval's end, K T_k + M (T_k - T_(k-1)) / dt - F - natural loads, M the consistent capacity.

    ``joule`` (S - 1, T), the Joule heat density of each interval of a coupled run (cad_document_v14.md
    section 10), is added to ``q`` interval by interval; a conducting body then gives ``joule_w`` per interval,
    and its ``generated_w`` is the source with the last interval's Joule heat.

    With coupled thermo-elasticity (section 10), ``thermo`` (S - 1, T) is each interval's thermoelastic heat
    density, given per body as ``thermoelastic_w`` and taken out of ``balance_w``, and ``element_capacity``
    (S - 1, T) the capacity at constant strain of each interval: the stored heat accumulates each interval's
    change with that interval's capacity, from the first interval's capacity at t_0 (section 10, eb635e3e8), so
    that its differences are the heat solves' stored heat and balance_w closes against them."""
    heat = inputs["heat"]
    sources = [q] * (len(times) - 1) if joule is None else [q + j for j in joule]
    solved_sources = sources if thermo is None else [a + b for a, b in zip(sources, thermo)]
    conducting = set() if joule is None else {b for b, v in inputs["electric"]["sigma"].items() if v is not None}
    steps = len(times) - 1
    outward = {r: [0.0] * steps for r in heat["references"]}
    conditions = {c: [0.0] * steps for c in heat["conditions"]}
    inter = {c["tag"]: [0.0] * steps for c in heat["contacts"]}
    per_body, generated = {}, {}
    balance = [0.0] * steps
    mass = (np.ones((4, 4)) + np.eye(4)) / 20.0
    stored = {}
    for i, b in enumerate(mesh.bodies):
        mine = mesh.regions == i
        cells, g, v = mesh.cells[mine], mesh.grads[mine], mesh.vol[mine]
        stiffness = np.einsum("tad,tbd,t->tab", g, g, v * heat["bodies"][b]["k"])
        cap = capacity[b] * v
        generated[b] = [float((qs[mine] * v).sum()) for qs in sources]
        if element_capacity is None:
            stored[b] = [float((cap * T[s][cells].mean(axis=1)).sum()) for s in range(len(times))]
        else:
            means = [T[s][cells].mean(axis=1) for s in range(len(times))]
            stored[b] = [float((element_capacity[0][mine] * v * means[0]).sum())]
            for s in range(1, len(times)):
                stored[b].append(stored[b][-1] + float((element_capacity[s - 1][mine] * v * (means[s] - means[s - 1])).sum()))
        body_nodes = np.unique(cells)
        per_body[b] = dict(generated_w=generated[b][-1], volume_mm3=float(v.sum()) * 1e9, stored_j=stored[b],
                           minimum_k=[float(T[s][body_nodes].min()) for s in range(len(times))],
                           maximum_k=[float(T[s][body_nodes].max()) for s in range(len(times))])
        if b in conducting:
            per_body[b]["joule_w"] = [float((j[mine] * v).sum()) for j in joule]
        if thermo is not None:
            per_body[b]["thermoelastic_w"] = [float((t[mine] * v).sum()) for t in thermo]
    for s in range(1, len(times)):
        dt = times[s] - times[s - 1]
        rates, interfaces, residuals = {}, {}, {}
        for i, b in enumerate(mesh.bodies):
            mine = mesh.regions == i
            cells, g, v = mesh.cells[mine], mesh.grads[mine], mesh.vol[mine]
            Tk, Tp = T[s][cells], T[s - 1][cells]
            local = np.einsum("tad,tbd,t->tab", g, g, v * heat["bodies"][b]["k"]) @ Tk[..., None]
            cap = capacity[b] * v if element_capacity is None else element_capacity[s - 1][mine] * v
            storage = cap[:, None, None] * mass[None] @ ((Tk - Tp) / dt)[..., None]
            residual = np.zeros(len(mesh.nodes))
            np.add.at(residual, cells, local[..., 0] + storage[..., 0] - (solved_sources[s - 1][mine] * v / 4)[:, None])
            _natural(mesh, b, heat, T[s], residual)
            residuals[b] = residual
        _face_rates(mesh, heat, T[s], residuals, rates, interfaces)
        for r in outward:
            outward[r][s - 1] = rates.get(r, 0.0)
        for c, faces in heat["conditions"].items():
            conditions[c][s - 1] = math.fsum(rates.get(f, 0.0) for f in faces)
        for tag in inter:
            inter[tag][s - 1] = interfaces.get(tag, 0.0)
        stored_rate = math.fsum((stored[b][s] - stored[b][s - 1]) / dt for b in mesh.bodies)
        thermo_w = 0.0 if thermo is None else math.fsum(per_body[b]["thermoelastic_w"][s - 1] for b in mesh.bodies)
        balance[s - 1] = (stored_rate + math.fsum(rates.values()) - math.fsum(g[s - 1] for g in generated.values())
                          - thermo_w)
    states = {c["tag"]: c for c in heat["contacts"]}
    return dict(times_s=[float(t) for t in times], outward_w=outward, conditions_w=conditions,
                interfaces={t: dict(w=w if states[t]["state"] == "bonded" else [0.0] * steps,
                                    area_mm2=states[t]["area_mm2"], state=states[t]["state"]) for t, w in inter.items()},
                bodies=per_body, balance_w=balance, level_error_k=float(np.max(level)) if len(level) else 0.0)


#: cad_document_v14.md section 5: the coupling defaults (galerkin's)
COUPLING_DEFAULTS = dict(tolerance_k=1e-6, iterations=50, relaxation=1.0)
#: section 9, question Q5: the steady loop's start without a fixed temperature
START_KELVIN = 293.15


def coupling_of(study):
    """The study's coupling settings with the defaults filled in."""
    return {k: float(study.get("coupling", {}).get(k, v)) if k != "iterations"
            else int(study.get("coupling", {}).get(k, v)) for k, v in COUPLING_DEFAULTS.items()}


def coupled_joule(inputs):
    """A joule study solves electric and heat together when a conducting body's sigma is a table."""
    return inputs["kind"] in ("joule", "thermo_structural") and "electric" in inputs \
        and any(is_table(v) for v in inputs["electric"]["sigma"].values())


def laws_of(by_body):
    """{body: float, ``TemperatureTable`` or None} of the inputs' numbers and tables."""
    from simcase import TemperatureTable
    return {b: (TemperatureTable(v["kelvin"], v["values"]) if is_table(v) else v) for b, v in by_body.items()}


def range_refusal(exc, materials, prop):
    """CAD_MATERIAL_RANGE ``range`` for a ``TableRangeError`` of a body's table (section 11)."""
    body = exc.region
    told = told_apart(exc.kelvin, exc.range[0], exc.range[1])
    return dict(ok=False, code="CAD_MATERIAL_RANGE",
                refused=f"Body {body} reaches {told[0]} K, outside the {prop.replace('_', ' ')} table of material "
                        f"{materials.get(body)} ({told[1]} to {told[2]} K); tables are not extrapolated.",
                params=dict(reason="range", material=materials.get(body), property=prop, body=body,
                            kelvin=exc.kelvin, range=list(exc.range)))


def coupling_refusal(exc):
    """CAD_COUPLING ``iterations`` for a ``CouplingError`` (section 11)."""
    params = dict(reason="iterations", iterations=exc.iterations, temperature_change_k=exc.temperature_change_k)
    if getattr(exc, "conductivity_change_rel", None) is not None and getattr(exc, "with_conductivity", True):
        params["conductivity_change_rel"] = exc.conductivity_change_rel
    if getattr(exc, "displacement_change_rel", None) is not None:
        params["displacement_change_rel"] = exc.displacement_change_rel
    if exc.interval is not None:
        params["interval"] = exc.interval
    at = f" in interval {exc.interval}" if exc.interval is not None else ""
    return dict(ok=False, code="CAD_COUPLING", params=params,
                refused=f"The coupled solve did not converge in {exc.iterations} iterations{at}. If the changes "
                        "alternate, a relaxation below 1 can help; otherwise allow more iterations.")


def _heat_problem(mesh, inputs, base):
    """The steady heat inputs of ``simcase.solve_joule3d_coupled`` and the loop's start (Q5)."""
    heat = inputs["heat"]
    prescribed = {int(n): kelvin for tag, kelvin in heat["fixed"].items() for n in np.unique(mesh.exposed[tag])}
    fixed = [heat["fixed"][faces[0]] for faces in heat["conditions"].values() if faces and faces[0] in heat["fixed"]]
    start = float(np.mean(fixed)) if fixed else START_KELVIN
    problem = dict(prescribed=prescribed, thermal_conductivity={b: heat["bodies"][b]["k"] for b in mesh.bodies},
                   heat_source_density=base, inward_heat_flux=dict(heat["flux"]) or None,
                   convection={t: tuple(v) for t, v in heat["convection"].items()} or None)
    return problem, start


class _Loop:
    """The transfers of a coupled joule loop across meshes (cad_document_v15.md section 9.5): the heat mesh's
    temperature onto the electric mesh, the Joule heat onto the heat mesh, the last kept."""

    def __init__(self, meshes):
        self.meshes, self.joule = meshes, None

    def to_electric(self, T):
        return self.meshes.interpolate("heat", "electric", np.asarray(T, dtype=float))

    def to_heat(self, q):
        self.joule = self.meshes.project("electric", "heat", "joule_w_m3", q)
        return self.joule


def _loop_meshes(mesh, meshes):
    """``(electric mesh, transfer or None)`` of a coupled joule loop on the heat mesh ``mesh``."""
    if meshes is None or not meshes.differ("electric", "heat"):
        return mesh, None
    return meshes.of("electric"), _Loop(meshes)


def _with_meshes(out, mesh, emesh, meshes, inputs, electric, loop):
    """A record's parts on several meshes: the heat mesh's field keeps the Joule heat it received, the
    electric mesh's entry its own fields (cad_document_v15.md section 10)."""
    if loop is None:
        return out
    out["field"]["joule_w_m3"] = cad_replay._packed(loop.joule, "<f8")
    out["meshes"] = {str(meshes.index("electric")): _field_and_surface(emesh, inputs, electric, None, None)}
    out["transfers"] = meshes.transfers(True)
    return out


def solve_coupled_joule(mesh, inputs, report, keep=False, meshes=None):
    """A steady joule study with a conductivity table (cad_document_v14.md section 9): the Picard loop, then
    the values of the converged state, the electric solve at sigma(T_k) and the T* it gives. With ``meshes``
    (cad_transfer.Meshes) whose electric mesh is not ``mesh``, the loop transfers at every iterate
    (cad_document_v15.md section 9.5); ``mesh`` is the heat mesh."""
    from simcase import CouplingError, TableRangeError, solve_joule3d_coupled
    from . import cad_transfer
    e = inputs["electric"]
    laws = laws_of(e["sigma"])
    emesh, loop = _loop_meshes(mesh, meshes)
    _, electrodes = _electrode_faces(emesh, e)
    galerkin, potentials = _electrodes(emesh, electrodes, e["potentials"])
    base = _sources(mesh, inputs, None)
    problem, start = _heat_problem(mesh, inputs, base)
    c = coupling_of(inputs["study"])
    report("electric")
    try:
        electric, solved, history, versions, sigma = solve_joule3d_coupled(
            galerkin, potentials, laws, problem, initial_temperature=start, tolerance_k=c["tolerance_k"],
            iterations=c["iterations"], relaxation=c["relaxation"], heat_mesh=mesh.galerkin,
            phase=lambda name: report(name, timing_only=True), transfer=loop)
    except cad_transfer.Refused as refused:
        return refused.answer
    except TableRangeError as exc:
        return range_refusal(exc, e["materials"], "electrical_conductivity")
    except CouplingError as exc:
        return coupling_refusal(exc)
    except ValueError as exc:
        if getattr(exc, "balance_error", None) is not None:
            return heat_refusal(exc)
        return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                    params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
    electric_version = versions["electric"]
    _, _, ev = solve_electric(emesh, inputs, element_sigma=sigma, solved=(electric, electric_version))
    T = np.asarray(solved.temperature)
    q = base + (np.asarray(electric.joule_power_density, dtype=float) if loop is None else loop.joule)
    hv = _steady_values(mesh, inputs, T, q)
    look = cad_contact_area.Look(emesh, inputs)
    look.see(sigma, electric)
    values = dict(electric=ev, heat=hv, coupling=dict(iterations=history["iterations"],
                                                      temperature_change_k=history["temperature_change_k"],
                                                      conductivity_change_rel=history["conductivity_change_rel"]))
    if keep:
        return dict(values=values, temperatures=[T], saved=None, electric=electric, version=versions["heat"],
                    joule=None if loop is None else loop.joule, contact=look.note())
    out = _field_and_surface(mesh, inputs, electric if loop is None else None, [T], None)
    return cad_contact_area.noted(dict(result="cad-joule-v3", solver_version=versions["heat"], values=values,
                                       **_with_meshes(out, mesh, emesh, meshes, inputs, electric, loop)), look.note())


def solve_transient_coupled_joule(mesh, inputs, report, keep=False, meshes=None):
    """A transient joule study with a conductivity table (cad_document_v14.md section 9): one Picard loop per
    interval; the electric part is the last interval's, the heat part gives the Joule heat per interval
    (section 10). ``meshes`` as for ``solve_coupled_joule``."""
    from simcase import CouplingError, TableRangeError, solve_transient_joule3d_coupled
    from . import cad_transfer
    e, study = inputs["electric"], inputs["study"]
    laws = laws_of(e["sigma"])
    emesh, loop = _loop_meshes(mesh, meshes)
    _, electrodes = _electrode_faces(emesh, e)
    galerkin, potentials = _electrodes(emesh, electrodes, e["potentials"])
    base = _sources(mesh, inputs, None)
    problem, _ = _heat_problem(mesh, inputs, base)
    problem["volumetric_heat_capacity"] = {b: inputs["capacity"][b] for b in mesh.bodies}
    times, saved = times_of(study)
    initial = np.full(len(mesh.nodes), float(study["initial_kelvin"]))
    for node, kelvin in problem["prescribed"].items():
        initial[node] = kelvin
    c = coupling_of(study)
    look, last = cad_contact_area.Look(emesh, inputs), {}

    def interval_done(k):
        look.see(last["sigma"], last["electric"])
        report("heat", k)
    report("electric")
    try:
        T, joule, electric, history, levels, versions, sigma = solve_transient_joule3d_coupled(
            galerkin, times, initial, potentials, laws, problem, tolerance_k=c["tolerance_k"],
            iterations=c["iterations"], relaxation=c["relaxation"], heat_mesh=mesh.galerkin,
            report=interval_done, phase=lambda name: report(name, timing_only=True), transfer=loop,
            on_electric=lambda sigma, electric: last.update(sigma=sigma, electric=electric))
    except cad_transfer.Refused as refused:
        return refused.answer
    except TableRangeError as exc:
        return range_refusal(exc, e["materials"], "electrical_conductivity")
    except CouplingError as exc:
        return coupling_refusal(exc)
    except ValueError as exc:
        if getattr(exc, "balance_error", None) is not None or getattr(exc, "interval", None) is not None:
            return heat_refusal(exc)
        return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                    params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
    _, _, ev = solve_electric(emesh, inputs, element_sigma=sigma, solved=(electric, versions["electric"]))
    capacity = {b: inputs["capacity"][b] for b in mesh.bodies}
    hv = _transient_values(mesh, inputs, times, T, base, capacity, levels, joule=joule)
    values = dict(electric=ev, heat=hv, coupling=history)
    if keep:
        return dict(values=values, temperatures=[T[i] for i in saved], saved=saved, electric=electric,
                    version=versions["heat"], joule=None if loop is None else loop.joule, contact=look.note())
    out = _field_and_surface(mesh, inputs, electric if loop is None else None, [T[i] for i in saved], saved)
    return cad_contact_area.noted(dict(result="cad-joule-v3", solver_version=versions["heat"], values=values,
                                       **_with_meshes(out, mesh, emesh, meshes, inputs, electric, loop)), look.note())


def solve(volume_mesh, inputs, report=None, reuse=None):
    """The child's work: ``{solver_version, values, field, surface}`` or a refusal. ``report(phase,
    interval)`` is called as each phase starts (interval 0) and after each part of a transient grid. ``reuse``
    is the parent's share of kept entries (cad_reuse, cad_stage7d2.md): an answer that is not a refusal adds
    ``reuse``, what the run took and computed, for the parent to keep."""
    from . import cad_reuse
    kept = cad_reuse.Kept(reuse)
    glued_seen().clear()
    answer = _solve(volume_mesh, inputs, report or (lambda phase, interval=0, timing_only=False: None), kept)
    if "refused" not in answer:
        answer = with_separated_warnings(answer, [c["tag"] for c in inputs.get("structure", {}).get("contacts", [])
                                                  if inputs["kind"] != "modes"])
        answer["reuse"] = kept.answer()
    return answer


class _KeptElectric:
    """A kept electric unit's arrays in the place of ``solve_electric3d``'s solution (cad_stage7d2.md
    section 4): what the record and the heat solve read of it."""

    def __init__(self, arrays):
        self.electric_potential = arrays["potential"]
        self.current_density = arrays["current"].reshape(-1, 3)
        self.joule_power_density = arrays["joule"]


def contact_note(mesh, inputs, electric):
    """The note of ``cad_contact_area`` for one electric solve whose conductivities are given by body, or None."""
    look = cad_contact_area.Look(mesh, inputs)
    look.see(inputs["electric"]["sigma"], electric)
    return look.note()


def electric_unit(mesh, inputs, kept):
    """``(electric, values, note)`` of a one-way electric unit (cad_stage7d2.md section 2), ``note`` that of ``cad_contact_area``
    or None: the kept entry of its key when its arrays fit ``mesh``, else the solve, kept for later runs. Raises the solve's
    ValueError."""
    from . import cad_reuse
    nodes, cells = len(mesh.nodes), len(mesh.cells)
    got = kept.take("electric", lambda a, d: (len(a["potential"]), len(a["current"]), len(a["joule"])) ==
                    (nodes, 3 * cells, cells) and isinstance(d.get("values"), dict))
    if got is not None:
        return _KeptElectric(got["arrays"]), got["data"]["values"], got["data"]["contact"]
    timer = cad_reuse.Timer()
    electric, _, values = solve_electric(mesh, inputs)
    note = contact_note(mesh, inputs, electric)
    kept.keep("electric", dict(potential=electric.electric_potential, current=electric.current_density,
                               joule=electric.joule_power_density), dict(values=values, contact=note), timer.seconds())
    return electric, values, note


def carried(source, values, target, location, unit):
    """A field of one solve as the next solve reads it, one way and on one mesh of first-order elements:
    ``values`` at the nodes (``location`` ``"node"``) or one per tetrahedron (``"element"``) of ``source``, handed
    to ``target`` through galerkin's coupling layer (``simcase.carry_field3d``), which compares the two meshes
    exactly. The values come back unchanged, and the next solve takes what comes back. Between two meshes of a
    run ``kept_transfer`` moves them."""
    from simcase import carry_field3d
    return carry_field3d(source.galerkin, values, target.galerkin, location=location, unit=unit)


def kept_transfer(meshes, kept, source, target, field, values):
    """A transfer of a one-way run (cad_stage7d2.md section 3.4): the kept entry of its key, with its
    ``transfers`` note, when its array fits the target mesh; else ``meshes``' interpolation (``field``
    ``temperature``) or projection, kept for later runs. ``values`` is a callable giving the source field."""
    from . import cad_reuse
    name = f"{source}>{target}"
    target_mesh = meshes.of(target)
    size = len(target_mesh.nodes) if field == "temperature" else len(target_mesh.cells)
    got = kept.take(name, lambda a, d: len(a["values"]) == size and isinstance(d.get("note"), dict))
    if got is not None:
        meshes.records[(source, target, field)] = got["data"]["note"]
        return got["arrays"]["values"]
    timer = cad_reuse.Timer()
    if field == "temperature":
        out = meshes.interpolate(source, target, values())
    else:
        out = meshes.project(source, target, field, values())
    kept.keep(name, dict(values=out), dict(note=meshes.records[(source, target, field)]), timer.seconds())
    return out


def _solve(volume_mesh, inputs, report, kept):
    if inputs["kind"] in STRUCTURAL_KINDS:
        from . import cad_structure
        return cad_structure.solve(volume_mesh, inputs, report, kept)
    if isinstance(volume_mesh, list):
        return _solve_meshes(volume_mesh, inputs, report, kept)
    mesh = Mesh(volume_mesh, inputs)
    kind = inputs["kind"]
    if kind == "joule" and coupled_joule(inputs):
        if transient(inputs["study"]):
            return solve_transient_coupled_joule(mesh, inputs, report)
        return solve_coupled_joule(mesh, inputs, report)
    out_values, electric, joule, version, note = {}, None, None, None, None
    if "electric" in inputs:
        report("electric")
        try:
            if kind == "joule":
                electric, out_values["electric"], note = electric_unit(mesh, inputs, kept)
            else:
                electric, version, out_values["electric"] = solve_electric(mesh, inputs)
                note = contact_note(mesh, inputs, electric)
        except ValueError as exc:
            return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                        params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
        joule = electric.joule_power_density
        if kind == "joule":                               # one way, one mesh: the heat solve reads it through the layer
            joule = carried(mesh, joule, mesh, "element", "W/m^3")
    temperatures, saved = None, None
    if kind != "electric":
        report("heat")
        try:
            temperatures, version, out_values["heat"], saved = solve_heat(
                mesh, inputs, joule if kind == "joule" else None, report=lambda k: report("heat", k))
        except ValueError as exc:
            return heat_refusal(exc)
    values = out_values.get("heat") if kind == "transient_heat" else out_values.get("electric") if kind == "electric" \
        else dict(electric=out_values["electric"], heat=out_values["heat"])
    # a joule record's generated_w includes the body's joule_w: the Joule heat is part of its source
    return cad_contact_area.noted(dict(solver_version=version, values=values,
                                       **_field_and_surface(mesh, inputs, electric, temperatures, saved)), note)


def _solve_meshes(volumes, inputs, report, kept):
    """A ``joule`` run whose electric part has its own mesh (cad_document_v15.md sections 8 to 10): the
    electric solve on its mesh, the Joule heat projected onto the heat mesh (section 9.3), the heat solve
    there; the record's top-level field is the heat mesh's, with the projected ``joule_w_m3``, and the
    electric mesh's field and surface are its ``meshes`` entry's."""
    from . import cad_transfer
    meshes = cad_transfer.Meshes(volumes, inputs, Mesh)
    emesh, hmesh = meshes.of("electric"), meshes.of("heat")
    if coupled_joule(inputs):
        run = solve_transient_coupled_joule if transient(inputs["study"]) else solve_coupled_joule
        return run(hmesh, inputs, report, meshes=meshes)
    values = {}
    report("electric")
    try:
        electric, values["electric"], note = electric_unit(emesh, inputs, kept)
    except ValueError as exc:
        return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                    params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
    try:
        joule = kept_transfer(meshes, kept, "electric", "heat", "joule_w_m3",
                              lambda: np.asarray(electric.joule_power_density, dtype=float))
    except cad_transfer.Refused as refused:
        return refused.answer
    report("heat")
    try:
        temperatures, version, values["heat"], saved = solve_heat(hmesh, inputs, joule,
                                                                  report=lambda k: report("heat", k))
    except ValueError as exc:
        return heat_refusal(exc)
    out = _field_and_surface(hmesh, inputs, None, temperatures, saved)
    out["field"]["joule_w_m3"] = cad_replay._packed(joule, "<f8")
    others = {str(meshes.index("electric")): _field_and_surface(emesh, inputs, electric, None, None)}
    return cad_contact_area.noted(dict(solver_version=version, values=values, **out, meshes=others,
                                       transfers=meshes.transfers(transient(inputs["study"]))), note)


def heat_refusal(exc):
    """CAD_HEAT for a heat solve's ValueError: with reason balance when it carries ``balance_error``."""
    error = getattr(exc, "balance_error", None)
    if error is None:
        return dict(ok=False, code="CAD_HEAT", refused=str(exc))
    params = dict(reason="balance", error_rel=error if math.isfinite(error) else None)
    if getattr(exc, "interval", None) is not None:
        params["interval"] = exc.interval
    return dict(ok=False, code="CAD_HEAT", refused="The heat solve failed its heat balance check.", params=params)


def surface_vertices(mesh, by_body):
    """``(nodes, bodies, local)`` of the surface's vertices: each vertex's mesh node and body (its position in
    ``mesh.bodies``), ascending by node and then body, and the vertex of every corner of the exposed triangles in
    the order of ``mesh.exposed``. With ``by_body`` a node on the exposed faces of several bodies (the rim of a
    bonded contact) is one vertex of each of them; without it, one vertex in all, and ``bodies`` is None."""
    corners = np.concatenate([mesh.exposed[t] for t in mesh.exposed]).ravel()
    if not by_body:
        nodes, local = np.unique(corners, return_inverse=True)
        return nodes, None, local
    owners = np.concatenate([np.full(3 * len(tri), mesh.bodies.index(cad_mesh.tag_bodies(t)[0]))
                             for t, tri in mesh.exposed.items()])
    keys, local = np.unique(corners.astype(np.int64) * len(mesh.bodies) + owners, return_inverse=True)
    return (*np.divmod(keys, len(mesh.bodies)), local)


def _field_and_surface(mesh, inputs, electric, temperatures, saved, by_body=False):
    """The record's field and surface. ``by_body`` (a structural record): the surface has one vertex per body at
    a node that the exposed faces of several bodies share, since the stress differs across a bonded contact."""
    pack = cad_replay._packed
    shown = [t for t in mesh.exposed if cad_mesh._shown(t)]
    field = dict(nodes_m=pack(mesh.nodes, "<f8"), tetrahedra=pack(mesh.cells, "<u4"), regions=pack(mesh.regions, "<u4"),
                 region_names=mesh.bodies, boundary_faces={t: pack(mesh.exposed[t], "<u4") for t in shown})
    if temperatures is not None:
        if saved is None:
            field["temperature_k"] = pack(temperatures[0], "<f8")
        else:
            times, _ = times_of(inputs["study"])
            field["temperature_k"] = [pack(t, "<f8") for t in temperatures]
            field["saved_s"] = [float(times[i]) for i in saved]
    if electric is not None:
        field["potential_v"] = pack(electric.electric_potential, "<f8")
        field["current_density_a_m2"] = pack(electric.current_density, "<f8")
        field["conducting_regions"] = [b for b in mesh.bodies if inputs["electric"]["sigma"][b] is not None]
    surface_tags = list(mesh.exposed)
    tris = [mesh.exposed[t] for t in surface_tags]
    used, _, local = surface_vertices(mesh, by_body)
    surface = dict(tags=surface_tags, nodes=pack(mesh.nodes, "<f8"), surface_nodes=pack(used, "<u4"),
                   surface_triangles=pack(local.reshape(-1, 3), "<u4"),
                   surface_faces=pack(np.concatenate([np.full(len(t), i) for i, t in enumerate(tris)]), "<u4"),
                   surface_regions=pack(np.concatenate([np.full(len(t), mesh.bodies.index(cad_mesh.tag_bodies(g)[0]))
                                                        for g, t in zip(surface_tags, tris)]), "<u4"))
    if temperatures is not None:
        surface["temperature"] = pack(temperatures[0][used], "<f4") if saved is None else \
            [pack(t[used], "<f4") for t in temperatures]
        surface["temperature_range"] = [float(min(t.min() for t in temperatures)), float(max(t.max() for t in temperatures))]
    if electric is not None:
        surface["potential"] = pack(electric.electric_potential[used], "<f4")
    if len(np.unique(used)) < len(used):
        surface["split"] = True                          # for the record's analysis_adapter; not in the record
    return dict(field=field, surface=surface)


# ---- the record ------------------------------------------------------------------------------------------

def _record_surface(s, solid, key):
    surface = cad_heat._surface(s, solid, key)
    for key in ("temperature", "potential", "displacement", "stress_reading", "von_mises", "principal_max", "principal_min",
                "mode_shapes"):
        if key in s:
            surface[key] = s[key]
    if "temperature_range" in s:
        surface.update(temperature_min=dict(value=s["temperature_range"][0], unit="K"),
                       temperature_max=dict(value=s["temperature_range"][1], unit="K"))
    for key, value in s.get("stress_ranges", {}).items():
        surface[key] = dict(value=value, unit="Pa")
    if "contact_pressure" in s:                          # cad_document_v17.md section 11.8
        surface["contact_pressure"] = s["contact_pressure"]
        for key, value in s["contact_ranges"].items():
            surface[key] = dict(value=value, unit="Pa")
        nodes = np.frombuffer(base64.b64decode(s["nodes"]), dtype="<f8").reshape(-1, 3)
        origin = np.asarray(surface["origin_m"], dtype=np.float64)
        unpack = lambda e: np.frombuffer(base64.b64decode(e), dtype="<u4")       # noqa: E731
        surface["contact_faces"] = {tag: dict(positions=cad_replay._packed((nodes[unpack(f["nodes"])] - origin)
                                                                           .astype(np.float32), "<f4"),
                                              indices=f["indices"], pressure=f["pressure"], displacement=f["displacement"])
                                    for tag, f in s["contact_faces"].items()}
    if "buckling_shapes" in s:                           # cad_document_v17.md section 17.7: last on the surface
        surface["buckling_shapes"] = s["buckling_shapes"]
    return surface


def _settings(built):
    return dict(h_mm=built["settings"]["h_mm"],
                **({"curve_tolerance_mm": built["settings"]["curve_tolerance_mm"]}
                   if "curve_tolerance_mm" in built["settings"] else {}))


def record(run_id, model, study, built, solved, solid, meshes=None):
    """The run's record. ``meshes`` (``mesh_run``'s, several meshes, cad_document_v15.md section 10) adds
    ``meshes`` after ``mesh``, each other mesh's entry with its ``field`` and ``surface`` (from the child's
    ``meshes``), and ``transfers`` after ``versions``."""
    from .cad_structure import listed_solid
    # cad_document_v16.md section 18.5: a study listing its bodies has their surface only, its regions those bodies
    surface = _record_surface(solved["surface"], listed_solid(solid, study.get("bodies"))
                              if study["kind"] in STRUCTURAL_KINDS else solid, built["key"])
    settings = _settings(built)
    adapter = STRUCTURAL_ADAPTER_VERSION if study["kind"] in STRUCTURAL_KINDS else ANALYSIS_ADAPTER_VERSION
    if solved["surface"].get("split"):
        adapter = SPLIT_SURFACE_ADAPTER_VERSION
    versions = dict(**built["versions"], galerkin=solved["solver_version"], analysis_adapter=adapter)
    from . import cad_assembly
    stats = built["stats"]
    if "solved_tetrahedra" in solved:                    # cad_document_v16.md section 18.5: right after tetrahedra
        stats = {k: v for key, value in stats.items()
                 for k, v in ([(key, value), ("solved_tetrahedra", solved["solved_tetrahedra"])]
                              if key == "tetrahedra" else [(key, value)])}
    out = dict(result=solved.get("result", RESULTS[study["kind"]]), run=run_id, document=model, study=study["id"],
               settings=settings, mesh_key=built["key"],
               mesh=dict(stats, **solved["mesh"]) if "mesh" in solved else stats)
    if "solver" in solved:
        out["solver"] = solved["solver"]                 # cad_document_v16.md section 15.5, order 2 only
    if meshes:
        maps = solved.get("meshes", {})
        entries = []
        for i, m in enumerate(meshes):
            entry = dict(parts=m["parts"], mesh_key=m["built"]["key"], settings=_settings(m["built"]),
                         nodes=m["built"]["stats"]["nodes"], tetrahedra=m["built"]["stats"]["tetrahedra"])
            if not m["own"]:
                got = maps[str(i)]
                entry.update(field=got["field"], surface=_record_surface(got["surface"], m["prepared"]["solid"],
                                                                         m["built"]["key"]))
            entries.append(entry)
        out["meshes"] = entries
    out["versions"] = versions
    if "stiff_cells" in solved:
        out["stiff_cells"] = solved["stiff_cells"]       # cad_document_v16.md section 20, order 1 only
    if "flat_maxima" in solved:
        out["flat_maxima"] = solved["flat_maxima"]       # section 22
    if "held_edge_maxima" in solved:
        out["held_edge_maxima"] = solved["held_edge_maxima"]     # section 26
    cad_contact_area.noted(out, solved.get(cad_contact_area.KEY))    # cad_document_v17.md section 13
    if meshes:
        out["transfers"] = solved.get("transfers", [])
    out.update(values=solved["values"], maps="kept", field=solved["field"], surface=surface)
    return cad_assembly.with_instances(out)


def depths(solid, mesh_role):
    """{body: its depth bound in mm} (cad_document_v15.md section 9.4): the largest over the body's curved
    faces of each face's bound (``cad_mesh.transfer_depths``, its test hook included); a body without curved
    faces is left out, its depth 0."""
    out = {}
    for tag, bound in cad_mesh.transfer_depths(solid, mesh_role).items():
        for b in cad_mesh.tag_bodies(tag):
            out[b] = max(out.get(b, 0.0), bound)
    return out


def mesh_run(checked, jobs, fresh=False):
    """Mesh a checked run and check each mesh's limits: ``{"built", "meshes", "volume", "inputs"}`` or a
    refusal. One mesh is version 14's (``volume`` its volume mesh, the limits of version 12). Several
    (cad_document_v15.md section 8) are meshed in the order of the parts, each against its own parts' memory
    and, holding the heat part, the transient history's size; ``volume`` is then the list of their volume
    meshes and ``inputs["meshes"]`` tells the child which parts each holds, which is the study's own, and each
    body's depth bound in its PLC (section 9.4). ``fresh`` makes each mesh again even when one of its key is
    kept (a run asked to reuse nothing, cad_stage7d2.md section 6)."""
    from . import cad_limits, cad_parts
    prepared, bonded, model = checked["prepared"], checked["bonded"], checked["model"]
    meshes = checked.get("meshes") or []
    if len(meshes) <= 1:
        built = cad_mesh.mesh(dict(prepared, doc=model), jobs=jobs, fresh=fresh,
                              solve=(*solve_profile(checked), solves_once(checked)),
                              listed=listed_of(checked) if checked["study"]["kind"] in STRUCTURAL_KINDS else None)
        if not built["ok"]:
            return built
        # cad_document_v16.md section 11: a condition on a face the mesh gives no triangle, named before the solve
        parts = [part for part, _, _ in cad_parts.parts_of(model, checked["study"])]
        refusal = cad_mesh.no_triangle_refusal(model, built["volume_mesh"], parts,
                                               prepared["solid"].get("contacts") if listed_of_kind(checked) else None)
        if refusal:
            return refusal
        split = cad_mesh.split_nodes(cad_mesh.unpack_mesh(built["volume_mesh"]), set(bonded))
        nodes = len(split["nodes_m"])
        refusal = limit_refusal(timed(checked), nodes) or modes_record_refusal(checked, split) \
            or memory_refusal(checked, built, nodes, split)
        if refusal:
            return refusal
        return dict(built=built, meshes=None, volume=built["volume_mesh"], inputs=inputs_of(checked))
    kinds, steps = solve_profile(checked)
    done = []
    for m in meshes:
        mine = cad_parts.kinds_of(m["parts"], kinds)
        built = cad_mesh.mesh(dict(m["prepared"], doc=model), jobs=jobs, solve=(mine, steps), fresh=fresh)
        if not built["ok"]:
            return built
        refusal = cad_mesh.no_triangle_refusal(model, built["volume_mesh"], m["parts"])
        if refusal:
            return refusal
        nodes = len(cad_mesh.split_nodes(cad_mesh.unpack_mesh(built["volume_mesh"]), set(bonded))["nodes_m"])
        refusal = (limit_refusal(timed(checked), nodes) if "heat" in m["parts"] else None) or \
            cad_limits.after_meshing_refusal(mine, built["stats"]["tetrahedra"], nodes, steps)
        if refusal:
            return refusal
        done.append(dict(parts=list(m["parts"]), settings=dict(m["settings"]), prepared=m["prepared"], built=built,
                         own=m["prepared"] is prepared))
    inputs = inputs_of(checked)
    inputs["meshes"] = [dict(parts=m["parts"], own=m["own"], key=m["built"]["key"],
                             depth_mm=depths(m["prepared"]["solid"], m["parts"][0])) for m in done]
    own = next(m for m in done if m["own"])
    return dict(built=own["built"], meshes=done, volume=[m["built"]["volume_mesh"] for m in done], inputs=inputs)


def run(doc, study_id, h_mm=None, curve_tolerance_mm=None, *, jobs, reuse=True):
    """A study run, synchronously: the checks, the mesh, the limits and the solve in a child process; the
    record carries ``measured`` (cad_measured) with ``reuse`` (cad_stage7d2.md section 5). ``reuse`` False
    asks for a full recompute: nothing kept is used, and what the run computes is kept (section 6)."""
    from . import cad_measured, cad_reuse
    import time
    t0 = time.perf_counter()
    if not isinstance(doc, dict):
        return cad_replay.replay(doc)
    checked = check(doc, study_id, h_mm, curve_tolerance_mm)
    if "refusal" in checked:
        return checked["refusal"]
    prepared, study = checked["prepared"], checked["study"]
    meshed = mesh_run(checked, jobs, fresh=not reuse)
    if not meshed.get("ok", True):
        return meshed
    built, inputs = meshed["built"], meshed["inputs"]
    plan = cad_reuse.plan(inputs, meshed, enabled=reuse)
    run_id = uuid.uuid4().hex
    if not jobs.claim_slot(run_id):
        return _refused("CAD_HEAT_BUSY", "A 3D computation is running. Try again when it finishes.")
    try:
        from . import cad_limits, cad_memory
        from . import cad_structure_p2
        child_start = time.perf_counter()
        # the solve child runs under the study memory limit (cad_memory): a factorization that outgrows it is
        # stopped and answered with CAD_RESULT_LIMIT memory
        def attempt(given, timeout):
            # the child's own time limit, which bounds its order 2 iteration (cad_structure_p2.take_time_left)
            given = dict(given, **{cad_structure_p2.TIME_LEFT_KEY: timeout})
            limit = cad_limits.limit_mb()
            proc = cad_memory.popen([sys.executable, "-m", __spec__.name], limit,
                                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                    env=cad_limits.child_environment(limit))
            try:
                stdout, stderr = proc.communicate(json.dumps([meshed["volume"], given, plan.child()]).encode(),
                                                  timeout=timeout)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.communicate()
                raise
            if proc.returncode:
                failure = cad_memory.child_failure(proc.returncode, stderr, limit)
                # stopped for memory, else the reason the child's stderr gives (its last exception line)
                return failure if failure is not None else cad_memory.worker_refusal(stderr)
            return json.loads(stdout)
        solved = attempt(inputs, TIME_LIMIT_S)
        if cad_structure_p2.retry_after_memory_stop(solved, inputs):
            # cad_document_v16.md section 15.4: an order 2 factorization stopped at the memory limit; the same mesh
            # and inputs are solved once more with the iteration alone, in the time that remains
            remaining = TIME_LIMIT_S - (time.perf_counter() - child_start)
            if remaining < cad_structure_p2.RETRY_MIN_S:
                solved.pop("measured", None)
                return cad_structure_p2.without_retry(solved, remaining)
            first = solved
            solved = cad_structure_p2.with_memory_stop(
                attempt(dict(inputs, **{cad_structure_p2.RETRY_KEY: True}), remaining), first)
        child = solved.pop("measured", None)
        if "refused" in solved:
            solved.pop("reuse", None)
            return solved
        reused = plan.finish(solved)
        out = record(run_id, doc, study, built, solved, prepared["solid"], meshed["meshes"])
        out["measured"] = cad_measured.measured(t0, child_start, child)
        out["measured"]["reuse"] = reused
        from . import cad_amounts, cad_assembly, cad_current
        # section 4.9: a run of an accepted body says so, as the job route's record does (cad_runs)
        out = cad_assembly.with_accepted(out, cad_assembly.accepted_bodies(prepared["solid"]))
        return cad_current.beside(cad_amounts.beside(dict(ok=True, record=out), prepared["solid"]))
    except subprocess.TimeoutExpired:
        return _refused("CAD_RUN_TIMEOUT", "The study run exceeded its time limit.")
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        return _refused("CAD_HEAT", f"The study worker did not finish ({type(exc).__name__}).")
    finally:
        jobs.release_slot(run_id)


def _reply(volume_mesh, inputs, reuse=None, clock=None, limit_mb=None):
    from . import cad_measured, cad_memory, cad_structure_p2
    cad_structure_p2.take_time_left(inputs)
    clock = clock or cad_measured.Clock()
    from simcase import record_factorizations
    try:
        with record_factorizations(on_factor=clock.factored):
            answer = solve(volume_mesh, inputs, report=lambda phase, interval=0, timing_only=False: clock.enter(phase),
                           reuse=reuse)
    except MemoryError as exc:
        # the backstop's refusal; without a backstop (macOS) the watchdog did not fire: the generic failure
        answer = (cad_memory.memory_error_refusal(limit_mb if limit_mb is not None else cad_limits_mb())
                  or dict(ok=False, code="CAD_HEAT", refused=f"The solve ran out of memory: {exc!r}"))
    except (ArithmeticError, RuntimeError, ValueError) as exc:
        answer = dict(ok=False, code="CAD_HEAT", refused=str(exc))
    answer["measured"] = cad_measured.child_measured(clock)
    return answer


def cad_limits_mb():
    from . import cad_limits
    return cad_limits.limit_mb()


if __name__ == "__main__":
    from . import cad_measured as _measured, cad_memory as _memory
    _clock = _measured.Clock()
    _limit = _memory.enter_child(_memory.emit_refusal_line(int(os.environ.get(_memory.CAP_ENV) or 0),
                                                          measured=lambda: _measured.child_measured(_clock)))
    print(json.dumps(_reply(*json.load(sys.stdin), clock=_clock, limit_mb=_limit), separators=(",", ":"),
                     allow_nan=False))
