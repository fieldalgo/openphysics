# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady conduction on the tetrahedra of every body of a CAD model (cad_document_v6.md section 9)."""
import base64
import copy
import json
import math
import os
import subprocess
import sys
import uuid
from decimal import Decimal

import numpy as np

from . import cad_mesh, cad_replay

THERMAL = cad_mesh.THERMAL
HEAT_ADAPTER_VERSION = 3
#: a request field that was not sent (None is a value the request carried)
ABSENT = object()

#: document versions that carry their own materials, sources and conditions (cad_document_v6.md
#: section 9; versions 7 to 13 keep them, section 11 of cad_document_v7.md, section 9 of versions 8 and 9,
#: section 12 of versions 10 to 13)
OWN_PHYSICS = tuple(range(6, cad_replay.DOCUMENT_VERSION + 1))
#: versions with studies (cad_document_v10.md on): a run without a study reads the thermal conditions only
STUDY_VERSIONS = tuple(range(10, cad_replay.DOCUMENT_VERSION + 1))


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


def _conditions(doc):
    conditions = doc.get("conditions") if isinstance(doc, dict) else None
    return [c for c in conditions if isinstance(c, dict)] if isinstance(conditions, list) else []


def unresolved_refusal(doc):
    """The CAD_UNRESOLVED refusal for a version 4–7 document with an unresolved condition, else None.

    Meshing, solving and recomputing from the current model all refuse such a document
    (cad_document_v4.md section 6, v6 section 6 for every kind). The message names the first such
    condition and its face. The document need not be validated yet: this check only reads.
    """
    if not isinstance(doc, dict) or doc.get("version") not in (4, 5, *OWN_PHYSICS):
        return None
    for c in _conditions(doc):
        if isinstance(c.get("unresolved"), list) and c["unresolved"]:
            item = c["unresolved"][0]
            face = item.get("face") if isinstance(item, dict) else None
            return dict(ok=False, code="CAD_UNRESOLVED", condition=c.get("id"), face=face,
                        refused=f"Condition {c.get('id')} has an unresolved face {face}; "
                                "resolve or delete it before meshing or solving.")
    return None


def _number(value, low=None, high=None, low_open=False):
    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)) or not math.isfinite(float(value)):
        return False
    v = float(value)
    return (low is None or (v > low if low_open else v >= low)) and (high is None or v <= high)


# ---- version 1-5 runs (section 9): the request's conductivity and source, upgraded in memory -------

def upgrade_to_v6(doc):
    """A version 1–5 document as the current version (version 6 section 11, version 7 section 11),
    or a refusal: (document, refusal).

    Version 5 takes `version` 6 and empty `materials`, `bodies` and `interfaces` here, then
    ``upgrade_v6`` brings it to the current version. Versions 1–4 go through the worker's upgrade
    (the document reader, ``cad_replay.upgrade``), which gives the same bytes as Studio's and
    returns the current version; without it such a run is refused. A run record embeds this
    document, so a version 1–5 run saves the current version (cad_document_v7.md section 11,
    cad_document_v8.md section 9)."""
    if doc.get("version") == 5:
        out = {k: copy.deepcopy(v) for k, v in doc.items()}
        out.update(version=6, materials=[], bodies=[], interfaces=[])
        order = ["format", "version", "name", "unit", "next_id", "workplanes", "commands", "materials", "bodies",
                 "interfaces", "conditions"]
        return upgrade_v6({k: out[k] for k in order if k in out}), None
    upgrade = getattr(cad_replay, "upgrade", None)
    if upgrade is None:
        return None, _refused("CAD_WORKER", "This Studio server cannot upgrade a CAD document of this version yet.")
    reply = upgrade(doc)
    return (reply["document"], None) if reply.get("ok") else (None, reply)


def upgrade_v6(doc6):
    """A version 6 document as the current version, step by step: from version 7, `version` 7 and
    `"files": []` inserted after `next_id` (cad_document_v7.md section 11); from version 8 on, the
    version (section 9 of cad_document_v8.md and cad_document_v9.md); from version 10 on, `"studies": []`
    appended after `conditions` (cad_document_v10.md section 12); versions 11 to 15 change the version only
    (section 12 of cad_document_v11.md to cad_document_v15.md), and versions 16 and 17 too (cad_document_v16.md
    section 11, cad_document_v17.md section 1). Nothing else changes."""
    current = cad_replay.DOCUMENT_VERSION
    assert 6 <= current <= 17, current
    out = doc6
    if current >= 7:
        out = {}
        for key, value in doc6.items():
            out[key] = 7 if key == "version" else value
            if key == "next_id":
                out["files"] = []
    if current >= 8:
        out = {**out, "version": current}
    if current >= 10:
        out = {**out, "studies": []}
    return out


def assign_run_material(doc6, bodies, conductivity, source):
    """Section 9: one material {"id": "mat<next_id>", "name": "Material", "thermal_conductivity": k}
    (next_id then advances by one) and, for every body the model makes and does not consume, in the
    order of its `new` feature, {"body", "material"} with `heat_source_density` only when it is not 0.
    The bytes match Studio's assignRunMaterial (workspace-cad-physics.mjs)."""
    out = copy.deepcopy(doc6)
    material = f"mat{out['next_id']}"
    out["next_id"] += 1
    k = int(conductivity) if float(conductivity).is_integer() else float(conductivity)
    out["materials"] = [{"id": material, "name": "Material", "thermal_conductivity": k}]
    q = int(source) if float(source).is_integer() else float(source)
    out["bodies"] = [dict(body=b, material=material, **({"heat_source_density": q} if source else {})) for b in bodies]
    return out


# ---- the checks between the PLC and the mesh (section 9 order) ---------------------------------------

def separated_pairs(doc, contact_separated=False):
    """The pairs meshed apart: the `separated` entries, and with ``contact_separated`` the `contact` ones too. A pair
    in contact is meshed as the state its study solves it as (cad_document_v17.md section 11.2): apart in a structural
    or modes study, as bonded in the heat, electric and Joule runs."""
    states = ("separated", "contact") if contact_separated else ("separated",)
    return {frozenset(i["bodies"]) for i in doc.get("interfaces", []) if i.get("state") in states}


def bonded_contacts(doc, solid, contact_separated=False):
    """The contact tags of the touching pairs that are bonded (no `separated` entry; section 5). A `contact` entry
    is bonded here unless ``contact_separated`` (cad_document_v17.md section 11.2)."""
    separated = separated_pairs(doc, contact_separated)
    return [c["tag"] for c in solid.get("contacts", []) if frozenset(c["bodies"]) not in separated]


def conflict_refusal(doc, plc, bonded):
    """CAD_CONDITION_CONFLICT (section 6): two fixed temperatures with different values whose exposed
    parts meet, that is share a PLC vertex that stays one node after the node split of section 8:
    both faces of one body, or of bodies joined at that vertex through bonded contact facets."""
    fixed = []
    for c in _conditions(doc):
        if c.get("kind", "fixed_temperature") == "fixed_temperature":
            fixed += [(face, float(c["kelvin"])) for face in c.get("faces", [])]
    if len(fixed) < 2:
        return None
    vertices = {}
    for tag, facet in zip(plc.tags, plc.facets):
        vertices.setdefault(tag, set()).update(v for loop in facet for v in loop)
    joined = {}                          # vertex -> {body: group}, through bonded contact facets
    for tag, facet in zip(plc.tags, plc.facets):
        if tag in bonded:
            a, b = cad_mesh.tag_bodies(tag)
            for v in {v for loop in facet for v in loop}:
                groups = joined.setdefault(v, {})
                ga, gb = groups.get(a, {a}), groups.get(b, {b})
                merged = ga | gb
                for body in merged:
                    groups[body] = merged

    def meet(f, g):
        bf, bg = cad_mesh.tag_bodies(f)[0], cad_mesh.tag_bodies(g)[0]
        for v in vertices.get(f, set()) & vertices.get(g, set()):
            if bf == bg or bg in joined.get(v, {}).get(bf, {bf}):
                return True
        return False

    for i, (f, kf) in enumerate(fixed):
        for g, kg in fixed[i + 1:]:
            if kf != kg and meet(f, g):
                return _refused("CAD_CONDITION_CONFLICT", f"Faces {f} and {g} meet but have different fixed "
                                "temperatures.", faces=[f, g])
    return None


def overlap_refusal(doc):
    """CAD_CONDITION_OVERLAP (section 6): a face in two thermal conditions, or in two mesh_size
    conditions. The document reader refuses such a document first; this guards the solve's own
    input, since one face can take one value of each category only."""
    seen = {}
    for c in _conditions(doc):
        kind = c.get("kind", "fixed_temperature")
        category = "mesh_size" if kind == "mesh_size" else "thermal"
        for face in c.get("faces", []) if isinstance(c.get("faces"), list) else []:
            if (category, face) in seen:
                return _refused("CAD_CONDITION_OVERLAP", f"Face {face} is in conditions {seen[(category, face)]} and {c.get('id')}.",
                                face=face, condition=c.get("id"), kind=kind)
            seen[(category, face)] = c.get("id")
    return None


def material_refusal(doc, solid):
    """CAD_MATERIAL_MISSING (section 4): the first body of the model without a material entry."""
    has = {e["body"] for e in doc.get("bodies", []) if e.get("material")}
    for b in solid["bodies"]:
        if b["id"] not in has:
            return _refused("CAD_MATERIAL_MISSING", f"Body {b['id']} has no material; assign one before solving.",
                            body=b["id"])
    return None


def thermal_groups(solid, bonded):
    """The bodies joined by bonded contact areas (section 9), each group in the reply's order."""
    order = [b["id"] for b in solid["bodies"]]
    group = {b: {b} for b in order}
    for c in solid.get("contacts", []):
        if c["tag"] in bonded:
            merged = group[c["bodies"][0]] | group[c["bodies"][1]]
            for b in merged:
                group[b] = merged
    out, seen = [], set()
    for b in order:
        if b not in seen:
            seen |= group[b]
            out.append([x for x in order if x in group[b]])
    return out


def anchor_refusal(doc, solid, bonded):
    """CAD_HEAT_ANCHOR (section 9): a thermal group without an exposed face of a fixed temperature or
    convection condition."""
    faces = cad_mesh.faces_of_solid(solid)
    anchored = set()
    for c in _conditions(doc):
        if c.get("kind", "fixed_temperature") in ("fixed_temperature", "convection"):
            for face in c.get("faces", []):
                entry = faces.get(face)
                if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) > 0:
                    anchored.add(cad_mesh.tag_bodies(face)[0])
    for group in thermal_groups(solid, bonded):
        if not anchored & set(group):
            return _refused("CAD_HEAT_ANCHOR", "Assign a fixed face temperature before running.", bodies=group)
    return None


# ---- the solve (subprocess) ---------------------------------------------------------------------------

def solver_inputs(doc, solid, bonded):
    """What the solve takes from the document and the reply, in SI units and PLC tags."""
    materials = {m["id"]: float(m["thermal_conductivity"]) for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    bodies = {b["id"]: dict(k=materials[entries[b["id"]]["material"]],
                            q=float(entries[b["id"]].get("heat_source_density", 0))) for b in solid["bodies"]}
    fixed, flux, convection = {}, {}, {}
    for c in _conditions(doc):
        kind = c.get("kind", "fixed_temperature")
        for face in c.get("faces", []):
            if kind == "fixed_temperature":
                fixed[face] = float(c["kelvin"])
            elif kind == "heat_flux":
                flux[face] = float(c["flux"])
            elif kind == "convection":
                convection[face] = [float(c["coefficient"]), float(c["ambient_kelvin"])]
    faces = cad_mesh.faces_of_solid(solid)
    references = [r for r, f in faces.items() if not r.startswith("?") and f.get("exposed_area_mm2", f["area_mm2"]) > 0]
    conditions = {c["id"]: list(c["faces"]) for c in _conditions(doc) if c.get("kind", "fixed_temperature") in THERMAL}
    contacts = [dict(tag=c["tag"], bodies=list(c["bodies"]), area_mm2=float(c["area_mm2"]),
                     state="bonded" if c["tag"] in bonded else "separated") for c in solid.get("contacts", [])]
    return dict(bodies=bodies, fixed=fixed, flux=flux, convection=convection, references=references,
                conditions=conditions, contacts=contacts, bonded=list(bonded))


def _gradients(xyz):
    """The P1 basis gradients (T, 4, 3) and volumes (T,) of tetrahedra with corners ``xyz`` (T, 4, 3)."""
    edges = xyz[:, 1:] - xyz[:, :1]                         # rows p1 - p0, p2 - p0, p3 - p0
    upper = np.linalg.inv(edges).transpose(0, 2, 1)          # gradients of the barycentrics 1..3
    return np.concatenate([-upper.sum(axis=1, keepdims=True), upper], axis=1), np.linalg.det(edges) / 6


def held_rates(nodes, sides, bodies, residuals, held, bonded):
    """The rates of held faces and of bonded contacts (cad_document_v6.md and cad_document_v10.md section 9 as
    amended in version 13): ``(into, contacts)``, ``into[tag]`` the rate into the solid through each held face
    (a ``fixed_temperature`` or ``potential`` face) and ``contacts[tag]`` the rate out of body a through each
    bonded contact ``~a|b``.

    ``residuals`` maps each body to its element residual r (positive into the body, natural loads already taken
    off), ``sides`` each body's triangles by tag. Each held node gives each body a share: the assembled residual
    R (the sum of the bodies' r) to the body when only its held faces reach the node, the body's own r when held
    faces of several bodies do, nothing elsewhere. A body's share is split among its held faces by the
    consistent boundary flux where they share nodes (``heat_rates_by_name``), so a condition's rate, the sum of
    its faces', is the sum of R over its nodes. A contact's rate out of a sums share_a - r_a over its nodes:
    nothing at a held node, -r_a at a free one, as before the amendment, bit for bit where no held face reaches
    the contact. Where three or more bodies meet at an edge, ``held_shares`` and ``meeting_rates`` say what goes where
    (cad_document_v17.md section 14)."""
    from simcase import heat_rates_by_name
    R = np.zeros(len(nodes))
    for b in bodies:
        if b in residuals:
            R = R + residuals[b]
    reach = {b: np.zeros(len(nodes), dtype=bool) for b in bodies}
    for b in bodies:
        for t, tri in sides.get(b, {}).items():
            if t in held:
                reach[b][np.unique(tri)] = True
    count = sum(m.astype(int) for m in reach.values()) if reach else np.zeros(len(nodes), dtype=int)
    faces_of = bonded_faces(sides, bodies, residuals, bonded)
    meeting, parts = meeting_contacts(faces_of, len(nodes)), {}
    for t in meeting:
        tri = np.asarray(faces_of[t])
        p = np.asarray(nodes)[tri]
        third = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)[:, None] / 6.0 * np.ones(3)
        parts[t] = tri, third, third
    shares = held_shares(residuals, R, reach, parts)
    into, contacts = {}, {}
    for b, share in shares.items():
        faces = {t: tri for t, tri in sides.get(b, {}).items() if t in held}
        if faces:
            into.update(heat_rates_by_name(nodes, faces, {t: np.unique(tri) for t, tri in faces.items()}, share))
        keys = {t: tri for t, tri in faces_of.items() if cad_mesh.tag_bodies(t)[0] == b and t not in meeting}
        if keys:
            rates = heat_rates_by_name(nodes, keys, {t: np.unique(tri) for t, tri in keys.items()}, residuals[b] - share)
            contacts.update((t, -float(x)) for t, x in rates.items())
    contacts.update(meeting_rates(parts, {b: share - residuals[b] for b, share in shares.items()}, count > 0))
    return into, contacts


def bonded_faces(sides, bodies, residuals, bonded):
    """The faces of each bonded contact ``~a|b``, as a has them, by its tag."""
    return {t: f for b in bodies if b in residuals for t, f in sides.get(b, {}).items() if t in bonded and cad_mesh.tag_bodies(t)[0] == b}


def meeting_contacts(faces, size):
    """The tags of ``faces`` ({contact tag: its faces}) that share a node with another: three bodies or more meet there."""
    count = np.zeros(size, dtype=int)
    for f in faces.values():
        count[np.unique(f)] += 1
    return [t for t, f in faces.items() if (count[f] > 1).any()]


def held_shares(residuals, assembled, reach, parts):
    """``{b: (N,)}``, what enters each body through its held faces at each node (``held_rates``): the ``assembled`` residual where
    its held faces alone ``reach`` the node, its own where those of several bodies do.

    Where held faces of several bodies and a body without one meet at a node, that body's residual enters through the held
    faces too, and comes to it over the contacts ``parts`` (cad_document_v17.md section 14): each of the others takes, beside its
    own residual, what goes on from it over its contacts. Until then the residual was in no rate at all."""
    count = np.sum([reach[b] for b in residuals], axis=0) if residuals else 0
    shares = {b: np.where(reach[b], np.where(count > 1, r, assembled), 0.0) for b, r in residuals.items()}
    touched = np.zeros(len(assembled), dtype=bool)
    for t, (faces, _load, _mass) in parts.items():
        for b in cad_mesh.tag_bodies(t):
            touched[np.unique(faces)] |= ~reach[b][np.unique(faces)]
    left = touched & (count > 1)
    if left.any():
        flows = _meeting_flows(parts, {b: share - residuals[b] for b, share in shares.items()}, count > 0, left,
                               {b: ~r for b, r in reach.items()})
        for t, flow in flows.items():
            first, second = cad_mesh.tag_bodies(t)
            shares[first] = shares[first] + np.where(left & reach[first], flow, 0.0)
            shares[second] = shares[second] - np.where(left & reach[second], flow, 0.0)
    return shares


def meeting_rates(parts, out, held):
    """``{tag: rate}`` out of body a over each contact ``~a|b`` of ``parts``, contacts that meet others at an edge
    (cad_document_v17.md section 14). ``parts[tag]`` is ``(faces, load, mass)``: each face's nodes, the integral of their shape
    functions over the face and that of their squares. ``out[b]`` (N,) is what leaves body b over its contacts at each node,
    and ``held`` (N,) the nodes of held faces. At a node of one contact the rate is what leaves a there, and at one of several
    that of ``_meeting_flows``."""
    if not parts:
        return {}
    several = _several(parts, len(held))
    flows = _meeting_flows(parts, out, held, several)
    rates = {}
    for t, (faces, _load, _mass) in parts.items():
        mine = np.unique(faces)
        rates[t] = math.fsum([float(out[cad_mesh.tag_bodies(t)[0]][mine[~several[mine]]].sum()), float(flows[t][mine[several[mine]]].sum())])
    return rates


def _several(parts, size):
    """(size,) the nodes of more than one contact."""
    count = np.zeros(size, dtype=int)
    for faces, _load, _mass in parts.values():
        count[np.unique(faces)] += 1
    return count > 1


def _meeting_flows(parts, out, held, at, known=None):
    """``{tag: (N,)}`` what goes from body a to b at the nodes ``at``, each of several contacts.

    What leaves a body there is the sum over its contacts. ``known[b]`` (N,) says where ``out[b]`` is given (everywhere without it).
    Where the bodies meet in a ring, as three around an edge do, the sums leave one rate open. The rates are taken as near as the
    sums allow, by the contacts' areas at the node, to the flux density that each contact has at the nodes next to it, which a
    uniform flux meets exactly."""
    size, tags = len(held), list(parts)
    several = _several(parts, size)
    member, near, width = (np.zeros((len(tags), size), dtype=kind) for kind in (bool, float, float))
    for k, t in enumerate(tags):
        faces, load, mass = parts[t]
        member[k, faces] = True
        a = out[cad_mesh.tag_bodies(t)[0]]
        sound = member[k] & ~several & ~held
        weight = np.bincount(faces.ravel(), weights=load.ravel(), minlength=size)
        width[k] = np.bincount(faces.ravel(), weights=mass.ravel(), minlength=size)
        # the density next to a node of several contacts: over the free nodes of this contact alone in the faces around it
        pairs = np.unique(np.stack([np.repeat(faces, faces.shape[1], axis=1).ravel(), np.tile(faces, (1, faces.shape[1])).ravel()]), axis=1)
        pairs = pairs[:, several[pairs[0]] & sound[pairs[1]]]
        flow = np.bincount(pairs[0], weights=a[pairs[1]], minlength=size)
        over = np.bincount(pairs[0], weights=weight[pairs[1]], minlength=size)
        mean = a[sound].sum() / weight[sound].sum() if weight[sound].sum() > 0 else 0.0
        near[k] = weight * np.divide(flow, over, out=np.full(size, mean), where=over > 0)
    bodies = list(dict.fromkeys(b for t in tags for b in cad_mesh.tag_bodies(t)))
    nodes = np.flatnonzero(at)
    given = np.ones((len(bodies), len(nodes)), dtype=bool) if known is None else np.stack([known[b][nodes] for b in bodies])
    flows = np.zeros((len(tags), size))
    kinds, which = np.unique(np.concatenate([member[:, nodes], given]), axis=1, return_inverse=True)
    for i, kind in enumerate(kinds.T):
        here, mine = nodes[which.ravel() == i], np.flatnonzero(kind[:len(tags)])
        ends = [cad_mesh.tag_bodies(tags[k]) for k in mine]
        sums = [b for b, k in zip(bodies, kind[len(tags):]) if k and any(b in pair for pair in ends)]
        signs = np.array([[(b == pair[0]) - (b == pair[1]) for pair in ends] for b in sums], dtype=float).reshape(len(sums), len(mine))
        x, w = near[np.ix_(mine, here)].T, width[np.ix_(mine, here)].T
        w = w / w.max(axis=1, keepdims=True)
        if sums:
            left = np.stack([out[b][here] for b in sums], axis=1) - x @ signs.T
            push = np.linalg.pinv(np.einsum("bk,nk,ck->nbc", signs, w, signs), hermitian=True) @ left[..., None]
            x = x + w * (push[..., 0] @ signs)
        flows[np.ix_(mine, here)] = x.T
    return dict(zip(tags, flows))


def _solve(volume_mesh, inputs):
    from simcase import mesh3d_from_mesher, solve_steady_heat3d
    from . import cad_study

    built = cad_mesh.unpack_mesh(volume_mesh)
    split = cad_mesh.split_nodes(built, set(inputs["bonded"]))
    nodes, cells, regions, bodies = split["nodes_m"], split["tetrahedra"], split["regions"], split["bodies"]
    contact_tags = {c["tag"] for c in inputs["contacts"]}
    exposed = {t: tri for b in bodies for t, tri in split["sides"].get(b, {}).items() if t not in contact_tags}
    # A separated contact is two insulated traces after the split; galerkin names every exterior face.
    traces = {f"{t}@{b}": tri for b in bodies for t, tri in split["sides"].get(b, {}).items()
              if t in contact_tags and t not in inputs["bonded"]}
    traces, glued = cad_study._apart_of(traces, nodes)        # cad_document_v17.md section 16: triangles not parted
    cad_study.glued_seen().append((False, glued))
    mesh = mesh3d_from_mesher(dict(nodes=nodes, tetrahedra=cells, regions=regions, region_names=bodies,
                                   boundary_faces={**exposed, **traces}))
    prescribed = {}
    for tag, kelvin in inputs["fixed"].items():
        for node in np.unique(exposed[tag]):
            prescribed[int(node)] = kelvin
    k = {b: inputs["bodies"][b]["k"] for b in bodies}
    q = {b: inputs["bodies"][b]["q"] for b in bodies}
    solution, solver_version = solve_steady_heat3d(mesh, prescribed, k, heat_source_density=q if any(q.values()) else None,
                                                   inward_heat_flux=dict(inputs["flux"]) or None,
                                                   convection={t: tuple(v) for t, v in inputs["convection"].items()} or None)
    T = solution.temperature
    xyz = nodes[cells]
    grads, vol = _gradients(xyz)
    area = lambda tri: 0.5 * np.linalg.norm(np.cross(nodes[tri[:, 1]] - nodes[tri[:, 0]], nodes[tri[:, 2]] - nodes[tri[:, 0]]), axis=1)
    outward, generated, interfaces, per_body, residuals = {}, {}, {}, {}, {}
    for i, b in enumerate(bodies):
        mine = regions == i
        # this body's element residual R = K T - F - natural loads, positive into the body (section 9)
        g, v = grads[mine], vol[mine]
        local = np.einsum("tad,tbd,t->tab", g, g, v * k[b]) @ T[cells[mine]][..., None]
        residual = np.zeros(len(nodes))
        np.add.at(residual, cells[mine], local[..., 0] - (q[b] * v / 4)[:, None])
        for tag, tri in split["sides"].get(b, {}).items():
            if tag in inputs["flux"]:
                np.add.at(residual, tri, -(inputs["flux"][tag] * area(tri) / 3)[:, None])
            elif tag in inputs["convection"]:
                h, ambient = inputs["convection"][tag]
                a = area(tri)
                load = h * a[:, None] * (ambient / 3 - (T[tri] + T[tri].sum(axis=1, keepdims=True)) / 12)
                np.add.at(residual, tri, -load)
        residuals[b] = residual
        generated[b] = q[b] * float(v.sum())
        body_nodes = np.unique(cells[mine])
        per_body[b] = dict(generated_w=generated[b], volume_mm3=float(v.sum()) * 1e9,
                           minimum_k=float(T[body_nodes].min()), maximum_k=float(T[body_nodes].max()))
    # held faces from the assembled residual, bonded contacts from a's (section 9 as amended in version 13)
    into, contact_out = held_rates(nodes, split["sides"], bodies, residuals, set(inputs["fixed"]), set(inputs["bonded"]))
    for b in bodies:
        for tag, tri in split["sides"].get(b, {}).items():
            if tag in contact_tags:
                if tag.startswith(f"~{b}|"):
                    interfaces[tag] = float(contact_out[tag]) if tag in contact_out else 0.0
                continue
            if tag in into:
                rate = -float(into[tag])
            elif tag in inputs["flux"]:
                rate = -inputs["flux"][tag] * float(area(tri).sum())
            elif tag in inputs["convection"]:
                h, ambient = inputs["convection"][tag]
                rate = h * float((area(tri) * (T[tri].mean(axis=1) - ambient)).sum())
            else:
                rate = 0.0
            outward[tag] = outward.get(tag, 0.0) + rate
    values = dict(outward_w={r: outward.get(r, 0.0) for r in inputs["references"]},
                  conditions_w={c: math.fsum(outward.get(f, 0.0) for f in faces) for c, faces in inputs["conditions"].items()},
                  interfaces={c["tag"]: dict(w=interfaces.get(c["tag"], 0.0) if c["state"] == "bonded" else 0.0,
                                             area_mm2=c["area_mm2"], state=c["state"]) for c in inputs["contacts"]},
                  bodies=per_body,
                  balance_w=math.fsum(outward.values()) - math.fsum(generated.values()))
    # the field and the surface keep the faces with a reference only (section 9)
    pack = cad_replay._packed
    shown = [t for t in exposed if cad_mesh._shown(t)]
    field = dict(nodes_m=pack(nodes, "<f8"), tetrahedra=pack(cells, "<u4"), regions=pack(regions, "<u4"),
                 region_names=bodies, boundary_faces={t: pack(exposed[t], "<u4") for t in shown},
                 temperature_k=pack(T, "<f8"))
    surface_tags = list(exposed)
    tris = [exposed[t] for t in surface_tags]
    used, local = np.unique(np.concatenate(tris), return_inverse=True)
    surface = dict(tags=surface_tags, nodes=pack(nodes, "<f8"), surface_nodes=pack(used, "<u4"),
                   surface_triangles=pack(local.reshape(-1, 3), "<u4"),
                   surface_faces=pack(np.concatenate([np.full(len(t), i) for i, t in enumerate(tris)]), "<u4"),
                   surface_regions=pack(np.concatenate([np.full(len(t), bodies.index(cad_mesh.tag_bodies(g)[0]))
                                                        for g, t in zip(surface_tags, tris)]), "<u4"),
                   temperature=pack(T[used], "<f4"))
    return dict(solver_version=solver_version, values=values, field=field, surface=surface)


def _solve_p2(volume_mesh, inputs):
    """``_solve`` at order 2 (cad_document_v16.md section 28): the steady heat a thermo-structural study solves at
    order 2 (``cad_structure_p2.steady_heat``) on the ten-node mesh of the run's split mesh. The field keeps the linear
    mesh, its temperature every node (the N vertices, then the edge nodes) and ``quadratic_edges`` places the edge
    nodes; the surface shows the vertices; ``mesh`` gives ``element_order`` and ``quadratic_nodes``."""
    from . import cad_structure_p2, cad_study
    mesh = cad_study.Mesh(volume_mesh, dict(heat=inputs))
    lifted = cad_structure_p2.Lifted(mesh)
    path, version = {}, {}
    T, values = cad_structure_p2.steady_heat(lifted, dict(heat=inputs, study={}, kind="steady_heat"), path=path,
                                             version=version)
    solver_version = version["solver_version"]
    nodes, cells, regions, bodies, exposed = mesh.nodes, mesh.cells, mesh.regions, mesh.bodies, mesh.exposed
    pack = cad_replay._packed
    shown = [t for t in exposed if cad_mesh._shown(t)]
    vertices = T[:len(nodes)]
    field = dict(nodes_m=pack(nodes, "<f8"), tetrahedra=pack(cells, "<u4"), regions=pack(regions, "<u4"),
                 region_names=bodies, boundary_faces={t: pack(exposed[t], "<u4") for t in shown},
                 temperature_k=pack(T, "<f8"), quadratic_edges=pack(lifted.edges, "<u4"))
    surface_tags = list(exposed)
    tris = [exposed[t] for t in surface_tags]
    used, local = np.unique(np.concatenate(tris), return_inverse=True)
    surface = dict(tags=surface_tags, nodes=pack(nodes, "<f8"), surface_nodes=pack(used, "<u4"),
                   surface_triangles=pack(local.reshape(-1, 3), "<u4"),
                   surface_faces=pack(np.concatenate([np.full(len(t), i) for i, t in enumerate(tris)]), "<u4"),
                   surface_regions=pack(np.concatenate([np.full(len(t), bodies.index(cad_mesh.tag_bodies(g)[0]))
                                                        for g, t in zip(surface_tags, tris)]), "<u4"),
                   temperature=pack(vertices[used], "<f4"))
    solver = dict(preconditioner=path.get("preconditioner"), iterations=int(path.get("iterations") or 0),
                  factorized=bool(path.get("factorized")))
    return dict(solver_version=solver_version, values=values, field=field, surface=surface,
                mesh=dict(element_order=2, quadratic_nodes=lifted.quadratic_nodes), solver=solver)


def _surface(surface, solid, key):
    """The record's surface (as in version 5): the exposed faces of every body with their temperatures."""
    from .mesh3d_jobs import pack_surface_view

    arr = lambda e, d: np.frombuffer(base64.b64decode(e), dtype=d)
    arrays = dict(nodes=arr(surface["nodes"], "<f8").reshape(-1, 3), surface_nodes=arr(surface["surface_nodes"], "<u4"),
                  surface_triangles=arr(surface["surface_triangles"], "<u4").reshape(-1, 3),
                  surface_faces=arr(surface["surface_faces"], "<u4"), surface_regions=arr(surface["surface_regions"], "<u4"))
    bodies = [b["id"] for b in solid["bodies"]]
    lo = np.min([b["measure"]["bbox"]["min"] for b in solid["bodies"]], axis=0) * 0.001
    hi = np.max([b["measure"]["bbox"]["max"] for b in solid["bodies"]], axis=0) * 0.001
    view = dict(origin_m=((hi + lo) / 2).tolist(), half_extent_m=((hi - lo) / 2).tolist(), metres_per_unit=0.001,
                unit="mm", regions=[dict(name=b, void=False) for b in bodies],
                faces=[dict(id=i, axis=None, minus=[cad_mesh.tag_bodies(t)[0]], plus=[], names=[t] if cad_mesh._shown(t) else [])
                       for i, t in enumerate(surface["tags"])])
    view = pack_surface_view(view, arrays, dict(region_names=bodies, stats={}, diagnostics=[], estimate=None), key)
    return {k: view[k] for k in ("origin_m", "unit", "faces", "regions", "counts", "positions", "indices", "triangle_faces")}


def _request_refusal(doc, conductivity, heat_source_density):
    """Section 9: a version 6 to 13 document is the only source of materials and sources
    (cad_document_v7.md section 11, cad_document_v8.md section 9); a version 1–5 run takes a positive conductivity and a nonnegative
    source from the request."""
    if isinstance(doc, dict) and doc.get("version") in OWN_PHYSICS:
        for name, value in (("conductivity", conductivity), ("heat_source_density", heat_source_density)):
            if value is not ABSENT:
                return dict(ok=False, code="CAD_SCHEMA", path="/" + name,
                            refused=f"A version {doc['version']} document carries its own materials and heat sources.")
        return None
    if conductivity is ABSENT or not _number(conductivity, 0, None, low_open=True):
        return _refused("CAD_HEAT_K", "Provide a positive finite conductivity in W/(m K).")
    if heat_source_density is not ABSENT and not _number(heat_source_density, 0):
        return _refused("CAD_HEAT_SOURCE", "Provide a nonnegative finite heat source in W/m³.")
    return None


def check(doc, h_mm=None, conductivity=ABSENT, heat_source_density=ABSENT, curve_tolerance_mm=None):
    """The heat route's checks before meshing (cad_document_v6.md section 9): ``{prepared, model, bonded}``
    or ``{refusal}``; the estimate route shares them."""
    if not isinstance(doc, dict):            # the worker's reader names what is wrong with it
        return dict(refusal=cad_replay.replay(doc))
    # Version 10 (cad_document_v10.md section 9): a run without a study is this route, reading the
    # thermal and mesh_size conditions only; the record embeds the whole document.
    saved = doc
    if doc.get("version") in STUDY_VERSIONS:
        from . import cad_study
        doc = cad_study.model_for(doc, dict(kind="transient_heat"))
    refusal = _request_refusal(doc, conductivity, heat_source_density)
    if refusal:
        return dict(refusal=refusal)
    if doc.get("version") not in OWN_PHYSICS and doc.get("pending_temperatures"):
        return dict(refusal=_refused("CAD_BOUNDARY_RESELECT", "Reselect every unresolved temperature face before solving."))
    refusal = overlap_refusal(doc)
    if refusal:
        return dict(refusal=refusal)
    blocked = unresolved_refusal(doc)
    if blocked:
        return dict(refusal=blocked)
    # The worker replays the document as written; a version 1-5 run solves its in-memory upgrade.
    model = doc
    if doc.get("version") not in OWN_PHYSICS:
        model, refusal = upgrade_to_v6(doc)
        refusal = refusal or overlap_refusal(model)
        if refusal:
            return dict(refusal=refusal)
    prepared, refusal = cad_mesh.prepare(saved, h_mm, curve_tolerance_mm, model=model)
    if refusal:
        return dict(refusal=refusal)
    solid = prepared["solid"]
    if doc.get("version") not in OWN_PHYSICS:
        source = 0 if heat_source_density is ABSENT else heat_source_density
        model = assign_run_material(model, [b["id"] for b in solid["bodies"]], conductivity, source)
    bonded = bonded_contacts(model, solid)
    for test in (lambda: conflict_refusal(model, cad_mesh.Plc(solid), set(bonded)),
                  lambda: material_refusal(model, solid), lambda: anchor_refusal(model, solid, bonded)):
        refusal = test()
        if refusal:
            return dict(refusal=refusal)
    return dict(prepared=prepared, model=model, bonded=bonded)


#: cad_document_v16.md section 28: the time the solve child of a run at order 2 is given, s (the run route's own
#: limit, cad_runs.TIME_LIMIT_S); order 1 keeps its 180 s
ORDER2_CHILD_TIMEOUT_S = 900


def element_order_refusal(element_order):
    """cad_document_v16.md section 28.1: the run's ``element_order``, the whole number 1 or 2, or absent (ABSENT);
    CAD_SCHEMA at /element_order for a value that is not a whole number, CAD_RANGE for another whole number."""
    if element_order is ABSENT:
        return None
    if type(element_order) is not int:
        return dict(ok=False, code="CAD_SCHEMA", path="/element_order",
                    refused="element_order is the whole number 1 or 2, or left out.")
    if element_order not in (1, 2):
        return dict(ok=False, code="CAD_RANGE", path="/element_order",
                    refused="element_order is 1 (linear tetrahedra) or 2 (ten-node tetrahedra).")
    return None


def run(doc, h_mm=None, conductivity=ABSENT, heat_source_density=ABSENT, curve_tolerance_mm=None, *, jobs, t0=None,
        reuse=True, element_order=ABSENT):
    """The heat route (cad_document_v6.md section 9); the record carries ``measured`` (cad_measured), from
    ``t0`` (``time.perf_counter``, default now), with ``reuse`` (cad_stage7d2.md section 5: the mesh, and the
    heat, the run's last unit, never kept). ``reuse`` False makes the mesh again (section 6). ``element_order`` 2
    solves on the ten-node mesh of the run's mesh (cad_document_v16.md section 28); absent or 1, the run is order
    1's, unchanged to the bit."""
    import time
    from . import cad_measured, cad_reuse
    t0 = time.perf_counter() if t0 is None else t0
    refusal = element_order_refusal(element_order)
    if refusal:
        return refusal
    order2 = element_order == 2
    checked = check(doc, h_mm, conductivity, heat_source_density, curve_tolerance_mm)
    if "refusal" in checked:
        return checked["refusal"]
    prepared, model, solid, bonded = checked["prepared"], checked["model"], checked["prepared"]["solid"], checked["bonded"]
    from . import cad_limits
    kinds = cad_limits.solve_kinds(None, element_order=2 if order2 else 1)
    # at order 2 the run solves once on one mesh: section 28.5's memory before meshing takes the count at 1.2
    built = cad_mesh.mesh(dict(prepared, doc=model), jobs=jobs, solve=(kinds, 0, True) if order2 else (kinds, 0),
                          fresh=not reuse)
    if not built["ok"]:
        return built
    # cad_document_v16.md section 11: a thermal condition on a face the mesh gives no triangle, named before the solve
    refusal = cad_mesh.no_triangle_refusal(model, built["volume_mesh"], ("heat",))
    if refusal:
        return refusal
    nodes = len(cad_mesh.split_nodes(cad_mesh.unpack_mesh(built["volume_mesh"]), set(bonded))["nodes_m"])
    refusal = cad_limits.after_meshing_refusal(kinds, built["stats"]["tetrahedra"], nodes)
    if refusal:
        return refusal
    run_id = uuid.uuid4().hex
    if not jobs.claim_slot(run_id):
        return _refused("CAD_HEAT_BUSY", "A 3D computation is running. Try again when it finishes.")
    try:
        child_start = time.perf_counter()
        inputs = solver_inputs(model, solid, bonded)
        plan = cad_reuse.steady(inputs, built, enabled=reuse)
        # held by its run or registered under the request's task (cad_replay.run_process): Cancel and Stop end it
        job = cad_replay.run_process([sys.executable, "-m", __spec__.name],
                                     timeout=ORDER2_CHILD_TIMEOUT_S if order2 else 180,
                                     input=json.dumps([built["volume_mesh"], inputs] + ([2] if order2 else [])).encode(),
                                     env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        solved = json.loads(job.stdout)
        child = solved.pop("measured", None)
        if "refused" in solved:
            return solved
        values = solved["values"]
        surface = _surface(solved["surface"], solid, built["key"])
        temperatures = [b["minimum_k"] for b in values["bodies"].values()] + [b["maximum_k"] for b in values["bodies"].values()]
        surface.update(temperature=solved["surface"]["temperature"], temperature_min=dict(value=min(temperatures), unit="K"),
                       temperature_max=dict(value=max(temperatures), unit="K"))
        settings = dict(h_mm=built["settings"]["h_mm"],
                        **({"curve_tolerance_mm": built["settings"]["curve_tolerance_mm"]}
                           if "curve_tolerance_mm" in built["settings"] else {}))
        versions = dict(**built["versions"], galerkin=solved["solver_version"], heat_adapter=HEAT_ADAPTER_VERSION)
        record = dict(result="cad-steady-heat-v4", run=run_id, document=doc if doc.get("version") in STUDY_VERSIONS else model,
                      settings=settings,
                      mesh_key=built["key"], mesh=dict(built["stats"], **solved.get("mesh", {})),
                      **({"solver": solved["solver"]} if "solver" in solved else {}), versions=versions, values=values,
                      maps="kept", field=solved["field"], surface=surface,
                      measured=dict(cad_measured.measured(t0, child_start, child),
                                    reuse=plan.finish(solved)))
        from . import cad_amounts, cad_assembly
        record = cad_assembly.with_accepted(cad_assembly.with_instances(record), cad_assembly.accepted_bodies(solid))
        return cad_amounts.beside(dict(ok=True, record=record), solid)
    except subprocess.TimeoutExpired:
        return _refused("CAD_HEAT_TIMEOUT", "Steady heat exceeded its time limit.")
    except cad_replay.Cancelled:
        return cad_replay.cancelled()
    except (OSError, ValueError, subprocess.CalledProcessError):
        return _refused("CAD_HEAT", "The steady heat worker did not finish.")
    finally:
        jobs.release_slot(run_id)


def _reply(volume_mesh, inputs, element_order=1, clock=None):
    """The solve subprocess's reply: the solved values, or a refusal (CAD_HEAT; a failed heat balance
    has reason balance and the ratio that failed, cad_document_v6.md section 10), with the child's
    ``measured`` (its whole solve is the phase ``heat``)."""
    from . import cad_measured
    clock = clock or cad_measured.Clock()
    clock.enter("heat")
    answer = _answer(volume_mesh, inputs, element_order)
    answer["measured"] = cad_measured.child_measured(clock)
    return answer


def _answer(volume_mesh, inputs, element_order=1):
    from . import cad_structure_p2, cad_study
    cad_study.glued_seen().clear()
    try:
        answer = _solve_p2(volume_mesh, inputs) if element_order == 2 else _solve(volume_mesh, inputs)
        return answer if "refused" in answer else cad_study.with_separated_warnings(answer)
    except cad_structure_p2.HeatUnsolved as exc:
        return exc.refusal                  # cad_document_v16.md section 28.3: nothing factored
    except ValueError as exc:
        error = getattr(exc, "balance_error", None)
        if error is None:
            return dict(ok=False, code="CAD_HEAT", refused=str(exc))
        return dict(ok=False, code="CAD_HEAT", refused="The steady heat solve failed its heat balance check.",
                    params=dict(reason="balance", error_rel=error if math.isfinite(error) else None))
    except (ArithmeticError, RuntimeError) as exc:
        return dict(ok=False, code="CAD_HEAT", refused=str(exc))


if __name__ == "__main__":
    from . import cad_measured as _measured
    _clock = _measured.Clock()
    print(json.dumps(_reply(*json.load(sys.stdin), clock=_clock), separators=(",", ":"), allow_nan=False))
