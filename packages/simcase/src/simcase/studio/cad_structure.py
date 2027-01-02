# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structural studies of a CAD document (cad_document_v11.md sections 6, 9 and 10): static linear
elasticity, and the same loaded by the thermal strain of a heat solve of the run (thermo_structural).

``check`` answers the refusals of section 9 up to step 6 from the document and the PLC; ``solve`` (in
the study child of ``cad_study``) solves the heat part, if any, and the elastic part, and computes the
values, fields and surface of the record ``cad-structural-v2``. The elastic solve is simcase's public
``solve_linear_elastic3d``.

Version 14 (cad_document_v14.md sections 4, 9 and 10): ``young_modulus`` and ``thermal_expansion`` may be
temperature tables, evaluated per tetrahedron (the strain the exact integral of alpha from the reference
temperature); ``coupling.thermoelastic`` over a transient heat study runs the staggered loop of
``simcase.solve_transient_thermoelastic3d_coupled``. Either, or a coupled joule heat study, gives
``cad-structural-v3``; a document without a table gives the version 13 record.
"""
import math

import numpy as np

from physmat.kernels import told_apart

from . import cad_contact_area, cad_heat, cad_mesh, cad_replay, cad_structure_p2
from . import cad_study as study_runs

KINDS = ("structural", "thermo_structural", "modes")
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
    if study["kind"] in ("structural", "modes"):
        return ("structural",)
    return (*study_runs.reads(heat_view(study, heat)["kind"]), "structural")


# ---- section 6 and 9, steps 2 to 6 ------------------------------------------------------------------------

def interface_refusal(doc, solid, bodies=None):
    """CAD_CONDITION_INTERFACE: a structural condition on a face with no exposed part. For a study listing
    ``bodies`` (cad_document_v16.md section 18.2), with the worker's contact pairs, a face with no exposed part is
    covered for the study only when every pair it lies in is with a listed body: one that a left-out body covers in
    part is exposed there, and the condition acts on that part."""
    faces = cad_mesh.faces_of_solid(solid)
    for c in _structural(doc):
        for face in c.get("faces", []):
            entry = faces.get(face)
            if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) == 0 \
                    and not touches_left_out(solid, face, bodies):
                return _refused("CAD_CONDITION_INTERFACE", f"Face {face} lies wholly in a contact between bodies; "
                                "a structural condition needs an exposed face.", face=face, condition=c.get("id"))
    return None


def symmetry_axes(doc, plc):
    """{face: (axis, offset_mm, deviation)} of each symmetry face from its PLC facets: the axis of the
    largest component of the area-weighted normal (Newell), the facets' mean coordinate along it and the
    largest distance of a facet point from it. With the contact pairs (cad_document_v16.md section 18.2.1) a contact
    facet whose pair has the face is the face's too, its normal turned to agree with the face's own."""
    out = {}
    pairs = getattr(plc, "facet_pairs", None)

    def on(face, k, tag):
        if tag == face:
            return True
        if pairs is None or pairs[k] is None or tag not in plc.contacts:
            return False
        return face in plc.contacts[tag]["faces"][pairs[k]]

    for c in _structural(doc):
        if c.get("kind") != "symmetry":
            continue
        for face in c.get("faces", []):
            normal, points, paired = np.zeros(3), [], np.zeros(3)
            for k, (tag, facet) in enumerate(zip(plc.tags, plc.facets)):
                if not on(face, k, tag):
                    continue
                n = np.zeros(3)
                for loop in facet:
                    p = plc.points[list(loop)]
                    n += 0.5 * np.cross(p, np.roll(p, -1, axis=0)).sum(axis=0)
                    points.append(p)
                if tag == face:
                    normal += n
                else:
                    paired += n if n @ (paired if paired.any() else normal) >= 0 else -n
            if paired.any():
                normal = normal + (paired if paired @ normal >= 0 else -paired)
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


def property_refusal(doc, solid, thermal, modes=False):
    """CAD_MATERIAL_PROPERTY (section 4): the first body whose material lacks an elastic property, in the
    order young_modulus, poisson_ratio and, for thermo_structural, thermal_expansion; for a modes study
    (cad_document_v17.md section 3) young_modulus, poisson_ratio and density."""
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    needed = (*ELASTIC, "thermal_expansion") if thermal else (*ELASTIC, "density") if modes else ELASTIC
    solve = "natural frequency solve" if modes else "structural solve"
    for b in solid["bodies"]:
        material = entries[b["id"]]["material"]
        for prop in needed:
            if materials[material].get(prop) is None:
                return _refused("CAD_MATERIAL_PROPERTY", f"Body {b['id']} needs the {prop.replace('_', ' ')} of "
                                f"material {material} for a {solve}.", body=b["id"], material=material,
                                property=prop)
    return None


def acceleration(study):
    """The study's ``acceleration_m_s2`` (cad_document_v16.md section 19.1) as a (3,) array in m/s², or None
    without the key or with the zero vector, which means what no key means."""
    vector = study.get("acceleration_m_s2")
    if vector is None or not any(float(x) for x in vector):
        return None
    return np.array([float(x) for x in vector])


def density_refusal(doc, solid, study):
    """CAD_MATERIAL_PROPERTY ``density`` (section 19.2), before meshing: every solved body (``solid``, the
    listed ones with ``bodies``) whose material has no density, in the model's order, with a nonzero
    acceleration; ``body`` and ``material`` the first of them, as version 10's params give one body."""
    if acceleration(study) is None:
        return None
    materials = {m["id"]: m for m in doc.get("materials", [])}
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    lacking = [b["id"] for b in solid["bodies"] if materials[entries[b["id"]]["material"]].get("density") is None]
    if not lacking:
        return None
    first, material = lacking[0], entries[lacking[0]]["material"]
    names = ", ".join(lacking)
    return _refused("CAD_MATERIAL_PROPERTY", f"The study's acceleration loads each body with its weight, and "
                    f"{'these bodies have' if len(lacking) > 1 else 'this body has'} no density in "
                    f"{'their materials' if len(lacking) > 1 else 'its material'}: {names}.", body=first,
                    material=material, property="density", bodies=lacking)


def thermoelastic(study, heat):
    """``coupling.thermoelastic`` takes effect: over a transient heat study (section 5); over a steady heat
    solve the run is the uncoupled one."""
    return study["kind"] == "thermo_structural" and bool(study.get("coupling", {}).get("thermoelastic")) \
        and heat is not None and study_runs.transient(heat)


def _material_of(doc, body):
    entries = {e["body"]: e for e in doc.get("bodies", [])}
    materials = {m["id"]: m for m in doc.get("materials", [])}
    material = entries[body]["material"]
    return material, materials[material]


def reference_refusal(doc, solid, study):
    """CAD_MATERIAL_RANGE ``range`` (section 9): ``reference_kelvin`` outside a body's thermal_expansion table,
    before meshing; the first body in the model's order."""
    if study["kind"] != "thermo_structural" or "reference_kelvin" not in study:
        return None
    t = float(study["reference_kelvin"])
    for b in solid["bodies"]:
        material, m = _material_of(doc, b["id"])
        table = m.get("thermal_expansion")
        if study_runs.is_table(table) and not table["kelvin"][0] <= t <= table["kelvin"][-1]:
            span = [float(table["kelvin"][0]), float(table["kelvin"][-1])]
            told = told_apart(t, span[0], span[1])
            return _refused("CAD_MATERIAL_RANGE", f"The reference temperature {told[0]} K lies outside the thermal "
                            f"expansion table of material {material} ({told[1]} to {told[2]} K).",
                            reason="range", material=material, property="thermal_expansion", body=b["id"],
                            kelvin=t, range=span)
    return None


def capacity_refusal(doc, solid, study, heat):
    """CAD_MATERIAL_PROPERTY ``capacity`` (section 9): with coupled thermo-elasticity, a body whose material has
    no E or alpha table and whose rho c - 3 T0 alpha beta is not positive, before meshing."""
    if not thermoelastic(study, heat):
        return None
    t0 = float(study["reference_kelvin"])
    for b in solid["bodies"]:
        material, m = _material_of(doc, b["id"])
        if any(study_runs.is_table(m.get(p)) for p in ("young_modulus", "thermal_expansion")):
            continue
        alpha = float(m["thermal_expansion"])
        beta = float(m["young_modulus"]) * alpha / (1.0 - 2.0 * float(m["poisson_ratio"]))
        capacity = float(m["density"]) * float(m["specific_heat"]) - 3.0 * t0 * alpha * beta
        if not capacity > 0:
            return _refused("CAD_MATERIAL_PROPERTY", f"Body {b['id']}: the heat capacity at constant strain of "
                            f"material {material}, rho c - 3 T0 alpha beta, is {capacity:g} J/(m3 K); it must be "
                            "positive for a coupled thermo-elastic run.", reason="capacity", body=b["id"],
                            material=material, property="specific_heat", capacity_j_m3_k=capacity)
    return None


def contact_entries(doc, solid):
    """The touching pairs of ``solid`` that the document sets in contact (cad_document_v17.md section 11), in the reply's
    order: ``{"tag", "slave", "master"}``, the slave the entry's first body as written (section 11.5)."""
    entry = {frozenset(i["bodies"]): i["bodies"] for i in doc.get("interfaces", []) if i.get("state") == "contact"}
    return [dict(tag=c["tag"], slave=entry[frozenset(c["bodies"])][0], master=entry[frozenset(c["bodies"])][1])
            for c in solid.get("contacts", []) if frozenset(c["bodies"]) in entry]


def contact_pairs(doc, solid):
    """The contact tags of ``contact_entries``."""
    return [c["tag"] for c in contact_entries(doc, solid)]


def contact_refusal(doc, elastic, study):
    """A study that solves a pair in contact and cannot (cad_document_v17.md section 11.4): a thermo_structural study is
    refused with ``contact_kind``, the engine's contact solve taking no thermal strain; a structural study solves the
    pair at either element order (section 11.7). A modes study solves the pair as separated
    and is not refused. ``elastic`` is the solve's bodies (section 18), so a pair with a left-out body is not solved and
    not refused."""
    kind = study["kind"]
    pairs = contact_pairs(doc, elastic) if kind in ("structural", "thermo_structural") else []
    if not pairs:
        return None
    if kind == "thermo_structural":
        return _refused("CAD_STRUCTURE", f"Study {study['id']} solves a pair in contact ({', '.join(pairs)}); contact is not "
                        "solved with heat and stress in this version. Set the pair to bonded or separated for this "
                        "study, or leave one of its bodies out of the study's bodies.",
                        reason="contact_kind", pairs=pairs)
    return None


def _joined_without(pairs, left_out, a, b):
    """Whether bodies ``a`` and ``b`` are joined through the bonded ``pairs`` (reply contacts) other than ``left_out``."""
    reached, frontier = {a}, [a]
    while frontier:
        x = frontier.pop()
        for t in pairs:
            if t["tag"] != left_out and x in t["bodies"]:
                y = t["bodies"][1] if t["bodies"][0] == x else t["bodies"][0]
                if y not in reached:
                    reached.add(y)
                    frontier.append(y)
    return b in reached


def contact_group_refusal(doc, elastic, bonded, study):
    """CAD_STRUCTURE ``contact_same_group`` (cad_document_v17.md section 11.9), before meshing: a pair in contact whose
    two bodies are also joined through bonded pairs (one group of bodies, section 9), which the engine solves as one
    body and so cannot put in contact with itself. ``params`` ``{reason, pair, bodies, bonded}``: the contact tag, its
    slave and master, and the bonded pairs inside that group, in the reply's order. Not solved in this version.
    ``elastic`` is the study's solid (``listed_solid``): a body it leaves out, and its bonded pairs, do not count."""
    if study["kind"] != "structural":
        return None
    joined = set(bonded)
    groups = cad_heat.thermal_groups(elastic, joined)
    group_of = {b: i for i, g in enumerate(groups) for b in g}
    for c in contact_entries(doc, elastic):
        g = group_of.get(c["slave"])
        if g is None or g != group_of.get(c["master"]):
            continue
        pairs = [t for t in elastic.get("contacts", []) if t["tag"] in joined and all(b in groups[g] for b in t["bodies"])]
        inside = [t["tag"] for t in pairs]
        cutting = [t["tag"] for t in pairs if not _joined_without(pairs, t["tag"], c["slave"], c["master"])]
        if cutting:
            advice = ("Set to contact or separated one of the bonded pairs that alone parts them: "
                      f"{', '.join(cutting)}.")
        else:
            advice = ("No one bonded pair parts them (they are joined more than one way): set enough of those bonded "
                      "pairs to contact or separated that the two bodies are no longer joined.")
        return _refused("CAD_STRUCTURE", f"Bodies {c['slave']} and {c['master']} are set in contact ({c['tag']}) but are "
                        f"also joined through bonded pairs ({', '.join(inside)}), so the contact would be inside one "
                        f"group of bonded bodies, which is not solved in this version. {advice}",
                        reason="contact_same_group", pair=c["tag"], bodies=[c["slave"], c["master"]], bonded=inside)
    return None


def listed_solid(solid, bodies):
    """The worker's reply as the elastic solve of a study listing ``bodies`` sees it (cad_document_v16.md section
    18.2): the listed bodies, in the reply's order, and the contacts between two of them; ``solid`` itself without
    the key."""
    if bodies is None:
        return solid
    keep = set(bodies)
    return dict(solid, bodies=[b for b in solid["bodies"] if b["id"] in keep],
                contacts=[c for c in solid.get("contacts", []) if all(b in keep for b in c["bodies"])])


def _left_out(face, keep):
    return cad_mesh.tag_bodies(face)[0] not in keep


def spanning_refusal(doc, study):
    """CAD_STUDY_BODIES ``condition`` (cad_document_v16.md section 18.4): the first structural condition, in the
    document's order, with faces on listed and on left-out bodies; its first face on a left-out body and that body."""
    keep = set(study["bodies"])
    for c in _structural(doc):
        faces = c.get("faces", [])
        out = [f for f in faces if _left_out(f, keep)]
        if out and len(out) < len(faces):
            body = cad_mesh.tag_bodies(out[0])[0]
            return _refused("CAD_STUDY_BODIES", f"Condition {c['id']} has faces on bodies study {study['id']} lists and "
                            f"on body {body}, which it leaves out; a total force would be shared over fewer faces "
                            "than chosen. Split the condition, or list the body.", reason="condition",
                            condition=c["id"], face=out[0], body=body)
    return None


def used_conditions(doc, study):
    """``(doc, unused)``: the document without the structural conditions whose faces all lie on left-out bodies
    (section 18.4: they take no part in the study and are not refused), and their ids in the document's order."""
    keep = set(study["bodies"])
    unused = [c["id"] for c in _structural(doc) if c.get("faces") and all(_left_out(f, keep) for f in c["faces"])]
    if not unused:
        return doc, []
    gone = set(unused)
    return dict(doc, conditions=[c for c in doc.get("conditions", []) if c.get("id") not in gone]), unused


#: the worker gives contact pairs (cad_document_v16.md section 18.2.1, ``--contact-pairs``): a study listing its
#: bodies asks for them; with it off, a condition on a face a left-out body touches is refused (not_built)
CONTACT_PAIRS = True


def wants_pairs(study, doc=None):
    """Whether a study's replay asks for the worker's contact pairs (cad_document_v16.md section 18.2.1): a study listing
    its bodies, and a structural study of a document with an interface in contact, whose contact faces take the normal
    of the CAD face each contact triangle lies on (cad_document_v17.md section 11.5)."""
    if not CONTACT_PAIRS:
        return False
    if study.get("bodies") is not None:
        return True
    return study.get("kind") == "structural" and isinstance(doc, dict) and any(
        i.get("state") == "contact" for i in doc.get("interfaces", []))


def has_pairs(solid):
    """Whether the reply carries the contact pairs (each contact's ``pair_areas_mm2``, the PLC's ``facet_pairs``)."""
    return "facet_pairs" in solid.get("plc", {})


def _pairs_with(solid, face, bodies):
    """``(listed, left_out)``: the counts of the contact pairs ``face`` lies in whose other face is on a listed body,
    and on a left-out one."""
    keep = set(bodies)
    listed = left_out = 0
    for contact in solid.get("contacts", []):
        a, b = contact["bodies"]
        for fa, fb in contact.get("faces", []):
            other = b if fa == face else a if fb == face else None
            if other is not None:
                listed, left_out = (listed + 1, left_out) if other in keep else (listed, left_out + 1)
    return listed, left_out


def touches_left_out(solid, face, bodies):
    """With the contact pairs, ``face`` lies in a pair with a left-out body (that part counts as exposed)."""
    if solid is None or bodies is None or not has_pairs(solid):
        return False
    return _pairs_with(solid, face, bodies)[1] > 0


def uncounted_refusal(doc, solid, study):
    """CAD_STUDY_BODIES ``not_built`` (cad_document_v16.md section 18.2): a structural condition on a face of a listed
    body that lies in a contact with an unlisted body. That part of the face counts as exposed for the study, but
    which contact triangles are the face's needs the worker's contact pairs (section 18.2.1), not built yet."""
    if study.get("bodies") is None or has_pairs(solid):
        return None
    keep = set(study["bodies"])
    touching = set()
    for contact in solid.get("contacts", []):
        a, b = contact["bodies"]
        for fa, fb in contact.get("faces", []):
            if a in keep and b not in keep:
                touching.add(fa)
            if b in keep and a not in keep:
                touching.add(fb)
    for c in _structural(doc):
        for face in c.get("faces", []):
            if face in touching:
                return _refused("CAD_STUDY_BODIES", f"Condition {c['id']} is on face {face}, which touches a body "
                                f"study {study['id']} leaves out; such a face needs the worker's contact pairs, not "
                                "built yet.", reason="not_built", study=study["id"], condition=c["id"], face=face)
    return None


def anchor_refusal(doc, solid, bonded, whole=None, bodies=None, contacts=()):
    """CAD_STRUCTURE_ANCHOR reason none (section 9, step 5): a structural group without an exposed face of
    a support. ``whole`` (the reply with every body) and ``bodies`` for a study listing its bodies: a support also
    holds on a face part a left-out body covers (cad_document_v16.md section 18.2, with the contact pairs). A group in
    one of the pairs in contact ``contacts`` (their tags) can be held through them, which the contact solve checks
    (cad_document_v17.md section 11.6), and is not refused here."""
    faces = cad_mesh.faces_of_solid(solid)
    held = set()
    for c in _structural(doc):
        if c["kind"] in SUPPORTS:
            for face in c.get("faces", []):
                entry = faces.get(face)
                if entry is not None and (entry.get("exposed_area_mm2", entry["area_mm2"]) > 0
                                          or touches_left_out(whole, face, bodies)):
                    held.add(cad_mesh.tag_bodies(face)[0])
    touching = {b for c in solid.get("contacts", []) if c["tag"] in set(contacts) for b in c["bodies"]}
    groups = cad_heat.thermal_groups(solid, bonded)
    for group in groups:
        if not held & set(group) and not touching & set(group):
            return _refused("CAD_STRUCTURE_ANCHOR", "Support every group of bodies (fixed, displacement or "
                            "symmetry) before running.", reason="none", bodies=group)
    # groups joined through pairs in contact hold each other only where one of them is supported
    # (cad_document_v17.md section 11.6): with no support among them at all, nothing holds them
    joined = {b: set(g) for g in groups for b in g}
    for c in solid.get("contacts", []):
        if c["tag"] in set(contacts):
            merged = joined[c["bodies"][0]] | joined[c["bodies"][1]]
            for b in merged:
                joined[b] = merged
    order = [b["id"] for b in solid["bodies"]]
    seen = set()
    for b in order:
        cluster = joined.get(b)
        if cluster is None or b in seen:
            continue
        seen |= cluster
        if touching & cluster and not held & cluster:
            return _refused("CAD_STRUCTURE_ANCHOR", "Support every group of bodies (fixed, displacement or "
                            "symmetry) before running: the bodies in contact hold each other only where one of them "
                            "is supported.", reason="none", bodies=[x for x in order if x in cluster])
    return None


def held_by_contact(doc, solid, bonded, contacts):
    """Whether a group of bodies (joined by bonded areas) in one of the pairs in contact ``contacts`` (their tags) has no
    face that its own supports hold in all three components, a fixed face or a displacement giving dx, dy and dz, so
    that the contact holds it in some direction (cad_document_v17.md section 11.10). Known from the document before
    meshing; a group held by symmetry faces alone counts as held by the contact, which can only overstate its time."""
    touching = {b for c in solid.get("contacts", []) if c["tag"] in set(contacts) for b in c["bodies"]}
    if not touching:
        return False
    faces = cad_mesh.faces_of_solid(solid)
    whole = set()
    for c in _structural(doc):
        full = c["kind"] == "fixed" or (c["kind"] == "displacement" and all(c.get(k) is not None for k in ("dx", "dy", "dz")))
        for face in c.get("faces", []) if full else ():
            entry = faces.get(face)
            if entry is not None and entry.get("exposed_area_mm2", entry["area_mm2"]) > 0:
                whole.add(cad_mesh.tag_bodies(face)[0])
    return any(touching & set(group) and not whole & set(group) for group in cad_heat.thermal_groups(solid, bonded))


def element_order_refusal(doc, solid, study, heat, several_meshes):
    """CAD_ELEMENT_ORDER (cad_document_v16.md section 15.3): a study at order 2 with a combination order 2 does
    not solve yet, after the material properties and before version 14's table and reference checks (so that
    a table is answered by this refusal, as the shared fixture cad_v16_element_order.json has it); the first reason that applies, in the order heat_study (a named heat
    study, or coupling.thermoelastic), tables (a temperature table of a property the study reads, on any of its
    bodies) and meshes (several meshes)."""
    if cad_structure_p2.element_order(study) != 2:
        return None
    index = next(i for i, s in enumerate(doc["studies"]) if s.get("id") == study["id"])
    path = f"/studies/{index}/element_order"
    thermal = study["kind"] == "thermo_structural"
    if heat is not None or (thermal and study.get("coupling", {}).get("thermoelastic")):
        params = dict(reason="heat_study", element_order=2, **({"study": heat["id"]} if heat is not None else {}))
        return dict(ok=False, code="CAD_ELEMENT_ORDER", path=path, params=params,
                    refused="Second-order elements take the study's own steady heat only; a named heat study or "
                    "coupled thermo-elasticity is solved at order 1.")
    properties = ("young_modulus", "thermal_expansion", "thermal_conductivity") if thermal else ("young_modulus",)
    bodies, tabled = [], []
    for b in solid["bodies"]:
        _, m = _material_of(doc, b["id"])
        mine = [p for p in properties if study_runs.is_table(m.get(p))]
        if mine:
            bodies.append(b["id"])
            tabled.extend(p for p in mine if p not in tabled)
    if bodies:
        return dict(ok=False, code="CAD_ELEMENT_ORDER", path=path,
                    params=dict(reason="tables", element_order=2, bodies=bodies,
                                properties=[p for p in properties if p in tabled]),
                    refused="Second-order elements take material properties as numbers; a temperature table is "
                    "solved at order 1.")
    if several_meshes:
        return dict(ok=False, code="CAD_ELEMENT_ORDER", path=path, params=dict(reason="meshes", element_order=2),
                    refused="Second-order elements take one mesh for the heat and the structure; different meshes "
                    "are solved at order 1.")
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


def check(doc, study, h_mm=None, curve_tolerance_mm=None, several_meshes=False):
    """Section 9 up to step 6 for a structural study: ``check``'s answer of ``cad_study`` with ``heat``
    (the named heat study or None), or a refusal. ``several_meshes``: the run's parts resolve to more than one
    mesh (cad_document_v15.md section 8), which an order 2 study refuses (cad_document_v16.md section 15.3)."""
    thermal = study["kind"] == "thermo_structural"
    heat, refusal = heat_study(doc, study)
    if refusal:
        return dict(refusal=refusal)
    model = study_runs.model_for(doc, study, reads(study, heat))
    unused = []
    if study.get("bodies") is not None:
        # cad_document_v16.md section 18.4, before meshing: a structural condition across listed and left-out
        # bodies; a structural condition wholly on left-out bodies takes no part in the study
        refusal = spanning_refusal(model, study)
        if refusal:
            return dict(refusal=refusal)
        model, unused = used_conditions(model, study)
    if thermal:
        # step 1: the heat solve's own checks (version 10 section 9, steps 1 to 6)
        checked = study_runs.check_study(doc, heat_view(study, heat), h_mm, curve_tolerance_mm,
                                         edge_points=cad_structure_p2.curved(study), contact_pairs=wants_pairs(study, doc))
        if "refusal" in checked:
            return checked
        prepared = checked["prepared"]
    else:
        refusal = study_runs.overlap_refusal(doc)
        if refusal:
            return dict(refusal=refusal)
        prepared, refusal = cad_mesh.prepare(doc, h_mm, curve_tolerance_mm, model=model,
                                             edge_points=cad_structure_p2.curved(study),
                                             **(dict(contact_pairs=True) if wants_pairs(study, doc) else {}))
        if refusal:
            return dict(refusal=refusal)
    solid = prepared["solid"]
    # cad_document_v17.md section 11.2: a pair in contact is meshed apart for the elastic solve of a structural or modes
    # study, as a separated one. A thermo_structural study that solves one is refused (contact_refusal); one whose
    # bodies leave a side out solves its heat, on every body, with the pair bonded (section 11.4), and its elastic solve
    # does not reach the pair.
    bonded = cad_heat.bonded_contacts(model, solid, contact_separated=study["kind"] != "thermo_structural")
    plc = cad_mesh.Plc(solid)
    axes = symmetry_axes(model, plc)
    size = float(np.ptp(plc.points, axis=0).max()) if len(plc.points) else 0.0
    held = {f: a[0] for f, a in axes.items() if a[2] <= SYMMETRY_TOLERANCE * size}
    unit_m = cad_mesh.UNIT_MM[doc.get("unit", "mm")] / 1000.0
    elastic = listed_solid(solid, study.get("bodies"))      # the bodies of the elastic solve (section 18)
    for c in (lambda: uncounted_refusal(model, solid, study),
              lambda: interface_refusal(model, solid, study.get("bodies")),
              lambda: support_conflict(model, plc, set(bonded), unit_m, held),
              lambda: cad_heat.material_refusal(model, solid),
              lambda: property_refusal(model, elastic, thermal, study["kind"] == "modes"),
              lambda: density_refusal(model, elastic, study),          # section 19.2: after the elastic values
              lambda: element_order_refusal(model, solid, study, heat, several_meshes),
              lambda: study_runs.table_refusal(model, elastic, study, ("young_modulus",)) if not thermal else None,
              lambda: reference_refusal(model, solid, study),
              lambda: capacity_refusal(model, elastic, study, heat),   # section 18.4: the listed bodies only
              lambda: contact_refusal(model, elastic, study),
              lambda: contact_group_refusal(model, elastic, bonded, study),
              lambda: anchor_refusal(model, elastic, bonded, solid, study.get("bodies"),
                                     contact_pairs(model, elastic) if study["kind"] == "structural" else ()),
              lambda: symmetry_refusal(model, solid, axes)):
        refusal = c()
        if refusal:
            return dict(refusal=refusal)
    return dict(prepared=prepared, model=model, study=study, bonded=bonded, heat=heat,
                axes={f: a[0] for f, a in axes.items()}, **(dict(unused_conditions=unused) if unused else {}))


def solver_inputs(model, study, solid, bonded, heat, axes, settings=None):
    """The study child's inputs: those of the heat solve (``cad_study.solver_inputs``) and the structure's
    materials, supports, loads and reference temperature, in SI units. ``settings`` are the mesh's (the curve
    tolerance in effect bounds how far a contact face's points may lie off the worker's surface)."""
    if study["kind"] == "thermo_structural":
        hv = heat_view(study, heat)
        inputs = study_runs.solver_inputs(model, hv, solid, bonded)
        inputs["heat_study"] = study_runs.plain(hv)
    else:
        inputs = study_runs.solver_inputs(model, study, solid, bonded)
    plain = study_runs.plain(study)
    if int(plain.get("element_order", 1)) == 1:
        plain.pop("element_order", None)              # cad_document_v16.md section 15.1: a written 1 is the absent key
    inputs.update(study=plain, kind=study["kind"])
    materials = {m["id"]: m for m in model.get("materials", [])}
    entries = {e["body"]: e for e in model.get("bodies", [])}
    unit_m = cad_mesh.UNIT_MM[model.get("unit", "mm")] / 1000.0
    props = {}
    weighed = acceleration(study)
    for b in listed_solid(solid, study.get("bodies"))["bodies"]:   # an unlisted body needs no elastic value
        m = materials[entries[b["id"]]["material"]]
        number = study_runs._number_or_table
        props[b["id"]] = dict(E=number(m["young_modulus"]), nu=float(m["poisson_ratio"]),
                              alpha=number(m["thermal_expansion"]) if study["kind"] == "thermo_structural" else 0.0)
        if weighed is not None or study["kind"] == "modes":
            props[b["id"]]["rho"] = float(m["density"])               # section 19.2, v17 section 3: a solved body's density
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
    if study.get("bodies") is not None and has_pairs(solid):
        # section 18.2.1: each contact's pairs of faces, so that the listed mesh gives its face the triangles a
        # left-out body covers
        inputs["contact_faces"] = {c["tag"]: [list(p) for p in c.get("faces", [])] for c in solid.get("contacts", [])}
    inputs["structure"] = dict(bodies=props, supports=supports, loads=loads,
                               materials={b["id"]: entries[b["id"]]["material"] for b in solid["bodies"]},
                               reference_kelvin=float(study["reference_kelvin"]) if "reference_kelvin" in study else None)
    if study["kind"] == "structural":
        # cad_document_v17.md section 11: the pairs in contact among the solved bodies, only when there are any, so that a
        # document without one has the inputs, and the reuse keys, it had
        contacts = contact_entries(model, listed_solid(solid, study.get("bodies")))
        if contacts:
            tolerance = cad_mesh.resolved_curve_tolerance(settings) * 1e-3 if settings and "h_mm" in settings else None
            inputs["structure"]["contacts"] = [dict(c, **contact_surface(solid, c["tag"], c["slave"], tolerance))
                                               for c in contacts]
    if weighed is not None:
        inputs["structure"]["acceleration_m_s2"] = [float(x) for x in weighed]   # section 19: only when nonzero
    return inputs


# ---- the solve (study child) ------------------------------------------------------------------------------

def _von_mises(stress):
    s = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3.0
    return np.sqrt(1.5 * np.einsum("tij,tij->t", s, s))


def _outward_normals(nodes, tri):
    n = np.cross(nodes[tri[:, 1]] - nodes[tri[:, 0]], nodes[tri[:, 2]] - nodes[tri[:, 0]])
    return 0.5 * n                                          # area-weighted, outward (faces are wound outward)


def _overlaps(mesh, u, contacts, skip=()):
    """Section 10: each separated pair's largest overlap of coincident nodes after the solve, in mm. ``skip``: the tags of
    the pairs in contact, which are meshed apart too but are not separated (cad_document_v17.md section 11.8). A pair
    with a body the solve leaves out (a study's ``bodies``, cad_document_v16.md section 18) is not measured and not
    named: its other side is not in the mesh."""
    out = {}
    for c in contacts:
        if c["state"] != "separated" or c["tag"] in skip or not all(b in mesh.bodies for b in c["bodies"]):
            continue
        out[c["tag"]] = _overlap(mesh, u, c["tag"], c["bodies"])
    return out


def _overlap(mesh, u, tag, bodies):
    """``{"max_overlap_mm"}`` of one pair meshed apart: the largest of ``max(0, -(u_b - u_a) . n_a)`` over its coincident
    nodes, n_a body a's outward normal there (the area-weighted mean of its triangles')."""
    a, b = bodies
    ta, tb = mesh.sides.get(a, {}).get(tag), mesh.sides.get(b, {}).get(tag)
    if ta is None or tb is None or not len(ta) or not len(tb):
        return dict(max_overlap_mm=0.0)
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
    return dict(max_overlap_mm=max(0.0, worst) * 1e3)


def _vertex_means(mesh, per_tet, nodes, bodies):
    """The volume-weighted mean of ``per_tet`` at each surface vertex (``cad_study.surface_vertices``), over the
    tetrahedra of the vertex's own body around its node: across a bonded contact the stress jumps, and a mean of
    both sides is the stress of neither."""
    out = np.empty((len(nodes),) + per_tet.shape[1:])
    trailing = (1,) * (per_tet.ndim - 1)
    for body in np.unique(bodies):
        mine, here = mesh.regions == body, bodies == body
        cells, vol, values = mesh.cells[mine], mesh.vol[mine], per_tet[mine]
        weights = np.zeros(len(mesh.nodes))
        sums = np.zeros((len(mesh.nodes),) + per_tet.shape[1:])
        for k in range(4):
            np.add.at(weights, cells[:, k], vol)
            np.add.at(sums, cells[:, k], vol.reshape((-1,) + trailing) * values)
        at = nodes[here]
        out[here] = sums[at] / weights[at].reshape((-1,) + trailing)
    return out


class _Elastic:
    """The elastic problem of a mesh: supports, loads, and the element values of section 9, ``E_e`` and the
    thermal strain, from numbers or temperature tables at each tetrahedron's mean temperature."""

    def __init__(self, mesh, s, area_vectors=None):
        """``area_vectors(triangles)``, where the faces of the mesh are curved: their area vectors and areas."""
        self.mesh, self.s = mesh, s
        bodies = mesh.bodies
        self.tref = s["reference_kelvin"]
        self.E = study_runs.laws_of({b: s["bodies"][b]["E"] for b in bodies})
        self.alpha = study_runs.laws_of({b: s["bodies"][b]["alpha"] for b in bodies})
        self.nu = {b: s["bodies"][b]["nu"] for b in bodies}
        self.tabled = any(study_runs.is_table(s["bodies"][b][k]) for b in bodies for k in ("E", "alpha"))
        # without a table of E the operator is the same at every temperature: one simcase.LinearElastic3D
        # serves every solve of the run (its results are those of solve_linear_elastic3d, to the bit)
        self.fixed_operator = not any(study_runs.is_table(s["bodies"][b]["E"]) for b in bodies)
        self._operator, self._pause = None, None
        # a coupled loop (_solve_thermoelastic) asks its fixed operator the loop's question (cad_fill.order1_pause)
        self.loop = False
        self.prescribed, self.owner = {}, {}
        for sup in s["supports"]:
            for face, components in sup["faces"].items():
                if face not in mesh.exposed:
                    continue
                for node in np.unique(mesh.exposed[face]):
                    for comp, value in components.items():
                        key = (int(node), int(comp))
                        if key not in self.prescribed:
                            self.prescribed[key], self.owner[key] = float(value), sup["id"]
        # solved once, unless the coupled loop says otherwise (_solve_thermoelastic): by the free unknowns, three per
        # node less the prescribed components (structure3d.AMG_FROM_FREE)
        from simcase import one_solve_preconditioner
        self.preconditioner = one_solve_preconditioner(3 * len(mesh.nodes) - len(self.prescribed))
        self.traction, self.loads_n = {}, {}
        for load in s["loads"]:
            tags = [f for f in load["faces"] if f in mesh.exposed]
            if area_vectors is None:
                weighted = {f: _outward_normals(mesh.nodes, mesh.exposed[f]) for f in tags}
                areas = {f: np.linalg.norm(weighted[f], axis=1) for f in tags}
            else:
                both = {f: area_vectors(mesh.exposed[f]) for f in tags}
                weighted, areas = {f: v for f, (v, _) in both.items()}, {f: a for f, (_, a) in both.items()}
            if load["kind"] == "pressure":
                pa = load["pa"]
                for f in tags:
                    self.traction[f] = (lambda p: lambda points, normals: -p * normals)(pa)
                total = -pa * sum((weighted[f].sum(axis=0) for f in tags), np.zeros(3))
            else:
                area = math.fsum(float(areas[f].sum()) for f in tags)
                vector = np.array(load["force"]) / area
                for f in tags:
                    self.traction[f] = vector
                total = vector * area
            self.loads_n[load["id"]] = [float(x) for x in total]
        # cad_document_v16.md section 19: the body force rho a on each solved tetrahedron, and each body's weight
        self.body_force = None
        if s.get("acceleration_m_s2") is not None:
            a = np.array(s["acceleration_m_s2"], dtype=float)
            rho = np.array([s["bodies"][bodies[r]]["rho"] for r in mesh.regions], dtype=float)
            self.body_force = rho[:, None] * a
            self.body = dict(body_force_density=self.body_force)
        else:
            self.body = {}

    def weigh(self, volumes):
        """Each body's weight ``rho a V`` in N, ``volumes`` the solved elements' (T,) volumes in m³ (the curved
        ones for curved elements), and their total; ``(None, None)`` without an acceleration."""
        s, m = self.s, self.mesh
        if self.body_force is None:
            return None, None
        a = np.array(s["acceleration_m_s2"], dtype=float)
        per_body = {b: [float(x) for x in s["bodies"][b]["rho"] * a * math.fsum(volumes[m.regions == i])]
                    for i, b in enumerate(m.bodies)}
        total = [math.fsum(w[k] for w in per_body.values()) for k in range(3)]
        return per_body, total

    def _element(self, laws, T, prop):
        from simcase import TableRangeError, element_values
        try:
            return element_values(self.mesh.galerkin, laws, T)
        except TableRangeError as exc:
            exc.property = prop
            raise

    def values(self, T):
        """``(E_e, nu_e, alpha_e, strain_e)`` per tetrahedron at the mean temperatures of ``T`` (alpha_e the
        instantaneous coefficient, strain_e the integral of section 9); ``TableRangeError`` with ``property``."""
        from simcase import TableRangeError, TemperatureTable
        m = self.mesh
        mean = T[m.cells].mean(axis=1)
        young = self._element(self.E, T, "young_modulus")
        alpha = self._element(self.alpha, T, "thermal_expansion")
        poisson = np.array([self.nu[m.bodies[r]] for r in m.regions], dtype=float)
        strain = np.empty(len(m.cells))
        for i, b in enumerate(m.bodies):
            mine = m.regions == i
            law = self.alpha[b]
            try:
                strain[mine] = law.integral(self.tref, mean[mine], region=b) if isinstance(law, TemperatureTable) \
                    else law * (mean[mine] - self.tref)
            except TableRangeError as exc:
                exc.property = "thermal_expansion"
                raise
        return young, poisson, alpha, strain

    def solve(self, T):
        """``(solution, version, element values or None)`` at the nodal temperatures ``T`` (None: no thermal
        strain). Without a table the solve is version 11's, with E, nu and alpha per body."""
        from simcase import solve_linear_elastic3d
        m, s = self.mesh, self.s
        if T is None:
            E = {b: s["bodies"][b]["E"] for b in m.bodies}
            solution, version = solve_linear_elastic3d(m.galerkin, self.prescribed, E, self.nu, traction=self.traction,
                                                       preconditioner=self.preconditioner, first_pause=self.pause(),
                                                       **self.body)
            return solution, version, None
        if not self.tabled:
            E = {b: s["bodies"][b]["E"] for b in m.bodies}
            alpha = {b: s["bodies"][b]["alpha"] for b in m.bodies}
            solution, version = self._operator_for(E).solve(T, self.tref, alpha)
            return solution, version, None
        young, poisson, alpha, strain = self.values(T)
        if self.fixed_operator:           # a table of alpha only: E_e is the same array at every temperature
            solution, version = self._operator_for(young).solve(T, self.tref, 0.0, thermal_strain=strain)
        else:
            solution, version = solve_linear_elastic3d(m.galerkin, self.prescribed, young, self.nu,
                                                       traction=self.traction, temperature=T,
                                                       stress_free_temperature=self.tref,
                                                       linear_expansion_coefficient=0.0, thermal_strain=strain,
                                                       preconditioner=self.preconditioner, first_pause=self.pause(),
                                                       **self.body)
        return solution, version, (young, poisson, alpha, strain)

    def pause(self):
        """The run's question at a first run's PAUSE_AT whether to factor there (cad_document_v16.md section 25), one
        for every solve of the run, with a temperature or without: the elements are the same, so the factorization
        is counted once."""
        if self._pause is None:
            from . import cad_fill
            self._pause = cad_fill.order1_pause(self.mesh.galerkin.nodes, self.mesh.galerkin.tets, self.prescribed)
        return self._pause

    def _operator_for(self, young):
        """The run's ``simcase.LinearElastic3D``, built at its first thermal solve with ``young``. Once it keeps a
        factorization, every later solve of the run uses it at once (``reuse_factorization``). In a coupled loop
        (``loop``) it is asked the loop's question, at its first iteration, wherever the factorization fits."""
        if self._operator is None:
            from simcase import LinearElastic3D
            pause = self.pause()
            self._operator = LinearElastic3D(self.mesh.galerkin, self.prescribed, young, self.nu,
                                             traction=self.traction, preconditioner=self.preconditioner,
                                             first_pause=pause[1].loop if self.loop else pause,
                                             reuse_factorization=True, **self.body)
        return self._operator


# ---- contact (cad_document_v17.md section 11) -----------------------------------------------------------------

#: section 11.8: a pair's two forces agree, and each body balances, within this share of the forces' scale
CONTACT_BALANCE = 1e-9


#: the analytic surfaces whose normal is given in closed form from the worker's values (section 11.5)
EXACT_SURFACES = ("cylinder", "cone", "sphere", "torus")


#: a CAD face's surface values are used where its contact PLC vertices lie within this fraction of the face's size of
#: that surface: they lie on the CAD surface, to rounding, and a vertex further off lies on another surface
ON_SURFACE = 1e-6


class FaceSideError(ValueError):
    """Section 11.5: the worker's surface of a contact face points into the slave body over that face (its ``outward``
    is not the body's), which the server does not turn: the run is refused as an internal error."""

    def __init__(self, face):
        self.face = face
        super().__init__(f"the worker's surface of face {face} points into its body")


def contact_surface(solid, tag, slave=None, tolerance_m=None):
    """What the true normals of a contact face are made from (section 11.5), in the parent, where the PLC is: one entry
    per pair of CAD faces of the contact (its ``faces``, the worker's contact pairs), in ``faces``, each ``{"face",
    "surface"}`` with the slave's face and its kind from the reply's face table, and for a curved kind ``exact``, the
    worker's values of that face's surface (the contact's ``surfaces``, version 16 section 18.2.1, protocol 12) in
    metres, or None where the worker gave none, and ``points_m``, the PLC vertices of the facets on that pair in
    metres (they lie on the CAD face), ``facets_m`` their facets' ``centroids`` and ``areas`` (area vectors, m², on
    the slave's outward side), and ``allowance``, how far those vertices may lie off the worker's surface in
    metres: the curve tolerance in effect (``tolerance_m``, None where not given), which the PLC holds its points to
    (a face the kernel holds as a loosely fitted torus has its points, or at least its edges' points, on its own
    spline, up to the fit's distance off the torus). A plane's facets have its normal; a free-form
    face (``"bspline"``, ``"other"``) takes its facets' normals. ``slave`` is the pair's slave body (the tag's first
    body where not given).
    Without the contact pairs a contact of one pair of faces is that pair; one of several has no surface (``faces``
    empty, ``curved`` whether any of its faces is curved, ``curved_faces`` those faces) and takes its facets'
    normals."""
    contact = next((c for c in solid.get("contacts", []) if c["tag"] == tag), None)
    plc = solid["plc"]
    if contact is None or not contact.get("faces"):
        return dict(faces=[])
    side = 0 if (slave or contact["bodies"][0]) == contact["bodies"][0] else 1
    table = cad_mesh.faces_of_solid(solid)
    pairs = plc.get("facet_pairs")
    if pairs is None and len(contact["faces"]) > 1:
        curved = [pair[side] for pair in contact["faces"]
                  if (table.get(pair[side]) or {}).get("surface", "plane") != "plane"]
        return dict(faces=[], curved=bool(curved), curved_faces=curved)
    surfaces = contact.get("surfaces") or [None] * len(contact["faces"])
    mesh_plc = cad_mesh.Plc(solid)
    out = []
    for k, pair in enumerate(contact["faces"]):
        face = pair[side]
        kind = (table.get(face) or {}).get("surface", "plane")
        entry = dict(face=face, surface=kind)
        if kind in EXACT_SURFACES:
            given = surfaces[k][side] if k < len(surfaces) and surfaces[k] else None
            entry["exact"] = _in_metres(given) if given and given.get("kind") == kind else None
            entry["allowance"] = tolerance_m
            rows = [mesh_plc.triangles[i] for i in mesh_plc.tag_facets.get(tag, []) if pairs is None or pairs[i] == k]
            if rows:
                corners = mesh_plc.points[np.concatenate(rows)]
                entry["points_m"] = (np.unique(np.round(corners.reshape(-1, 3), 9), axis=0) * 1e-3).tolist()
                # the facets' centroids and area vectors on the slave's outward side (the PLC writes a contact facet
                # in the first body's outward sense), for the face's sign (face_normals)
                tri = corners.reshape(-1, 3, 3) * 1e-3
                area = 0.5 * np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]) * (1.0 if side == 0 else -1.0)
                entry["facets_m"] = dict(centroids=tri.mean(axis=1).tolist(), areas=area.tolist())
        out.append(entry)
    return dict(faces=out)


def _in_metres(surface):
    """The worker's surface values (mm) in metres: the lengths scaled, the axis made a unit vector."""
    out = dict(surface)
    for key in ("origin_mm", "apex_mm", "center_mm"):
        if key in out:
            out[key[:-3]] = [float(x) * 1e-3 for x in out.pop(key)]
    for key in ("radius_mm", "major_mm", "minor_mm"):
        if key in out:
            out[key[:-3]] = float(out.pop(key)) * 1e-3
    if "axis" in out:
        axis = np.asarray(out["axis"], dtype=float)
        out["axis"] = (axis / np.linalg.norm(axis)).tolist()
    return out


def _radial(points, origin, axis):
    """``(along, across, unit)``: each point's coordinate along ``axis`` from ``origin``, its distance from the axis and
    the unit vector from the axis to it (0 on the axis)."""
    d = points - np.asarray(origin, dtype=float)
    a = np.asarray(axis, dtype=float)
    along = d @ a
    off = d - along[:, None] * a
    across = np.linalg.norm(off, axis=1)
    unit = np.divide(off, across[:, None], out=np.zeros_like(off), where=across[:, None] > 0)
    return along, across, unit


def surface_normals(surface, points):
    """``(normals, distance)`` of a worker surface (``_in_metres``) at ``points`` (K, 3) in metres: the body's outward
    unit normals in closed form (the reference normal times ``outward``: away from the axis for a cylinder and a cone,
    from the centre for a sphere, from the tube's centre circle for a torus), zero where the surface has none (on an
    axis, at a cone's apex), and each point's distance from the surface."""
    kind, sign = surface["kind"], float(surface.get("outward", 1))
    p = np.asarray(points, dtype=float)
    if kind == "cylinder":
        _, across, unit = _radial(p, surface["origin"], surface["axis"])
        return sign * unit, np.abs(across - surface["radius"])
    if kind == "cone":
        along, across, unit = _radial(p, surface["apex"], surface["axis"])
        side = np.where(along < 0, -1.0, 1.0)                       # the nappe the point is on: the axis's sense
        a, half = np.asarray(surface["axis"], dtype=float), float(surface["half_angle_rad"])
        n = np.cos(half) * unit - np.sin(half) * (side[:, None] * a)
        n[across <= 0] = 0.0
        return sign * n, np.abs(across * np.cos(half) - np.abs(along) * np.sin(half))
    if kind == "sphere":
        d = p - np.asarray(surface["center"], dtype=float)
        r = np.linalg.norm(d, axis=1)
        return sign * np.divide(d, r[:, None], out=np.zeros_like(d), where=r[:, None] > 0), np.abs(r - surface["radius"])
    if kind == "torus":
        along, across, unit = _radial(p, surface["center"], surface["axis"])
        tube = np.asarray(surface["center"], dtype=float) + surface["major"] * unit
        d = p - tube
        r = np.linalg.norm(d, axis=1)
        n = np.divide(d, r[:, None], out=np.zeros_like(d), where=r[:, None] > 0)
        n[across <= 0] = 0.0
        return sign * n, np.abs(r - surface["minor"])
    raise ValueError(f"no closed form for a {kind} surface")


def face_normals(entry):
    """``(normals, reason)`` of one CAD face of a contact (``contact_surface``'s entry): ``normals`` the
    callable(points, facet_normals) of the worker's surface in closed form at every point, each point's facet normal
    only where the surface has none there (on an axis, at a cone's apex); or None where the face takes its facets'
    normals, with ``reason`` None for a plane, else why: a free-form face, no surface values from the worker, no
    ``outward`` in them, or contact vertices of the face off that surface by more than ``ON_SURFACE`` of the face's
    size and by more than its ``allowance`` (the values are another face's, or the face lies farther from them than
    the PLC's tolerance). The sign is checked once for the face, never turned: where the surface's normals weighed by
    the facets' areas do not point out of the slave (``facets_m``), FaceSideError."""
    kind = entry.get("surface", "plane")
    if kind == "plane":
        return None, None
    if kind not in EXACT_SURFACES:
        return None, "free-form"
    surface = entry.get("exact")
    if surface is None:
        return None, "no surface values"
    if surface.get("outward") not in (1, -1):
        return None, "no outward"
    points = np.asarray(entry.get("points_m", []), dtype=float).reshape(-1, 3)
    size = float(np.ptp(points, axis=0).max()) if len(points) else 0.0
    if len(points):
        _, distance = surface_normals(surface, points)
        worst = float(distance.max())
        if not np.isfinite(worst) or worst > max(ON_SURFACE * max(size, 1e-300), entry.get("allowance") or 0.0):
            return None, f"its contact vertices lie up to {worst:.3g} m off the worker's {kind}"
    facets = entry.get("facets_m")
    if facets and len(facets["areas"]):
        at, _ = surface_normals(surface, np.asarray(facets["centroids"], dtype=float))
        if not float(np.einsum("ij,ij->", at, np.asarray(facets["areas"], dtype=float))) > 0.0:
            raise FaceSideError(entry.get("face"))

    def normals(points, facet_normals):
        facet = np.asarray(facet_normals, dtype=float)
        n, _ = surface_normals(surface, points)
        none = ~np.any(n != 0.0, axis=1)    # the surface has no normal there (an axis, a cone's apex): the triangle's
        n[none] = facet[none]
        return n
    return normals, None


def _angle(a, b):
    """The angles in rad between the rows of ``a`` and ``b``, exact to rounding near 0 and pi (atan2, not arccos)."""
    a, b = np.atleast_2d(a), np.atleast_2d(b)
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ij,ij->i", a, b))


def contact_normals(inputs, mesh, contact):
    """``(normals, rough, seen)`` for one pair in contact (sections 11.5 and 11.8). ``normals`` is the engine's
    callable(points, facet_normals, faces): each point, on the slave face the engine names (``takes_faces``), takes
    the normal of the CAD face that face lies on, in closed form from the worker's surface (``face_normals``), a face
    without one its facet's. ``rough``: the curved faces that took their facets' normals, in the contact's order
    (``curved_warnings``, ``facet_warnings``; empty where none did). ``seen``
    gathers, once asked, ``delta`` the largest angle between a given normal and the engine's face normal at its point
    and ``angles`` that largest angle on each slave triangle (the force check's allowance, ``contact_checks``)."""
    faces = contact.get("faces", [])
    fits = [face_normals(f) for f in faces]
    rough = [f["face"] for f, (_, reason) in zip(faces, fits) if reason is not None]
    if contact.get("curved"):
        rough += [f for f in contact.get("curved_faces", []) if f not in rough]
    tag, slave = contact["tag"], contact["slave"]
    tri = np.asarray(mesh.sides[slave][tag], dtype=np.int64)[:, :3]
    rows = mesh.contact_pairs.get(tag) if len(faces) > 1 else np.zeros(len(tri), dtype=np.int64)
    if rows is None or len(rows) != len(tri):
        rows = np.full(len(tri), -1, dtype=np.int64)
        fits = []
        rough += [f["face"] for f in faces if f.get("surface", "plane") != "plane" and f["face"] not in rough]
    seen = dict(delta=0.0, angles=np.zeros(len(tri)))

    def normals(points, facet_normals, faces):
        points, facet = np.asarray(points, dtype=float), np.asarray(facet_normals, dtype=float)
        faces = np.asarray(faces, dtype=np.int64)
        out = facet.copy()
        k = rows[faces]
        for i, (fn, _) in enumerate(fits):
            mine = k == i
            if fn is not None and mine.any():
                out[mine] = fn(points[mine], facet[mine])
        np.maximum.at(seen["angles"], faces, _angle(out, facet))
        seen["delta"] = float(seen["angles"].max(initial=0.0))
        return out
    normals.takes_faces = True
    return normals, tuple(rough), seen


def curved_warnings(rough, warnings):
    """The engine's warnings with section 11.9's ``W-CONTACT-P1-CURVED`` for each pair ``rough`` marks (a curved slave
    face that took its facets' normals: a free-form face, or a fit that could not be used, section 11.5), which the
    engine cannot tell from a plane, in pair order."""
    out = list(warnings)
    for i, flag in enumerate(rough):
        if flag and not any(w["code"] == "W-CONTACT-P1-CURVED" and w["message"].startswith(f"contact pair {i} ")
                            for w in out):
            out.append(dict(code="W-CONTACT-P1-CURVED", message=(
                f"contact pair {i} lies on a curved face and is solved with first-order elements: its vertex pressures "
                "are rough there; its total force and contact area can be trusted, and second-order elements give the "
                "pressure")))
    curved = [w for w in out if w["code"] == "W-CONTACT-P1-CURVED"]
    order = lambda w: int(w["message"].split()[2]) if w["message"].startswith("contact pair ") else -1   # noqa: E731
    return [w for w in out if w["code"] != "W-CONTACT-P1-CURVED"] + sorted(curved, key=order)


def facet_warnings(rough, tags, warnings):
    """The warnings with section 11.9's ``W-CONTACT-FACETS``, after them, for each pair (``tags``, in pair order) whose
    curved faces ``rough`` names took their triangles' normals, at order 2 on straight elements: ``params`` ``{pair,
    faces}``."""
    out = list(warnings)
    for tag, faces in zip(tags, rough):
        if faces:
            out.append(dict(code="W-CONTACT-FACETS", message=(
                f"contact pair {tag}: its curved faces {', '.join(faces)} are solved with their triangles' directions "
                "on straight second-order elements, so the largest contact pressure can be far off (5 to 34 % where "
                "measured) and the force a little; curved elements (element_shape \"curved\") give both"),
                params=dict(pair=tag, faces=list(faces))))
    return out


def _triangle_rule():
    """A degree 4 rule on the reference triangle: barycentric points (6, 3) and weights summing to 1."""
    a, b = 0.445948490915965, 0.091576213509771
    wa, wb = 0.223381589678011, 0.109951743655322
    bary = np.array([[a, a, 1 - 2 * a], [a, 1 - 2 * a, a], [1 - 2 * a, a, a],
                     [b, b, 1 - 2 * b], [b, 1 - 2 * b, b], [1 - 2 * b, b, b]])
    return bary, np.array([wa] * 3 + [wb] * 3)


def pressure_terms(mesh, tri, got, lifted=None):
    """Per contact face of one pair, from the record's own numbers (section 11.8): ``(force, load)``, ``force`` (F, 3)
    its ``−∫ p n dA`` and ``load`` (F,) its ``∫ p dA``, the vertex pressures (``got``'s ``nodes`` and ``pressure``)
    linear on each face, over the slave's contact faces ``tri`` (order-1 corners, wound outward) as the solve used
    them: the flat triangles at order 1, the six-node faces of ``lifted`` at order 2 (curved where the study curves
    them), ``n dA`` the face's own."""
    tri = np.asarray(tri, dtype=np.int64)[:, :3]
    p = np.zeros(len(mesh.nodes) if lifted is None else len(lifted.nodes))
    p[np.asarray(got["nodes"], dtype=np.int64)] = np.asarray(got["pressure"], dtype=float)
    if lifted is None:
        x = np.asarray(mesh.nodes, dtype=float)
        area = 0.5 * np.cross(x[tri[:, 1]] - x[tri[:, 0]], x[tri[:, 2]] - x[tri[:, 0]])
        mean = p[tri].mean(axis=1)
        return -mean[:, None] * area, mean * np.linalg.norm(area, axis=1)
    six = np.asarray(lifted.lift(tri), dtype=np.int64)
    x = np.asarray(lifted.nodes, dtype=float)[six]                                     # (F, 6, 3)
    bary, weight = _triangle_rule()
    l0, l1, l2 = bary.T
    d1 = np.column_stack([1 - 4 * l0, 4 * l1 - 1, 0 * l0, 4 * (l0 - l1), 4 * l2, -4 * l2])
    d2 = np.column_stack([1 - 4 * l0, 0 * l0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
    cross = np.cross(np.einsum("qc,fci->qfi", d1, x), np.einsum("qc,fci->qfi", d2, x))   # n dA per reference area
    pq = np.einsum("qc,fc->qf", bary, p[tri])                                           # the linear vertex pressure
    return (-0.5 * np.einsum("q,qf,qfi->fi", weight, pq, cross),
            0.5 * np.einsum("q,qf,qf->f", weight, pq, np.linalg.norm(cross, axis=2)))


def pressure_force(mesh, tri, got, lifted=None):
    """``−∫ p n dA`` of one pair over its contact faces as the solve used them (``pressure_terms``)."""
    return pressure_terms(mesh, tri, got, lifted)[0].sum(axis=0)


def contact_checks(mesh, s, solution, work, structure, contacts=(), deltas=None, lifted=None):
    """Section 11.8's checks before a record is written, ``(ok, ratios)``, each against the engine's own conditions or
    the record's own numbers: every pressure finite and not negative; the contact's work ``work`` at most
    ``CONTACT_BALANCE`` of the load's work; each vertex's weighted gap (section 11.5, the condition the engine holds) at
    least ``-CONTACT_BALANCE`` of the largest displacement; each engine body (a group of bonded bodies) balancing its
    loads, reactions and contact forces; the contact forces each engine body's nodes receive equal to its pairs'
    forces (the slave's, and its opposite on the master: each pair's two forces equal and opposite), against the
    pairs' forces on it; and each pair's force equal to ``pressure_force`` of its own pressures within the sum over its
    faces of ``2 sin(delta_T / 2)`` times the face's ``∫ p dA`` (``pressure_terms``), ``deltas`` (one array per pair,
    ``contact_normals``' ``angles``) the largest angle on each face between a normal the solve used and the engine's
    face normal at its point, at least ``CONTACT_BALANCE`` of the force (a flat pair): the two differ by at most the
    integral of p times |n - n_face|; ``lifted`` the order 2 mesh whose six-node faces the
    pressure is integrated over, None at order 1. The weighted gap is measured along the normal the solve used, so it cannot see a wrong one. ``contacts`` are the pairs' entries (tag, slave), in the
    order of ``solution.pairs``. The scales are not zero where the load is: the forces and works of the solve, and those
    the stiffness gives at the largest displacement (the largest modulus times the model's size times the largest
    displacement, and that force times the displacement), so that a run with no load (bodies pulled apart) is judged
    against its own size. ``ratios`` gives each measure over its allowance, each to be at most 1. The largest overlap
    between the vertices (``max_overlap_mm``) is recorded, not checked: it is of the discretization's size on a curved
    face or at order 2 (section 11.5)."""
    pressures = np.concatenate([got["pressure"] for got in solution.pairs]) if solution.pairs else np.zeros(0)
    gaps = np.concatenate([got["gap"] for got in solution.pairs]) if solution.pairs else np.zeros(0)
    applied, reaction = np.asarray(solution.applied_force), np.asarray(solution.reaction_force)
    contact = np.asarray(solution.contact_force)
    u = float(np.abs(np.asarray(solution.displacement)).max()) if len(solution.displacement) else 0.0
    size = float(np.ptp(mesh.nodes, axis=0).max()) if len(mesh.nodes) else 0.0
    young = max((float(np.max(s["bodies"][b]["E"])) for b in mesh.bodies), default=0.0)
    stiff = young * size * u
    scale = max(float(np.abs(applied).sum() + np.abs(reaction).sum()), stiff, 1e-300)
    work_scale = max(abs(structure["stress_work_j"]), abs(structure["load_work_j"]), stiff * u, 1e-300)
    given, carried = np.zeros((len(solution.parts), 3)), np.zeros(len(solution.parts))
    for got in solution.pairs:
        slave, master = got["parts"]
        given[slave] += got["force"]
        given[master] -= got["force"]
        carried[[slave, master]] += np.linalg.norm(got["force"])
    received = np.array([contact[nodes].sum(axis=0) for nodes in solution.parts]).reshape(-1, 3)
    net = np.array([(applied + reaction + contact)[nodes].sum(axis=0) for nodes in solution.parts]).reshape(-1, 3)
    bound = CONTACT_BALANCE * np.maximum(carried, 1e-300 + CONTACT_BALANCE * scale)
    forces = 0.0
    deltas = list(deltas) if deltas is not None else [None] * len(solution.pairs)
    for c, got, angles in zip(contacts, solution.pairs, deltas):
        terms, load = pressure_terms(mesh, mesh.sides[c["slave"]][c["tag"]], got, lifted)
        force = terms.sum(axis=0)
        # |F - F_face| <= sum over faces of integral p |n - n_face| dA <= sum of 2 sin(delta_T / 2) integral_T p dA,
        # delta_T the largest angle on face T between a normal the solve used and the face normal the solve used there
        angles = np.zeros(len(load)) if angles is None else np.asarray(angles, dtype=float)
        larger = max(float(got["normal_force"]), float(np.linalg.norm(force)), CONTACT_BALANCE * scale)
        allowed = max(float(np.sum(2.0 * np.sin(angles / 2.0) * load)), CONTACT_BALANCE * larger)
        forces = max(forces, float(np.linalg.norm(np.asarray(got["force"]) - force)) / allowed)
    ratios = dict(work=abs(work) / (CONTACT_BALANCE * work_scale),
                  gap=float(max(0.0, -gaps.min())) / (CONTACT_BALANCE * max(u, 1e-300)) if len(gaps) else 0.0,
                  bodies=float(np.max(np.linalg.norm(net, axis=1), initial=0.0)) / (CONTACT_BALANCE * scale),
                  pairs=float(np.max(np.linalg.norm(received - given, axis=1) / bound, initial=0.0)),
                  forces=forces)
    ok = bool(np.all(np.isfinite(pressures)) and np.all(pressures >= 0.0)
              and all(np.isfinite(v) and v <= 1.0 for v in ratios.values()))
    return ok, ratios


def contact_face(mesh, triangles, got, u):
    """Section 11.8's ``surface.contact_faces`` entry of one pair before the record's view places it: the slave
    face's order-1 triangles on its own vertices (global node numbers kept for the placing), with each vertex's
    contact pressure (zero at a vertex the engine did not report) and displacement."""
    pack = cad_replay._packed
    triangles = np.asarray(triangles)[:, :3]
    nodes, local = np.unique(triangles, return_inverse=True)
    pressure = dict(zip((int(n) for n in got["nodes"]), (float(x) for x in got["pressure"])))
    return dict(nodes=pack(nodes, "<u4"), indices=pack(local.reshape(-1), "<u4"),
                pressure=pack(np.array([pressure.get(int(n), 0.0) for n in nodes]), "<f4"),
                displacement=pack(np.asarray(u)[nodes], "<f4"))


def contact_overlap(mesh, lifted, u, contact):
    """Section 11.8's ``max_overlap_mm`` of one pair in contact: over its coincident vertices at order 1, over every
    node of its two sides, edge nodes included, at order 2 (``cad_structure_p2.overlaps``, which measures separated
    pairs)."""
    sides = (contact["slave"], contact["master"])
    if lifted is None:
        return _overlap(mesh, u, contact["tag"], sides)["max_overlap_mm"]
    entry = dict(tag=contact["tag"], bodies=sides, state="separated")
    return cad_structure_p2.overlaps(lifted, u, [entry])[contact["tag"]]["max_overlap_mm"]


def matched_edge_nodes(mesh, lifted, contacts):
    """Section 11.7: the edge nodes of a pair's two sides coincide at order 2, curved or not, so that the gap starts
    at zero; ``RuntimeError`` where a side's six-node faces hold a node the other side's do not (the split and the
    placing of edge nodes by the numbers before the split make them coincide; this states it)."""
    for c in contacts:
        sides = [mesh.sides.get(b, {}).get(c["tag"]) for b in (c["slave"], c["master"])]
        if any(t is None or not len(t) for t in sides):
            continue
        a, b = (lifted.nodes[np.unique(lifted.lift(t))] for t in sides)
        key = lambda x: {tuple(p) for p in np.round(x * 1e12).astype(np.int64)}          # noqa: E731
        if len(a) != len(b) or key(a) != key(b):
            raise RuntimeError(f"the two sides of {c['tag']} do not share their edge nodes' places at order 2")


def quadratic_source(mesh, lifted):
    """Each node of the ten-node mesh numbered as before the split (section 11.10's count): a vertex its
    ``mesh.source``, an edge node one number per pair of its ends' numbers, so that the coincident edge nodes of a
    pair's two sides are one node, as its coincident vertices are."""
    source = np.asarray(mesh.source, dtype=np.int64)
    ends = np.sort(source[np.asarray(lifted.edges)], axis=1)
    _, edge_number = np.unique(ends, axis=0, return_inverse=True)
    return np.concatenate([source, int(source.max()) + 1 + edge_number.reshape(-1)])


def _twins(mesh, slave, master):
    """Each slave node of a pair's trace and the master node at its place (the node split keeps two nodes at one
    point), as a dict."""
    key = lambda n: tuple(np.round(mesh.nodes[n] * 1e12).astype(np.int64))           # noqa: E731
    position = {key(n): int(n) for n in np.unique(master)}
    return {int(n): position[key(n)] for n in np.unique(slave) if key(n) in position}


def _contact_refusal(exc, unknowns=None):
    """The record's refusal of a ``simcase.ContactRefused`` (section 11.9); ``unknowns`` the solve's, for
    ``contact_time``."""
    params = dict(reason=f"contact_{exc.reason}", bodies=exc.bodies, free=exc.free)
    if exc.reason == "free":
        return dict(ok=False, code="CAD_STRUCTURE_ANCHOR", refused="The supports and the contacts leave a group of "
                    "bodies free to move or turn.", params=params)
    if exc.reason == "lifts":
        return dict(ok=False, code="CAD_STRUCTURE", refused="No contact pressure balances the load: it lifts bodies off.",
                    params=dict(params, one_way=exc.one_way))
    if exc.reason == "unfixed":
        return dict(ok=False, code="CAD_STRUCTURE", refused="After the solve the supports and the contacts leave a group "
                    "of bodies free along a motion the load does not push: where it sits is not decided.",
                    params=dict(params, one_way=exc.one_way))
    if exc.reason == "time":
        return dict(ok=False, code="CAD_STRUCTURE", refused=f"The contact solve of {int(unknowns):,} unknowns did not end "
                    f"within the run's time: it stopped after {exc.duration:,.0f} s, in its active set {exc.sets}. Use a "
                    "larger mesh size, or first order.",
                    params=dict(reason="contact_time", duration_s=float(exc.duration), sets=int(exc.sets),
                                unknowns=int(unknowns)))
    return dict(ok=False, code="CAD_STRUCTURE", refused="The contact solve did not settle where the contact presses.",
                params=dict(reason="contact_settle", iterations=getattr(exc, "iterations", None)))


def contact_second_check(direct, lifted, prescribed):
    """Section 11.10's second step at order 2, where the factor (``direct``, ``cad_fill.contact_check``'s answer) does
    not fit: the iterative solve's count (``cad_fill.contact_iterative_check``) where PyAMG loads, its two-level cycle
    being what the iteration needs; without PyAMG, ``direct`` with ``iterative`` "unavailable", which refuses."""
    from simcase import amg_available
    from . import cad_fill
    if not amg_available():
        return dict(direct, iterative="unavailable")
    return dict(cad_fill.contact_iterative_check(len(lifted.nodes), lifted.tets, lifted.unknowns - len(prescribed)),
                direct_mb=direct["factor_mb"])


def contact_solver_path(solution):
    """An order 2 contact record's ``solver`` (version 16 section 15.5), as the engine reports its route: one direct
    factor, or the iteration with the two-level cycle (AMG) and the engine's count of its iterations."""
    if solution.factorized:
        return dict(preconditioner=None, iterations=0, factorized=True)
    return dict(preconditioner="amg", iterations=int(solution.inner_iterations), factorized=False)


def contact_memory_refusal(check, vertices, order=1):
    """CAD_STRUCTURE ``contact_memory`` (section 11.10): ``params`` ``{reason, unknowns, contact_vertices, need_mb,
    limit_mb, element_order}``, ``need_mb`` the counted memory rounded up; at order 2 then ``direct_mb``, the factor's
    count rounded up, and, only where PyAMG is missing, ``iterative`` "unavailable" (section 11.9)."""
    from . import cad_limits
    need, limit = math.ceil(check["factor_mb"]), cad_limits.limit_mb()
    if check.get("iterative") == "unavailable":
        why = (f"would need about {need:,} MB to be factored, over the {limit:,} MB memory limit, and solving it "
               "without a factor needs PyAMG, which is not installed (pip install pyamg)")
    elif check["method"] == "iterative":
        why = (f"would need about {need:,} MB even without a factor (about {math.ceil(check['direct_mb']):,} MB "
               f"factored), over the {limit:,} MB memory limit")
    elif check["method"] == "count":
        why = f"would need about {need:,} MB, over the {limit:,} MB memory limit"
    elif check["method"] == "count_capped":
        why = f"would need more memory than the {limit:,} MB limit allows: counting it alone passed the memory the run had left"
    else:
        why = (f"could not be counted ({check.get('reason', 'unknown')}), and its bound, about {need:,} MB, is over the "
               f"{limit:,} MB memory limit")
    return _refused("CAD_STRUCTURE", f"The contact solve of {check['unknowns']:,} unknowns {why}; nothing was factored. Use "
                    "a larger mesh size.", reason="contact_memory", unknowns=int(check["unknowns"]),
                    contact_vertices=int(vertices), need_mb=need, limit_mb=limit, element_order=int(order),
                    **_contact_memory_route(check, order))


def _contact_memory_route(check, order):
    """The params of a ``contact_memory`` refusal that tell its route at order 2 (section 11.9): ``direct_mb``, and
    ``iterative`` "unavailable" where PyAMG is missing (the iteration was not counted)."""
    if int(order) != 2:
        return {}
    if check.get("iterative") == "unavailable":
        return dict(direct_mb=math.ceil(check["factor_mb"]), iterative="unavailable")
    return dict(direct_mb=math.ceil(check.get("direct_mb", check["factor_mb"])))


def _solve_contact(mesh, inputs, el, report, lifted=None):
    """A structural study with pairs in contact (sections 11.5 to 11.8): simcase's ``solve_matched_contact3d`` on
    the split mesh, at order 2 on its ten-node mesh ``lifted`` (``cad_structure_p2.Lifted``, curved or not), the
    record's values with ``contacts`` after ``overlaps``, ``contact_work_j`` after ``stress_work_j`` and ``warnings``
    last, and the contact's fields and surface; at order 2 also what an order 2 structural record carries."""
    from simcase import ContactRefused, solve_matched_contact3d
    s = inputs["structure"]
    contacts = s["contacts"]
    pairs = [(f"{c['tag']}@{c['slave']}", f"{c['tag']}@{c['master']}") for c in contacts]
    refusal = contact_shared_refusal(mesh, contacts)
    if refusal:
        return refusal
    from . import cad_fill
    if lifted is None:
        prescribed, owner = el.prescribed, el.owner
        check = cad_fill.contact_check(mesh.nodes, mesh.cells, mesh.source, prescribed)
    else:
        matched_edge_nodes(mesh, lifted, contacts)
        prescribed, owner = cad_structure_p2.supports(lifted, s)
        check = cad_fill.contact_check(lifted.nodes, lifted.tets, quadratic_source(mesh, lifted), prescribed)
    # section 11.10: a run whose first solve the memory watchdog stopped is solved once more without a factor
    # (cad_structure_p2.retry_after_memory_stop), never factored again
    factor = check["fits"] and not inputs.get(cad_structure_p2.RETRY_KEY)
    if not factor and lifted is not None:
        # section 11.10 at order 2: where the factor does not fit, the iteration without a factor, if that fits
        check = contact_second_check(check, lifted, prescribed)
    if not check["fits"]:
        return contact_memory_refusal(check, sum(len(np.unique(mesh.galerkin.tagged_faces[a])) for a, _ in pairs),
                                      1 if lifted is None else 2)
    report("structure")
    E = {b: s["bodies"][b]["E"] for b in mesh.bodies}
    made = []
    for c in contacts:
        try:
            made.append(contact_normals(inputs, mesh, c))
        except FaceSideError as exc:    # section 11.5: the worker's outward is wrong; never turned. The pair is the
            tag = c["tag"]              # one being made: a slave face may be in several pairs
            return _refused("CAD_STRUCTURE", f"Internal error: the CAD worker's surface of face {exc.face} of the pair "
                            f"in contact {tag} points into its body.", reason="internal", pair=tag)
    normals, rough, seen = zip(*made) if made else ((), (), ())
    try:
        solution, version, warnings = solve_matched_contact3d(
            mesh.galerkin, prescribed, E, el.nu, pairs, traction=el.traction, normals=normals,
            quadratic=None if lifted is None else lifted.q, before_factorization=lambda unknowns: factor,
            duration=cad_structure_p2._time_limit_s(), **el.body)
    except ContactRefused as exc:
        return _contact_refusal(exc, check["unknowns"])
    except ValueError as exc:
        return _elastic_refusal(exc)
    if lifted is None:
        warnings = curved_warnings(rough, warnings)
    elif not lifted.curved:
        warnings = facet_warnings(rough, [c["tag"] for c in contacts], warnings)
    if lifted is None:
        structure, u, vm, principal = _structure_values(mesh, inputs, el, solution, None, None, None)
    else:
        _, _, _, shear, lame = cad_structure_p2.moduli(mesh, s)
        u = np.asarray(solution.displacement, dtype=float)
        strain_work, _, _ = cad_structure_p2.integrals(lifted, u, shear, lame)
        lifted.nodal = cad_structure_p2.nodal_stress(lifted, u, shear, lame)
        structure, u, vm, principal = cad_structure_p2.structure_values(
            lifted, inputs, el, (solution, version, prescribed, owner, strain_work, 0.0, 0.0), None)
    entries, work, node_pressure = {}, 0.0, np.zeros(len(mesh.nodes))
    for c, (slave, master), got in zip(contacts, pairs, solution.pairs):
        twins = _twins(mesh, mesh.galerkin.tagged_faces[slave], mesh.galerkin.tagged_faces[master])
        p, gap = got["pressure"], got["gap"]
        work += math.fsum(p * got["weighted_gap"])
        for n, value in zip(got["nodes"], p):
            node_pressure[n] = max(node_pressure[n], value)
            if int(n) in twins:
                node_pressure[twins[int(n)]] = max(node_pressure[twins[int(n)]], value)
        entries[c["tag"]] = dict(slave=c["slave"], force_n=[float(x) for x in got["force"]],
                                 normal_force_n=got["normal_force"], area_mm2=got["area"] * 1e6,
                                 paired_area_mm2=got["paired_area"] * 1e6,
                                 max_pressure_pa=float(p.max()) if len(p) else 0.0,
                                 max_gap_mm=max(0.0, float(gap.max()) * 1e3) if len(gap) else 0.0,
                                 max_overlap_mm=contact_overlap(mesh, lifted, u, c),
                                 pressing_vertices=int(np.count_nonzero(got["pressing"])), vertices=int(len(p)),
                                 iterations=solution.iterations)
    # section 11.8's checks before a record is written
    ok, _ = contact_checks(mesh, s, solution, work, structure, contacts, [x["angles"] for x in seen], lifted)
    if not ok:
        return dict(ok=False, code="CAD_STRUCTURE", refused="The contact solve failed its checks.",
                    params=dict(reason="contact"))
    ordered = {}
    for key, value in structure.items():
        ordered[key] = value
        if key == "overlaps":
            ordered["contacts"] = entries
        if key == "stress_work_j":
            ordered["contact_work_j"] = work
    if warnings:
        ordered["warnings"] = warnings
    out = study_runs._field_and_surface(mesh, inputs, None, None, None, by_body=True)
    _maps(mesh, inputs, out, [(u, vm, principal)])
    if lifted is not None:                               # what an order 2 structural record carries (version 16 §15)
        cad_structure_p2.nodal_maps(lifted, inputs, out)
        out["field"]["quadratic_edges"] = cad_replay._packed(lifted.edges, "<u4")
        if lifted.curved:
            out["field"]["edge_nodes_m"] = cad_replay._packed(lifted.nodes[len(mesh.nodes):], "<f8")
    pack = cad_replay._packed
    out["field"]["contacts"] = {c["tag"]: dict(nodes=pack(got["nodes"], "<u4"), pressure_pa=pack(got["pressure"], "<f8"),
                                               gap_m=pack(got["gap"], "<f8"))
                                for c, got in zip(contacts, solution.pairs)}
    used, _, _ = study_runs.surface_vertices(mesh, True)
    out["surface"]["contact_pressure"] = pack(node_pressure[used], "<f4")
    out["surface"]["contact_faces"] = {c["tag"]: contact_face(mesh, mesh.galerkin.tagged_faces[slave], got, u)
                                       for c, (slave, _), got in zip(contacts, pairs, solution.pairs)}
    pressures = [float(got["pressure"].max()) for got in solution.pairs if len(got["pressure"])]
    out["surface"]["contact_ranges"] = dict(contact_pressure_max=max(pressures, default=0.0))
    result = dict(solver_version=version, values=ordered, field=out["field"], surface=out["surface"])
    if lifted is None:
        stiff = stiff_cells(el, solution, None, None)
        if stiff is not None:
            result["stiff_cells"] = stiff
        _with_flat_maxima(result, mesh, vm)
        with_held_edge_maxima(result, mesh, s["supports"], _largest(mesh, vm))
        return result
    # order 2, as cad_structure_p2.run writes it: the ten-node mesh and the solver's path (version 16 section 15.5),
    # here one direct factor and no iteration; the largest stress is a node's, standing where the body's elements
    # that meet at it do
    shape = dict(moved=lifted.placed.moved, straight_faces=lifted.placed.straight_faces) if lifted.curved else {}
    result.update(mesh=dict(element_order=2, quadratic_nodes=lifted.quadratic_nodes, **shape),
                  solver=contact_solver_path(solution))
    _with_flat_maxima(result, mesh, vm)
    places = {}
    for i, (at, mises, _) in enumerate(lifted.nodal):
        top = int(mises.argmax())
        if mises[top] > 0:
            places[mesh.bodies[i]] = mesh.cells[(mesh.regions == i) & (lifted.tets == at[top]).any(axis=1)]
    with_held_edge_maxima(result, mesh, s["supports"], places)
    return result


def contact_shared_refusal(mesh, contacts):
    """CAD_STRUCTURE ``contact_shared_edge`` (cad_document_v17.md sections 11.4 and 11.9), after meshing: in a study listing
    its bodies, a pair in contact whose two bodies the engine would take as one body (one connected part of the mesh)
    because listed bodies share nodes where they meet a body the study leaves out. The node split is the whole model's,
    so where two bodies were both bonded to that body their meshes stay joined at the edge or point they share with it,
    directly (the pair's own two bodies) or through other listed bodies. ``params`` ``{reason, pair, bodies, joined,
    left_out}``: the contact tag, its slave and master, the pairs of listed bodies that share nodes only where they meet
    left-out bodies (``[[slave, master]]`` where the pair's own bodies do; a pair in the model's order otherwise), in the
    model's order, and the left-out bodies at those nodes, in the model's order. A bonded pair shares the nodes of its
    face, which no left-out body touches, so it is never in ``joined``. None without such a pair (a study of the whole
    model has none)."""
    parent = getattr(mesh, "parent", None)
    if parent is None:
        return None
    index = {b: i for i, b in enumerate(mesh.bodies)}
    nodes = [np.unique(mesh.cells[mesh.regions == i]) for i in range(len(mesh.bodies))]
    left = [i for i, b in enumerate(parent.bodies) if b not in index]
    outside = np.zeros(len(parent.nodes), dtype=bool)
    for i in left:
        outside[np.unique(parent.cells[parent.regions == i])] = True
    whole = np.asarray(mesh.whole)
    links, joined = {}, {}
    for a in range(len(nodes)):
        for b in range(a + 1, len(nodes)):
            shared = np.intersect1d(nodes[a], nodes[b])
            if len(shared):
                links.setdefault(a, set()).add(b)
                links.setdefault(b, set()).add(a)
                if outside[whole[shared]].all():
                    joined[a, b] = whole[shared]
    for c in contacts:
        slave, master = index[c["slave"]], index[c["master"]]
        part, todo = {slave}, [slave]
        while todo:
            for k in links.get(todo.pop(), ()):
                if k not in part:
                    part.add(k)
                    todo.append(k)
        if master not in part:
            continue
        inside = sorted((a, b) for a, b in joined if a in part and b in part)
        pairs = [[c["slave"], c["master"]] if {a, b} == {slave, master} else [mesh.bodies[a], mesh.bodies[b]]
                 for a, b in inside]
        at = np.unique(np.concatenate([joined[k] for k in inside])) if inside else np.zeros(0, dtype=np.int64)
        touching = np.isin(parent.cells, at).any(axis=1)
        names = [parent.bodies[i] for i in left if np.any(touching & (parent.regions == i))]
        listed = ", ".join(names) or "a left-out body"
        through = "; ".join(f"{a} and {b}" for a, b in pairs)
        return _refused("CAD_STRUCTURE", f"Bodies {c['slave']} and {c['master']} are set in contact ({c['tag']}) but "
                        f"their meshes are joined where {through} meet {listed}, which the study leaves out, so the "
                        f"contact cannot be solved. Add {listed} to the study's bodies and set the bond between "
                        f"{listed} and one body of each of those pairs to contact or separated: adding {listed} alone "
                        "puts the pair inside one group of bonded bodies where both are bonded to it.",
                        reason="contact_shared_edge", pair=c["tag"], bodies=[c["slave"], c["master"]], joined=pairs,
                        left_out=names)
    return None


def listed_record(result, mesh, inputs):
    """What a study listing its bodies adds to its child's answer (cad_document_v16.md section 18.5): the listed
    bodies' tetrahedra (``solved_tetrahedra``, for the record's ``mesh``) and, last in ``values``, the structural
    conditions that took no part (``unused_conditions``), only when there are any: in the structure's values, beside
    its ``bodies`` (a thermo-structural record's ``values.structure``). A refusal (no ``values``) passes unchanged."""
    if mesh.whole is None or "values" not in result:
        return result
    result["solved_tetrahedra"] = int(len(mesh.cells))
    if inputs.get("unused_conditions"):
        unused = dict(unused_conditions=list(inputs["unused_conditions"]))
        if inputs["kind"] in ("structural", "modes"):
            result["values"] = dict(result["values"], **unused)
        else:
            result["values"] = dict(result["values"], structure=dict(result["values"]["structure"], **unused))
    return result


def _elastic_refusal(exc):
    if getattr(exc, "bodies", None) is not None:
        return dict(ok=False, code="CAD_STRUCTURE_ANCHOR", refused="Supports leave a part free to move or turn.",
                    params=dict(reason="rigid", bodies=exc.bodies, free=exc.free))
    if hasattr(exc, "balance_error"):
        return dict(ok=False, code="CAD_STRUCTURE", refused="The elastic solve failed its balance check.",
                    params=dict(reason="balance", error_rel=exc.balance_error))
    return dict(ok=False, code="CAD_STRUCTURE", refused=f"The elastic solve failed: {exc}")


def _structure_values(mesh, inputs, el, solution, temperature, element, load_time):
    """Section 10's structure values of one elastic solution, and its displacement, von Mises stress and
    principal stresses per tetrahedron."""
    s = inputs["structure"]
    bodies = mesh.bodies
    u = np.asarray(solution.displacement, dtype=float)
    stress, strain = np.asarray(solution.stress, dtype=float), np.asarray(solution.strain, dtype=float)
    reaction = np.asarray(solution.reaction_force, dtype=float)
    reactions = {sup["id"]: np.zeros(3) for sup in s["supports"]}
    for (node, comp), sid in el.owner.items():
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
    weights, weight = el.weigh(np.abs(mesh.vol))
    if weights is not None:
        # cad_document_v16.md section 19.5: each body's weight right after its volume, the total after the loads,
        # and the balance with the weight in it
        per_body = {b: dict(volume_mm3=e["volume_mm3"], weight_n=weights[b],
                            **{k: v for k, v in e.items() if k != "volume_mm3"}) for b, e in per_body.items()}
    structure = dict(reactions_n={k: [float(x) for x in v] for k, v in reactions.items()}, loads_n=el.loads_n,
                     **(dict(weight_n=weight) if weight is not None else {}),
                     force_balance_n=[math.fsum([*(r[i] for r in reactions.values()), *(l[i] for l in el.loads_n.values()),
                                                 *([weight[i]] if weight is not None else [])]) for i in range(3)])
    if inputs["kind"] == "thermo_structural":
        # section 10: the thermal strain's internal forces and work, which the scales of the checks add
        if element is None:
            alpha = np.array([s["bodies"][bodies[r]]["alpha"] for r in mesh.regions])
            young = np.array([s["bodies"][bodies[r]]["E"] for r in mesh.regions])
            poisson = np.array([s["bodies"][bodies[r]]["nu"] for r in mesh.regions])
            sigma_th = young / (1.0 - 2.0 * poisson) * alpha * (temperature[mesh.cells].mean(axis=1) - s["reference_kelvin"])
        else:
            young, poisson, _, thermal = element
            sigma_th = young / (1.0 - 2.0 * poisson) * thermal
        volume = np.abs(mesh.vol)
        structure.update(load_time_s=load_time,
                         thermal_force_n=math.fsum(volume * np.abs(sigma_th) *
                                                   np.linalg.norm(mesh.grads, axis=2).sum(axis=1)),
                         thermal_work_j=math.fsum(volume * np.abs(sigma_th * np.trace(strain, axis1=1, axis2=2))))
    skip = {c["tag"] for c in s.get("contacts", [])}
    structure.update(overlaps=_overlaps(mesh, u, inputs["heat"]["contacts"], skip), bodies=per_body,
                     load_work_j=load_work, stress_work_j=stress_work)
    return structure, u, vm, principal


def _strain_of(el, temperature, element):
    """The thermal strain of each tetrahedron."""
    if element is not None:
        return element[3]
    alpha = np.array([el.s["bodies"][el.mesh.bodies[r]]["alpha"] for r in el.mesh.regions])
    return alpha * (temperature[el.mesh.cells].mean(axis=1) - el.tref)


def stiff_cells(el, solution, temperature, element):
    """The record's optional ``stiff_cells`` of a first-order solve (cad_document_v16.md section 20): the stiffest
    connected part and the estimate of ``galerkin.stress_recovery``, or None when no part is below its limit (the
    limits of ``simcase.too_stiff_bodies``) or a table gives the modulus."""
    from types import SimpleNamespace

    from simcase import too_stiff_bodies
    if not el.fixed_operator:
        return None
    mesh, bodies = el.mesh, el.s["bodies"]
    young = {b: float(bodies[b]["E"]) for b in mesh.bodies}
    scale = 0.0
    if temperature is not None:
        scale = float((np.array([young[mesh.bodies[r]] for r in mesh.regions]) * np.abs(_strain_of(el, temperature, element))).max())
    found = too_stiff_bodies(SimpleNamespace(tets=mesh.cells, nodes=mesh.nodes, regions=mesh.regions,
                                             region_names=mesh.bodies),
                             solution.stress, young, el.nu, solution.displacement, scale=scale)
    if not found:
        return None
    worst = found[0]
    energy = scale > 0 or any(el.prescribed.values())
    return dict(bodies=[mesh.bodies[i] for i in np.unique(mesh.regions[worst.cells])], ratio=float(worst.deflection_ratio),
                of="energy" if energy else "deflection", poisson_ratio=float(worst.largest_poisson_ratio))


#: cad_document_v16.md section 22: a tetrahedron whose shape is below this is near-flat, and its stress is not to be trusted
FLAT_SHAPE = 0.05
#: the same section: a body is noted when its largest stress falls by at least this fraction without its near-flat elements
FLAT_DROP = 0.01


def tetrahedron_shapes(nodes, cells):
    """The shape 6 sqrt(2) V / L³ of each tetrahedron (section 22), V its volume and L its longest edge: 1 for a regular
    one, 0 for a flat one. ``cells`` are the four corners, so a curved element is taken as the straight one through them."""
    corners = np.asarray(nodes, dtype=float)[np.asarray(cells)[:, :4]]
    volume = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1])) / 6
    longest = np.max([np.linalg.norm(corners[:, i] - corners[:, j], axis=1) for i in range(4) for j in range(i)], axis=0)
    return 6 * math.sqrt(2) * volume / longest ** 3


def faces_near(mesh, tet):
    """The references of the faces of a tetrahedron's body that it touches at a vertex, then of those that an element
    sharing a vertex with it touches, each group in the mesh's order, and how many the first group has (section 22.1). A face
    without a reference is left out."""
    body = mesh.regions[tet]
    around = np.unique(mesh.cells[(mesh.regions == body) & np.isin(mesh.cells, mesh.cells[tet]).any(axis=1)])
    faces = [(cad_mesh._shown(tag), tri) for tag, tri in mesh.exposed.items() if cad_mesh.tag_bodies(tag)[0] == mesh.bodies[body]]
    own, near = ([f for f, tri in faces if f is not None and np.isin(tri, at).any()] for at in (mesh.cells[tet], around))
    return list(dict.fromkeys(own + near)), len(own)


def flat_maxima(mesh, von_mises):
    """The record's optional ``flat_maxima`` (section 22) from the mesh and the von Mises stress per tetrahedron that the
    values and the field hold: the bodies whose largest one sits in a near-flat element, each with that element's shape, the
    number of its near-flat elements, the faces near that element and its longest and shortest edge, and the largest over its
    others. None when there is no such body."""
    shapes = tetrahedron_shapes(mesh.nodes, mesh.cells)
    flat, found = shapes < FLAT_SHAPE, {}
    for i, b in enumerate(mesh.bodies):
        mine = np.flatnonzero(mesh.regions == i)
        out = mine[flat[mine]]
        if not len(out):
            continue
        top = mine[int(von_mises[mine].argmax())]
        if not flat[top] or not von_mises[top] > 0:
            continue
        kept = von_mises[mine[~flat[mine]]]
        if len(kept) and (kept.max() == von_mises[top] or kept.max() > (1 - FLAT_DROP) * von_mises[top]):
            continue
        corners = np.asarray(mesh.nodes)[mesh.cells[top][:4]]
        edges = [float(np.linalg.norm(corners[i] - corners[j])) * 1e3 for i in range(4) for j in range(i)]
        faces, touched = faces_near(mesh, top)
        found[b] = dict(shape=float(shapes[top]), elements=int(len(out)), faces=faces, touched=touched,
                        longest_edge_mm=max(edges), shortest_edge_mm=min(edges),
                        **(dict(max_von_mises_without_flat_pa=float(kept.max())) if len(kept) else {}))
    return dict(shape_limit=FLAT_SHAPE, bodies=found) if found else None


def _with_flat_maxima(result, mesh, von_mises):
    """A solve's answer with the note of ``flat_maxima``, when there is one."""
    found = flat_maxima(mesh, von_mises)
    if found is not None:
        result["flat_maxima"] = found
    return result


def held_outline(mesh, supports):
    """The outline of the faces that ``supports`` hold in all three directions (cad_document_v16.md section 26):
    ``(edges, holders)``, the mesh edges ``(n, 2)`` that bound them, each pair ascending, and for each the places in
    ``supports`` of those that hold its face. An edge between two such faces bounds neither."""
    held = {}
    for k, sup in enumerate(supports):
        for face, components in sup["faces"].items():
            if face in mesh.exposed and components:
                held.setdefault(face, {})[k] = {int(c) for c in components}
    faces = [f for f, by in held.items() if set().union(*by.values()) == {0, 1, 2}]
    if not faces:
        return np.empty((0, 2), dtype=np.int64), []
    sides = [np.sort(np.asarray(mesh.exposed[f])[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1) for f in faces]
    owner = np.repeat(np.arange(len(faces)), [len(e) for e in sides])
    edges, first, times = np.unique(np.concatenate(sides), axis=0, return_index=True, return_counts=True)
    return edges[times == 1].astype(np.int64), [list(held[faces[i]]) for i in owner[first[times == 1]]]


def held_edge_maxima(outline, places, supports):
    """The record's optional ``held_edge_maxima`` (section 26): the bodies whose largest von Mises stress stands on
    ``outline`` (``held_outline``), each with the ids of the supports that hold the face there, in
    document order. ``places`` ``{body: the corners of the elements its largest is of}``; None when there is no such body."""
    nodes, holders = outline
    found = {}
    for body, at in places.items():
        here = {k for row in np.flatnonzero(np.isin(nodes, at).any(axis=1)) for k in holders[row]}
        if here:
            found[body] = dict(conditions=[supports[k]["id"] for k in sorted(here)])
    return dict(bodies=found) if found else None


def with_held_edge_maxima(result, mesh, supports, places):
    """A solve's answer with the note of ``held_edge_maxima``, when there is one."""
    found = held_edge_maxima(held_outline(mesh, supports), places, supports)
    if found is not None:
        result["held_edge_maxima"] = found
    return result


def _largest(mesh, von_mises):
    """``{body: the corners of the element with its largest von Mises stress}``, a body without stress left out."""
    tops = {b: mine[int(von_mises[mine].argmax())] for b, mine in ((b, np.flatnonzero(mesh.regions == i)) for i, b in enumerate(mesh.bodies))}
    return {b: mesh.cells[top] for b, top in tops.items() if von_mises[top] > 0}


def _thermal_strain(el, temperature, element):
    """The extremes of the thermal strain over the tetrahedra (section 10, ``cad-structural-v3``)."""
    thermal = _strain_of(el, temperature, element)
    return dict(thermal_strain_min=float(thermal.min()), thermal_strain_max=float(thermal.max()))


def _maps(mesh, inputs, out, structures):
    """The structure's maps: one displacement and stress field (and surface) per entry of ``structures``
    ((u, vm, principal) each); a single entry is version 11's single map. The surface is that of
    ``cad_study._field_and_surface`` with ``by_body``."""
    pack = cad_replay._packed
    field, surface = out["field"], out["surface"]
    used, bodies, _ = study_runs.surface_vertices(mesh, True)
    on = [(_vertex_means(mesh, vm, used, bodies), _vertex_means(mesh, p, used, bodies)) for _, vm, p in structures]
    one = len(structures) == 1 and "saved_s" not in field
    pick = (lambda xs: xs[0]) if one else list
    field.update(displacement_m=pick([pack(u, "<f8") for u, _, _ in structures]),
                 von_mises_pa=pick([pack(vm, "<f8") for _, vm, _ in structures]),
                 principal_stress_pa=pick([pack(p, "<f8") for _, _, p in structures]))
    if "saved_s" in field:
        field["saved_s"] = field.pop("saved_s")          # after the structure's fields, as in a transient heat record
    surface.update(displacement=pick([pack(u[used], "<f4") for u, _, _ in structures]),
                   von_mises=pick([pack(vm, "<f4") for vm, _ in on]),
                   principal_max=pick([pack(p[:, 0], "<f4") for _, p in on]),
                   principal_min=pick([pack(p[:, 2], "<f4") for _, p in on]),
                   stress_ranges=dict(von_mises_min=float(min(vm.min() for vm, _ in on)),
                                      von_mises_max=float(max(vm.max() for vm, _ in on)),
                                      principal_min_min=float(min(p[:, 2].min() for _, p in on)),
                                      principal_max_max=float(max(p[:, 0].max() for _, p in on))))


def _range(exc, inputs, prop=None):
    return study_runs.range_refusal(exc, inputs["structure"]["materials"], prop or getattr(exc, "property"))


def solve(volume_mesh, inputs, report, kept=None):
    """``{solver_version, values, field, surface}`` of a structural study, or a refusal. ``volume_mesh`` is a
    list on several meshes (cad_document_v15.md sections 8 to 10): each part solves on its own mesh, the
    Joule heat is projected onto the heat mesh and the temperature interpolated onto the structure's. Where two
    consecutive solves share a mesh of first-order elements, the Joule heat and the temperature go one way through
    galerkin's coupling layer (``study_runs.carried``); the temperature read at listed bodies' nodes does not. ``kept``
    (cad_reuse.Kept) gives the kept electric and heat units and transfers of a one-way run (cad_stage7d2.md):
    each is taken when kept, else computed and kept."""
    from simcase import TableRangeError
    from . import cad_reuse, cad_transfer
    kept = kept if kept is not None else cad_reuse.Kept()
    placed = None
    if isinstance(volume_mesh, list):
        meshes = cad_transfer.Meshes(volume_mesh, inputs, study_runs.Mesh)
        mesh, hmesh = meshes.of("structure"), meshes.of("heat")
        emesh = meshes.of("electric") if "electric" in inputs else hmesh
    else:
        meshes = None
        if cad_structure_p2.curved(inputs["study"]):
            volume_mesh, placed = cad_structure_p2.place(volume_mesh, inputs)
            if placed is None:
                return volume_mesh                        # the refusal
        mesh = hmesh = emesh = study_runs.Mesh(volume_mesh, inputs)
    listed = inputs["study"].get("bodies")
    if listed is not None and set(listed) >= set(hmesh.bodies):
        listed = None                                     # section 18.1: a list of every body solves as without it
    if listed is not None:
        # cad_document_v16.md section 18.2: the elastic solve on the listed bodies' tetrahedra; the heat and the
        # electric part stay the whole model's
        if meshes is not None:
            from .cad_study import bodies_refusal
            return bodies_refusal(inputs["study"], several=True)  # with several meshes: not built
        mesh = hmesh.listed(listed, inputs.get("contact_faces"))
    if inputs["kind"] == "modes":                        # cad_document_v17.md section 3
        from . import cad_modes
        return cad_modes.solve(mesh, inputs, report)
    s = inputs["structure"]
    if s.get("contacts"):                                # cad_document_v17.md section 11, at either order
        lifted = (cad_structure_p2.Lifted(mesh, placed, cad_structure_p2.CONTACT_CURVED_RULE)
                  if cad_structure_p2.element_order(inputs["study"]) == 2 else None)
        el = _Elastic(mesh, s, lifted.area_vectors if lifted is not None and lifted.curved else None)
        return listed_record(_solve_contact(mesh, inputs, el, report, lifted), mesh, inputs)
    if cad_structure_p2.element_order(inputs["study"]) == 2:
        # cad_document_v16.md section 15: one mesh (section 15.3 refuses several), its own steady heat if any
        lifted = cad_structure_p2.Lifted(mesh, placed)
        el = _Elastic(mesh, s, lifted.area_vectors if lifted.curved else None)
        whole = None if mesh is hmesh or inputs["kind"] != "thermo_structural" else cad_structure_p2.Lifted(hmesh, placed)
        return cad_structure_p2.run(mesh, inputs, el, report, kept, lifted, whole)
    el = _Elastic(mesh, s)
    values, temperature, load_time, version, coupled, note = {}, None, None, None, False, None
    electric, heat_temperature = None, None
    try:
        if inputs["kind"] == "thermo_structural":
            report("heat")
            hv = inputs["heat_study"]
            heat_inputs = dict(inputs, study=hv, kind=hv["kind"])
            coupled_heat = thermoelastic(inputs["study"], hv if hv["kind"] != "steady_heat" else None)
            if coupled_heat:
                result = _solve_thermoelastic(mesh, inputs, heat_inputs, el, report, meshes,
                                              None if mesh is hmesh else hmesh)
                return listed_record(result, mesh, inputs) if "values" in result else result
            if study_runs.coupled_joule(heat_inputs):
                loop = _kept_loop(kept, emesh, hmesh, meshes)
                if loop is None:
                    run = study_runs.solve_transient_coupled_joule if study_runs.transient(hv) else \
                        study_runs.solve_coupled_joule
                    timer = cad_reuse.Timer()
                    got = run(hmesh, heat_inputs, report, keep=True, meshes=meshes)
                    if "refused" in got:
                        return got
                    loop = dict(values=got["values"], temperature=np.asarray(got["temperatures"][-1], dtype=float),
                                electric=got["electric"], joule=got["joule"], contact=got["contact"])
                    _keep_loop(kept, loop, meshes, timer.seconds())
                values, coupled, note = loop["values"], True, loop["contact"]
                temps, electric, joule = [loop["temperature"]], loop["electric"], loop["joule"]
            else:
                joule = None
                if "electric" in inputs:
                    try:
                        electric, values["electric"], note = study_runs.electric_unit(emesh, heat_inputs, kept)
                    except ValueError as exc:
                        return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                                    params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
                    joule = electric.joule_power_density
                    if emesh is not hmesh:
                        source = joule
                        joule = study_runs.kept_transfer(meshes, kept, "electric", "heat", "joule_w_m3",
                                                         lambda: np.asarray(source, dtype=float))
                # the heat unit feeds the structure one way: its last temperature is all the structure reads
                got = kept.take("heat", lambda a, d: len(a["temperature"]) == len(hmesh.nodes)
                                and isinstance(d.get("values"), dict))
                if got is not None:
                    temps, values["heat"] = [got["arrays"]["temperature"]], got["data"]["values"]
                else:
                    if joule is not None and emesh is hmesh:   # one mesh: the heat solve reads it through the coupling layer
                        joule = study_runs.carried(emesh, joule, hmesh, "element", "W/m^3")
                    timer = cad_reuse.Timer()
                    try:
                        temps, version, values["heat"], saved = study_runs.solve_heat(
                            hmesh, heat_inputs, joule, report=lambda k: report("heat", k))
                    except ValueError as exc:
                        return study_runs.heat_refusal(exc)
                    kept.keep("heat", dict(temperature=np.asarray(temps[-1], dtype=float)),
                              dict(values=values["heat"]), timer.seconds())
            temperature = heat_temperature = np.asarray(temps[-1], dtype=float)
            if mesh.whole is not None:                   # section 18.3: read at the listed bodies' nodes
                temperature = heat_temperature[mesh.whole]
            elif hmesh is not mesh:
                temperature = study_runs.kept_transfer(meshes, kept, "heat", "structure", "temperature",
                                                       lambda: heat_temperature)
            else:                                         # one mesh: handed over through the coupling layer
                temperature = study_runs.carried(hmesh, heat_temperature, mesh, "node", "K")
            if study_runs.transient(hv):
                load_time = float(study_runs.times_of(hv)[0][-1])
    except cad_transfer.Refused as refused:
        return refused.answer
    report("structure")
    try:
        solution, version, element = el.solve(temperature)
    except TableRangeError as exc:
        return _range(exc, inputs)
    except ValueError as exc:
        return _elastic_refusal(exc)
    structure, u, vm, principal = _structure_values(mesh, inputs, el, solution, temperature, element, load_time)
    v3 = coupled or el.tabled
    if v3:
        structure.update(_thermal_strain(el, temperature, element))
    # a Joule heat solve keeps its electric part, as a version 10 cad-joule-v1 record does
    values = structure if inputs["kind"] == "structural" else dict(**values, structure=structure)
    out = study_runs._field_and_surface(mesh, inputs, None, None if temperature is None else [temperature], None,
                                        by_body=True)
    _maps(mesh, inputs, out, [(u, vm, principal)])
    result = dict(solver_version=version, values=values, field=out["field"], surface=out["surface"])
    stiff = stiff_cells(el, solution, temperature, element)
    if stiff is not None:
        result["stiff_cells"] = stiff
    _with_flat_maxima(result, mesh, vm)
    with_held_edge_maxima(result, mesh, inputs["structure"]["supports"], _largest(mesh, vm))
    cad_contact_area.noted(result, note)
    if v3:
        result["result"] = "cad-structural-v3"
    listed_record(result, mesh, inputs)
    if meshes is not None:
        # each other mesh keeps its geometry and its parts' fields; a target keeps what it received
        # (cad_document_v15.md section 10): the heat mesh the projected Joule heat, the structure's (the
        # top-level field) the interpolated temperature
        others = {}
        projected = electric is not None and emesh is not hmesh
        if hmesh is not mesh:
            others[str(meshes.index("heat"))] = study_runs._field_and_surface(hmesh, inputs, None, [heat_temperature],
                                                                             None)
        heat_field = result["field"] if hmesh is mesh else others[str(meshes.index("heat"))]["field"]
        if projected:
            heat_field["joule_w_m3"] = cad_replay._packed(joule, "<f8")
            if emesh is not mesh:
                others[str(meshes.index("electric"))] = study_runs._field_and_surface(emesh, inputs, electric, None,
                                                                                     None)
        result.update(meshes=others, transfers=meshes.transfers(study_runs.transient(inputs["heat_study"]) or coupled))
    return result


def _kept_loop(kept, emesh, hmesh, meshes):
    """A kept coupled joule loop that feeds the structure one way (cad_stage7d2.md section 2): what the
    structure and the record read of it, when its arrays fit the meshes; its transfers' notes are put back
    in ``meshes`` as the loop left them. None when it is not kept or fails its check."""
    def fits(a, d):
        sizes = dict(temperature=len(hmesh.nodes), potential=len(emesh.nodes), current=3 * len(emesh.cells),
                     electric_joule=len(emesh.cells))
        if "joule" in a:
            sizes["joule"] = len(hmesh.cells)
        return all(len(a.get(k, ())) == n for k, n in sizes.items()) and isinstance(d.get("values"), dict) \
            and ("joule" in a) == (d.get("projected") is True)
    got = kept.take("coupled", fits)
    if got is None:
        return None
    a, d = got["arrays"], got["data"]
    for source, target, field, note in d.get("notes", []):
        meshes.records[(source, target, field)] = note
    electric = study_runs._KeptElectric(dict(potential=a["potential"], current=a["current"], joule=a["electric_joule"]))
    return dict(values=d["values"], temperature=a["temperature"], electric=electric, joule=a.get("joule"), contact=d["contact"])


def _keep_loop(kept, loop, meshes, seconds):
    """Keep a coupled joule loop's results for later runs: the last temperature, the electric fields, the Joule
    density moved onto the heat mesh (on several meshes), the values and the transfers' notes."""
    e = loop["electric"]
    arrays = dict(temperature=loop["temperature"], potential=e.electric_potential, current=e.current_density,
                  electric_joule=e.joule_power_density)
    if loop["joule"] is not None:
        arrays["joule"] = loop["joule"]
    notes = [] if meshes is None else [[*k, v] for k, v in meshes.records.items()]
    kept.keep("coupled", arrays, dict(values=loop["values"], notes=notes, projected=loop["joule"] is not None,
                                      contact=loop["contact"]), seconds)


def _solve_thermoelastic(mesh, inputs, heat_inputs, el, report, meshes=None, whole=None):
    """Coupled thermo-elasticity over a transient heat study (section 9): per interval the staggered loop of
    ``simcase.solve_transient_thermoelastic3d_coupled``, with the electric solve first under a coupled
    joule heat study; the record ``cad-structural-v3`` with the structure at every saved time.

    With ``meshes`` (cad_transfer.Meshes, cad_document_v15.md section 9.5) each part solves on its own mesh
    and every iterate moves the fields between them: the temperature from the heat mesh to the structure's
    (and the electric mesh's), the thermoelastic and Joule heat onto the heat mesh. The loop's temperature
    and its convergence are the heat mesh's; the structure's tolerance is judged on its own mesh.

    With ``whole`` (one mesh, cad_document_v16.md section 18.4) ``mesh`` is a study's listed bodies of ``whole``
    (Mesh.listed), and ``whole`` the heat's: the structure reads the temperature at its nodes, and only its
    tetrahedra take the thermoelastic heat and the capacity at constant strain."""
    import copy
    # the structure is solved at every iterate: where the diagonal does not converge, one kept factorization costs less
    # than AMG each time
    el.preconditioner = "diagonal"
    el.loop = True
    from simcase import (CapacityError, CouplingError, TableRangeError, solve_transient_heat3d,
                         solve_transient_thermoelastic3d_coupled)
    from . import cad_transfer
    hv = heat_inputs["study"]
    s = inputs["structure"]
    t0 = float(s["reference_kelvin"])
    hmesh = (mesh if whole is None else whole) if meshes is None else meshes.of("heat")
    emesh = hmesh if meshes is None or "electric" not in inputs else meshes.of("electric")
    # cad_document_v16.md section 18.4: the structure on a study's listed bodies, a part of the heat's one mesh;
    # the temperature is read at its nodes, and only its tetrahedra take the thermoelastic term
    listed = meshes is None and hmesh is not mesh
    apart = hmesh is not mesh and not listed
    across = emesh is not hmesh
    hel = el if not apart else copy.copy(el)          # the element values of E and alpha on the heat mesh
    if apart:
        hel.mesh = hmesh

    def on_structure(T):
        if listed:
            return np.asarray(T)[mesh.whole]
        return meshes.interpolate("heat", "structure", T) if apart else T

    def on_heat(values):
        """A per-tetrahedron array of the listed mesh on the heat mesh's tetrahedra, NaN on left-out ones (no
        elastic term there: no thermoelastic heat, the capacity rho c)."""
        if not listed:
            return values
        out = np.full(len(hmesh.cells), np.nan)
        out[mesh.whole_cells] = values
        return out

    def on_electric(T):
        return meshes.interpolate("heat", "electric", T) if across else T

    base = study_runs._sources(hmesh, heat_inputs, None)
    problem, _ = study_runs._heat_problem(hmesh, heat_inputs, base)
    values, ev, joule_fixed, electric_step, last, look = {}, None, None, None, {}, None
    if "electric" in inputs:
        look = cad_contact_area.Look(emesh, heat_inputs)
    if "electric" in inputs:
        if study_runs.coupled_joule(heat_inputs):
            from simcase import TemperatureTable, element_values, solve_electric3d
            e = heat_inputs["electric"]
            laws = study_runs.laws_of(e["sigma"])
            _, electrodes = study_runs._electrode_faces(emesh, e)
            galerkin, potentials = study_runs._electrodes(emesh, electrodes, e["potentials"])

            electric_cache = {}                       # the conducting sub-mesh, kept for the whole run

            def electric_step(T):
                sigma = element_values(galerkin, laws, on_electric(T))
                # the regions that conduct (a table: any positive value), the conductivity given per tetrahedron
                plain = {r: (None if v is None else (float(v) if not isinstance(v, TemperatureTable) else 1.0))
                         for r, v in laws.items()}
                solved, version = solve_electric3d(galerkin, potentials, plain, element_conductivity=sigma,
                                                  cache=electric_cache)
                joule = np.asarray(solved.joule_power_density, dtype=float)
                if across:
                    joule = meshes.project("electric", "heat", "joule_w_m3", joule)
                last.update(electric=solved, sigma=sigma, version=version, joule=joule)
                return joule, sigma, lambda T_star: element_values(galerkin, laws, on_electric(T_star))
        else:
            try:
                solved, version, ev = study_runs.solve_electric(emesh, heat_inputs)
            except ValueError as exc:
                return dict(ok=False, code="CAD_ELECTRIC", refused=f"The electric solve failed: {exc}",
                            params=dict(reason="balance", error_rel=getattr(exc, "balance_error", None)))
            last.update(electric=solved)
            look.see(heat_inputs["electric"]["sigma"], solved)
            joule_fixed = np.asarray(solved.joule_power_density, dtype=float)
            if across:
                try:
                    joule_fixed = meshes.project("electric", "heat", "joule_w_m3", joule_fixed)
                except cad_transfer.Refused as refused:
                    return refused.answer
            last.update(joule=joule_fixed)
    q = base if joule_fixed is None else base + joule_fixed
    times, saved = study_runs.times_of(hv)
    initial = np.full(len(hmesh.nodes), float(hv["initial_kelvin"]))
    for node, kelvin in problem["prescribed"].items():
        initial[node] = kelvin
    rho_c = np.array([inputs["capacity"][hmesh.bodies[r]] for r in hmesh.regions], dtype=float)
    step = {}

    def heat_step(previous, a, b, source, capacity):
        solved, version, level = solve_transient_heat3d(
            hmesh.galerkin, [a, b], previous, problem["prescribed"], problem["thermal_conductivity"], capacity,
            heat_source_density=source if source.any() else None, inward_heat_flux=problem["inward_heat_flux"],
            convection=problem["convection"])
        step.update(version=version, level=level)
        return np.asarray(solved.temperature, dtype=float)[-1]

    elastic_version = {}

    def elastic(T):
        solution, version, element = el.solve(on_structure(T))
        elastic_version["v"] = version
        return solution, on_heat(np.trace(np.asarray(solution.strain, dtype=float), axis1=1, axis2=2))

    def moduli(T):
        young, poisson, alpha, _ = hel.values(on_structure(T) if listed else T)
        return on_heat(alpha), on_heat(young * alpha / (1.0 - 2.0 * poisson))

    thermo_heat = None
    if apart:
        def thermo_heat(T, trace_k, trace_prev, dt):
            # the structure's thermoelastic heat at its own beta and strain, moved onto the heat mesh
            young, poisson, alpha, _ = el.values(on_structure(T))
            beta = young * alpha / (1.0 - 2.0 * poisson)
            density = -t0 * np.nan_to_num(beta) * np.nan_to_num(trace_k - trace_prev) / dt
            return meshes.project("structure", "heat", "thermoelastic_w_m3", density)

    levels = []

    def interval_done(k):
        if "level" in step:                    # the per-iterate path; heat_run gives the levels at its end
            levels.extend(np.atleast_1d(step.pop("level")))
        if electric_step is not None:
            look.see(last["sigma"], last["electric"])
        report("heat", k)

    def heat_run(grid, initial_temperature, capacity, interval_iteration):
        # no table of E or alpha: the capacity is fixed, so one heat solve's factorization serves every iterate
        from simcase import solve_transient_heat3d
        _, version, level = solve_transient_heat3d(
            hmesh.galerkin, grid, initial_temperature, problem["prescribed"], problem["thermal_conductivity"], capacity,
            inward_heat_flux=problem["inward_heat_flux"], convection=problem["convection"],
            interval_iteration=interval_iteration)
        step.update(version=version)
        levels.extend(np.atleast_1d(level))

    c = study_runs.coupling_of(inputs["study"])
    try:
        T, structures, thermo, capacities, joules, history = solve_transient_thermoelastic3d_coupled(
            hmesh.galerkin, times, initial, heat_step=heat_step, elastic=elastic, moduli=moduli, rho_c=rho_c,
            reference_kelvin=t0, base_source=q, electric=electric_step, tolerance_k=c["tolerance_k"],
            iterations=c["iterations"], relaxation=c["relaxation"], report=interval_done,
            heat_run=None if el.tabled else heat_run, phase=lambda name: report(name, timing_only=True),
            keep=set(saved) | {len(times) - 1}, thermo_heat=thermo_heat)
    except cad_transfer.Refused as refused:
        return refused.answer
    except TableRangeError as exc:
        prop = getattr(exc, "property", None) or "electrical_conductivity"
        materials = s["materials"]
        return study_runs.range_refusal(exc, materials, prop)
    except CapacityError as exc:
        body = hmesh.bodies[int(hmesh.regions[exc.element])]
        params = dict(reason="capacity", body=body, material=s["materials"][body], property="specific_heat",
                      capacity_j_m3_k=float(exc.capacity_j_m3_k))
        if any(study_runs.is_table(s["bodies"][body][k]) for k in ("E", "alpha")):
            params["kelvin"] = float(exc.kelvin)
        return dict(ok=False, code="CAD_MATERIAL_PROPERTY", params=params,
                    refused=f"Body {body}: the heat capacity at constant strain is not positive "
                            f"({float(exc.capacity_j_m3_k):g} J/(m3 K)).")
    except CouplingError as exc:
        exc.with_conductivity = electric_step is not None
        return study_runs.coupling_refusal(exc)
    except ValueError as exc:
        if getattr(exc, "bodies", None) is not None or hasattr(exc, "balance_error") and not hasattr(exc, "interval"):
            return _elastic_refusal(exc)
        return study_runs.heat_refusal(exc)
    capacity = {b: inputs["capacity"][b] for b in hmesh.bodies}
    if electric_step is not None:
        _, _, ev = study_runs.solve_electric(emesh, heat_inputs, element_sigma=last["sigma"],
                                             solved=(last["electric"], last["version"]))
    hv_values = study_runs._transient_values(hmesh, heat_inputs, times, T, q, capacity, np.array(levels),
                                             joule=joules, thermo=thermo, element_capacity=capacities)
    if ev is not None:
        values["electric"] = ev
    values["heat"] = hv_values
    values["coupling"] = history
    end = len(times) - 1
    report("structure")
    try:
        on = {i: on_structure(T[i]) for i in sorted(set(saved) | {end})}
    except cad_transfer.Refused as refused:
        return refused.answer
    element = el.values(on[end]) if el.tabled else None
    structure, _, vm_end, _ = _structure_values(mesh, inputs, el, structures[end], on[end], element, float(times[end]))
    structure.update(_thermal_strain(el, on[end], element))
    values["structure"] = structure
    maps = []
    for i in saved:
        e = el.values(on[i]) if el.tabled else None
        _, u, vm, principal = _structure_values(mesh, inputs, el, structures[i], on[i], e, float(times[i]))
        maps.append((u, vm, principal))
    out = study_runs._field_and_surface(mesh, heat_inputs, None, [on[i] for i in saved], saved, by_body=True)
    _maps(mesh, inputs, out, maps)
    result = dict(result="cad-structural-v3", solver_version=step["version"], values=values, field=out["field"],
                  surface=out["surface"])
    _with_flat_maxima(result, mesh, vm_end)
    with_held_edge_maxima(result, mesh, inputs["structure"]["supports"], _largest(mesh, vm_end))
    if look is not None:
        cad_contact_area.noted(result, look.note())
    if meshes is not None:
        # each other mesh keeps its geometry and its parts' fields; the heat mesh keeps the heat it received
        # (cad_document_v15.md section 10), the structure's (the top-level field) the interpolated temperature
        others = {}
        if apart:
            entry = study_runs._field_and_surface(hmesh, heat_inputs, None, [T[i] for i in saved], saved)
            entry["field"]["thermoelastic_w_m3"] = cad_replay._packed(thermo[-1], "<f8")
            others[str(meshes.index("heat"))] = entry
        heat_field = result["field"] if not apart else others[str(meshes.index("heat"))]["field"]
        if across:
            heat_field["joule_w_m3"] = cad_replay._packed(last["joule"], "<f8")
            if emesh is not mesh:
                others[str(meshes.index("electric"))] = study_runs._field_and_surface(emesh, inputs, last["electric"],
                                                                                     None, None)
        result.update(meshes=others, transfers=meshes.transfers(True))
    return result
