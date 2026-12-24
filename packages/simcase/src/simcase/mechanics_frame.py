# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.frame3d``, ``mechanics.frame_modes3d`` and ``mechanics.frame_buckling3d``: 3D frames of straight
members written as a format 0.3 document, solved by ``galerkin.frame3d``.

The geometry is a ``geometry.frame`` block: named nodes (bare numbers in the block's ``length_unit``), named
cross-sections and named members (start and end node, section, material, orientation, end releases, kind). Each
member may be split into ``subdivision_count`` equal galerkin members; interior nodes are named ``<member>#k``.
Supports, prescribed values and loads are on the physics entry. Materials are local records or ``physmat:`` names
(E, ν or G, ρ, α). See ``docs/packages/simcase/frame3d.md``.
"""

from __future__ import annotations


import difflib
import re
import time
import warnings

import numpy as np

from . import prestress_notes
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .slots import FRAME_SECTION_KEYS, FRAME_TYPES

STATIC, MODES, BUCKLING = FRAME_TYPES
TYPES = (STATIC, MODES, BUCKLING)
KIND_NAME = "frame3d"
RESULT_FORMATS = {STATIC: "mechanics.frame3d-result-v1", MODES: "mechanics.frame_modes3d-result-v1",
                  BUCKLING: "mechanics.frame_buckling3d-result-v1"}
FIELD_LAYOUT = "frame3d-member-v1"
ENGINES = {STATIC: "solve_frame_3d", MODES: "solve_frame_modes_3d", BUCKLING: "solve_frame_buckling_3d"}
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
BLOCK = "geometry.frame"
#: the most galerkin members one document builds
MAX_ELEMENTS = 200_000
#: node-on-member check: distance and end margin as fractions of the member's length; skipped above this many pairs
ON_MEMBER_TOLERANCE = 1e-9
#: and, for a node whose coordinates were rounded: a distance as a fraction of the cross-section's smallest dimension
ON_MEMBER_SECTION = 0.1
#: a load position within this fraction of a member's length of a split point is on it (rounding of j L / parts)
SPLIT_TOLERANCE = 1e-12
ON_MEMBER_PAIRS = 10_000_000
MATERIAL_KEYS = ["youngs_modulus", "poisson_ratio", "shear_modulus", "mass_density", "linear_expansion_coefficient"]
LOAD_KEYS = ("prescribed", "nodal_loads", "member_loads", "gravitational_acceleration")
ENTRY_KEYS = {
    STATIC: frozenset({"type", "accept", "held", "springs", *LOAD_KEYS, "station_count"}),
    MODES: frozenset({"type", "accept", "held", "springs", "mode_count"}),
    BUCKLING: frozenset({"type", "accept", "held", "springs", *LOAD_KEYS, "mode_count", "torsional_buckling"})}
#: the static state has moments whose geometric terms, left out of the buckling solve, could change the load factor
BENDING_BUCKLING = "W-BENDING-BUCKLING"
#: the keys of the three kinds of member load
POINT_KEYS = frozenset({"member", "distance", "force", "moment", "axes"})
SEGMENT_KEYS = frozenset({"member", "from", "to", "line_force_density", "line_force_density_end", "axes"})


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _unknown(kind, name, known, path):
    close = difflib.get_close_matches(str(name), list(known), n=3)
    hint = f"; did you mean {' or '.join(close)}?" if close else ""
    _refuse(f"{path}: {name!r} is not a {kind} of this frame{hint}", path, "E-SELECTION-UNKNOWN")


# ----------------------------------------------------------------------------- slots

def _slots(kind):
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS",), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **extra}

    def leaf(key, slot_kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": slot_kind, **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [leaf("type", "enum", values=[kind], required=True),
           obj("held"), lst("held.*"), leaf("held.*[]", "enum", values=[*COMPONENTS, "clamped", "pinned"]),
           obj("springs"), obj("springs.*")]
    out += [q(f"springs.*.{c}", "translational_spring_stiffness") for c in COMPONENTS[:3]]
    out += [q(f"springs.*.{c}", "rotational_spring_stiffness") for c in COMPONENTS[3:]]
    if kind == MODES:
        why = f"{MODES} finds natural frequencies and takes no loads; loads belong to {STATIC} and {BUCKLING}"
        out += [refused(k, why) for k in LOAD_KEYS]
        out += [refused("station_count", f"{MODES} reports mode shapes at the nodes; station_count belongs to "
                                         f"{STATIC} and {BUCKLING}"),
                refused("torsional_buckling", f"torsional_buckling belongs to {BUCKLING}")]
    else:
        out += [obj("prescribed"), obj("prescribed.*")]
        out += [q(f"prescribed.*.{c}", "displacement") for c in COMPONENTS[:3]]
        out += [q(f"prescribed.*.{c}", "rotation") for c in COMPONENTS[3:]]
        out += [lst("nodal_loads"), obj("nodal_loads[]"), leaf("nodal_loads[].node", "id", required=True),
                q("nodal_loads[].force", "force", ("SL", "TA")),
                q("nodal_loads[].moment", "applied_moment", ("SL", "TA")),
                lst("member_loads"), obj("member_loads[]"), leaf("member_loads[].member", "id", required=True),
                q("member_loads[].line_force_density", "line_force_density", ("SL", "TA")),
                leaf("member_loads[].axes", "enum", values=["global", "local"], default="global",
                     default_reason="structural default: a member load in global axes"),
                q("member_loads[].line_force_density_end", "line_force_density", ("SL", "TA")),
                q("member_loads[].from", "length"), q("member_loads[].to", "length"),
                q("member_loads[].distance", "length"),
                q("member_loads[].force", "force", ("SL", "TA")),
                q("member_loads[].moment", "applied_moment", ("SL", "TA")),
                q("member_loads[].temperature_change", "temperature_change"),
                q("member_loads[].temperature_gradient", "temperature_gradient", ("SL", "TA")),
                q("gravitational_acceleration", "gravitational_acceleration", ("SL", "TA"))]
    if kind == STATIC:
        out.append(q("station_count", "station_count", ("BC",), default=11,
                     default_reason="count default: galerkin.frame3d's stations"))
    if kind == BUCKLING:
        out.append(refused("station_count", f"{BUCKLING} reports buckling shapes at the nodes; station_count "
                                            f"belongs to {STATIC}"))
    if kind == STATIC:
        out += [refused("mode_count", f"{STATIC} is static; mode_count belongs to {MODES} and {BUCKLING}"),
                refused("torsional_buckling", f"torsional_buckling belongs to {BUCKLING}")]
    else:
        out.append(q("mode_count", "mode_count", ("BC",), required=True))
    if kind == BUCKLING:
        out.append(leaf("torsional_buckling", "bool", default=True,
                        default_reason="structural default: the axial-force torsion term is included"))
    return out


def all_slots():
    """The physics slots of the three types and the document entries they share (``simcase.slots``), data only."""
    out = _slots(STATIC) + _slots(MODES) + _slots(BUCKLING)
    out += [{"pattern": "materials.*", "kind": "override", "library": "any",
             "library_properties": ["youngs_modulus", "poisson_ratio", "mass_density", "linear_expansion_coefficient"],
             "reads": {t: list(MATERIAL_KEYS) for t in TYPES}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of frame documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of frame documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of frame documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one solve"}]
    return tuple(out)


# ----------------------------------------------------------------------------- reading

def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}", p["type"]


def _block(doc):
    return doc.si["geometry"]["frame"]


class FrameModel:
    """The galerkin inputs of a validated document: ``nodes`` (N, 3) m (document nodes in order, then interior
    nodes), ``members`` (galerkin ``Member``), and the names: ``node_names``, ``member_names`` (document),
    ``element_member`` (document member index of each galerkin member), ``element_part`` ((k, n): part k of n)."""

    def __init__(self, nodes, members, node_names, member_names, element_member, element_part, doc_nodes):
        self.nodes = nodes
        self.members = members
        self.node_names = node_names
        self.member_names = member_names
        self.element_member = element_member
        self.element_part = element_part
        self.doc_nodes = doc_nodes
        self.node_index = {n: i for i, n in enumerate(node_names)}
        self.elements_of = {m: [] for m in member_names}      # one pass: galerkin members in order, per member
        for i, j in enumerate(element_member):
            self.elements_of[member_names[j]].append(i)

    def element_words(self, i):
        name = self.member_names[self.element_member[i]]
        k, n = self.element_part[i]
        return name if n == 1 else f"{name}, part {k} of {n}"

    def node_words(self, a):
        return self.node_names[a]

    def node_path(self, a):
        name = self.node_names[a]
        if a < self.doc_nodes:
            return f"{BLOCK}.nodes.{name}"
        return f"{BLOCK}.members.{name.split('#')[0]}"


def _material(doc, mname):
    return doc.si["materials"].get(mname, {})


def _sections(doc, model_members, block):
    """One galerkin Section per (section, Poisson ratio) pair, in member order."""
    from galerkin import frame3d as gf
    cache, out = {}, []
    for mname, member in model_members:
        sname = member["section"]
        rec = block["sections"][sname]
        shape = rec["shape"]
        path = f"{BLOCK}.sections.{sname}"
        nu = None
        if shape != "general":
            m = _material(doc, member["material"])
            if "poisson_ratio" not in m:
                _refuse(f"a {shape} section computes its shear correction factor from poisson_ratio; material "
                        f"{member['material']} of member {mname} gives none", f"{BLOCK}.members.{mname}.material",
                        "E-PROPERTY-MISSING")
            nu = float(m["poisson_ratio"])
        key = (sname, nu)
        if key not in cache:
            try:
                if shape == "rectangle":
                    cache[key] = gf.rectangle_section(width=rec["width"], height=rec["height"], poisson_ratio=nu)
                elif shape == "circle":
                    cache[key] = gf.circle_section(radius=rec["radius"], poisson_ratio=nu)
                elif shape == "tube":
                    cache[key] = gf.tube_section(tube_outer_radius=rec["tube_outer_radius"],
                                                 tube_inner_radius=rec["tube_inner_radius"], poisson_ratio=nu)
                elif shape == "i":
                    cache[key] = gf.i_section(height=rec["height"], flange_width=rec["flange_width"],
                                              flange_thickness=rec["flange_thickness"],
                                              web_thickness=rec["web_thickness"], poisson_ratio=nu)
                else:
                    kw = {k: rec[k] for k in ("cross_section_area", "torsion_constant")}
                    kw["second_moment_of_area"] = tuple(rec["second_moment_of_area"])
                    kw["shear_correction_factor"] = tuple(rec["shear_correction_factor"])
                    if "section_points" in rec:
                        kw["section_points"] = [tuple(pt) for pt in rec["section_points"]]
                    cache[key] = gf.general_section(**kw)
            except (TypeError, ValueError) as exc:
                _refuse(f"{path}: galerkin cannot use this section: {exc}", path, "E-DOMAIN")
        out.append(cache[key])
    return out


def _counts(block, mname, member):
    n = member.get("subdivision_count", block.get("subdivision_count", 1))
    if int(n) < 1:
        where = (f"{BLOCK}.members.{mname}.subdivision_count" if "subdivision_count" in member
                 else f"{BLOCK}.subdivision_count")
        _refuse("a member is split into at least one part", where, "E-DOMAIN")
    return int(n)


def build_model(doc, parts=None) -> FrameModel:
    """The galerkin nodes and members of a validated document (no solve); ``parts``, a function of a beam's own
    subdivision count, gives another one."""
    from galerkin.frame3d import Member
    block = _block(doc)
    node_names = list(block["nodes"])
    coords = [np.asarray(block["nodes"][n], dtype=float) for n in node_names]
    doc_nodes = len(node_names)
    index = {n: i for i, n in enumerate(node_names)}
    items = list(block["members"].items())
    sections = _sections(doc, items, block)
    members, element_member, element_part = [], [], []
    for j, ((mname, rec), section) in enumerate(zip(items, sections)):
        n = _counts(block, mname, rec)
        if parts is not None and rec.get("kind", "beam") == "beam":
            n = parts(n)
        xs, xe = coords[index[rec["start"]]], coords[index[rec["end"]]]
        chain = [index[rec["start"]]]
        for k in range(1, n):
            node_names.append(f"{mname}#{k}")
            coords.append(xs + (xe - xs) * (k / n))
            chain.append(len(coords) - 1)
        chain.append(index[rec["end"]])
        m = _material(doc, rec["material"])
        kind = rec.get("kind", "beam")
        e = float(m["youngs_modulus"])
        g = None
        if kind == "beam":
            g = float(m["shear_modulus"]) if "shear_modulus" in m else e / (2.0 * (1.0 + float(m["poisson_ratio"])))
        released = rec.get("released") or {}
        for k in range(n):
            rel = []
            if k == 0:
                rel += [(c, "start") for c in released.get("start", ())]
            if k == n - 1:
                rel += [(c, "end") for c in released.get("end", ())]
            kw = dict(section=section, youngs_modulus=e, shear_modulus=g, kind=kind, released=tuple(rel))
            if "mass_density" in m:
                kw["mass_density"] = float(m["mass_density"])
            if "linear_expansion_coefficient" in m:
                kw["linear_expansion_coefficient"] = float(m["linear_expansion_coefficient"])
            if "orientation" in rec:
                kw["orientation"] = tuple(float(v) for v in rec["orientation"])
            members.append(Member(chain[k], chain[k + 1], **kw))
            element_member.append(j)
            element_part.append((k + 1, n))
    return FrameModel(np.array(coords), members, node_names, [m for m, _ in items], element_member, element_part,
                      doc_nodes)


def _held(p, model):
    out = {}
    for node, comps in (p.get("held") or {}).items():
        comps = list(comps)
        out[model.node_index[node]] = comps[0] if comps in (["clamped"], ["pinned"]) else tuple(comps)
    return out


def solver_inputs(doc, model):
    """``(engine function name, keyword arguments)`` of the galerkin call for a validated document and its model."""
    from galerkin.frame3d import member_axes
    name, p, path, kind = _entry(doc)
    kw = {"held": _held(p, model)}
    if p.get("springs"):
        kw["springs"] = {model.node_index[node]: {c: float(v) for c, v in comps.items()}
                         for node, comps in p["springs"].items()}
    if kind == MODES:
        kw["mode_count"] = int(p["mode_count"])
        return ENGINES[kind], kw
    if p.get("prescribed"):
        kw["prescribed"] = {model.node_index[node]: {c: float(v) for c, v in comps.items()}
                            for node, comps in p["prescribed"].items()}
    force, moment = {}, {}
    for load in p.get("nodal_loads") or []:
        a = model.node_index[load["node"]]
        if "force" in load:
            force[a] = np.asarray(load["force"], dtype=float)
        if "moment" in load:
            moment[a] = np.asarray(load["moment"], dtype=float)
    count = len(model.members)
    q = np.zeros((count, 3))
    loaded = np.zeros(count, bool)
    axes = None
    d_t, grad = {}, {}
    points, couples, segments = {}, {}, {}
    block = _block(doc)

    def to_global(i, value, load):
        nonlocal axes
        value = np.asarray(value, dtype=float)
        if load.get("axes", "global") == "local":
            if axes is None:
                axes = member_axes(model.nodes, model.members)
            value = axes[i].T @ value
        return value

    for load in p.get("member_loads") or []:
        parts = model.elements_of[load["member"]]
        total = _doc_length(block, load["member"])
        part = total / len(parts)
        tol = SPLIT_TOLERANCE * total
        own = [float(np.linalg.norm(model.nodes[model.members[i].end] - model.nodes[model.members[i].start]))
               for i in parts]                   # each part's length as the engine computes it
        if "distance" in load:                   # a point load: inside a part, or on an interior node
            nearest = int(round(load["distance"] / part))
            on_node = 0 < nearest < len(parts) and abs(load["distance"] - nearest * part) <= tol
            k = nearest if on_node else min(int(load["distance"] // part), len(parts) - 1)
            a = load["distance"] - k * part
            i = parts[k]
            for key, inside, nodal in (("force", points, force), ("moment", couples, moment)):
                if key not in load:
                    continue
                value = to_global(i, load[key], load)
                if on_node:
                    node = model.members[i].start
                    nodal[node] = nodal.get(node, np.zeros(3)) + value
                else:
                    inside.setdefault(i, []).append((a, value))
            continue
        if "from" in load or "line_force_density_end" in load:   # a linear load on [from, to] (or the member)
            f0, f1 = (load["from"], load["to"]) if "from" in load else (0.0, total)
            qa = np.asarray(load["line_force_density"], dtype=float)
            qb = np.asarray(load.get("line_force_density_end", load["line_force_density"]), dtype=float)
            for k, i in enumerate(parts):
                lo, hi = max(f0, k * part), min(f1, (k + 1) * part)
                if not hi - lo > tol:                # no overlap, or a sliver left by rounding at a split point
                    continue
                at = [qa + (qb - qa) * ((x - f0) / (f1 - f0)) for x in (lo, hi)]
                a, b = lo - k * part, hi - k * part
                a = 0.0 if a <= tol else a           # ends within the tolerance of the part's ends snap to them
                b = own[k] if b >= part - tol else min(b, own[k])
                segments.setdefault(i, []).append((a, b, to_global(i, at[0], load), to_global(i, at[1], load)))
            continue
        for i in parts:
            if "line_force_density" in load:
                value = np.asarray(load["line_force_density"], dtype=float)
                if load.get("axes", "global") == "local":
                    if axes is None:
                        axes = member_axes(model.nodes, model.members)
                    value = axes[i].T @ value
                q[i] = q[i] + value
                loaded[i] = True
            if "temperature_change" in load:
                d_t[i] = float(load["temperature_change"])
            if "temperature_gradient" in load:
                grad[i] = tuple(float(v) for v in load["temperature_gradient"])
    if "gravitational_acceleration" in p:
        g = np.asarray(p["gravitational_acceleration"], dtype=float)
        lengths = np.linalg.norm(model.nodes[[m.end for m in model.members]]
                                 - model.nodes[[m.start for m in model.members]], axis=1)
        for i, member in enumerate(model.members):
            w = member.mass_density * member.section.cross_section_area * g
            if member.kind == "truss":           # a truss bar takes no transverse line force: half to each end
                for a in (member.start, member.end):
                    force[a] = force.get(a, np.zeros(3)) + w * lengths[i] / 2.0
            else:
                q[i] = q[i] + w
                loaded[i] = True
    if force:
        kw["force"] = force
    if moment:
        kw["moment"] = moment
    if loaded.any():
        kw["line_force_density"] = {i: q[i] for i in np.flatnonzero(loaded).tolist()}
    if segments:
        kw["line_loads"] = segments
    if points:
        kw["point_forces"] = points
    if couples:
        kw["point_moments"] = couples
    if d_t:
        kw["temperature_change"] = d_t
    if grad:
        kw["temperature_gradient"] = grad
    if kind == STATIC:
        kw["stations"] = int(p.get("station_count", 11))
    if kind == BUCKLING:
        kw["mode_count"] = int(p["mode_count"])
        kw["torsional_buckling"] = bool(p.get("torsional_buckling", True))
    return ENGINES[kind], kw


# ----------------------------------------------------------------------------- validation

def _check_names(doc, block, path_of):
    nodes = block["nodes"]
    for name, xyz in nodes.items():
        if "#" in name:
            _refuse("node names may not contain '#' (interior nodes of a subdivided member are named <member>#k)",
                    f"{BLOCK}.nodes.{name}", "E-VALUE-FORM")
        if len(xyz) != 3:
            _refuse("give the position [x, y, z] in the block's length_unit", f"{BLOCK}.nodes.{name}")
    if len(nodes) < 2:
        _refuse("a frame needs at least two nodes", f"{BLOCK}.nodes", "E-DOMAIN")
    seen = {}
    for name in nodes:
        key = tuple(doc.pm(f"{BLOCK}.nodes.{name}[{k}]") for k in range(3))
        if key in seen:
            _refuse(f"nodes {seen[key]} and {name} are at the same position; give one node", f"{BLOCK}.nodes.{name}",
                    "E-DOMAIN")
        seen[key] = name
    for sname, rec in block["sections"].items():
        shape = rec["shape"]
        wanted = FRAME_SECTION_KEYS[shape]
        where = f"{BLOCK}.sections.{sname}"
        for key in rec:
            if key != "shape" and key not in wanted:
                owner = [s for s, keys in FRAME_SECTION_KEYS.items() if key in keys]
                _refuse(f"a {shape} section does not take {key}" + (f" (a {' or '.join(owner)} section does)"
                                                                    if owner else ""), f"{where}.{key}",
                        "E-KEY-UNKNOWN")
        for key in wanted:
            if key not in rec and key != "section_points":
                _refuse(f"a {shape} section needs {key}", f"{where}.{key}", "E-KEY-MISSING")
        for key in ("second_moment_of_area", "shear_correction_factor"):
            if key in rec and len(rec[key]) != 2:
                _refuse(f"give two values ({'Iy, Iz' if key[0] == 's' and key[1] == 'e' else 'κy, κz'})",
                        f"{where}.{key}")
        for k, pt in enumerate(rec.get("section_points") or []):
            if len(pt) != 2:
                _refuse("give a section point as [y, z]", f"{where}.section_points[{k}]")
    used = set()
    for mname, rec in block["members"].items():
        where = f"{BLOCK}.members.{mname}"
        if "#" in mname:
            _refuse("member names may not contain '#'", where, "E-VALUE-FORM")
        for end in ("start", "end"):
            if rec[end] not in nodes:
                _unknown("node", rec[end], nodes, f"{where}.{end}")
        if rec["start"] == rec["end"]:
            _refuse("a member joins two different nodes", f"{where}.end", "E-DOMAIN")
        used.update((rec["start"], rec["end"]))
        if rec["section"] not in block["sections"]:
            _unknown("section", rec["section"], block["sections"], f"{where}.section")
        kind = rec.get("kind", "beam")
        if "orientation" in rec:
            if kind == "truss":
                _refuse("a truss bar has no bending axes; remove orientation", f"{where}.orientation")
            if len(rec["orientation"]) != 3:
                _refuse("give the orientation [x, y, z]", f"{where}.orientation")
        for end, comps in (rec.get("released") or {}).items():
            if len(set(comps)) != len(comps):
                _refuse("give each released component once", f"{where}.released.{end}")
    unused = [n for n in nodes if n not in used]
    if unused:
        _refuse(f"node {unused[0]} belongs to no member", f"{BLOCK}.nodes.{unused[0]}")


def _table(value):
    return value if isinstance(value, dict) else {}


def library_context(tree) -> tuple[tuple[bool, frozenset], ...]:
    """What ``library_needs`` reads of the raw tree, once per tree: per physics entry in order, whether it needs a
    mass density (a modes entry or gravity) and the members a thermal member load names. A load's ``member`` that
    is neither text nor missing can equal no member name, so it is left out."""
    out = []
    for p in map(_table, _table(tree.get("physics")).values()):
        mass = p.get("type") == MODES or "gravitational_acceleration" in p
        loads = p.get("member_loads")
        thermal = set()
        for load in map(_table, loads if isinstance(loads, list) else ()):
            if "temperature_change" in load or "temperature_gradient" in load:
                member = load.get("member")
                if member is None or isinstance(member, str):
                    thermal.add(member)
        out.append((mass, frozenset(thermal)))
    return tuple(out)


def library_needs(tree, path, context=None) -> tuple[str, ...]:
    """What ``_check_materials`` needs of the material at ``path`` (``geometry.frame.members.<m>.material``), read
    from the raw tree: the reader asks before the document is known to be valid. ``context`` is
    ``library_context(tree)``; the reader passes it in so that the loads are read once, not once per member."""
    if context is None:
        context = library_context(tree)
    member = path[-2] if len(path) > 1 else None
    record = _table(_table(_table(_table(tree.get("geometry")).get("frame")).get("members")).get(member))
    needs = ["youngs_modulus"]
    if record.get("kind", "beam") == "beam":
        needs.append("poisson_ratio")            # the library gives no shear modulus
    for mass, thermal in context:
        if mass:
            needs.append("mass_density")
        if member in thermal:
            needs.append("linear_expansion_coefficient")
    return tuple(needs)


def _check_materials(doc, block, kind, p, path):
    gravity = "gravitational_acceleration" in p
    thermal = {load["member"] for load in p.get("member_loads") or []
               if "temperature_change" in load or "temperature_gradient" in load}
    for mname, rec in block["members"].items():
        where = f"{BLOCK}.members.{mname}.material"
        m = _material(doc, rec["material"])
        beam = rec.get("kind", "beam") == "beam"
        need = ["youngs_modulus"]
        if kind == MODES or gravity:
            need.append("mass_density")
        if mname in thermal:
            need.append("linear_expansion_coefficient")
        for key in need:
            if key not in m:
                why = {"youngs_modulus": "every member", "mass_density": "natural frequencies" if kind == MODES
                       else "gravitational_acceleration", "linear_expansion_coefficient": "a temperature load"}[key]
                _refuse(f"material {rec['material']} of member {mname} gives no {key}, which {why} needs",
                        where, "E-PROPERTY-MISSING")
        if beam and "shear_modulus" not in m and "poisson_ratio" not in m:
            _refuse(f"material {rec['material']} of beam {mname} gives neither shear_modulus nor poisson_ratio",
                    where, "E-PROPERTY-MISSING")
        for key in MATERIAL_KEYS:
            if key in m and (isinstance(m[key], (dict, list, bool)) or not isinstance(m[key], (int, float))):
                _refuse(f"material {rec['material']} gives {key} as a model or table; a frame member takes one "
                        "constant value", where, "E-CONTRACT")
        for key in ("youngs_modulus", "shear_modulus", "mass_density"):
            if key in m and not float(m[key]) > 0:
                _refuse(f"{key} of material {rec['material']} must be positive", where, "E-DOMAIN")


def _check_entry(doc, block, kind, p, path):
    nodes, members = block["nodes"], block["members"]
    for node, comps in (p.get("held") or {}).items():
        if node not in nodes:
            _unknown("node", node, nodes, f"{path}.held.{node}")
        comps = list(comps)
        if not comps or (({"clamped", "pinned"} & set(comps)) and len(comps) > 1) or len(set(comps)) != len(comps):
            _refuse('give ["clamped"], ["pinned"] or distinct components of ux, uy, uz, rx, ry, rz',
                    f"{path}.held.{node}")
    for node, comps in (p.get("prescribed") or {}).items():
        if node not in nodes:
            _unknown("node", node, nodes, f"{path}.prescribed.{node}")
    seen = set()
    for i, load in enumerate(p.get("nodal_loads") or []):
        where = f"{path}.nodal_loads[{i}]"
        if load["node"] not in nodes:
            _unknown("node", load["node"], nodes, f"{where}.node")
        if load["node"] in seen:
            _refuse(f"node {load['node']} is loaded twice; give the sum in one entry", f"{where}.node")
        seen.add(load["node"])
        if "force" not in load and "moment" not in load:
            _refuse("a nodal load gives force, moment or both", where, "E-KEY-MISSING")
        for key in ("force", "moment"):
            if key in load and len(load[key]) != 3:
                _refuse("give [x, y, z] in global axes", f"{where}.{key}")
    temperatures = {}
    raw_loads = doc.data["physics"][path.split(".", 1)[1]].get("member_loads") or []
    for i, load in enumerate(p.get("member_loads") or []):
        where = f"{path}.member_loads[{i}]"
        if load["member"] not in members:
            _unknown("member", load["member"], members, f"{where}.member")
        length = _doc_length(block, load["member"])
        authored = set(raw_loads[i]) if i < len(raw_loads) else set(load)
        if "distance" in load:                                   # a point load inside the member
            extra = sorted(authored - POINT_KEYS)
            if extra:
                _refuse(f"a point load (distance) takes force, moment and axes; {extra[0]} belongs to a line or "
                        "temperature load", f"{where}.{extra[0]}", "E-KEY-UNKNOWN")
            if "force" not in load and "moment" not in load:
                _refuse("a point load gives force, moment or both", where, "E-KEY-MISSING")
            if not 0.0 < load["distance"] < length:
                _refuse(f"a point load lies strictly inside the member (0 < distance < {length:.9g} m); a load at an "
                        "end goes on the node (nodal_loads)", f"{where}.distance", "E-DOMAIN")
            for key in ("force", "moment"):
                if key in load and len(load[key]) != 3:
                    _refuse("give [x, y, z] in the load's axes", f"{where}.{key}")
            continue
        for key in ("force", "moment"):
            if key in load:
                _refuse(f"{key} inside a member is a point load: give its distance from the member's start",
                        f"{where}.distance", "E-KEY-MISSING")
        if "from" in load or "to" in load or "line_force_density_end" in load:
            extra = sorted(authored - SEGMENT_KEYS)
            if extra:
                _refuse(f"a line load on part of a member (from, to, line_force_density_end) takes no {extra[0]}; "
                        "give temperature loads in their own entry", f"{where}.{extra[0]}", "E-KEY-UNKNOWN")
            if "line_force_density" not in load:
                _refuse("give line_force_density (the value at from, or at the start)", where, "E-KEY-MISSING")
            if ("from" in load) != ("to" in load):
                missing = "to" if "from" in load else "from"
                _refuse("a segment gives both from and to", f"{where}.{missing}", "E-KEY-MISSING")
            if "from" in load and not 0.0 <= load["from"] < load["to"] <= length:
                _refuse(f"a segment needs 0 <= from < to <= {length:.9g} m (the member's length)", f"{where}.to",
                        "E-DOMAIN")
        if not {"line_force_density", "temperature_change", "temperature_gradient"} & set(load):
            _refuse("a member load gives line_force_density, temperature_change or temperature_gradient, or a "
                    "distance with force or moment", where, "E-KEY-MISSING")
        for key in ("line_force_density", "line_force_density_end"):
            if key in load and len(load[key]) != 3:
                _refuse("give [x, y, z] in the load's axes", f"{where}.{key}")
        if "temperature_gradient" in load and len(load["temperature_gradient"]) != 2:
            _refuse("give [dT/dy, dT/dz] across the section, in local axes", f"{where}.temperature_gradient")
        for key in ("temperature_change", "temperature_gradient"):
            if key in load:
                if (load["member"], key) in temperatures:
                    _refuse(f"member {load['member']} has two {key} loads; give one", f"{where}.{key}")
                temperatures[(load["member"], key)] = where
        if "axes" in authored and "line_force_density" not in load:
            _refuse("axes applies to a line_force_density, force or moment", f"{where}.axes")
    held = {n: set(c) for n, c in (p.get("held") or {}).items()}
    for node, comps in (p.get("springs") or {}).items():
        if node not in nodes:
            _unknown("node", node, nodes, f"{path}.springs.{node}")
        for comp, value in comps.items():
            spot = f"{path}.springs.{node}.{comp}"
            on = held.get(node, set())
            if comp in on or "clamped" in on or ("pinned" in on and comp in COMPONENTS[:3]):
                _refuse(f"{node} {comp} is held and has a spring; give one or the other", spot)
            if comp in (p.get("prescribed") or {}).get(node, {}):
                _refuse(f"{node} {comp} is prescribed and has a spring; give one or the other", spot)
    if "gravitational_acceleration" in p and len(p["gravitational_acceleration"]) != 3:
        _refuse("give [x, y, z] in global axes", f"{path}.gravitational_acceleration")
    if kind == BUCKLING and not any(p.get(k) for k in LOAD_KEYS):
        _refuse(f"{BUCKLING} buckles the frame under its loads; give nodal_loads, member_loads, "
                "gravitational_acceleration or prescribed", path, "E-KEY-MISSING")


def _doc_length(block, mname):
    rec = block["members"][mname]
    return float(np.linalg.norm(np.subtract(block["nodes"][rec["end"]], block["nodes"][rec["start"]], dtype=float)))


def _section_size(rec):
    """The smallest outer dimension (m) of a section record, or None when it gives none."""
    sizes = {"rectangle": ("width", "height"), "circle": ("radius",), "tube": ("tube_outer_radius",),
             "i": ("height", "flange_width")}.get(rec.get("shape"))
    if sizes is None:
        area = rec.get("cross_section_area")
        return None if area is None else float(area) ** 0.5
    return min(float(rec[k]) * (2.0 if k.endswith("radius") else 1.0) for k in sizes)


def _node_on_member(doc, block):
    """``W-NODE-ON-MEMBER`` for each document node that lies inside a document member it is not an end of
    (``I-NODE-ON-MEMBER`` when the check is skipped)."""
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    (entry,) = doc.data["physics"].values()
    reason = (entry.get("accept") or {}).get("W-NODE-ON-MEMBER")
    names = list(block["nodes"])
    x = np.array([block["nodes"][n] for n in names], dtype=float)
    members = list(block["members"].items())
    if len(names) * len(members) > ON_MEMBER_PAIRS:
        doc.diagnostics.append(Diagnostic("I-NODE-ON-MEMBER", f"{BLOCK}.nodes",
                                          f"the check for nodes lying on members they do not join was skipped "
                                          f"({len(names)} nodes x {len(members)} members)"))
        return
    index = {n: i for i, n in enumerate(names)}
    for mname, rec in members:
        a, b = index[rec["start"]], index[rec["end"]]
        d = x[b] - x[a]
        length2 = float(d @ d)
        t = (x - x[a]) @ d / length2
        dist = np.linalg.norm(x - x[a] - t[:, None] * d[None, :], axis=1)
        near = ON_MEMBER_TOLERANCE * np.sqrt(length2)
        size = _section_size(block["sections"][rec["section"]])
        if size is not None:
            near = max(near, min(ON_MEMBER_SECTION * size, 1e-3 * np.sqrt(length2)))
        hit = (t > ON_MEMBER_TOLERANCE) & (t < 1 - ON_MEMBER_TOLERANCE) & (dist <= near)
        hit[[a, b]] = False
        for k in np.flatnonzero(hit):
            found = Diagnostic("W-NODE-ON-MEMBER", f"{BLOCK}.nodes.{names[k]}",
                               f"node {names[k]} lies on member {mname} but is not one of its ends, so the member does "
                               "not connect to it and passes it no force; to join them, end the member at the node "
                               "and start another there")
            found = found if reason is None else acknowledge(found, reason)
            if not any(dd.code == found.code and dd.message == found.message for dd in doc.diagnostics):
                doc.diagnostics.append(found)


def validate_frame(doc) -> None:
    if doc.si is None:
        _refuse(f"the frame types read format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics",
                "E-FORMAT")
    doc.sole_physics()
    name, p, path, kind = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    extra = sorted(set(p) - ENTRY_KEYS[kind])
    if extra:
        _refuse(f"{kind} does not take {extra[0]}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if doc.data.get("mesh"):
        _refuse(f"mesh: a frame document meshes nothing; split members with {BLOCK}.subdivision_count (or a "
                "member's own subdivision_count)", "mesh", "E-CONTRACT")
    block = _block(doc)
    _check_names(doc, block, None)
    if kind in (MODES, BUCKLING) and "subdivision_count" not in block:
        _refuse(f"{kind} converges with the member subdivision: give {BLOCK}.subdivision_count (the examples use 32)",
                f"{BLOCK}.subdivision_count", "E-KEY-MISSING")
    total = sum(_counts(block, m, rec) for m, rec in block["members"].items())
    if total > MAX_ELEMENTS:
        _refuse(f"at most {MAX_ELEMENTS} galerkin members per document ({total} here)", f"{BLOCK}.subdivision_count",
                "E-DOMAIN")
    _check_entry(doc, block, kind, p, path)
    _check_materials(doc, block, kind, p, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")
    _node_on_member(doc, block)


# ----------------------------------------------------------------------------- the solve

_MEMBER = re.compile(r"\bmember (\d+)")
_NODE = re.compile(r"\bnode (\d+)")
_NODES = re.compile(r"\bnodes \[([0-9, ]+)\]")


def translate_refusal(message, model, fallback):
    """``(path, message)``: the engine's message with each galerkin member and node index followed by its document
    name, and the path of the member or node it begins with (else ``fallback``)."""
    head = message.lstrip()
    path = fallback
    m = _MEMBER.match(head)
    n = _NODE.match(head)
    if m and int(m.group(1)) < len(model.members):
        path = f"{BLOCK}.members.{model.member_names[model.element_member[int(m.group(1))]]}"
    elif n and int(n.group(1)) < len(model.node_names):
        path = model.node_path(int(n.group(1)))

    def member(match):
        i = int(match.group(1))
        return match.group(0) + (f" ({model.element_words(i)})" if i < len(model.members) else "")

    def node(match):
        a = int(match.group(1))
        return match.group(0) + (f" ({model.node_words(a)})" if a < len(model.node_names) else "")

    def nodes(match):
        ids = [int(v) for v in match.group(1).split(",") if v.strip()]
        return match.group(0) + " (" + ", ".join(model.node_words(a) for a in ids if a < len(model.node_names)) + ")"

    text = _NODES.sub(nodes, message)
    text = _MEMBER.sub(member, text)
    text = _NODE.sub(node, text)
    return path, text


def _refused_solve(exc, model, path, kind):
    """The engine's ValueError as the kind's refusal, at the member or node it names."""
    where, text = translate_refusal(str(exc), model, path)
    return DocumentError(f"{where}: the {kind} solve refused the document: {text}", path=where, code="E-CONTRACT")


def frame_member_axes(doc, model):
    """The local axes of each document member, (M, 3, 3) rows x', y', z' in ``model.member_names`` order. Axes galerkin
    refuses (an orientation along its member) raise the refusal a run would give, at the member's path."""
    import galerkin.frame3d as gf
    _name, _p, path, kind = _entry(doc)
    first = [model.members[model.elements_of[name][0]] for name in model.member_names]
    try:
        return gf.member_axes(model.nodes, first)
    except ValueError as exc:
        try:
            gf.member_axes(model.nodes, model.members)        # again over every galerkin member, for its index
        except ValueError as whole:
            exc = whole
        raise _refused_solve(exc, model, path, kind) from exc


def _engine(function):
    import galerkin.frame3d as gf
    return getattr(gf, function)


def run_frame(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path, kind = _entry(doc)
    t0 = time.perf_counter()
    model = build_model(doc)
    function, kw = solver_inputs(doc, model)
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solved = _engine(function)(model.nodes, model.members, **kw)
    except ValueError as exc:
        raise _refused_solve(exc, model, path, kind) from exc
    t_solve = time.perf_counter() - t0
    for w in caught:
        if w.category is _engine("FrameMomentWarning"):
            prestress_notes.warn(doc, name, "type", BENDING_BUCKLING, str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if kind == STATIC:
        from . import _small_strain
        _small_strain.note(doc, max(float(np.linalg.norm(np.asarray(turn), axis=-1).max(initial=0.0))
                                    for turn in (solved.rotation, solved.station_rotation)))
    from ._frame_checks import after_solve
    before, t0 = len(doc.diagnostics), time.perf_counter()
    after_solve(doc, model, solved, function, kw)
    t_checks = time.perf_counter() - t0
    result = FrameRunResult(doc, model, solved, function, kw, {"mesh": t_build, "solve": t_solve, "checks": t_checks})
    printed = [doc.summary(), result.headline()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        from .diagnostics import render_text
        print("\n".join(printed))
        if len(doc.diagnostics) > before:
            print(render_text(list(doc.diagnostics)[before:]))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

#: result array -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None),
    "member_connectivity": (None, "members", None),
    "member_of_element": (None, "members", None),
    "frame_transform": (None, "members", None),
    "displacement": ("displacement", "nodes", None),
    "rotation": ("rotation", "nodes", None),
    "position": ("position", "stations", None),
    "station_displacement": ("station_displacement", "stations", None),
    "station_rotation": ("station_rotation", "stations", None),
    "normal_force": ("normal_force", "stations", None),
    "shear_force": ("shear_force", "stations", ["y", "z"]),
    "torsional_moment": ("torsional_moment", "stations", None),
    "bending_moment": ("bending_moment", "stations", ["y", "z"]),
    "normal_stress": ("normal_stress", "section_points", None),
    "section_point_offsets": (None, "members", None),
    "reaction_force": ("reaction_force", "nodes", None),
    "reaction_moment": ("reaction_moment", "nodes", None),
    "applied_force": ("applied_force", "nodes", None),
    "applied_moment": ("applied_moment", "nodes", None),
    "spring_force": ("spring_force", "nodes", None),
    "spring_moment": ("spring_moment", "nodes", None),
    "frequency": ("frequency", "modes", None),
    "mode_displacement": ("mode_displacement", "modes", None),
    "mode_rotation": ("mode_rotation", "modes", None),
    "modal_mass": ("modal_mass", "modes", None),
    "torsion_energy_fraction": ("torsion_energy_fraction", "modes", None),
    "load_factor": ("load_factor", "modes", None),
    "buckling_displacement": ("buckling_displacement", "modes", None),
    "buckling_rotation": ("buckling_rotation", "modes", None),
}
SECTION_FORCES = ("normal_force", "shear_force", "torsional_moment", "bending_moment")


class FrameRunResult:
    """The result of a frame document: the model (names and galerkin inputs), galerkin's result (``solved``:
    ``FrameResult``, ``FrameModesResult`` or ``FrameBucklingResult``), the engine function and its keyword
    arguments."""

    def __init__(self, doc, model, solved, function, inputs, timings):
        self.doc = doc
        self.model = model
        self.solved = solved
        self.function = function
        self.inputs = inputs
        self.timings = timings
        self.log = []
        self._summary = None
        self.physics_type = _entry(doc)[3]
        self.result_format = RESULT_FORMATS[self.physics_type]
        self.field_layout = FIELD_LAYOUT

    @property
    def static(self):
        """The static FrameResult (the prestress state of a buckling run), or None for modes."""
        if self.physics_type == STATIC:
            return self.solved
        return getattr(self.solved, "prestress", None)

    def arrays(self) -> dict:
        m = self.model
        out = {"node_coordinates": np.asarray(m.nodes, dtype=float),
               "member_connectivity": np.array([[x.start, x.end] for x in m.members], dtype=np.int64),
               "member_of_element": np.asarray(m.element_member, dtype=np.int64)}
        s = self.solved
        if self.physics_type == STATIC:
            out["frame_transform"] = np.asarray(s.frame, dtype=float)
            out["displacement"] = np.asarray(s.displacement, dtype=float)
            out["rotation"] = np.asarray(s.rotation, dtype=float)
            out["position"] = np.asarray(s.position, dtype=float)
            out["station_displacement"] = np.asarray(s.station_displacement, dtype=float)
            out["station_rotation"] = np.asarray(s.station_rotation, dtype=float)
            for key in SECTION_FORCES:
                out[key] = np.asarray(getattr(s, key), dtype=float)
            rows, offsets = [], [0]
            for i in range(len(m.members)):
                if len(s.sections[i].section_points):
                    rows.append(np.asarray(s.normal_stress(i), dtype=float).T)
                offsets.append(offsets[-1] + len(s.sections[i].section_points))
            stations = s.position.shape[1]
            out["normal_stress"] = np.vstack(rows) if rows else np.zeros((0, stations))
            out["section_point_offsets"] = np.asarray(offsets, dtype=np.int64)
            for key in ("reaction_force", "reaction_moment", "applied_force", "applied_moment", "spring_force",
                        "spring_moment"):
                out[key] = np.asarray(getattr(s, key), dtype=float)
        elif self.physics_type == MODES:
            for key in ("frequency", "mode_displacement", "mode_rotation", "modal_mass", "torsion_energy_fraction"):
                out[key] = np.asarray(getattr(s, key), dtype=float)
        else:
            for key in ("load_factor", "buckling_displacement", "buckling_rotation", "torsion_energy_fraction"):
                out[key] = np.asarray(getattr(s, key), dtype=float)
            out["normal_force"] = np.asarray(s.prestress.normal_force, dtype=float)
        return out

    def peak(self):
        """(|u|, where): the largest displacement over the nodes and the stations of a static result."""
        s = self.static
        nodal = np.linalg.norm(s.displacement, axis=1)
        along = np.linalg.norm(s.station_displacement, axis=2)
        a = int(np.argmax(nodal))
        i, k = np.unravel_index(int(np.argmax(along)), along.shape)
        if along[i, k] > nodal[a]:
            return float(along[i, k]), {"member": self.model.member_names[self.model.element_member[i]],
                                        "position": self._position(i, float(s.position[i, k]))}
        return float(nodal[a]), {"node": self.model.node_names[a]}

    def _position(self, i, x):
        """The distance from the document member's start of a point x along galerkin member i."""
        m = self.model
        k, _ = m.element_part[i]
        first = m.elements_of[m.member_names[m.element_member[i]]][0]
        return float(np.sum(np.linalg.norm(m.nodes[[mm.end for mm in m.members[first:i]]]
                                           - m.nodes[[mm.start for mm in m.members[first:i]]], axis=1)) + x) \
            if k > 1 else x

    def end_forces(self):
        from .results_common import value_object as vo
        s, m = self.static, self.model
        names = ("normal_force", "shear_force_y", "shear_force_z", "torsional_moment", "bending_moment_y",
                 "bending_moment_z")
        quantity = ("normal_force", "shear_force", "shear_force", "torsional_moment", "bending_moment",
                    "bending_moment")
        out = {}
        for mname in m.member_names:
            els = m.elements_of[mname]
            ends = {}
            for end, i, k in (("start", els[0], 0), ("end", els[-1], -1)):
                values = (s.normal_force[i, k], s.shear_force[i, k, 0], s.shear_force[i, k, 1],
                          s.torsional_moment[i, k], s.bending_moment[i, k, 0], s.bending_moment[i, k, 1])
                ends[end] = {n: vo(float(v), q) for n, v, q in zip(names, values, quantity)}
            out[mname] = ends
        return out

    def stresses(self):
        from .results_common import value_object as vo
        s, m = self.static, self.model
        out, missing = {}, []
        for mname in m.member_names:
            best = None
            for i in m.elements_of[mname]:
                if not len(s.sections[i].section_points):
                    best = None
                    break
                value, x, point = s.largest_normal_stress(i)
                if best is None or abs(value) > abs(best[0]):
                    best = (value, self._position(i, x), point)
            if best is None:
                missing.append(mname)
                continue
            out[mname] = {"value": vo(best[0], "maximum_normal_stress"), "position": vo(best[1], "position"),
                          "section_point": int(best[2])}
        return out, missing

    def residual(self):
        """Relative equilibrium residual of the static state: forces, and moments about the origin."""
        s, m = self.static, self.model
        x = m.nodes
        q = self.inputs.get("line_force_density") or {}
        nodal = s.applied_force + s.reaction_force + s.spring_force
        force = nodal.sum(0)
        moment = (np.cross(x, nodal).sum(0) + s.applied_moment.sum(0) + s.reaction_moment.sum(0)
                  + s.spring_moment.sum(0))
        f_scale = np.abs(s.applied_force).sum() + np.abs(s.reaction_force).sum() + np.abs(s.spring_force).sum()
        m_scale = (np.linalg.norm(x, axis=1)[:, None] * (np.abs(s.applied_force) + np.abs(s.reaction_force)
                                                          + np.abs(s.spring_force))).sum() \
            + np.abs(s.applied_moment).sum() + np.abs(s.reaction_moment).sum() + np.abs(s.spring_moment).sum()

        def along(i, a):
            member = m.members[i]
            d = x[member.end] - x[member.start]
            return x[member.start] + d * (a / np.linalg.norm(d))

        for i, items in (self.inputs.get("point_forces") or {}).items():
            for a, value in items:
                at = along(i, a)
                force = force + value
                moment = moment + np.cross(at, value)
                f_scale += np.abs(value).sum()
                m_scale += np.linalg.norm(at) * np.abs(value).sum()
        for i, items in (self.inputs.get("point_moments") or {}).items():
            for a, value in items:
                moment = moment + value
                m_scale += np.abs(value).sum()
        for i, items in (self.inputs.get("line_loads") or {}).items():
            for a, b, qa, qb in items:          # Simpson's rule is exact for the linear q and the quadratic x q
                pts = [(a, qa), ((a + b) / 2.0, (qa + qb) / 2.0), (b, qb)]
                weights = ((b - a) / 6.0, 4.0 * (b - a) / 6.0, (b - a) / 6.0)
                for (t, value), w in zip(pts, weights):
                    at = along(i, t)
                    force = force + w * value
                    moment = moment + w * np.cross(at, value)
                    f_scale += w * np.abs(value).sum()
                    m_scale += w * np.linalg.norm(at) * np.abs(value).sum()
        for i, value in q.items():
            member = m.members[i]
            length = float(np.linalg.norm(x[member.end] - x[member.start]))
            total = np.asarray(value, dtype=float) * length
            mid = (x[member.start] + x[member.end]) / 2.0
            force = force + total
            moment = moment + np.cross(mid, total)
            f_scale += np.abs(total).sum()
            m_scale += np.linalg.norm(mid) * np.abs(total).sum()
        rf = float(np.linalg.norm(force) / f_scale) if f_scale > 0 else 0.0
        rm = float(np.linalg.norm(moment) / m_scale) if m_scale > 0 else 0.0
        return rf, rm

    def headline(self) -> str:
        m = self.model
        size = f"{len(m.member_names)} members ({len(m.members)} galerkin members), {len(m.node_names)} nodes"
        s = self.solved
        if self.physics_type == STATIC:
            peak, _ = self.peak()
            return (f"{self.function}: {size}; largest |displacement| {peak:.6g} m (nodes and stations); strain "
                    f"energy {float(s.strain_energy):.6g} J")
        if self.physics_type == MODES:
            return f"{self.function}: {size}; frequencies " + ", ".join(f"{v:.6g}" for v in s.frequency) + " Hz"
        return f"{self.function}: {size}; load factors " + ", ".join(f"{v:.6g}" for v in s.load_factor)

    def summary(self) -> dict:
        """The result's summary, computed once (a run computes it, and a caller asking again gets the same dict:
        treat it as read-only)."""
        if self._summary is None:
            self._summary = self._make_summary()
        return self._summary

    def _make_summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, m = self.doc, self.model
        name, p, path, kind = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"],
                                                                          self.timings.get("checks"))),
                  **maps,
                  "engine": f"galerkin.frame3d.{self.function}",
                  "frame": {"nodes": m.doc_nodes, "interior_nodes": len(m.node_names) - m.doc_nodes,
                            "members": len(m.member_names), "galerkin_members": len(m.members),
                            "node_names": list(m.node_names), "member_names": list(m.member_names)},
                  "study": {"type": "single"}}
        used = sorted({rec["material"] for rec in _block(doc)["members"].values()})
        result["materials"] = results_common.material_summary({k: doc.si["materials"][k] for k in used
                                                               if k in doc.si["materials"]})
        s = self.solved
        if kind == MODES:
            result["frequency"] = ta(s.frequency, "frequency")
            result["modal_mass"] = ta(s.modal_mass, "modal_mass")
            result["torsion_energy_fraction"] = ta(s.torsion_energy_fraction, "torsion_energy_fraction")
        if kind == BUCKLING:
            result["load_factor"] = ta(s.load_factor, "load_factor")
            result["torsion_energy_fraction"] = ta(s.torsion_energy_fraction, "torsion_energy_fraction")
        if kind == STATIC:
            st = self.static
            peak, where = self.peak()
            result["strain_energy"] = vo(float(st.strain_energy), "strain_energy")
            result["maximum_displacement"] = {**vo(peak, "maximum_displacement"), "at": where,
                                              "over": "nodes and stations"}
            result["end_forces"] = self.end_forces()
            stresses, missing = self.stresses()
            result["maximum_normal_stress"] = stresses
            if missing:
                result["maximum_normal_stress_not_available"] = missing
            reactions = {}
            held = set((p.get("held") or {})) | set((p.get("prescribed") or {}))
            for node in [n for n in m.node_names if n in held]:
                a = m.node_index[node]
                reactions[node] = {"force": ta(st.reaction_force[a], "reaction_force"),
                                   "moment": ta(st.reaction_moment[a], "reaction_moment")}
            result["reactions"] = reactions
            if p.get("springs"):
                result["springs"] = {node: {"force": ta(st.spring_force[m.node_index[node]], "spring_force"),
                                            "moment": ta(st.spring_moment[m.node_index[node]], "spring_moment")}
                                     for node in p["springs"]}
            rf, rm = self.residual()
            result["equilibrium_residual"] = {"force": rf, "moment": rm}
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as the plate and shell documents write them."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete frame result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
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


def summary_frame(doc) -> str:
    doc.validate()
    name, p, path, kind = _entry(doc)
    block = _block(doc)
    n = block.get("subdivision_count", 1)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {kind}, {len(block['nodes'])} nodes, {len(block['members'])} members "
           f"(each in {n} part{'s' if n != 1 else ''} unless it says otherwise), {len(block['sections'])} sections"]
    held = p.get("held") or {}
    out.append("  held " + (", ".join(f"{node} {'/'.join(comps)}" for node, comps in held.items()) or "nothing"))
    loads = [k for k in LOAD_KEYS if p.get(k)]
    out.append("  loads " + (", ".join(loads) if loads else "none"))
    out.append(f"  result: {RESULT_FORMATS[kind]}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=64,
    validate=validate_frame, run=run_frame, summary=summary_frame,
    result_types=(FrameRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for the frame types",
    slots=all_slots(), forms_03=frozenset({"frame"})))
KINDS = (KIND,)
