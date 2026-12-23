# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D frames page draws releases, springs and member loads where the engine holds them.

G4: for every document here, the page's glyphs (from the check, as the page draws them before a run) are compared with
the engine's own inputs: the galerkin members' ``released``, the ``springs``, ``point_forces``, ``point_moments``,
``line_loads`` and ``line_force_density`` keywords of ``solver_inputs``, the model's nodes and
``galerkin.frame3d.member_axes`` of the parts. The page's ``drawn_loads`` is not used for the reference. Positions agree
to 1e-12 of the model's extent, unit vectors to 1e-12 and values to 1e-12 of the largest; every engine item is drawn and
every glyph is an engine item. The arrow scales are one per kind and the legend states them; the text rows carry the
same facts.
"""
from __future__ import annotations

import copy
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from galerkin.frame3d import member_axes
from simcase.mechanics_frame import solver_inputs
from simcase.studio import app, frame_runs as fr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_frame_cases as c  # noqa: E402
from studio_shell_cases import js_precision  # noqa: E402

STEEL = c.STEEL
RELEASABLE = ("ux", "rx", "ry", "rz")
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
GLYPH_FRACTION = 0.025
C30, S30 = math.cos(math.radians(30)), math.sin(math.radians(30))


def releases_doc() -> dict:
    """(a) The portal with rz released at both beam ends, ry at the left column's foot and ux at one end of a brace."""
    d = c.example("frame_portal_lateral_load")
    d["name"] = "frame_glyph_releases"
    g = d["geometry"]["frame"]
    g["members"]["top"]["released"] = {"start": ["rz"], "end": ["rz", "ry"]}
    g["members"]["left"]["released"] = {"start": ["ry"]}
    g["members"]["brace"] = {"start": "A", "end": "C", "section": "beam", "material": STEEL,
                             "orientation": [0, 1, 0], "released": {"end": ["ux", "rx"]}, "subdivision_count": 3}
    return d


def springs_doc() -> dict:
    """(b) The portal with springs on all six components at three nodes."""
    d = c.example("frame_portal_lateral_load")
    d["name"] = "frame_glyph_springs"
    p = d["physics"]["frame"]
    p["held"] = {"A": ["ux", "uy", "uz"]}
    six = {"ux": "50 kN/mm", "uy": "40 kN/mm", "uz": "200 kN/mm", "rx": "1000 kN m", "ry": "2000 kN m",
           "rz": "3000 kN m"}
    p["springs"] = {"A": {k: v for k, v in six.items() if k[0] == "r"}, "D": dict(six), "B": dict(six)}
    return d


def loads_doc() -> dict:
    """(c) A member in five parts with two partial linear loads (global, local), a point force and moment inside a
    part, a point force on an interior node and a whole-member load."""
    return {
        "openphysics": "0.3", "name": "frame_glyph_loads",
        "geometry": {"frame": {
            "version": 1, "length_unit": "m",
            "nodes": {"A": [0, 0, 0], "B": [5, 0, 2], "C": [5, 3, 2]},
            "sections": {"box": {"shape": "rectangle", "width": "150 mm", "height": "250 mm"}},
            "members": {"m": {"start": "A", "end": "B", "section": "box", "material": STEEL,
                              "orientation": [0, 1, 0], "subdivision_count": 5},
                        "n": {"start": "B", "end": "C", "section": "box", "material": STEEL,
                              "orientation": [0, 0, 1], "subdivision_count": 2}}}},
        "physics": {"frame": {
            "type": "mechanics.frame3d", "held": {"A": ["clamped"], "C": ["clamped"]},
            "member_loads": [
                {"member": "m", "from": "0.5 m", "to": "2.2 m", "line_force_density": ["0 kN/m", "0 kN/m", "-4 kN/m"],
                 "line_force_density_end": ["1 kN/m", "0 kN/m", "-1 kN/m"]},
                {"member": "m", "from": "3.1 m", "to": "4.6 m", "line_force_density": ["0 kN/m", "2 kN/m", "-3 kN/m"],
                 "line_force_density_end": ["0 kN/m", "-1 kN/m", "-0.5 kN/m"], "axes": "local"},
                {"member": "m", "distance": "1.3 m", "force": ["0 kN", "0 kN", "-6 kN"]},
                {"member": "m", "distance": "2.7 m", "moment": ["0 kN m", "3 kN m", "0 kN m"], "axes": "local"},
                {"member": "m", "distance": str(2 * math.hypot(5, 2) / 5) + " m", "force": ["0 kN", "2 kN", "0 kN"]},
                {"member": "n", "line_force_density": ["0 kN/m", "0 kN/m", "-2 kN/m"]}]}},
        "results": {"save_fields": True}}


def rolled_doc() -> dict:
    """(d) A beam whose ŷ and ẑ are turned 30° about x̂: a partial load and a point force in local axes, rz and ry
    released, and a spring at its far node."""
    return {
        "openphysics": "0.3", "name": "frame_glyph_rolled",
        "geometry": {"frame": {
            "version": 1, "length_unit": "m",
            "nodes": {"A": [0, 0, 0], "B": [4, 0, 0]},
            "sections": {"box": {"shape": "rectangle", "width": "150 mm", "height": "250 mm"}},
            "members": {"r": {"start": "A", "end": "B", "section": "box", "material": STEEL,
                              "orientation": [0, C30, S30], "subdivision_count": 3,
                              "released": {"start": ["rz"], "end": ["ry"]}}}}},
        "physics": {"frame": {
            "type": "mechanics.frame3d", "held": {"A": ["clamped"]}, "springs": {"B": {"uz": "10 kN/mm"}},
            "member_loads": [
                {"member": "r", "from": "1 m", "to": "3.5 m", "line_force_density": ["0 kN/m", "0 kN/m", "-2 kN/m"],
                 "line_force_density_end": ["0 kN/m", "1 kN/m", "-1 kN/m"], "axes": "local"},
                {"member": "r", "distance": "2 m", "force": ["0 kN", "-3 kN", "0 kN"], "axes": "local"}]}},
        "results": {"save_fields": True}}


DOCS = {"releases": releases_doc, "springs": springs_doc, "loads": loads_doc, "rolled": rolled_doc,
        "points": c.points, "segments": c.segments, "springs_release": c.springs}


@pytest.fixture(scope="module")
def client():
    fr.runs.runs.clear()
    with TestClient(app) as cl:
        yield cl


def engine(doc):
    """The engine side: the model, the solver keywords and the parts' axes. Gravity has its own arrow, and the engine
    adds its weight into the whole-member line loads, so the keywords are taken from the document without it."""
    doc = copy.deepcopy(doc)
    next(iter(doc["physics"].values())).pop("gravitational_acceleration", None)
    document = fr.read(doc)
    model = fr.model_of(document)
    _name, kw = solver_inputs(document, model)
    nodes = np.asarray(model.nodes, float)
    axes = np.asarray(member_axes(nodes, model.members))
    return document, model, kw, nodes, axes


def glyphs(client, doc, language="en"):
    check = client.post("/api/frame/check", json={"doc": doc}).json()
    assert check.get("ok"), check
    return c.page({"action": "glyphs", "check": check, "doc": doc, "language": language})


def _close(a, b, tol):
    return float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float)))) <= tol


def check_releases(g, model, nodes, axes, extent):
    h = GLYPH_FRACTION * extent
    want = {}
    for name in model.member_names:
        parts = model.elements_of[name]
        first, last = model.members[parts[0]], model.members[parts[-1]]
        length = float(np.linalg.norm(nodes[last.end] - nodes[first.start]))
        for end, member, part in (("start", first, parts[0]), ("end", last, parts[-1])):
            comps = [cc for cc in RELEASABLE if (cc, end) in member.released]
            for j, comp in enumerate(comps):
                s = 1.0 if end == "start" else -1.0
                at = nodes[member.start] if end == "start" else nodes[member.end]
                d = min(0.08 * length, 2 * h)
                want[(name, end, comp)] = (at + s * (d + 0.6 * h * j) * axes[part, 0], axes[part], comp)
    got = {(r["name"], r["end"], r["component"]): r for r in g["releases"]}
    assert set(got) == set(want), (sorted(got), sorted(want))
    for key, (centre, ax, comp) in want.items():
        r = got[key]
        assert _close(r["centre"], centre, 1e-12 * extent), key
        pts = np.asarray(r["segments"], float).reshape(-1, 3) - centre
        if comp == "ux":
            assert _close(r["direction"], ax[1], 1e-12), key
            assert _close(r["normal"], ax[0], 1e-12), key
            along = pts @ ax[1]                    # strokes along ŷ, half length h/2, at ± 0.15 h along x̂
            assert np.isclose(np.max(np.abs(along)), h / 2, rtol=1e-12)
            assert np.allclose(np.abs(pts @ ax[0]), 0.15 * h, rtol=0, atol=1e-12 * extent)
            assert np.allclose(pts @ ax[2], 0, rtol=0, atol=1e-12 * extent)
        else:
            n = ax[RELEASABLE.index(comp) - 1]
            assert _close(r["normal"], n, 1e-12), key
            assert np.allclose(pts @ n, 0, rtol=0, atol=1e-12 * extent), key            # in the plane normal to e_c
            assert np.allclose(np.linalg.norm(pts, axis=1), h / 2, rtol=0, atol=1e-12 * extent)
    return len(want)


def check_springs(g, doc, model, kw, nodes, extent):
    h = GLYPH_FRACTION * extent
    springs = kw.get("springs", {})
    want = {(a, comp) for a, comps in springs.items() for comp in comps}
    got = {(r["node"], r["component"]): r for r in g["springs"]}
    assert set(got) == want
    texts = next(iter(doc["physics"].values())).get("springs", {})
    for (a, comp), r in got.items():
        e = np.eye(3)[COMPONENTS.index(comp) % 3]
        assert _close(r["at"], nodes[a], 1e-12 * extent)
        assert _close(r["axis"], e, 1e-12)
        assert r["text"] == texts[model.node_names[a]][comp]
        pts = np.asarray(r["segments"], float).reshape(-1, 3) - nodes[a]
        if comp[0] == "u":                              # from the node to node − 2h e_c
            assert _close(pts[0], 0, 1e-12 * extent) and _close(pts[-1], -2 * h * e, 1e-12 * extent)
            assert np.all(pts @ e <= 1e-12 * extent) and np.all(pts @ e >= -2 * h - 1e-12 * extent)
        else:                                           # a coil about e_c, radius h/2, centred at the node
            across = pts - np.outer(pts @ e, e)
            assert np.allclose(np.linalg.norm(across, axis=1), h / 2, rtol=0, atol=1e-12 * extent)
            assert abs(float(np.mean(pts @ e))) <= 1e-12 * extent + h / 8
    return len(want)


def _engine_points(kw, model, nodes, axes):
    """Every point load as the engine holds it: (what, position, value), a load on an interior node included."""
    out = []
    for what, key in (("force", "point_forces"), ("moment", "point_moments")):
        for i, items in kw.get(key, {}).items():
            m = model.members[i]
            for a, v in items:
                out.append((what, nodes[m.start] + a * axes[i, 0], np.asarray(v, float)))
        for a, v in kw.get(what, {}).items():
            if a >= model.doc_nodes:                    # a point load on an interior node
                out.append((what, nodes[a], np.asarray(v, float)))
    return out


def check_points(g, kw, model, nodes, axes, extent):
    want = _engine_points(kw, model, nodes, axes)
    drawn = [a for a in g["arrows"] if a["source"]["list"] == "points"]
    assert len(drawn) == len(want)
    left = list(want)
    for a in drawn:
        hit = [j for j, (what, at, v) in enumerate(left) if what == a["what"] and _close(a["at"], at, 1e-12 * extent)
               and _close(a["value"], v, 1e-12 * max(1.0, float(np.max(np.abs(v)))))]
        assert hit, a
        left.pop(hit[0])
        scale = g["scales"][a["what"]]
        assert a["scale"] == scale and abs(a["length"] - np.linalg.norm(a["value"]) * scale) <= 1e-12 * extent
    assert not left
    return len(want)


def _engine_line_value(kw, model, nodes, axes, name, t, rng, whole):
    """The engine's line force density at distance t of document member name, from the segment that covers t within
    [lo, hi] = rng (a partial load) or from line_force_density (whole), at every part t lies in."""
    parts = model.elements_of[name]
    total = float(np.linalg.norm(nodes[model.members[parts[-1]].end] - nodes[model.members[parts[0]].start]))
    part = total / len(parts)
    tol = 1e-9 * total
    found = []
    for k, i in enumerate(parts):
        x = t - k * part
        if not (-tol <= x <= part + tol):
            continue
        m = model.members[i]
        at = nodes[m.start] + x * axes[i, 0]
        if whole:
            if i in kw.get("line_force_density", {}):
                found.append((at, np.asarray(kw["line_force_density"][i], float)))
            continue
        for a, b, qa, qb in kw.get("line_loads", {}).get(i, []):
            lo, hi = k * part + a, k * part + b
            if lo >= rng[0] - tol and hi <= rng[1] + tol and a - tol <= x <= b + tol:
                w = 0.0 if b == a else (x - a) / (b - a)
                found.append((at, np.asarray(qa, float) + (np.asarray(qb, float) - np.asarray(qa, float)) * w))
    return found


def check_lines(g, kw, model, nodes, axes, extent):
    count = 0
    names = list(model.member_names)
    covered = set()
    for glyph in g["lines"]:
        name = names[glyph["member"]]
        whole = glyph["list"] == "lines"
        qmax = max(1.0, float(np.max(np.abs(glyph["start"]))), float(np.max(np.abs(glyph["end"]))))
        length = float(np.linalg.norm(nodes[model.members[model.elements_of[name][-1]].end]
                                      - nodes[model.members[model.elements_of[name][0]].start]))
        n = max(2, 1 + math.ceil(8 * (glyph["to"] - glyph["from"]) / length))
        assert len(glyph["arrows"]) == n
        for j, a in enumerate(glyph["arrows"]):
            assert glyph["from"] - 1e-12 * length <= a["t"] <= glyph["to"] + 1e-12 * length
            found = _engine_line_value(kw, model, nodes, axes, name, a["t"], (glyph["from"], glyph["to"]), whole)
            assert found, (name, a["t"])
            for at, q in found:                          # every part t lies in (both, on a split point)
                assert _close(a["at"], at, 1e-12 * extent), (name, a["t"])
                assert _close(a["value"], q, 1e-12 * qmax), (name, a["t"], a["value"], q.tolist())
            scale = g["scales"]["line"]
            assert a["scale"] == scale and abs(a["length"] - np.linalg.norm(a["value"]) * scale) <= 1e-12 * extent
            tail = np.asarray(a["at"]) - scale * np.asarray(a["value"])
            assert _close(glyph["envelope"][j], tail, 1e-12 * extent)
            count += 1
        for t, point in ((glyph["from"], glyph["base"][0]), (glyph["to"], glyph["base"][1])):   # A3: over [from, to]
            found = _engine_line_value(kw, model, nodes, axes, name, t, (glyph["from"], glyph["to"]), whole)
            assert all(_close(point, at, 1e-12 * extent) for at, _q in found) and found
        parts = model.elements_of[name]
        part = length / len(parts)
        for k, i in enumerate(parts):
            if whole and i in kw.get("line_force_density", {}):
                covered.add(("whole", i))
            for s in kw.get("line_loads", {}).get(i, []):
                if glyph["from"] - 1e-9 * length <= k * part + s[0] and k * part + s[1] <= glyph["to"] + 1e-9 * length:
                    covered.add(("segment", i, s[0], s[1]))
    want = {("whole", i) for i in kw.get("line_force_density", {})} | \
        {("segment", i, s[0], s[1]) for i, items in kw.get("line_loads", {}).items() for s in items}
    assert covered == want
    return count


def check_legend(g):
    kinds = {}
    for a in g["arrows"] + [x for glyph in g["lines"] for x in glyph["arrows"]]:
        if a["what"] in ("force", "moment", "line"):
            kinds.setdefault(a["what"], set()).add(a["scale"])
    assert all(len(v) == 1 for v in kinds.values()), kinds          # one scale per kind
    legend = {x["kind"]: x for x in g["legend"]}
    unit = {"force": "kN", "moment": "kN m", "line": "kN/m"}
    for kind, (scale,) in kinds.items():
        assert legend[kind]["scale"] == scale
        assert legend[kind]["text"] == f"1 {unit[kind]} = {js_precision(scale * 1000)} m"


def check_rows(g, model):
    rows = {(r["what"], r["name"]): r["texts"] for r in g["rows"]}
    names = list(model.member_names)
    per_member = {}
    for r in g["releases"]:
        per_member.setdefault(r["name"], []).append(f"{r['end']}: {r['component']} released")
    for a in g["arrows"]:
        if a["source"]["list"] == "points":
            per_member.setdefault(names[a["source"]["member"]], []).append("point")
    for glyph in g["lines"]:
        per_member.setdefault(names[glyph["member"]], []).append("line")
    assert {k for k in rows if k[0] == "member"} == {("member", n) for n in per_member}
    for name, facts in per_member.items():
        texts = rows[("member", name)]
        assert len(texts) == len(facts)
        for f in facts:
            if f.endswith("released"):
                assert f in texts
    nodes = {}
    for s in g["springs"]:
        nodes.setdefault(s["name"], []).append(f"spring {s['component']} {s['text']}")
    assert {k for k in rows if k[0] == "node"} == {("node", n) for n in nodes}
    for name, facts in nodes.items():
        assert sorted(rows[("node", name)]) == sorted(facts)


@pytest.mark.parametrize("name", list(DOCS))
def test_g4_the_drawn_glyphs_are_the_engines(client, name):
    doc = DOCS[name]()
    g = glyphs(client, doc)
    _document, model, kw, nodes, axes = engine(doc)
    extent = float(np.linalg.norm(nodes.max(0) - nodes.min(0)))
    assert abs(g["h"] - GLYPH_FRACTION * extent) <= 1e-15 * extent
    counts = (check_releases(g, model, nodes, axes, extent), check_springs(g, doc, model, kw, nodes, extent),
              check_points(g, kw, model, nodes, axes, extent), check_lines(g, kw, model, nodes, axes, extent))
    check_legend(g)
    check_rows(g, model)
    assert sum(counts) > 0
    print(f"G4 {name}: releases {counts[0]}, springs {counts[1]}, point arrows {counts[2]}, line arrows {counts[3]}")


def test_g4_the_rolled_member_draws_in_its_own_axes(client):
    """A1: ŷ and ẑ turned 30° about x̂; the local loads and the ring normals follow them."""
    doc = rolled_doc()
    g = glyphs(client, doc)
    _document, model, kw, nodes, axes = engine(doc)
    assert np.allclose(axes[:, 1], [0, C30, S30], rtol=0, atol=1e-15)
    assert np.allclose(axes[:, 2], [0, -S30, C30], rtol=0, atol=1e-15)
    rings = {r["component"]: r["normal"] for r in g["releases"]}
    assert _close(rings["rz"], [0, -S30, C30], 1e-12) and _close(rings["ry"], [0, C30, S30], 1e-12)
    (point,) = [a for a in g["arrows"] if a["source"]["list"] == "points"]
    assert _close(point["value"], -3000 * np.array([0, C30, S30]), 1e-9)       # −3 kN along the turned ŷ
    (line,) = g["lines"]
    assert _close(line["start"], -2000 * np.array([0, -S30, C30]), 1e-9)       # −2 kN/m along the turned ẑ
    (spring,) = g["springs"]
    assert spring["component"] == "uz" and _close(spring["axis"], [0, 0, 1], 0)   # springs: global axes


def test_g4_the_rows_are_written_in_korean_too(client):
    g = glyphs(client, releases_doc(), language="ko")
    texts = [t for r in g["rows"] for t in r["texts"]]
    assert any(t == "시작: rz 해제" for t in texts) and any(t == "끝: ux 해제" for t in texts)


def test_g4_a_document_without_releases_or_springs_draws_none(client):
    g = glyphs(client, c.example(c.NAMES[0]))
    assert g["releases"] == [] and g["springs"] == [] and g["lines"] == []
    assert copy.deepcopy(g["rows"]) == []
