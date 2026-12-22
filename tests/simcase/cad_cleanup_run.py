# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Runner of the stage 8 clean-up corpus (cad_cleanup_cases.json), written by the acceptance track from the corpus
and the contract alone. One function per case builds the case's documents from its setup, replays them on a worker
(directly, or through Studio's Python route with --studio) and returns its checks [(what, ok, got)].

Usage: python tests/simcase/cad_cleanup_run.py <worker> <out.json> [--studio] [case ids]
"""

import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import cad_cleanup_build as build
from cad_cleanup_build import Doc

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_cleanup_cases.json").read_text(encoding="utf-8"))
C = {c["id"]: c for c in CORPUS["cases"]}
DATA = HERE / "data" / "cad_step" / "stage8"
PI = math.pi
W = os.environ.get("OPENPHYSICS_CAD_WORKER", "")


def call(worker, payload, request=None):
    return build.call(worker, payload, request)


def configure(worker, studio=False):
    global W
    W = worker
    if studio:
        os.environ["OPENPHYSICS_CAD_WORKER"] = worker
    build.MODE["studio"] = studio


def near(got, want, rel=1e-9, abs_=0.0):
    return got is not None and abs(got - want) <= max(abs_, rel * abs(want))


def in_band(got, want):
    """A registered value: None, {"value", "abs"}, or {"min", "max", "float_slack"} (an estimate rounded up)."""
    if want is None:
        return got is None
    if got is None:
        return False
    if "min" in want:
        return want["min"] - want["float_slack"] <= got <= want["max"] + want["float_slack"]
    return abs(got - want["value"]) <= want["abs"]


def within(got, lo, hi, slack=1e-9):
    return got is not None and lo * (1 - slack) <= got <= hi * (1 + slack)


def body(reply, i=-1):
    return reply["bodies"][i]


def measure(reply, i=-1):
    return body(reply, i)["measure"]


def refusal(reply):
    return (reply.get("code"), (reply.get("params") or {}).get("reason"))


def outcome(reply):
    return "ok" if reply.get("ok") else f"{reply.get('code')} {(reply.get('params') or {}).get('reason')}"


# ------------------------------------------------------------------ files


def listing(name):
    text = (DATA / name).read_text(encoding="utf-8")
    return text, call(W, {"protocol": 8, "text": text}, "--step-list")


def imported(name, extra=(), solid=0):
    text, lst = listing(name)
    sol = lst["solids"][solid]
    enc = text.encode()
    d = Doc(name)
    d.d["files"] = [
        {"id": "file1", "name": name, "sha256": hashlib.sha256(enc).hexdigest(), "bytes": len(enc), "text": text}
    ]
    d.n = 2
    d.add(
        {"op": "import", "file": "file1", "body": "body3", "item": sol["item"], "occurrence": sol["occurrence"]},
        "import",
    )
    d.n = 4
    for cmd in extra:
        d.add(dict(cmd, body="body3"), cmd["op"])
    return d, lst


def check_listing(cid, sol, e):
    out = []
    for key in ("open_kind", "free_edges"):
        if key in e:
            out.append((key, sol.get(key) == e[key], sol.get(key)))
    for key in ("largest_gap_mm", "repairable_at_mm"):
        if key in e and not isinstance(e[key], str):
            out.append((key, in_band(sol.get(key), e[key]), sol.get(key)))
    if "loops" in e and e["loops"] is not None:
        loops = sol.get("loops") or []
        out.append(("loops.count", len(loops) == e["loops"]["count"], len(loops)))
        each = e["loops"].get("each", {})
        if "planar" in each:
            out.append(
                (
                    "loops.planar",
                    all(lp.get("planar") is each["planar"] for lp in loops),
                    [lp.get("planar") for lp in loops],
                )
            )
        if "edges" in each:
            out.append(
                (
                    "loops.edges",
                    all(lp.get("edges") == each["edges"] for lp in loops),
                    [lp.get("edges") for lp in loops],
                )
            )
        want = (
            [x["value"] for x in e["loops"]["lengths_mm"]]
            if "lengths_mm" in e["loops"]
            else [each["length_mm"]["value"]] * e["loops"]["count"]
            if "length_mm" in each
            else None
        )
        if want:
            got = sorted(lp.get("length_mm") for lp in loops)
            out.append(
                (
                    "loops.length",
                    len(got) == len(want) and all(near(g, w, 0, 1e-6) for g, w in zip(got, sorted(want))),
                    got,
                )
            )
    if e.get("loops", "x") is None:
        out.append(("loops", sol.get("loops") is None, sol.get("loops")))
    return out


def io_case(cid):
    e = C[cid]["expect"]
    name = Path(C[cid]["setup"]["file"]).name
    _, lst = listing(name)
    sol = lst["solids"][0]
    out = [("listed", lst.get("ok"), outcome(lst))] + check_listing(cid, sol, e)
    if "closed" in e:
        out.append(("closed", sol.get("closed") is e["closed"], sol.get("closed")))
    if "import" in e:
        d, _ = imported(name)
        r = call(W, d.json())
        out.append(("import refused", refusal(r) == (e["import"]["code"], e["import"]["reason"]), outcome(r)))
    if "import_with_repair_at_listed_value" in e:
        w = e["import_with_repair_at_listed_value"]
        d, _ = imported(name, [{"op": "repair", "gap_mm": sol.get("repairable_at_mm")}])
        r = call(W, d.json())
        out.append(("import+repair replays", bool(r.get("ok")), outcome(r)))
        if r.get("ok"):
            m = measure(r)
            out.append(("faces", m["faces"] == w["faces"], m["faces"]))
            out.append(("volume", within(m["volume"], w["volume_mm3"]["min"], w["volume_mm3"]["max"]), m["volume"]))
            if "area_mm2" in w:
                out.append(("area", within(m["area"], w["area_mm2"]["min"], w["area_mm2"]["max"]), m["area"]))
    return out


def io1():
    _, lst = listing("s8_box_closed.step")
    sol = lst["solids"][0]
    return [("closed", sol.get("closed") is True, sol.get("closed"))] + [
        (k, sol.get(k) is None, sol.get(k))
        for k in ("open_kind", "free_edges", "largest_gap_mm", "loops", "repairable_at_mm")
    ]


def io5():
    _, lst = listing("s8_box_surface.step")
    sol = (lst.get("solids") or [{}])[0]
    return [("open_kind", sol.get("open_kind") == "surface_model", sol.get("open_kind"))] + [
        (k, sol.get(k) is None, sol.get(k)) for k in ("free_edges", "largest_gap_mm", "loops", "repairable_at_mm")
    ]


def repaired(name, **repair):
    d, lst = imported(name, [{"op": "repair", **repair}])
    return call(W, d.json()), lst


def cr1():
    e = C["CR1"]["expect"]
    r1, _ = repaired("s8_box_shift_0p01.step", gap_mm=0.02)
    r2, _ = repaired("s8_box_shift_0p01.step", gap_mm=0.02)
    out = [("replays", bool(r1.get("ok")), outcome(r1))]
    if r1.get("ok"):
        m = measure(r1)
        out += [
            ("faces", m["faces"] == 6, m["faces"]),
            ("volume", within(m["volume"], 1000, 1001), m["volume"]),
            ("area", within(m["area"], 600, 600.4), m["area"]),
            ("deterministic", r1["bodies"] == r2["bodies"], None),
        ]
        rep = body(r1)["repairs"][0]
        out += [
            ("nothing false", rep.get("nothing") is False, rep.get("nothing")),
            ("tolerance_excused", isinstance(rep.get("tolerance_excused"), bool), rep.get("tolerance_excused")),
            (
                "largest_tolerance_mm",
                isinstance(rep.get("largest_tolerance_mm"), float),
                rep.get("largest_tolerance_mm"),
            ),
        ]
    del e
    return out


def cr2():
    r, _ = repaired("s8_box_shift_0p01.step", gap_mm=0.005)
    p = r.get("params") or {}
    return [
        ("refused open", refusal(r) == ("CAD_REPAIR", "open"), outcome(r)),
        ("pointer", r.get("path") == "/commands/1", r.get("path")),
        ("free_edges", p.get("free_edges") == 8, p.get("free_edges")),
        ("largest_gap", near(p.get("largest_gap_mm"), 0.01, 0, 1e-6), p.get("largest_gap_mm")),
        ("repairable_at", in_band(p.get("repairable_at_mm"), C["CR2"]["expect"]["params"]["repairable_at_mm"]),
         p.get("repairable_at_mm")),
        ("measured_on", p.get("measured_on") in ("result", "import"), p.get("measured_on")),
    ]


def cr3():
    out = []
    r, _ = repaired("s8_box_shift_0p5.step", gap_mm=1.0)
    out.append(("gap 1.0 replays", bool(r.get("ok")), outcome(r)))
    if r.get("ok"):
        out.append(("gap 1.0 volume", within(measure(r)["volume"], 1000, 1050), measure(r)["volume"]))
    for g in (0.0, 1.0000001, 1.5):
        r, _ = repaired("s8_box_shift_0p5.step", gap_mm=g)
        out.append((f"gap {g} CAD_RANGE", r.get("code") == "CAD_RANGE", outcome(r)))
    return out


def cr4():
    r, _ = repaired("s8_box_open_top.step", gap_mm=0.01, patch_holes=True)
    out = [("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        m, b = measure(r), body(r)
        out += [
            ("faces", m["faces"] == 6, m["faces"]),
            ("volume", near(m["volume"], 1000), m["volume"]),
            ("area", near(m["area"], 600), m["area"]),
            ("bbox", m["bbox"] == {"min": [0, 0, 0], "max": [10, 10, 10]}, m["bbox"]),
        ]
        rep = b["repairs"][0]
        out += [
            ("nothing false", rep.get("nothing") is False, rep.get("nothing")),
            ("method worker", rep.get("method") == "worker", rep.get("method")),
            ("patched 1", (rep.get("repaired") or {}).get("patched") == 1, (rep.get("repaired") or {}).get("patched")),
            ("tolerance_excused", isinstance(rep.get("tolerance_excused"), bool), rep.get("tolerance_excused")),
            ("largest_tolerance_mm key", "largest_tolerance_mm" in rep, rep.get("largest_tolerance_mm")),
        ]
        patch = [f for f in b["face_table"] if f.get("reference") == "body3/repair4/patch/0"]
        out.append(("patch reference", len(patch) == 1, [f.get("reference") for f in b["face_table"]]))
        if patch:
            out += [
                ("patch source", patch[0].get("sources") == ["repair4/patch/0"], patch[0].get("sources")),
                ("patch plane", patch[0].get("surface") == "plane", patch[0].get("surface")),
                ("patch area", near(patch[0].get("area_mm2"), 100), patch[0].get("area_mm2")),
            ]
        files = sorted(
            f.get("reference") for f in b["face_table"] if (f.get("reference") or "").startswith("body3/import2")
        )
        out.append(("five file faces keep sources", len(files) == 5, files))
    return out


def cr5():
    r, _ = repaired("s8_box_open_top.step", gap_mm=0.01)
    p = r.get("params") or {}
    return [
        ("refused open", refusal(r) == ("CAD_REPAIR", "open"), outcome(r)),
        ("free_edges 4", p.get("free_edges") == 4, p.get("free_edges")),
        ("largest_gap 10", near(p.get("largest_gap_mm"), 10.0, 0, 1e-6), p.get("largest_gap_mm")),
        ("repairable_at null", p.get("repairable_at_mm") is None, p.get("repairable_at_mm")),
        ("measured_on", p.get("measured_on") in ("result", "import"), p.get("measured_on")),
    ]


def cr6():
    out = []
    for extra in ({}, {"short_edge_mm": 0, "sliver_mm": 0}):
        r, _ = repaired("s8_box_closed.step", gap_mm=0.01, **extra)
        tag = "+0s" if extra else ""
        out.append((f"replays{tag}", bool(r.get("ok")), outcome(r)))
        if r.get("ok"):
            rep = body(r)["repairs"][0]
            out += [
                (f"nothing{tag}", rep.get("nothing") is True, rep.get("nothing")),
                (f"repaired null{tag}", rep.get("repaired") is None, rep.get("repaired")),
                (f"tolerance_excused false{tag}", rep.get("tolerance_excused") is False, rep.get("tolerance_excused")),
                (
                    f"largest_tolerance null{tag}",
                    "largest_tolerance_mm" in rep and rep["largest_tolerance_mm"] is None,
                    rep.get("largest_tolerance_mm", "absent"),
                ),
                (f"volume{tag}", near(measure(r)["volume"], 1000, 1e-12), measure(r)["volume"]),
                (f"faces{tag}", measure(r)["faces"] == 6, measure(r)["faces"]),
            ]
    return out


def cr7():
    out = []
    for key in ("short_edge_mm", "sliver_mm"):
        r, _ = repaired("s8_box_closed.step", gap_mm=0.01, **{key: 1.0})
        p = r.get("params") or {}
        tol = p.get("tolerance_mm")
        out += [
            (f"{key} unsupported", refusal(r) == ("CAD_REPAIR", "unsupported"), outcome(r)),
            (
                f"{key} params",
                p.get("key") == key and p.get("value") == 1.0 and isinstance(tol, float) and 0 < tol < 1,
                {k: p.get(k) for k in ("key", "value", "tolerance_mm")},
            ),
        ]
    return out


def cr9():
    _, lst = listing("s8_square_open_solid.step")
    sol = lst["solids"][0]
    out = [
        ("listed open_solid", sol.get("open_kind") == "open_solid", sol.get("open_kind")),
        ("free_edges 4", sol.get("free_edges") == 4, sol.get("free_edges")),
        ("repairable_at null", sol.get("repairable_at_mm") is None, sol.get("repairable_at_mm")),
    ]
    r, _ = repaired("s8_square_open_solid.step", gap_mm=0.01, patch_holes=True)
    p = r.get("params") or {}
    limit = 1e-9 * (10 * math.sqrt(2)) ** 3
    v = p.get("volume_mm3")
    out += [
        ("refused invalid", refusal(r) == ("CAD_REPAIR", "invalid"), outcome(r)),
        ("checks volume", "volume" in (p.get("checks") or []), p.get("checks")),
        ("volume_mm3", v is None or abs(v) <= limit, v),
    ]
    return out


def cr10():
    out = []
    for name in ("s8_square_surface.step", "s8_box_surface.step"):
        d, lst = imported(name, [{"op": "repair", "gap_mm": 0.01, "patch_holes": True}])
        sol = lst["solids"][0]
        r = call(W, d.json())
        out += [
            (f"{name} listed surface_model", sol.get("open_kind") == "surface_model", sol.get("open_kind")),
            (f"{name} import open", refusal(r) == ("CAD_IMPORT", "open"), outcome(r)),
            (f"{name} at the import", r.get("path") == "/commands/0", r.get("path")),
        ]
    return out


# ------------------------------------------------------------------ documents


def plate_cd():
    """CD1-CD10's plate: the outline with its chamfered corner, the holes, the blind hole and the fillets."""
    d = Doc("plate")
    s = d.sketch("XY", polygons=[[(0, 0), (59, 0), (60, 1), (60, 40), (0, 40)]])
    e, b = d.extrude(s, 5)
    side = {k: f"{b}/{e}/{s}/side/{ln}" for k, ln in enumerate(d.lines_of[s])}
    for rad, (i, j) in ((1.0, (4, 0)), (3.0, (3, 4)), (0.5, (2, 3))):
        d.add(
            {"op": "fillet", "body": b, "radius": rad, "edges": [{"id": d.id("e"), "faces": [side[i], side[j]]}]},
            "fillet",
        )
    top = d.workplane(5)
    for dia, c in ((2.0, (10, 10)), (4.0, (25, 10)), (8.0, (45, 20))):
        hs = d.sketch(top, points=[c])
        d.add({"op": "hole", "sketch": hs, "body": b, "diameter": dia, "depth": "through"}, "hole")
    hs = d.sketch(top, points=[(10, 30)])
    d.add({"op": "hole", "sketch": hs, "body": b, "diameter": 3.0, "depth": 2.0}, "hole")
    return d, b


def groups_of(reply):
    return (body(reply).get("defeatures") or [{}])[-1].get("groups")


def kinds(groups):
    return sorted((g.get("kind"), round(g.get("size_mm"), 9), g.get("kept")) for g in groups or [])


def defeatured(**sizes):
    d, b = plate_cd()
    base = call(W, d.json())
    d.add({"op": "defeature", "body": b, **sizes}, "defeature")
    return base, call(W, d.json()), d


def cd_case(cid, sizes, want_groups, want_volume):
    base, r, _ = defeatured(**sizes)
    out = [("plate builds", bool(base.get("ok")), outcome(base))]
    if base.get("ok"):
        out.append(
            (
                "plate volume V0",
                near(measure(base)["volume"], C["CD1"]["setup"]["body"]["volume_mm3"]),
                measure(base)["volume"],
            )
        )
    out.append(("defeature replays", bool(r.get("ok")), outcome(r)))
    if r.get("ok"):
        g = groups_of(r)
        out += [
            ("groups", kinds(g) == sorted(want_groups), kinds(g)),
            ("volume", near(measure(r)["volume"], want_volume), measure(r)["volume"]),
        ]
    return out, r


def cd1():
    e = C["CD1"]["expect"]
    return cd_case(
        "CD1",
        {"holes_mm": 5},
        [("hole", 2.0, False), ("hole", 4.0, False), ("hole", 3.0, False)],
        e["volume_mm3"]["value"],
    )[0]


def cd2():
    e = C["CD2"]["expect"]
    out, r = cd_case(
        "CD2", {"fillets_mm": 1}, [("fillet", 1.0, False), ("fillet", 0.5, False)], e["volume_mm3"]["value"]
    )
    if r.get("ok"):
        p = (body(r).get("defeatures") or [{}])[-1].get("params")
        out.append(("params", p == {"tangent_deg": 0.5, "axis_point": 0.5}, p))
    return out


def cd3():
    e = C["CD3"]["expect"]
    out, _ = cd_case(
        "CD3",
        {"chamfers_mm": 1.5},
        [("chamfer", round(math.sqrt(2), 9), False)],
        e["chamfers_mm 1.5"]["volume_mm3"]["value"],
    )
    out2, _r = cd_case("CD3", {"chamfers_mm": 1.4}, [], e["chamfers_mm 1.4"]["volume_mm3"]["value"])
    return out + [(f"1.4 {w}", ok, g) for w, ok, g in out2[2:]]


def cd4():
    e = C["CD4"]["expect"]
    _base, r, _ = defeatured(holes_mm=10, fillets_mm=5, chamfers_mm=2)
    out = [("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        m, g = measure(r), groups_of(r)
        count = {}
        for x in g or []:
            count[x["kind"]] = count.get(x["kind"], 0) + 1
        out += [
            ("groups", count == {"hole": 4, "fillet": 3, "chamfer": 1}, count),
            ("none kept", all(not x.get("kept") for x in g or []), None),
            ("faces 6", m["faces"] == 6, m["faces"]),
            ("volume", near(m["volume"], 12000), m["volume"]),
            ("area", near(m["area"], e["area_mm2"]["value"]), m["area"]),
            ("bbox", m["bbox"] == {"min": [0, 0, 0], "max": [60, 40, 5]}, m["bbox"]),
        ]
    return out


def cd5():
    base, _r0, d = defeatured(holes_mm=10, fillets_mm=5, chamfers_mm=2)
    if not base.get("ok"):
        return [("plate builds", False, outcome(base))]
    wall = [
        f["reference"]
        for f in body(base)["face_table"]
        if f.get("surface") == "cylinder"
        and "hole" in (f.get("reference") or "")
        and abs((f.get("area_mm2") or 0) - PI * 4 * 5) < 1e-6
    ]
    d.d["commands"][-1]["keep"] = wall
    r = call(W, d.json())
    out = [("4 mm wall found", len(wall) >= 1, wall), ("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        g = [x for x in groups_of(r) or [] if x.get("kept")]
        out += [
            ("kept group", [(x["kind"], x["size_mm"]) for x in g] == [("hole", 4.0)], g),
            ("volume", near(measure(r)["volume"], C["CD5"]["expect"]["volume_mm3"]["value"]), measure(r)["volume"]),
        ]
    return out


def cd6():
    d = Doc("boss")
    s = d.sketch("XY", polygons=[[(0, 0), (20, 0), (20, 20), (0, 20)]])
    _e, b = d.extrude(s, 5)
    top = d.workplane(5)
    cs = d.sketch(top, circles=[((10, 10), 1.5)])
    d.extrude(cs, 2, operation="join", body=b)
    hs = d.sketch(top, points=[(5, 5)])
    d.add({"op": "hole", "sketch": hs, "body": b, "diameter": 2.0, "depth": "through"}, "hole")
    base = call(W, d.json())
    d.add({"op": "defeature", "body": b, "holes_mm": 5}, "defeature")
    r = call(W, d.json())
    out = [("builds", bool(base.get("ok")), outcome(base))]
    if base.get("ok"):
        out.append(
            ("V0", near(measure(base)["volume"], C["CD6"]["setup"]["body"]["volume_mm3"]), measure(base)["volume"])
        )
    out.append(("replays", bool(r.get("ok")), outcome(r)))
    if r.get("ok"):
        out += [
            ("groups", kinds(groups_of(r)) == [("hole", 2.0, False)], kinds(groups_of(r))),
            ("volume", near(measure(r)["volume"], C["CD6"]["expect"]["volume_mm3"]["value"]), measure(r)["volume"]),
        ]
    return out


def cd7():
    return cd_case("CD7", {"holes_mm": 0.5}, [], C["CD7"]["expect"]["volume_mm3"]["value"])[0]


def cd8():
    out = []
    for sizes, want in (
        ({}, "CAD_SCHEMA"),
        ({"holes_mm": 0}, "CAD_RANGE"),
        ({"holes_mm": 80}, "CAD_RANGE"),
        ({"holes_mm": 72}, None),
    ):
        _, r, _ = defeatured(**sizes)
        out.append((f"{sizes or '{}'}", (r.get("ok") is True) if want is None else r.get("code") == want, outcome(r)))
    return out


def countersunk():
    d = Doc("countersunk")
    s = d.sketch("XY", polygons=[[(0, 0), (20, 0), (20, 20), (0, 20)]])
    _e, b = d.extrude(s, 5)
    top = d.workplane(5)
    for dia, c in ((2.0, (5, 5)), (4.0, (10, 10))):
        hs = d.sketch(top, points=[c])
        d.add({"op": "hole", "sketch": hs, "body": b, "diameter": dia, "depth": "through"}, "hole")
    wp = d.id("wp")
    # a plane through the 4 mm hole's axis: sketch x along world z, sketch y along world x
    d.d["workplanes"].append(
        {"id": wp, "origin": [10.0, 10.0, 0.0], "x_axis": [0.0, 0.0, 1.0], "normal": [0.0, 1.0, 0.0]}
    )
    sk = d.sketch(wp, polygons=[[(5, 2), (5, 3), (4, 2)]])
    cmd = d.d["commands"][-1]
    pts = cmd["points"]
    a0, a1 = d.id("p"), d.id("p")
    cmd["points"] += [{"id": a0, "xy": [0.0, 0.0]}, {"id": a1, "xy": [6.0, 0.0]}]
    cmd["constraints"] += [
        {"id": d.id("k"), "kind": "fixed", "point": a0},
        {"id": d.id("k"), "kind": "fixed", "point": a1},
    ]
    axis = d.id("l")
    cmd["lines"].append({"id": axis, "start": a0, "end": a1, "construction": True})
    d.d["commands"].append(
        {
            "op": "revolve",
            "id": d.id("revolve"),
            "sketch": sk,
            "body": b,
            "operation": "cut",
            "axis": axis,
            "angle": 360,
            "flip": False,
        }
    )
    del pts
    return d, b


def cd11():
    c = C["CD11"]
    d, b = countersunk()
    base = call(W, d.json())
    out = [("builds", bool(base.get("ok")), outcome(base))]
    if not base.get("ok"):
        return out
    out.append(("V0", near(measure(base)["volume"], c["setup"]["body"]["volume_mm3"]), measure(base)["volume"]))
    d.add({"op": "defeature", "body": b, "holes_mm": 5}, "defeature")
    r = call(W, d.json())
    p = r.get("params") or {}
    failed = p.get("failed") or []
    out += [
        ("refused kernel", refusal(r) == ("CAD_DEFEATURE", "kernel"), outcome(r)),
        (
            "failed is the 4 mm group only",
            [(f.get("kind"), f.get("size_mm")) for f in failed] == [("hole", 4.0)],
            [(f.get("kind"), f.get("size_mm")) for f in failed],
        ),
        ("complete true", p.get("complete") is True, p.get("complete")),
    ]
    if failed:
        d.d["commands"][-1]["keep"] = list(failed[0].get("faces") or [])
        r2 = call(W, d.json())
        out.append(("with keep replays", bool(r2.get("ok")), outcome(r2)))
        if r2.get("ok"):
            out += [
                ("groups", kinds(groups_of(r2)) == [("hole", 2.0, False), ("hole", 4.0, True)], kinds(groups_of(r2))),
                (
                    "volume",
                    near(
                        measure(r2)["volume"], c["expect"]["holes_mm 5, keep the failed faces"]["volume_mm3"]["value"]
                    ),
                    measure(r2)["volume"],
                ),
            ]
    return out


def cd10():
    _, r1, _ = defeatured(holes_mm=5, fillets_mm=1)
    _, r2, _ = defeatured(holes_mm=5, fillets_mm=1)
    return [
        ("replays", bool(r1.get("ok")), outcome(r1)),
        ("deterministic", r1.get("ok") and r1["bodies"] == r2["bodies"], None),
    ]


def re8():
    out = []
    for enc, want, reason in (
        ({"shape": "box", "around": [], "margin": 5}, "CAD_ENCLOSURE", "empty"),
        ({"shape": "box", "around": ["plate"], "margin": -1}, "CAD_RANGE", None),
        ({"shape": "box", "around": ["plate"], "margin": 2e6}, "CAD_RANGE", None),
    ):
        r, _, _ = enclosure(enc)
        p = r.get("params") or {}
        ok = r.get("code") == want and (reason is None or p.get("reason") == reason)
        if want == "CAD_RANGE" and enc["margin"] > 0:
            ok = ok and p.get("limit_mm") == 1e6
        out.append((f"margin {enc['margin']} around {enc['around']}", ok, (outcome(r), p)))
    return out


def rc1():
    d = Doc("hollow")
    for radius, op in ((10.0, "new"), (6.0, "cut")):
        s = d.sketch("ZX", arcs=[((0, 0), (-radius, 0), (radius, 0), "y")])
        # close the half disc along the axis: the line from the arc's end back to its start
        sk = d.d["commands"][-1]
        pts = sk["points"]
        sk["lines"].append({"id": d.id("l"), "start": pts[2]["id"], "end": pts[1]["id"]})
        axis = d.id("l")
        sk["lines"].append({"id": axis, "start": pts[1]["id"], "end": pts[2]["id"], "construction": True})
        rid = d.id("revolve")
        cmd = {
            "op": "revolve",
            "id": rid,
            "sketch": s,
            "body": "body_h" if op == "cut" else d.id("body"),
            "operation": op,
            "axis": axis,
            "angle": 360,
            "flip": False,
        }
        if op == "new":
            hb = cmd["body"]
        else:
            cmd["body"] = hb
        d.d["commands"].append(cmd)
    base = call(W, d.json())
    out = [("hollow sphere builds", bool(base.get("ok")), outcome(base))]
    if base.get("ok"):
        out.append(
            (
                "from volume",
                near(measure(base)["volume"], C["RC1"]["expect"]["from_volume_mm3"]["value"]),
                measure(base)["volume"],
            )
        )
    cb = d.id("body")
    d.add({"op": "cavity", "body": cb, "from": hb}, "cavity")
    r = call(W, d.json())
    out.append(("cavity replays", bool(r.get("ok")), outcome(r)))
    if r.get("ok"):
        cav = next(x for x in r["bodies"] if x["id"] == cb)
        out.append(
            (
                "cavity volume 288 pi",
                near(cav["measure"]["volume"], C["RC1"]["expect"]["volume_mm3"]["value"]),
                cav["measure"]["volume"],
            )
        )
        walls = [f.get("reference") for f in cav["face_table"]]
        out.append(("walls named <cavity>/wall/<n>", walls and all("/wall/" in (w or "") for w in walls), walls))
    return out


def studio_client():
    from fastapi.testclient import TestClient
    from simcase.studio import app

    return TestClient(app)


def heat_run(doc, h_mm):
    return studio_client().post("/api/model3d/cad/heat", json={"doc": doc, "h_mm": h_mm}).json()


def outward(reply, face):
    v = ((reply.get("record") or {}).get("values") or {}).get("outward_w") or {}
    return v.get(face)


def cr8():
    if not build.MODE["studio"]:
        return [("heat run needs the Studio route", False, "run with --studio")]
    d, _ = imported("s8_box_open_top.step", [{"op": "repair", "gap_mm": 0.01, "patch_holes": True}])
    d.d["materials"] = [{"id": "mat90", "name": "k10", "thermal_conductivity": 10.0}]
    d.d["bodies"] = [{"body": "body3", "material": "mat90"}]
    d.d["conditions"] = [
        {
            "id": "bc91",
            "kind": "fixed_temperature",
            "kelvin": 400.0,
            "faces": ["body3/repair4/patch/0"],
            "unresolved": [],
        },
        {
            "id": "bc92",
            "kind": "fixed_temperature",
            "kelvin": 300.0,
            "faces": ["body3/import2/face/154"],
            "unresolved": [],
        },
    ]
    d.d["next_id"] = 93
    r = heat_run(d.json(), 2.5)
    out = [("heat run", bool(r.get("ok")), (r.get("code"), r.get("refused")))]
    if r.get("ok"):
        hot, cold = outward(r, "body3/repair4/patch/0"), outward(r, "body3/import2/face/154")
        out += [("patch face flow -10 W", near(hot, -10.0), hot), ("bottom face flow +10 W", near(cold, 10.0), cold)]
    return out


def re6():
    if not build.MODE["studio"]:
        return [("meshing needs the Studio route", False, "run with --studio")]
    d, b = plate_re()
    eb = d.id("body")
    d.add({"op": "enclosure", "body": eb, "shape": "box", "around": [b], "margin": 5, "subtract": False}, "enclosure")
    r = call(W, d.json())
    out = [("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        reg = next(x for x in r["bodies"] if x["id"] == eb)
        out.append(("volume 9000", near(reg["measure"]["volume"], 9000), reg["measure"]["volume"]))
    m = studio_client().post("/api/model3d/cad/mesh", json={"doc": d.json(), "h_mm": 2.0}).json()
    out.append(
        (
            "mesh refused overlap",
            not m.get("ok") and "overlap" in json.dumps(m.get("params") or {}) + str(m.get("refused")),
            (m.get("code"), m.get("params"), m.get("refused")),
        )
    )
    return out


def re9():
    if not build.MODE["studio"]:
        return [("heat run needs the Studio route", False, "run with --studio")]
    d, b = plate_re()
    eb = d.id("body")
    eid = d.add(
        {
            "op": "enclosure",
            "body": eb,
            "shape": "box",
            "around": [b],
            "margin": {"x": [0, 0], "y": [0, 0], "z": [0, 5]},
        },
        "enclosure",
    )
    cap = next(c for c in d.d["commands"] if c["op"] == "extrude")
    bottom = f"{b}/{cap['id']}/{cap['sketch']}/start"
    d.d["materials"] = [
        {"id": "mat90", "name": "k10", "thermal_conductivity": 10.0},
        {"id": "mat91", "name": "k1", "thermal_conductivity": 1.0},
    ]
    d.d["bodies"] = [{"body": b, "material": "mat90"}, {"body": eb, "material": "mat91"}]
    d.d["conditions"] = [
        {"id": "bc92", "kind": "fixed_temperature", "kelvin": 400.0, "faces": [bottom], "unresolved": []},
        {"id": "bc93", "kind": "fixed_temperature", "kelvin": 300.0, "faces": [f"{eb}/{eid}/z_high"], "unresolved": []},
    ]
    d.d["next_id"] = 94
    rep = call(W, d.json())
    out = [("replays", bool(rep.get("ok")), outcome(rep))]
    if rep.get("ok"):
        reg = next(x for x in rep["bodies"] if x["id"] == eb)
        out += [
            ("region 1000 mm3", near(reg["measure"]["volume"], 1000), reg["measure"]["volume"]),
            ("one contact", len(rep.get("contacts") or []) == 1, rep.get("contacts")),
        ]
    r = heat_run(d.json(), 1.25)
    out.append(("heat run", bool(r.get("ok")), (r.get("code"), r.get("refused"))))
    if r.get("ok"):
        want = C["RE9"]["expect"]["heat_flow_W"]["value"]
        q = outward(r, bottom)
        out.append(("flow 3.636364 W", near(-q if q else q, want), q))
    return out


def cd9():
    if not build.MODE["studio"]:
        return [("heat run needs the Studio route", False, "run with --studio")]
    out = []
    flows = {}
    for tag, sizes in (("full", None), ("defeatured", {"holes_mm": 10, "fillets_mm": 5, "chamfers_mm": 2})):
        d, b = plate_cd()
        if sizes:
            d.add({"op": "defeature", "body": b, **sizes}, "defeature")
        e = next(c for c in d.d["commands"] if c["op"] == "extrude")
        lines = d.lines_of[e["sketch"]]
        x0 = f"{b}/{e['id']}/{e['sketch']}/side/{lines[4]}"
        x60 = f"{b}/{e['id']}/{e['sketch']}/side/{lines[2]}"
        d.d["materials"] = [{"id": "mat90", "name": "k10", "thermal_conductivity": 10.0}]
        d.d["bodies"] = [{"body": b, "material": "mat90"}]
        d.d["conditions"] = [
            {"id": "bc91", "kind": "fixed_temperature", "kelvin": 400.0, "faces": [x0], "unresolved": []},
            {"id": "bc92", "kind": "fixed_temperature", "kelvin": 300.0, "faces": [x60], "unresolved": []},
        ]
        d.d["next_id"] = d.n + 100
        r = heat_run(d.json(), 2.0)
        out.append((f"{tag} heat run", bool(r.get("ok")), (r.get("code"), r.get("refused"))))
        if r.get("ok"):
            unresolved = [
                c for c in (r.get("record") or {}).get("document", {}).get("conditions", []) if c.get("unresolved")
            ]
            out.append((f"{tag} faces resolve", not unresolved, unresolved))
            flows[tag] = -(outward(r, x0) or float("nan"))
    if "defeatured" in flows:
        out.append(
            (
                "defeatured 3.3333 W",
                near(flows["defeatured"], C["CD9"]["expect"]["defeatured_heat_flow_W"]["value"]),
                flows["defeatured"],
            )
        )
    if len(flows) == 2:
        out.append(("full plate below it", 0 < flows["full"] < flows["defeatured"], flows))
    return out


def re4():
    r, _, _ = enclosure({"shape": "cylinder", "around": ["plate"], "axis": "x",
                            "margin": {"radial": 0, "axial": [0, 0]}})
    p = r.get("params") or {}
    return [("refused pieces", refusal(r) == ("CAD_ENCLOSURE", "pieces"), outcome(r)),
            ("count 4", p.get("count") == 4, p.get("count")),
            ("bodies the plate's", isinstance(p.get("bodies"), list) and len(p["bodies"]) == 1, p.get("bodies"))]


def cr11():
    out = []
    for name, g in (("s8_box_shift_0p2.step", 0.2), ("s8_box_shift_0p3.step", 0.3)):
        _, lst = listing(name)
        sol = lst["solids"][0]
        est = sol.get("repairable_at_mm")
        listed_ok = sol.get("open_kind") == "open_solid" and sol.get("free_edges") == 8
        out += [(f"{g} listed", listed_ok, sol.get("free_edges")),
                (f"{g} estimate", est is not None and g - 1e-12 <= est <= g + 1e-6 + 1e-12, est)]   # rounded up to 1e-6
        r, _ = repaired(name, gap_mm=est)
        out.append((f"{g} replays", bool(r.get("ok")), outcome(r)))
        if r.get("ok"):
            m, rep = measure(r), body(r)["repairs"][0]
            tol = rep.get("largest_tolerance_mm")
            out += [(f"{g} volume", near(m["volume"], 1000 + 100 * g), m["volume"]),
                    (f"{g} area", near(m["area"], 600 + 40 * g), m["area"]),
                    (f"{g} faces 6", m["faces"] == 6, m["faces"]),
                    (f"{g} method extend", rep.get("method") == "extend", rep.get("method")),
                    (f"{g} nothing excused", rep.get("tolerance_excused") is False, rep.get("tolerance_excused")),
                    (f"{g} tolerance", tol is None or tol <= 1e-3, tol)]
    return out


def plate_re():
    d = Doc("plate")
    _e, b = d.box(0, 0, 20, 10, 0, 5)
    return d, b


def enclosure(enc, bodies=None):
    d, b = plate_re()
    if bodies:
        bodies(d)
    eb = d.id("body")
    enc = dict(enc)
    if enc.get("around") == ["plate"]:
        enc["around"] = [b]
    eid = d.add({"op": "enclosure", "body": eb, **enc}, "enclosure")
    return call(W, d.json()), eb, eid


def bbox(m):
    return [m["bbox"]["min"], m["bbox"]["max"]]


def re_simple(cid, enc, bodies=None):
    e = C[cid]["expect"]
    r, eb, eid = enclosure(enc, bodies)
    out = [("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        reg = next(x for x in r["bodies"] if x["id"] == eb)
        m = reg["measure"]
        out.append(("volume", near(m["volume"], e["volume_mm3"]["value"]), m["volume"]))
        if "bbox_mm" in e:
            want = e["bbox_mm"]["value"]
            got = bbox(m)
            out.append(
                ("bbox", all(abs(g - w) <= e["bbox_mm"]["abs"] for a, b_ in zip(got, want) for g, w in zip(a, b_)), got)
            )
        if "outer_faces" in e:
            refs = sorted(
                f["reference"].rsplit("/", 1)[1]
                for f in reg["face_table"]
                if (f.get("reference") or "").startswith(f"{eb}/{eid}/")
            )
            out.append(("outer refs", refs == sorted(e["outer_faces"]["refs"]), refs))
            if "area_mm2" in e["outer_faces"]:
                a = sum(
                    f["area_mm2"] for f in reg["face_table"] if (f.get("reference") or "").startswith(f"{eb}/{eid}/")
                )
                out.append(("outer area", near(a, e["outer_faces"]["area_mm2"]["value"]), a))
        if "area_mm2" in e:
            out.append(("area", near(m["area"], e["area_mm2"]["value"]), m["area"]))
    return out


def ra(cid):
    """RA: an assembly of the fixture plate (or the rod) with a regions enclosure."""
    case = C[cid]
    e = case["expect"]
    part = Doc("part")
    if "rod" in case["setup"]["parts"]["partdef1"]:
        s = part.sketch("XY", circles=[((0, 0), 5.0)])
        part.extrude(s, 20)
    else:
        part.box(0, 0, 20, 10, 0, 5)
    pj = part.json()
    pd = {
        "id": "partdef1",
        "name": "part",
        "next_id": pj["next_id"],
        "files": [],
        "workplanes": pj["workplanes"],
        "commands": pj["commands"],
    }
    regions = [dict(x) for x in case["setup"]["regions"]]
    doc = {
        "format": "openphysics-cad",
        "version": 16,
        "kind": "assembly",
        "name": cid,
        "unit": "mm",
        "next_id": 20,
        "parts": [pd],
        "instances": [
            {"id": i["instance"], "part": "partdef1", **({"placement": i["placement"]} if "placement" in i else {})}
            for i in case["setup"]["instances"]
        ],
        "constraints": [],
        "regions": [
            {"op": "enclosure", "id": "enclosure12", "body": "body13", **{k: v for k, v in x.items() if k != "op"}}
            for x in regions
        ],
        "materials": [],
        "bodies": [],
        "interfaces": [],
        "conditions": [],
        "studies": [],
    }
    r = call(W, doc)
    out = [("replays", bool(r.get("ok")), outcome(r))]
    if r.get("ok"):
        reg = [x for x in r["bodies"] if x["id"].endswith("body13")]
        out.append(("region body", len(reg) == 1, [x["id"] for x in r["bodies"]]))
        if reg:
            m = reg[0]["measure"]
            out.append(("volume", near(m["volume"], e["volume_mm3"]["value"]), m["volume"]))
            want = e["bbox_mm"]["value"]
            out.append(
                (
                    "bbox",
                    all(abs(g - w) <= e["bbox_mm"]["abs"] for a, b_ in zip(bbox(m), want) for g, w in zip(a, b_)),
                    bbox(m),
                )
            )
    return out, r, doc


def hollow_sphere(d, R=10.0, r=6.0):
    s = d.sketch("XZ", polygons=[], arcs=[((0, 0), (0, -R), (0, R), "x")])
    return s


def rc2():
    d = Doc("voids")
    _e, b = d.box(0, 0, 30, 20, 0, 10)
    wp = d.workplane(3)
    for x0, x1 in ((4, 8), (16, 22)):
        s = d.sketch(wp, polygons=[[(x0, 8), (x1, 8), (x1, 12), (x0, 12)]])
        d.extrude(s, 4, operation="cut", body=b)
    out = []
    vols = []
    for void in (None, 1, 2):
        dd = Doc()
        dd.d = json.loads(json.dumps(d.d))
        dd.n = d.n
        cb = dd.id("body")
        cmd = {"op": "cavity", "body": cb, "from": b}
        if void is not None:
            cmd["void"] = void
        dd.add(cmd, "cavity")
        r = call(W, dd.json())
        tag = "default" if void is None else f"void {void}"
        if void == 2:
            p = r.get("params") or {}
            out.append(
                (
                    tag,
                    refusal(r) == ("CAD_CAVITY", "void") and p.get("void") == 2 and p.get("count") == 2,
                    (outcome(r), p),
                )
            )
        else:
            out.append((tag + " replays", bool(r.get("ok")), outcome(r)))
            if r.get("ok"):
                cav = next(x for x in r["bodies"] if x["id"] == cb)
                vols.append(cav["measure"]["volume"])
                out.append((tag + " walls 6", cav["measure"]["faces"] == 6, cav["measure"]["faces"]))
    if len(vols) == 2:
        out += [("volumes 64 and 96", sorted(round(v, 6) for v in vols) == [64.0, 96.0], vols)]
    return out


def rc3():
    d, b = plate_re()
    d.add({"op": "cavity", "body": d.id("body"), "from": b}, "cavity")
    r = call(W, d.json())
    return [("refused none", refusal(r) == ("CAD_CAVITY", "none"), outcome(r))]


CASES = {
    "IO1": io1,
    "IO2": lambda: io_case("IO2"),
    "IO3": lambda: io_case("IO3"),
    "IO4": lambda: io_case("IO4"),
    "IO5": io5,
    "IO6": lambda: io_case("IO6"),
    "CR1": cr1,
    "CR2": cr2,
    "CR3": cr3,
    "CR4": cr4,
    "CR5": cr5,
    "CR6": cr6,
    "CR7": cr7,
    "CR9": cr9,
    "CR10": cr10, "CR11": cr11,
    "CD1": cd1,
    "CD2": cd2,
    "CD3": cd3,
    "CD4": cd4,
    "CD5": cd5,
    "CD6": cd6,
    "CD7": cd7,
    "CD8": cd8,
    "CD10": cd10,
    "CD11": cd11,
    "RE1": lambda: re_simple("RE1", {"shape": "box", "around": ["plate"], "margin": 5}),
    "RE2": lambda: re_simple(
        "RE2", {"shape": "box", "around": ["plate"], "margin": {"x": [1, 2], "y": [3, 4], "z": [0, 5]}}
    ),
    "RE3": lambda: re_simple(
        "RE3", {"shape": "cylinder", "around": ["plate"], "axis": "z", "margin": {"radial": 2, "axial": [1, 1]}}
    ),
    "RE4": re4,
    "RE5": lambda: re_simple("RE5", {"shape": "sphere", "around": ["plate"], "margin": 1}),
    "RE7": lambda: re_simple(
        "RE7", {"shape": "box", "around": "all", "margin": 2}, bodies=lambda d: d.box(30, 0, 35, 5, 0, 5)
    ),
    "RA1": lambda: ra("RA1")[0],
    "RA1b": lambda: ra("RA1b")[0],
    "RA2": lambda: ra("RA2")[0],
    "RA2b": lambda: ra("RA2b")[0],
    "RC1": rc1,
    "RC2": rc2,
    "RC3": rc3,
    "RE8": re8,
    "CR8": cr8,
    "RE6": re6,
    "RE9": re9,
    "CD9": cd9,
}
NOT_YET = {}


def run_case(cid):
    """(status, seconds, checks) of one case: pass, fail, error, or not run."""
    if cid not in CASES:
        return "not run", 0.0, [("not run", False, NOT_YET.get(cid, "no function"))]
    t = time.perf_counter()
    try:
        checks = CASES[cid]()
        status = "pass" if checks and all(ok for _, ok, _ in checks) else "fail"
    except Exception as ex:  # noqa: BLE001 - a builder error is reported, not raised
        checks, status = [("runner", False, f"{type(ex).__name__}: {ex}")], "error"
    return status, round(time.perf_counter() - t, 2), checks


def main(argv):
    worker, out = argv[0], argv[1]
    only = {a for a in argv[2:] if a != "--studio"}
    configure(worker, "--studio" in argv)
    results = {}
    for cid in [c["id"] for c in CORPUS["cases"]]:
        if only and cid not in only:
            continue
        status, seconds, checks = run_case(cid)
        results[cid] = {
            "status": status,
            "s": seconds,
            "checks": [{"what": w, "ok": bool(ok), "got": g} for w, ok, g in checks],
        }
        bad = [f"{w}={g}" for w, ok, g in checks if not ok]
        print(f"{cid:5s} {status:6s} {seconds:6.1f}s  " + "; ".join(bad)[:400], flush=True)
    Path(out).write_text(json.dumps(results, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
