# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 7a corpus (cad_assembly_cases.json) recomputed from its closed forms and its stored placements:
each expected value follows from contract version 13 and the cases' own numbers, independently of any
implementation of version 13. Registered cases are not run here; the runner wires them."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_assembly_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
M = CORPUS["materials"]
PLATE = np.array([[x, y, z] for x in (0.0, 20.0) for y in (0.0, 10.0) for z in (0.0, 5.0)])


def rotation(axis, angle_deg):
    """The right-handed turn of contract version 13 section 4 (Rodrigues), the axis normalized."""
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    t = math.radians(angle_deg)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(t) * k + (1 - math.cos(t)) * k @ k


def exact_rotation(axis, angle_deg):
    """Section 4: whole multiples of 90 degrees about x, y or z have entries exactly 0, 1 or -1."""
    r = rotation(axis, angle_deg)
    assert angle_deg % 90 == 0 and sum(1 for c in axis if c) == 1
    return np.round(r)


def placed(points, placement, exact=False):
    p = np.asarray(points, float)
    if placement and "rotation" in placement:
        rot = placement["rotation"]
        r = exact_rotation(rot["axis"], rot["angle"]) if exact else rotation(rot["axis"], rot["angle"])
        p = p @ r.T
    if placement and "translation" in placement:
        p = p + np.asarray(placement["translation"], float)
    return p


def steps(cid, op):
    return [s for s in CASES[cid]["steps"] if s["op"] == op]


def instances(cid):
    return {s["instance"]: s.get("placement") for s in steps(cid, "add_instance")}


def expect(cid, quantity, label=None, **match):
    out = []
    for s in CASES[cid]["steps"]:
        if s["op"] == "run" and (label is None or s["label"] == label):
            out += [e for e in s["expect"] if e["quantity"] == quantity
                    and all(e.get(k) == v for k, v in match.items())]
    return out


def test_ids_steps_parts_and_fixtures():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids)) == 32
    for c in CORPUS["cases"]:
        assert c["status"] in ("registered", "wired")
        assert set(c["parts"].values()) <= set(CORPUS["fixtures"]), c["id"]
        assert {s["op"] for s in c["steps"]} <= set(CORPUS["steps"]) | {"set_condition"}, c["id"]
        assert set(c["criteria"]) <= {int(k) for k in CORPUS["criteria"]}
        for s in steps(c["id"], "add_instance"):
            assert s["part"] in c["parts"], (c["id"], s)
    assert steps("AS1", "add_instance")[0].get("placement") is None   # the identity is no placement


def test_placed_instances_do_not_touch_where_the_case_says_apart():
    """AS1, AS2, AS19, AS19b and AS20 place instances apart: their bounding boxes are at least 5 mm apart."""
    for cid in ("AS1", "AS2", "AS19", "AS19b", "AS20"):
        boxes = [(p.min(0), p.max(0)) for p in (placed(PLATE, pl, cid == "AS20") for pl in instances(cid).values())]
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                gap = np.max(np.maximum(boxes[i][0] - boxes[j][1], boxes[j][0] - boxes[i][1]))
                assert gap >= 5.0, (cid, i, j, gap)


def test_as1_volume_area_and_box():
    (box,) = expect("AS1", "bounding_box_mm")
    pts = np.vstack([placed(PLATE, pl) for pl in instances("AS1").values()])
    assert np.allclose([pts.min(0), pts.max(0)], box["value"], rtol=0, atol=1e-12)
    assert expect("AS1", "body_volume_mm3")[0]["value"] == 20 * 10 * 5
    assert expect("AS1", "instance_boundary_area_mm2")[0]["value"] == 2 * (20 * 10 + 20 * 5 + 10 * 5)


def test_as2_normals_and_centroids_follow_the_placement():
    pl = instances("AS2")["inst2"]
    r = rotation(pl["rotation"]["axis"], pl["rotation"]["angle"])
    want = {"side/right": ((1, 0, 0), (20, 5, 2.5), 50.0), "side/top": ((0, 1, 0), (10, 10, 2.5), 100.0)}
    for side, (n, c, area) in want.items():
        face = f"inst2:body3/extrude2/sketch1/{side}"
        (en,) = expect("AS2", "face_normal", face=face)
        (ec,) = expect("AS2", "face_centroid_mm", face=face)
        (ea,) = expect("AS2", "face_area_mm2", face=face)
        assert np.allclose(en["value"], r @ np.array(n, float), rtol=0, atol=1e-15)
        assert np.allclose(ec["value"], placed([c], pl)[0], rtol=0, atol=1e-12)
        assert ea["value"] == area


def test_as20_turns_by_90_degrees_are_exact():
    for e in expect("AS20", "body_bounding_box_mm"):
        pl = instances("AS20")[e["body"].split(":")[0]]
        p = placed(PLATE, pl, exact=True)
        assert e["exact"] and [p.min(0).tolist(), p.max(0).tolist()] == e["value"], e
        float_turn = placed(PLATE, pl)
        assert np.allclose(float_turn, p, rtol=0, atol=1e-14)        # the float turn only rounds


def test_as3_flux_and_tension():
    k, q_flux, length, area = M["thermal_conductivity"], 1e4, 5e-3, 200e-6
    (top,) = expect("AS3", "summary", name="bodies/inst2:body3/maximum_k")
    assert top["value"] == 300 + q_flux * length / k == 305.0
    (start,) = expect("AS3", "summary", name="conditions_w@inst2:body3/extrude2/sketch1/start")
    assert start["value"] == q_flux * area                  # out of the solid (version 6): the held face
    f, e = 1e4, M["young_modulus"]
    (work,) = expect("AS3", "summary", name="load_work_j")
    assert math.isclose(work["value"], f * f * length / (e * area), rel_tol=1e-15)
    (vm,) = expect("AS3", "summary", name="bodies/inst2:body3/max_von_mises_pa")
    assert vm["value"] == f / area and vm["tol"]["abs"] == 1e-9 * f / area


def series(k_bottom, k_top, area_m2, length_m=5e-3, dt=100.0):
    r = length_m / (k_bottom * area_m2) + length_m / (k_top * area_m2)
    q = dt / r
    return q, 400.0 - q * length_m / (k_bottom * area_m2)


@pytest.mark.parametrize("cid", ["AS4", "AS4R", "AS18", "AS13"])
def test_series_heat_through_a_bonded_contact(cid):
    k_top = [s for s in steps(cid, "set_body") if s["body"] == "inst2:body3"][0]["thermal_conductivity"]
    q, ti = series(M["thermal_conductivity"], k_top, 200e-6)
    assert (q, ti) == (32.0, 320.0)
    (iw,) = [e for e in expect(cid, "summary", name="interfaces_w/~inst1:body3|inst2:body3")][:1]
    assert iw["value"] == q
    (tmin,) = [e for e in expect(cid, "summary", name="bodies/inst1:body3/minimum_k")][:1]
    assert tmin["value"] == ti


def test_as4r_the_stack_is_turned_as_a_whole():
    pl = instances("AS4R")
    r = rotation(pl["inst2"]["rotation"]["axis"], pl["inst2"]["rotation"]["angle"])
    assert pl["inst1"]["rotation"] == pl["inst2"]["rotation"]
    assert np.array_equal(pl["inst2"]["translation"], r @ np.array([0.0, 0.0, 5.0]))
    assert "translation" not in pl["inst1"]


def test_as18_and_the_contact_bands():
    """Contract version 13 section 7 (76d7f2472): within delta = max(1e-9 D, 1e-9 mm) a contact (D the largest
    bounding-box diagonal of the placed bodies); beyond delta a gap of at most max(1e-6 d, 1e-6 mm) or a
    penetration below 1e-4 mm is refused as a contact; from 1e-4 mm an overlap. Each case's value sits inside
    its band by a factor of 10 at least from each edge, except AS27's gap of 1e-7 mm: 4.4 times delta and 229
    times below the gap limit (the value the worker's measurement refused)."""
    d = float(np.linalg.norm(PLATE.max(0) - PLATE.min(0)))
    delta, gap_limit = max(1e-9 * d, 1e-9), max(1e-6 * d, 1e-6)
    assert math.isclose(delta, 2.2912878474779198e-08, rel_tol=1e-12)

    def depth(translation_z):          # inst2's start against inst1's end at z = 5; > 0 penetrates
        return 5.0 - translation_z
    gap = -depth(steps("AS18", "add_instance")[1]["placement"]["translation"][2])
    pen = depth(steps("AS18", "contact_notice")[0]["before"]["translation"][2])
    assert abs(gap - 1e-9) < 1e-15 and abs(pen - 1e-9) < 1e-15 and delta / max(gap, pen) >= 10
    refused_gap = -depth(steps("AS27", "add_instance")[1]["placement"]["translation"][2])
    assert abs(refused_gap - 1e-7) < 1e-13 and refused_gap / delta >= 4 and gap_limit / refused_gap >= 10
    for cid, lo, hi in (("AS16", delta, 1e-4), ("AS17", 1e-4, 1.0)):
        x = steps(cid, "add_instance")[1]["placement"]["translation"][0]
        reach = 20.0 - (x - 10.0)      # inst2 turned 90 degrees spans x - 10 to x; inst1 ends at x = 20
        assert reach / lo >= 10 and (cid == "AS17" or hi / reach >= 10), (cid, reach)
    for cid in ("AS16", "AS27"):
        (refused,) = steps(cid, "refused")
        assert (refused["code"], refused["params"]) == \
            ("CAD_MESH_UNSUPPORTED", {"reason": "contact", "bodies": ["inst1:body3", "inst2:body3"]})
    for e in expect("AS18", "summary", name="interfaces_w/~inst1:body3|inst2:body3"):
        assert e["tol"]["rel"] == 1e-9 >= 5 * 1e-9 / 5.0      # five times the length change of 2e-10


def test_as6_resistances_add():
    sig1, sig2 = M["electrical_conductivity"], steps("AS6", "set_body")[1]["electrical_conductivity"]
    area, length = 50e-6, 20e-3
    r = length / (sig1 * area) + length / (sig2 * area)
    (er,) = expect("AS6", "summary", name="resistance_ohm")
    assert math.isclose(er["value"], r, rel_tol=1e-15) and math.isclose(r, 0.005, rel_tol=1e-15)
    (vi,) = expect("AS6", "summary", name="bodies/inst1:body3/minimum_v")
    assert math.isclose(vi["value"], 0.1 - (0.1 / r) * length / (sig1 * area), rel_tol=1e-12)


def test_as29_and_as30_held_faces_sharing_an_edge_with_the_contact():
    """Parallel conduction along x through two stacked bonded plates; the contact carries nothing."""
    area, length = 10e-3 * 5e-3, 20e-3                                   # each plate's side face, its length
    sigma = M["electrical_conductivity"]
    r = length / (sigma * 2 * area)
    (er,) = expect("AS29", "summary", name="resistance_ohm")
    (ea,) = expect("AS29", "summary", name="conditions_a@inst1:body3/extrude2/sketch1/side/left")
    (ep,) = expect("AS29", "summary", name="power_w")
    assert math.isclose(er["value"], r, rel_tol=1e-15) and ea["value"] == 1.0 / r == 500.0
    assert math.isclose(ep["value"], 1.0 ** 2 / r, rel_tol=1e-15)
    k2 = [s for s in steps("AS30", "set_body") if s["body"] == "inst2:body3"][0]["thermal_conductivity"]
    q = (M["thermal_conductivity"] + k2) * area * 100.0 / length
    (ew,) = expect("AS30", "summary", name="conditions_w@inst1:body3/extrude2/sketch1/side/left")
    assert math.isclose(ew["value"], -q, rel_tol=1e-15) and math.isclose(q, 12.5, rel_tol=1e-15)
    for cid in ("AS29", "AS30"):                                         # each held face shares the edge z = 5
        assert instances(cid)["inst2"] == {"translation": [0, 0, 5]}
        for c in steps(cid, "set_condition"):
            assert {f.split(":")[0] for f in c["faces"]} == {"inst1", "inst2"}


def test_as7_series_tension_with_equal_nu_over_e():
    top = steps("AS7", "set_body")[1]
    e1, n1, e2, n2 = M["young_modulus"], M["poisson_ratio"], top["young_modulus"], top["poisson_ratio"]
    assert n1 / e1 == n2 / e2
    f, area, length = 1e4, 50e-6, 20e-3
    delta = f * length / (e1 * area) + f * length / (e2 * area)
    (work,) = expect("AS7", "summary", name="load_work_j")
    assert math.isclose(work["value"], f * delta, rel_tol=1e-15) and math.isclose(f * delta, 0.6, rel_tol=1e-12)
    (energy,) = expect("AS7", "strain_energy_j")
    assert math.isclose(energy["value"], f * delta / 2, rel_tol=1e-15)
    lateral = n1 * (f / area) / e1
    corner = math.sqrt(delta ** 2 + (lateral * 0.01) ** 2 + (lateral * 0.005) ** 2) * 1e3
    (disp,) = expect("AS7", "summary", name="max_displacement_mm")
    assert math.isclose(disp["value"], corner, rel_tol=1e-15)


def test_as8_a_wider_part_doubles_the_heat():
    q, ti = series(M["thermal_conductivity"], 40.0, 400e-6)
    (iw,) = expect("AS8", "summary", name="interfaces_w/~inst1:body3|inst2:body3")
    assert iw["value"] == q == 64.0 and ti == 320.0
    (sweep,) = steps("AS14", "sweep")
    assert [series(10.0, 40.0, w * 10e-6)[0] for w in sweep["values"]] == \
        [p["summary"]["interfaces_w/~inst1:body3|inst2:body3"]["value"] for p in sweep["expect"]["points"]]


def test_as11_the_corner_determines_inst2_and_the_residual():
    pl = instances("AS11")
    corner = {k: placed(PLATE, v) for k, v in pl.items() if k != "inst2"}
    goal = placed(PLATE, {"translation": [0, 0, 5]})
    assert goal[:, 2].min() == corner["inst1"][:, 2].max()               # on the floor
    assert goal[:, 0].min() == corner["inst3"][:, 0].max()               # against the x wall
    assert goal[:, 1].min() == corner["inst4"][:, 1].max()               # against the y wall
    (ref,) = steps("AS11", "refused")
    moved = steps("AS11", "move_instance")[0]["placement"]["translation"]
    assert ref["params"]["residual_mm"] == moved[1] - 0.0 and ref["params"]["constraint"] == "ac10"
    removed = 3 + 2 + 1                                                   # section 5: z mate, x mate, y mate
    assert removed == 6


def nearest_on_line(point, direction, origin):
    """The point of the line through ``point`` along ``direction`` nearest ``origin``."""
    p, d, o = (np.asarray(v, float) for v in (point, direction, origin))
    d = d / np.linalg.norm(d)
    return (p + np.dot(o - p, d) * d).tolist()


def free_turn_points(rows, origin):
    """Contract version 13 sections 5 and 15: rows on the twist [v, w] about the placed origin, the null space in
    row echelon form with the turns first; each free turn (w, v) has its line through origin + w x v / |w|^2."""
    a = np.asarray(rows, float)[:, [3, 4, 5, 0, 1, 2]]                 # columns w, v: turns first
    r, pivots = a.copy(), []
    for col in range(6):                                              # reduced row echelon form
        k = next((i for i in range(len(pivots), len(r)) if abs(r[i, col]) > 1e-12), None)
        if k is None:
            continue
        r[[len(pivots), k]] = r[[k, len(pivots)]]
        r[len(pivots)] /= r[len(pivots), col]
        for i in range(len(r)):
            if i != len(pivots):
                r[i] -= r[i, col] * r[len(pivots)]
        pivots.append(col)
    points = []
    for free in (c for c in range(6) if c not in pivots):
        x = np.zeros(6)
        x[free] = 1
        for i, col in enumerate(pivots):
            x[col] = -r[i, free]
        w, v = x[:3], x[3:]
        if np.linalg.norm(w) > 0:
            points.append((np.asarray(origin, float) + np.cross(w, v) / np.dot(w, w)).tolist())
    return points


def test_as21_and_as23_free_motions():
    """Contract version 13 sections 5 and 15 (128b3a243): each free turn about its own line, point_mm the point
    of that line nearest the instance's placed origin, translations first."""
    (d,) = steps("AS21", "diagnostics")[:1]
    motions = d["expect"]["free"][0]["motions"]
    assert [m["kind"] for m in motions] == ["translation", "translation", "rotation"]
    pl = instances("AS21")["inst2"]
    # a mate of planes normal to z: the distance along z (v_z) and the turns about x and y (w_x, w_y)
    rows = [[0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0]]
    (point,) = free_turn_points(rows, pl["translation"])
    assert motions[2]["point_mm"] == point == [0, 0, 5]
    assert nearest_on_line(point, [0, 0, 1], pl["translation"]) == point
    (solve,) = steps("AS23", "solve")
    t = solve["expect"]["placement"]["translation"]
    assert t == [3 - 3, 4 - 4, 6]                                         # hole (23, 14) onto (20, 10)
    motions = solve["expect"]["diagnostics"]["free"][0]["motions"]
    assert [m["kind"] for m in motions] == ["translation", "rotation"]
    assert motions[1]["point_mm"] == nearest_on_line([20, 10, 0], [0, 0, 1], t) == [20, 10, 6]


def test_as22_the_180_degree_turn_rule():
    """Section 5: at exactly 180 degrees the turn is about normalize(n x e); section 15 (128b3a243): about the
    moving face's placed point p, then along the reference normal to the offset. Whatever p the face table
    gives, the translation is (2 p_x, 0, 10)."""
    n = np.array([0.0, 0.0, 1.0])                                         # inst2's end before the turn
    axes = np.eye(3)
    e = axes[int(np.argmin(np.abs(axes @ n)))]                            # least aligned, the first on a tie
    axis = np.cross(n, e)
    axis = axis / np.linalg.norm(axis)
    (solve,) = steps("AS22", "solve")
    want = solve["expect"]["placement"]
    assert axis.tolist() == want["rotation"]["axis"] and want["rotation"]["angle"] == 180
    assert want["translation"] == ["2 p_x", 0, 10]
    r = exact_rotation(want["rotation"]["axis"], 180)
    for p in ([10.0, 5.0, 5.0], [0.0, 0.0, 5.0], [20.0, 10.0, 5.0]):     # points of the end face
        turned = (PLATE - p) @ r.T + p
        moved = turned + [0.0, 0.0, 5.0 - turned[:, 2].min()]             # the end touches z = 5
        t = moved - PLATE @ r.T                                           # as a placement: turn, then translate
        assert np.allclose(t, t[0]) and t[0].tolist() == [2 * p[0], 0.0, 10.0]


def test_limits_and_the_time_bound():
    refused = [s for s in steps("AS15", "limit_document") if "params" in s["expect"]]
    assert [s["instances"] for s in refused if s["expect"]["params"]["reason"] == "instances"] == [0, 65]
    assert all(s["expect"]["params"]["count"] == s["instances"] for s in refused[:2])
    lim = {s["expect"]["params"]["reason"]: s for s in refused}
    assert lim["instances"]["instances"] == 65 > 64
    assert 1 + lim["parts"]["extra_parts"] == 33 > 32
    bodies_per_part = sum(1 for c in CORPUS["fixtures"]["five_bodies"]["commands"] if c.get("operation") == "new")
    assert bodies_per_part * lim["bodies"]["instances"] == 260 > 256 >= bodies_per_part * 51
    cmds = CORPUS["fixtures"]["holes8"]["commands"]
    (hole,) = [c for c in cmds if c["op"] == "hole"]
    (sketch,) = [c for c in cmds if c["id"] == hole["sketch"]]
    per_part = len(sketch["points"])                                      # one wall per hole, applied once
    assert per_part == 8 and not [c for c in cmds if c["op"] == "pattern"]
    f = {s["instances"]: s for s in steps("AS25", "limit_document")}
    assert 50 * per_part == 400 and f[51]["expect"]["params"]["estimate"] == 51 * per_part == 408


def test_grammar_refusals_name_the_contract_paths():
    for s in steps("AS10", "read_refused"):
        assert s["code"] in ("CAD_SCHEMA", "CAD_RANGE", "CAD_ID_UNKNOWN") and s["path"].startswith("/")
    long_id = [s for s in steps("AS10", "read_refused") if "id" in s["edit"]][0]["edit"]["id"]
    assert len(long_id) == 33


@pytest.mark.parametrize("cid,numbers", [
    ("AS4", ["3.125", "32 W", "320 K"]), ("AS6", ["0.005 ohm", "20 A", "2 W", "0.02 V"]),
    ("AS7", ["0.06 mm", "0.6 J", "0.3 J", "200 MPa"]), ("AS3", ["305 K", "0.0125 J", "50 MPa"]),
    ("AS8", ["1.5625", "64 W", "2000 mm3"]), ("AS25", ["408", "400"]),
    ("AS22", ["[2 p_x, 0, 10]", "(0, 1, 0)", "[20, 0, 10]"])])
def test_texts_quote_the_computed_numbers(cid, numbers):
    for n in numbers:
        assert n in CASES[cid]["expect_text"], (cid, n)


def test_as28_names_the_face_of_the_placed_instance_in_both_orders():
    """Section 5 (ee1bd5dac): the face of the instance the constraint places first, then faces[0], faces[1]."""
    placed_first = {s["constraint"]["instance"] for s in steps("AS28", "add_constraint")
                    if s["constraint"]["kind"] == "fixed"}
    refused = steps("AS28", "constraint_refused") + steps("AS28", "estimate_with_constraint")
    orders = {tuple(s["constraint"]["faces"]) for s in refused}
    assert len(orders) == 2 and {o[0].split(":")[0] for o in orders} == {"inst1", "inst2"}
    for s in refused:
        faces = s["constraint"]["faces"]
        moving = [f for f in faces if f.split(":")[0] not in placed_first]
        want = (moving + [faces[0], faces[1]])[0]                         # every face here is a cylinder
        params = s.get("params") or s["expect"]["params"]
        assert params["face"] == want == "inst2:body3/hole7/sketch5/wall/p6", s


def test_as26_refuses_step_export_alike_everywhere():
    (refused,) = steps("AS26", "step_export_refused")
    assert len(refused["via"]) == 3 and refused["path"] == "/kind"
    assert (refused["code"], refused["params"]) == ("CAD_EXPORT", {"reason": "assembly"})
    assert steps("AS26", "step_export_part")[0]["fixture"] in CORPUS["fixtures"]


def test_page_lists_every_case():
    page = (HERE.parents[1] / CORPUS["page"]).read_text(encoding="utf-8")
    for c in CORPUS["cases"]:
        assert f"| {c['id']} |" in page, c["id"]


def test_as24_part_dependents_follow_the_document():
    """Contract version 13 section 6: a part definition's dependents are the instances and body entries that use
    it, instances by their IDs and body entries by their body text, in document order."""
    (part,) = [s for s in steps("AS24", "delete_refused") if "part" in s["target"]]
    pid = part["target"]["part"]
    users = [s["instance"] for s in steps("AS24", "add_instance") if s["part"] == pid]
    entries = [s["body"] for s in steps("AS24", "set_body") if s["body"].split(":")[0] == pid]
    assert part["params"]["dependents"] == users + entries == ["inst1", "inst2", "partdef1:body3"]
