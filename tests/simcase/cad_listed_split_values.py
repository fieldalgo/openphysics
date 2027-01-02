# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Writes cad_listed_split_cases.json, the corpus of studies that list their bodies (contract version 16 section 18)
where two listed bodies that are not bonded to each other are each bonded to a body the study leaves out, and meet
it where they meet each other (an edge or a point).

    python tests/simcase/cad_listed_split_values.py           # rewrite the corpus
    python tests/simcase/cad_listed_split_values.py --check   # exit 1 if the file differs from what this writes

The node split is the whole model's (version 6 section 8), so such bodies stay joined at that edge or point and are
solved as if tied there. Registered before the fix (2027-01-02, against main 60abc01fa7): every number here is a
closed form, a value measured with the independent solver cad_structure_reference.py, or a digest of main's records
for the runs that must not change."""
import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "cad_listed_split_cases.json"
STRUCTURE = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))["fixtures"]

STEEL = {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0}
ROUNDING = 1e-9        # a state the elements represent exactly: rounding only


def _rect_points(pre, x0, y0, w, h):
    s = min(1.0, w / 10, h / 10)
    return {pre + "a": [x0 + 0.4 * s, y0 - 0.2 * s], pre + "b": [x0 + w + 0.7 * s, y0 + 0.9 * s],
            pre + "c": [x0 + w - 0.6 * s, y0 + h + 0.3 * s], pre + "d": [x0 - 0.5 * s, y0 + h - 0.8 * s]}


def _rect_sketch(sid, plane, pre, x0, y0, w, h):
    pts = _rect_points(pre, x0, y0, w, h)
    names = ["bottom", "right", "top", "left"]
    ends = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")]
    cons = [{"id": pre + "x0", "kind": "coordinate", "point": pre + "a", "axis": "x", "value": x0},
            {"id": pre + "y0", "kind": "coordinate", "point": pre + "a", "axis": "y", "value": y0}]
    cons += [{"id": f"{pre}align-{n}", "kind": "horizontal" if n in ("bottom", "top") else "vertical", "line": pre + n}
             for n in names]
    cons += [{"id": pre + "width", "kind": "length", "line": pre + "bottom", "value": w},
             {"id": pre + "height", "kind": "length", "line": pre + "right", "value": h}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": [{"id": k, "xy": v} for k, v in pts.items()],
            "lines": [{"id": pre + n, "start": pre + s, "end": pre + e} for n, (s, e) in zip(names, ends)],
            "arcs": [], "circles": [], "constraints": cons}


def box(width, height, depth):
    """The stage 6b one-body document (beam) with its sketch dimensions and extrude depth set (mm): body3, its faces
    body3/extrude2/sketch1/{start, end, side/left, side/right, side/bottom, side/top}."""
    doc = copy.deepcopy(STRUCTURE["beam"])
    sketch, extrude = doc["commands"]
    for c in sketch["constraints"]:
        if c["id"] in ("width", "height"):
            c["value"] = width if c["id"] == "width" else height
    pts = _rect_points("", 0.0, 0.0, width, height)
    for q in sketch["points"]:
        q["xy"] = pts[q["id"]]
    extrude["depth"] = depth
    return doc


def boxes(first, others):
    """A box (body3, ``first`` = (w, h, d) from the origin) and more boxes: ``others`` = [(body, on, x0, y0, (w, h,
    d)), ...], each sketched on a workplane on the face ``on`` (on a top face its coordinates are the model's x and
    y), or on the plane XY when ``on`` is "XY", its corner at (x0, y0); the k-th has the line prefix 'bcdef'[k]."""
    doc = box(*first)
    doc["workplanes"] = []
    n = 4
    for k, (body, on, x0, y0, size) in enumerate(others):
        wp, sk, ex = f"wp{n}", f"sketch{n + 1}", f"extrude{n + 2}"
        plane = "XY" if on == "XY" else wp
        if on != "XY":
            doc["workplanes"].append({"id": wp, "on_face": on, "offset": 0})
        doc["commands"] += [_rect_sketch(sk, plane, f"{'bcdef'[k]}-", x0, y0, size[0], size[1]),
                            {"op": "extrude", "id": ex, "sketch": sk, "body": body, "operation": "new",
                             "depth": size[2], "flip": False}]
        n += 4
    doc["next_id"] = n
    return doc


def face(name, body="body3", feature="extrude2", sketch="sketch1"):
    return f"{body}/{feature}/{sketch}/{name}"


P = ("body8", "extrude6", "sketch5")        # the first added block
Q = ("body12", "extrude10", "sketch9")      # the second


R4 = ("body16", "extrude14", "sketch13")    # the third (four_blocks)
T4 = ("body20", "extrude18", "sketch17")    # the fourth


def pf(name):
    return face(name, *P)


def qf(name):
    return face(name, *Q)


def fixtures():
    top = face("end")
    return {
        # a plate S (body3, 20 x 10 x 5 mm) with two blocks side by side on it, P (x 0 to 10) and Q (x 10 to 20)
        "pair_on_plate": boxes((20, 10, 5), [("body8", top, 0, 0, (10, 10, 5)), ("body12", top, 10, 0, (10, 10, 5))]),
        # one block alone, as P
        "block_alone": box(10, 10, 5),
        # three blocks stacked (body3 at the bottom)
        "three_layers": boxes((10, 10, 5), [("body8", top, 0, 0, (10, 10, 5)),
                                            ("body12", pf("end"), 0, 0, (10, 10, 5))]),
        # a plate S (body3, 20 x 20 x 5 mm), P on its top at x 10 to 20, y 10 to 20 (z 5 to 10), Q beside it at x 20
        # to 30, y 0 to 10 (z 0 to 5): P and Q meet at one point, (20, 10, 5) mm, each bonded to S
        # a plate S (body3, 20 x 20 x 5 mm) with four blocks 10 x 10 x 5 mm on it, P (body8) at x 0 to 10, y 0 to
        # 10, Q (body12) at x 10 to 20, y 0 to 10, R (body16) at x 0 to 10, y 10 to 20, T (body20) at x 10 to 20, y 10
        # to 20: neighbours share a side face, all four meet along x = y = 10 mm, and at (10, 10, 5) mm on S
        "four_blocks": boxes((20, 20, 5), [("body8", top, 0, 0, (10, 10, 5)), ("body12", top, 10, 0, (10, 10, 5)),
                                           ("body16", top, 0, 10, (10, 10, 5)), ("body20", top, 10, 10, (10, 10, 5))]),
        "point_layout": boxes((20, 20, 5), [("body8", top, 10, 10, (10, 10, 5)), ("body12", "XY", 20, 0, (10, 10, 5))]),
    }


def material(body):
    return {"op": "set_material", "body": body, **STEEL}


def cond(kind, faces, **values):
    return {"op": "set_condition", "kind": kind, "faces": faces, **values}


def separated(a, b):
    return {"op": "set_interface", "bodies": [a, b], "state": "separated"}


def structural(order, bodies=None, curved=False):
    return {"kind": "structural", "element_order": order, **({"element_shape": "curved"} if curved else {}),
            **({"bodies": bodies} if bodies else {})}


def modes(order, count, bodies=None):
    return {"kind": "modes", "count": count, "element_order": order, **({"bodies": bodies} if bodies else {})}


SHAPES = [(1, False, "o1"), (2, False, "o2"), (2, True, "o2c")]

#: cad_structure_reference.solve on the block alone (10 x 10 x 5 mm steel, its x = 0 face held, 1 MPa on its top),
#: structured meshes of 4 k x 4 k x 2 k hexahedra split in six: strain energy (J) per order and k (h = 2.5 / k mm)
REFERENCE_ENERGY = {1: {1: 1.017146863116914e-05, 2: 1.3900843921387317e-05, 4: 1.5968615500495413e-05,
                        8: 1.6739887060267e-05},
                    2: {1: 1.648689523569978e-05, 2: 1.690814656637057e-05, 4: 1.7039526734671658e-05}}

#: measured on main 60abc01fa7 with its worker (2027-01-02), before the fix, on runs the defect does not touch: the
#: gates are twice the block alone's own relative change from h 2.5 mm to 1.25 mm (the server's runs of LS1's and LS2's
#: first steps), and for the reference twice its change from k = 1 to 2 (h 2.5 to 1.25 mm), at least 1 % each;
#: LS4's digests are main's records of the runs that must not change
MEASURED = {
    # block alone, strain energy: order 1 1.25254e-5 -> 1.50310e-5 J (16.67 %), order 2 (and curved) 1.66807e-5 ->
    # 1.69557e-5 J (1.62 %)
    "same": {"o1": 0.334, "o2": 0.0325, "o2c": 0.0325},
    # the reference: order 1 1.01715e-5 -> 1.39008e-5 J (26.83 %), order 2 1.64869e-5 -> 1.69081e-5 J (2.49 %)
    "reference": {1: 0.537, 2: 0.0499},
    # block alone, the three lowest frequencies: order 1 at most 13.80 % (mode 3), order 2 at most 0.87 % (mode 3)
    "modes": {1: 0.276, 2: 0.0175},
    # LS4 on main: each listed body's strain energy (J), the largest |u| (m) and the digest of the record
    "main": {
        "stack-o1": {
            "energies": {"body8": 8.580582555975411e-06, "body12": 2.5358980146589945e-06},
            "umax_m": 4.754248250303989e-07,
            "digest": "81106ba93b7afd444c2127cd94726bedb4fb21d0c9d700feb846ab0ecb3b16df"},
        "stack-o2": {
            "energies": {"body8": 1.0946823575710989e-05, "body12": 3.2197258684626427e-06},
            "umax_m": 6.251250779450509e-07,
            "digest": "8120b09457069d5b0f7d91b9799da0526a8ddaf709d418a8adf9761ae860a17e"},
        "all-o1": {
            "energies": {"body3": 2.2256577303944293e-06, "body8": 1.2401883192214266e-06,
                         "body12": 1.2401788189805334e-06},
            "umax_m": 5.274147084549726e-08,
            "digest": "6035b1606e5e561858eb565cb7b45692c08bea9990eec2151d4907564735f653"},
        "all-o2": {
            "energies": {"body3": 2.276633527912915e-06, "body8": 1.2489496747216465e-06,
                         "body12": 1.2489844456147537e-06},
            "umax_m": 5.339284070450569e-08,
            "digest": "abe55d1973b5035c9ee9915383cc1d98cee232fd50d3e80d93d5a9aa6dd64cad"},
        "bonded-o1": {
            "energies": {"body8": 7.627894043700102e-06, "body12": 7.574641371965026e-06},
            "umax_m": 2.620413407453942e-07,
            "digest": "9626a18990222b08a6e8d8da2873f9e9d17aaab498a4f9bb8bb0bebc38cbb568"},
        "bonded-o2": {
            "energies": {"body8": 1.0013917234288997e-05, "body12": 1.0012297345965567e-05},
            "umax_m": 3.5203400711552496e-07,
            "digest": "da53989e4611642fbb85e1399d0e603f5517dc7af399f4fb25206cdad5e62a02"},
    },
}


TEXT = {
    "LS1": (
        "A steel plate S (body3, 20 x 10 x 5 mm) with two steel blocks side by side on it, P (body8, x 0 to 10 mm) and "
        "Q (body12, x 10 to 20 mm), 10 x 10 x 5 mm each; P and Q separated, each bonded to S; a structural study of "
        "P and Q only (bodies), the plate left out; P's face at x = 0 and Q's at x = 20 mm held, 1 MPa on both tops; "
        "order 1, 2 and 2 curved at h 2.5 mm. Left out, S holds nothing, so each block is one block held at one end "
        "and loaded on its top: each block's strain energy within the gate of one block alone run at the same h and "
        "order (twice that run's own change from h 2.5 to 1.25 mm: 33.4 %, 3.25 %, 3.25 %), and within the gate of "
        "the independent solver's converged value 1.70395e-5 J (order 2 at 8 x 8 x 4 hexahedra; twice its change "
        "from h 2.5 to 1.25 mm at the run's order: 53.7 % at order 1, 4.99 % at order 2). The block alone's two "
        "sizes are run first, in the case, so the basis of the gate is printed with it."),
    "LS2": (
        "LS1's pair and supports without the load: a modes study of P and Q only, six modes, order 1 and 2 at h 2.5 "
        "mm; the block alone held at one end, three modes, at h 2.5 and 1.25 mm. Two like blocks not joined: modes 1 "
        "and 2 are the block's first, 3 and 4 its second, 5 and 6 its third, each within twice the block alone's own "
        "change from h 2.5 to 1.25 mm over its three modes (27.6 % at order 1, 1.75 % at order 2)."),
    "LS3": (
        "LS1's pair with the load on P's top only: Q, held at x = 20 mm, unloaded and not joined to P, does not move: "
        "the largest |u| on Q's vertices at most 1e-9 of the model's and Q's strain energy at most 1e-15 of the total "
        "(rounding), order 1, 2 and 2 curved at h 2.5 mm."),
    "LS4": (
        "Studies the defect does not touch, which must keep main's records: three blocks stacked (body3 at the "
        "bottom, left out; body8 held on its side, 1 MPa on body12's top), no two listed bodies meeting where they "
        "meet the left-out one; LS1's pair with every body listed (the plate's bottom held); and LS1's pair bonded "
        "to each other, the plate left out; order 1 and 2 at h 2.5 mm. Each listed body's strain energy and the "
        "largest |u| equal main 60abc01fa7's within 1e-10 (what separates BLAS kernels); with "
        "OPENPHYSICS_LISTED_SPLIT_DIGEST=1, on the machine and kernel the digests were taken on, the record's field "
        "and values are bit for bit main's (sha256 of their canonical JSON)."),
    "LS6": (
        "On the same model, so on the same mesh, a study listing bodies not joined to each other must give, body by "
        "body, what the study listing that body alone gives: each body's displacement at every node (vertices and, "
        "at order 2, edge nodes, matched by place), its von Mises stress in every tetrahedron, its strain energy and "
        "the reaction of each support on it, within 1e-10 of the largest (rounding); neither the mesh size nor the "
        "order enters. Each block is held at its outer face and loaded by 1 MPa on its top, each with a condition of "
        "its own (a condition on listed and left-out bodies is refused, version 16 section 18.4); order 1, 2 and 2 "
        "curved at h 2.5 mm. Three layouts: LS1's pair; LS5's blocks meeting at one point; and four blocks on a "
        "20 x 20 mm plate, neighbours separated, all four meeting along one vertical edge and at one point on the "
        "plate, the plate left out. And LS1's pair's natural frequencies at order 1 and 2: the six of the pair are "
        "the three of P alone and the three of Q alone together, each within 1e-10, or 100 times the records' "
        "relative_rounding where that is larger."),
    "LS5": (
        "A steel plate S (body3, 20 x 20 x 5 mm), P (body8) on its top at x 10 to 20, y 10 to 20 mm, and Q (body12) "
        "beside it at x 20 to 30, y 0 to 10 mm, z 0 to 5 mm: P and Q meet at one point, (20, 10, 5) mm, each bonded "
        "to S; a structural study of P and Q only; P held at x = 10 mm and loaded by 1 MPa on its top, Q held at x = "
        "30 mm and unloaded: Q does not move (as LS3), order 1, 2 and 2 curved at h 2.5 mm."),
}


def build():
    cases = []
    pair = [material(b) for b in ("body3", "body8", "body12")]
    hold = [cond("fixed", [pf("side/b-left")]), cond("fixed", [qf("side/c-right")])]
    alone = [{"op": "start", "fixture": "block_alone"}, material("body3"), cond("fixed", [face("side/left")])]
    listed = ["body8", "body12"]
    m = MEASURED

    # LS1: the pair of blocks, the plate left out, against one block alone and the independent solver
    steps = alone + [cond("pressure", [face("end")], pa=1e6)]
    for order, curved, tag in SHAPES:
        steps += [{"op": "run", "label": f"single-{tag}{sfx}", "study": structural(order, curved=curved), "h_mm": h}
                  for sfx, h in (("", 2.5), ("-half", 1.25))]
    steps += [{"op": "start", "fixture": "pair_on_plate"}, *pair, separated("body8", "body12"), *hold,
              cond("pressure", [pf("end"), qf("end")], pa=1e6)]
    for order, curved, tag in SHAPES:
        expect = {}
        if m:
            expect = {"energy_as_run": {"bodies": listed, "run": f"single-{tag}", "tol": {"rel": m["same"][tag]}},
                      "energy_reference": {"bodies": listed, "value": REFERENCE_ENERGY[2][4],
                                           "tol": {"rel": m["reference"][order]}}}
        steps.append({"op": "run", "label": f"pair-{tag}", "study": structural(order, listed, curved), "h_mm": 2.5,
                      "expect": expect})
    cases.append({"id": "LS1", "status": "registered", "steps": steps,
                  "title": "Two blocks side by side on a plate, not bonded to each other, the plate left out: each as "
                           "one block alone"})

    # LS2: the same layout's natural frequencies, each block's twice
    steps = list(alone)
    for order in (1, 2):
        steps += [{"op": "run", "label": f"single-modes-o{order}{sfx}", "study": modes(order, 3), "h_mm": h}
                  for sfx, h in (("", 2.5), ("-half", 1.25))]
    steps += [{"op": "start", "fixture": "pair_on_plate"}, *pair, separated("body8", "body12"), *hold]
    for order in (1, 2):
        expect = {"pairs_of": {"run": f"single-modes-o{order}", "count": 3, "tol": {"rel": m["modes"][order]}}} if m \
            else {}
        steps.append({"op": "run", "label": f"pair-modes-o{order}", "study": modes(order, 6, listed), "h_mm": 2.5,
                      "expect": expect})
    cases.append({"id": "LS2", "status": "registered", "steps": steps,
                  "title": "The same two blocks' natural frequencies: each of one block's, twice"})

    # LS3: only one block loaded: the other does not move at all
    zero = {"zero_on": {"body": "body12", "tol_of_max": ROUNDING, "energy_tol_of_total": ROUNDING ** 2 * 1e3}}
    steps = [{"op": "start", "fixture": "pair_on_plate"}, *pair, separated("body8", "body12"), *hold,
             cond("pressure", [pf("end")], pa=1e6)]
    steps += [{"op": "run", "label": f"loaded-{tag}", "study": structural(order, listed, curved), "h_mm": 2.5,
               "expect": zero} for order, curved, tag in SHAPES]
    cases.append({"id": "LS3", "status": "registered", "steps": steps,
                  "title": "Only one of the two blocks loaded: the other, held and unloaded, does not move"})

    # LS4: what must not change
    steps = []
    runs4 = [("three_layers", [material(b) for b in ("body3", "body8", "body12")]
              + [cond("fixed", [pf("side/b-left")]), cond("pressure", [qf("end")], pa=1e6)], listed, "stack"),
             ("pair_on_plate", pair + [separated("body8", "body12"), cond("fixed", [face("start")]),
                                       cond("pressure", [pf("end"), qf("end")], pa=1e6)],
              ["body3", "body8", "body12"], "all"),
             ("pair_on_plate", pair + hold + [cond("pressure", [pf("end"), qf("end")], pa=1e6)], listed, "bonded")]
    for fixture, setup, bodies, name in runs4:
        steps += [{"op": "start", "fixture": fixture}, *setup]
        steps += [{"op": "run", "label": f"{name}-o{order}", "study": structural(order, bodies), "h_mm": 2.5,
                   "expect": {"as_main": m["main"][f"{name}-o{order}"]} if "main" in m else {}} for order in (1, 2)]
    cases.append({"id": "LS4", "status": "registered", "steps": steps,
                  "title": "What must not change: a stack that shares no edge, every body listed, two bonded blocks"})

    # LS5: two listed blocks meeting at a point only, both bonded to the left-out plate
    steps = [{"op": "start", "fixture": "point_layout"}, *pair, *hold, cond("pressure", [pf("end")], pa=1e6)]
    steps += [{"op": "run", "label": f"point-{tag}", "study": structural(order, listed, curved), "h_mm": 2.5,
               "expect": zero} for order, curved, tag in SHAPES]
    cases.append({"id": "LS5", "status": "registered", "steps": steps,
                  "title": "Two blocks that meet at one point, each bonded to the left-out plate: the unloaded one "
                           "does not move"})
    # LS6: the listed pair against each body listed alone, on the same model and mesh (the coordinator, 2027-01-02)
    same = 1e-10
    layouts = [("pair_on_plate", [P, Q], [("body8", "body12")],
                [pf("side/b-left"), qf("side/c-right")]),
               ("point_layout", [P, Q], [], [pf("side/b-left"), qf("side/c-right")]),
               ("four_blocks", [P, Q, R4, T4], [("body8", "body12"), ("body16", "body20"), ("body8", "body16"),
                                                ("body12", "body20")],
                [pf("side/b-left"), qf("side/c-right"), face("side/d-left", *R4), face("side/e-right", *T4)])]
    steps = []
    for fixture, blocks, apart, held in layouts:
        bodies = [b[0] for b in blocks]
        steps += [{"op": "start", "fixture": fixture}, *[material(b) for b in ["body3", *bodies]],
                  *[separated(a, b) for a, b in apart], *[cond("fixed", [f]) for f in held],
                  *[cond("pressure", [face("end", *b)], pa=1e6) for b in blocks]]
        for order, curved, tag in SHAPES:
            steps += [{"op": "run", "label": f"{fixture}-{b}-{tag}", "study": structural(order, [b], curved),
                       "h_mm": 2.5} for b in bodies]
            steps.append({"op": "run", "label": f"{fixture}-all-{tag}", "study": structural(order, bodies, curved),
                          "h_mm": 2.5, "expect": {"same_as_parts": {
                              "parts": {b: f"{fixture}-{b}-{tag}" for b in bodies}, "tol_rel": same}}})
    steps += [{"op": "start", "fixture": "pair_on_plate"}, *pair, separated("body8", "body12"), *hold]
    for order in (1, 2):
        steps += [{"op": "run", "label": f"modes-{b}-o{order}", "study": modes(order, 3, [b]), "h_mm": 2.5}
                  for b in listed]
        steps.append({"op": "run", "label": f"modes-all-o{order}", "study": modes(order, 6, listed), "h_mm": 2.5,
                      "expect": {"union_of": {"runs": [f"modes-{b}-o{order}" for b in listed],
                                              "tol_rel": same, "rounding_factor": 100}}})
    cases.append({"id": "LS6", "status": "registered", "steps": steps,
                  "title": "The listed bodies against each listed alone on the same model: equal at rounding"})

    for c in cases:
        c["expect_text"] = TEXT[c["id"]]
    return cases


def corpus():
    cases = build()
    return {"format": "openphysics-cad-listed-split-cases", "version": 1, "registered": "2027-01-02",
            "registered_against": "main 60abc01fa7", "fixtures": fixtures(), "cases": cases}


def main():
    text = json.dumps(corpus(), indent=1, ensure_ascii=False) + "\n"
    if "--check" in sys.argv:
        sys.exit(0 if OUT.exists() and OUT.read_text(encoding="utf-8") == text else 1)
    OUT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
