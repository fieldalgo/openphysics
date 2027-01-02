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
for the runs that must not change.

LS7 to LS9 (registered before their fix, 2027-01-02, against main bceb81a425) list no bodies: two blocks separated
from each other and both bonded to a third body that wraps them on two sides, so the pair's shared face meets it along
two edges. Their numbers are the independent solver cad_separated_reference.py's."""
import copy
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "cad_listed_split_cases.json"
STRUCTURE = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))["fixtures"]

STEEL = {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0}
ROUNDING = 1e-9        # a state the elements represent exactly: rounding only
ROUNDING_REL = 1e-10   # what separates BLAS kernels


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


W_Q = ("body8", "extrude6", "sketch5")     # the wrapped pair's second block (l_wrap)
W_E = ("body12", "extrude10", "sketch9")   # the body that wraps them (l_wrap)


def l_wrap():
    """P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and Q (body8, x 0 to 10, y 5 to 10, z 0 to 5 mm) side by side,
    and E (body12) wrapping both: a slab x 0 to 15, y 0 to 10, z 5 to 10 mm sketched on a workplane on P's top,
    joined with a block x 10 to 15, y 0 to 10, z 0 to 5 mm sketched on XY. The three fill the box 15 x 10 x 10 mm;
    P and Q share the face y = 5 mm, whose edges x = 10 mm and z = 5 mm lie on E."""
    doc = box(10, 5, 5)
    doc["workplanes"] = [{"id": "wp8", "on_face": face("end"), "offset": 0}]
    doc["commands"] += [
        _rect_sketch("sketch5", "XY", "b-", 0, 5, 10, 5),
        {"op": "extrude", "id": "extrude6", "sketch": "sketch5", "body": "body8", "operation": "new", "depth": 5,
         "flip": False},
        _rect_sketch("sketch9", "wp8", "c-", 0, 0, 15, 10),
        {"op": "extrude", "id": "extrude10", "sketch": "sketch9", "body": "body12", "operation": "new", "depth": 5,
         "flip": False},
        _rect_sketch("sketch13", "XY", "d-", 10, 0, 5, 10),
        {"op": "extrude", "id": "extrude14", "sketch": "sketch13", "body": "body12", "operation": "join",
         "depth": 5, "flip": False}]
    doc["next_id"] = 16
    return doc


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
        "l_wrap": l_wrap(),
        # P (body3, x 0 to 10, y 0 to 5 mm) and Q (body8, y 5 to 10 mm) side by side, z 0 to 5 mm, with a block at
        # each end of their shared face bonded to both, R (body12, x -5 to 0 mm) and T (body16, x 10 to 15 mm), each
        # y 0 to 10 mm: the face's edges x = 0 and 10 mm lie on R and T
        "strip_pair": boxes((10, 5, 5), [("body8", "XY", 0, 5, (10, 5, 5)), ("body12", "XY", -5, 0, (5, 10, 5)),
                                         ("body16", "XY", 10, 0, (5, 10, 5))]),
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

#: cad_separated_reference.py (python tests/simcase/cad_separated_reference.py 1 2 4 6) on the wrapped pair, structured
#: meshes of 3 k x 2 k x 2 k hexahedra split in six (h = 5 / k mm), P and Q separated (the nodes of their shared face
#: doubled but on its two edges on E) or bonded: per order and k, the volume mean temperature of P minus Q's (K), the
#: mean y displacement of Q's face y = 5 mm minus P's (m; zero bonded), the model's strain energy (J) and the six
#: lowest natural frequencies (Hz)
REFERENCE_WRAP = {
    "separated": {
        "difference_k": {
            1: {
                1: 59.39503145741628,
                2: 62.641708149519445,
                4: 63.67420635417943,
                6: 63.92665745916372,
            },
            2: {
                1: 64.22460646491186,
                2: 64.09400086442162,
                4: 64.20467004376422,
                6: 64.25529987822279,
            },
        },
        "opening_m": {
            1: {
                1: 3.984125072995669e-08,
                2: 6.901852814964195e-08,
                4: 1.015709763794386e-07,
                6: 1.1658639023197582e-07,
            },
            2: {
                1: 1.0177325220212658e-07,
                2: 1.2593481920935248e-07,
                4: 1.3752026330859478e-07,
                6: 1.412456084254876e-07,
            },
        },
        "energy_j": {
            1: {
                1: 1.6171284379083743e-06,
                2: 2.4991902647373727e-06,
                4: 3.3795085543937457e-06,
                6: 3.7612082744975745e-06,
            },
            2: {
                1: 3.3962712741337344e-06,
                2: 4.007846955152534e-06,
                4: 4.27182642247274e-06,
                6: 4.352185610344522e-06,
            },
        },
        "frequencies_hz": {
            1: {
                1: [65160.60140269193, 70000.1468130714, 97545.61275901778,
                    131850.82691584455, 140425.7592494866, 163832.42472272587],
                2: [58434.82152189223, 65309.426265251845, 79224.33935853321,
                    104108.16646512249, 131610.02721726673, 134908.8187385685],
                4: [54696.25573561705, 63168.20110395423, 72167.86849186166,
                    86731.93245431146, 116649.3520239984, 129377.86867289776],
                6: [53587.44898131692, 62590.7025119637, 70373.57842713909,
                    81502.45516884454, 111311.31739744394, 128762.96737702489],
            },
            2: {
                1: [54233.005052633096, 63018.69744169301, 71067.69019191913,
                    85385.20236779204, 115725.21729462406, 129363.60972943442],
                2: [52913.36742186792, 62250.86778963766, 69163.43032194929,
                    78325.77331819768, 108338.59716539555, 128416.98115202792],
                4: [52397.642533135804, 62017.748522543196, 68633.41434350042,
                    75892.4228494857, 105886.04762204924, 128117.16336083881],
                6: [52245.35395170982, 61962.37911364065, 68519.47392333076,
                    75219.11807759416, 105230.92946938654, 128041.36842905798],
            },
        },
    },
    "bonded": {
        "difference_k": {
            1: {
                1: 50.01009892253472,
                2: 48.19255679347697,
                4: 46.84233756688508,
                6: 46.35379169759875,
            },
            2: {
                1: 47.42827056697939,
                2: 46.326395474710694,
                4: 45.8141714909778,
                6: 45.65327578456083,
            },
        },
        "energy_j": {
            1: {
                1: 7.057184363380307e-07,
                2: 9.034159837869712e-07,
                4: 1.0061267942409914e-06,
                6: 1.0349679999066671e-06,
            },
            2: {
                1: 1.0123206420874495e-06,
                2: 1.051930171765016e-06,
                4: 1.0636112627413548e-06,
                6: 1.065943756384807e-06,
            },
        },
        "frequencies_hz": {
            1: {
                1: [65254.185551715884, 70016.97323883128, 97672.30721416128,
                    136090.74354867713, 163003.37602022334, 187363.17860413255],
                2: [58855.28282023464, 65336.683550711794, 79584.98624713409,
                    131360.12256836036, 147683.17053782803, 155114.43836029488],
                4: [55633.0264239273, 63200.15560992257, 73019.91837514678,
                    129299.5634394771, 141465.68633508985, 142157.71560990775],
                6: [54778.30403582293, 62626.49190680157, 71481.50819056657,
                    128707.05045223418, 138705.2886386152, 140191.0472321157],
            },
            2: {
                1: [55203.45003097611, 63067.741012090904, 71987.52395728674,
                    129278.85473828946, 139683.90126699876, 140861.3467408342],
                2: [54231.64673940614, 62292.42838412037, 70429.90261993902,
                    128376.43324386662, 136367.49356197316, 139112.39033509963],
                4: [53958.22560769992, 62062.767797650005, 70098.59713864623,
                    128085.30340732577, 135753.12712748753, 138790.17459820744],
                6: [53895.013519841996, 62009.416702172624, 70049.90960382973,
                    128011.46425024037, 135678.52257370157, 138747.55915925035],
            },
        },
    },
}


def wrap_gate(state, quantity, order, ks=(2, 4)):
    """Twice the reference's own relative change between the two meshes ``ks`` at the run's order (the largest over
    the modes), rounded up to 0.1 %, at least 1 %: k 2 to 4 (h 2.5 to 1.25 mm) for the runs at h 2 mm, k 1 to 2 for
    the run at h 4 mm."""
    a, b = (REFERENCE_WRAP[state][quantity][order][k] for k in ks)
    pairs = zip(a, b, strict=True) if isinstance(a, list) else [(a, b)]
    rel = max(abs(y - x) / abs(y) for x, y in pairs)
    return math.ceil(max(2 * rel, 0.01) * 1000 - 1e-9) / 1000


def wrap_value(state, quantity):
    """The reference's value on its finest mesh, order 2 at k = 6 (h 0.83 mm)."""
    return REFERENCE_WRAP[state][quantity][2][6]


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

TEXT["LS7"] = (
    "A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by "
        "side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a "
        "slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along "
        "the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main "
        "bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run "
        "ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm "
        "(it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that "
        "triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on "
        "each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds "
        "one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). "
    "Steady heat, conductivity 10 W/m/K, P's face y = 0 at 400 K and Q's face y = 10 mm at 300 K, the rest "
    "insulated: order 1 at h 4 and 2 mm and order 2 at h 2 mm. Separated, heat passes from P to Q through E only: the "
    "volume mean temperature of P minus Q's within its gate of the independent solver's 64.2553 K (P and Q's shared "
    "face split but on its edges; order 2 at h 0.83 mm); each gate is twice the solver's own change at the run's order "
    "from h 2.5 to 1.25 mm (from 5 to 2.5 mm for the run at h 4 mm), at least 1 %: 3.3 % at order 1 (10.4 % at h 4 "
    "mm), 1 % at order 2. Bonded, the same runs give the solver's bonded 45.6533 K within 5.8 % (7.6 % at h 4 mm) and "
    "2.3 %: the two answers' gates are far apart.")
TEXT["LS8"] = (
    "A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by "
        "side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a "
        "slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along "
        "the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main "
        "bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run "
        "ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm "
        "(it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that "
        "triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on "
        "each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds "
        "one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). "
    "Linear statics, E's top (z = 10 mm) held, P's face y = 0 and Q's face y = 10 mm pulled outward by 1 MPa (a "
    "pressure of -1 MPa), order 1 and 2 at h 2 mm. Separated, the pair opens: the mean y displacement of Q's face y = "
    "5 mm minus P's within its gate of the solver's 1.41246e-7 m, and the model's strain energy of its 4.35219e-6 J; "
    "gates as LS7's (the opening's edges are singular, so they are wide at order 1: opening 64.1 % and 16.9 %, energy "
    "52.1 % and 12.4 %). Bonded, the opening is zero (at most 1e-9 of the largest |u|, the two faces being one) and the "
    "energy the solver's bonded 1.06594e-6 J within 20.5 % and 2.2 %.")
TEXT["LS9"] = (
    "A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by "
        "side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a "
        "slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along "
        "the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main "
        "bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run "
        "ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm "
        "(it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that "
        "triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on "
        "each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds "
        "one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). "
    "Natural frequencies, E's top held, six modes, order 1 and 2 at h 2 mm. Separated, each within its gate of the "
    "solver's 52245.4, 61962.4, 68519.5, 75219.1, 105231 and 128041 Hz (gates as LS7's, the largest over the six "
    "modes: 40.1 % at order 1, 6.5 % at order 2). Bonded, the solver's bonded 53895.0, 62009.4, 70049.9, 128011, "
    "135679 and 138748 Hz within 18.3 % and 1.1 %: at order 2 modes 4 and 5, the pair's, lie far outside the other "
    "state's gates.")

TEXT["LS10"] = (
    "Steel blocks P (body3, x 0 to 10, y 0 to 5 mm) and Q (body8, y 5 to 10 mm), z 0 to 5 mm, separated from each "
    "other, with a steel block at each end of their shared face bonded to both, R (body12, x -5 to 0 mm) and T "
    "(body16, x 10 to 15 mm), each y 0 to 10 mm: the face's edges x = 0 and 10 mm lie on R and T. P's face y = 0 at "
    "400 K, Q's face y = 10 mm at 300 K, P's and Q's bottoms (z = 0) held; a thermo_structural study of P and Q only "
    "(bodies), reference 300 K, whose heat is solved on the whole model's mesh; order 1 and 2 at h 12 mm and order 1 "
    "at h 1.25 mm, each beside a steady heat run of the whole model at the same size (the same mesh). The share of "
    "the pair's face on triangles the heat's mesh leaves whole (all three nodes held to both blocks through R or T) is "
    "measured on the heat run's own mesh: on P's faces on y = 5 mm, those whose three nodes are also Q's, by area. At "
    "h 12 mm it must be above 10 % (the face's only nodes are its corners, on R and T) and at h 1.25 mm at most 10 %. "
    "Each run, the heat run's and the listed one's, must give W-SEPARATED-COARSE for ~body3|body8 exactly when that "
    "share is above 10 % (version 17 section 16), once, with params.share the measured share within 1e-9; and the "
    "listed study's heat must be the heat run's, each condition's heat rate within 1e-10. On "
    "claude/cad25-listed-split-cases 8f7fcdec8d the listed study gives no warning at h 12 mm, where its heat (8.75 W, "
    "against 5.10 W at h 1.25 mm) crosses the pair as if it were bonded; the heat run, and the study listing no "
    "bodies, give it.")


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
    cases.append({"id": "LS1", "status": "wired", "steps": steps,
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
    cases.append({"id": "LS2", "status": "wired", "steps": steps,
                  "title": "The same two blocks' natural frequencies: each of one block's, twice"})

    # LS3: only one block loaded: the other does not move at all
    zero = {"zero_on": {"body": "body12", "tol_of_max": ROUNDING, "energy_tol_of_total": ROUNDING ** 2 * 1e3}}
    steps = [{"op": "start", "fixture": "pair_on_plate"}, *pair, separated("body8", "body12"), *hold,
             cond("pressure", [pf("end")], pa=1e6)]
    steps += [{"op": "run", "label": f"loaded-{tag}", "study": structural(order, listed, curved), "h_mm": 2.5,
               "expect": zero} for order, curved, tag in SHAPES]
    cases.append({"id": "LS3", "status": "wired", "steps": steps,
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
    cases.append({"id": "LS4", "status": "wired", "steps": steps,
                  "title": "What must not change: a stack that shares no edge, every body listed, two bonded blocks"})

    # LS5: two listed blocks meeting at a point only, both bonded to the left-out plate
    steps = [{"op": "start", "fixture": "point_layout"}, *pair, *hold, cond("pressure", [pf("end")], pa=1e6)]
    steps += [{"op": "run", "label": f"point-{tag}", "study": structural(order, listed, curved), "h_mm": 2.5,
               "expect": zero} for order, curved, tag in SHAPES]
    cases.append({"id": "LS5", "status": "wired", "steps": steps,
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
    cases.append({"id": "LS6", "status": "wired", "steps": steps,
                  "title": "The listed bodies against each listed alone on the same model: equal at rounding"})

    cases += wrap_cases()
    cases.append(strip_case())
    for c in cases:
        c["expect_text"] = TEXT[c["id"]]
    return cases


def strip_case():
    """LS10: a listed thermo_structural study whose heat, solved on the whole model's mesh, leaves a separated pair
    whole on a coarse mesh: the warning its heat run gives."""
    q = ("body8", "extrude6", "sketch5")
    steps = [{"op": "start", "fixture": "strip_pair"},
             *[dict(material(b), thermal_expansion=1.2e-5) for b in ("body3", "body8", "body12", "body16")],
             separated("body3", "body8"),
             cond("fixed_temperature", [face("side/bottom")], kelvin=400.0),
             cond("fixed_temperature", [face("side/b-top", *q)], kelvin=300.0),
             cond("fixed", [face("start")]), cond("fixed", [face("start", *q)])]
    for order, h in ((1, 12.0), (2, 12.0), (1, 1.25)):
        tag = f"o{order}-h{h:g}"
        coarse = {"pair": ["body3", "body8"], "tag": "~body3|body8", "mesh_of": f"heat-{tag}", "axis": 1,
                  "at_mm": 5.0, "above": 0.1, "share_above": h == 12.0}
        steps += [{"op": "run", "label": f"heat-{tag}", "study": {"kind": "steady_heat", "element_order": order},
                   "h_mm": h, "expect": {"separated_coarse": coarse}},
                  {"op": "run", "label": f"thermo-{tag}",
                   "study": {"kind": "thermo_structural", "reference_kelvin": 300.0, "element_order": order,
                             "bodies": ["body3", "body8"]},
                   "h_mm": h, "expect": {"separated_coarse": coarse,
                                         "heat_as_run": {"run": f"heat-{tag}", "tol_rel": ROUNDING_REL}}}]
    return {"id": "LS10", "status": "registered", "registered_against": "claude/cad25-listed-split-cases 8f7fcdec8d",
            "steps": steps, "title": "A listed thermo-structural study whose heat the coarse mesh joins across a "
                                     "separated pair: the warning its heat run gives"}


def wrap_cases():
    """LS7 to LS9: the wrapped pair, separated and then bonded, against cad_separated_reference.py."""
    start = [{"op": "start", "fixture": "l_wrap"}, *[material(b) for b in ("body3", "body8", "body12")],
             separated("body8", "body3")]
    bonded = {"op": "set_interface", "bodies": ["body8", "body3"], "state": "bonded"}
    hot = [cond("fixed_temperature", [face("side/bottom")], kelvin=400.0),
           cond("fixed_temperature", [face("side/b-top", *W_Q)], kelvin=300.0)]
    held = [cond("fixed", [face("end", *W_E)])]
    pull = [cond("pressure", [face("side/bottom")], pa=-1e6), cond("pressure", [face("side/b-top", *W_Q)], pa=-1e6)]
    pair = ["body3", "body8"]
    runs = {"heat": [(1, 4.0), (1, 2.0), (2, 2.0)], "statics": [(1, 2.0), (2, 2.0)], "modes": [(1, 2.0), (2, 2.0)]}

    def label(state, kind, order, h):
        return f"{'' if state == 'separated' else 'bonded-'}{kind}-o{order}" + ("-h4" if h == 4.0 else "")

    def gate(state, quantity, order, h):
        return {"rel": wrap_gate(state, quantity, order, (1, 2) if h == 4.0 else (2, 4))}

    # every run's mesh must hold the defect's trigger, a triangle of the pair's face with all three nodes on E
    corner = {"corner_triangle": {"bodies": pair, "third": "body12", "axis": 1, "at_mm": 5.0}}

    def expect(state, kind, order, h):
        if kind == "heat":
            return {**corner, "mean_difference": {"bodies": pair, "value": wrap_value(state, "difference_k"),
                                                  "tol": gate(state, "difference_k", order, h)}}
        if kind == "statics":
            opening = ({"value": wrap_value(state, "opening_m"), "tol": gate(state, "opening_m", order, h)}
                       if state == "separated" else {"value": 0.0, "tol": {"of_umax": ROUNDING}})
            return {**corner, "opening": {"bodies": pair, "axis": 1, "at_mm": 5.0, **opening},
                    "energy_total": {"value": wrap_value(state, "energy_j"), "tol": gate(state, "energy_j", order, h)}}
        return {**corner, "frequencies": {"values": wrap_value(state, "frequencies_hz"),
                                          "tol": gate(state, "frequencies_hz", order, h)}}

    def study(kind, order):
        return {"heat": {"kind": "steady_heat", "element_order": order}, "statics": structural(order),
                "modes": modes(order, 6)}[kind]

    out = []
    for cid, kind, setup in (("LS7", "heat", hot), ("LS8", "statics", held + pull), ("LS9", "modes", held)):
        steps = [*start, *setup]
        for state in ("separated", "bonded"):
            if state == "bonded":
                steps.append(bonded)
            steps += [{"op": "run", "label": label(state, kind, order, h), "study": study(kind, order), "h_mm": h,
                       "expect": expect(state, kind, order, h)} for order, h in runs[kind]]
        out.append({"id": cid, "status": "wired", "registered_against": "main bceb81a425", "steps": steps,
                    "title": {"heat": "Two separated blocks wrapped by a third on two sides: steady heat through "
                                      "the third only",
                              "statics": "Two separated blocks wrapped by a third on two sides: pulled apart, they "
                                         "open",
                              "modes": "Two separated blocks wrapped by a third on two sides: their natural "
                                       "frequencies"}[kind]})
    return out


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
