# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Writes cad_modes_cases.json, the CAD natural frequency corpus (contract version 17 section 8), from
cad_modes_oracle.py and the stored scikit-fem record of tests/simcase/reference_values/skfem.

    python tests/simcase/cad_modes_values.py           # rewrite the corpus
    python tests/simcase/cad_modes_values.py --check   # exit 1 if the file differs from what this writes

Every number in the corpus comes from here; test_cad_modes_corpus.py recomputes them. The fixtures are the
stage 6b documents (cad_structure_cases.json) with other dimensions. Nothing here runs a solver of the
product."""
import copy
import json
import sys
from pathlib import Path

import cad_modes_oracle as O

HERE = Path(__file__).parent
OUT = HERE / "cad_modes_cases.json"
STRUCTURE = json.loads((HERE / "cad_structure_cases.json").read_text(encoding="utf-8"))
SKFEM = HERE / "reference_values" / "skfem" / "cad_modes_cantilever3d.json"

MATERIALS = {
    "steel_nu0": {"young_modulus": 200e9, "poisson_ratio": 0.0, "density": 7850.0},
    "aluminium_nu0": {"young_modulus": 70e9, "poisson_ratio": 0.0, "density": 2700.0},
    "steel": {"young_modulus": 200e9, "poisson_ratio": 0.3, "density": 7850.0},
}
SIDES = ["side/left", "side/right", "side/bottom", "side/top"]


def face(name, body="body3", feature="extrude2", sketch="sketch1"):
    return f"{body}/{feature}/{sketch}/{name}"


def box(width, height, depth):
    """The stage 6b one-body document with its sketch dimensions and extrude depth set (mm)."""
    doc = copy.deepcopy(STRUCTURE["fixtures"]["beam"])
    sketch, extrude = doc["commands"]
    for c in sketch["constraints"]:
        if c["id"] == "width":
            c["value"] = width
        if c["id"] == "height":
            c["value"] = height
    pts = {p["id"]: p for p in sketch["points"]}
    s = min(1.0, width / 10, height / 10)          # the stage 6b offsets, smaller on a small sketch
    pts["a"]["xy"] = [0.4 * s, -0.2 * s]
    pts["b"]["xy"] = [width + 0.7 * s, 0.9 * s]
    pts["c"]["xy"] = [width - 0.6 * s, height + 0.3 * s]
    pts["d"]["xy"] = [-0.5 * s, height - 0.8 * s]
    extrude["depth"] = depth
    return doc


def bar_pair(first, second):
    """Two 10 x 10 mm square bars along z bonded end to end: body3 (depth ``first``) and on its end body7
    (depth ``second``); the stage 6b stacked_bond document with other depths."""
    doc = copy.deepcopy(STRUCTURE["fixtures"]["stacked_bond"])
    for c in doc["commands"]:
        if c["op"] == "sketch":
            pre = "r-" if c["id"] == "sketch5" else ""        # the stage 6b document's second sketch
            for k in c["constraints"]:
                if k["id"] in (pre + "width", pre + "height"):
                    k["value"] = 10
            pts = {p["id"]: p for p in c["points"]}
            pts[pre + "b"]["xy"], pts[pre + "c"]["xy"], pts[pre + "d"]["xy"] = [10.7, 0.9], [9.4, 10.3], [-0.5, 9.2]
        if c["op"] == "extrude":
            c["depth"] = first if c["body"] == "body3" else second
    return doc


def material(body, name, **changes):
    step = {"op": "set_material", "body": body, **MATERIALS[name]}
    step.update(changes)
    return {k: v for k, v in step.items() if v is not None}


def cond(kind, faces, **values):
    return {"op": "set_condition", "kind": kind, "faces": faces, **values}


def modes_study(count, order, **extra):
    return {"kind": "modes", "count": count, "element_order": order, **extra}


def stored_values():
    """The arrays of the stored scikit-fem record, by name."""
    record = json.loads(SKFEM.read_text(encoding="utf-8"))
    return record, {v["name"]: v["data"] if len(v["shape"]) == 1 else
                    [v["data"][i * v["shape"][1]:(i + 1) * v["shape"][1]] for i in range(v["shape"][0])]
                    for v in record["values"]}


# Cases that ran through the runner and met every gate, on the merged tree of the solve (2026-12-31;
# MO1, MO8, MO9 and MO10 after the changes decided for them).
WIRED = ("MO1", "MO2", "MO3", "MO4", "MO5", "MO6", "MO7", "MO8", "MO9", "MO10", "MO11", "MO12")
RUNNER = "pytest:tests/simcase/test_cad_modes_runner.py::test_case[{}]"


def build():
    m = MATERIALS
    steel, s0, al = m["steel"], m["steel_nu0"], m["aluminium_nu0"]
    record, sk = stored_values()
    cases = []

    # MO1: the bar, axial modes, held-free then held-held, orders 1 and 2 at three sizes
    ff = O.bar_axial_hz(0.1, s0["young_modulus"], s0["density"], 3, "held-free")
    hh = O.bar_axial_hz(0.1, s0["young_modulus"], s0["density"], 3, "held-held")
    floor = O.non_axial_floor_hz(0.01, s0["young_modulus"], s0["poisson_ratio"], s0["density"])
    lateral = cond("symmetry", [face(s) for s in SIDES])
    mass_bar = s0["density"] * 0.1 * 0.01 * 0.01

    def axial_converge(order, sizes, ref, ends):
        step = {"op": "converge_modes", "study": modes_study(3, order), "h_mm": sizes,
                "compare": {"by": "rank", "modes": [1, 2, 3]}, "reference_hz": ref, "ends": ends,
                "error_falls_at_every_size": True,
                "order_on": {"mesh": "even_divisions", "of_h_mm": sizes[0], "divisions": 2,
                             "split": "each tetrahedron into eight (scikit-fem MeshTet.refined)",
                             "solver": "simcase.solve_structural_modes3d", "pair": "the last two levels"},
                "order_min": 1.7 if order == 1 else 3.4}
        step["order_on_modes"] = [1, 2, 3]
        step["rounding_floor"] = {"factor": 100, "of": "relative_rounding", "must_hold_on_modes": [3]}
        if order == 2:
            step["finest_error_rel_max"] = 1e-4
        step["expect_mass_kg"] = {"value": mass_bar, "tol": {"rel": 1e-9}}
        return step

    cases.append({
        "id": "MO1", "criteria": [1, 2], "status": "registered",
        "title": "A bar's axial frequencies converge at the element order to (2n - 1) c / 4L and n c / 2L",
        "start": "bar",
        "steps": [
            material("body3", "steel_nu0"), lateral, cond("fixed", [face("start")]),
            axial_converge(1, [10, 5, 2.5], ff, "held-free"), axial_converge(2, [20, 10, 5], ff, "held-free"),
            cond("fixed", [face("end")]),
            axial_converge(1, [10, 5, 2.5], hh, "held-held"), axial_converge(2, [20, 10, 5], hh, "held-held"),
        ],
        "expect_text": (
            "A 10 x 10 x 100 mm bar along z, E 200 GPa, nu 0, rho 7850 kg/m3, its four sides held by symmetry, "
            "first start held (held-free), then start and end held (held-held). With nu 0 and the sides held "
            "the three-dimensional bar has the one-dimensional axial modes f_n = (2n - 1) c / (4 L) and n c / (2 L), "
            "c = sqrt(E / rho) = 5047.5 m/s: 12618.86, 37856.58, 63094.31 Hz and 25237.72, 50475.45, 75713.17 Hz. "
            f"Every other mode varies across the section and lies above c_s / (2 b) = {floor:.0f} Hz, so the three "
            "lowest modes of the list are the axial ones and are compared by rank, each on its own. The mesher's "
            "sizes, order 1 at h 10, 5, 2.5 mm and order 2 at h 20, 10, 5 mm: each mode's relative error falls at "
            "every step, and at order 2 all three are within 1e-4 at 5 mm. The order is read on even divisions, "
            "because the mesher does not divide a mesh evenly when the size is halved: the mesher's coarsest mesh "
            "(h 10 mm at order 1, h 20 mm at order 2) and that mesh split twice, each tetrahedron into eight "
            "(scikit-fem's MeshTet.refined; the supports chosen on the box's planes), solved by "
            "simcase.solve_structural_modes3d. On the last pair of these three levels each mode's error falls at "
            "order at least 1.7 at order 1 and 3.4 at order 2 (a frequency's error goes as h^2 at order 1, h^4 at "
            "order 2). Section 8 gates the order where rounding does not reach it: a mode's order is gated where its "
            "error at both levels of the pair is above 100 times that solve's relative_rounding for the mode, and the "
            "third mode must be so gated (the first may fall under the floor and is then reported). Until "
            "2026-12-31 the order was read between the last two of the mesher's sizes; the first run missed it "
            "there, as the acceptance page reports. The sizes were chosen from the closed form's expected error (one-dimensional "
            "quadratic elements, relative error near (k h)^4 / 2880, checked on scikit-fem's structured meshes in "
            "test_crosscheck_skfem_cad_modes.py), not from any run of the engine. values.mass_kg is rho V = 0.0785 kg."),
    })

    # MO2: the slender cantilever at order 2 against Timoshenko beam theory
    a, i_z, i_y = O.rectangle(0.01, 0.005)
    tz = O.timoshenko_cantilever_hz(0.2, steel["young_modulus"], steel["poisson_ratio"], steel["density"], a, i_z, 2)
    ty = O.timoshenko_cantilever_hz(0.2, steel["young_modulus"], steel["poisson_ratio"], steel["density"], a, i_y, 2)
    mo2_ref = [tz[0], ty[0], tz[1], ty[1]]
    gap = sk["gap_to_timoshenko"]
    coarse = [sk["frequency_hz"][0][j] / r - 1 for j, r in zip(sk["bending_modes"], mo2_ref)]
    cases.append({
        "id": "MO2", "criteria": [3], "status": "registered",
        "title": "A slender cantilever's first two bending pairs at order 2 are within 1 % of Timoshenko's beam",
        "start": "cantilever",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            {"op": "run", "study": modes_study(4, 2), "h_mm": 2.5, "label": "mo2",
             "expect": {"modes": [{"axis": ax, "frequency_hz": {"value": f, "tol": {"rel": 0.01}}}
                                  for ax, f in zip(["z", "y", "z", "y"], mo2_ref)]}},
        ],
        "expect_text": (
            "A 200 x 10 x 5 mm steel cantilever (x along it, 10 mm in y, 5 mm in z; E 200 GPa, nu 0.3, rho 7850), "
            "side/left held, order 2 at h 2.5 mm, count 4. Timoshenko's beam with Cowper's shear coefficient "
            "10 (1 + nu) / (12 + 11 nu) gives bending in z 101.8725 and 636.5606 Hz and in y 203.4459 and "
            "1260.3364 Hz (cad_modes_oracle.py, Huang's closed frequency equation, to rounding). The four lowest "
            "modes are these two pairs in "
            "the order z, y, z, y; each mode's axis is the axis of its largest effective mass, and each "
            "frequency is within 1 % of the beam's. The beam leaves out the clamp's hold on the section's Poisson "
            "contraction: an independent three-dimensional solve of the same part (scikit-fem P2 on structured "
            "meshes, reference_values/skfem/cad_modes_cantilever3d.json) is above the beam by "
            + ", ".join(f"{100 * g:.2f} %" for g in gap)
            + f" (z, y, z, y, extrapolated), and by at most {100 * max(coarse):.2f} % at 5 mm, so the gate holds "
              "that difference with room for the route's own discretization."),
    })

    # MO3: the square cantilever, the two modes of a pair are equal
    a3, i3, _ = O.rectangle(0.01, 0.01)
    t3 = O.timoshenko_cantilever_hz(0.2, steel["young_modulus"], steel["poisson_ratio"], steel["density"], a3, i3, 2)
    cases.append({
        "id": "MO3", "criteria": [3, 5], "status": "registered",
        "title": "A square cantilever's two bending modes of a pair are equal within 1e-3, and a repeated run repeats",
        "start": "cantilever_square",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            {"op": "run", "study": modes_study(4, 2), "h_mm": 5, "label": "mo3_coarse", "expect": {}},
            {"op": "run", "study": modes_study(4, 2), "h_mm": 2.5, "label": "mo3",
             "expect": {"pairs": [{"modes": [1, 2], "split_rel_max": 1e-3}, {"modes": [3, 4], "split_rel_max": 1e-3}],
                        "reported": {"timoshenko_hz": t3}}},
            {"op": "repeat", "label": "mo3", "expect": {"frequencies": "bit_for_bit"}},
        ],
        "expect_text": (
            "A 200 x 10 x 10 mm steel cantilever, side/left held, order 2, count 4, at h 5 then 2.5 mm. A square "
            "section bends alike in y and z, so modes 1 and 2, and 3 and 4, are pairs; on an unstructured mesh "
            "they split a little. At 2.5 mm |f2 - f1| / f1 and |f4 - f3| / f3 are at most 1e-3 (the 5 mm run is "
            "reported only). The run at 2.5 mm repeated on the same document gives the same frequencies bit for "
            "bit (section 4: the record fixes a mode's sign so that a run repeats; equal frequencies are compared "
            "as frequencies). Timoshenko's beam is reported beside them, 203.4459 and 1260.3364 Hz, not gated."),
    })

    # MO4: two bonded bars of different materials in series
    series = O.series_bar_hz((0.06, s0["young_modulus"], s0["density"]), (0.04, al["young_modulus"], al["density"]),
                             3, area=1e-4)
    cases.append({
        "id": "MO4", "criteria": [1, 4], "status": "registered",
        "title": "Two bonded bars of steel and aluminium in series: the roots of tan(k1 L1) tan(k2 L2) = Z1 / Z2",
        "start": "bar_pair",
        "steps": [
            material("body3", "steel_nu0"), material("body7", "aluminium_nu0"),
            cond("symmetry", [face(s) for s in SIDES]
                 + [face(s.replace("/", "/r-"), "body7", "extrude6", "sketch5") for s in SIDES]),
            cond("fixed", [face("start")]),
            {"op": "run", "study": modes_study(3, 2), "h_mm": 5, "label": "mo4",
             "expect": {"modes_by_rank": [{"frequency_hz": {"value": f, "tol": {"rel": 1e-3}}} for f in series],
                        "bodies": {"body3": {"mass_kg": {"value": 7850 * 6e-6, "tol": {"rel": 1e-9}}},
                                   "body7": {"mass_kg": {"value": 2700 * 4e-6, "tol": {"rel": 1e-9}}}}}},
        ],
        "expect_text": (
            "A 10 x 10 mm steel bar 60 mm long (body3, start held) with an aluminium bar 40 mm long bonded on its "
            "end (body7, free end), both nu 0 and all eight sides held by symmetry, order 2 at h 5 mm, count 3. "
            "The one-dimensional modes: u = sin(k1 z) in the steel, cos(k2 (L - z)) in the aluminium, equal "
            "displacement and force at the joint, so tan(k1 L1) tan(k2 L2) = Z1 / Z2 (section 8; the oracle solves "
            "it as Z1 cos(k1 L1) cos(k2 L2) = Z2 sin(k1 L1) sin(k2 L2), with no poles) with Z = A sqrt(E rho), "
            "body 1 the held steel: 16369.28, 35519.54, 63197.39 Hz, each within 1e-3. Both bodies' other modes lie "
            "above 178 kHz (MO1's bound). With equal materials the equation gives MO1's held-free bar exactly, "
            "which the corpus test checks. Each body's mass_kg is rho V."),
    })

    # MO5: half of a symmetric body against the whole
    cases.append({
        "id": "MO5", "criteria": [2], "status": "registered",
        "title": "Half the cantilever with a symmetry plane finds the whole's symmetric modes within 1e-3",
        "start": "cantilever",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            {"op": "run", "study": modes_study(6, 2), "h_mm": 2, "label": "whole", "expect": {}},
            {"op": "start", "fixture": "cantilever_half"},
            material("body3", "steel"), cond("fixed", [face("side/left")]), cond("symmetry", [face("side/top")]),
            {"op": "run", "study": modes_study(3, 2), "h_mm": 2, "label": "half",
             "expect": {"each_in": {"label": "whole", "rel_max": 1e-3},
                        "axes": ["z", "z", "z"]}},
        ],
        "expect_text": (
            "MO2's cantilever whole (y from 0 to 10 mm) and its half (y from 0 to 5 mm, side/top at y = 5 held by "
            "symmetry), both order 2 at h 2 mm. The half keeps only the modes symmetric about y = 5: bending in z "
            "(the three lowest, 102, 638 and 1779 Hz in the independent solve), not bending in y or torsion, "
            "whose motion crosses the plane. Each of the half's three frequencies has a frequency in the whole's "
            "list of six within 1e-3, and each of the half's modes has its largest effective mass along z. The "
            "two runs are on different meshes, so the gate holds their two discretization errors; the size is "
            "chosen so that the independent solve's own error there is at most "
            f"{max(abs(e) for e in sk['near_mo5_error_rel']):.1e} (the stored record's 100 x 5 x 3 level)."),
    })

    # MO6: effective masses of MO1's held-free bar
    cases.append({
        "id": "MO6", "criteria": [4], "status": "registered",
        "title": "The held-free bar's effective masses along it are 8 / ((2n - 1)^2 pi^2) of its mass",
        "start": "bar",
        "steps": [
            material("body3", "steel_nu0"), lateral, cond("fixed", [face("start")]),
            {"op": "run", "study": modes_study(3, 2), "h_mm": 5, "label": "mo6",
             "expect": {"effective_mass_share": [
                 {"axis": "z", "value": O.bar_effective_mass_fraction(n), "tol": {"rel": 1e-3}} for n in (1, 2, 3)],
                 "effective_mass_other_axes_max_share": 1e-6,
                 "effective_mass_other_axes_max_kg": 1e-6 * mass_bar, "sum_at_most_mass": True}},
        ],
        "expect_text": (
            "MO1's held-free bar at order 2 and h 5 mm. Section 4's effective mass (phi^T M e)^2 / (phi^T M phi), "
            "e the unit motion of every node along z, over values.mass_kg is 8 / ((2n - 1)^2 pi^2) for mode n: "
            "0.810569, 0.090063, 0.032423, each within 1e-3; along x and y at most 1e-6 of the mass (7.85e-8 kg, "
            "an absolute bound); and the "
            "shares along each axis sum to at most 1 (section 4's check). The continuum share counts the held "
            "nodes in e, as section 4 says (every node); an e over the free nodes alone differs near the support "
            "by about (h / L)^2."),
    })

    # MO7: a structural and a modes study on one document with a pressure
    cases.append({
        "id": "MO7", "criteria": [5], "status": "registered",
        "title": "A pressure takes no part in a modes study: the frequencies are those without it, bit for bit",
        "start": "cantilever",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            cond("pressure", [face("side/top")], pa=1e6),
            {"op": "add_study", "study": {"id": "study91", "kind": "structural", "element_order": 2}},
            {"op": "add_study", "study": {"id": "study92", "name": "Frequencies", **modes_study(4, 2)}},
            {"op": "run", "study": "study91", "h_mm": 2.5, "label": "static", "expect": {"done": True}},
            {"op": "run", "study": "study92", "h_mm": 2.5, "label": "loaded",
             "expect": {"unused_loads": "the pressure condition's ID"}},
            {"op": "remove_condition", "faces": [face("side/top")], "kind": "pressure"},
            {"op": "run", "study": "study92", "h_mm": 2.5, "label": "unloaded",
             "expect": {"unused_loads": None, "frequencies_equal": {"label": "loaded", "bit_for_bit": True},
                        "mesh_key_equal": {"label": "loaded"},
                        "mass_kg": {"value": steel["density"] * 0.2 * 0.01 * 0.005, "tol": {"rel": 1e-9}}}},
            {"op": "remove_condition", "faces": [face("side/left")], "kind": "fixed"},
            cond("displacement", [face("side/left")], dx=0.0, dy=0.0, dz=0.0),
            {"op": "run", "study": "study92", "h_mm": 2.5, "label": "zero_displacement", "expect": {}},
            {"op": "remove_condition", "faces": [face("side/left")], "kind": "displacement"},
            cond("displacement", [face("side/left")], dx=0.1, dy=0.0, dz=0.0),
            {"op": "run", "study": "study92", "h_mm": 2.5, "label": "displaced",
             "expect": {"frequencies_equal": {"label": "zero_displacement", "bit_for_bit": True}}},
        ],
        "expect_text": (
            "MO2's cantilever, side/left held, a 1 MPa pressure on side/top, a structural study and a modes study "
            "(count 4, order 2) on one document, h 2.5 mm. The structural study runs. The modes record lists the "
            "pressure's ID in values.unused_loads. With the pressure removed, the modes study runs again on the "
            "same mesh (its mesh_key is the same) and gives the same frequencies bit for bit, with no "
            "unused_loads key (section 4: only when there are any), and values.mass_kg is rho V = 0.0785 kg. Then "
            "side/left is held by a displacement support instead, all three components, first with dx = dy = dz = "
            "0 and then with dx = 0.1 mm: the body vibrates about the displaced position, and in this linear study "
            "the frequencies are those with the value 0, bit for bit (section 3)."),
    })

    # MO8: an imported STEP part against an independent code on the same ten-node mesh
    cases.append({
        "id": "MO8", "criteria": [6], "status": "registered",
        "title": "An imported STEP part at order 2 agrees with scikit-fem on the same ten-node mesh within 1e-6",
        "start": "step:truck_quarter_tube.step",
        "steps": [
            material("body3", "steel"),
            cond("fixed", ["every planar face whose points all have the least z"]),
            {"op": "run", "study": modes_study(6, 2), "h_mm": 2, "label": "mo8", "expect": {}},
            {"op": "same_mesh_reference", "label": "mo8", "reference": "cad_modes_reference.same_mesh_modes",
             "expect": {"frequency_rel_max": 1e-6, "count": 6, "mesh_sha256": "reported",
                        "if_mesh_not_whole": "not_compared"}},
        ],
        "expect_text": (
            "tests/simcase/data/cad_step/truck_quarter_tube.step (one solid, 15 x 15 x 8 mm, a quarter of a tube) "
            "imported, steel, every planar face whose points all have the least z held (the file splits that plane "
            "into two faces, and both are held), order 2 at h 2 mm, count 6. The record's mesh "
            "is solved again by cad_modes_reference.py: scikit-fem 12.0.2 ElementTetP2 on the record's "
            "tetrahedra with straight edges (section 3), the stiffness with an order 2 rule and the consistent "
            "mass with an order 4 rule (both exact), every node of the held faces' triangles held (vertices and "
            "edge midpoints), and the six lowest frequencies by shift-invert. Each of the record's six "
            "frequencies is within 1e-6 of the reference's; the two codes solve the same algebraic problem, so "
            "they differ by rounding only. The mesh is the run's, not stored: a change of the mesher (or of its "
            "kernel or platform) changes both sides alike. The runner writes the SHA-256 of the mesh it solved; if "
            "the record's mesh cannot be read whole (its nodes, its tetrahedra and the held faces' triangles), the "
            "case is reported as not compared, never as passed."),
    })

    # MO9: the refusals of sections 2, 3 and 5
    s = "/studies/0"
    mo9 = [
        {"study": {"kind": "modes", "element_order": 2}, "code": "CAD_SCHEMA", "path": f"{s}/count", "why": "count absent"},
        {"study": {"kind": "modes", "count": 2.5}, "code": "CAD_SCHEMA", "path": f"{s}/count", "why": "not a whole number"},
        {"study": {"kind": "modes", "element_order": 2, "count": 4}, "code": "CAD_SCHEMA", "path": f"{s}/count",
         "why": "out of order (count comes before element_order)"},
        {"study": {"kind": "modes", "count": 0}, "code": "CAD_RANGE", "path": f"{s}/count", "why": "below 1"},
        {"study": {"kind": "modes", "count": 41}, "code": "CAD_RANGE", "path": f"{s}/count", "why": "above 40"},
        {"study": {"kind": "modes", "count": 4}, "document_version": 16, "code": "CAD_SCHEMA", "path": f"{s}/kind",
         "why": "the kind in a version 16 document"},
        {"study": {"kind": "modes", "count": 4, "element_shape": "straight"}, "code": "CAD_SCHEMA",
         "path": f"{s}/element_shape", "why": "not a key of this kind (readers refuse unknown keys at their path)"},
        {"study": {"kind": "modes", "count": 4, "acceleration_m_s2": [0, 0, -9.81]}, "code": "CAD_SCHEMA",
         "path": f"{s}/acceleration_m_s2", "why": "not a key of this kind"},
        {"material": {"density": None}, "study": {"kind": "modes", "count": 4}, "code": "CAD_MATERIAL_PROPERTY",
         "params": {"body": "body3", "material": "material_of:body3", "property": "density"},
         "why": "no density (section 3)"},
        {"material": {"poisson_ratio": None, "density": None}, "study": {"kind": "modes", "count": 4},
         "code": "CAD_MATERIAL_PROPERTY", "params": {"body": "body3", "material": "material_of:body3",
                                                    "property": "poisson_ratio"},
         "why": "the elastic properties are checked before density"},
        {"material": {"young_modulus": {"kelvin": [250.0, 600.0], "values": [2.1e11, 1.9e11]}},
         "study": {"kind": "modes", "count": 4}, "code": "CAD_MATERIAL_RANGE",
         "params": {"reason": "no_temperature", "material": "material_of:body3", "property": "young_modulus",
                    "study": "the modes study's ID"}, "why": "a young_modulus table (version 14 section 4)"},
        {"supports": [], "study": {"kind": "modes", "count": 4}, "code": "CAD_STRUCTURE_ANCHOR",
         "params": {"reason": "none", "bodies": ["body3"]}, "why": "no support"},
        {"start": "plate", "supports": [{"kind": "symmetry", "faces": [face("start")]}],
         "study": {"kind": "modes", "count": 4}, "h_mm": 2, "code": "CAD_STRUCTURE_ANCHOR",
         "params": {"reason": "rigid", "bodies": ["body3"],
                    "free": [{"kind": "translation", "axis": "x"}, {"kind": "translation", "axis": "y"},
                             {"kind": "rotation", "axis": "z", "point_mm": [10.0, 5.0, 2.5]}]},
         "why": "one symmetry plane leaves a rigid motion (stage 6b RF2's params)"},
        {"start": "cube_1mm", "supports": [{"kind": "fixed", "faces": [face("start")]}],
         "study": {"kind": "modes", "count": 40, "element_order": 1}, "h_mm": 2, "code": "CAD_STRUCTURE",
         "params": {"reason": "modes_count", "count": 40,
                    "limit": "3 x (the run's mesh nodes not on the held face), counted from the mesh route"},
         "why": "count above the mesh's free displacement components (section 5)"},
        {"env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": "200"},
         "study": {"kind": "modes", "count": 4, "element_order": 2}, "h_mm": 1, "code": "CAD_MESH_LIMIT",
         "params": {"tetrahedra": "> 0", "volume_tetrahedra": "> 0", "whole": True, "h_mm": 1.0,
                    "curve_tolerance_mm": 0.1, "graded_share": 0.0, "reason": "memory", "estimate": "> 200",
                    "limit": 200},
         "why": "the estimate before meshing above the run's memory (section 6)"},
        {"start": "block30", "supports": [{"kind": "fixed", "faces": [face("start")]}],
         "env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": "1650"},
         "study": {"kind": "modes", "count": 4, "element_order": 2}, "h_mm": 2, "code": "CAD_STRUCTURE",
         "params": {"reason": "modes_memory", "unknowns": "> 0", "factor_mb": "> 1650", "limit_mb": 1650,
                    "element_order": 2},
         "why": "the factorization's count above the run's memory (section 6): a blunt block, whose count is above "
                "the estimate after meshing (19249 tetrahedra: 145 + 57.14 MB per 1000 is 1245 MB; the count, "
                "13.4 bytes per entry of 149.8 million over what the run holds, at least 2059 MB)"},
        {"env": {"OPENPHYSICS_CAD_MEMORY_LIMIT_MB": None},
         "study": {"kind": "modes", "count": 40, "element_order": 2}, "h_mm": 1,
         "code": "CAD_RESULT_LIMIT",
         "params": {"reason": "record", "values": "120 x (the run's mesh nodes)", "limit": 5000000},
         "why": "40 x 3 x nodes above 5e6 (section 6)"},
    ]
    cases.append({
        "id": "MO9", "criteria": [7], "status": "registered",
        "title": "The refusals of sections 2, 3 and 5: code, path and params",
        "start": "cantilever",
        "steps": [material("body3", "steel"), cond("fixed", [face("side/left")])]
        + [{"op": "refused", "h_mm": 2.5, **r} for r in mo9],
        "expect_text": (
            "Each item starts from MO2's cantilever (steel, side/left held) unless it names another start, "
            "changes what it lists, and is refused with exactly that code and path (document checks) or params "
            "(run checks); a params value written as a phrase is computed by the runner as it says. Section 5's "
            "CAD_STRUCTURE reason modes (the engine's own refusals) is not made to happen here: the engine's tests "
            "cover it. The refusal of a version 17 file by a version 16 reader belongs to the readers' shared "
            "fixtures (section 9)."),
    })

    # MO10: a sweep of the cantilever's thickness
    cases.append({
        "id": "MO10", "criteria": [8], "status": "registered",
        "title": "A sweep of the cantilever's thickness: each point's frequencies are those of a single run, bit for bit",
        "start": "cantilever",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            {"op": "add_study", "study": {"id": "study91", "name": "Frequencies", **modes_study(4, 2)}},
            {"op": "sweep", "study": "study91", "parameter": {"kind": "feature", "feature": "extrude2", "key": "depth"},
             "values": [4.0, 5.0, 6.0], "h_mm": 2.5,
             "expect": {"points_equal_single_runs": {"keys": ["values.modes"], "bit_for_bit": True},
                        "summary_columns": ["element_order", "mode_1_hz", "mode_2_hz", "mode_3_hz", "mode_4_hz",
                                            "mass_kg"]}},
        ],
        "expect_text": (
            "MO2's cantilever with its thickness (extrude2 depth) swept over 4, 5 and 6 mm, the modes study of "
            "count 4 at order 2, h 2.5 mm. Each point's values.modes equal, bit for bit, those of a single run of "
            "the document with that depth, and the sweep's summary has the columns element_order (the study writes "
            "it; version 16 section 15.5), mode_1_hz to mode_4_hz, then mass_kg (section 4)."),
    })

    # MO11: two separated bars of different length, each held
    c_steel = O.wave_speed(s0["young_modulus"], s0["density"])
    c_al = O.wave_speed(al["young_modulus"], al["density"])
    first = O.bar_axial_hz(0.06, s0["young_modulus"], s0["density"], 4, "held-free")
    second = O.bar_axial_hz(0.04, al["young_modulus"], al["density"], 4, "held-free")
    together = sorted(first + second)[:4]
    cases.append({
        "id": "MO11", "criteria": [2], "status": "registered",
        "title": "Two separated bars of different length, each held: the list is both bars' frequencies together",
        "start": "bar_pair",
        "steps": [
            material("body3", "steel_nu0"), material("body7", "aluminium_nu0"),
            {"op": "set_interface", "bodies": ["body3", "body7"], "state": "separated"},
            cond("symmetry", [face(s) for s in SIDES]
                 + [face(s.replace("/", "/r-"), "body7", "extrude6", "sketch5") for s in SIDES]),
            cond("fixed", [face("start")]), cond("fixed", [face("end", "body7", "extrude6", "sketch5")]),
            {"op": "run", "study": modes_study(4, 2), "h_mm": 5, "label": "mo11",
             "expect": {"modes_by_rank": [{"frequency_hz": {"value": f, "tol": {"rel": 1e-3}}} for f in together]}},
        ],
        "expect_text": (
            "MO4's two bars (steel 60 mm, body3; aluminium 40 mm, body7; 10 x 10 mm, nu 0, all eight sides held by "
            "symmetry) with their touching faces separated, body3 held at its start and body7 at its end, so each "
            "is held at one end and free where they touch (section 3: a separated contact transfers nothing). "
            f"The list is the two bars' held-free frequencies together: steel (2n - 1) c / (4 L), c = {c_steel:.1f} "
            f"m/s, L 60 mm, and aluminium, c = {c_al:.1f} m/s, L 40 mm; the four lowest are "
            + ", ".join(f"{f:.2f}" for f in together)
            + " Hz, each within 1e-3 at order 2, h 5 mm, count 4. Every other mode lies above 178 kHz."),
    })

    # MO12: the slender cantilever at order 1 is too stiff and says so
    cases.append({
        "id": "MO12", "criteria": [3], "status": "registered",
        "title": "The slender cantilever at order 1 carries W-P1-LOCKING, and its first frequency is too high",
        "start": "cantilever",
        "steps": [
            material("body3", "steel"), cond("fixed", [face("side/left")]),
            {"op": "run", "study": modes_study(2, 1), "h_mm": 2.5, "label": "mo12",
             "expect": {"warning_code": "W-P1-LOCKING",
                        "first_frequency_above_hz": mo2_ref[0]}},
        ],
        "expect_text": (
            "MO2's cantilever (200 x 10 x 5 mm steel, side/left held) at order 1, h 2.5 mm, count 2. Four-node "
            "tetrahedra are far too stiff in bending (section 3), so values.warnings has an entry with the code "
            f"W-P1-LOCKING (section 4), and the first frequency is above MO2's beam reference, {mo2_ref[0]:.4f} Hz "
            "(Timoshenko, bending in z)."),
    })

    fixtures = {
        "bar": box(10, 10, 100),
        "bar_pair": bar_pair(60, 40),
        "cantilever": box(200, 10, 5),
        "cantilever_square": box(200, 10, 10),
        "cantilever_half": box(200, 5, 5),
        "plate": copy.deepcopy(STRUCTURE["fixtures"]["plate"]),
        "cube_1mm": box(1, 1, 1),
        "block30": box(30, 30, 30),
    }
    return {
        "format": "openphysics-cad-modes-cases",
        "version": 1,
        "registered": "2026-12-31",
        "registered_against": "contract version 17 draft (claude/cad17-base 51534d69b8; section 8 as made precise "
                              "in 0bd25c05bd and 96c97c3c27), before any code of section 3",
        "page": "docs/packages/simcase/cad_modes_acceptance.md",
        "about": "CAD natural frequencies (study kind modes, contract version 17): references from closed forms, "
                 "Timoshenko's beam and an independent finite element code. Registered before implementation; "
                 "a case is wired once the runner runs it and it meets every gate.",
        "units": "SI in materials and results; geometry and h_mm in millimetres.",
        "materials": MATERIALS,
        "criteria": {
            "1": "Axial modes of a bar meet their closed forms and converge at the element order.",
            "2": "Supports act as section 3 says: symmetry keeps the symmetric modes, held faces hold every node.",
            "3": "Bending meets Timoshenko's beam; equal frequencies of a symmetric section stay equal.",
            "4": "Bonded bodies of different materials, effective masses and masses meet their closed forms.",
            "5": "Loads take no part, and a run repeats bit for bit.",
            "6": "An imported part agrees with an independent code on the same mesh.",
            "7": "A model that cannot be solved is refused with the contract's code, path and params.",
            "8": "A sweep's points are single runs.",
        },
        "steps": {
            "set_material": "One body's material (young_modulus Pa, poisson_ratio, density kg/m3); a property set "
                            "to null in a refused item is removed.",
            "set_condition": "A structural condition on faces (fixed, symmetry, displacement, pressure pa, force).",
            "remove_condition": "Remove the condition of that kind on those faces.",
            "set_interface": "Record a touching pair separated (bonded otherwise).",
            "start": "Start again from the named fixture.",
            "add_study": "Add a study with the given ID.",
            "run": "Run one study at h_mm (a study object, or the ID of one added) and check expect.",
            "converge_modes": "Run the study at each h_mm; compare the modes by rank with reference_hz; the "
                              "relative error of each mode in order_on_modes falls at order at least order_min "
                              "on the last pair of sizes, where its error at both of them is above rounding_floor's "
                              "factor times that run's relative_rounding for the mode (the modes of "
                              "must_hold_on_modes must be above it); finest_error_rel_max on every compared mode at "
                              "the finest size.",
            "repeat": "Run the labelled run again on the same document.",
            "same_mesh_reference": "Solve the labelled record's mesh again with the named reference function.",
            "refused": "Run and expect the refusal: code and path for document checks, code and params for run "
                       "checks.",
            "sweep": "Add a sweep of the given study over the parameter and values, run it and check expect.",
        },
        "matching": "A mode's axis is the axis of its largest effective mass (values.modes[i].effective_mass_kg). "
                    "Modes compared by rank are the record's in rising frequency.",
        "tools": {"scikit-fem": record["references"][0]["version"], "generator": record["generator"]["path"],
                  "generator_sha256": record["generator"]["sha256"], "record": SKFEM.relative_to(HERE).as_posix(),
                  "values_sha256": record["values_sha256"], "same_mesh": "tests/simcase/cad_modes_reference.py"},
        "fixtures": fixtures,
        "cases": [wire(c) for c in cases],
    }


def wire(case):
    if case["id"] not in WIRED:
        return case
    out = {k: v for k, v in case.items() if k != "status"}
    return {**dict(list(out.items())[:2]), "status": "wired", "runner": RUNNER.format(case["id"]),
            **dict(list(out.items())[2:])}


def main():
    text = json.dumps(build(), indent=1, ensure_ascii=False) + "\n"
    if "--check" in sys.argv:
        sys.exit(0 if OUT.read_text(encoding="utf-8") == text else 1)
    OUT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
